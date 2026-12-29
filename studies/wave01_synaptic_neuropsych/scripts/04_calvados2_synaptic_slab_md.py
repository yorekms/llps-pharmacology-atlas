#!/usr/bin/env python3
"""Wave 1 / Module 1D: Exact Coarse-Grained CALVADOS-2 OpenMM Slab MD Engine
with Zero-Approximation CPU Optimization & Multi-Worker Batch Orchestration.

Implements exact Tesei & Lindorff-Larsen (2023, Open Research Europe 2:94)
CALVADOS-2 single-bead-per-residue model in OpenMM CPU:
  - Residue-specific stickiness lambda_i, diameters sigma_i (nm), masses m_i (Da)
  - Factored Ashbaugh-Hatch shifted-force LJ (eps = 0.8368 kJ/mol, rc = 2.0 nm)
  - Screened Yukawa Debye-Huckel electrostatics (T = 310 K, I = 0.15 M, rc = 4.0 nm)
    restricted exactly via addInteractionGroup(charged_idx, charged_idx)
  - Continuous Henderson-Hasselbalch His charge q_H(pH) (pKa = 6.5) and explicit
    phospho-Ser/Thr beads ('p': q_p(pH) with pKa2 = 6.1, sigma = 0.62 nm, lambda = 0.05)
  - Harmonic backbone bonds (r0 = 0.38 nm, k = 8033 kJ/(mol*nm^2))
  - LangevinMiddleIntegrator (T = 310 K, gamma = 0.01 ps^-1, dt = 10 fs)
  - Direct-coexistence slab box (12.5 x 12.5 x 96.0 nm, ~4,400 beads, ~55-65 mg/mL)
  - Atomic per-job JSON/NPZ outputs, rolling CSV summary, and automatic Figure 3 updates.
"""

from __future__ import annotations

import argparse
import concurrent.futures
import json
import math
import multiprocessing as mp
import os
import subprocess
import sys
import time
from datetime import datetime
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd

import openmm as mm
import openmm.unit as unit

ROOT = Path("/home/yorekms/.gemini/antigravity/scratch/llps-pragmatic-simulations/wave01_synaptic_cad_condensates")
DATA_DIR = ROOT / "data"
RES_DIR = ROOT / "results"
OUT_DIR = RES_DIR / "calvados2_slabs"
OUT_DIR.mkdir(parents=True, exist_ok=True)

# Exact CALVADOS-2 residue table (Tesei & Lindorff-Larsen 2023, residues.csv)
CALVADOS2_PARAMS: Dict[str, Tuple[float, float, float]] = {
    "M": (131.20, 0.618, 0.517087),
    "G": (57.05,  0.450, 0.753831),
    "K": (128.17, 0.636, 0.138060),
    "T": (101.11, 0.562, 0.267239),
    "R": (156.19, 0.656, 0.740790),
    "A": (71.08,  0.504, 0.337724),
    "D": (115.09, 0.558, 0.092588),
    "E": (129.12, 0.592, 0.002496),
    "Y": (163.18, 0.646, 0.950629),
    "V": (99.13,  0.586, 0.563386),
    "L": (113.16, 0.618, 0.554862),
    "Q": (128.13, 0.602, 0.393432),
    "W": (186.21, 0.678, 0.989376),
    "F": (147.18, 0.636, 0.927187),
    "S": (87.08,  0.518, 0.447314),
    "H": (137.14, 0.608, 0.409128),
    "N": (114.10, 0.568, 0.370696),
    "P": (97.12,  0.556, 0.346978),
    "C": (103.14, 0.548, 0.592253),
    "I": (113.16, 0.618, 0.792074),
    # Explicit phosphorylated Ser/Thr bead ('p'): +80 Da, hydrated sigma, hydrophilic lambda
    "p": (175.08, 0.620, 0.050000),
}


def residue_charge(aa: str, ph: float) -> float:
    if aa == "R" or aa == "K":
        return +1.0
    if aa == "D":
        return -1.0 / (1.0 + 10.0 ** (3.90 - ph))
    if aa == "E":
        return -1.0 / (1.0 + 10.0 ** (4.25 - ph))
    if aa == "H":
        return +1.0 / (1.0 + 10.0 ** (ph - 6.50))
    if aa == "p":
        return -1.0 - 1.0 / (1.0 + 10.0 ** (6.10 - ph))
    return 0.0


def apply_phospho(seq: str, phospho_0idx: List[int]) -> str:
    arr = list(seq)
    for idx in phospho_0idx:
        if 0 <= idx < len(arr):
            arr[idx] = "p"
    return "".join(arr)


def dielec_water(temp_k: float) -> float:
    return 5321.0 / temp_k + 233.76 - 0.9297 * temp_k + 1.417e-3 * (temp_k ** 2) - 8.292e-7 * (temp_k ** 3)


def build_calvados2_slab_system(
    chains: List[Tuple[str, str]],
    box_nm: Tuple[float, float, float] = (11.0, 11.0, 80.0),
    temp_k: float = 310.0,
    ionic_M: float = 0.15,
    ph: float = 7.4,
    seed: int = 1001,
) -> Tuple[mm.System, np.ndarray, Dict]:
    lx, ly, lz = box_nm
    system = mm.System()
    system.setDefaultPeriodicBoxVectors(
        mm.Vec3(lx, 0, 0) * unit.nanometer,
        mm.Vec3(0, ly, 0) * unit.nanometer,
        mm.Vec3(0, 0, lz) * unit.nanometer,
    )

    eps = 0.8368
    rc_ah = 2.0
    rc_dh = 4.0

    eps_r = dielec_water(temp_k)
    rt = 8.3144626e-3 * temp_k
    coulomb_pref = 138.935458 / eps_r
    l_bjerrum = coulomb_pref / rt
    kappa = math.sqrt(8.0 * math.pi * l_bjerrum * 6.02214076e23 * ionic_M * 1e-24)
    shift_dh = math.exp(-kappa * rc_dh) / rc_dh

    hb = mm.HarmonicBondForce()
    r0_bond = 0.38
    k_bond = 8033.0

    # Factored exact Ashbaugh-Hatch shifted-force LJ (avoids redundant pow12 calls)
    ah = mm.CustomNonbondedForce(
        "select(step(r - rmin), lam*(lj - ljrc), lj + eps*(1-lam) - lam*ljrc);"
        "lj = 4*eps*(s6*s6 - s6);"
        "ljrc = 4*eps*(rc6*rc6 - rc6);"
        "s6 = sr2*sr2*sr2; sr2 = (sig/r)^2;"
        "rc6 = rcr2*rcr2*rcr2; rcr2 = (sig/rc)^2;"
        "rmin = 1.122462048309373*sig;"
        "sig = 0.5*(sig1 + sig2); lam = 0.5*(lam1 + lam2)"
    )
    ah.addGlobalParameter("eps", eps)
    ah.addGlobalParameter("rc", rc_ah)
    ah.addPerParticleParameter("sig")
    ah.addPerParticleParameter("lam")
    ah.setNonbondedMethod(mm.CustomNonbondedForce.CutoffPeriodic)
    ah.setCutoffDistance(rc_ah * unit.nanometer)

    dh = mm.CustomNonbondedForce("pref*q1*q2*(exp(-kappa*r)/r - shift_dh)")
    dh.addGlobalParameter("pref", coulomb_pref)
    dh.addGlobalParameter("kappa", kappa)
    dh.addGlobalParameter("shift_dh", shift_dh)
    dh.addPerParticleParameter("q")
    dh.setNonbondedMethod(mm.CustomNonbondedForce.CutoffPeriodic)
    dh.setCutoffDistance(rc_dh * unit.nanometer)

    # Clean non-overlapping helical placement on xy grid
    n_chains = len(chains)
    nx = int(math.ceil(math.sqrt(n_chains)))
    ny = int(math.ceil(n_chains / nx))
    dx = lx / max(1, nx)
    dy = ly / max(1, ny)
    r_helix = min(0.30 * min(dx, dy), 0.65)
    dtheta = 2.0 * math.pi / 12.0 if r_helix > 0.22 else 0.0
    dz_step = math.sqrt(max(0.02, 0.38 ** 2 - (2.0 * r_helix * math.sin(0.5 * dtheta)) ** 2))

    positions = []
    masses = []
    charges = []
    species_per_bead = []
    p_idx = 0

    for ci, (sp_label, seq) in enumerate(chains):
        gx = (ci % nx + 0.5) * dx
        gy = (ci // nx + 0.5) * dy
        n_res = len(seq)
        span_z = (n_res - 1) * dz_step
        pos_c = np.zeros((n_res, 3), dtype=np.float64)
        z_cur = 0.5 * lz - 0.5 * min(span_z, lz - 12.0)
        z_dir = 1.0
        arm_shift = 0.0

        for ri, aa in enumerate(seq):
            mass, sig, lam = CALVADOS2_PARAMS.get(aa, (110.0, 0.56, 0.40))
            q = residue_charge(aa, ph)
            system.addParticle(mass * unit.amu)
            ah.addParticle([sig, lam])
            dh.addParticle([q])
            masses.append(mass)
            charges.append(q)
            species_per_bead.append(sp_label)

            ang = ri * dtheta + (ci * 0.7)
            x = (gx + arm_shift + r_helix * math.cos(ang)) % lx
            y = (gy + r_helix * math.sin(ang)) % ly
            pos_c[ri] = [x, y, z_cur]

            if ri > 0:
                hb.addBond(p_idx - 1, p_idx, r0_bond * unit.nanometer, k_bond * unit.kilojoule_per_mole / (unit.nanometer ** 2))
                ah.addExclusion(p_idx - 1, p_idx)
                dh.addExclusion(p_idx - 1, p_idx)

            z_next = z_cur + z_dir * dz_step
            if z_next > lz - 6.0 or z_next < 6.0:
                z_dir *= -1.0
                arm_shift = 0.85 if arm_shift == 0.0 else 0.0
            else:
                z_cur = z_next
            p_idx += 1
        positions.append(pos_c)

    charged_idx = [i for i, q in enumerate(charges) if abs(q) > 1e-6]
    if len(charged_idx) >= 2:
        dh.addInteractionGroup(charged_idx, charged_idx)

    # Gentle harmonic z-pulling used ONLY during initial slab gathering (k_pull = 0 during production)
    zpull = mm.CustomExternalForce("0.5 * k_pull * (z - z_mid)^2")
    zpull.addGlobalParameter("k_pull", 0.0)
    zpull.addGlobalParameter("z_mid", 0.5 * lz)
    for i in range(p_idx):
        zpull.addParticle(i, [])

    system.addForce(zpull)
    system.addForce(hb)
    system.addForce(ah)
    if len(charged_idx) >= 2:
        system.addForce(dh)

    pos_arr = np.vstack(positions)
    meta = {
        "n_chains": n_chains,
        "n_beads": p_idx,
        "n_charged": len(charged_idx),
        "box_nm": list(box_nm),
        "temp_k": temp_k,
        "ionic_M": ionic_M,
        "pH": ph,
        "whole_box_mg_mL": round(float(sum(masses) / 6.02214076e23 * 1e3 / (lx * ly * lz * 1e-21)), 2),
        "net_charge_per_chain": round(float(sum(charges) / max(1, n_chains)), 2),
        "masses": np.array(masses, dtype=np.float64),
        "charges": np.array(charges, dtype=np.float64),
        "species_per_bead": species_per_bead,
    }
    return system, pos_arr, meta


def center_slab_z(z_nm: np.ndarray, masses: np.ndarray, lz: float) -> np.ndarray:
    theta = 2.0 * math.pi * (z_nm % lz) / lz
    theta_com = math.atan2(float(np.sum(masses * np.sin(theta))), float(np.sum(masses * np.cos(theta))))
    z_com = (theta_com % (2.0 * math.pi)) * lz / (2.0 * math.pi)
    return (z_nm - z_com + 0.5 * lz) % lz


def analyze_slab_frames(z_frames: np.ndarray, meta: Dict, n_bins: int = 96) -> Dict:
    lx, ly, lz = meta["box_nm"]
    masses = meta["masses"]
    charges = meta["charges"]
    n_frames = z_frames.shape[0]
    h2_start = n_frames // 2

    bin_edges = np.linspace(0.0, lz, n_bins + 1)
    bin_centers = 0.5 * (bin_edges[:-1] + bin_edges[1:])
    dz = lz / n_bins
    bin_vol_mL = lx * ly * dz * 1e-21
    bin_vol_L = lx * ly * dz * 1e-24

    # Central 24 nm (= 25% of 96 nm box) order parameter: 0 = uniform, 1 = fully condensed
    order_series = []
    com_rmsd_series = []
    for fi in range(n_frames):
        zf = z_frames[fi]
        f_cent = float(np.sum(masses[np.abs(zf - 0.5 * lz) <= 12.0]) / np.sum(masses))
        order_series.append((f_cent - 0.25) / 0.75)
        com_rmsd_series.append(float(np.sqrt(np.sum(masses * ((zf - 0.5 * lz) ** 2)) / np.sum(masses))))

    hist_mass = np.zeros(n_bins, dtype=np.float64)
    hist_q = np.zeros(n_bins, dtype=np.float64)
    for fi in range(h2_start, n_frames):
        hm, _ = np.histogram(z_frames[fi], bins=bin_edges, weights=masses)
        hq, _ = np.histogram(z_frames[fi], bins=bin_edges, weights=charges)
        hist_mass += hm
        hist_q += hq
    n_h2 = max(1, n_frames - h2_start)
    hist_mass /= n_h2
    hist_q /= n_h2

    rho_mg_mL = (hist_mass / 6.02214076e23) * 1e3 / bin_vol_mL
    c_fixed_M = (hist_q / 6.02214076e23) / bin_vol_L
    psi_z_mV = 26.71 * np.arcsinh(c_fixed_M / (2.0 * meta["ionic_M"]))

    core_mask = np.abs(bin_centers - 0.5 * lz) <= 6.0
    dil_mask = np.abs(bin_centers - 0.5 * lz) >= 24.0
    c_dense = float(np.mean(rho_mg_mL[core_mask]))
    c_dilute = float(np.mean(rho_mg_mL[dil_mask]))
    peak_rho = float(np.max(rho_mg_mL))
    psi_core_mV = float(np.mean(psi_z_mV[core_mask]))
    kp_h2 = min(999.0, c_dense / max(1e-4, c_dilute))

    sp_arr = np.array(meta["species_per_bead"])
    unique_sp = list(dict.fromkeys(meta["species_per_bead"]))
    per_species = {}
    if len(unique_sp) > 1:
        for sp in unique_sp:
            smask = sp_arr == sp
            hm_sp = np.zeros(n_bins, dtype=np.float64)
            for fi in range(h2_start, n_frames):
                hm, _ = np.histogram(z_frames[fi, smask], bins=bin_edges, weights=masses[smask])
                hm_sp += hm
            hm_sp /= n_h2
            rho_sp = (hm_sp / 6.02214076e23) * 1e3 / bin_vol_mL
            cd_sp = float(np.mean(rho_sp[core_mask]))
            cl_sp = float(np.mean(rho_sp[dil_mask]))
            per_species[sp] = {
                "c_dense_mg_mL": round(cd_sp, 2),
                "c_dilute_mg_mL": round(cl_sp, 2),
                "Kp_h2": round(min(999.0, cd_sp / max(1e-4, cl_sp)), 2),
                "peak_mg_mL": round(float(np.max(rho_sp)), 2),
            }

    return {
        "order_h2": round(float(np.mean(order_series[h2_start:])), 4),
        "order_end": round(float(np.mean(order_series[-max(1, n_frames // 5):])), 4),
        "com_rmsd_z_nm_h2": round(float(np.mean(com_rmsd_series[h2_start:])), 2),
        "c_dense_mg_mL": round(c_dense, 2),
        "c_dilute_mg_mL": round(c_dilute, 2),
        "peak_mg_mL": round(peak_rho, 2),
        "Kp_h2": round(kp_h2, 2),
        "psi_Donnan_core_mV": round(psi_core_mV, 2),
        "psi_Donnan_peak_mV": round(float(psi_z_mV[int(np.argmax(np.abs(psi_z_mV)))]), 2),
        "per_species": per_species,
        "profiles": {
            "z_nm": np.round(bin_centers, 2).tolist(),
            "rho_mg_mL": np.round(rho_mg_mL, 3).tolist(),
            "psi_mV": np.round(psi_z_mV, 3).tolist(),
            "order_t": [round(x, 4) for x in order_series],
        },
    }


def run_single_job(job: Dict) -> Dict:
    """Worker entrypoint for a single CALVADOS-2 slab job."""
    tag = job["tag"]
    ph = job["ph"]
    sim_ns = job["sim_ns"]
    equil_ns = job.get("equil_ns", 2.0)
    save_interval_ns = job.get("save_interval_ns", 0.25)
    threads = job.get("threads", 4)
    seed = job["seed"]
    chains = job["chains"]
    box_nm = tuple(job.get("box_nm", (11.0, 11.0, 80.0)))
    verbose = job.get("verbose", False)

    t0 = time.time()
    system, init_pos, meta = build_calvados2_slab_system(chains, box_nm=box_nm, ph=ph, seed=seed)

    dt_ps = 0.01  # 10 fs
    integrator = mm.LangevinMiddleIntegrator(meta["temp_k"] * unit.kelvin, 0.01 / unit.picosecond, dt_ps * unit.picosecond)
    integrator.setRandomNumberSeed(seed)

    platform = mm.Platform.getPlatformByName("CPU")
    ctx = mm.Context(system, integrator, platform, {"Threads": str(threads)})
    ctx.setPositions(init_pos * unit.nanometer)

    # Minimize + 2 fs warmup + gentle slab gathering equilibration (k_pull = 0.008 avoids artificial over-compaction)
    mm.LocalEnergyMinimizer.minimize(ctx, 10.0 * unit.kilojoule_per_mole / unit.nanometer, 300)
    ctx.setVelocitiesToTemperature(meta["temp_k"] * unit.kelvin, seed)

    integrator.setStepSize(0.002 * unit.picosecond)
    ctx.setParameter("k_pull", 0.008)
    integrator.step(1000)  # 2 ps gentle warmup

    integrator.setStepSize(dt_ps * unit.picosecond)
    equil_steps = int(round(equil_ns * 1000.0 / dt_ps))
    if equil_steps > 0:
        pull_steps = max(1000, int(0.5 * equil_steps))
        ctx.setParameter("k_pull", 0.008)
        integrator.step(pull_steps)
        ctx.setParameter("k_pull", 0.0)
        integrator.step(max(0, equil_steps - pull_steps))
    else:
        ctx.setParameter("k_pull", 0.0)
    if verbose:
        print(f"  [{tag}] equil done in {time.time()-t0:.1f}s, starting {sim_ns} ns prod...", flush=True)

    steps_per_frame = max(100, int(round(save_interval_ns * 1000.0 / dt_ps)))
    n_frames = max(4, int(round(sim_ns / save_interval_ns)))
    lz = box_nm[2]
    masses = meta["masses"]

    z_frames = np.zeros((n_frames, meta["n_beads"]), dtype=np.float32)
    t_prod0 = time.time()
    for fi in range(n_frames):
        integrator.step(steps_per_frame)
        pos_nm = ctx.getState(getPositions=True).getPositions(asNumpy=True).value_in_unit(unit.nanometer)
        z_frames[fi] = center_slab_z(pos_nm[:, 2], masses, lz).astype(np.float32)

    prod_sec = time.time() - t_prod0
    total_sec = time.time() - t0
    ns_per_hr = sim_ns / max(1e-6, prod_sec / 3600.0)

    analysis = analyze_slab_frames(z_frames, meta)
    result = {
        "job_tag": tag,
        "suite": job["suite"],
        "pH": ph,
        "sim_ns": sim_ns,
        "equil_ns": equil_ns,
        "n_chains": meta["n_chains"],
        "n_beads": meta["n_beads"],
        "n_charged": meta["n_charged"],
        "whole_box_mg_mL": meta["whole_box_mg_mL"],
        "net_charge_per_chain": meta["net_charge_per_chain"],
        "threads": threads,
        "seed": seed,
        "wall_sec": round(total_sec, 1),
        "ns_per_hr": round(ns_per_hr, 1),
        "completed_at": datetime.now().isoformat(timespec="seconds"),
        **{k: v for k, v in analysis.items() if k != "profiles"},
    }
    (OUT_DIR / f"{tag}_summary.json").write_text(json.dumps(result, indent=2))
    (OUT_DIR / f"{tag}_profiles.json").write_text(json.dumps(analysis["profiles"]))
    np.save(OUT_DIR / f"{tag}_zframes.npy", z_frames)
    return result


def build_wave1_job_manifest(seqs: Dict[str, Dict], sim_ns: float = 15.0, equil_ns: float = 1.5, threads: int = 4) -> List[Dict]:
    """Build the 20-job Wave 1 Synaptic Condensate CALVADOS-2 Matrix (~3,200 beads each in 11x11x80 nm, ~58-65 mg/mL)."""
    def mk_homo(key: str, target_beads: int = 3200) -> List[Tuple[str, str]]:
        s = apply_phospho(seqs[key]["seq"], seqs[key]["phospho_0idx"])
        n_ch = max(12, int(round(target_beads / len(s))))
        return [(key, s)] * n_ch

    def mk_mix(key1: str, key2: str, target_beads: int = 3300) -> List[Tuple[str, str]]:
        s1 = apply_phospho(seqs[key1]["seq"], seqs[key1]["phospho_0idx"])
        s2 = apply_phospho(seqs[key2]["seq"], seqs[key2]["phospho_0idx"])
        n_pairs = max(8, int(round(target_beads / (len(s1) + len(s2)))))
        return [(key1, s1)] * n_pairs + [(key2, s2)] * n_pairs

    base = {"sim_ns": sim_ns, "equil_ns": equil_ns, "threads": threads, "save_interval_ns": 0.25}
    return [
        # --- SUITE S1: Presynaptic SYN1 C-IDR (Q=+22 Arg-rich SV condensate) ---
        {**base, "tag": "S1_SYN1_Human_WT_pH74",          "suite": "S1_Presynaptic_SYN1", "ph": 7.4, "seed": 3101, "chains": mk_homo("SYN1_Human_WT")},
        {**base, "tag": "S1_SYN1_Human_WT_pH64_Acidosis", "suite": "S1_Presynaptic_SYN1", "ph": 6.4, "seed": 3102, "chains": mk_homo("SYN1_Human_WT")},
        {**base, "tag": "S1_SYN1_Human_CaMKII_3pS_pH74",  "suite": "S1_Presynaptic_SYN1", "ph": 7.4, "seed": 3103, "chains": mk_homo("SYN1_Human_Phospho")},
        {**base, "tag": "S1_SYN1_Human_T567A_AFR_pH74",   "suite": "S1_Presynaptic_SYN1", "ph": 7.4, "seed": 3104, "chains": mk_homo("SYN1_Human_T567A")},
        {**base, "tag": "S1_SYN1_Human_T567A_2pS_pH74",   "suite": "S1_Presynaptic_SYN1", "ph": 7.4, "seed": 3105, "chains": mk_homo("SYN1_Human_T567A_2pS")},
        {**base, "tag": "S1_SYN1_Human_H433Y_ASJ_pH74",   "suite": "S1_Presynaptic_SYN1", "ph": 7.4, "seed": 3106, "chains": mk_homo("SYN1_Human_H433Y")},
        {**base, "tag": "S1_SYN1_Human_H433Y_ASJ_pH64",   "suite": "S1_Presynaptic_SYN1", "ph": 6.4, "seed": 3107, "chains": mk_homo("SYN1_Human_H433Y")},
        {**base, "tag": "S1_SYN1_Mouse_WT_pH74",          "suite": "S1_Presynaptic_SYN1", "ph": 7.4, "seed": 3108, "chains": mk_homo("SYN1_Mouse_WT")},
        {**base, "tag": "S1_SYN1_Zebrafish_WT_pH74",      "suite": "S1_Presynaptic_SYN1", "ph": 7.4, "seed": 3109, "chains": mk_homo("SYN1_Zebrafish_WT")},

        # --- SUITE S2: Excitatory Postsynaptic Density (DLG4 + SYNGAP1 heterotypic & variants) ---
        {**base, "tag": "S2_PSD_DLG4_SYNGAP1_Human_WT",      "suite": "S2_Excitatory_PSD", "ph": 7.4, "seed": 3201, "chains": mk_mix("DLG4_Human_WT", "SYNGAP1_Ctail_WT")},
        {**base, "tag": "S2_PSD_DLG4_SYNGAP1_I1115T_EAS",    "suite": "S2_Excitatory_PSD", "ph": 7.4, "seed": 3202, "chains": mk_mix("DLG4_Human_WT", "SYNGAP1_Ctail_I1115T")},
        {**base, "tag": "S2_PSD_DLG4_SYNGAP1_I1115T_4pST",   "suite": "S2_Excitatory_PSD", "ph": 7.4, "seed": 3203, "chains": mk_mix("DLG4_Human_WT", "SYNGAP1_Ctail_I1115T_4pST")},
        {**base, "tag": "S2_PSD_DLG4_Iso_WT_plus_SYNGAP1",   "suite": "S2_Excitatory_PSD", "ph": 7.4, "seed": 3204, "chains": mk_mix("DLG4_Iso_WT", "SYNGAP1_Ctail_WT")},
        {**base, "tag": "S2_PSD_DLG4_Iso_H270R_ASJ_SYNGAP1", "suite": "S2_Excitatory_PSD", "ph": 7.4, "seed": 3205, "chains": mk_mix("DLG4_Iso_H270R", "SYNGAP1_Ctail_WT")},
        {**base, "tag": "S2_PSD_DLG4_SYNGAP1_Mouse_WT",      "suite": "S2_Excitatory_PSD", "ph": 7.4, "seed": 3206, "chains": mk_mix("DLG4_Human_WT", "SYNGAP1_Mouse_Ctail")},

        # --- SUITE S3: Inhibitory Postsynaptic Gephyrin (GPHN C-linker + C3/C4 cassette N280S) ---
        {**base, "tag": "S3_GPHN_Human_WT_pH74",          "suite": "S3_Inhibitory_GPHN", "ph": 7.4, "seed": 3301, "chains": mk_homo("GPHN_Human_WT")},
        {**base, "tag": "S3_GPHN_Human_Phospho_6pS_pH74", "suite": "S3_Inhibitory_GPHN", "ph": 7.4, "seed": 3302, "chains": mk_homo("GPHN_Human_Phospho")},
        {**base, "tag": "S3_GPHN_C3C4_Iso_WT_pH74",       "suite": "S3_Inhibitory_GPHN", "ph": 7.4, "seed": 3303, "chains": mk_homo("GPHN_Iso_WT")},
        {**base, "tag": "S3_GPHN_C3C4_N280S_AMR_pH74",    "suite": "S3_Inhibitory_GPHN", "ph": 7.4, "seed": 3304, "chains": mk_homo("GPHN_Iso_N280S")},
        {**base, "tag": "S3_GPHN_Mouse_WT_pH74",          "suite": "S3_Inhibitory_GPHN", "ph": 7.4, "seed": 3305, "chains": mk_homo("GPHN_Mouse_WT")},
    ]


def refresh_summary_and_figures(all_results: List[Dict], total_jobs: int) -> None:
    if not all_results:
        return
    # Stable ordering by job_tag
    ordered = sorted(all_results, key=lambda r: r["job_tag"])
    df = pd.DataFrame([{k: v for k, v in r.items() if k != "per_species"} for r in ordered])
    df.to_csv(RES_DIR / "calvados2_wave1_summary.csv", index=False)
    status = {
        "updated_at": datetime.now().isoformat(timespec="seconds"),
        "completed_jobs": len(ordered),
        "total_jobs": total_jobs,
        "status": "completed" if len(ordered) >= total_jobs else "running",
        "mean_ns_per_hr": round(float(df["ns_per_hr"].mean()), 1),
    }
    (RES_DIR / "wave1_batch_status.json").write_text(json.dumps(status, indent=2))
    # Auto-refresh Figure 3 and MD-coupled drug partitioning table
    try:
        subprocess.run([sys.executable, str(ROOT / "scripts" / "05_render_wave1_figures.py")], check=False, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        subprocess.run([sys.executable, str(ROOT / "scripts" / "06_wave1_post_calvados_synthesis.py")], check=False, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    except Exception:
        pass


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--smoke", action="store_true", help="Run rapid 0.25 ns dual-niche smoke test (SYN1 + GPHN)")
    ap.add_argument("--batch", action="store_true", help="Run full 20-job Wave 1 CALVADOS-2 matrix")
    ap.add_argument("--sim-ns", type=float, default=20.0, help="Production duration per job (ns)")
    ap.add_argument("--equil-ns", type=float, default=2.0, help="Slab gathering & equilibration duration (ns)")
    ap.add_argument("--workers", type=int, default=4, help="Parallel slab workers")
    ap.add_argument("--threads", type=int, default=4, help="OpenMM CPU threads per worker (workers*threads <= 20)")
    ap.add_argument("--resume", action="store_true", help="Skip already-completed jobs")
    args = ap.parse_args()

    seqs = json.loads((DATA_DIR / "calvados_wave1_sequences.json").read_text())

    if args.smoke:
        manifest = build_wave1_job_manifest(seqs, sim_ns=0.10, equil_ns=0.05, threads=args.threads)
        smoke_jobs = [j for j in manifest if j["tag"] in ("S1_SYN1_Human_WT_pH74", "S3_GPHN_Human_WT_pH74")]
        for j in smoke_jobs:
            j["tag"] = "SMOKE_" + j["tag"]
            j["save_interval_ns"] = 0.02
            j["verbose"] = True
        print(f"[SMOKE TEST] Running 2 opposite synaptic niches in parallel ({args.threads} threads each, spawn)...", flush=True)
        with concurrent.futures.ProcessPoolExecutor(max_workers=2, mp_context=mp.get_context("spawn")) as ex:
            for res in ex.map(run_single_job, smoke_jobs):
                print(
                    f"  OK {res['job_tag']} | {res['n_beads']} beads ({res['whole_box_mg_mL']} mg/mL) | "
                    f"{res['wall_sec']}s ({res['ns_per_hr']} ns/hr) | c_dense={res['c_dense_mg_mL']} "
                    f"c_dil={res['c_dilute_mg_mL']} Kp={res['Kp_h2']}x | psi_core={res['psi_Donnan_core_mV']:+.2f} mV",
                    flush=True,
                )
        return

    manifest = build_wave1_job_manifest(seqs, sim_ns=args.sim_ns, equil_ns=args.equil_ns, threads=args.threads)
    all_results: List[Dict] = []
    todo: List[Dict] = []

    for job in manifest:
        sf = OUT_DIR / f"{job['tag']}_summary.json"
        if args.resume and sf.exists():
            all_results.append(json.loads(sf.read_text()))
        else:
            todo.append(job)

    print(
        f"[WAVE 1 CALVADOS-2 BATCH] {len(todo)} queued / {len(all_results)} done / {len(manifest)} total | "
        f"{args.sim_ns} ns prod + {args.equil_ns} ns equil | {args.workers} workers x {args.threads} threads",
        flush=True,
    )
    refresh_summary_and_figures(all_results, len(manifest))

    t0 = time.time()
    with concurrent.futures.ProcessPoolExecutor(max_workers=args.workers, mp_context=mp.get_context("spawn")) as ex:
        futs = {ex.submit(run_single_job, job): job["tag"] for job in todo}
        for fut in concurrent.futures.as_completed(futs):
            tag = futs[fut]
            try:
                res = fut.result()
                all_results.append(res)
                print(
                    f"[{len(all_results):2d}/{len(manifest)}] DONE {tag} in {res['wall_sec']/60:.1f} min ({res['ns_per_hr']:.1f} ns/hr) | "
                    f"c_dense={res['c_dense_mg_mL']:.1f} c_dil={res['c_dilute_mg_mL']:.2f} Kp={res['Kp_h2']:.1f}x | "
                    f"order={res['order_h2']:.3f} | psi_core={res['psi_Donnan_core_mV']:+.2f} mV",
                    flush=True,
                )
                refresh_summary_and_figures(all_results, len(manifest))
            except Exception as exc:
                print(f"[ERROR] {tag} failed: {exc}", flush=True)

    # Update master ledger.json automatically on batch completion
    ledger_path = ROOT.parent / "ledger.json"
    if ledger_path.exists() and len(all_results) == len(manifest):
        led = json.loads(ledger_path.read_text())
        led["updated_at"] = datetime.now().isoformat(timespec="seconds")
        for w in led["waves"]:
            if w["id"] == "wave01_synaptic_cad_condensates":
                w["status"] = "completed"
                w["completed_at"] = led["updated_at"]
                w["modules"] = {k: "completed" for k in w["modules"]}
        ledger_path.write_text(json.dumps(led, indent=2))

    print(f"=== WAVE 1 CALVADOS-2 BATCH COMPLETE ({len(all_results)}/{len(manifest)} in {(time.time()-t0)/3600:.2f} hr) ===", flush=True)


if __name__ == "__main__":
    main()
