#!/usr/bin/env python3
"""
Sim_P16 Bioelectric "Condensate Batteries" at Excitable Ion-Channel Membranes
Master CPU-Only Statistical, Biophysical, and All-Atom PME Electrostatics Analysis.

100% CPU-ONLY (Pure NumPy / SciPy / Pandas; ZERO GPU/OpenMM usage).
Outputs:
  - tables/Table1_P16B_AllAtom_PerJob_Metrics.csv
  - tables/Table2_P16B_Condition_Summary_Stats.csv
  - tables/Table3_P16A_CG_Wetting_Bioelectric_Summary.csv
  - tables/Table4_Statistical_Hypothesis_Tests.csv
  - tables/Table5_IonChannel_Boltzmann_Gating_Projections.csv
  - tables/P16_Master_Analysis_Results.json
"""
from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

# ---------------------------------------------------------------------------
# Paths & Physical Constants (CODATA 2018)
# ---------------------------------------------------------------------------
CAMPAIGN_ROOT = Path(r"Z:\Matt\Sim_P16_Bioelectric_Condensate_Batteries_Membranes")
OUT_ROOT = CAMPAIGN_ROOT / "01_COMPLETE_ANALYSIS_AND_FIGURES"
TABLES_DIR = OUT_ROOT / "tables"
TABLES_DIR.mkdir(parents=True, exist_ok=True)

R_GAS = 8.314462618          # J / (mol K)
F_FARADAY = 96485.33212      # C / mol
TEMP_K = 310.15              # 37.0 C physiological
RT_F_MV = (R_GAS * TEMP_K / F_FARADAY) * 1000.0  # 26.7267 mV
E_CHARGE = 1.602176634e-19   # C
EPS0 = 8.8541878128e-12      # F / m
NA_NM3 = 0.602214076         # 1 M = 0.602214076 particles / nm^3
E_OVER_EPS0_MV_NM = (E_CHARGE / EPS0) * 1e12     # 18095.128 mV * nm / (e/nm^3)

RNG = np.random.default_rng(20261227)


def residue_charge_hh(aa: str, ph: float = 7.4) -> float:
    if aa == "p":
        return -1.0 - 1.0 / (1.0 + 10.0 ** (6.10 - ph))
    if aa == "D":
        return -1.0 / (1.0 + 10.0 ** (3.90 - ph))
    if aa == "E":
        return -1.0 / (1.0 + 10.0 ** (4.25 - ph))
    if aa == "H":
        return +1.0 / (1.0 + 10.0 ** (ph - 6.50))
    if aa == "K":
        return +1.0 / (1.0 + 10.0 ** (ph - 10.50))
    if aa == "R":
        return +1.0 / (1.0 + 10.0 ** (ph - 12.48))
    return 0.0


def double_poisson_direct(rho: np.ndarray, dz: float, ext_sl: slice) -> tuple[np.ndarray, np.ndarray]:
    """Direct double integration of Poisson's equation zeroed in extracellular bulk."""
    r = rho - np.mean(rho)
    ef = np.cumsum(r) * dz * E_OVER_EPS0_MV_NM
    ef -= np.mean(ef[ext_sl])
    phi = -np.cumsum(ef) * dz
    phi -= np.mean(phi[ext_sl])
    return phi, ef


def double_poisson_fft(rho: np.ndarray, lz: float, ext_sl: slice) -> np.ndarray:
    """Exact periodic Poisson solver via 1D FFT: k^2 phi_k = (e/eps0) rho_k, zeroed in ext bulk."""
    n = len(rho)
    k = 2.0 * np.pi * np.fft.rfftfreq(n, d=lz / n)
    rk = np.fft.rfft(rho - np.mean(rho))
    pk = np.zeros_like(rk)
    pk[1:] = (E_OVER_EPS0_MV_NM * rk[1:]) / (k[1:] ** 2)
    phi = np.fft.irfft(pk, n=n)
    phi -= np.mean(phi[ext_sl])
    return phi


def block_bootstrap_sem(values: np.ndarray, n_blocks: int = 5, n_boot: int = 2000) -> tuple[float, float, float]:
    """Return (mean, block_sem, bootstrap_sem) using contiguous non-overlapping blocks."""
    blocks = np.array_split(values, n_blocks)
    bmeans = np.array([float(np.mean(b)) for b in blocks], dtype=float)
    mean_v = float(np.mean(bmeans))
    sem_blk = float(np.std(bmeans, ddof=1) / math.sqrt(n_blocks)) if n_blocks > 1 else 0.0
    idx = RNG.integers(0, n_blocks, size=(n_boot, n_blocks))
    boot_means = np.mean(bmeans[idx], axis=1)
    sem_boot = float(np.std(boot_means, ddof=1))
    return mean_v, sem_blk, sem_boot


def hedges_g(a: np.ndarray, b: np.ndarray) -> float:
    na, nb = len(a), len(b)
    if na < 2 or nb < 2:
        return float("nan")
    va, vb = np.var(a, ddof=1), np.var(b, ddof=1)
    sp = math.sqrt(((na - 1) * va + (nb - 1) * vb) / max(1, na + nb - 2))
    if sp < 1e-12:
        return float("nan")
    d = (float(np.mean(a)) - float(np.mean(b))) / sp
    j = 1.0 - 3.0 / max(1.0, 4.0 * (na + nb) - 9.0)
    return d * j


def boltzmann_p_open(vm: np.ndarray, v_half: float, k_slope: float, inactivation: bool = False) -> np.ndarray:
    if inactivation:
        return 1.0 / (1.0 + np.exp((vm - v_half) / k_slope))
    return 1.0 / (1.0 + np.exp(-(vm - v_half) / k_slope))


# ---------------------------------------------------------------------------
# 1. Verify Campaign Completion
# ---------------------------------------------------------------------------
manifest = json.loads((CAMPAIGN_ROOT / "p16_manifest.json").read_text(encoding="utf-8"))
live_df = pd.read_csv(CAMPAIGN_ROOT / "LIVE_SIM_P16_BIOELECTRIC_SUMMARY.csv")
n_total = len(manifest["jobs"])
n_done = int((live_df["status"] == "COMPLETED").sum())
assert n_done == n_total == 28, f"Expected 28/28 COMPLETED, found {n_done}/{n_total}"
print(f"[VERIFIED] LIVE_SIM_P16_BIOELECTRIC_SUMMARY.csv: {n_done}/{n_total} COMPLETED (100%).")

# ---------------------------------------------------------------------------
# 2. Suite P16B: All-Atom Explicit POPC + KCl PME Electrostatics Analysis
# ---------------------------------------------------------------------------
P16B_COND_ORDER = [
    ("bare", 0.15, "Bare POPC (150 mM)"),
    ("neutral", 0.15, "Neutral Q=0 (150 mM)"),
    ("anionic", 0.15, "Anionic -40e (150 mM)"),
    ("anionic", 0.06, "Anionic -40e (60 mM)"),
    ("cationic", 0.15, "Cationic +40e (150 mM)"),
    ("cationic", 0.06, "Cationic +40e (60 mM)"),
]
COND_LABEL_MAP = {(c, i): lbl for c, i, lbl in P16B_COND_ORDER}

p16b_rows: list[dict[str, Any]] = []
p16b_profiles: dict[str, dict[str, Any]] = {}
p16b_block_samples: dict[str, dict[str, list[float]]] = {}  # condition -> metric -> 10 block values (5 per rep x 2 reps)

# Common interpolated z-grid for condition averaging: [-5.4, +5.4] nm in 217 points (0.05 nm resolution)
Z_COMMON = np.linspace(-5.4, 5.4, 217)

for job in manifest["jobs"]:
    if not job["job_id"].startswith("P16B"):
        continue
    jid = job["job_id"]
    jdir = CAMPAIGN_ROOT / "results" / jid
    rs = json.loads((jdir / "result_summary.json").read_text(encoding="utf-8"))
    am = np.load(jdir / "atom_charge_meta.npz")
    p = np.load(jdir / "pme_electrostatics_profiles.npz")

    cond = job["params"]["condensate_type"]
    ionic_m = float(job["params"]["ionic_M"])
    cond_label = COND_LABEL_MAP[(cond, ionic_m)]

    q_at, g_at = am["charges"].astype(float), am["groups"]
    n_atoms = int(q_at.size)
    n_popc = int(am["lipid_p_idx"].size)
    n_wat = int(np.sum(g_at == 1)) // 3
    n_k = int(np.sum(g_at == 2))
    n_cl = int(np.sum(g_at == 3))
    q_pep_e = float(np.sum(q_at[g_at == 4]))

    lz_all = p["lz_nm"].astype(float)
    n_fr, n_b = p["rho_total"].shape
    eq0 = n_fr // 2  # frames 100..199 = 10..20 ns equilibrated window
    mean_lz = float(np.mean(lz_all[eq0:]))
    std_lz = float(np.std(lz_all[eq0:], ddof=1))
    dz = mean_lz / n_b
    zg = np.linspace(-0.5 * mean_lz + 0.5 * dz, 0.5 * mean_lz - 0.5 * dz, n_b)

    ext_m = (zg >= -0.45 * mean_lz) & (zg <= -2.8)
    ext_idx = np.where(ext_m)[0]
    ext_sl = slice(int(ext_idx[0]), int(ext_idx[-1]) + 1)
    int_m = (zg >= 2.2) & (zg <= 4.4)
    core_m = np.abs(zg) <= 0.8

    # Equilibrated frame arrays (100, 200)
    rtot_eq = p["rho_total"][eq0:].astype(float)
    rlip_eq = p["rho_lipid"][eq0:].astype(float)
    rwat_eq = p["rho_water"][eq0:].astype(float)
    rk_eq = p["rho_K"][eq0:].astype(float)
    rcl_eq = p["rho_Cl"][eq0:].astype(float)
    rpep_eq = p["rho_peptide"][eq0:].astype(float)
    rion_eq = rk_eq + rcl_eq
    rsol_eq = rpep_eq + rion_eq  # strictly electroneutral solute + mobile ions subsystem

    # Full-trajectory time series (200 frames = 0.1..20.0 ns) of intracellular/extracellular [K+] and [Cl-]
    k_all_M = p["rho_K"].astype(float) / NA_NM3
    cl_all_M = -p["rho_Cl"].astype(float) / NA_NM3
    k_intra_t = np.mean(k_all_M[:, int_m], axis=1)
    cl_intra_t = np.mean(cl_all_M[:, int_m], axis=1)
    k_ext_t = np.mean(k_all_M[:, ext_m], axis=1)
    cl_ext_t = np.mean(cl_all_M[:, ext_m], axis=1)

    # Mean equilibrated densities
    rk_M_mean = np.mean(rk_eq, axis=0) / NA_NM3
    rcl_M_mean = -np.mean(rcl_eq, axis=0) / NA_NM3
    rpep_M_mean = np.mean(rpep_eq, axis=0) / NA_NM3
    rion_M_mean = np.mean(rion_eq, axis=0) / NA_NM3

    k_intra = float(np.mean(rk_M_mean[int_m]))
    k_ext = float(np.mean(rk_M_mean[ext_m]))
    cl_intra = float(np.mean(rcl_M_mean[int_m]))
    cl_ext = float(np.mean(rcl_M_mean[ext_m]))
    c_ext_mean = 0.5 * (k_ext + cl_ext)

    donnan_k = k_intra / max(1e-6, k_ext)
    donnan_cl = cl_intra / max(1e-6, cl_ext)
    donnan_prod = donnan_k * donnan_cl
    gamma_excl = math.sqrt(max(1e-6, donnan_prod))
    k_cl_ratio_intra = k_intra / max(1e-6, cl_intra)
    cl_k_ratio_intra = cl_intra / max(1e-6, k_intra)

    dv_k = -RT_F_MV * math.log(max(1e-6, donnan_k))
    dv_cl = +RT_F_MV * math.log(max(1e-6, donnan_cl))
    dv_sym = 0.5 * (dv_k + dv_cl)

    rho_pep_intra_M = float(np.mean(rpep_M_mean[int_m]))
    rho_ion_intra_M = float(np.mean(rion_M_mean[int_m]))
    neut_frac = (-rho_ion_intra_M / rho_pep_intra_M) if abs(rho_pep_intra_M) > 0.05 else float("nan")
    dv_donnan_theory_ext = RT_F_MV * math.asinh(rho_pep_intra_M / (2.0 * max(1e-4, c_ext_mean)))
    dv_donnan_theory_nom = RT_F_MV * math.asinh(rho_pep_intra_M / (2.0 * ionic_m))

    # Slab-boundary sensitivity for Nernst-Donnan
    def nd_for_slab(zlo: float, zhi: float) -> float:
        m = (zg >= zlo) & (zg <= zhi)
        ki = float(np.mean(rk_M_mean[m]))
        cli = float(np.mean(rcl_M_mean[m]))
        return 0.5 * (-RT_F_MV * math.log(max(1e-6, ki / k_ext)) + RT_F_MV * math.log(max(1e-6, cli / cl_ext)))

    dv_sym_25_42 = nd_for_slab(2.5, 4.2)
    dv_sym_28_40 = nd_for_slab(2.8, 4.0)

    # Equilibrated mean Poisson profiles: Direct and Periodic FFT
    phi_tot_dir, ef_tot_dir = double_poisson_direct(np.mean(rtot_eq, axis=0), dz, ext_sl)
    phi_lip_dir, _ = double_poisson_direct(np.mean(rlip_eq, axis=0), dz, ext_sl)
    phi_wat_dir, _ = double_poisson_direct(np.mean(rwat_eq, axis=0), dz, ext_sl)
    phi_ion_dir, _ = double_poisson_direct(np.mean(rion_eq, axis=0), dz, ext_sl)
    phi_pep_dir, _ = double_poisson_direct(np.mean(rpep_eq, axis=0), dz, ext_sl)
    phi_sol_dir, _ = double_poisson_direct(np.mean(rsol_eq, axis=0), dz, ext_sl)

    phi_tot_fft = double_poisson_fft(np.mean(rtot_eq, axis=0), mean_lz, ext_sl)
    phi_lip_fft = double_poisson_fft(np.mean(rlip_eq, axis=0), mean_lz, ext_sl)
    phi_wat_fft = double_poisson_fft(np.mean(rwat_eq, axis=0), mean_lz, ext_sl)
    phi_ion_fft = double_poisson_fft(np.mean(rion_eq, axis=0), mean_lz, ext_sl)
    phi_pep_fft = double_poisson_fft(np.mean(rpep_eq, axis=0), mean_lz, ext_sl)
    phi_sol_fft = double_poisson_fft(np.mean(rsol_eq, axis=0), mean_lz, ext_sl)

    # 5-block (2 ns each) block-bootstrap uncertainty over 10..20 ns
    n_blk = 5
    blk_dv_dir, blk_dv_fft, blk_core_dir, blk_core_fft = [], [], [], []
    blk_phi_lip_fft, blk_phi_wat_fft, blk_phi_sol_fft = [], [], []
    blk_dv_sym, blk_dv_k, blk_dv_cl, blk_ki, blk_cli, blk_dk, blk_dcl = [], [], [], [], [], [], []
    blk_phi_tot_fft_curves = []

    for b in range(n_blk):
        sl = slice(b * 20, (b + 1) * 20)
        b_lz = float(np.mean(lz_all[eq0 + b * 20 : eq0 + (b + 1) * 20]))
        b_dz = b_lz / n_b
        pd_b, _ = double_poisson_direct(np.mean(rtot_eq[sl], axis=0), b_dz, ext_sl)
        pf_b = double_poisson_fft(np.mean(rtot_eq[sl], axis=0), b_lz, ext_sl)
        pl_b = double_poisson_fft(np.mean(rlip_eq[sl], axis=0), b_lz, ext_sl)
        pw_b = double_poisson_fft(np.mean(rwat_eq[sl], axis=0), b_lz, ext_sl)
        ps_b = double_poisson_fft(np.mean(rsol_eq[sl], axis=0), b_lz, ext_sl)

        blk_dv_dir.append(float(np.mean(pd_b[int_m])))
        blk_dv_fft.append(float(np.mean(pf_b[int_m])))
        blk_core_dir.append(float(np.mean(pd_b[core_m])))
        blk_core_fft.append(float(np.mean(pf_b[core_m])))
        blk_phi_lip_fft.append(float(np.mean(pl_b[int_m])))
        blk_phi_wat_fft.append(float(np.mean(pw_b[int_m])))
        blk_phi_sol_fft.append(float(np.mean(ps_b[int_m])))
        blk_phi_tot_fft_curves.append(np.interp(Z_COMMON, zg, pf_b))

        ki_b = float(np.mean(rk_eq[sl][:, int_m]) / NA_NM3)
        ke_b = max(1e-5, float(np.mean(rk_eq[sl][:, ext_m]) / NA_NM3))
        cli_b = max(1e-5, float(-np.mean(rcl_eq[sl][:, int_m]) / NA_NM3))
        cle_b = max(1e-5, float(-np.mean(rcl_eq[sl][:, ext_m]) / NA_NM3))
        dk_b = ki_b / ke_b
        dcl_b = cli_b / cle_b
        dvk_b = -RT_F_MV * math.log(max(1e-5, dk_b))
        dvcl_b = +RT_F_MV * math.log(max(1e-5, dcl_b))
        blk_ki.append(ki_b)
        blk_cli.append(cli_b)
        blk_dk.append(dk_b)
        blk_dcl.append(dcl_b)
        blk_dv_k.append(dvk_b)
        blk_dv_cl.append(dvcl_b)
        blk_dv_sym.append(0.5 * (dvk_b + dvcl_b))

    _, sem_dv_dir, boot_dv_dir = block_bootstrap_sem(np.array(blk_dv_dir), n_blocks=n_blk)
    _, sem_dv_fft, boot_dv_fft = block_bootstrap_sem(np.array(blk_dv_fft), n_blocks=n_blk)
    _, sem_core_dir, _ = block_bootstrap_sem(np.array(blk_core_dir), n_blocks=n_blk)
    _, sem_core_fft, _ = block_bootstrap_sem(np.array(blk_core_fft), n_blocks=n_blk)
    _, sem_dv_sym, boot_dv_sym = block_bootstrap_sem(np.array(blk_dv_sym), n_blocks=n_blk)
    _, sem_dv_k, _ = block_bootstrap_sem(np.array(blk_dv_k), n_blocks=n_blk)
    _, sem_dv_cl, _ = block_bootstrap_sem(np.array(blk_dv_cl), n_blocks=n_blk)
    _, sem_ki, _ = block_bootstrap_sem(np.array(blk_ki), n_blocks=n_blk)
    _, sem_cli, _ = block_bootstrap_sem(np.array(blk_cli), n_blocks=n_blk)

    # Store condition-pooled 2-ns blocks (10 blocks per condition across 2 replicates)
    if cond_label not in p16b_block_samples:
        p16b_block_samples[cond_label] = {
            "dv_sym": [], "dv_k": [], "dv_cl": [], "dv_dir": [], "dv_fft": [],
            "core_dir": [], "core_fft": [], "ki": [], "cli": [], "dk": [], "dcl": [],
            "phi_sol_fft": [], "phi_wat_fft": [], "phi_lip_fft": [],
        }
    bs = p16b_block_samples[cond_label]
    bs["dv_sym"].extend(blk_dv_sym)
    bs["dv_k"].extend(blk_dv_k)
    bs["dv_cl"].extend(blk_dv_cl)
    bs["dv_dir"].extend(blk_dv_dir)
    bs["dv_fft"].extend(blk_dv_fft)
    bs["core_dir"].extend(blk_core_dir)
    bs["core_fft"].extend(blk_core_fft)
    bs["ki"].extend(blk_ki)
    bs["cli"].extend(blk_cli)
    bs["dk"].extend(blk_dk)
    bs["dcl"].extend(blk_dcl)
    bs["phi_sol_fft"].extend(blk_phi_sol_fft)
    bs["phi_wat_fft"].extend(blk_phi_wat_fft)
    bs["phi_lip_fft"].extend(blk_phi_lip_fft)

    p16b_rows.append({
        "job_id": jid,
        "condition": cond_label,
        "condensate_type": cond,
        "ionic_M": ionic_m,
        "n_atoms": n_atoms,
        "n_popc": n_popc,
        "n_water": n_wat,
        "n_K": n_k,
        "n_Cl": n_cl,
        "Q_peptide_e": round(q_pep_e, 1),
        "mean_lz_nm": round(mean_lz, 3),
        "std_lz_nm": round(std_lz, 3),
        "K_intra_M": round(k_intra, 4),
        "K_intra_blkSEM": round(sem_ki, 4),
        "K_ext_M": round(k_ext, 4),
        "Cl_intra_M": round(cl_intra, 4),
        "Cl_intra_blkSEM": round(sem_cli, 4),
        "Cl_ext_M": round(cl_ext, 4),
        "Donnan_K": round(donnan_k, 3),
        "Donnan_Cl": round(donnan_cl, 3),
        "Donnan_Product": round(donnan_prod, 3),
        "Gamma_ExclVol": round(gamma_excl, 3),
        "K_to_Cl_intra": round(k_cl_ratio_intra, 2),
        "Cl_to_K_intra": round(cl_k_ratio_intra, 2),
        "dV_Donnan_K_mV": round(dv_k, 2),
        "dV_Donnan_K_blkSEM": round(sem_dv_k, 2),
        "dV_Donnan_Cl_mV": round(dv_cl, 2),
        "dV_Donnan_Cl_blkSEM": round(sem_dv_cl, 2),
        "dV_Donnan_sym_mV": round(dv_sym, 2),
        "dV_Donnan_sym_blkSEM": round(sem_dv_sym, 2),
        "dV_Donnan_sym_bootSEM": round(boot_dv_sym, 2),
        "dV_Donnan_slab25_42_mV": round(dv_sym_25_42, 2),
        "dV_Donnan_slab28_40_mV": round(dv_sym_28_40, 2),
        "rho_pep_intra_M": round(rho_pep_intra_M, 4),
        "rho_ion_intra_M": round(rho_ion_intra_M, 4),
        "counterion_neut_frac": round(neut_frac, 4) if math.isfinite(neut_frac) else np.nan,
        "dV_Donnan_theory_ext_mV": round(dv_donnan_theory_ext, 2),
        "dV_Donnan_theory_nom_mV": round(dv_donnan_theory_nom, 2),
        "dV_PME_direct_mV": round(float(np.mean(phi_tot_dir[int_m])), 2),
        "dV_PME_direct_blkSEM": round(sem_dv_dir, 2),
        "dV_PME_direct_bootSEM": round(boot_dv_dir, 2),
        "phi_core_direct_mV": round(float(np.mean(phi_tot_dir[core_m])), 2),
        "phi_core_direct_blkSEM": round(sem_core_dir, 2),
        "dV_PME_FFT_mV": round(float(np.mean(phi_tot_fft[int_m])), 2),
        "dV_PME_FFT_blkSEM": round(sem_dv_fft, 2),
        "phi_core_FFT_mV": round(float(np.mean(phi_tot_fft[core_m])), 2),
        "phi_core_FFT_blkSEM": round(sem_core_fft, 2),
        "phi_lipid_FFT_intra_mV": round(float(np.mean(phi_lip_fft[int_m])), 1),
        "phi_water_FFT_intra_mV": round(float(np.mean(phi_wat_fft[int_m])), 1),
        "phi_solute_ions_FFT_intra_mV": round(float(np.mean(phi_sol_fft[int_m])), 1),
        "phi_peptide_dir_intra_mV": round(float(np.mean(phi_pep_dir[int_m])), 1),
        "phi_ions_dir_intra_mV": round(float(np.mean(phi_ion_dir[int_m])), 1),
        "phi_water_dir_intra_mV": round(float(np.mean(phi_wat_dir[int_m])), 1),
        "phi_lipid_dir_intra_mV": round(float(np.mean(phi_lip_dir[int_m])), 1),
        "elapsed_min": float(rs.get("elapsed_min", 0.0)),
    })

    # Interpolated z-profiles for plotting
    p16b_profiles[jid] = {
        "condition": cond_label,
        "z_nm": Z_COMMON.tolist(),
        "K_M": np.interp(Z_COMMON, zg, rk_M_mean).tolist(),
        "Cl_M": np.interp(Z_COMMON, zg, rcl_M_mean).tolist(),
        "rho_pep_M": np.interp(Z_COMMON, zg, rpep_M_mean).tolist(),
        "rho_lip_e_nm3": np.interp(Z_COMMON, zg, np.mean(rlip_eq, axis=0)).tolist(),
        "phi_tot_fft_mV": np.interp(Z_COMMON, zg, phi_tot_fft).tolist(),
        "phi_tot_dir_mV": np.interp(Z_COMMON, zg, phi_tot_dir).tolist(),
        "phi_lip_fft_mV": np.interp(Z_COMMON, zg, phi_lip_fft).tolist(),
        "phi_wat_fft_mV": np.interp(Z_COMMON, zg, phi_wat_fft).tolist(),
        "phi_sol_fft_mV": np.interp(Z_COMMON, zg, phi_sol_fft).tolist(),
        "time_ns": (np.arange(1, n_fr + 1) * 0.1).tolist(),
        "K_intra_t_M": k_intra_t.tolist(),
        "Cl_intra_t_M": cl_intra_t.tolist(),
        "K_ext_t_M": k_ext_t.tolist(),
        "Cl_ext_t_M": cl_ext_t.tolist(),
    }

df_p16b = pd.DataFrame(p16b_rows)
df_p16b.to_csv(TABLES_DIR / "Table1_P16B_AllAtom_PerJob_Metrics.csv", index=False)

# Build Table 2: Condition-level summary stats (n=2 replicates + pooled 10x2ns blocks)
cond_rows = []
for cond, ionic_m, lbl in P16B_COND_ORDER:
    sub = df_p16b[df_p16b["condition"] == lbl]
    bs = p16b_block_samples[lbl]
    row = {
        "condition": lbl,
        "condensate_type": cond,
        "ionic_M": ionic_m,
        "n_replicates": len(sub),
        "n_2ns_blocks": len(bs["dv_sym"]),
    }
    for col in [
        "K_intra_M", "Cl_intra_M", "Donnan_K", "Donnan_Cl", "K_to_Cl_intra", "Cl_to_K_intra",
        "dV_Donnan_K_mV", "dV_Donnan_Cl_mV", "dV_Donnan_sym_mV", "dV_Donnan_theory_ext_mV",
        "rho_pep_intra_M", "rho_ion_intra_M", "counterion_neut_frac",
        "dV_PME_direct_mV", "phi_core_direct_mV", "dV_PME_FFT_mV", "phi_core_FFT_mV",
        "phi_solute_ions_FFT_intra_mV", "phi_water_FFT_intra_mV", "phi_lipid_FFT_intra_mV",
    ]:
        vals = sub[col].dropna().to_numpy(dtype=float)
        row[f"{col}_mean"] = round(float(np.mean(vals)), 3) if vals.size else np.nan
        row[f"{col}_repSEM"] = round(float(np.std(vals, ddof=1) / math.sqrt(len(vals))), 3) if vals.size > 1 else np.nan
    row["dV_Donnan_sym_blkSEM_10blk"] = round(float(np.std(bs["dv_sym"], ddof=1) / math.sqrt(len(bs["dv_sym"]))), 3)
    row["dV_PME_direct_blkSEM_10blk"] = round(float(np.std(bs["dv_dir"], ddof=1) / math.sqrt(len(bs["dv_dir"]))), 3)
    row["dV_PME_FFT_blkSEM_10blk"] = round(float(np.std(bs["dv_fft"], ddof=1) / math.sqrt(len(bs["dv_fft"]))), 3)
    cond_rows.append(row)

df_p16b_cond = pd.DataFrame(cond_rows)
df_p16b_cond.to_csv(TABLES_DIR / "Table2_P16B_Condition_Summary_Stats.csv", index=False)

# ---------------------------------------------------------------------------
# 3. Suite P16A: CALVADOS-2 2D-PM Bioelectric Wetting Analysis
# ---------------------------------------------------------------------------
p16a_rows: list[dict[str, Any]] = []
p16a_profiles: dict[str, dict[str, Any]] = {}
p16a_seq_info: dict[str, dict[str, Any]] = {}

for job in manifest["jobs"]:
    if not job["job_id"].startswith("P16A"):
        continue
    jid = job["job_id"]
    jdir = CAMPAIGN_ROOT / "results" / jid
    rs = json.loads((jdir / "result_summary.json").read_text(encoding="utf-8"))
    znpz = np.load(jdir / "species_z_profiles.npz")
    params = job["params"]
    ionic_m = float(params["ionic_M"])
    focal = params["focal_species"]
    scaffold = params["scaffold_species"]
    lz_nm = float(znpz["lz_nm"])

    # Record sequence biophysical properties
    comp_summary = []
    for c in params["components"]:
        nm, sq = c["name"], c["sequence"]
        qs = np.array([residue_charge_hh(a) for a in sq], dtype=float)
        if not c.get("pm_anchored", False):
            qs[0] += 0.5
        qs[-1] -= 0.5
        if nm not in p16a_seq_info:
            p16a_seq_info[nm] = {
                "length": len(sq),
                "pm_anchored": bool(c.get("pm_anchored", False)),
                "Q_net": round(float(np.sum(qs)), 2),
                "Q_Nhalf": round(float(np.sum(qs[: len(sq) // 2])), 2),
                "Q_Chalf": round(float(np.sum(qs[len(sq) // 2 :])), 2),
                "n_KR": sum(1 for a in sq if a in "KR"),
                "n_DE": sum(1 for a in sq if a in "DE"),
                "n_pS": sum(1 for a in sq if a == "p"),
                "per_res_q": qs.tolist(),
            }
        comp_summary.append(f"{nm}({c['n_molecules']})")

    # Equilibrated second half: frames 50..99 (15..30 ns), 5 blocks of 10 frames (3 ns each)
    f_arr = znpz[focal].astype(float)
    q_arr = znpz["charge_e_nm3"].astype(float)
    n_fr = f_arr.shape[0]
    eq0 = n_fr // 2

    # Frame-by-frame metrics
    f_wet_t = np.sum(f_arr[:, :20], axis=1) / np.maximum(1e-8, np.sum(f_arr, axis=1))
    c_wet_t = np.mean(f_arr[:, 3:18], axis=1)
    c_dil_t = np.mean(f_arr[:, 45:68], axis=1)
    rho_q_t = np.mean(q_arr[:, 3:12], axis=1) / NA_NM3
    vd_t = RT_F_MV * np.arcsinh(rho_q_t / (2.0 * ionic_m))

    # 5-block stats over equilibrated half
    n_blk = 5
    blk_fw, blk_kp, blk_rhoq, blk_vd = [], [], [], []
    for b in range(n_blk):
        sl = slice(eq0 + b * 10, eq0 + (b + 1) * 10)
        mp = np.mean(f_arr[sl], axis=0)
        cw = float(np.mean(mp[3:18]))
        cd = float(np.mean(mp[45:68]))
        blk_kp.append(cw / max(0.02, cd))
        blk_fw.append(float(np.sum(mp[:20]) / max(1e-8, np.sum(mp))))
        rq = float(np.mean(q_arr[sl, 3:12])) / NA_NM3
        blk_rhoq.append(rq)
        blk_vd.append(RT_F_MV * math.asinh(rq / (2.0 * ionic_m)))

    _, sem_fw, _ = block_bootstrap_sem(np.array(blk_fw), n_blocks=n_blk)
    _, sem_kp, _ = block_bootstrap_sem(np.array(blk_kp), n_blocks=n_blk)
    _, sem_rhoq, _ = block_bootstrap_sem(np.array(blk_rhoq), n_blocks=n_blk)
    _, sem_vd, _ = block_bootstrap_sem(np.array(blk_vd), n_blocks=n_blk)

    # Categorize module
    if jid.startswith(("P16A_01", "P16A_02", "P16A_03", "P16A_04")):
        module = "M1_SYN1_Standalone"
    elif jid.startswith(("P16A_05", "P16A_06", "P16A_07", "P16A_08")):
        module = "M2_AKAP5_CaV12_PKA_Switch"
    elif jid.startswith(("P16A_09", "P16A_10", "P16A_11", "P16A_12")):
        module = "M3_Stargazin_SYN1_CaMKII_Switch"
    else:
        module = "M4_Bipolar_AKAP5_SYN1_SaltTitration"

    p16a_rows.append({
        "job_id": jid,
        "module": module,
        "components": " + ".join(comp_summary),
        "focal_species": focal,
        "scaffold_species": scaffold,
        "pm_sigma_e_nm2": float(params["pm_surface_charge_e_nm2"]),
        "ionic_M": ionic_m,
        "debye_length_nm": float(rs["debye_length_nm"]),
        "init_geometry": params["init_geometry"],
        "c_wet_focal_mg_mL": float(rs[f"c_wet_{focal}"]),
        "c_dil_focal_mg_mL": float(rs["c_dil_raw_focal_mg_mL"]),
        "Kp_focal": float(rs["Kp_focal"]),
        "Kp_blkSEM": round(sem_kp, 3),
        "f_wet20nm_focal": float(rs["f_wet20nm_focal"]),
        "f_wet_blkSEM": round(sem_fw, 4),
        "rho_q_wet_M": float(rs["rho_q_wet_M"]),
        "rho_q_blkSEM": round(sem_rhoq, 4),
        "donnan_Vm_est_mV": float(rs["donnan_Vm_est_mV"]),
        "donnan_Vm_blkSEM": round(sem_vd, 2),
        "f_wet_half1": round(float(np.mean(f_wet_t[:eq0])), 4),
        "f_wet_half2": round(float(np.mean(f_wet_t[eq0:])), 4),
        "elapsed_min": float(rs["elapsed_min"]),
        "blk_vd_list": blk_vd,
        "blk_kp_list": blk_kp,
        "blk_fw_list": blk_fw,
    })

    # Save profiles
    sp_profs = {}
    for c in params["components"]:
        nm = c["name"]
        sp_profs[nm] = np.mean(znpz[nm][eq0:].astype(float), axis=0).tolist()
    p16a_profiles[jid] = {
        "z_nm": (np.arange(72) + 0.5).tolist(),
        "charge_M": (np.mean(q_arr[eq0:], axis=0) / NA_NM3).tolist(),
        "charge_M_sem": (np.std(np.array([np.mean(q_arr[eq0 + b * 10 : eq0 + (b + 1) * 10], axis=0) / NA_NM3 for b in range(5)]), axis=0, ddof=1) / math.sqrt(5)).tolist(),
        "species_mg_mL": sp_profs,
        "time_ns": (np.arange(1, n_fr + 1) * 0.3).tolist(),
        "f_wet_t": f_wet_t.tolist(),
        "vd_t_mV": vd_t.tolist(),
    }

df_p16a = pd.DataFrame([{k: v for k, v in r.items() if not k.endswith("_list")} for r in p16a_rows])
df_p16a.to_csv(TABLES_DIR / "Table3_P16A_CG_Wetting_Bioelectric_Summary.csv", index=False)

# ---------------------------------------------------------------------------
# 4. Rigorous Statistical Hypothesis Tests (Table 4)
# ---------------------------------------------------------------------------
stat_tests: list[dict[str, Any]] = []

def add_welch_test(suite: str, name: str, metric: str, g1_label: str, v1: np.ndarray, g2_label: str, v2: np.ndarray, unit: str, basis: str) -> None:
    t_stat, p_val = stats.ttest_ind(v1, v2, equal_var=False)
    diff = float(np.mean(v1) - np.mean(v2))
    g_eff = hedges_g(v1, v2)
    stat_tests.append({
        "suite": suite,
        "hypothesis_test": name,
        "metric": metric,
        "unit": unit,
        "sample_basis": basis,
        "group_1": g1_label,
        "mean_1": round(float(np.mean(v1)), 3),
        "sem_1": round(float(np.std(v1, ddof=1) / math.sqrt(len(v1))), 3),
        "n_1": len(v1),
        "group_2": g2_label,
        "mean_2": round(float(np.mean(v2)), 3),
        "sem_2": round(float(np.std(v2, ddof=1) / math.sqrt(len(v2))), 3),
        "n_2": len(v2),
        "diff_1_minus_2": round(diff, 3),
        "welch_t": round(float(t_stat), 3),
        "p_value": float(f"{p_val:.3e}") if p_val < 0.001 else round(float(p_val), 4),
        "hedges_g": round(float(g_eff), 2) if math.isfinite(g_eff) else np.nan,
    })

# P16B Replicate-level (n=2 vs n=2) AND Block-level (n=10 vs n=10 independent 2-ns blocks) tests
ctrl_pool_rep = df_p16b[df_p16b["condensate_type"].isin(["bare", "neutral"])]["dV_Donnan_sym_mV"].to_numpy()
ctrl_pool_blk = np.array(p16b_block_samples["Bare POPC (150 mM)"]["dv_sym"] + p16b_block_samples["Neutral Q=0 (150 mM)"]["dv_sym"])

# One-way ANOVA across all 6 P16B conditions
anova_rep_groups = [df_p16b[df_p16b["condition"] == lbl]["dV_Donnan_sym_mV"].to_numpy() for _, _, lbl in P16B_COND_ORDER]
f_anova_rep, p_anova_rep = stats.f_oneway(*anova_rep_groups)
anova_blk_groups = [np.array(p16b_block_samples[lbl]["dv_sym"]) for _, _, lbl in P16B_COND_ORDER]
f_anova_blk, p_anova_blk = stats.f_oneway(*anova_blk_groups)

# Steric control falsification: Bare vs Neutral Q=0
add_welch_test("P16B", "Steric Control Falsification (Bare vs Neutral Q=0)", "dV_Donnan_sym",
               "Neutral Q=0 (150 mM)", df_p16b[df_p16b["condition"] == "Neutral Q=0 (150 mM)"]["dV_Donnan_sym_mV"].to_numpy(),
               "Bare POPC (150 mM)", df_p16b[df_p16b["condition"] == "Bare POPC (150 mM)"]["dV_Donnan_sym_mV"].to_numpy(),
               "mV", "Replicates (n=2 vs 2)")
add_welch_test("P16B", "Steric Control Falsification (Bare vs Neutral Q=0)", "dV_Donnan_sym",
               "Neutral Q=0 (150 mM)", np.array(p16b_block_samples["Neutral Q=0 (150 mM)"]["dv_sym"]),
               "Bare POPC (150 mM)", np.array(p16b_block_samples["Bare POPC (150 mM)"]["dv_sym"]),
               "mV", "2-ns Blocks (n=10 vs 10)")

# Anionic vs Controls (150 mM & 60 mM)
for lbl, name in [
    ("Anionic -40e (150 mM)", "Anionic -40e (150 mM) vs Pooled Controls"),
    ("Anionic -40e (60 mM)", "Anionic -40e (60 mM) vs Pooled Controls"),
    ("Cationic +40e (150 mM)", "Cationic +40e (150 mM) vs Pooled Controls"),
    ("Cationic +40e (60 mM)", "Cationic +40e (60 mM) vs Pooled Controls"),
]:
    add_welch_test("P16B", name, "dV_Donnan_sym",
                   lbl, df_p16b[df_p16b["condition"] == lbl]["dV_Donnan_sym_mV"].to_numpy(),
                   "Bare+Neutral Controls", ctrl_pool_rep, "mV", "Replicates (n=2 vs 4)")
    add_welch_test("P16B", name, "dV_Donnan_sym",
                   lbl, np.array(p16b_block_samples[lbl]["dv_sym"]),
                   "Bare+Neutral Controls", ctrl_pool_blk, "mV", "2-ns Blocks (n=10 vs 20)")

# Mirror Polarity Inversion: Cationic vs Anionic at 150 mM and 60 mM
for salt_str in ("150 mM", "60 mM"):
    c_lbl = f"Cationic +40e ({salt_str})"
    a_lbl = f"Anionic -40e ({salt_str})"
    add_welch_test("P16B", f"Mirror Polarity Inversion ({salt_str})", "dV_Donnan_sym",
                   c_lbl, df_p16b[df_p16b["condition"] == c_lbl]["dV_Donnan_sym_mV"].to_numpy(),
                   a_lbl, df_p16b[df_p16b["condition"] == a_lbl]["dV_Donnan_sym_mV"].to_numpy(),
                   "mV", "Replicates (n=2 vs 2)")
    add_welch_test("P16B", f"Mirror Polarity Inversion ({salt_str})", "dV_Donnan_sym",
                   c_lbl, np.array(p16b_block_samples[c_lbl]["dv_sym"]),
                   a_lbl, np.array(p16b_block_samples[a_lbl]["dv_sym"]),
                   "mV", "2-ns Blocks (n=10 vs 10)")

# Low-salt amplification (60 mM vs 150 mM)
add_welch_test("P16B", "Low-Salt Amplification (Anionic 60 vs 150 mM)", "dV_Donnan_sym",
               "Anionic -40e (60 mM)", np.array(p16b_block_samples["Anionic -40e (60 mM)"]["dv_sym"]),
               "Anionic -40e (150 mM)", np.array(p16b_block_samples["Anionic -40e (150 mM)"]["dv_sym"]),
               "mV", "2-ns Blocks (n=10 vs 10)")
add_welch_test("P16B", "Low-Salt Amplification (Cationic 60 vs 150 mM)", "dV_Donnan_sym",
               "Cationic +40e (60 mM)", np.array(p16b_block_samples["Cationic +40e (60 mM)"]["dv_sym"]),
               "Cationic +40e (150 mM)", np.array(p16b_block_samples["Cationic +40e (150 mM)"]["dv_sym"]),
               "mV", "2-ns Blocks (n=10 vs 10)")

# Raw PME direct dVm & Bilayer Core Dipole Swing at 60 mM
add_welch_test("P16B", "Raw PME Direct dVm Swing (Cationic vs Anionic 60 mM)", "dV_PME_direct",
               "Cationic +40e (60 mM)", df_p16b[df_p16b["condition"] == "Cationic +40e (60 mM)"]["dV_PME_direct_mV"].to_numpy(),
               "Anionic -40e (60 mM)", df_p16b[df_p16b["condition"] == "Anionic -40e (60 mM)"]["dV_PME_direct_mV"].to_numpy(),
               "mV", "Replicates (n=2 vs 2)")
add_welch_test("P16B", "Bilayer Core Dipole Shift (Cationic vs Anionic 60 mM)", "phi_core_direct",
               "Cationic +40e (60 mM)", df_p16b[df_p16b["condition"] == "Cationic +40e (60 mM)"]["phi_core_direct_mV"].to_numpy(),
               "Anionic -40e (60 mM)", df_p16b[df_p16b["condition"] == "Anionic -40e (60 mM)"]["phi_core_direct_mV"].to_numpy(),
               "mV", "Replicates (n=2 vs 2)")

# Electroneutral FFT Solute+Ions and Water Dipole Response (Cationic vs Anionic 60 mM)
add_welch_test("P16B", "FFT Water Dipole Screening Response (Anionic vs Cationic 60 mM)", "phi_water_FFT",
               "Anionic -40e (60 mM)", np.array(p16b_block_samples["Anionic -40e (60 mM)"]["phi_wat_fft"]),
               "Cationic +40e (60 mM)", np.array(p16b_block_samples["Cationic +40e (60 mM)"]["phi_wat_fft"]),
               "mV", "2-ns Blocks (n=10 vs 10)")

# Suite P16A block-level tests (5 blocks x 3 ns per trajectory)
p16a_by_id = {r["job_id"]: r for r in p16a_rows}
add_welch_test("P16A", "PKA Polarity Flip at 150 mM (CaV1.2_6pS vs WT)", "donnan_Vm_est",
               "AKAP5+CaV12_6pS (150 mM)", np.array(p16a_by_id["P16A_07_AKAP5_CaV12_6pS_PKABurst_150mM_slab"]["blk_vd_list"]),
               "AKAP5+CaV12_WT (150 mM)", np.array(p16a_by_id["P16A_05_AKAP5_CaV12_AnionicBattery_150mM_slab"]["blk_vd_list"]),
               "mV", "3-ns Blocks (n=5 vs 5)")
add_welch_test("P16A", "PKA Polarity Flip at 60 mM (CaV1.2_6pS vs WT)", "donnan_Vm_est",
               "AKAP5+CaV12_6pS (60 mM)", np.array(p16a_by_id["P16A_08_AKAP5_CaV12_6pS_PKABurst_60mM_slab"]["blk_vd_list"]),
               "AKAP5+CaV12_WT (60 mM)", np.array(p16a_by_id["P16A_06_AKAP5_CaV12_AnionicBattery_60mM_slab"]["blk_vd_list"]),
               "mV", "3-ns Blocks (n=5 vs 5)")
add_welch_test("P16A", "CaMKII Stargazin 9pS Charge-Flip Potential (150 mM)", "donnan_Vm_est",
               "Stargazin_9pS+SYN1 (150 mM)", np.array(p16a_by_id["P16A_11_Stargazin_9pS_ChargeFlip_SYN1_150mM_slab"]["blk_vd_list"]),
               "Stargazin_WT+SYN1 (150 mM)", np.array(p16a_by_id["P16A_09_Stargazin_WT_SYN1_CationicPM_150mM_slab"]["blk_vd_list"]),
               "mV", "3-ns Blocks (n=5 vs 5)")
add_welch_test("P16A", "CaMKII Stargazin 9pS SYN1 Recruitment Kp (150 mM)", "Kp_SYN1",
               "Stargazin_9pS+SYN1 (150 mM)", np.array(p16a_by_id["P16A_11_Stargazin_9pS_ChargeFlip_SYN1_150mM_slab"]["blk_kp_list"]),
               "Stargazin_WT+SYN1 (150 mM)", np.array(p16a_by_id["P16A_09_Stargazin_WT_SYN1_CationicPM_150mM_slab"]["blk_kp_list"]),
               "ratio", "3-ns Blocks (n=5 vs 5)")
add_welch_test("P16A", "CaMKII Stargazin 9pS Low-Salt SYN1 Recruitment Kp (60 vs 150 mM)", "Kp_SYN1",
               "Stargazin_9pS+SYN1 (60 mM)", np.array(p16a_by_id["P16A_12_Stargazin_9pS_ChargeFlip_SYN1_60mM_slab"]["blk_kp_list"]),
               "Stargazin_9pS+SYN1 (150 mM)", np.array(p16a_by_id["P16A_11_Stargazin_9pS_ChargeFlip_SYN1_150mM_slab"]["blk_kp_list"]),
               "ratio", "3-ns Blocks (n=5 vs 5)")
add_welch_test("P16A", "Bipolar Salt Titration (60 mM vs 300 mM)", "donnan_Vm_est",
               "Bipolar AKAP5+SYN1 (60 mM)", np.array(p16a_by_id["P16A_15_Bipolar_AKAP5_vs_SYN1_60mM_slab"]["blk_vd_list"]),
               "Bipolar AKAP5+SYN1 (300 mM)", np.array(p16a_by_id["P16A_16_Bipolar_AKAP5_vs_SYN1_300mM_slab"]["blk_vd_list"]),
               "mV", "3-ns Blocks (n=5 vs 5)")

# Linear regression: Measured Nernst-Donnan vs Analytical Donnan Theory across all 12 P16B jobs
reg_x = df_p16b["dV_Donnan_theory_ext_mV"].to_numpy()
reg_y = df_p16b["dV_Donnan_sym_mV"].to_numpy()
lin_res = stats.linregress(reg_x, reg_y)

df_stats = pd.DataFrame(stat_tests)
df_stats.to_csv(TABLES_DIR / "Table4_Statistical_Hypothesis_Tests.csv", index=False)

# ---------------------------------------------------------------------------
# 5. Biophysical Projection onto Voltage-Gated Ion Channels (Table 5)
#    Exact Frankenhaeuser-Hodgkin / Hille Surface-Potential Coupling:
#      V_core = V_m + alpha * dV_in  =>  V_1/2^app = V_1/2^0 - alpha * dV_in
# ---------------------------------------------------------------------------
CHANNELS = [
    {"channel": "Nav1.6 (SCN8A)", "v_half_mV": -30.0, "k_mV": 5.5, "v_probe_mV": -40.0, "v_inact_half_mV": -62.0, "k_inact_mV": 6.5, "z_app": round(RT_F_MV / 5.5, 2)},
    {"channel": "CaV1.2 (CACNA1C)", "v_half_mV": -12.0, "k_mV": 6.2, "v_probe_mV": -25.0, "v_inact_half_mV": np.nan, "k_inact_mV": np.nan, "z_app": round(RT_F_MV / 6.2, 2)},
    {"channel": "KCNH1 (Eag1)", "v_half_mV": +5.0, "k_mV": 12.0, "v_probe_mV": -20.0, "v_inact_half_mV": np.nan, "k_inact_mV": np.nan, "z_app": round(RT_F_MV / 12.0, 2)},
]

# Scenarios: all 6 P16B batteries + 2 P16A phospho-switches
SCENARIOS = [
    ("P16B: Bare POPC (150 mM)", float(df_p16b_cond.loc[df_p16b_cond["condition"] == "Bare POPC (150 mM)", "dV_Donnan_sym_mV_mean"].iloc[0])),
    ("P16B: Neutral Q=0 (150 mM)", float(df_p16b_cond.loc[df_p16b_cond["condition"] == "Neutral Q=0 (150 mM)", "dV_Donnan_sym_mV_mean"].iloc[0])),
    ("P16B: Anionic -40e (150 mM)", float(df_p16b_cond.loc[df_p16b_cond["condition"] == "Anionic -40e (150 mM)", "dV_Donnan_sym_mV_mean"].iloc[0])),
    ("P16B: Anionic -40e (60 mM)", float(df_p16b_cond.loc[df_p16b_cond["condition"] == "Anionic -40e (60 mM)", "dV_Donnan_sym_mV_mean"].iloc[0])),
    ("P16B: Cationic +40e (150 mM)", float(df_p16b_cond.loc[df_p16b_cond["condition"] == "Cationic +40e (150 mM)", "dV_Donnan_sym_mV_mean"].iloc[0])),
    ("P16B: Cationic +40e (60 mM)", float(df_p16b_cond.loc[df_p16b_cond["condition"] == "Cationic +40e (60 mM)", "dV_Donnan_sym_mV_mean"].iloc[0])),
    ("P16A: PKA CaV1.2_6pS Switch (150 mM)", -4.52),
    ("P16A: PKA CaV1.2_6pS Switch (60 mM)", -10.91),
    ("P16A: CaMKII Stargazin_9pS Switch (150 mM)", -10.07),
]

gating_rows = []
for ch in CHANNELS:
    v0, k, v_probe = ch["v_half_mV"], ch["k_mV"], ch["v_probe_mV"]
    p_base = float(boltzmann_p_open(np.array([v_probe]), v0, k)[0])
    for scen_name, dv_in in SCENARIOS:
        for alpha in (0.25, 0.50, 1.00):
            dv_half = -alpha * dv_in  # exact Frankenhaeuser-Hodgkin sign: negative inner potential shifts V_1/2 RIGHT (+), positive shifts LEFT (-)
            v_half_app = v0 + dv_half
            p_shifted = float(boltzmann_p_open(np.array([v_probe]), v_half_app, k)[0])
            fold_p = p_shifted / max(1e-9, p_base)
            # Energy shift for gating charge z_app: ddG = z_app * F * dV_half (kJ/mol)
            ddg_kj = ch["z_app"] * F_FARADAY * (dv_half * 1e-3) / 1000.0
            row = {
                "channel": ch["channel"],
                "z_app_e": ch["z_app"],
                "V_half_bare_mV": v0,
                "k_slope_mV": k,
                "V_probe_mV": v_probe,
                "scenario": scen_name,
                "dV_inner_surface_mV": round(dv_in, 2),
                "coupling_alpha": alpha,
                "delta_V_half_mV": round(dv_half, 2),
                "V_half_shifted_mV": round(v_half_app, 2),
                "P_open_bare_at_probe": round(p_base, 5),
                "P_open_shifted_at_probe": round(p_shifted, 5),
                "P_open_fold_change": round(fold_p, 3),
                "ddG_gating_kJ_mol": round(ddg_kj, 2),
            }
            if math.isfinite(ch["v_inact_half_mV"]):
                vh_inact = ch["v_inact_half_mV"] + dv_half
                h_base = float(boltzmann_p_open(np.array([-65.0]), ch["v_inact_half_mV"], ch["k_inact_mV"], inactivation=True)[0])
                h_shift = float(boltzmann_p_open(np.array([-65.0]), vh_inact, ch["k_inact_mV"], inactivation=True)[0])
                row["Nav16_h_avail_at_m65mV"] = round(h_shift, 4)
                row["Nav16_h_avail_fold_at_m65mV"] = round(h_shift / max(1e-9, h_base), 3)
            gating_rows.append(row)

df_gating = pd.DataFrame(gating_rows)
df_gating.to_csv(TABLES_DIR / "Table5_IonChannel_Boltzmann_Gating_Projections.csv", index=False)

# ---------------------------------------------------------------------------
# 6. Export Master JSON Bundle for Figure & Deck Builders
# ---------------------------------------------------------------------------
master_bundle = {
    "meta": {
        "campaign": "Sim_P16_Bioelectric_Condensate_Batteries_Membranes",
        "jobs_completed": n_done,
        "jobs_total": n_total,
        "temperature_K": TEMP_K,
        "RT_F_mV": round(RT_F_MV, 4),
    },
    "anova_p16b_dv_sym": {
        "replicates_F": round(float(f_anova_rep), 2),
        "replicates_p": float(f"{p_anova_rep:.3e}"),
        "blocks_F": round(float(f_anova_blk), 2),
        "blocks_p": float(f"{p_anova_blk:.3e}"),
    },
    "donnan_theory_regression": {
        "slope": round(float(lin_res.slope), 4),
        "intercept_mV": round(float(lin_res.intercept), 3),
        "r_value": round(float(lin_res.rvalue), 4),
        "r_squared": round(float(lin_res.rvalue ** 2), 4),
        "p_value": float(f"{lin_res.pvalue:.3e}"),
        "stderr_slope": round(float(lin_res.stderr), 4),
    },
    "p16b_per_job": p16b_rows,
    "p16b_condition_summary": cond_rows,
    "p16b_profiles": p16b_profiles,
    "p16b_block_samples": p16b_block_samples,
    "p16a_per_job": [{k: v for k, v in r.items() if not k.endswith("_list")} for r in p16a_rows],
    "p16a_profiles": p16a_profiles,
    "p16a_seq_info": p16a_seq_info,
    "stat_tests": stat_tests,
    "channels": CHANNELS,
}
(TABLES_DIR / "P16_Master_Analysis_Results.json").write_text(json.dumps(master_bundle, indent=2), encoding="utf-8")

# Print concise executive verification summary
print("\n=== MASTER ANALYSIS COMPLETE ===")
print(f"P16B One-Way ANOVA (Replicates n=2x6): F = {f_anova_rep:.2f}, p = {p_anova_rep:.3e}")
print(f"P16B One-Way ANOVA (2-ns Blocks n=10x6): F = {f_anova_blk:.2f}, p = {p_anova_blk:.3e}")
print(f"Analytical Donnan Theory Fit (12 jobs): slope = {lin_res.slope:.3f} +/- {lin_res.stderr:.3f}, intercept = {lin_res.intercept:+.2f} mV, R^2 = {lin_res.rvalue**2:.4f}, p = {lin_res.pvalue:.3e}")
print("\nP16B Condition Means (dV_Donnan_sym +/- repSEM [mV]):")
for r in cond_rows:
    print(f"  {r['condition']:26s} | dV_sym={r['dV_Donnan_sym_mV_mean']:+6.2f} +/- {r['dV_Donnan_sym_mV_repSEM']:4.2f} mV (blkSEM={r['dV_Donnan_sym_blkSEM_10blk']:.2f}) | "
          f"Ki={r['K_intra_M_mean']:.3f}M Cli={r['Cl_intra_M_mean']:.3f}M | "
          f"dV_dir={r['dV_PME_direct_mV_mean']:+7.1f} core={r['phi_core_direct_mV_mean']:6.1f} | "
          f"FFT_sol={r['phi_solute_ions_FFT_intra_mV_mean']:+7.0f} FFT_wat={r['phi_water_FFT_intra_mV_mean']:+7.0f}")
print("\nSaved 5 CSV tables + master JSON to:", TABLES_DIR)
