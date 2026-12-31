#!/usr/bin/env python3
r"""Turnkey Multi-GPU Distributed Simulation Runner for Project 23 (Sim_P23):
Bioelectric Condensate Batteries v2 — Embedded S4 Voltage-Sensor Domain (4G7V Ci-VSP VSD) Coupling (24 Jobs):
  - Suite P22A (12 x 30 ns Exact-lambda_D Membrane-Wetted CG):
      Channel-proximal multi-component Donnan charge-density titration (Nav1.6+AKAP5, CFTR 9pS, HCN2)
      across 150 -> 100 -> 60 mM KCl and physiological vs PIP2-enriched inner leaflet (-0.20 vs -0.40 e/nm^2).
  - Suite P22B (12 x 25 ns All-Atom Explicit POPC Bilayer + Embedded 4G7V Chain S S1-S4 VSD PME, uniform n=3):
      Directly embeds the 136-aa S1-S4 voltage-sensor domain (R223/R226/R229/R232 + F161 charge-transfer plug)
      into a ~7.6x7.6x12.0 nm POPC bilayer (100 mM KCl) wetted on the intracellular face by:
        (1) Bare Membrane + VSD Control (n=3),
        (2) Neutral Q=0 Condensate + VSD Control (n=3),
        (3) Anionic -40e Condensate Battery + VSD (n=3),
        (4) Cationic +40e Condensate Battery + VSD (n=3).
      Simultaneously measures exact PME double-Poisson Delta_Vm (mV), K+/Cl- Donnan ratios, AND direct S4
      gating-charge (R223/R226/R229/R232 CZ) vertical displacement Delta_z_S4 relative to bilayer midplane
      and the internal F161 hydrophobic plug (Angstroms) + S4 helix tilt angle!
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
import platform as py_platform
import shutil
import signal
import socket
import sys
import time
import traceback
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np

_DLL_HANDLES: list[Any] = []


def _register_windows_cuda_dlls() -> None:
    if sys.platform != "win32":
        return
    cand_bins: list[Path] = []
    try:
        import nvidia  # type: ignore
        for root in getattr(nvidia, "__path__", []):
            for p in Path(root).rglob("bin"):
                if p.is_dir():
                    cand_bins.append(p.resolve())
    except ImportError:
        pass
    for sp in sys.path:
        nv_dir = Path(sp) / "nvidia"
        if nv_dir.is_dir():
            for p in nv_dir.rglob("bin"):
                rp = p.resolve()
                if rp not in cand_bins:
                    cand_bins.append(rp)
    cuda_env = os.environ.get("CUDA_PATH", "")
    if cuda_env and (Path(cuda_env) / "bin").is_dir():
        rp = (Path(cuda_env) / "bin").resolve()
        if rp not in cand_bins:
            cand_bins.append(rp)
    if cand_bins:
        os.environ["PATH"] = os.pathsep.join(str(p) for p in cand_bins) + os.pathsep + os.environ.get("PATH", "")
        if hasattr(os, "add_dll_directory"):
            for p in cand_bins:
                try:
                    _DLL_HANDLES.append(os.add_dll_directory(str(p)))
                except OSError:
                    pass


_register_windows_cuda_dlls()

ROOT = Path(__file__).resolve().parent
MANIFEST_PATH = ROOT / "p23_manifest.json"
ASSETS_PDB_DIR = ROOT / "assets" / "pdbs"
CLAIMS_DIR = ROOT / "claims"
RESULTS_DIR = ROOT / "results"
LOGS_DIR = ROOT / "logs"
SUMMARY_CSV = ROOT / "LIVE_SIM_P23_NAV16_R1617Q_SUMMARY.csv"
LOCAL_CACHE = Path(os.environ.get("USERPROFILE", str(Path.home()))) / ".sim_p23_nav16_r1617q_local_work"

STOP_REQUESTED = False


def compute_physical_k_dh(temp_k: float, ionic_m: float) -> tuple[float, float, float]:
    """Exact CALVADOS-2 Debye-Huckel parameters (1 L = 10^24 nm^3 -> 1 M = 0.602214076 nm^-3)."""
    eps_r = 5321.0 / temp_k + 233.76 - 0.9297 * temp_k + 0.001417 * temp_k**2 - 8.292e-7 * temp_k**3
    bjerrum = 1.602176634e-19**2 / (4.0 * math.pi * 8.8541878128e-12 * eps_r * 1.380649e-23 * temp_k) * 1e9
    k_dh = math.sqrt(8.0 * math.pi * bjerrum * ionic_m * 6.02214076e23 * 1e-24)
    felec = 138.935458 / eps_r
    return k_dh, felec, 1.0 / k_dh


def assert_physical_debye_calibration() -> None:
    _, _, ld_150 = compute_physical_k_dh(310.15, 0.15)
    _, _, ld_060 = compute_physical_k_dh(310.15, 0.06)
    assert 0.74 < ld_150 < 0.82, f"Debye calibration FAILED at 150 mM: lambda_D={ld_150:.4f} nm"
    assert 1.18 < ld_060 < 1.28, f"Debye calibration FAILED at 60 mM: lambda_D={ld_060:.4f} nm"


def _handle_sigint(signum: int, frame: Any) -> None:
    global STOP_REQUESTED
    STOP_REQUESTED = True
    print("\n[Signal] Graceful stop requested — saving checkpoint and syncing to Z:...", flush=True)


signal.signal(signal.SIGINT, _handle_sigint)

CALVADOS2_AA: dict[str, tuple[float, float, float]] = {
    "A": (0.504, 0.337, 71.08), "R": (0.656, 0.730, 156.19), "N": (0.568, 0.371, 114.10),
    "D": (0.558, 0.092, 115.09), "C": (0.548, 0.562, 103.14), "Q": (0.602, 0.393, 128.13),
    "E": (0.592, 0.071, 129.12), "G": (0.450, 0.706, 57.05), "H": (0.608, 0.409, 137.14),
    "I": (0.618, 0.513, 113.16), "L": (0.618, 0.555, 113.16), "K": (0.636, 0.138, 128.17),
    "M": (0.618, 0.517, 131.20), "F": (0.636, 0.891, 147.18), "P": (0.556, 0.347, 97.12),
    "S": (0.518, 0.447, 87.08), "T": (0.562, 0.267, 101.11), "W": (0.678, 0.993, 186.21),
    "Y": (0.646, 0.951, 163.18), "V": (0.586, 0.293, 99.13), "p": (0.560, 0.200, 167.08),
    # Precision SCN8A / Nav1.6 anti-seizure 2-bead pharmacophores
    "c": (0.580, 0.580, 133.8),  # Cenobamate (cc -> Q=0, MW 267.7)
    "y": (0.580, 0.680, 126.1),  # Phenytoin (yy -> Q=0, MW 252.3)
    "g": (0.600, 0.750, 182.2),  # GS967 persistent-Na+ blocker (gg -> Q=0, MW 364.3)
    "x": (0.600, 0.760, 194.2),  # Prax-562 / Relutrigine (xx -> Q=0, MW 388.4)
    "b": (0.620, 0.800, 212.2),  # NBI-921352 selective Nav1.6 blocker (bb -> Q=0, MW 424.4)
    "l": (0.570, 0.540, 117.2),  # Lidocaine cation control (ll -> Q=+1, +0.5/bead)
}


def residue_charge_hh(aa: str, ph: float) -> float:
    if aa == "l":
        return +0.5
    if aa in ("c", "y", "g", "x", "b"):
        return 0.0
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


_CACHED_GPU_TARGET: tuple[str, dict[str, str], str] | None = None


def resolve_openmm_platform(requested: str, device_str: str) -> tuple[Any, dict[str, str], str]:
    global _CACHED_GPU_TARGET
    import openmm

    if _CACHED_GPU_TARGET is not None and requested == "AUTO_GPU":
        pname, props, _ = _CACHED_GPU_TARGET
        return openmm.Platform.getPlatformByName(pname), dict(props), pname
    try:
        openmm.Platform.loadPluginsFromDirectory(openmm.Platform.getDefaultPluginsDirectory())
    except Exception:
        pass
    avail = [openmm.Platform.getPlatform(i).getName() for i in range(openmm.Platform.getNumPlatforms())]

    def _probe(pname: str, props: dict[str, str]) -> str | None:
        try:
            sys_t = openmm.System()
            sys_t.addParticle(12.0)
            integ_t = openmm.VerletIntegrator(0.001)
            plat_t = openmm.Platform.getPlatformByName(pname)
            ctx_t = openmm.Context(sys_t, integ_t, plat_t, props)
            dev_desc = pname
            for k in ("CudaDeviceName", "OpenCLDeviceName", "DeviceName"):
                if k in ctx_t.getPlatform().getPropertyNames():
                    dev_desc = f"{pname} ({ctx_t.getPlatform().getPropertyValue(ctx_t, k)})"
                    break
            del ctx_t, integ_t, sys_t
            return dev_desc
        except Exception:
            return None

    candidates: list[tuple[str, dict[str, str]]] = []
    if requested in ("AUTO_GPU", "CUDA") and "CUDA" in avail:
        candidates.append(("CUDA", {"DeviceIndex": str(device_str), "Precision": "mixed"}))
    if requested in ("AUTO_GPU", "OpenCL") and "OpenCL" in avail:
        candidates.append(("OpenCL", {"Precision": "mixed"}))
        for pidx in ("0", "1", "2"):
            candidates.append(("OpenCL", {"OpenCLPlatformIndex": pidx, "DeviceIndex": str(device_str), "Precision": "mixed"}))
    if requested == "CPU" and "CPU" in avail:
        candidates.append(("CPU", {}))
    if requested == "Reference" and "Reference" in avail:
        candidates.append(("Reference", {}))

    for pname, props in candidates:
        desc = _probe(pname, props)
        if desc is not None:
            if requested == "AUTO_GPU":
                _CACHED_GPU_TARGET = (pname, dict(props), desc)
            return openmm.Platform.getPlatformByName(pname), dict(props), pname
    raise RuntimeError(f"Refusing silent CPU fallback: requested={requested}, available={avail}.")


def sync_dir_with_retry(src_dir: Path, dst_dir: Path) -> None:
    if not src_dir.is_dir():
        return
    dst_dir.mkdir(parents=True, exist_ok=True)
    for item in src_dir.iterdir():
        if item.name.endswith((".tmp", ".sync_tmp")):
            continue
        target = dst_dir / item.name
        if item.is_file():
            if target.is_file():
                try:
                    s_st, t_st = item.stat(), target.stat()
                    if s_st.st_size == t_st.st_size and abs(s_st.st_mtime - t_st.st_mtime) < 1.0:
                        continue
                except OSError:
                    pass
            for attempt in range(5):
                try:
                    tmp_t = target.with_suffix(target.suffix + ".sync_tmp")
                    shutil.copy2(item, tmp_t)
                    os.replace(tmp_t, target)
                    break
                except OSError:
                    if attempt == 4:
                        raise
                    time.sleep(0.4 * (attempt + 1))


def _build_helical_offsets(n_beads: int, radius_nm: float = 0.65, z_rise: float = 0.052) -> np.ndarray:
    if n_beads <= 1:
        return np.zeros((max(1, n_beads), 3), dtype=float)
    d_xy = math.sqrt(max(0.01, 0.38**2 - z_rise**2))
    d_th = 2.0 * math.asin(min(0.95, d_xy / (2.0 * radius_nm)))
    idx = np.arange(n_beads, dtype=float)
    ang = idx * d_th
    return np.column_stack([radius_nm * np.cos(ang), radius_nm * np.sin(ang), (idx - 0.5 * (n_beads - 1)) * z_rise])


# =============================================================================
# ENGINE 1 (Suite P22A): Exact-lambda_D 2D Membrane-Wetted Channel CG
# =============================================================================
def run_p23_calvados_job(job: dict[str, Any], local_dir: Path, z_dir: Path, worker_id: str, plat_req: str, dev_idx: str, override_steps: int | None = None) -> dict[str, Any]:
    import openmm
    from openmm import app, unit as u

    assert_physical_debye_calibration()
    params = job["params"]
    components: list[dict[str, Any]] = params["components"]
    focal_species = params.get("focal_species", components[-1]["name"])
    pm_surface_charge_e_nm2 = float(params.get("pm_surface_charge_e_nm2", -0.20))
    temp_k = float(params.get("temperature_K", 310.15))
    ph = float(params.get("pH", 7.4))
    ionic_m = float(params.get("ionic_M", 0.15))
    init_geom = params.get("init_geometry", "slab")
    box_nm = [float(x) for x in params.get("box_nm", [22.0, 22.0, 72.0])]
    steps_total = int(override_steps if override_steps is not None else params.get("steps", 3000000))
    save_every = min(steps_total, max(5, int(params.get("save_every", 30000))))
    seed = int(params.get("seed", 22001))
    params_sha = hashlib.sha256(json.dumps(params, sort_keys=True).encode("utf-8")).hexdigest()[:16]

    k_dh, felec, lambda_d_nm = compute_physical_k_dh(temp_k, ionic_m)
    platform, prop, plat_used = resolve_openmm_platform(plat_req, dev_idx)
    if override_steps is None and not (z_dir / "restart.chk").is_file() and not (z_dir / "progress.json").is_file():
        shutil.rmtree(local_dir, ignore_errors=True)
    local_dir.mkdir(parents=True, exist_ok=True)
    if override_steps is None and z_dir.is_dir():
        sync_dir_with_retry(z_dir, local_dir)

    sys_xml = local_dir / "system.xml"
    init_npy = local_dir / "initial_positions_nm.npy"
    meta_json = local_dir / "particles.json"
    chk_path = local_dir / "restart.chk"
    prog_json = local_dir / "progress.json"
    npz_path = local_dir / "species_z_profiles.npz"
    rng = np.random.default_rng(seed)

    if not sys_xml.is_file() or not init_npy.is_file():
        pm_specs, cyto_specs = [], []
        max_len = 1
        for comp in components:
            nm, sq, n_m = comp["name"], comp["sequence"], int(comp["n_molecules"])
            max_len = max(max_len, len(sq))
            for _ in range(n_m):
                (pm_specs if bool(comp.get("pm_anchored", False)) else cyto_specs).append((nm, sq))
        rng.shuffle(pm_specs)
        rng.shuffle(cyto_specs)

        cell_xy = 2.6
        cell_z = max(3.2, max_len * 0.055 + 2.2)
        if pm_specs:
            nx_m = max(4, int(math.ceil(math.sqrt(len(pm_specs)))))
            ny_m = max(4, int(math.ceil(len(pm_specs) / nx_m)))
            box_nm[0] = max(box_nm[0], nx_m * 2.8 + 1.0)
            box_nm[1] = max(box_nm[1], ny_m * 2.8 + 1.0)
        box_nm[2] = max(box_nm[2], 72.0)

        system = openmm.System()
        system.setDefaultPeriodicBoxVectors(openmm.Vec3(box_nm[0], 0.0, 0.0), openmm.Vec3(0.0, box_nm[1], 0.0), openmm.Vec3(0.0, 0.0, box_nm[2]))
        bond_f = openmm.HarmonicBondForce()
        bond_f.setUsesPeriodicBoundaryConditions(True)
        pm_tether_f = openmm.CustomExternalForce("0.5 * k_pm * (z - z_pm)^2")
        pm_tether_f.addGlobalParameter("k_pm", 250.0)
        pm_tether_f.addPerParticleParameter("z_pm")

        wall_z = 3.0
        mem_elec_pref = 2.0 * math.pi * felec * pm_surface_charge_e_nm2 / k_dh
        mem_wall_f = openmm.CustomExternalForce(
            "step(z_w - z)*500.0*(z_w - z)^2 + step(z - z_top)*500.0*(z - z_top)^2 + "
            "mem_pref * q_m * exp(-kappa_m * max(0.0, z - z_w))"
        )
        mem_wall_f.addGlobalParameter("z_w", wall_z)
        mem_wall_f.addGlobalParameter("z_top", box_nm[2] - 2.0)
        mem_wall_f.addGlobalParameter("mem_pref", mem_elec_pref)
        mem_wall_f.addGlobalParameter("kappa_m", k_dh)
        mem_wall_f.addPerParticleParameter("q_m")

        eps_lj = 0.8368
        dh_shift = math.exp(-k_dh * 4.0) / 4.0
        nb_expr = (
            "u_ah + u_dh; "
            "u_ah = step(rc_lj - r) * select(step(r - 2^(1/6)*s), "
            "4*eps*l*((s/r)^12 - (s/r)^6 - ah_shift), "
            "4*eps*((s/r)^12 - (s/r)^6 - l*ah_shift) + eps*(1 - l)); "
            "ah_shift = (s/rc_lj)^12 - (s/rc_lj)^6; "
            "s = 0.5*(s1 + s2); l = 0.5*(l1 + l2); "
            "u_dh = felec*q1*q2*(exp(-kappa*r)/r - dh_shift)"
        )
        nb_f = openmm.CustomNonbondedForce(nb_expr)
        for gnm, gval in [("eps", eps_lj), ("rc_lj", 2.0), ("felec", felec), ("kappa", k_dh), ("dh_shift", dh_shift)]:
            nb_f.addGlobalParameter(gnm, gval)
        for pnm in ("s", "l", "q"):
            nb_f.addPerParticleParameter(pnm)
        nb_f.setNonbondedMethod(openmm.CustomNonbondedForce.CutoffPeriodic)
        nb_f.setCutoffDistance(4.0)

        positions, species_labels, masses_da, charges_e = [], [], [], []
        if pm_specs:
            nx_m = max(4, int(math.ceil(math.sqrt(len(pm_specs)))))
            ny_m = max(4, int(math.ceil(len(pm_specs) / nx_m)))
            dx_m, dy_m = box_nm[0] / nx_m, box_nm[1] / ny_m
            m_slots = [np.array([(ix + 0.5) * dx_m, (iy + 0.5) * dy_m, wall_z + 0.4]) for ix in range(nx_m) for iy in range(ny_m)]
            m_perm = rng.permutation(len(m_slots))[: len(pm_specs)]
            for i, (nm, sq) in enumerate(pm_specs):
                anchor = m_slots[int(m_perm[i])]
                h_loc = _build_helical_offsets(len(sq), radius_nm=0.60, z_rise=0.048)
                h_loc = h_loc - h_loc[0]
                h_loc[:, 2] = np.abs(h_loc[:, 2])
                prev_idx = None
                for ri, aa in enumerate(sq):
                    sig, lam0, m_da = CALVADOS2_AA.get(aa, CALVADOS2_AA["S"])
                    qv = residue_charge_hh(aa, ph) - (0.5 if ri == len(sq) - 1 else 0.0)
                    pi = system.addParticle(m_da)
                    nb_f.addParticle([sig, lam0, qv])
                    mem_wall_f.addParticle(pi, [qv])
                    positions.append(anchor + h_loc[ri])
                    species_labels.append(nm)
                    masses_da.append(m_da)
                    charges_e.append(qv)
                    if ri == 0:
                        pm_tether_f.addParticle(pi, [wall_z + 0.4])
                    if prev_idx is not None:
                        bond_f.addBond(prev_idx, pi, 0.38, 8033.0)
                        nb_f.addExclusion(prev_idx, pi)
                    prev_idx = pi

        if cyto_specs:
            nx = max(3, int(math.floor(box_nm[0] / cell_xy)))
            ny = max(3, int(math.floor(box_nm[1] / cell_xy)))
            dx, dy = box_nm[0] / nx, box_nm[1] / ny
            nz_need = max(1, int(math.ceil(len(cyto_specs) / float(nx * ny))))
            z_start = wall_z + (12.0 if pm_specs else 2.5)
            zs = np.linspace(z_start, min(box_nm[2] - 8.0, z_start + max(2.0, (nz_need - 1) * cell_z)), nz_need) if init_geom == "slab" else np.linspace(wall_z + 14.0, box_nm[2] - 8.0, nz_need)
            c_slots = [np.array([(ix + 0.5) * dx, (iy + 0.5) * dy, float(zc)]) for zc in zs for ix in range(nx) for iy in range(ny)]
            c_perm = rng.permutation(len(c_slots))[: len(cyto_specs)]
            for i, (nm, sq) in enumerate(cyto_specs):
                center = c_slots[int(c_perm[i])]
                h_loc = _build_helical_offsets(len(sq), radius_nm=0.68)
                prev_idx = None
                for ri, aa in enumerate(sq):
                    sig, lam0, m_da = CALVADOS2_AA.get(aa, CALVADOS2_AA["S"])
                    qv = residue_charge_hh(aa, ph) + (0.5 if ri == 0 else 0.0) - (0.5 if ri == len(sq) - 1 else 0.0)
                    pi = system.addParticle(m_da)
                    nb_f.addParticle([sig, lam0, qv])
                    mem_wall_f.addParticle(pi, [qv])
                    positions.append(center + h_loc[ri])
                    species_labels.append(nm)
                    masses_da.append(m_da)
                    charges_e.append(qv)
                    if prev_idx is not None:
                        bond_f.addBond(prev_idx, pi, 0.38, 8033.0)
                        nb_f.addExclusion(prev_idx, pi)
                    prev_idx = pi

        system.addForce(bond_f)
        system.addForce(nb_f)
        system.addForce(mem_wall_f)
        if pm_tether_f.getNumParticles() > 0:
            system.addForce(pm_tether_f)

        pos_arr = np.asarray(positions, dtype=np.float64)
        np.save(init_npy, pos_arr.astype(np.float32))
        meta_json.write_text(json.dumps({"species": species_labels, "masses_da": masses_da, "charges_e": charges_e, "box_nm": box_nm}), encoding="utf-8")
        sys_xml.write_text(openmm.XmlSerializer.serialize(system), encoding="utf-8")
    else:
        system = openmm.XmlSerializer.deserialize(sys_xml.read_text(encoding="utf-8"))
        pos_arr = np.load(init_npy).astype(np.float64)
        mdata = json.loads(meta_json.read_text(encoding="utf-8"))
        species_labels, masses_da, charges_e, box_nm = mdata["species"], mdata["masses_da"], mdata["charges_e"], [float(x) for x in mdata["box_nm"]]

    top = app.Topology()
    ch = top.addChain("A")
    elem_c = app.Element.getBySymbol("C")
    for idx in range(system.getNumParticles()):
        top.addAtom("CA", elem_c, top.addResidue("CG", ch, str(idx + 1)))

    integ = openmm.LangevinMiddleIntegrator(temp_k * u.kelvin, 0.005 / u.picosecond, 0.01 * u.picosecond)
    integ.setRandomNumberSeed(seed)
    sim = app.Simulation(top, system, integ, platform, prop)

    unique_species = list(dict.fromkeys(c["name"] for c in components))
    sp_arr, mass_arr, q_arr = np.asarray(species_labels), np.asarray(masses_da, dtype=float), np.asarray(charges_e, dtype=float)
    z_bins, done_steps = 72, 0
    sp_hists: dict[str, list[np.ndarray]] = {nm: [] for nm in unique_species}
    q_hist_list: list[np.ndarray] = []

    if chk_path.is_file() and prog_json.is_file() and npz_path.is_file():
        done_steps = int(json.loads(prog_json.read_text(encoding="utf-8")).get("done_steps", 0))
        sim.loadCheckpoint(str(chk_path))
        old_z = np.load(npz_path)
        for nm in unique_species:
            if nm in old_z.files:
                sp_hists[nm] = list(old_z[nm])
        if "charge_e_nm3" in old_z.files:
            q_hist_list = list(old_z["charge_e_nm3"])
    else:
        sim.context.setPositions(pos_arr * u.nanometer)
        sim.minimizeEnergy(tolerance=25.0 * u.kilojoules_per_mole / u.nanometer, maxIterations=800 if override_steps is None else 40)
        sim.context.setVelocitiesToTemperature(temp_k * u.kelvin, seed)
        sim.saveCheckpoint(str(chk_path))

    t0 = time.perf_counter()
    while done_steps < steps_total:
        if STOP_REQUESTED:
            sim.saveCheckpoint(str(chk_path))
            np.savez_compressed(npz_path, lz_nm=box_nm[2], charge_e_nm3=np.asarray(q_hist_list), **{nm: np.asarray(v) for nm, v in sp_hists.items() if v})
            prog_json.write_text(json.dumps({"done_steps": done_steps, "total_steps": steps_total, "pct": round(100.0 * done_steps / steps_total, 1), "updated_epoch": round(time.time(), 1)}), encoding="utf-8")
            if override_steps is None:
                sync_dir_with_retry(local_dir, z_dir)
            return {"status": "INTERRUPTED", "done_steps": done_steps}

        chunk = min(save_every, steps_total - done_steps)
        sim.step(chunk)
        done_steps += chunk
        st = sim.context.getState(getPositions=True, getEnergy=True, enforcePeriodicBox=True)
        ep = st.getPotentialEnergy().value_in_unit(u.kilojoules_per_mole)
        pos_nm = st.getPositions(asNumpy=True).value_in_unit(u.nanometer)
        if not math.isfinite(ep) or not np.isfinite(pos_nm).all():
            raise RuntimeError(f"Non-finite CG state at step {done_steps}")

        lx, ly, lz = [float(st.getPeriodicBoxVectors(asNumpy=True).value_in_unit(u.nanometer)[i, i]) for i in range(3)]
        z_vals = np.clip(pos_nm[:, 2], 0.0, lz - 1e-6)
        bin_vol_nm3 = lx * ly * (lz / z_bins)
        bin_vol_ml = bin_vol_nm3 * 1e-21
        for nm in unique_species:
            msk = sp_arr == nm
            h_da, _ = np.histogram(z_vals[msk], bins=z_bins, range=(0.0, lz), weights=mass_arr[msk])
            sp_hists[nm].append(((h_da / 6.02214076e23) * 1000.0 / bin_vol_ml).astype(np.float32))
        hq, _ = np.histogram(z_vals, bins=z_bins, range=(0.0, lz), weights=q_arr)
        q_hist_list.append((hq / bin_vol_nm3).astype(np.float32))

        sim.saveCheckpoint(str(chk_path))
        prog_json.write_text(json.dumps({"done_steps": done_steps, "total_steps": steps_total, "pct": round(100.0 * done_steps / steps_total, 1), "potential_kJ_mol": round(ep, 1), "debye_length_nm": round(lambda_d_nm, 4), "updated_epoch": round(time.time(), 1)}, indent=2), encoding="utf-8")
        if (done_steps // save_every) % 10 == 0 or done_steps == steps_total:
            np.savez_compressed(npz_path, lz_nm=box_nm[2], charge_e_nm3=np.asarray(q_hist_list), **{nm: np.asarray(v) for nm, v in sp_hists.items()})
            if override_steps is None:
                sync_dir_with_retry(local_dir, z_dir)
                touch_claim(job["job_id"], worker_id, round(100.0 * done_steps / steps_total, 1))
            print(f"   [P23CG {100.0*done_steps/steps_total:5.1f}%] {done_steps:,}/{steps_total:,} | Ep={ep:,.0f} | ld={lambda_d_nm:.4f} nm", flush=True)

    np.savez_compressed(npz_path, lz_nm=box_nm[2], charge_e_nm3=np.asarray(q_hist_list), **{nm: np.asarray(v) for nm, v in sp_hists.items()})
    wet_sl, dil_sl = slice(3, 18), slice(45, 68)
    metrics_out: dict[str, Any] = {}
    for nm in unique_species:
        arr = np.asarray(sp_hists[nm], dtype=float)
        eq = arr[max(0, len(arr) // 2) :]
        mean_p = np.mean(eq, axis=0)
        c_wet, c_dil_raw = float(np.mean(mean_p[wet_sl])), float(np.mean(mean_p[dil_sl]))
        kp = c_wet / max(0.02, c_dil_raw)
        f_wet = float(np.sum(mean_p[:20]) / max(1e-8, np.sum(mean_p)))
        metrics_out[f"c_wet_{nm}"] = round(c_wet, 3)
        metrics_out[f"c_dil_raw_{nm}"] = round(c_dil_raw, 4)
        metrics_out[f"f_wet20nm_{nm}"] = round(f_wet, 4)
        metrics_out[f"Kp_{nm}"] = round(kp, 3)
        if nm == focal_species:
            metrics_out["focal_species"] = focal_species
            metrics_out["Kp_focal"] = round(kp, 3)
            metrics_out["c_dil_raw_focal_mg_mL"] = round(c_dil_raw, 4)
            metrics_out["f_wet20nm_focal"] = round(f_wet, 4)

    q_eq = np.mean(np.asarray(q_hist_list[max(0, len(q_hist_list) // 2) :], dtype=float), axis=0)
    rho_q_wet_M = float(np.mean(q_eq[3:12])) / 0.602214076
    donnan_mv = (8.314462618 * temp_k / 96485.33212) * 1000.0 * math.asinh(rho_q_wet_M / (2.0 * ionic_m))
    if override_steps is None:
        sync_dir_with_retry(local_dir, z_dir)
    return {
        "status": "COMPLETED", "platform": plat_used, "particle_count": int(system.getNumParticles()),
        "ionic_M": round(ionic_m, 3), "debye_length_nm": round(lambda_d_nm, 4), "init_geometry": init_geom,
        "pm_surface_charge_e_nm2": pm_surface_charge_e_nm2, "rho_q_wet_M": round(rho_q_wet_M, 4),
        "donnan_Vm_est_mV": round(donnan_mv, 2), "params_sha256": params_sha,
        "elapsed_min": round((time.perf_counter() - t0) / 60.0, 2), **metrics_out,
    }


# =============================================================================
# ENGINE 2 (Suite P22B): All-Atom POPC Bilayer + Embedded 4G7V S1-S4 VSD PME
# =============================================================================
def _build_embedded_vsd_and_wetting_system(
    vsd_pdb: Path,
    pep_template_pdb: Path,
    out_pdb: Path,
    mut_seq12: list[str] | None,
    vsd_mutations: list[str] | None = None,
    z_layer_nm: float = 3.6,
) -> None:
    """Align Human Nav1.6 (8FHD Chain A 1515..1645, DIV S1-S4) with S4 R1617->R1629 along +Z at z=0, plus optional 4 wetting peptides."""
    from pdbfixer import PDBFixer
    import openmm
    import openmm.app as app
    from openmm import unit as u

    # 1. Extract 8FHD Chain A 1515..1645 (Human Nav1.6 DIV S1-S4, 131 aa, ZERO gaps!)
    raw_vsd = out_pdb.parent / "_vsd_8fhd_DIV_raw.pdb"
    v_lines = []
    for l in vsd_pdb.read_text(encoding="utf-8", errors="ignore").splitlines():
        if l.startswith("ENDMDL"):
            break
        if l.startswith("ATOM  ") and len(l) > 26 and l[21] == "A" and 1515 <= int(l[22:26]) <= 1645:
            v_lines.append(l)
    v_lines.extend(["TER", "END"])
    raw_vsd.write_text("\n".join(v_lines) + "\n", encoding="utf-8")

    vfix = PDBFixer(filename=str(raw_vsd))
    vfix.findNonstandardResidues()
    vfix.replaceNonstandardResidues()
    vfix.removeHeterogens(keepWater=False)
    if vsd_mutations:
        vfix.applyMutations(vsd_mutations, "A")
    vfix.findMissingResidues()
    vfix.missingResidues = {}
    vfix.findMissingAtoms()
    vfix.addMissingAtoms()
    vfix.addMissingHydrogens(7.4)

    vpos_nm = np.array([[p.x, p.y, p.z] for p in vfix.positions.value_in_unit(u.nanometer)], dtype=float)
    ca_top, ca_bot = None, None
    for a in vfix.topology.atoms():
        if a.name == "CA":
            rn = int(a.residue.id)
            if rn == 1617:
                ca_top = vpos_nm[a.index]
            elif rn == 1629:
                ca_bot = vpos_nm[a.index]
    assert ca_top is not None and ca_bot is not None, "Missing DIV S4 1617/1629 CA in 8FHD"

    # Rotate so S4 axis (R1617 extracellular -> R1629 intracellular) aligns exactly with +Z
    uz = ca_bot - ca_top
    uz /= np.linalg.norm(uz)
    ref = np.array([1.0, 0.0, 0.0]) if abs(uz[0]) < 0.8 else np.array([0.0, 1.0, 0.0])
    ux = np.cross(ref, uz)
    ux /= np.linalg.norm(ux)
    uy = np.cross(uz, ux)
    R_vsd = np.vstack([ux, uy, uz])  # rows map to new X, Y, Z
    if np.linalg.det(R_vsd) < 0:
        R_vsd[0] *= -1.0

    vpos_rot = (vpos_nm - vpos_nm.mean(axis=0)) @ R_vsd.T
    # Center hydropathy/TM core on z=0 using CA atoms
    ca_all = [a.index for a in vfix.topology.atoms() if a.name == "CA"]
    vpos_rot[:, 2] -= float(np.mean(vpos_rot[ca_all, 2]))

    # Ensure Chain ID is explicitly "S"
    for ch in vfix.topology.chains():
        ch.id = "S"
    mod = app.Modeller(vfix.topology, u.Quantity([openmm.Vec3(float(p[0]), float(p[1]), float(p[2])) for p in vpos_rot], u.nanometer))

    # 2. Optional 4 wetting 12-mer peptides on 2x2 ring at z = +3.6 nm (Chains P, Q, R, T)
    if mut_seq12 is not None:
        raw_h = out_pdb.parent / "_helix12_raw.pdb"
        h_lines = []
        for l in pep_template_pdb.read_text(encoding="utf-8", errors="ignore").splitlines():
            if l.startswith("ENDMDL"):
                break
            if l.startswith("ATOM  ") and l[21] == "A" and 6 <= int(l[22:26]) <= 17:
                h_lines.append(l)
        h_lines.extend(["TER", "END"])
        raw_h.write_text("\n".join(h_lines) + "\n", encoding="utf-8")

        pfix = PDBFixer(filename=str(raw_h))
        pfix.findMissingResidues()
        pfix.missingResidues = {}
        if mut_seq12:
            pfix.applyMutations(mut_seq12, "A")
        pfix.findMissingAtoms()
        pfix.addMissingAtoms()
        pfix.addMissingHydrogens(7.4)

        ppos = np.array([[p.x, p.y, p.z] for p in pfix.positions.value_in_unit(u.nanometer)], dtype=float)
        ppos -= ppos.mean(axis=0)
        _, _, vt = np.linalg.svd(ppos)
        Rp = vt
        if np.linalg.det(Rp) < 0:
            Rp[2] *= -1.0
        ppos_flat = ppos @ Rp.T

        offsets = [
            ("P", np.array([-1.05, -1.05, z_layer_nm])),
            ("Q", np.array([+1.05, -1.05, z_layer_nm])),
            ("R", np.array([-1.05, +1.05, z_layer_nm])),
            ("T", np.array([+1.05, +1.05, z_layer_nm])),
        ]
        for cid, off in offsets:
            # Copy topology with distinct chain ID
            ptop = app.Topology()
            pch = ptop.addChain(cid)
            amap = {}
            for res in pfix.topology.residues():
                nres = ptop.addResidue(res.name, pch, res.id)
                for a in res.atoms():
                    amap[a] = ptop.addAtom(a.name, a.element, nres)
            for a1, a2 in pfix.topology.bonds():
                ptop.addBond(amap[a1], amap[a2])
            shifted = [openmm.Vec3(float(p[0] + off[0]), float(p[1] + off[1]), float(p[2] + off[2])) for p in ppos_flat]
            mod.add(ptop, u.Quantity(shifted, u.nanometer))

    # 3. Two central Z-anchor waters at (0, 0, +/-4.8) nm -> compact single-tile ~6.4x6.4x11.6 nm POPC bilayer (~55k atoms)!
    w_top = app.Topology()
    w_ch = w_top.addChain("Z")
    w_pos = []
    for wx, wy, wz in [(0.0, 0.0, +4.8), (0.0, 0.0, -4.8)]:
        wr = w_top.addResidue("HOH", w_ch)
        aO = w_top.addAtom("O", app.Element.getBySymbol("O"), wr)
        aH1 = w_top.addAtom("H1", app.Element.getBySymbol("H"), wr)
        aH2 = w_top.addAtom("H2", app.Element.getBySymbol("H"), wr)
        w_top.addBond(aO, aH1)
        w_top.addBond(aO, aH2)
        w_pos.extend([openmm.Vec3(wx, wy, wz), openmm.Vec3(wx + 0.095, wy, wz), openmm.Vec3(wx - 0.024, wy + 0.092, wz)])
    mod.add(w_top, u.Quantity(w_pos, u.nanometer))

    with out_pdb.open("w", encoding="utf-8") as fh:
        app.PDBFile.writeFile(mod.topology, mod.positions, fh, keepIds=True)


def _double_poisson_phi_mv(rho_e_nm3: np.ndarray, dz_nm: float, ext_slice: slice) -> tuple[np.ndarray, float]:
    e_over_eps0_mv_nm = 18095.128
    rho = rho_e_nm3 - np.mean(rho_e_nm3)
    e_field = np.cumsum(rho) * dz_nm * e_over_eps0_mv_nm
    e_field -= np.mean(e_field[ext_slice])
    phi = -np.cumsum(e_field) * dz_nm
    phi -= np.mean(phi[ext_slice])
    return phi, float(np.mean(phi[ext_slice]))


def run_p23_nav16_vsd_bilayer_pme_job(job: dict[str, Any], local_dir: Path, z_dir: Path, worker_id: str, plat_req: str, dev_idx: str, override_steps: int | None = None) -> dict[str, Any]:
    import openmm
    from openmm import app, unit as u

    params = job["params"]
    cond_type = params["condensate_type"]  # bare, neutral, anionic, cationic
    mut_seq12 = params.get("mutations_12mer")
    vsd_mutations = params.get("vsd_mutations")
    temp_k = float(params.get("temperature_K", 310.15))
    ionic_m = float(params.get("ionic_M", 0.10))
    steps_total = int(override_steps if override_steps is not None else params.get("steps", 12500000))  # 25 ns @ 2 fs
    save_every = min(steps_total, max(5, int(params.get("save_every", 50000))))
    seed = int(params.get("seed", 22101))

    platform, prop, plat_used = resolve_openmm_platform(plat_req, dev_idx)
    if override_steps is None and not (z_dir / "restart.chk").is_file() and not (z_dir / "progress.json").is_file():
        shutil.rmtree(local_dir, ignore_errors=True)
    local_dir.mkdir(parents=True, exist_ok=True)
    if override_steps is None and z_dir.is_dir():
        sync_dir_with_retry(z_dir, local_dir)

    sys_xml = local_dir / "system.xml"
    solv_pdb = local_dir / "solvated_vsd_bilayer.pdb"
    atom_meta = local_dir / "atom_vsd_meta.npz"
    chk_path = local_dir / "restart.chk"
    prog_json = local_dir / "progress.json"
    phi_npz = local_dir / "pme_electrostatics_profiles.npz"
    s4_npz = local_dir / "vsd_s4_gating_trajectory.npz"

    if not sys_xml.is_file() or not solv_pdb.is_file():
        ff = app.ForceField("amber14-all.xml", "amber14/tip3pfb.xml")
        pre_pdb = local_dir / "vsd_and_peptides_pre.pdb"
        _build_embedded_vsd_and_wetting_system(ASSETS_PDB_DIR / "8FHD.pdb", ASSETS_PDB_DIR / "2VXD.pdb", pre_pdb, mut_seq12, vsd_mutations=vsd_mutations, z_layer_nm=3.6)
        p_in = app.PDBFile(str(pre_pdb))
        mod = app.Modeller(p_in.topology, p_in.positions)

        mod.addMembrane(
            ff,
            lipidType="POPC",
            membraneCenterZ=0.0 * u.nanometer,
            minimumPadding=1.0 * u.nanometer,
            positiveIon="K+",
            negativeIon="Cl-",
            ionicStrength=ionic_m * u.molar,
        )

        system = ff.createSystem(
            mod.topology,
            nonbondedMethod=app.PME,
            nonbondedCutoff=1.0 * u.nanometer,
            constraints=app.HBonds,
            hydrogenMass=1.5 * u.amu,
        )

        # Flat-bottom z-restraint ONLY on wetting condensate peptides (Chains P, Q, R, T); embedded VSD Chain S is 100% FREE!
        ca_pep = [a.index for a in mod.topology.atoms() if a.name == "CA" and a.residue.chain.id in ("P", "Q", "R", "T")]
        if ca_pep:
            fb_z = openmm.CustomExternalForce("0.5*k_fb*(max(0.0, z_lo - z)^2 + max(0.0, z - z_hi)^2)")
            fb_z.addGlobalParameter("k_fb", 250.0)
            fb_z.addGlobalParameter("z_lo", 2.6)
            fb_z.addGlobalParameter("z_hi", 4.6)
            for idx in ca_pep:
                fb_z.addParticle(idx, [])
            system.addForce(fb_z)

        system.addForce(openmm.MonteCarloMembraneBarostat(
            1.0 * u.bar, 0.0 * u.bar * u.nanometer, temp_k * u.kelvin,
            openmm.MonteCarloMembraneBarostat.XYIsotropic,
            openmm.MonteCarloMembraneBarostat.ZFree,
            25,
        ))

        with solv_pdb.open("w", encoding="utf-8") as fh:
            app.PDBFile.writeFile(mod.topology, mod.positions, fh, keepIds=True)
        sys_xml.write_text(openmm.XmlSerializer.serialize(system), encoding="utf-8")

        # Atom groups: 0=lipid, 1=water, 2=K+, 3=Cl-, 4=wetting_peptide, 5=VSD_Chain_S
        nb_force = next(system.getForce(i) for i in range(system.getNumForces()) if isinstance(system.getForce(i), openmm.NonbondedForce))
        n_at = system.getNumParticles()
        charges = np.zeros(n_at, dtype=np.float32)
        groups = np.zeros(n_at, dtype=np.int8)
        lipid_p_idx, vsd_ca_idx = [], []
        s4_cz_map: dict[int, int] = {}
        s4_ca_map: dict[int, int] = {}
        f161_ca_idx = -1
        for a in mod.topology.atoms():
            q, _, _ = nb_force.getParticleParameters(a.index)
            charges[a.index] = float(q.value_in_unit(u.elementary_charge))
            rn = a.residue.name.upper()
            cid = a.residue.chain.id
            sym = a.element.symbol if a.element is not None else ""
            if sym == "K" or rn in ("K", "K+", "POT"):
                groups[a.index] = 2
            elif sym == "Cl" or rn in ("CL", "CL-", "CLA"):
                groups[a.index] = 3
            elif rn in ("HOH", "WAT", "TIP3"):
                groups[a.index] = 1
            elif rn in ("POP", "POPC", "PC", "PA", "OL"):
                groups[a.index] = 0
                if a.name in ("P", "P31"):
                    lipid_p_idx.append(a.index)
            elif cid == "S":
                groups[a.index] = 5
                rnum = int(a.residue.id)
                if a.name == "CA":
                    vsd_ca_idx.append(a.index)
                    if rnum in (1617, 1620, 1623, 1626, 1629):
                        s4_ca_map[rnum] = a.index
                    if rnum == 1561:
                        f161_ca_idx = a.index
                elif (a.name == "CZ" and rnum in (1620, 1623, 1626, 1629)) or (rnum == 1617 and a.name in ("CZ", "CD")):
                    s4_cz_map[rnum] = a.index
            else:
                groups[a.index] = 4

        assert len(s4_cz_map) == 5 and len(s4_ca_map) == 5 and f161_ca_idx >= 0, f"Missing Nav1.6 DIV S4/F1561 atoms: {s4_cz_map}, {f161_ca_idx}"
        np.savez_compressed(
            atom_meta,
            charges=charges, groups=groups, lipid_p_idx=np.asarray(lipid_p_idx, dtype=np.int32),
            vsd_ca_idx=np.asarray(vsd_ca_idx, dtype=np.int32),
            s4_cz_idx=np.asarray([s4_cz_map[r] for r in (1617, 1620, 1623, 1626, 1629)], dtype=np.int32),
            s4_ca_idx=np.asarray([s4_ca_map[r] for r in (1617, 1620, 1623, 1626, 1629)], dtype=np.int32),
            f161_ca_idx=np.asarray([f161_ca_idx], dtype=np.int32),
        )
    else:
        system = openmm.XmlSerializer.deserialize(sys_xml.read_text(encoding="utf-8"))

    pdb_obj = app.PDBFile(str(solv_pdb))
    am = np.load(atom_meta)
    charges, groups = am["charges"].astype(np.float64), am["groups"]
    lipid_p_idx, vsd_ca_idx = am["lipid_p_idx"], am["vsd_ca_idx"]
    s4_cz_idx, s4_ca_idx, f161_ca_idx = am["s4_cz_idx"], am["s4_ca_idx"], int(am["f161_ca_idx"][0])

    baro_force = next((system.getForce(i) for i in range(system.getNumForces()) if isinstance(system.getForce(i), openmm.MonteCarloMembraneBarostat)), None)
    integ = openmm.LangevinMiddleIntegrator(temp_k * u.kelvin, 1.0 / u.picosecond, 0.002 * u.picosecond)
    integ.setRandomNumberSeed(seed)
    sim = app.Simulation(pdb_obj.topology, system, integ, platform, prop)

    n_bins, done_steps = 200, 0
    rho_tot_frames, rho_lip_frames, rho_wat_frames, rho_k_frames, rho_cl_frames, rho_pep_frames, rho_vsd_frames = [], [], [], [], [], [], []
    lz_frames, s4_cz_z_frames, s4_ca_z_frames, f161_z_frames, s4_tilt_frames, vsd_ca_frames = [], [], [], [], [], []

    if chk_path.is_file() and prog_json.is_file() and phi_npz.is_file() and s4_npz.is_file():
        done_steps = int(json.loads(prog_json.read_text(encoding="utf-8")).get("done_steps", 0))
        sim.loadCheckpoint(str(chk_path))
        old = np.load(phi_npz)
        rho_tot_frames, rho_lip_frames, rho_wat_frames = list(old["rho_total"]), list(old["rho_lipid"]), list(old["rho_water"])
        rho_k_frames, rho_cl_frames, rho_pep_frames, rho_vsd_frames = list(old["rho_K"]), list(old["rho_Cl"]), list(old["rho_peptide"]), list(old["rho_vsd"])
        lz_frames = list(old["lz_nm"])
        os4 = np.load(s4_npz)
        s4_cz_z_frames, s4_ca_z_frames, f161_z_frames = list(os4["s4_cz_z_A"]), list(os4["s4_ca_z_A"]), list(os4["f161_z_A"])
        s4_tilt_frames, vsd_ca_frames = list(os4["s4_tilt_deg"]), list(os4["vsd_ca_nm"])
    else:
        sim.context.setPositions(pdb_obj.positions)
        sim.minimizeEnergy(tolerance=10.0 * u.kilojoules_per_mole / u.nanometer, maxIterations=2500 if override_steps is None else 300)
        if baro_force is not None:
            baro_force.setFrequency(0)
        integ.setStepSize(0.001 * u.picosecond)
        integ.setFriction(5.0 / u.picosecond)
        for t_ramp, n_ramp in [(50.0, 2000 if override_steps is None else 10), (180.0, 2000 if override_steps is None else 10), (temp_k, 4000 if override_steps is None else 10)]:
            integ.setTemperature(t_ramp * u.kelvin)
            sim.context.setVelocitiesToTemperature(t_ramp * u.kelvin, seed)
            sim.step(n_ramp)
        integ.setStepSize(0.002 * u.picosecond)
        integ.setFriction(1.0 / u.picosecond)
        if baro_force is not None:
            baro_force.setFrequency(25)
            baro_force.setDefaultTemperature(temp_k * u.kelvin)
            sim.context.reinitialize(preserveState=True)
        sim.step(4000 if override_steps is None else 5)
        sim.saveCheckpoint(str(chk_path))

    def _save_npzs() -> None:
        if rho_tot_frames:
            np.savez_compressed(
                phi_npz, rho_total=np.asarray(rho_tot_frames), rho_lipid=np.asarray(rho_lip_frames),
                rho_water=np.asarray(rho_wat_frames), rho_K=np.asarray(rho_k_frames),
                rho_Cl=np.asarray(rho_cl_frames), rho_peptide=np.asarray(rho_pep_frames),
                rho_vsd=np.asarray(rho_vsd_frames), lz_nm=np.asarray(lz_frames),
            )
            np.savez_compressed(
                s4_npz, s4_cz_z_A=np.asarray(s4_cz_z_frames), s4_ca_z_A=np.asarray(s4_ca_z_frames),
                f161_z_A=np.asarray(f161_z_frames), s4_tilt_deg=np.asarray(s4_tilt_frames),
                vsd_ca_nm=np.asarray(vsd_ca_frames),
            )

    t0 = time.perf_counter()
    while done_steps < steps_total:
        if STOP_REQUESTED:
            sim.saveCheckpoint(str(chk_path))
            _save_npzs()
            prog_json.write_text(json.dumps({"done_steps": done_steps, "total_steps": steps_total, "pct": round(100.0 * done_steps / steps_total, 1), "updated_epoch": round(time.time(), 1)}), encoding="utf-8")
            if override_steps is None:
                sync_dir_with_retry(local_dir, z_dir)
            return {"status": "INTERRUPTED", "done_steps": done_steps}

        chunk = min(save_every, steps_total - done_steps)
        sim.step(chunk)
        done_steps += chunk
        st = sim.context.getState(getPositions=True, getEnergy=True, enforcePeriodicBox=True)
        ep = st.getPotentialEnergy().value_in_unit(u.kilojoules_per_mole)
        pos_nm = st.getPositions(asNumpy=True).value_in_unit(u.nanometer)
        if not math.isfinite(ep) or not np.isfinite(pos_nm).all():
            raise RuntimeError(f"Non-finite VSD bilayer MD state at step {done_steps}")

        bv = st.getPeriodicBoxVectors(asNumpy=True).value_in_unit(u.nanometer)
        lx, ly, lz = float(bv[0, 0]), float(bv[1, 1]), float(bv[2, 2])
        lip_z = np.mod(pos_nm[lipid_p_idx if lipid_p_idx.size > 0 else (groups == 0), 2], lz)
        ang = 2.0 * math.pi * lip_z / lz
        z_mid = (math.atan2(float(np.mean(np.sin(ang))), float(np.mean(np.cos(ang)))) % (2.0 * math.pi)) * lz / (2.0 * math.pi)
        z_rel = np.mod(pos_nm[:, 2] - z_mid + 0.5 * lz, lz) - 0.5 * lz

        bin_vol, z_rng = lx * ly * (lz / n_bins), (-0.5 * lz, 0.5 * lz)
        rho_tot_frames.append((np.histogram(z_rel, bins=n_bins, range=z_rng, weights=charges)[0] / bin_vol).astype(np.float32))
        rho_lip_frames.append((np.histogram(z_rel[groups == 0], bins=n_bins, range=z_rng, weights=charges[groups == 0])[0] / bin_vol).astype(np.float32))
        rho_wat_frames.append((np.histogram(z_rel[groups == 1], bins=n_bins, range=z_rng, weights=charges[groups == 1])[0] / bin_vol).astype(np.float32))
        rho_k_frames.append((np.histogram(z_rel[groups == 2], bins=n_bins, range=z_rng, weights=charges[groups == 2])[0] / bin_vol).astype(np.float32))
        rho_cl_frames.append((np.histogram(z_rel[groups == 3], bins=n_bins, range=z_rng, weights=charges[groups == 3])[0] / bin_vol).astype(np.float32))
        rho_pep_frames.append((np.histogram(z_rel[groups == 4], bins=n_bins, range=z_rng, weights=charges[groups == 4])[0] / bin_vol).astype(np.float32))
        rho_vsd_frames.append((np.histogram(z_rel[groups == 5], bins=n_bins, range=z_rng, weights=charges[groups == 5])[0] / bin_vol).astype(np.float32))
        lz_frames.append(lz)

        # Direct S4 gating-charge (R223/R226/R229/R232) & F161 plug observables
        s4_cz_z_frames.append((z_rel[s4_cz_idx] * 10.0).astype(np.float32))
        s4_ca_z_frames.append((z_rel[s4_ca_idx] * 10.0).astype(np.float32))
        f161_z_frames.append(float(z_rel[f161_ca_idx] * 10.0))
        d_s4 = pos_nm[s4_ca_idx[4]] - pos_nm[s4_ca_idx[0]]  # R232 - R223 (minimum image!)
        d_s4 -= np.round(d_s4 / np.array([lx, ly, lz])) * np.array([lx, ly, lz])
        s4_tilt_frames.append(float(math.degrees(math.acos(max(-1.0, min(1.0, float(d_s4[2] / max(1e-6, np.linalg.norm(d_s4)))))))))
        vsd_ca_frames.append(pos_nm[vsd_ca_idx].astype(np.float32))

        sim.saveCheckpoint(str(chk_path))
        prog_json.write_text(json.dumps({"done_steps": done_steps, "total_steps": steps_total, "pct": round(100.0 * done_steps / steps_total, 1), "potential_kJ_mol": round(ep, 1), "lz_nm": round(lz, 3), "updated_epoch": round(time.time(), 1)}, indent=2), encoding="utf-8")
        if (done_steps // save_every) % 10 == 0 or done_steps == steps_total:
            _save_npzs()
            if override_steps is None:
                sync_dir_with_retry(local_dir, z_dir)
                touch_claim(job["job_id"], worker_id, round(100.0 * done_steps / steps_total, 1))
            print(f"   [P23VSD {100.0*done_steps/steps_total:5.1f}%] {done_steps*0.000002:.2f}/{steps_total*0.000002:.2f} ns | Ep={ep:,.0f} | Lz={lz:.2f} nm | S4z={float(np.mean(s4_cz_z_frames[-1])):.2f} A", flush=True)

    _save_npzs()
    eq0 = max(0, len(rho_tot_frames) // 2)
    mean_lz = float(np.mean(lz_frames[eq0:]))
    dz = mean_lz / n_bins
    z_grid = np.linspace(-0.5 * mean_lz + 0.5 * dz, 0.5 * mean_lz - 0.5 * dz, n_bins)
    ext_mask = (z_grid >= -0.45 * mean_lz) & (z_grid <= -2.8)
    ext_sl = slice(int(np.where(ext_mask)[0][0]) if np.any(ext_mask) else 5, int(np.where(ext_mask)[0][-1]) + 1 if np.any(ext_mask) else 35)
    intra_mask = (z_grid >= 2.5) & (z_grid <= 4.7)

    mean_rho_tot = np.mean(np.asarray(rho_tot_frames[eq0:], dtype=float), axis=0)
    phi_mv, _ = _double_poisson_phi_mv(mean_rho_tot, dz, ext_sl)
    dv_intra_ext_mv = float(np.mean(phi_mv[intra_mask])) if np.any(intra_mask) else 0.0

    rk = np.mean(np.asarray(rho_k_frames[eq0:], dtype=float), axis=0)
    rcl = -np.mean(np.asarray(rho_cl_frames[eq0:], dtype=float), axis=0)
    k_intra_M = float(np.mean(rk[intra_mask])) / 0.602214076 if np.any(intra_mask) else 0.0
    k_ext_M = max(1e-4, float(np.mean(rk[ext_mask])) / 0.602214076) if np.any(ext_mask) else ionic_m
    cl_intra_M = float(np.mean(rcl[intra_mask])) / 0.602214076 if np.any(intra_mask) else 0.0
    cl_ext_M = max(1e-4, float(np.mean(rcl[ext_mask])) / 0.602214076) if np.any(ext_mask) else ionic_m

    s4_cz_eq = np.asarray(s4_cz_z_frames[eq0:], dtype=float)  # (T, 4) for R223, R226, R229, R232
    f161_eq = np.asarray(f161_z_frames[eq0:], dtype=float)
    s4_com_z_A = float(np.mean(s4_cz_eq))
    s4_vs_f161_z_A = float(np.mean(np.mean(s4_cz_eq, axis=1) - f161_eq))
    s4_r_means = [round(float(x), 3) for x in np.mean(s4_cz_eq, axis=0)]
    s4_tilt_mean = float(np.mean(s4_tilt_frames[eq0:]))

    if override_steps is None:
        sync_dir_with_retry(local_dir, z_dir)

    return {
        "status": "COMPLETED", "platform": plat_used, "ionic_M": round(ionic_m, 3), "condensate_type": cond_type,
        "n_solvated_atoms": int(system.getNumParticles()), "mean_lz_nm": round(mean_lz, 3),
        "delta_Vm_intra_ext_mV": round(dv_intra_ext_mv, 2),
        "Donnan_K_ratio": round(k_intra_M / k_ext_M, 3), "Donnan_Cl_ratio": round(cl_intra_M / cl_ext_M, 3),
        "s4_com_z_A": round(s4_com_z_A, 3), "s4_vs_f1561_z_A": round(s4_vs_f161_z_A, 3),
        "s4_R1617_z_A": s4_r_means[0], "s4_R1620_z_A": s4_r_means[1], "s4_R1623_z_A": s4_r_means[2], "s4_R1626_z_A": s4_r_means[3], "s4_R1629_z_A": s4_r_means[4],
        "f1561_plug_z_A": round(float(np.mean(f161_eq)), 3), "s4_tilt_deg": round(s4_tilt_mean, 2),
        "elapsed_min": round((time.perf_counter() - t0) / 60.0, 2),
    }


def _claim_file(job_id: str) -> Path:
    return CLAIMS_DIR / f"{job_id}.claim.json"


def _done_file(job_id: str) -> Path:
    return RESULTS_DIR / job_id / "result_summary.json"


def touch_claim(job_id: str, worker_id: str, pct: float) -> None:
    cf = _claim_file(job_id)
    try:
        tmp = cf.with_suffix(".tmp")
        tmp.write_text(json.dumps({"job_id": job_id, "worker_id": worker_id, "host": socket.gethostname(), "pct": pct, "heartbeat_epoch": round(time.time(), 1)}, indent=2), encoding="utf-8")
        os.replace(tmp, cf)
    except OSError:
        pass


def try_claim_job(job_id: str, worker_id: str, stale_min: float = 35.0) -> bool:
    if _done_file(job_id).is_file():
        return False
    cf = _claim_file(job_id)
    if cf.is_file():
        try:
            if (time.time() - float(json.loads(cf.read_text(encoding="utf-8")).get("heartbeat_epoch", 0))) / 60.0 < stale_min:
                return False
            cf.unlink(missing_ok=True)
        except Exception:
            try:
                if (time.time() - cf.stat().st_mtime) / 60.0 < stale_min:
                    return False
                cf.unlink(missing_ok=True)
            except OSError:
                return False
    try:
        fd = os.open(str(cf), os.O_CREAT | os.O_EXCL | os.O_WRONLY)
        with os.fdopen(fd, "w", encoding="utf-8") as fh:
            json.dump({"job_id": job_id, "worker_id": worker_id, "host": socket.gethostname(), "pct": 0.0, "heartbeat_epoch": round(time.time(), 1)}, fh, indent=2)
        return True
    except FileExistsError:
        return False


def release_claim(job_id: str) -> None:
    try:
        _claim_file(job_id).unlink(missing_ok=True)
    except OSError:
        pass


def rebuild_live_summary_csv(manifest: dict[str, Any]) -> None:
    cols = [
        "job_id", "suite", "engine", "status", "worker_id", "platform", "ionic_M", "condensate_type",
        "elapsed_min", "completed_utc", "focal_species", "Kp_focal", "debye_length_nm", "donnan_Vm_est_mV",
        "n_solvated_atoms", "mean_lz_nm", "delta_Vm_intra_ext_mV", "Donnan_K_ratio", "Donnan_Cl_ratio",
        "s4_com_z_A", "s4_vs_f1561_z_A", "s4_R1617_z_A", "s4_R1620_z_A", "s4_R1623_z_A", "s4_R1626_z_A", "s4_R1629_z_A",
        "f1561_plug_z_A", "s4_tilt_deg",
    ]
    rows = []
    for job in manifest["jobs"]:
        df = _done_file(job["job_id"])
        if df.is_file():
            try:
                d = json.loads(df.read_text(encoding="utf-8"))
                rows.append({c: d.get(c, "") for c in cols})
            except Exception:
                pass
    tmp = SUMMARY_CSV.with_suffix(".csv.tmp")
    with tmp.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        w.writerows(rows)
    os.replace(tmp, SUMMARY_CSV)


def print_status(manifest: dict[str, Any]) -> None:
    n_tot, n_done, n_run = len(manifest["jobs"]), 0, 0
    print("=" * 96)
    print(f"  SIM_P23: BIOELECTRIC CONDENSATE BATTERIES v2 + EMBEDDED 4G7V S4 VSD ({n_tot} JOBS)")
    print("=" * 96)
    for job in manifest["jobs"]:
        jid = job["job_id"]
        if _done_file(jid).is_file():
            n_done += 1
            d = json.loads(_done_file(jid).read_text(encoding="utf-8"))
            ex = f"Kp={d.get('Kp_focal','')} Vd={d.get('donnan_Vm_est_mV','')}mV" if "calvados" in job["engine"] else f"dVm={d.get('delta_Vm_intra_ext_mV','')}mV S4-F1561={d.get('s4_vs_f161_z_A','')}A"
            print(f"  [DONE   ] {jid:50s} | {ex:28s} | {d.get('elapsed_min',0):4.1f}m")
        elif _claim_file(jid).is_file():
            n_run += 1
            try:
                c = json.loads(_claim_file(jid).read_text(encoding="utf-8"))
                print(f"  [RUNNING] {jid:50s} | {c.get('pct',0):5.1f}% on {c.get('host','?')}")
            except Exception:
                print(f"  [RUNNING] {jid:50s}")
        else:
            print(f"  [QUEUED ] {jid:50s}")
    print("-" * 96)
    print(f"  Completed: {n_done} / {n_tot}  |  Running: {n_run}  |  CSV: {SUMMARY_CSV.name}")
    print("=" * 96)


def main() -> None:
    parser = argparse.ArgumentParser(description="Sim_P23 Bioelectric Batteries v2 + S4 VSD runner")
    parser.add_argument("--platform", default="AUTO_GPU", choices=["AUTO_GPU", "CUDA", "OpenCL", "CPU", "Reference"])
    parser.add_argument("--device", default="0")
    parser.add_argument("--status", action="store_true")
    parser.add_argument("--test-job", default="")
    parser.add_argument("--test-steps", type=int, default=20)
    args = parser.parse_args()

    assert_physical_debye_calibration()
    manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    CLAIMS_DIR.mkdir(parents=True, exist_ok=True)
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    LOGS_DIR.mkdir(parents=True, exist_ok=True)
    if args.status:
        print_status(manifest)
        return

    worker_id = f"{socket.gethostname()}_pid{os.getpid()}"
    if args.test_job:
        job = next((j for j in manifest["jobs"] if j["job_id"] == args.test_job), None)
        if not job:
            raise SystemExit(f"Job not found: {args.test_job}")
        tmp_dir = LOCAL_CACHE / "_smoke_test" / job["job_id"]
        shutil.rmtree(tmp_dir, ignore_errors=True)
        fn = run_p23_calvados_job if "calvados" in job["engine"] else run_p23_nav16_vsd_bilayer_pme_job
        print(json.dumps(fn(job, tmp_dir, tmp_dir, worker_id, args.platform, args.device, override_steps=args.test_steps), indent=2))
        shutil.rmtree(tmp_dir, ignore_errors=True)
        return

    _, _, plat_used = resolve_openmm_platform(args.platform, args.device)
    print("=" * 92)
    print(f"  SIM_P23 WORKER: {worker_id} | Platform: {plat_used} | Debye Check: PASS")
    print("=" * 92, flush=True)

    while not STOP_REQUESTED:
        claimed_job = next((j for j in manifest["jobs"] if try_claim_job(j["job_id"], worker_id)), None)
        if claimed_job is None:
            print("[Queue] All 30 Sim_P23 jobs completed or claimed. Exiting cleanly.", flush=True)
            break
        jid = claimed_job["job_id"]
        print(f"\n>>> [{worker_id}] Claimed {jid} ({claimed_job['suite']}) ...", flush=True)
        try:
            fn = run_p23_calvados_job if "calvados" in claimed_job["engine"] else run_p23_nav16_vsd_bilayer_pme_job
            res = fn(claimed_job, LOCAL_CACHE / jid, RESULTS_DIR / jid, worker_id, args.platform, args.device)
            if res.get("status") == "COMPLETED":
                full_out = {"job_id": jid, "suite": claimed_job["suite"], "engine": claimed_job["engine"], "worker_id": worker_id, "host": socket.gethostname(), "os": py_platform.platform(), "completed_utc": datetime.now(timezone.utc).isoformat(), **res}
                (RESULTS_DIR / jid).mkdir(parents=True, exist_ok=True)
                tmp_s = _done_file(jid).with_suffix(".json.tmp")
                tmp_s.write_text(json.dumps(full_out, indent=2), encoding="utf-8")
                os.replace(tmp_s, _done_file(jid))
                release_claim(jid)
                rebuild_live_summary_csv(manifest)
                print(f"<<< [DONE] {jid} ({res['elapsed_min']} min)", flush=True)
            else:
                release_claim(jid)
                break
        except Exception as exc:
            print(f"[ERROR] {jid}: {exc}", flush=True)
            traceback.print_exc()
            (LOGS_DIR / f"{jid}_error.log").write_text(traceback.format_exc(), encoding="utf-8")
            release_claim(jid)
            time.sleep(2.0)


if __name__ == "__main__":
    main()
