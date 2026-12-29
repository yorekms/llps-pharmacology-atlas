#!/usr/bin/env python3
r"""Turnkey Multi-GPU Distributed Simulation Runner for Project 13 (Sim_P13):
Human Tau (2N4R/K18) & TDP-43 Liquid-to-Amyloid Condensate Aging, Familial FTLD/ALS Mutations
(P301L, I277P/I308P, M337V, A315T/Q331K), AT8/CK1 Hyperphosphorylation, & FDA c-Mod Rescue (36 Jobs).

Suites:
  - P13A (18 x 30 ns): CALVADOS-2 Tau K18+RNA / AT8 4pST / P301L / I277P-I308P & TDP-43 LCD WT / M337V / A315T-Q331K / pS409-410 / 6AroA.
  - P13B (12 x 15 ns): Explicit-water Amber14 + TIP3P-FB + 150 mM KCl cryo-EM 4-layer amyloid filaments:
                       5O3L AD Tau PHF (WT vs I308P beta-breaker) & 7PY2 ALS/FTLD TDP-43 (WT vs M337V & A315T).
  - P13C ( 6 x 30 ns): Drug partitioning (EGCG, Methylene Blue, Cromolyn, Diflunisal, Atorvastatin) in Tau+RNA & TDP-43 condensates.
"""
from __future__ import annotations

import argparse
import csv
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
                if p.is_dir():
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
MANIFEST_PATH = ROOT / "p13_manifest.json"
CLEAN_PDB_DIR = ROOT / "assets" / "clean_pdbs"
CLAIMS_DIR = ROOT / "claims"
RESULTS_DIR = ROOT / "results"
LOGS_DIR = ROOT / "logs"
SUMMARY_CSV = ROOT / "LIVE_SIM_P13_TAU_TDP43_SUMMARY.csv"
LOCAL_CACHE = Path(os.environ.get("USERPROFILE", str(Path.home()))) / ".sim_p13_tau_tdp43_local_work"

STOP_REQUESTED = False

def compute_physical_k_dh(temp_k: float, ionic_m: float) -> tuple[float, float, float]:
    """Exact CALVADOS-2 Debye-Huckel parameters (1 L = 10^24 nm^3 -> 1 M = 0.602214076 nm^-3)."""
    eps_r = 5321.0 / temp_k + 233.76 - 0.9297 * temp_k + 0.001417 * temp_k**2 - 8.292e-7 * temp_k**3
    bjerrum = 1.602176634e-19**2 / (4.0 * math.pi * 8.8541878128e-12 * eps_r * 1.380649e-23 * temp_k) * 1e9
    k_dh = math.sqrt(8.0 * math.pi * bjerrum * ionic_m * 6.02214076e23 * 1e-24)
    felec = 138.935458 / eps_r
    return k_dh, felec, 1.0 / k_dh


def assert_physical_debye_calibration() -> None:
    """Preflight invariant: verify exact physical Debye length at 310.15 K (0.779 nm @ 150 mM; 1.231 nm @ 60 mM)."""
    _, _, ld_150 = compute_physical_k_dh(310.15, 0.15)
    _, _, ld_060 = compute_physical_k_dh(310.15, 0.06)
    assert 0.74 < ld_150 < 0.82, f"Debye calibration FAILED at 150 mM: lambda_D={ld_150:.4f} nm"
    assert 1.18 < ld_060 < 1.28, f"Debye calibration FAILED at 60 mM: lambda_D={ld_060:.4f} nm"





def _handle_sigint(signum: int, frame: Any) -> None:
    global STOP_REQUESTED
    STOP_REQUESTED = True
    print("\n[Signal] Graceful stop requested — saving checkpoint and syncing to Z: at end of chunk...", flush=True)


signal.signal(signal.SIGINT, _handle_sigint)

CALVADOS2_AA: dict[str, tuple[float, float, float, float | None]] = {
    "A": (0.504, 0.337, 71.08, None),
    "R": (0.656, 0.730, 156.19, None),
    "N": (0.568, 0.371, 114.10, None),
    "D": (0.558, 0.092, 115.09, None),
    "C": (0.548, 0.562, 103.14, None),
    "Q": (0.602, 0.393, 128.13, None),
    "E": (0.592, 0.071, 129.12, None),
    "G": (0.450, 0.706, 57.05, None),
    "H": (0.608, 0.409, 137.14, None),
    "I": (0.618, 0.513, 113.16, None),
    "L": (0.618, 0.555, 113.16, None),
    "K": (0.636, 0.138, 128.17, None),
    "M": (0.618, 0.517, 131.20, None),
    "F": (0.636, 0.891, 147.18, None),
    "P": (0.556, 0.347, 97.12, None),
    "S": (0.518, 0.447, 87.08, None),
    "T": (0.562, 0.267, 101.11, None),
    "W": (0.678, 0.993, 186.21, None),
    "Y": (0.646, 0.951, 163.18, None),
    "V": (0.586, 0.293, 99.13, None),
    "p": (0.560, 0.200, 167.08, None),        # Dianionic pSer/pThr
    "u": (0.590, 0.250, 306.20, -1.0),        # 1 nt polyU-RNA bead (Q=-1e)
    "e": (0.595, 0.840, 152.8, 0.0),          # EGCG polyphenol (3 beads -> MW=458.4, Q=0)
    "m": (0.590, 0.800, 142.2, +0.5),         # Methylene Blue (2 beads -> MW=284.4, Q=+1)
    "r": (0.585, 0.780, 117.1, -0.5),         # Cromolyn (4 beads -> MW=468.4, Q=-2)
    "f": (0.575, 0.730, 125.1, -0.5),         # Diflunisal (2 beads -> MW=250.2, Q=-1)
    "v": (0.615, 0.860, 139.6, -0.25),        # Atorvastatin (4 beads -> MW=558.6, Q=-1)
}


def residue_charge_hh(aa: str, ph: float) -> float:
    entry = CALVADOS2_AA.get(aa)
    if entry is not None and entry[3] is not None:
        return float(entry[3])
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


def _build_helical_offsets(n_beads: int, bond_len: float = 0.38, radius_nm: float = 0.65, z_rise: float = 0.060) -> np.ndarray:
    if n_beads <= 1:
        return np.zeros((max(1, n_beads), 3), dtype=float)
    if n_beads <= 6:
        idx = np.arange(n_beads, dtype=float)
        return np.column_stack([np.zeros(n_beads), np.zeros(n_beads), (idx - 0.5 * (n_beads - 1)) * bond_len])
    d_xy = math.sqrt(max(0.01, bond_len**2 - z_rise**2))
    d_th = 2.0 * math.asin(min(0.95, d_xy / (2.0 * radius_nm)))
    idx = np.arange(n_beads, dtype=float)
    ang = idx * d_th
    return np.column_stack([radius_nm * np.cos(ang), radius_nm * np.sin(ang), (idx - 0.5 * (n_beads - 1)) * z_rise])


# =============================================================================
# ENGINE 1 (Suites P13A & P13C): CALVADOS-2 Tau/TDP-43 Aging & Drug Partitioning
# =============================================================================
def run_p13_calvados_job(
    job: dict[str, Any],
    local_dir: Path,
    z_dir: Path,
    worker_id: str,
    plat_req: str,
    dev_idx: str,
    override_steps: int | None = None,
) -> dict[str, Any]:
    import openmm
    from openmm import app, unit as u

    params = job["params"]
    components: list[dict[str, Any]] = params["components"]
    focal_sp = params.get("focal_species", components[0]["name"])
    temp_k = float(params.get("temperature_K", 310.15))
    ph = float(params.get("pH", 7.20))
    ionic_m = float(params.get("ionic_M", 0.15))
    eps_scale = float(params.get("eps_scale", 1.00))
    init_geom = params.get("init_geometry", "slab")
    box_nm = [float(x) for x in params.get("box_nm", [16.5, 16.5, 82.0])]
    steps_total = int(override_steps if override_steps is not None else params.get("steps", 3000000))
    save_every = min(steps_total, max(5, int(params.get("save_every", 30000))))
    seed = int(params["seed"])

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
    npz_path = local_dir / "species_profiles.npz"

    rng = np.random.default_rng(seed)

    if not sys_xml.is_file() or not init_npy.is_file():
        macro_specs, probe_specs = [], []
        max_len = 1
        for comp in components:
            nm, sq, n_m = comp["name"], comp["sequence"], int(comp["n_molecules"])
            if len(sq) < 10:
                for _ in range(n_m):
                    probe_specs.append((nm, sq))
            else:
                max_len = max(max_len, len(sq))
                for _ in range(n_m):
                    macro_specs.append((nm, sq))
        rng.shuffle(macro_specs)
        rng.shuffle(probe_specs)

        system = openmm.System()
        bond_f = openmm.HarmonicBondForce()
        bond_f.setUsesPeriodicBoundaryConditions(True)

        eps_lj = 0.8368 * eps_scale
        assert_physical_debye_calibration()
        k_dh, felec, lambda_d_nm = compute_physical_k_dh(temp_k, ionic_m)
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

        cell_xy = 3.2
        cell_z = max(4.4, max_len * 0.062 + 2.4)
        nx = max(3, int(math.floor(box_nm[0] / cell_xy)))
        ny = max(3, int(math.floor(box_nm[1] / cell_xy)))
        nz_need = max(1, int(math.ceil(len(macro_specs) / float(nx * ny))))
        flank_nm = 16.0 if probe_specs else 0.0
        box_nm[2] = max(box_nm[2], (nz_need + 2.5) * cell_z + flank_nm)

        system.setDefaultPeriodicBoxVectors(
            openmm.Vec3(box_nm[0], 0.0, 0.0),
            openmm.Vec3(0.0, box_nm[1], 0.0),
            openmm.Vec3(0.0, 0.0, box_nm[2]),
        )
        dx, dy = box_nm[0] / nx, box_nm[1] / ny
        if init_geom == "slab":
            z_span = min(box_nm[2] - 2.2 * cell_z, nz_need * cell_z)
            z0 = 0.5 * (box_nm[2] - z_span) + 0.5 * cell_z
            zs_grid = np.linspace(z0, z0 + max(0.0, z_span - cell_z), nz_need)
            z_lo, z_hi = float(zs_grid[0] - 0.5 * cell_z), float(zs_grid[-1] + 0.5 * cell_z)
        else:
            zs_grid = np.linspace(0.6 * cell_z, box_nm[2] - 0.6 * cell_z, nz_need)
            z_lo, z_hi = 0.35 * box_nm[2], 0.65 * box_nm[2]

        slots = [np.array([(ix + 0.5) * dx, (iy + 0.5) * dy, float(zc)]) for zc in zs_grid for ix in range(nx) for iy in range(ny)]
        m_perm = rng.permutation(len(slots))[: len(macro_specs)]

        p_slots = []
        if probe_specs:
            pnx, pny = max(4, int(box_nm[0] // 2.4)), max(4, int(box_nm[1] // 2.4))
            pdx, pdy = box_nm[0] / pnx, box_nm[1] / pny
            zb = np.concatenate([
                np.arange(1.8, max(2.4, z_lo - 1.8), 2.4),
                np.arange(min(box_nm[2] - 2.4, z_hi + 1.8), box_nm[2] - 1.4, 2.4),
            ])
            if zb.size == 0:
                zb = np.array([2.0, box_nm[2] - 2.0])
            p_slots = [np.array([(ix + 0.5) * pdx, (iy + 0.5) * pdy, float(z)]) for z in zb for ix in range(pnx) for iy in range(pny)]
            p_perm = rng.permutation(len(p_slots))[: len(probe_specs)]
        else:
            p_perm = np.array([], dtype=int)

        positions, species_labels, masses_da = [], [], []
        placed = [(slots[int(m_perm[i])], *sp) for i, sp in enumerate(macro_specs)] + [
            (p_slots[int(p_perm[i])], *sp) for i, sp in enumerate(probe_specs)
        ]
        for ctr, nm, sq in placed:
            is_rna = all(ch == "u" for ch in sq)
            is_prot = (len(sq) >= 10) and (not is_rna)
            b_len = 0.50 if is_rna else 0.38
            h_loc = _build_helical_offsets(len(sq), bond_len=b_len, radius_nm=0.70, z_rise=(0.12 if is_rna else 0.060))
            prev_idx = None
            for ri, aa in enumerate(sq):
                sig, lam0, m_da, _ = CALVADOS2_AA.get(aa, CALVADOS2_AA["S"])
                qv = residue_charge_hh(aa, ph)
                if is_prot and ri == 0:
                    qv += 0.5
                if is_prot and ri == len(sq) - 1:
                    qv -= 0.5
                pi = system.addParticle(m_da)
                nb_f.addParticle([sig, lam0, qv])
                positions.append(ctr + h_loc[ri])
                species_labels.append(nm)
                masses_da.append(m_da)
                if prev_idx is not None:
                    bond_f.addBond(prev_idx, pi, b_len, 8033.0)
                    nb_f.addExclusion(prev_idx, pi)
                prev_idx = pi

        system.addForce(bond_f)
        system.addForce(nb_f)
        pos_arr = np.asarray(positions, dtype=np.float64)
        np.save(init_npy, pos_arr.astype(np.float32))
        meta_json.write_text(json.dumps({"species": species_labels, "masses_da": masses_da, "box_nm": box_nm}), encoding="utf-8")
        sys_xml.write_text(openmm.XmlSerializer.serialize(system), encoding="utf-8")
    else:
        system = openmm.XmlSerializer.deserialize(sys_xml.read_text(encoding="utf-8"))
        pos_arr = np.load(init_npy).astype(np.float64)
        mdata = json.loads(meta_json.read_text(encoding="utf-8"))
        species_labels = mdata["species"]
        masses_da = mdata["masses_da"]
        box_nm = [float(x) for x in mdata["box_nm"]]

    top = app.Topology()
    ch = top.addChain("A")
    elem_c = app.Element.getBySymbol("C")
    for idx in range(system.getNumParticles()):
        r = top.addResidue("CG", ch, str(idx + 1))
        top.addAtom("CA", elem_c, r)

    integ = openmm.LangevinMiddleIntegrator(temp_k * u.kelvin, 0.005 / u.picosecond, 0.01 * u.picosecond)
    integ.setRandomNumberSeed(seed)
    sim = app.Simulation(top, system, integ, platform, prop)

    unique_species = [c["name"] for c in components]
    sp_arr = np.asarray(species_labels)
    mass_arr = np.asarray(masses_da, dtype=float)
    ref_mask = (sp_arr == "Tau_K18") | (sp_arr == "Tau_AT8") | (sp_arr == "TDP43_LCD")
    if not np.any(ref_mask):
        ref_mask = np.ones(len(sp_arr), dtype=bool)

    n_bins = 80
    axis_len = box_nm[2]
    done_steps = 0
    sp_hists: dict[str, list[np.ndarray]] = {nm: [] for nm in unique_species}

    if chk_path.is_file() and prog_json.is_file() and npz_path.is_file():
        done_steps = int(json.loads(prog_json.read_text(encoding="utf-8")).get("done_steps", 0))
        sim.loadCheckpoint(str(chk_path))
        old_z = np.load(npz_path)
        for nm in unique_species:
            if nm in old_z.files:
                sp_hists[nm] = list(old_z[nm])
    else:
        sim.context.setPositions(pos_arr * u.nanometer)
        sim.minimizeEnergy(tolerance=25.0 * u.kilojoules_per_mole / u.nanometer, maxIterations=800 if override_steps is None else 80)
        sim.context.setVelocitiesToTemperature(temp_k * u.kelvin, seed)
        sim.saveCheckpoint(str(chk_path))

    ep = 0.0
    t0 = time.perf_counter()
    while done_steps < steps_total:
        if STOP_REQUESTED:
            sim.saveCheckpoint(str(chk_path))
            np.savez_compressed(npz_path, axis_len_nm=axis_len, **{nm: np.asarray(v) for nm, v in sp_hists.items() if v})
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
            raise RuntimeError(f"Non-finite CG energy at step {done_steps}")

        coord_ref = np.mod(pos_nm[ref_mask, 2], axis_len)
        ang = 2.0 * np.pi * coord_ref / axis_len
        c_com = (math.atan2(float(np.mean(np.sin(ang))), float(np.mean(np.cos(ang)))) % (2.0 * math.pi)) * axis_len / (2.0 * math.pi)
        c_cent = np.mod(pos_nm[:, 2] - c_com + 0.5 * axis_len, axis_len)

        bin_vol_ml = ((box_nm[0] * box_nm[1] * box_nm[2]) / n_bins) * 1e-21
        for nm in unique_species:
            msk = sp_arr == nm
            h_da, _ = np.histogram(c_cent[msk], bins=n_bins, range=(0.0, axis_len), weights=mass_arr[msk])
            rho = (h_da / 6.02214076e23) * 1000.0 / bin_vol_ml
            sp_hists[nm].append(rho.astype(np.float32))

        sim.saveCheckpoint(str(chk_path))
        pct_val = round(100.0 * done_steps / steps_total, 1)
        prog_json.write_text(json.dumps({"done_steps": done_steps, "total_steps": steps_total, "pct": pct_val, "potential_kJ_mol": round(ep, 1), "updated_epoch": round(time.time(), 1)}, indent=2), encoding="utf-8")

        if (done_steps // save_every) % 10 == 0 or done_steps == steps_total:
            np.savez_compressed(npz_path, axis_len_nm=axis_len, **{nm: np.asarray(v) for nm, v in sp_hists.items()})
            if override_steps is None:
                sync_dir_with_retry(local_dir, z_dir)
                touch_claim(job["job_id"], worker_id, pct_val)
            print(f"   [P13-CG {pct_val:5.1f}%] {done_steps:,}/{steps_total:,} steps | Ep={ep:,.0f} kJ/mol", flush=True)

    np.savez_compressed(npz_path, axis_len_nm=axis_len, **{nm: np.asarray(v) for nm, v in sp_hists.items()})
    core_sl = slice(int(n_bins * 0.38), int(n_bins * 0.62))
    dil_idx = np.r_[0 : int(n_bins * 0.18), int(n_bins * 0.82) : n_bins]

    metrics: dict[str, Any] = {}
    for nm in unique_species:
        arr = np.asarray(sp_hists[nm], dtype=float)
        eq = arr[max(0, len(arr) // 2) :]
        mp = np.mean(eq, axis=0)
        c_core = float(np.mean(mp[core_sl]))
        c_dil_raw = float(np.mean(mp[dil_idx]))
        c_dil = max(0.02, c_dil_raw)
        f40_sl = slice(int(n_bins * 0.30), int(n_bins * 0.70))
        f_core40 = float(np.sum(mp[f40_sl]) / max(1e-9, np.sum(mp)))
        kp = c_core / c_dil
        blocks = np.array_split(eq, min(5, max(1, len(eq))))
        b_kps = [float(np.mean(b[:, core_sl])) / max(0.02, float(np.mean(b[:, dil_idx]))) for b in blocks]
        kp_sem = float(np.std(b_kps, ddof=1) / math.sqrt(len(b_kps))) if len(b_kps) > 1 else 0.0
        metrics[f"Kp_{nm}"] = round(kp, 3)
        metrics[f"Kp_{nm}_SEM"] = round(kp_sem, 3)
        metrics[f"c_dense_{nm}_mg_mL"] = round(c_core, 3)
        metrics[f"c_dil_raw_{nm}_mg_mL"] = round(c_dil_raw, 4)
        metrics[f"f_core40_{nm}"] = round(f_core40, 4)
        if nm == focal_sp:
            metrics["focal_species"] = focal_sp
            metrics["Kp_focal"] = round(kp, 3)
            metrics["Kp_focal_SEM"] = round(kp_sem, 3)
            metrics["c_dil_raw_focal_mg_mL"] = round(c_dil_raw, 4)
            metrics["f_core40_focal"] = round(f_core40, 4)
            metrics["c_dense_focal_mg_mL"] = round(c_core, 2)

    if override_steps is None:
        sync_dir_with_retry(local_dir, z_dir)

    return {
        "status": "COMPLETED",
        "platform": plat_used,
        "particle_count": int(system.getNumParticles()),
        "ionic_M": ionic_m,
        "debye_length_nm": round(compute_physical_k_dh(temp_k, ionic_m)[2], 4),
        "init_geometry": init_geom,
        "final_potential_kJ_mol": round(float(ep), 1),
        "elapsed_min": round((time.perf_counter() - t0) / 60.0, 2),
        **metrics,
    }


# =============================================================================
# ENGINE 2 (Suite P13B): Explicit-Water 4-Layer Amyloid Filament MD (5O3L & 7PY2)
# =============================================================================
def _unwrap_triclinic_against_ref(xyz_raw: np.ndarray, box_raw: np.ndarray, ref_nm: np.ndarray) -> np.ndarray:
    out = xyz_raw.astype(np.float64).copy()
    b0 = box_raw[0].astype(np.float64)
    b0_inv = np.linalg.inv(b0)
    drift = np.median(out[0] - ref_nm, axis=0)
    out[0] -= np.round(((out[0] - drift) - ref_nm) @ b0_inv) @ b0
    for f in range(1, out.shape[0]):
        bm = box_raw[f].astype(np.float64)
        bi = np.linalg.inv(bm)
        out[f] -= np.round((out[f] - out[f - 1]) @ bi) @ bm
    return out


def run_p13_explicit_amyloid_job(
    job: dict[str, Any],
    local_dir: Path,
    z_dir: Path,
    worker_id: str,
    plat_req: str,
    dev_idx: str,
    override_steps: int | None = None,
) -> dict[str, Any]:
    import openmm
    from openmm import app, unit as u
    import pdbfixer
    from scipy.spatial.distance import cdist

    params = job["params"]
    clean_pdb = CLEAN_PDB_DIR / params["clean_pdb"]
    mut_map: dict[str, list[str]] = params.get("mutations", {})
    temp_k = float(params.get("temperature_K", 310.15))
    ph = float(params.get("pH", 7.20))
    ionic_m = float(params.get("ionic_M", 0.15))
    prod_ns = float(params.get("prod_ns", 15.0))
    save_ps = float(params.get("save_every_ps", 25.0))
    seed = int(params["seed"])
    lp1 = params["latch_pair_1"]  # [chA, resA, chB, resB]
    lp2 = params["latch_pair_2"]
    r1_lo, r1_hi = params["region1_range"]
    r2_lo, r2_hi = params["region2_range"]

    dt_ps = 0.004
    steps_total = int(override_steps if override_steps is not None else round(prod_ns * 1000.0 / dt_ps))
    save_every = min(steps_total, max(5, int(round(save_ps / dt_ps))))
    chk_every = max(save_every, int(round(500.0 / dt_ps)))

    platform, prop, plat_used = resolve_openmm_platform(plat_req, dev_idx)
    if override_steps is None and not (z_dir / "restart.chk").is_file() and not (z_dir / "progress.json").is_file():
        shutil.rmtree(local_dir, ignore_errors=True)
    local_dir.mkdir(parents=True, exist_ok=True)
    if override_steps is None and z_dir.is_dir():
        sync_dir_with_retry(z_dir, local_dir)

    sys_xml = local_dir / "system.xml"
    solv_pdb = local_dir / "solvated_init.pdb"
    prot_pdb = local_dir / "protein_init.pdb"
    meta_json = local_dir / "atom_indices.json"
    chk_path = local_dir / "restart.chk"
    prog_json = local_dir / "progress.json"
    npz_path = local_dir / "protein_frames_nm.npz"

    ff = app.ForceField("amber14-all.xml", "amber14/tip3pfb.xml")
    cpu_plat = openmm.Platform.getPlatformByName("CPU")

    if not sys_xml.is_file() or not solv_pdb.is_file() or not meta_json.is_file():
        fixer = pdbfixer.PDBFixer(filename=str(clean_pdb))
        for ch_id, mlist in mut_map.items():
            if mlist:
                fixer.applyMutations(mlist, ch_id)
        fixer.findMissingResidues()
        fixer.missingResidues = {}
        fixer.findMissingAtoms()
        fixer.addMissingAtoms()

        mod = app.Modeller(fixer.topology, fixer.positions)
        mod.addHydrogens(ff, pH=ph, platform=cpu_plat)

        with prot_pdb.open("w", encoding="utf-8") as fh:
            app.PDBFile.writeFile(mod.topology, mod.positions, fh, keepIds=True)
        n_prot_atoms = mod.topology.getNumAtoms()

        mod.addSolvent(
            ff, model="tip3p", padding=1.05 * u.nanometer, boxShape="dodecahedron",
            ionicStrength=ionic_m * u.molar, positiveIon="K+", negativeIon="Cl-",
        )
        with solv_pdb.open("w", encoding="utf-8") as fh:
            app.PDBFile.writeFile(mod.topology, mod.positions, fh, keepIds=True)

        system = ff.createSystem(
            mod.topology, nonbondedMethod=app.PME, nonbondedCutoff=1.0 * u.nanometer,
            constraints=app.HBonds, rigidWater=True, hydrogenMass=1.5 * u.amu,
        )
        baro = openmm.MonteCarloBarostat(1.0 * u.bar, temp_k * u.kelvin, 25)
        baro.setRandomNumberSeed(seed)
        system.addForce(baro)

        ca_idx, ca_rids, ca_chains = [], [], []
        p1_a, p1_b, p2_a, p2_b = [], [], [], []
        c1a, r1a, c1b, r1b = str(lp1[0]), int(lp1[1]), str(lp1[2]), int(lp1[3])
        c2a, r2a, c2b, r2b = str(lp2[0]), int(lp2[1]), str(lp2[2]), int(lp2[3])
        for atom in mod.topology.atoms():
            if atom.index >= n_prot_atoms:
                break
            try:
                rid = int(atom.residue.id)
            except ValueError:
                continue
            cid = atom.residue.chain.id.strip()
            is_h = atom.element is not None and atom.element.symbol == "H"
            if atom.name == "CA":
                ca_idx.append(atom.index)
                ca_rids.append(rid)
                ca_chains.append(cid)
            if not is_h:
                if cid == c1a and rid == r1a: p1_a.append(atom.index)
                if cid == c1b and rid == r1b: p1_b.append(atom.index)
                if cid == c2a and rid == r2a: p2_a.append(atom.index)
                if cid == c2b and rid == r2b: p2_b.append(atom.index)

        meta_json.write_text(json.dumps({
            "n_solvated_atoms": mod.topology.getNumAtoms(), "n_prot_atoms": n_prot_atoms,
            "ca_idx": ca_idx, "ca_rids": ca_rids, "ca_chains": ca_chains,
            "p1_a": p1_a, "p1_b": p1_b, "p2_a": p2_a, "p2_b": p2_b,
        }), encoding="utf-8")
        sys_xml.write_text(openmm.XmlSerializer.serialize(system), encoding="utf-8")
        top_use, pos_use = mod.topology, mod.positions
        if override_steps is None:
            sync_dir_with_retry(local_dir, z_dir)
    else:
        pdb_s = app.PDBFile(str(solv_pdb))
        top_use, pos_use = pdb_s.topology, pdb_s.positions
        system = openmm.XmlSerializer.deserialize(sys_xml.read_text(encoding="utf-8"))

    meta = json.loads(meta_json.read_text(encoding="utf-8"))
    n_prot = int(meta["n_prot_atoms"])
    prot_slice = np.arange(n_prot, dtype=int)

    integ = openmm.LangevinMiddleIntegrator(temp_k * u.kelvin, 1.0 / u.picosecond, dt_ps * u.picosecond)
    integ.setRandomNumberSeed(seed)
    sim = app.Simulation(top_use, system, integ, platform, prop)

    done_steps = 0
    xyz_frames: list[np.ndarray] = []
    box_frames: list[np.ndarray] = []

    if chk_path.is_file() and prog_json.is_file() and npz_path.is_file():
        done_steps = int(json.loads(prog_json.read_text(encoding="utf-8")).get("done_steps", 0))
        sim.loadCheckpoint(str(chk_path))
        old = np.load(npz_path)
        xyz_frames = list(old["xyz_nm"])
        box_frames = list(old["box_vecs_nm"])
    else:
        baro_force = next((system.getForce(fi) for fi in range(system.getNumForces()) if isinstance(system.getForce(fi), openmm.MonteCarloBarostat)), None)
        warmed_ok = False
        last_exc: Exception | None = None
        for attempt in range(3):
            try:
                if baro_force is not None:
                    baro_force.setFrequency(0)
                    sim.context.reinitialize(preserveState=False)
                sim.context.setPositions(pos_use)
                sim.minimizeEnergy(tolerance=10.0 * u.kilojoules_per_mole / u.nanometer, maxIterations=(2000 if override_steps is None else 400))
                vel_seed = seed + 101 * attempt
                t_start = min(100.0, temp_k) if attempt == 0 else min(50.0, temp_k)
                integ.setTemperature(t_start * u.kelvin)
                integ.setStepSize((0.001 if attempt == 0 else 0.0005) * u.picosecond)
                sim.context.setVelocitiesToTemperature(t_start * u.kelvin, vel_seed)
                sim.step(1500 if override_steps is None else 5)

                integ.setTemperature(min(220.0, temp_k) * u.kelvin)
                integ.setStepSize(0.001 * u.picosecond)
                sim.step(1500 if override_steps is None else 5)

                integ.setTemperature(temp_k * u.kelvin)
                integ.setStepSize(0.002 * u.picosecond)
                sim.step(2500 if override_steps is None else 5)

                if baro_force is not None:
                    baro_force.setFrequency(25)
                    sim.context.reinitialize(preserveState=True)
                integ.setStepSize(dt_ps * u.picosecond)
                sim.step(10000 if override_steps is None else 5)
                sim.saveCheckpoint(str(chk_path))
                warmed_ok = True
                break
            except openmm.OpenMMException as exc:
                last_exc = exc
                print(f"   [Warmup Retry {attempt + 1}/3] {exc}", flush=True)
        if not warmed_ok and last_exc is not None:
            raise last_exc

    t0 = time.perf_counter()
    steps_this_session = 0
    while done_steps < steps_total:
        if STOP_REQUESTED:
            sim.saveCheckpoint(str(chk_path))
            if xyz_frames:
                np.savez_compressed(npz_path, xyz_nm=np.asarray(xyz_frames, dtype=np.float32), box_vecs_nm=np.asarray(box_frames, dtype=np.float32))
            prog_json.write_text(json.dumps({"done_steps": done_steps, "total_steps": steps_total, "pct": round(100.0 * done_steps / steps_total, 1), "updated_epoch": round(time.time(), 1)}), encoding="utf-8")
            if override_steps is None:
                sync_dir_with_retry(local_dir, z_dir)
            return {"status": "INTERRUPTED", "done_steps": done_steps}

        chunk = min(save_every, steps_total - done_steps)
        sim.step(chunk)
        done_steps += chunk
        steps_this_session += chunk

        st = sim.context.getState(getPositions=True, getEnergy=True, enforcePeriodicBox=True)
        ep = st.getPotentialEnergy().value_in_unit(u.kilojoules_per_mole)
        pos_nm = st.getPositions(asNumpy=True).value_in_unit(u.nanometer)
        bvecs = st.getPeriodicBoxVectors(asNumpy=True).value_in_unit(u.nanometer)
        if not math.isfinite(ep):
            raise RuntimeError(f"Non-finite amyloid MD energy at step {done_steps}")

        xyz_frames.append(pos_nm[prot_slice].astype(np.float32))
        box_frames.append(bvecs.astype(np.float32))

        el_s = max(1e-3, time.perf_counter() - t0)
        ns_day = (steps_this_session * dt_ps / 1000.0) / (el_s / 86400.0)

        if done_steps % chk_every == 0 or done_steps == steps_total:
            sim.saveCheckpoint(str(chk_path))
            np.savez_compressed(npz_path, xyz_nm=np.asarray(xyz_frames, dtype=np.float32), box_vecs_nm=np.asarray(box_frames, dtype=np.float32))
            pct_val = round(100.0 * done_steps / steps_total, 1)
            prog_json.write_text(json.dumps({"done_steps": done_steps, "total_steps": steps_total, "pct": pct_val, "ns_per_day": round(ns_day, 1), "updated_epoch": round(time.time(), 1)}, indent=2), encoding="utf-8")
            if override_steps is None:
                sync_dir_with_retry(local_dir, z_dir)
                touch_claim(job["job_id"], worker_id, pct_val, round(ns_day, 1))
            print(f"   [P13B {pct_val:5.1f}%] {done_steps*dt_ps/1000.0:.2f}/{steps_total*dt_ps/1000.0:.1f} ns | {ns_day:.1f} ns/day", flush=True)

    pdb_ref = app.PDBFile(str(prot_pdb))
    ref_nm = pdb_ref.getPositions(asNumpy=True).value_in_unit(u.nanometer).astype(np.float64)
    xyz_u = _unwrap_triclinic_against_ref(np.asarray(xyz_frames), np.asarray(box_frames), ref_nm)

    ca_idx = np.asarray(meta["ca_idx"], dtype=int)
    ca_rids = np.asarray(meta["ca_rids"], dtype=int)
    ca_ch = np.asarray(meta["ca_chains"])
    ca_A = xyz_u[:, ca_idx, :] * 10.0
    ref0 = ca_A[0] - np.mean(ca_A[0], axis=0, keepdims=True)
    rmsd_t = np.zeros(ca_A.shape[0], dtype=float)
    aln_traj = np.zeros_like(ca_A)
    for f in range(ca_A.shape[0]):
        mob = ca_A[f] - np.mean(ca_A[f], axis=0, keepdims=True)
        u_m, _, vt_m = np.linalg.svd(mob.T @ ref0)
        d_s = np.sign(np.linalg.det(u_m @ vt_m))
        aln = mob @ (u_m @ np.diag([1.0, 1.0, d_s]) @ vt_m)
        aln_traj[f] = aln
        rmsd_t[f] = math.sqrt(float(np.mean(np.sum((aln - ref0) ** 2, axis=-1))))

    eq = slice(max(0, len(rmsd_t) // 4), len(rmsd_t))
    eq_mean_pos = np.mean(aln_traj[eq], axis=0, keepdims=True)
    rmsf_res = np.sqrt(np.mean(np.sum((aln_traj[eq] - eq_mean_pos) ** 2, axis=-1), axis=0))
    m1 = (ca_rids >= r1_lo) & (ca_rids <= r1_hi)
    m2 = (ca_rids >= r2_lo) & (ca_rids <= r2_hi)

    # Compute mean inter-layer cross-beta C-alpha stacking distance between Chain 0 and Chain 1
    uniq_ch = sorted(set(ca_ch.tolist()))
    interlayer_A = math.nan
    if len(uniq_ch) >= 2:
        c0_m, c1_m = (ca_ch == uniq_ch[0]), (ca_ch == uniq_ch[1])
        if int(np.sum(c0_m)) == int(np.sum(c1_m)) and int(np.sum(c0_m)) > 0:
            interlayer_A = round(float(np.mean(np.linalg.norm(ca_A[eq][:, c0_m, :] - ca_A[eq][:, c1_m, :], axis=-1))), 3)

    xyz_eq = xyz_u[eq] * 10.0

    def _pair_stats(idx_a: list[int], idx_b: list[int]) -> tuple[float, float]:
        if not idx_a or not idx_b:
            return math.nan, math.nan
        ia, ib = np.asarray(idx_a, dtype=int), np.asarray(idx_b, dtype=int)
        ds = np.array([float(np.min(cdist(xyz_eq[i, ia, :], xyz_eq[i, ib, :]))) for i in range(xyz_eq.shape[0])])
        return round(float(np.mean(ds)), 3), round(float(100.0 * np.mean(ds <= 4.5)), 2)

    d1, occ1 = _pair_stats(meta["p1_a"], meta["p1_b"])
    d2, occ2 = _pair_stats(meta["p2_a"], meta["p2_b"])

    if override_steps is None:
        sync_dir_with_retry(local_dir, z_dir)

    return {
        "status": "COMPLETED",
        "platform": plat_used,
        "clean_pdb": params["clean_pdb"],
        "ionic_M": ionic_m,
        "n_solvated_atoms": int(meta["n_solvated_atoms"]),
        "prod_ns": round(steps_total * dt_ps / 1000.0, 3),
        "unwrapped_rmsd_eq_A": round(float(np.mean(rmsd_t[eq])), 3),
        "mean_interlayer_CA_A": interlayer_A,
        "rmsf_region1_mean_A": round(float(np.mean(rmsf_res[m1])), 3) if np.any(m1) else math.nan,
        "rmsf_region2_mean_A": round(float(np.mean(rmsf_res[m2])), 3) if np.any(m2) else math.nan,
        "latch1_dist_A": d1,
        "latch1_occ_le4p5A_pct": occ1,
        "latch2_dist_A": d2,
        "latch2_occ_le4p5A_pct": occ2,
        "elapsed_min": round((time.perf_counter() - t0) / 60.0, 2),
    }


def try_claim_job(job_id: str, worker_id: str, stale_hours: float = 4.0) -> bool:
    CLAIMS_DIR.mkdir(parents=True, exist_ok=True)
    if (RESULTS_DIR / job_id / "result_summary.json").is_file():
        return False
    claim_fp = CLAIMS_DIR / f"{job_id}.claim.json"
    if claim_fp.is_file():
        age_hr = (time.time() - claim_fp.stat().st_mtime) / 3600.0
        same_host = False
        try:
            cd = json.loads(claim_fp.read_text(encoding="utf-8"))
            same_host = cd.get("host", "").lower() == socket.gethostname().lower()
        except Exception:
            pass
        if same_host or age_hr > stale_hours:
            try:
                claim_fp.unlink()
            except OSError:
                return False
        else:
            return False

    try:
        fd = os.open(str(claim_fp), os.O_CREAT | os.O_EXCL | os.O_WRONLY)
        with os.fdopen(fd, "w", encoding="utf-8") as fh:
            json.dump({"job_id": job_id, "worker_id": worker_id, "host": socket.gethostname(), "pct": 0.0, "ts": round(time.time(), 1)}, fh, indent=2)
        return True
    except FileExistsError:
        return False


def touch_claim(job_id: str, worker_id: str, pct: float, ns_per_day: float = 0.0) -> None:
    try:
        (CLAIMS_DIR / f"{job_id}.claim.json").write_text(
            json.dumps({"job_id": job_id, "worker_id": worker_id, "host": socket.gethostname(), "pct": pct, "ns_per_day": ns_per_day, "ts": round(time.time(), 1)}, indent=2),
            encoding="utf-8",
        )
    except OSError:
        pass


def refresh_live_csv(manifest: dict[str, Any]) -> int:
    rows = []
    cols = [
        "job_id", "suite", "engine", "status", "worker_id", "platform", "ionic_M", "init_geometry", "elapsed_min", "completed_utc",
        "focal_species", "Kp_focal", "Kp_focal_SEM", "c_dil_raw_focal_mg_mL", "f_core40_focal", "debye_length_nm", "c_dense_focal_mg_mL",
        "n_solvated_atoms", "unwrapped_rmsd_eq_A", "mean_interlayer_CA_A", "rmsf_region1_mean_A", "rmsf_region2_mean_A", "latch1_dist_A", "latch2_dist_A",
    ]
    for j in manifest["jobs"]:
        rp = RESULTS_DIR / j["job_id"] / "result_summary.json"
        if rp.is_file():
            try:
                d = json.loads(rp.read_text(encoding="utf-8"))
                rows.append({k: d.get(k, "") for k in cols})
            except Exception:
                pass
    if rows:
        with SUMMARY_CSV.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=cols)
            w.writeheader()
            w.writerows(rows)
    return len(rows)


def print_status(manifest: dict[str, Any]) -> None:
    print("=" * 88)
    print("  SIM_P13: HUMAN TAU & TDP-43 LIQUID-TO-AMYLOID AGING & c-Mod RESCUE ATLAS (36 JOBS)")
    print("=" * 88)
    done_n, run_n = 0, 0
    for j in manifest["jobs"]:
        jid = j["job_id"]
        jdir = RESULTS_DIR / jid
        rp = jdir / "result_summary.json"
        cp = CLAIMS_DIR / f"{jid}.claim.json"
        pp = jdir / "progress.json"
        if rp.is_file():
            done_n += 1
            d = json.loads(rp.read_text(encoding="utf-8"))
            if "unwrapped_rmsd_eq_A" in d:
                tag = f"RMSD={d['unwrapped_rmsd_eq_A']} A | Stack={d.get('mean_interlayer_CA_A')} A | L1={d.get('latch1_dist_A')} A"
            else:
                tag = f"Kp({d.get('focal_species')})={d.get('Kp_focal')} +- {d.get('Kp_focal_SEM')} | c_dense={d.get('c_dense_focal_mg_mL')} mg/mL"
            print(f"  [DONE   ] {jid:54s} | {tag}")
        elif cp.is_file():
            run_n += 1
            cd = json.loads(cp.read_text(encoding="utf-8"))
            pct = json.loads(pp.read_text(encoding="utf-8")).get("pct", cd.get("pct", 0.0)) if pp.is_file() else cd.get("pct", 0.0)
            spd = f" ({cd['ns_per_day']} ns/d)" if cd.get("ns_per_day") else ""
            print(f"  [RUNNING] {jid:54s} | {pct:5.1f}% on {cd.get('host','worker')}{spd}")
        else:
            print(f"  [QUEUED ] {jid}")
    print("-" * 88)
    print(f"  Completed: {done_n} / {manifest['n_jobs']}  |  Running: {run_n}  |  Master CSV: {SUMMARY_CSV.name}")
    print("=" * 88)


def run_smoke_test(manifest: dict[str, Any], plat_req: str, dev_idx: str) -> None:
    smoke_root = LOCAL_CACHE / "_smoke_test_tmp"
    shutil.rmtree(smoke_root, ignore_errors=True)
    print(f"=== Running 0%-GPU 3-Suite Preflight Smoke Test ({plat_req}) ===", flush=True)
    j_tau = next(j for j in manifest["jobs"] if j["job_id"] == "P13A_01_TauK18_WT_polyU_RNA_slab")
    j_tdp = next(j for j in manifest["jobs"] if j["job_id"] == "P13A_11_TDP43_LCD_ALS_M337V_slab")
    j_drg = next(j for j in manifest["jobs"] if j["job_id"] == "P13C_01_DrugPart_EGCG_Neutral_in_TauRNA")
    j_5o3l = next(j for j in manifest["jobs"] if j["job_id"] == "P13B_04_5O3L_TauPHF_I308P_Breaker_rep1")
    j_7py2 = next(j for j in manifest["jobs"] if j["job_id"] == "P13B_09_7PY2_TDP43_ALS_M337V_rep1")

    r1 = run_p13_calvados_job(j_tau, smoke_root / "p13a_tau", smoke_root / "p13a_tau_z", "smoke", plat_req, dev_idx, override_steps=15)
    assert abs(r1["final_potential_kJ_mol"]) < 5.0e5, f"Abnormal Tau+RNA Ep: {r1['final_potential_kJ_mol']}"
    print(f"  [Smoke OK] P13A TauRNA : {r1['particle_count']:,} beads | Ep={r1['final_potential_kJ_mol']:,.1f} kJ/mol | Kp={r1['Kp_focal']}", flush=True)

    r2 = run_p13_calvados_job(j_tdp, smoke_root / "p13a_tdp", smoke_root / "p13a_tdp_z", "smoke", plat_req, dev_idx, override_steps=15)
    assert abs(r2["final_potential_kJ_mol"]) < 5.0e5, f"Abnormal TDP-43 Ep: {r2['final_potential_kJ_mol']}"
    print(f"  [Smoke OK] P13A TDP-43 : {r2['particle_count']:,} beads | Ep={r2['final_potential_kJ_mol']:,.1f} kJ/mol | Kp={r2['Kp_focal']}", flush=True)

    r3 = run_p13_calvados_job(j_drg, smoke_root / "p13c_egcg", smoke_root / "p13c_egcg_z", "smoke", plat_req, dev_idx, override_steps=15)
    assert abs(r3["final_potential_kJ_mol"]) < 5.0e5, f"Abnormal EGCG Ep: {r3['final_potential_kJ_mol']}"
    print(f"  [Smoke OK] P13C EGCG   : {r3['particle_count']:,} beads | Ep={r3['final_potential_kJ_mol']:,.1f} kJ/mol", flush=True)

    r4 = run_p13_explicit_amyloid_job(j_5o3l, smoke_root / "p13b_tau", smoke_root / "p13b_tau_z", "smoke", plat_req, dev_idx, override_steps=5)
    print(f"  [Smoke OK] P13B 5O3L-P : {r4['n_solvated_atoms']:,} atoms | Stack={r4['mean_interlayer_CA_A']} A | L1={r4['latch1_dist_A']} A", flush=True)

    r5 = run_p13_explicit_amyloid_job(j_7py2, smoke_root / "p13b_tdp", smoke_root / "p13b_tdp_z", "smoke", plat_req, dev_idx, override_steps=5)
    print(f"  [Smoke OK] P13B 7PY2-MV: {r5['n_solvated_atoms']:,} atoms | Stack={r5['mean_interlayer_CA_A']} A | L1={r5['latch1_dist_A']} A", flush=True)

    shutil.rmtree(smoke_root, ignore_errors=True)
    print("=== All Sim_P13 (Tau & TDP-43) Engines Passed Preflight Cleanly! ===", flush=True)


def main() -> None:
    global STOP_REQUESTED
    ap = argparse.ArgumentParser()
    ap.add_argument("--platform", default="AUTO_GPU", choices=["AUTO_GPU", "CUDA", "OpenCL", "CPU"])
    ap.add_argument("--device", default="0")
    ap.add_argument("--status", action="store_true")
    ap.add_argument("--smoke-test", action="store_true")
    ap.add_argument("--only-suite", default="")
    ap.add_argument("--max-jobs", type=int, default=0)
    args = ap.parse_args()

    manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    CLAIMS_DIR.mkdir(parents=True, exist_ok=True)
    LOGS_DIR.mkdir(parents=True, exist_ok=True)

    if args.status:
        refresh_live_csv(manifest)
        print_status(manifest)
        return

    if args.smoke_test:
        run_smoke_test(manifest, args.platform, args.device)
        return

    worker_id = f"{socket.gethostname()}_pid{os.getpid()}"
    _, _, sel_plat = resolve_openmm_platform(args.platform, args.device)
    dev_banner = _CACHED_GPU_TARGET[2] if _CACHED_GPU_TARGET is not None else sel_plat
    print(f"[GPU Verified] Worker={worker_id} | EnginePlatform={dev_banner}", flush=True)
    print(f"[Local NVMe Staging] {LOCAL_CACHE}", flush=True)
    try:
        with (LOGS_DIR / "launch_history.log").open("a", encoding="utf-8") as lf:
            lf.write(f"{datetime.now(timezone.utc).isoformat()} | START | {worker_id} | {dev_banner}\n")
    except OSError:
        pass

    ran = 0
    failed_this_session: set[str] = set()
    while not STOP_REQUESTED:
        claimed_any = False
        for job in manifest["jobs"]:
            if STOP_REQUESTED:
                break
            if args.only_suite and not job["suite"].startswith(args.only_suite):
                continue
            jid = job["job_id"]
            if jid in failed_this_session:
                continue
            if not try_claim_job(jid, worker_id):
                continue

            claimed_any = True
            z_jdir = RESULTS_DIR / jid
            z_jdir.mkdir(parents=True, exist_ok=True)
            local_jdir = LOCAL_CACHE / jid
            print(f"\n>>> [{worker_id}] Starting {jid} ({job['engine']}) ...", flush=True)
            eng = job["engine"]
            try:
                if eng == "p13_calvados_tau_tdp43":
                    res = run_p13_calvados_job(job, local_jdir, z_jdir, worker_id, args.platform, args.device)
                elif eng == "p13_explicit_amyloid_md":
                    res = run_p13_explicit_amyloid_job(job, local_jdir, z_jdir, worker_id, args.platform, args.device)
                else:
                    raise ValueError(f"Unknown engine: {eng}")

                if res.get("status") == "COMPLETED":
                    full_out = {
                        "job_id": jid, "suite": job["suite"], "engine": eng, "title": job["title"],
                        "params_sha256": job["params_sha256"], "worker_id": worker_id,
                        "host_os": py_platform.platform(),
                        "completed_utc": datetime.now(timezone.utc).isoformat(),
                        "wet_lab_falsifier": job["wet_lab_falsifier"],
                        **res,
                    }
                    (local_jdir / "result_summary.json").write_text(json.dumps(full_out, indent=2), encoding="utf-8")
                    sync_dir_with_retry(local_jdir, z_jdir)
                    (CLAIMS_DIR / f"{jid}.claim.json").unlink(missing_ok=True)
                    shutil.rmtree(local_jdir, ignore_errors=True)
                    n_done = refresh_live_csv(manifest)
                    print(f"<<< [DONE {n_done}/{manifest['n_jobs']}] {jid} ({res.get('elapsed_min')} min)", flush=True)
                    ran += 1
                    if args.max_jobs > 0 and ran >= args.max_jobs:
                        break
            except Exception as exc:
                tb = traceback.format_exc()
                err_txt = f"{datetime.now(timezone.utc).isoformat()} [{worker_id}] {jid}\n{tb}\n"
                (z_jdir / "error.txt").write_text(err_txt, encoding="utf-8")
                with (LOGS_DIR / f"{socket.gethostname()}_errors.log").open("a", encoding="utf-8") as ef:
                    ef.write(err_txt)
                (CLAIMS_DIR / f"{jid}.claim.json").unlink(missing_ok=True)
                failed_this_session.add(jid)
                print(f"[ERROR] {jid}: {exc}\n{tb}", file=sys.stderr, flush=True)
                continue

        if not claimed_any or (args.max_jobs > 0 and ran >= args.max_jobs):
            break

    n_final = refresh_live_csv(manifest)
    print(f"\n[Worker Finished] {worker_id} completed {ran} jobs this session. Campaign progress: {n_final}/{manifest['n_jobs']}.", flush=True)


if __name__ == "__main__":
    main()
