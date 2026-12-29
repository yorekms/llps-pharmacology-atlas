#!/usr/bin/env python3
r"""Turnkey Multi-GPU Distributed Simulation Runner for Project 14 (Sim_P14):
NPM1c+ (W288fs) AML Nuclear C-Body Condensate, KMT2A/NUP98/Menin Recruitment,
2VXD Unfolding & 4GQ6 Menin-MLL1 Revumenib-Resistance MD, and Oncology Drug-Sponge Redesign (36 Jobs).

All CALVADOS-2 CG jobs use EXACT physical Debye-Huckel screening (NO /1000.0 bug!) and log
debye_length_nm, unclipped c_dil_raw, f_core40, and r_coloc.
All Explicit-Water MD jobs use Amber14 + TIP3P-FB + 150 mM KCl with barostat-paused NVT heating
and chain-aware PBC unwrapping.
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
MANIFEST_PATH = ROOT / "p14_manifest.json"
ASSETS_PDB_DIR = ROOT / "assets" / "pdbs"
CLAIMS_DIR = ROOT / "claims"
RESULTS_DIR = ROOT / "results"
LOGS_DIR = ROOT / "logs"
SUMMARY_CSV = ROOT / "LIVE_SIM_P14_NPM1C_SUMMARY.csv"
LOCAL_CACHE = Path(os.environ.get("USERPROFILE", str(Path.home()))) / ".sim_p14_npm1c_local_work"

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

# CALVADOS-2 AA + pSer/pThr + calibrated oncology small-molecule probe beads
# Tuple: (sigma_nm, lambda_stickiness, mass_da, fixed_q_or_None_for_HH)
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
    "p": (0.560, 0.200, 167.08, None),  # pSer/pThr (-1.95 @ pH 7.4)
    # Oncology & cross-atlas small-molecule probes (2-bead pharmacophore models)
    "v": (0.660, 0.840, 434.2, +0.5),   # Venetoclax (vv -> Q=+1.0, MW 868.4, high arom/logP)
    "i": (0.610, 0.680, 246.8, +1.0),   # Imatinib (ii -> Q=+2.0, MW 493.6, piperazine dication)
    "o": (0.610, 0.650, 247.3, 0.0),    # IMAT_MOD1 morpholine bioisostere (oo -> Q=0.0, MW 494.6)
    "x": (0.620, 0.720, 271.8, +0.5),   # Doxorubicin (xx -> Q=+1.0, MW 543.5, anthracycline)
    "r": (0.630, 0.660, 315.4, +0.5),   # Revumenib / SNDX-5613 (rr -> Q=+1.0, MW 630.8, Menin-i)
    "c": (0.590, 0.460, 234.2, -1.0),   # Cromolyn dianion control (cc -> Q=-2.0, MW 468.4)
}


def residue_charge_hh(aa: str, ph: float) -> float:
    entry = CALVADOS2_AA.get(aa, CALVADOS2_AA["S"])
    if entry[3] is not None:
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
    if n_beads <= 5:
        idx = np.arange(n_beads, dtype=float)
        return np.column_stack([np.zeros(n_beads), np.zeros(n_beads), (idx - 0.5 * (n_beads - 1)) * 0.38])
    d_xy = math.sqrt(max(0.01, 0.38**2 - z_rise**2))
    d_th = 2.0 * math.asin(min(0.95, d_xy / (2.0 * radius_nm)))
    idx = np.arange(n_beads, dtype=float)
    ang = idx * d_th
    return np.column_stack([radius_nm * np.cos(ang), radius_nm * np.sin(ang), (idx - 0.5 * (n_beads - 1)) * z_rise])


# =============================================================================
# ENGINE 1 (Suites P14A & P14C): CALVADOS-2 NPM1c+ AML C-Body & Drug Sponge
# =============================================================================
def run_p14_calvados_job(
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

    assert_physical_debye_calibration()
    params = job["params"]
    components: list[dict[str, Any]] = params["components"]
    focal_species = params.get("focal_species", components[-1]["name"])
    scaffold_species = params.get("scaffold_species", components[0]["name"])
    temp_k = float(params.get("temperature_K", 310.15))
    ph = float(params.get("pH", 7.4))
    ionic_m = float(params.get("ionic_M", 0.15))
    init_geom = params.get("init_geometry", "slab")
    box_nm = [float(x) for x in params.get("box_nm", [18.0, 18.0, 90.0])]
    steps_total = int(override_steps if override_steps is not None else params.get("steps", 3000000))
    save_every = min(steps_total, max(5, int(params.get("save_every", 30000))))
    seed = int(params.get("seed", 14001))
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
        macro_specs = []
        probe_specs = []
        max_val, max_len = 1, 1
        for comp in components:
            nm, sq, n_m = comp["name"], comp["sequence"], int(comp["n_molecules"])
            val = int(comp.get("oligomer_valency", 1))
            folded_tail = bool(comp.get("folded_cterm_shield", False))
            if len(sq) < 10 and val == 1:
                for _ in range(n_m):
                    probe_specs.append((nm, sq, val, False))
            else:
                max_val = max(max_val, val)
                max_len = max(max_len, len(sq))
                for _ in range(n_m):
                    macro_specs.append((nm, sq, val, folded_tail))

        rng.shuffle(macro_specs)
        rng.shuffle(probe_specs)
        n_macro = len(macro_specs)

        cell_xy = 5.0 if max_val > 1 else 2.6
        cell_z = max(3.4, max_len * 0.055 + 2.4)
        nx = max(3, int(math.floor(box_nm[0] / cell_xy)))
        ny = max(3, int(math.floor(box_nm[1] / cell_xy)))
        if nx * cell_xy > box_nm[0]:
            box_nm[0] = nx * cell_xy + 0.6
        if ny * cell_xy > box_nm[1]:
            box_nm[1] = ny * cell_xy + 0.6
        nz_need = max(1, int(math.ceil(n_macro / float(nx * ny))))
        flank_nm = 14.0 if probe_specs else 0.0
        box_nm[2] = max(box_nm[2], (nz_need + 2.5) * cell_z + flank_nm)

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
        m_perm = rng.permutation(len(slots))[:n_macro]

        p_slots = []
        if probe_specs:
            pnx, pny = max(4, int(box_nm[0] // 2.2)), max(4, int(box_nm[1] // 2.2))
            pdx, pdy = box_nm[0] / pnx, box_nm[1] / pny
            zb = np.concatenate([
                np.arange(1.8, max(2.4, z_lo - 1.8), 2.2),
                np.arange(min(box_nm[2] - 2.4, z_hi + 1.8), box_nm[2] - 1.4, 2.2),
            ])
            if zb.size == 0:
                zb = np.array([2.0, box_nm[2] - 2.0])
            p_slots = [np.array([(ix + 0.5) * pdx, (iy + 0.5) * pdy, float(z)]) for z in zb for ix in range(pnx) for iy in range(pny)]
            p_perm = rng.permutation(len(p_slots))[: len(probe_specs)]
        else:
            p_perm = np.array([], dtype=int)

        system = openmm.System()
        system.setDefaultPeriodicBoxVectors(
            openmm.Vec3(box_nm[0], 0.0, 0.0),
            openmm.Vec3(0.0, box_nm[1], 0.0),
            openmm.Vec3(0.0, 0.0, box_nm[2]),
        )
        bond_f = openmm.HarmonicBondForce()
        bond_f.setUsesPeriodicBoundaryConditions(True)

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

        placed = [(slots[int(m_perm[i])], *sp) for i, sp in enumerate(macro_specs)] + [
            (p_slots[int(p_perm[i])], *sp) for i, sp in enumerate(probe_specs)
        ]

        positions = []
        species_labels = []
        masses_da = []
        for center, nm, sq, val, folded_tail in placed:
            core_idx = None
            if val > 1:
                core_idx = system.addParticle(450.0 * val)
                nb_f.addParticle([0.90, 0.22, 0.0])
                positions.append(center.copy())
                species_labels.append(f"{nm}_CORE")
                masses_da.append(450.0 * val)
            h_loc = _build_helical_offsets(len(sq), radius_nm=0.60 if val > 1 else 0.72)
            if val > 1:
                h_loc = h_loc - h_loc[0]
            for arm in range(val):
                arm_off = np.array([1.35 * math.cos(2.0 * math.pi * arm / val), 1.35 * math.sin(2.0 * math.pi * arm / val), 0.0]) if val > 1 else np.zeros(3)
                prev_idx = core_idx
                is_prot = len(sq) >= 10
                # For folded WT NPM1 3-helix C-terminal bundle, scale buried hydrophobic stickiness in last 52 aa by 0.55x (Tesei folded-domain burial)
                fold_start = len(sq) - 52 if (folded_tail and len(sq) > 60) else len(sq)
                for ri, aa in enumerate(sq):
                    sig, lam0, m_da, _ = CALVADOS2_AA.get(aa, CALVADOS2_AA["S"])
                    if ri >= fold_start:
                        lam0 = lam0 * 0.55
                    qv = residue_charge_hh(aa, ph)
                    if is_prot and core_idx is None and ri == 0:
                        qv += 0.5
                    if is_prot and ri == len(sq) - 1:
                        qv -= 0.5
                    pi = system.addParticle(m_da)
                    nb_f.addParticle([sig, lam0, qv])
                    positions.append(center + arm_off + h_loc[ri])
                    species_labels.append(nm)
                    masses_da.append(m_da)
                    if prev_idx is not None:
                        r0 = float(np.linalg.norm(positions[pi] - positions[prev_idx])) if prev_idx == core_idx else 0.38
                        bond_f.addBond(prev_idx, pi, min(r0, 1.45), 8033.0)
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

    unique_species = list(dict.fromkeys(c["name"] for c in components))
    sp_arr = np.asarray(species_labels)
    mass_arr = np.asarray(masses_da, dtype=float)
    core_ref_mask = sp_arr == scaffold_species
    if not np.any(core_ref_mask):
        core_ref_mask = sp_arr == unique_species[0]

    z_bins = 80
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
        sim.minimizeEnergy(tolerance=25.0 * u.kilojoules_per_mole / u.nanometer, maxIterations=800 if override_steps is None else 40)
        sim.context.setVelocitiesToTemperature(temp_k * u.kelvin, seed)
        sim.saveCheckpoint(str(chk_path))

    t0 = time.perf_counter()
    while done_steps < steps_total:
        if STOP_REQUESTED:
            sim.saveCheckpoint(str(chk_path))
            np.savez_compressed(npz_path, lz_nm=box_nm[2], **{nm: np.asarray(v) for nm, v in sp_hists.items() if v})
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
            raise RuntimeError(f"Non-finite CG energy/coords at step {done_steps}")

        lx, ly, lz = [float(st.getPeriodicBoxVectors(asNumpy=True).value_in_unit(u.nanometer)[i, i]) for i in range(3)]
        z_ref = np.mod(pos_nm[core_ref_mask, 2], lz)
        ang = 2.0 * np.pi * z_ref / lz
        z_com = (math.atan2(float(np.mean(np.sin(ang))), float(np.mean(np.cos(ang)))) % (2.0 * math.pi)) * lz / (2.0 * math.pi)
        z_cent = np.mod(pos_nm[:, 2] - z_com + 0.5 * lz, lz)

        bin_vol_ml = (lx * ly * (lz / z_bins)) * 1e-21
        for nm in unique_species:
            msk = sp_arr == nm
            h_da, _ = np.histogram(z_cent[msk], bins=z_bins, range=(0.0, lz), weights=mass_arr[msk])
            rho = (h_da / 6.02214076e23) * 1000.0 / bin_vol_ml
            sp_hists[nm].append(rho.astype(np.float32))

        sim.saveCheckpoint(str(chk_path))
        prog_json.write_text(json.dumps({"done_steps": done_steps, "total_steps": steps_total, "pct": round(100.0 * done_steps / steps_total, 1), "potential_kJ_mol": round(ep, 1), "debye_length_nm": round(lambda_d_nm, 4), "updated_epoch": round(time.time(), 1)}, indent=2), encoding="utf-8")
        if (done_steps // save_every) % 10 == 0 or done_steps == steps_total:
            np.savez_compressed(npz_path, lz_nm=box_nm[2], **{nm: np.asarray(v) for nm, v in sp_hists.items()})
            if override_steps is None:
                sync_dir_with_retry(local_dir, z_dir)
                touch_claim(job["job_id"], worker_id, round(100.0 * done_steps / steps_total, 1))
            print(f"   [P14CG {100.0*done_steps/steps_total:5.1f}%] {done_steps:,}/{steps_total:,} | Ep={ep:,.0f} | ld={lambda_d_nm:.4f} nm", flush=True)

    np.savez_compressed(npz_path, lz_nm=box_nm[2], **{nm: np.asarray(v) for nm, v in sp_hists.items()})

    core_sl = slice(int(z_bins * 0.42), int(z_bins * 0.58))
    core40_sl = slice(int(z_bins * 0.30), int(z_bins * 0.70))
    dil_idx = np.r_[0 : int(z_bins * 0.18), int(z_bins * 0.82) : z_bins]

    metrics_out: dict[str, Any] = {}
    mean_profiles: dict[str, np.ndarray] = {}
    for nm in unique_species:
        arr = np.asarray(sp_hists[nm], dtype=float)
        eq = arr[max(0, len(arr) // 2) :]
        mean_p = np.mean(eq, axis=0)
        mean_profiles[nm] = mean_p
        c_core = float(np.mean(mean_p[core_sl]))
        c_dil_raw = float(np.mean(mean_p[dil_idx]))
        c_dil = max(0.02, c_dil_raw)
        kp_core = c_core / c_dil
        f_core40 = float(np.sum(mean_p[core40_sl]) / max(1e-8, np.sum(mean_p)))
        blocks = np.array_split(eq, min(5, max(1, len(eq))))
        b_kps = [float(np.mean(b[:, core_sl])) / max(0.02, float(np.mean(b[:, dil_idx]))) for b in blocks]
        kp_sem = float(np.std(b_kps, ddof=1) / math.sqrt(len(b_kps))) if len(b_kps) > 1 else 0.0

        metrics_out[f"c_dense_{nm}"] = round(c_core, 3)
        metrics_out[f"c_dil_raw_{nm}"] = round(c_dil_raw, 4)
        metrics_out[f"f_core40_{nm}"] = round(f_core40, 4)
        metrics_out[f"Kp_{nm}"] = round(kp_core, 3)
        metrics_out[f"Kp_{nm}_SEM"] = round(kp_sem, 3)
        if nm == focal_species:
            metrics_out["focal_species"] = focal_species
            metrics_out["Kp_focal"] = round(kp_core, 3)
            metrics_out["Kp_focal_SEM"] = round(kp_sem, 3)
            metrics_out["c_dil_raw_focal_mg_mL"] = round(c_dil_raw, 4)
            metrics_out["f_core40_focal"] = round(f_core40, 4)

    r_coloc = None
    if len(unique_species) >= 2:
        p0, p1 = mean_profiles[unique_species[0]], mean_profiles[unique_species[1]]
        if np.std(p0) > 1e-9 and np.std(p1) > 1e-9:
            r_coloc = round(float(np.corrcoef(p0, p1)[0, 1]), 4)

    if override_steps is None:
        sync_dir_with_retry(local_dir, z_dir)

    return {
        "status": "COMPLETED",
        "platform": plat_used,
        "particle_count": int(system.getNumParticles()),
        "ionic_M": round(ionic_m, 3),
        "debye_length_nm": round(lambda_d_nm, 4),
        "init_geometry": init_geom,
        "box_nm": [round(x, 2) for x in box_nm],
        "r_coloc": r_coloc,
        "params_sha256": params_sha,
        "elapsed_min": round((time.perf_counter() - t0) / 60.0, 2),
        **metrics_out,
    }


# =============================================================================
# ENGINE 2 (Suite P14B): Explicit-Water Amber14 + TIP3P-FB + 150 mM KCl MD
# =============================================================================
def _extract_pdb_chains(src_pdb: Path, dst_pdb: Path, keep_chains: list[str]) -> None:
    lines_out = []
    for line in src_pdb.read_text(encoding="utf-8", errors="ignore").splitlines():
        if line.startswith("ENDMDL"):
            break
        if line.startswith(("ATOM  ", "TER   ")):
            if len(line) > 21 and line[21] in keep_chains:
                lines_out.append(line)
    lines_out.append("END")
    dst_pdb.write_text("\n".join(lines_out) + "\n", encoding="utf-8")


def _unwrap_chainwise_against_ref(xyz_raw: np.ndarray, box_raw: np.ndarray, chain_ids: np.ndarray) -> np.ndarray:
    """PBC-safe chain-aware unwrapping (prevents multi-chain/fragment wrap jumps)."""
    out = xyz_raw.astype(np.float64).copy()
    n_frames = out.shape[0]
    unique_ch = list(dict.fromkeys(chain_ids.tolist()))
    for ch in unique_ch:
        idx = np.where(chain_ids == ch)[0]
        if idx.size == 0:
            continue
        # Step 1: unwrap sequentially in time for anchor atom of this chain
        for f in range(1, n_frames):
            box_diag = np.diag(box_raw[f])
            d_com = np.mean(out[f, idx], axis=0) - np.mean(out[f - 1, idx], axis=0)
            shift = np.round(d_com / box_diag) * box_diag
            out[f, idx] -= shift
    # Step 2: align secondary chains (e.g. MLL1 peptide B) to primary chain A in frame 0 minimum image
    if len(unique_ch) > 1:
        idx0 = np.where(chain_ids == unique_ch[0])[0]
        for ch in unique_ch[1:]:
            idx = np.where(chain_ids == ch)[0]
            for f in range(n_frames):
                box_diag = np.diag(box_raw[f])
                d_com = np.mean(out[f, idx], axis=0) - np.mean(out[f, idx0], axis=0)
                shift = np.round(d_com / box_diag) * box_diag
                out[f, idx] -= shift
    return out


def _kabsch_rmsd(P: np.ndarray, Q: np.ndarray) -> tuple[float, np.ndarray]:
    Pc = P - P.mean(axis=0)
    Qc = Q - Q.mean(axis=0)
    H = Pc.T @ Qc
    U, _, Vt = np.linalg.svd(H)
    d = np.linalg.det(Vt.T @ U.T)
    R = Vt.T @ np.diag([1.0, 1.0, 1.0 if d >= 0 else -1.0]) @ U.T
    P_rot = Pc @ R.T
    rmsd = float(np.sqrt(np.mean(np.sum((P_rot - Qc) ** 2, axis=1))))
    return rmsd, P_rot


def run_p14_allatom_job(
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
    from pdbfixer import PDBFixer

    params = job["params"]
    pdb_file = ASSETS_PDB_DIR / params["pdb_file"]
    keep_chains = list(params.get("keep_chains", ["A"]))
    mutations = dict(params.get("mutations", {}))  # {"A": ["TRP-48-CYS", ...]}
    temp_k = float(params.get("temperature_K", 310.15))
    ionic_m = float(params.get("ionic_M", 0.15))
    steps_total = int(override_steps if override_steps is not None else params.get("steps", 7500000))  # 15 ns @ 2 fs
    save_every = min(steps_total, max(5, int(params.get("save_every", 50000))))
    seed = int(params.get("seed", 14101))

    platform, prop, plat_used = resolve_openmm_platform(plat_req, dev_idx)
    if override_steps is None and not (z_dir / "restart.chk").is_file() and not (z_dir / "progress.json").is_file():
        shutil.rmtree(local_dir, ignore_errors=True)
    local_dir.mkdir(parents=True, exist_ok=True)
    if override_steps is None and z_dir.is_dir():
        sync_dir_with_retry(z_dir, local_dir)

    sys_xml = local_dir / "system.xml"
    solv_pdb = local_dir / "solvated.pdb"
    ca_meta = local_dir / "ca_meta.json"
    chk_path = local_dir / "restart.chk"
    prog_json = local_dir / "progress.json"
    ca_traj_npz = local_dir / "ca_trajectory.npz"

    if not sys_xml.is_file() or not solv_pdb.is_file():
        clean_in = local_dir / "input_chains.pdb"
        _extract_pdb_chains(pdb_file, clean_in, keep_chains)
        fixer = PDBFixer(filename=str(clean_in))
        fixer.findNonstandardResidues()
        fixer.replaceNonstandardResidues()
        fixer.removeHeterogens(keepWater=False)
        for ch_id, mut_list in mutations.items():
            if mut_list:
                fixer.applyMutations(mut_list, ch_id)
        fixer.findMissingResidues()
        fixer.missingResidues = {}
        fixer.findMissingAtoms()
        fixer.addMissingAtoms()
        fixer.addMissingHydrogens(7.4)

        ff = app.ForceField("amber14-all.xml", "amber14/tip3pfb.xml")
        modeller = app.Modeller(fixer.topology, fixer.positions)
        modeller.addSolvent(
            ff,
            model="tip3p",
            padding=1.0 * u.nanometer,
            ionicStrength=ionic_m * u.molar,
            positiveIon="K+",
            negativeIon="Cl-",
        )
        system = ff.createSystem(
            modeller.topology,
            nonbondedMethod=app.PME,
            nonbondedCutoff=1.0 * u.nanometer,
            constraints=app.HBonds,
            hydrogenMass=1.5 * u.amu,
        )
        baro = openmm.MonteCarloBarostat(1.0 * u.bar, temp_k * u.kelvin, 25)
        system.addForce(baro)

        with solv_pdb.open("w", encoding="utf-8") as fh:
            app.PDBFile.writeFile(modeller.topology, modeller.positions, fh, keepIds=True)
        sys_xml.write_text(openmm.XmlSerializer.serialize(system), encoding="utf-8")

        ca_idx, ca_res, ca_ch = [], [], []
        for atom in modeller.topology.atoms():
            if atom.name == "CA":
                ca_idx.append(atom.index)
                ca_res.append(int(atom.residue.id))
                ca_ch.append(atom.residue.chain.id)
        ca_meta.write_text(json.dumps({"ca_idx": ca_idx, "ca_res": ca_res, "ca_ch": ca_ch, "n_atoms": system.getNumParticles()}), encoding="utf-8")
    else:
        system = openmm.XmlSerializer.deserialize(sys_xml.read_text(encoding="utf-8"))
        pdb_obj = app.PDBFile(str(solv_pdb))
        modeller_top = pdb_obj.topology
        modeller_pos = pdb_obj.positions

    pdb_obj = app.PDBFile(str(solv_pdb))
    mdata = json.loads(ca_meta.read_text(encoding="utf-8"))
    ca_idx = np.asarray(mdata["ca_idx"], dtype=int)
    ca_res = np.asarray(mdata["ca_res"], dtype=int)
    ca_ch = np.asarray(mdata["ca_ch"])

    baro_force = None
    for fi in range(system.getNumForces()):
        frc = system.getForce(fi)
        if isinstance(frc, openmm.MonteCarloBarostat):
            baro_force = frc
            break

    integ = openmm.LangevinMiddleIntegrator(temp_k * u.kelvin, 1.0 / u.picosecond, 0.002 * u.picosecond)
    integ.setRandomNumberSeed(seed)
    sim = app.Simulation(pdb_obj.topology, system, integ, platform, prop)

    done_steps = 0
    ca_frames: list[np.ndarray] = []
    box_frames: list[np.ndarray] = []

    if chk_path.is_file() and prog_json.is_file() and ca_traj_npz.is_file():
        done_steps = int(json.loads(prog_json.read_text(encoding="utf-8")).get("done_steps", 0))
        sim.loadCheckpoint(str(chk_path))
        old = np.load(ca_traj_npz)
        ca_frames = list(old["ca_nm"])
        box_frames = list(old["box_nm"])
    else:
        sim.context.setPositions(pdb_obj.positions)
        sim.minimizeEnergy(tolerance=10.0 * u.kilojoules_per_mole / u.nanometer, maxIterations=2500 if override_steps is None else 500)
        # Barostat-paused 2-stage soft NVT heating ramp (1 fs dt, high friction) to eliminate startup NaN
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
        st0 = sim.context.getState(getPositions=True, enforcePeriodicBox=True)
        ca_frames.append(st0.getPositions(asNumpy=True).value_in_unit(u.nanometer)[ca_idx].astype(np.float32))
        box_frames.append(st0.getPeriodicBoxVectors(asNumpy=True).value_in_unit(u.nanometer).astype(np.float32))
        sim.saveCheckpoint(str(chk_path))

    t0 = time.perf_counter()
    while done_steps < steps_total:
        if STOP_REQUESTED:
            sim.saveCheckpoint(str(chk_path))
            np.savez_compressed(ca_traj_npz, ca_nm=np.asarray(ca_frames), box_nm=np.asarray(box_frames), ca_res=ca_res, ca_ch=ca_ch)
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
            raise RuntimeError(f"Non-finite MD state at step {done_steps}")
        ca_frames.append(pos_nm[ca_idx].astype(np.float32))
        box_frames.append(st.getPeriodicBoxVectors(asNumpy=True).value_in_unit(u.nanometer).astype(np.float32))

        sim.saveCheckpoint(str(chk_path))
        prog_json.write_text(json.dumps({"done_steps": done_steps, "total_steps": steps_total, "pct": round(100.0 * done_steps / steps_total, 1), "potential_kJ_mol": round(ep, 1), "updated_epoch": round(time.time(), 1)}, indent=2), encoding="utf-8")
        if (done_steps // save_every) % 10 == 0 or done_steps == steps_total:
            np.savez_compressed(ca_traj_npz, ca_nm=np.asarray(ca_frames), box_nm=np.asarray(box_frames), ca_res=ca_res, ca_ch=ca_ch)
            if override_steps is None:
                sync_dir_with_retry(local_dir, z_dir)
                touch_claim(job["job_id"], worker_id, round(100.0 * done_steps / steps_total, 1))
            print(f"   [P14MD {100.0*done_steps/steps_total:5.1f}%] {done_steps*0.000002:.2f}/{steps_total*0.000002:.2f} ns | Ep={ep:,.0f}", flush=True)

    np.savez_compressed(ca_traj_npz, ca_nm=np.asarray(ca_frames), box_nm=np.asarray(box_frames), ca_res=ca_res, ca_ch=ca_ch)

    xyz_u = _unwrap_chainwise_against_ref(np.asarray(ca_frames), np.asarray(box_frames), ca_ch)
    ref = xyz_u[0]
    eq_start = max(1, len(xyz_u) // 2)
    aligned = []
    rmsds = []
    for f in range(eq_start, len(xyz_u)):
        r_nm, p_rot = _kabsch_rmsd(xyz_u[f], ref)
        rmsds.append(r_nm * 10.0)
        aligned.append(p_rot)
    aligned_arr = np.asarray(aligned)
    mean_xyz = np.mean(aligned_arr, axis=0)
    rmsf_A = np.sqrt(np.mean(np.sum((aligned_arr - mean_xyz) ** 2, axis=2), axis=0)) * 10.0

    r1_lo, r1_hi = params.get("region1_res", [1, 54])
    r2_lo, r2_hi = params.get("region2_res", [38, 54])
    m1 = (ca_ch == keep_chains[0]) & (ca_res >= r1_lo) & (ca_res <= r1_hi)
    m2 = (ca_ch == keep_chains[0]) & (ca_res >= r2_lo) & (ca_res <= r2_hi)
    rmsf_r1 = float(np.mean(rmsf_A[m1])) if np.any(m1) else float(np.mean(rmsf_A))
    rmsf_r2 = float(np.mean(rmsf_A[m2])) if np.any(m2) else float(np.mean(rmsf_A))

    def _pair_dist_A(pair: list[Any] | None) -> float | None:
        if not pair or len(pair) != 2:
            return None
        (c1, r1), (c2, r2) = pair
        i1 = np.where((ca_ch == c1) & (ca_res == r1))[0]
        i2 = np.where((ca_ch == c2) & (ca_res == r2))[0]
        if i1.size == 0 or i2.size == 0:
            return None
        d = np.linalg.norm(xyz_u[eq_start:, i1[0], :] - xyz_u[eq_start:, i2[0], :], axis=1) * 10.0
        return round(float(np.mean(d)), 3)

    l1 = _pair_dist_A(params.get("latch1_pair"))
    l2 = _pair_dist_A(params.get("latch2_pair"))

    if override_steps is None:
        sync_dir_with_retry(local_dir, z_dir)

    return {
        "status": "COMPLETED",
        "platform": plat_used,
        "ionic_M": round(ionic_m, 3),
        "n_solvated_atoms": int(system.getNumParticles()),
        "unwrapped_rmsd_eq_A": round(float(np.mean(rmsds)), 3),
        "rmsf_region1_mean_A": round(rmsf_r1, 3),
        "rmsf_region2_mean_A": round(rmsf_r2, 3),
        "latch1_dist_A": l1,
        "latch2_dist_A": l2,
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


def try_claim_job(job_id: str, worker_id: str, stale_min: float = 30.0) -> bool:
    if _done_file(job_id).is_file():
        return False
    cf = _claim_file(job_id)
    if cf.is_file():
        try:
            d = json.loads(cf.read_text(encoding="utf-8"))
            if (time.time() - float(d.get("heartbeat_epoch", 0))) / 60.0 < stale_min:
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
        "job_id", "suite", "engine", "status", "worker_id", "platform", "ionic_M", "init_geometry",
        "elapsed_min", "completed_utc", "focal_species", "Kp_focal", "Kp_focal_SEM", "c_dil_raw_focal_mg_mL",
        "f_core40_focal", "debye_length_nm", "r_coloc", "n_solvated_atoms", "unwrapped_rmsd_eq_A",
        "rmsf_region1_mean_A", "rmsf_region2_mean_A", "latch1_dist_A", "latch2_dist_A",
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
    n_tot = len(manifest["jobs"])
    n_done, n_run = 0, 0
    print("=" * 92)
    print(f"  SIM_P14: NPM1c+ AML NUCLEAR C-BODY & ONCOLOGY DRUG-SPONGE ATLAS ({n_tot} JOBS)")
    print("=" * 92)
    for job in manifest["jobs"]:
        jid = job["job_id"]
        if _done_file(jid).is_file():
            n_done += 1
            d = json.loads(_done_file(jid).read_text(encoding="utf-8"))
            extra = f"Kp={d.get('Kp_focal','')} ld={d.get('debye_length_nm','')}" if "calvados" in job["engine"] else f"RMSD={d.get('unwrapped_rmsd_eq_A','')}A"
            print(f"  [DONE   ] {jid:54s} | {extra:22s} | {d.get('elapsed_min',0):4.1f} min")
        elif _claim_file(jid).is_file():
            n_run += 1
            try:
                c = json.loads(_claim_file(jid).read_text(encoding="utf-8"))
                print(f"  [RUNNING] {jid:54s} | {c.get('pct',0):5.1f}% on {c.get('host','?')}")
            except Exception:
                print(f"  [RUNNING] {jid:54s}")
        else:
            print(f"  [QUEUED ] {jid:54s}")
    print("-" * 92)
    print(f"  Completed: {n_done} / {n_tot}  |  Running: {n_run}  |  CSV: {SUMMARY_CSV.name}")
    print("=" * 92)


def main() -> None:
    parser = argparse.ArgumentParser(description="Sim_P14 NPM1c+ AML multi-GPU runner")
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
        fn = run_p14_calvados_job if "calvados" in job["engine"] else run_p14_allatom_job
        res = fn(job, tmp_dir, tmp_dir, worker_id, args.platform, args.device, override_steps=args.test_steps)
        print(json.dumps(res, indent=2))
        shutil.rmtree(tmp_dir, ignore_errors=True)
        return

    _, _, plat_used = resolve_openmm_platform(args.platform, args.device)
    print("=" * 88)
    print(f"  SIM_P14 WORKER: {worker_id} | Platform: {plat_used} | Debye Check: PASS")
    print("=" * 88, flush=True)

    while not STOP_REQUESTED:
        claimed_job = None
        for job in manifest["jobs"]:
            if try_claim_job(job["job_id"], worker_id):
                claimed_job = job
                break
        if claimed_job is None:
            print("[Queue] All 36 Sim_P14 jobs completed or claimed by peers. Exiting cleanly.", flush=True)
            break

        jid = claimed_job["job_id"]
        print(f"\n>>> [{worker_id}] Claimed {jid} ({claimed_job['suite']}) ...", flush=True)
        local_jdir = LOCAL_CACHE / jid
        z_jdir = RESULTS_DIR / jid
        try:
            fn = run_p14_calvados_job if "calvados" in claimed_job["engine"] else run_p14_allatom_job
            res = fn(claimed_job, local_jdir, z_jdir, worker_id, args.platform, args.device)
            if res.get("status") == "COMPLETED":
                full_out = {
                    "job_id": jid,
                    "suite": claimed_job["suite"],
                    "engine": claimed_job["engine"],
                    "worker_id": worker_id,
                    "host": socket.gethostname(),
                    "os": py_platform.platform(),
                    "completed_utc": datetime.now(timezone.utc).isoformat(),
                    **res,
                }
                z_jdir.mkdir(parents=True, exist_ok=True)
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
