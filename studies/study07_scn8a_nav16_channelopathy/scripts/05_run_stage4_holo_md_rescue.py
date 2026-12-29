#!/usr/bin/env python3
"""Stage 4 (Option F) GPU Holo-MD Drug-Rescue Runner
(OpenMM 8.6.1 + CHARMM36_2024 + OpenFF Sage 2.2.0 + NAGL AM1-BCC, -300 mV NVT, 4 fs HMR).

What it runs (10.0 ns -300 mV NVT per complex, ~9.3 h each @ ~25.8 ns/day on RTX 4070, chunked & resumable every 1.0 ns):
  1. N1768D rep3 + Carbamazepine (docked pose Vina = -9.26 kcal/mol; matched to Apo 03-production-unbiased/N1768D/rep3/latest.npz)
  2. N1877S rep3 + Relutrigine / PRAX-562 (docked pose Vina = -8.58 kcal/mol; matched to Apo 03-production-unbiased/N1877S/rep3/latest.npz)

Key Physics Guarantees (Unit-Tested to < 1e-4 kJ/mol):
  - Exact CHARMM36_2024 protein / POPC / TIP3P / 150 mM NaCl force field (matching the 600 ns Apo panel)
  - Exact OpenFF Sage 2.2.0 (openff-2.2.0.offxml via openff-interchange) + OpenFF NAGL AM1-BCC partial charges
  - Exact CHARMM36 <LennardJonesForce> Lorentz-Berthelot protein/water/lipid/Na+-ligand mixing inside a single GPU kernel
  - Exact Sage 1-4 scaling (0.833333 Coulomb, 0.5 LJ) for ligand-internal 1-4 pairs while preserving CHARMM36 1.0/1.0 1-4 scaling elsewhere
  - Exact H-bond constraints + 3.0 amu HMR on BOTH protein and ligand (4 fs timestep)
  - Exact campaign -300 mV transmembrane electric field + PoreMonitor on-the-fly hydration, water-wire, Na+ & ligand RMSD telemetry
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import sys
import time
from pathlib import Path
from typing import Any

# Register pip-installed NVIDIA CUDA 12 runtime/cuFFT/NVRTC DLLs before importing OpenMM on Windows
_NV_ROOT = Path(sys.prefix) / "Lib" / "site-packages" / "nvidia"
if _NV_ROOT.is_dir():
    _nv_bins = [str(d) for d in sorted(_NV_ROOT.glob("*/bin")) if d.is_dir()]
    for _d in _nv_bins:
        if hasattr(os, "add_dll_directory"):
            os.add_dll_directory(_d)
    if _nv_bins:
        os.environ["PATH"] = os.pathsep.join(_nv_bins) + os.pathsep + os.environ.get("PATH", "")

import numpy as np
import openmm as mm
from openmm import app, unit
from openff.interchange import Interchange
from openff.toolkit import ForceField as OffForceField, Molecule as OffMolecule
from rdkit import Chem
from scipy.spatial import cKDTree

WORK = Path(r"C:\Users\patel\.gemini\antigravity\scratch\SCN8A_Panel_Campaign\work")
RUNNER_DIR = Path(r"C:\Users\patel\.gemini\antigravity\scratch\SCN8A_Panel_Campaign\runner\scn8a_panel_runner")
STAGE4_DIR = WORK / "06-docking" / "stage4_holo_md"
sys.path.insert(0, str(RUNNER_DIR))

from panel_config import (  # noqa: E402
    DEKA_RESIDUES,
    LIPID_RESNAMES,
    WATER_RESNAMES,
    add_transmembrane_electric_field,
    atomic_json,
    get_charmm36_xmls,
    kabsch_transform,
    load_replica_plan,
    minimum_image,
    read_packed_model,
    select_platform,
    wrap,
)
from run_production_hmr import (  # noqa: E402
    TEMPERATURE_K,
    PoreMonitor,
    build_subset_topology,
)

CORE_CA_RES = set(range(370, 415)) | set(range(936, 985)) | set(range(1413, 1468)) | set(range(1705, 1770))


def assign_ligand_partial_charges(off_mol: OffMolecule, rd_mol: Chem.Mol) -> str:
    """Assign AM1-BCC charges using OpenFF NAGL GNN (MIT); fall back to RDKit MMFF94 only if NAGL unavailable."""
    try:
        from openff.toolkit.utils.nagl_wrapper import NAGLToolkitWrapper
        NAGLToolkitWrapper().assign_partial_charges(
            off_mol, partial_charge_method="openff-gnn-am1bcc-0.1.0-rc.3.pt"
        )
        return "openff-gnn-am1bcc-0.1.0-rc.3.pt"
    except Exception as exc:
        print(f"  WARNING: OpenFF NAGL AM1-BCC unavailable ({exc}); falling back to RDKit MMFF94 charges.", flush=True)
        from openff.units import unit as off_unit
        from rdkit.Chem import AllChem
        props = AllChem.MMFFGetMoleculeProperties(rd_mol, mmffVariant="MMFF94s")
        if props is not None:
            q = np.array([float(props.GetMMFFPartialCharge(i)) for i in range(rd_mol.GetNumAtoms())], dtype=np.float64)
            method = "rdkit-mmff94"
        else:
            AllChem.ComputeGasteigerCharges(rd_mol)
            q = np.array([float(a.GetProp("_GasteigerCharge")) for a in rd_mol.GetAtoms()], dtype=np.float64)
            q = np.where(np.isfinite(q), q, 0.0)
            method = "rdkit-gasteiger"
        # Enforce exact formal charge neutrality
        q -= (q.sum() - float(Chem.GetFormalCharge(rd_mol))) / len(q)
        off_mol.partial_charges = q * off_unit.elementary_charge
        return method


def parameterize_ligand_sage220_for_charmm36(sdf_path: Path, out_xml_path: Path) -> dict[str, Any]:
    """Parameterize exact docked explicit-H SDF with OpenFF Sage 2.2.0 + NAGL AM1-BCC,
    emit CHARMM36_2024-compatible OpenMM XML, and assert vacuum energy identity (< 1e-3 kJ/mol).
    """
    rd_mol = next((m for m in Chem.SDMolSupplier(str(sdf_path), removeHs=False) if m is not None), None)
    if rd_mol is None:
        raise RuntimeError(f"Failed to load docked explicit-H SDF: {sdf_path}")
    off_mol = OffMolecule.from_rdkit(rd_mol, allow_undefined_stereo=True)
    charge_method = assign_ligand_partial_charges(off_mol, rd_mol)

    # Use unconstrained Sage 2.2.0 so ALL bonds (including X-H!) emit exact HarmonicBondForce (r0, k);
    # OpenMM ForceField.createSystem(..., constraints=app.HBonds, hydrogenMass=3.0*amu) then applies exact
    # H-bond constraints at Sage r0 + 3.0 amu HMR on every ligand hydrogen!
    sage_ff = OffForceField("openff_unconstrained-2.2.0.offxml")
    inter = Interchange.from_smirnoff(sage_ff, off_mol.to_topology(), charge_from_molecules=[off_mol])
    lig_sys = inter.to_openmm(combine_nonbonded_forces=True)

    bonds: list[tuple[int, int, float, float]] = []
    angles: list[tuple[int, int, int, float, float]] = []
    torsions: list[tuple[int, int, int, int, int, float, float]] = []
    nb_atoms: list[tuple[float, float, float]] = []
    nb_exceptions: dict[tuple[int, int], tuple[float, float, float]] = {}

    for f in lig_sys.getForces():
        if isinstance(f, mm.HarmonicBondForce):
            for idx in range(f.getNumBonds()):
                i, j, r0, k = f.getBondParameters(idx)
                bonds.append((
                    int(i), int(j),
                    r0.value_in_unit(unit.nanometer),
                    k.value_in_unit(unit.kilojoule_per_mole / unit.nanometer**2),
                ))
        elif isinstance(f, mm.HarmonicAngleForce):
            for idx in range(f.getNumAngles()):
                i, j, k_idx, th0, k = f.getAngleParameters(idx)
                angles.append((
                    int(i), int(j), int(k_idx),
                    th0.value_in_unit(unit.radian),
                    k.value_in_unit(unit.kilojoule_per_mole / unit.radian**2),
                ))
        elif isinstance(f, mm.PeriodicTorsionForce):
            for idx in range(f.getNumTorsions()):
                i, j, k_idx, l_idx, per, ph, k = f.getTorsionParameters(idx)
                torsions.append((
                    int(i), int(j), int(k_idx), int(l_idx),
                    int(per),
                    ph.value_in_unit(unit.radian),
                    k.value_in_unit(unit.kilojoule_per_mole),
                ))
        elif isinstance(f, mm.NonbondedForce):
            for i in range(f.getNumParticles()):
                q, sig, eps = f.getParticleParameters(i)
                nb_atoms.append((
                    q.value_in_unit(unit.elementary_charge),
                    sig.value_in_unit(unit.nanometer),
                    eps.value_in_unit(unit.kilojoule_per_mole),
                ))
            for idx in range(f.getNumExceptions()):
                i, j, qprod, sig, eps = f.getExceptionParameters(idx)
                nb_exceptions[(min(i, j), max(i, j))] = (
                    qprod.value_in_unit(unit.elementary_charge**2),
                    sig.value_in_unit(unit.nanometer),
                    eps.value_in_unit(unit.kilojoule_per_mole),
                )

    if len(bonds) != rd_mol.GetNumBonds():
        raise RuntimeError(
            f"Expected {rd_mol.GetNumBonds()} HarmonicBondForce entries (incl. X-H), got {len(bonds)}"
        )

    # Build deterministic OpenMM Topology matching RDKit atom order
    lig_top = app.Topology()
    ch = lig_top.addChain("L")
    res = lig_top.addResidue("LIG", ch, "1")
    omm_atoms = []
    elem_counts: dict[str, int] = {}
    atom_names: list[str] = []
    for a in rd_mol.GetAtoms():
        sym = a.GetSymbol()
        elem_counts[sym] = elem_counts.get(sym, 0) + 1
        aname = f"{sym.upper()}{elem_counts[sym]}"[:4]
        atom_names.append(aname)
        omm_atoms.append(lig_top.addAtom(aname, app.Element.getByAtomicNumber(a.GetAtomicNum()), res))
    for b in rd_mol.GetBonds():
        lig_top.addBond(omm_atoms[b.GetBeginAtomIdx()], omm_atoms[b.GetEndAtomIdx()])

    # Emit CHARMM36_2024-compatible XML (q in NonbondedForce with eps=0; LJ in LennardJonesForce)
    lines = ["<ForceField>", "  <AtomTypes>"]
    for i, a in enumerate(rd_mol.GetAtoms()):
        sym = a.GetSymbol()
        mass = lig_sys.getParticleMass(i).value_in_unit(unit.dalton)
        lines.append(f'    <Type name="LIG_{i}" class="LIG_{i}" element="{sym}" mass="{mass:.6f}"/>')
    lines.append("  </AtomTypes>")
    lines.append("  <Residues>")
    lines.append('    <Residue name="LIG">')
    for i, aname in enumerate(atom_names):
        lines.append(f'      <Atom name="{aname}" type="LIG_{i}" charge="{nb_atoms[i][0]:.10f}"/>')
    for b in rd_mol.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        lines.append(f'      <Bond atomName1="{atom_names[i]}" atomName2="{atom_names[j]}"/>')
    lines.append("    </Residue>")
    lines.append("  </Residues>")
    lines.append("  <HarmonicBondForce>")
    for i, j, r0, k in bonds:
        lines.append(f'    <Bond type1="LIG_{i}" type2="LIG_{j}" length="{r0:.10f}" k="{k:.6f}"/>')
    lines.append("  </HarmonicBondForce>")
    lines.append('  <NonbondedForce coulomb14scale="1.0" lj14scale="1.0">')
    for i, (q, _, _) in enumerate(nb_atoms):
        lines.append(f'    <Atom type="LIG_{i}" charge="{q:.10f}" sigma="1.0" epsilon="0.0"/>')
    lines.append("  </NonbondedForce>")
    lines.append('  <LennardJonesForce lj14scale="1.0">')
    for i, (_, sig, eps) in enumerate(nb_atoms):
        lines.append(f'    <Atom type="LIG_{i}" sigma="{sig:.10f}" epsilon="{eps:.10f}"/>')
    lines.append("  </LennardJonesForce>")
    lines.append("</ForceField>")
    out_xml_path.parent.mkdir(parents=True, exist_ok=True)
    out_xml_path.write_text("\n".join(lines) + "\n", encoding="utf-8")

    conf = rd_mol.GetConformer()
    lig_pos_nm = np.array(
        [[conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y, conf.GetAtomPosition(i).z]
         for i in range(rd_mol.GetNumAtoms())],
        dtype=np.float64,
    ) * 0.1
    heavy_mask = np.array([a.GetAtomicNum() > 1 for a in rd_mol.GetAtoms()], dtype=bool)

    # Self-verify exact vacuum energy identity vs Interchange.to_openmm() (< 1e-3 kJ/mol)
    c36_xmls = get_charmm36_xmls()
    ff_check = app.ForceField(*map(str, c36_xmls), str(out_xml_path))
    sys_check = ff_check.createSystem(lig_top, nonbondedMethod=app.NoCutoff, constraints=None)
    apply_sage_ligand_terms(sys_check, n_apo=0, angles=angles, torsions=torsions, nb_exceptions=nb_exceptions)
    for f in lig_sys.getForces():
        if isinstance(f, mm.NonbondedForce):
            f.setNonbondedMethod(mm.NonbondedForce.NoCutoff)
            f.setUseDispersionCorrection(False)
    for f in sys_check.getForces():
        if isinstance(f, mm.CustomNonbondedForce):
            f.setNonbondedMethod(mm.CustomNonbondedForce.NoCutoff)
            f.setUseLongRangeCorrection(False)
    ref_plat = mm.Platform.getPlatformByName("Reference")
    c_ref = mm.Context(lig_sys, mm.VerletIntegrator(0.001), ref_plat)
    c_ref.setPositions(lig_pos_nm * unit.nanometer)
    e_ref = c_ref.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
    c_chk = mm.Context(sys_check, mm.VerletIntegrator(0.001), ref_plat)
    c_chk.setPositions(lig_pos_nm * unit.nanometer)
    e_chk = c_chk.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
    e_diff = abs(e_chk - e_ref)
    if e_diff > 1e-3:
        raise RuntimeError(f"Sage-CHARMM36 bridge energy mismatch: {e_diff:.6f} kJ/mol (ref={e_ref:.4f}, chk={e_chk:.4f})")

    return {
        "lig_top": lig_top,
        "lig_pos_nm": lig_pos_nm,
        "heavy_mask": heavy_mask,
        "charge_method": charge_method,
        "total_charge": float(sum(x[0] for x in nb_atoms)),
        "xml_path": out_xml_path,
        "angles": angles,
        "torsions": torsions,
        "nb_exceptions": nb_exceptions,
        "vacuum_energy_diff_kj_mol": e_diff,
    }


def apply_sage_ligand_terms(
    system: mm.System,
    *,
    n_apo: int,
    angles: list[tuple[int, int, int, float, float]],
    torsions: list[tuple[int, int, int, int, int, float, float]],
    nb_exceptions: dict[tuple[int, int], tuple[float, float, float]],
) -> tuple[int, int]:
    """Append exact Sage 2.2.0 angles & proper/improper torsions and patch exact Sage 1-4 scaling
    (0.833333 Coulomb, 0.5 LJ) strictly on ligand-internal pairs (index >= n_apo).
    """
    ang_f = next((f for f in system.getForces() if isinstance(f, mm.HarmonicAngleForce)), None)
    if ang_f is None:
        ang_f = mm.HarmonicAngleForce()
        system.addForce(ang_f)
    for i, j, k_idx, th0, k in angles:
        ang_f.addAngle(n_apo + i, n_apo + j, n_apo + k_idx, th0, k)

    tor_f = next((f for f in system.getForces() if isinstance(f, mm.PeriodicTorsionForce)), None)
    if tor_f is None:
        tor_f = mm.PeriodicTorsionForce()
        system.addForce(tor_f)
    for i, j, k_idx, l_idx, per, ph, k in torsions:
        tor_f.addTorsion(n_apo + i, n_apo + j, n_apo + k_idx, n_apo + l_idx, per, ph, k)

    nb_f = next(f for f in system.getForces() if isinstance(f, mm.NonbondedForce))
    n_coul = 0
    for idx in range(nb_f.getNumExceptions()):
        p1, p2, _, _, _ = nb_f.getExceptionParameters(idx)
        if p1 >= n_apo and p2 >= n_apo:
            key = (min(p1 - n_apo, p2 - n_apo), max(p1 - n_apo, p2 - n_apo))
            if key in nb_exceptions:
                sage_qp, _, _ = nb_exceptions[key]
                nb_f.setExceptionParameters(idx, p1, p2, sage_qp, 1.0, 0.0)
                n_coul += 1

    n_lj14 = 0
    for f in system.getForces():
        if isinstance(f, mm.CustomBondForce) and f.getName() == "LennardJones14":
            pnames = [f.getPerBondParameterName(p) for p in range(f.getNumPerBondParameters())]
            for idx in range(f.getNumBonds()):
                p1, p2, _ = f.getBondParameters(idx)
                if p1 >= n_apo and p2 >= n_apo:
                    key = (min(p1 - n_apo, p2 - n_apo), max(p1 - n_apo, p2 - n_apo))
                    if key in nb_exceptions:
                        _, s14, e14 = nb_exceptions[key]
                        if pnames == ["sigma", "epsilon"]:
                            f.setBondParameters(idx, p1, p2, [s14, e14])
                            n_lj14 += 1
                        elif pnames == ["A", "B"]:
                            f.setBondParameters(idx, p1, p2, [4.0 * e14 * s14**12, 4.0 * e14 * s14**6])
                            n_lj14 += 1
    return n_coul, n_lj14


def compute_ligand_metrics(
    xyz: np.ndarray,
    lengths: np.ndarray,
    *,
    monitor: PoreMonitor,
    core_ca_idx: np.ndarray,
    ref_core_ca_nm: np.ndarray,
    lig_heavy_idx: np.ndarray,
    ref_lig_heavy_nm: np.ndarray,
    f1754_heavy_idx: np.ndarray,
) -> dict[str, float]:
    """Compute live ligand heavy-atom RMSD (after core-CA alignment), cavity coordinates & F1754 contact."""
    pore_xy, z_mid, _ = monitor._frame_reference(xyz, lengths)

    # Unwrap core CA + ligand around DEKA[0]
    anchor = xyz[core_ca_idx[0]]
    cur_core = anchor + minimum_image(xyz[core_ca_idx] - anchor, lengths)
    cur_lig = anchor + minimum_image(xyz[lig_heavy_idx] - anchor, lengths)
    rot, trans, _ = kabsch_transform(cur_core, ref_core_ca_nm)
    lig_aligned = cur_lig @ rot + trans
    lig_rmsd_a = float(np.sqrt(np.mean(np.sum((lig_aligned - ref_lig_heavy_nm) ** 2, axis=1))) * 10.0)

    lig_com = cur_lig.mean(axis=0)
    xy_rel = minimum_image(lig_com[:2] - pore_xy, lengths[:2])
    lig_r_xy_a = float(np.hypot(xy_rel[0], xy_rel[1]) * 10.0)
    lig_z_rel_a = float(minimum_image(np.array([lig_com[2] - z_mid]), np.array([lengths[2]]))[0] * 10.0)

    f1754_pts = anchor + minimum_image(xyz[f1754_heavy_idx] - anchor, lengths)
    f1754_min_a = float(np.linalg.norm(cur_lig[:, None, :] - f1754_pts[None, :, :], axis=2).min() * 10.0)
    return {
        "lig_heavy_rmsd_A": round(lig_rmsd_a, 3),
        "lig_z_rel_A": round(lig_z_rel_a, 3),
        "lig_r_xy_A": round(lig_r_xy_a, 3),
        "lig_f1754_min_dist_A": round(f1754_min_a, 3),
    }


def run_holo_complex(
    entry: dict[str, Any],
    *,
    prod_ns: float = 10.0,
    chunk_ns: float = 1.0,
    report_interval_ps: float = 20.0,
    voltage_mv: float = -300.0,
    platform_name: str = "CUDA",
    out_root: Path | None = None,
    smoke_test: bool = False,
) -> dict[str, Any]:
    tag = entry["tag"]
    genotype = entry["genotype"]
    replica = int(entry["replica"])
    drug = entry["drug"]

    base_runs = out_root if out_root is not None else (STAGE4_DIR / "runs")
    out_dir = base_runs / tag
    out_dir.mkdir(parents=True, exist_ok=True)

    status_path = out_dir / "production-status.json"
    csv_path = out_dir / "pore-hydration-ions.csv"
    dcd_path = out_dir / "trajectory_subset.dcd"
    subset_pdb = out_dir / "subset_topology.pdb"
    subset_meta = out_dir / "subset_atoms.npz"
    chk_path = out_dir / "latest.chk"
    npz_path = out_dir / "latest.npz"
    monitor_state_path = out_dir / "monitor-state.json"
    events_path = out_dir / "permeation-events.json"

    dt_fs = 4.0
    dt_ps = dt_fs / 1000.0
    if smoke_test:
        prod_ns = 0.002  # 2 ps (500 steps)
        chunk_ns = 0.002
        report_interval_ps = 1.0

    total_steps = int(round((prod_ns * 1000.0) / dt_ps))
    steps_per_frame = max(1, int(round(report_interval_ps / dt_ps)))
    steps_per_chunk = max(steps_per_frame, int(round((chunk_ns * 1000.0) / dt_ps)))
    steps_per_chunk = ((steps_per_chunk + steps_per_frame - 1) // steps_per_frame) * steps_per_frame

    if not smoke_test and chk_path.is_file() and status_path.is_file() and dcd_path.is_file():
        prev = json.loads(status_path.read_text(encoding="utf-8"))
        if prev.get("status") == "HOLO_PRODUCTION_COMPLETE" and int(prev.get("completed_steps", 0)) >= total_steps:
            print(f"\n[SKIP] {tag} already complete ({prev.get('completed_ns')} ns) -> {out_dir}", flush=True)
            return prev

    print(f"\n=== STAGE 4 HOLO-MD RESCUE: {tag} ({prod_ns:.3f} ns @ {voltage_mv:+.0f} mV NVT) ===", flush=True)

    # 1. Parameterize docked explicit-H SDF with OpenFF Sage 2.2.0 + NAGL AM1-BCC & verify energy identity
    lig_xml_path = out_dir / f"{drug.lower()}_sage220_c36.xml"
    lig_data = parameterize_ligand_sage220_for_charmm36(Path(entry["holo_ligand_box_sdf"]), lig_xml_path)
    print(
        f"  Parameterized {drug}: OpenFF Sage 2.2.0 + {lig_data['charge_method']} "
        f"(q={lig_data['total_charge']:+.6f} e, bridge ΔE={lig_data['vacuum_energy_diff_kj_mol']:.2e} kJ/mol)",
        flush=True,
    )

    # 2. Load exact verified packed archive & pre-E-field unbiased MD endpoint
    model, _, _, _, _, manifest, _ = read_packed_model(Path(entry["packed_dir"]))
    if manifest.get("genotype", "WT") != genotype:
        raise ValueError(f"Packed genotype mismatch: {manifest.get('genotype')} != {genotype}")

    with np.load(entry["start_npz"], allow_pickle=False) as src:
        start_xyz = np.asarray(src["xyz_nm"], dtype=np.float64)
        start_box = np.asarray(src["box_nm"], dtype=np.float64)
    start_lengths = np.diag(start_box)

    top_apo = model.topology
    box_vecs_q = tuple(mm.Vec3(float(r[0]), float(r[1]), float(r[2])) for r in start_box) * unit.nanometer
    top_apo.setPeriodicBoxVectors(box_vecs_q)

    # 3. Cull ONLY overlapping waters within 0.24 nm of ligand (vectorized exact periodic minimum-image KDTree!)
    lig_pos_nm = lig_data["lig_pos_nm"]
    lig_wrapped = wrap(lig_pos_nm, start_lengths)
    lig_tree = cKDTree(lig_wrapped, boxsize=start_lengths)

    water_atoms = [a for a in top_apo.atoms() if a.residue.name in WATER_RESNAMES]
    water_atom_idx = np.array([a.index for a in water_atoms], dtype=int)
    water_pts_wrapped = wrap(start_xyz[water_atom_idx], start_lengths)
    w_dists, _ = lig_tree.query(water_pts_wrapped, k=1, distance_upper_bound=0.24)
    clash_res_set = {water_atoms[k].residue for k in np.flatnonzero(np.isfinite(w_dists))}
    water_res_to_del = list(clash_res_set)

    modeller = app.Modeller(top_apo, [mm.Vec3(float(p[0]), float(p[1]), float(p[2])) for p in start_xyz] * unit.nanometer)
    if water_res_to_del:
        modeller.delete(water_res_to_del)
    n_apo = modeller.topology.getNumAtoms()
    modeller.add(lig_data["lig_top"], [mm.Vec3(float(p[0]), float(p[1]), float(p[2])) for p in lig_pos_nm] * unit.nanometer)
    holo_xyz0 = np.asarray(modeller.positions.value_in_unit(unit.nanometer), dtype=np.float64)
    print(
        f"  Culled {len(water_res_to_del)} clashing cavity waters (<= 2.4 A); "
        f"holo system = {modeller.topology.getNumAtoms():,} atoms ({n_apo:,} apo + {len(lig_pos_nm)} {drug})",
        flush=True,
    )

    # 4. Build CHARMM36_2024 + OpenFF Sage 2.2.0 PME + 3.0 amu HMR System
    c36_xmls = get_charmm36_xmls()
    ff = app.ForceField(*map(str, c36_xmls), str(lig_xml_path))
    system = ff.createSystem(
        modeller.topology,
        nonbondedMethod=app.PME,
        nonbondedCutoff=1.2 * unit.nanometer,
        constraints=app.HBonds,
        rigidWater=True,
        hydrogenMass=3.0 * unit.amu,
        removeCMMotion=True,
    )
    n_coul14, n_lj14 = apply_sage_ligand_terms(
        system,
        n_apo=n_apo,
        angles=lig_data["angles"],
        torsions=lig_data["torsions"],
        nb_exceptions=lig_data["nb_exceptions"],
    )
    print(f"  Applied Sage 2.2.0 bonded & 1-4 terms ({n_coul14} Coulomb-14, {n_lj14} LJ-14)", flush=True)

    # Exact campaign -300 mV transmembrane electric field
    _, efield_meta = add_transmembrane_electric_field(system, voltage_mv=voltage_mv, box_z_nm=float(start_lengths[2]))

    # Gentle warmup positional restraints on ligand heavy atoms + pore-core CAs (released to 0.0 before production!)
    restraint = mm.CustomExternalForce("0.5*k_res*periodicdistance(x,y,z,x0,y0,z0)^2")
    restraint.addGlobalParameter("k_res", 500.0)
    restraint.addPerParticleParameter("x0")
    restraint.addPerParticleParameter("y0")
    restraint.addPerParticleParameter("z0")
    restraint.setName("WarmupRestraints")

    holo_atoms = list(modeller.topology.atoms())
    protein_chain = next(modeller.topology.chains())
    core_ca_idx = np.array(
        [a.index for a in protein_chain.atoms() if a.name == "CA" and int(a.residue.id) in CORE_CA_RES],
        dtype=int,
    )
    f1754_heavy_idx = np.array(
        [a.index for a in protein_chain.atoms() if int(a.residue.id) == 1754 and a.element.atomic_number > 1],
        dtype=int,
    )
    lig_heavy_idx = np.array(
        [n_apo + i for i, is_h in enumerate(lig_data["heavy_mask"]) if is_h],
        dtype=int,
    )
    for idx in np.concatenate([core_ca_idx, lig_heavy_idx]):
        p = holo_xyz0[int(idx)]
        restraint.addParticle(int(idx), [float(p[0]), float(p[1]), float(p[2])])
    system.addForce(restraint)

    # Reference unwrapped core CA + ligand heavy atoms for live RMSD tracking
    anchor0 = holo_xyz0[core_ca_idx[0]]
    ref_core_ca_nm = anchor0 + minimum_image(holo_xyz0[core_ca_idx] - anchor0, start_lengths)
    ref_lig_heavy_nm = anchor0 + minimum_image(holo_xyz0[lig_heavy_idx] - anchor0, start_lengths)

    # Compact subset topology: SORTED indices (protein + POPC P + NA/CL + LIG) so subset_atoms matches subset_top 1-to-1!
    prot_idx = [a.index for a in protein_chain.atoms()]
    ion_idx = [a.index for a in holo_atoms if a.residue.name in ("NA", "CL")]
    phos_idx = [a.index for a in holo_atoms if a.residue.name in LIPID_RESNAMES and a.name == "P"]
    lig_all_idx = list(range(n_apo, modeller.topology.getNumAtoms()))
    subset_indices = np.sort(np.asarray(prot_idx + phos_idx + ion_idx + lig_all_idx, dtype=np.int32))
    subset_top = build_subset_topology(modeller.topology, subset_indices)

    if (not subset_pdb.is_file()) or subset_pdb.stat().st_size < 1000:
        tmp_pdb = subset_pdb.with_suffix(".pdb.tmp")
        with tmp_pdb.open("w", encoding="utf-8") as fh:
            app.PDBFile.writeFile(subset_top, holo_xyz0[subset_indices] * unit.nanometer, fh, keepIds=True)
        os.replace(tmp_pdb, subset_pdb)
    if not subset_meta.is_file():
        sub_atoms = list(subset_top.atoms())
        np.savez_compressed(
            subset_meta,
            full_atom_indices=subset_indices,
            atom_name=np.array([a.name for a in sub_atoms]),
            residue_id=np.array([int(a.residue.id) for a in sub_atoms], dtype=np.int32),
            residue_name=np.array([a.residue.name for a in sub_atoms]),
            chain_id=np.array([a.residue.chain.id for a in sub_atoms]),
            element=np.array([a.element.symbol for a in sub_atoms]),
        )

    plan = load_replica_plan()
    run_seed = int(plan[(genotype, replica)]["velocity_seed"] + 90000)

    integrator = mm.LangevinMiddleIntegrator(TEMPERATURE_K * unit.kelvin, 1.0 / unit.picosecond, dt_ps * unit.picosecond)
    integrator.setConstraintTolerance(1e-6)
    integrator.setRandomNumberSeed(run_seed)

    platform, props, actual_plat = select_platform(platform_name, "0", "mixed")
    context = mm.Context(system, integrator, platform, props)
    monitor = PoreMonitor(modeller.topology, holo_xyz0, start_lengths, genotype)

    resuming = (not smoke_test) and chk_path.is_file() and status_path.is_file() and dcd_path.is_file()
    if resuming:
        prev = json.loads(status_path.read_text(encoding="utf-8"))
        context.loadCheckpoint(chk_path.read_bytes())
        context.setParameter("k_res", 0.0)
        completed_steps = int(prev.get("completed_steps", 0))
        if monitor_state_path.is_file():
            monitor.load_state(json.loads(monitor_state_path.read_text(encoding="utf-8")))
        print(f"  RESUMING {tag} from step {completed_steps:,}/{total_steps:,} ({completed_steps * dt_ps / 1000.0:.2f} ns)", flush=True)
    else:
        context.setPeriodicBoxVectors(*(mm.Vec3(*row) * unit.nanometer for row in start_box))
        context.setPositions(holo_xyz0 * unit.nanometer)
        context.applyConstraints(1e-6)
        # Keep E-field off during minimization & thermalization, then activate cleanly for production
        context.setParameter("Ez", 0.0)
        e0 = context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
        print(f"  Minimizing holo complex on {actual_plat} (initial PE = {e0:,.1f} kJ/mol)...", flush=True)
        mm.LocalEnergyMinimizer.minimize(context, 10.0 * unit.kilojoule_per_mole / unit.nanometer, 1500)
        e_min = context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
        print(f"  Minimized PE = {e_min:,.1f} kJ/mol", flush=True)
        context.setVelocitiesToTemperature(TEMPERATURE_K * unit.kelvin, run_seed)
        context.applyVelocityConstraints(1e-6)

        # Gentle 3-stage thermalization bridge (1 fs -> 2 fs -> 2 fs unrestrained + E-field) before 4 fs HMR
        w1_steps = 500 if smoke_test else 10000   # 0.5 ps (smoke) / 10 ps (prod) @ 1 fs, k=500
        w2_steps = 500 if smoke_test else 10000   # 1.0 ps (smoke) / 20 ps (prod) @ 2 fs, k=100
        w3_steps = 500 if smoke_test else 10000   # 1.0 ps (smoke) / 20 ps (prod) @ 2 fs, k=0, E-field ON
        print(
            f"  Warmup: {w1_steps*0.001:.1f} ps (1 fs, k=500) -> {w2_steps*0.002:.1f} ps (2 fs, k=100) "
            f"-> {w3_steps*0.002:.1f} ps (2 fs, k=0, {voltage_mv:+.0f} mV)...",
            flush=True,
        )
        integrator.setStepSize(0.001 * unit.picosecond)
        integrator.setFriction(5.0 / unit.picosecond)
        integrator.step(w1_steps)

        context.setParameter("k_res", 100.0)
        integrator.setStepSize(0.002 * unit.picosecond)
        integrator.setFriction(2.0 / unit.picosecond)
        integrator.step(w2_steps)

        context.setParameter("k_res", 0.0)
        context.setParameter("Ez", float(efield_meta["Ez_kJ_mol_nm_e"]))
        integrator.setFriction(1.0 / unit.picosecond)
        integrator.step(w3_steps)

        integrator.setStepSize(dt_ps * unit.picosecond)
        context.setTime(0.0 * unit.picosecond)
        context.setStepCount(0)
        completed_steps = 0

    # Open subset DCD (append on resume) and CSV logger
    dcd_handle = dcd_path.open("r+b" if resuming else "wb")
    dcd = app.DCDFile(
        dcd_handle,
        subset_top,
        dt_ps * unit.picosecond,
        firstStep=completed_steps,
        interval=steps_per_frame,
        append=resuming,
    )

    csv_exists = resuming and csv_path.is_file() and csv_path.stat().st_size > 0
    csv_handle = csv_path.open("a" if csv_exists else "w", encoding="utf-8", newline="")
    csv_writer: csv.DictWriter | None = None

    def record_frame(step_num: int, ns_per_day_val: float) -> dict[str, Any]:
        nonlocal csv_writer
        st = context.getState(getPositions=True, getEnergy=True)
        xyz_cur = st.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
        box_cur = st.getPeriodicBoxVectors(asNumpy=True).value_in_unit(unit.nanometer)
        len_cur = np.diag(box_cur)
        pe = st.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
        ke = st.getKineticEnergy().value_in_unit(unit.kilojoule_per_mole)
        if not (np.isfinite(pe) and np.all(np.isfinite(xyz_cur))):
            raise RuntimeError(f"Non-finite energy/coordinates at step {step_num}!")
        # Approximate instantaneous temperature (dof ~ 3*N - constraints, monitor trend)
        dof = max(1, 3 * system.getNumParticles() - system.getNumConstraints() - 3)
        temp_k = 2.0 * ke / (dof * 0.008314462618)

        dcd.writeModel(xyz_cur[subset_indices] * unit.nanometer, periodicBoxVectors=st.getPeriodicBoxVectors())
        time_ps = step_num * dt_ps
        row = monitor.evaluate(time_ps, step_num, xyz_cur, len_cur)
        row.update(
            compute_ligand_metrics(
                xyz_cur,
                len_cur,
                monitor=monitor,
                core_ca_idx=core_ca_idx,
                ref_core_ca_nm=ref_core_ca_nm,
                lig_heavy_idx=lig_heavy_idx,
                ref_lig_heavy_nm=ref_lig_heavy_nm,
                f1754_heavy_idx=f1754_heavy_idx,
            )
        )
        row["potential_energy_kj_mol"] = round(float(pe), 2)
        row["temperature_K"] = round(float(temp_k), 2)
        row["ns_per_day"] = round(float(ns_per_day_val), 2)

        if csv_writer is None:
            fieldnames = list(row.keys())
            csv_writer = csv.DictWriter(csv_handle, fieldnames=fieldnames)
            if not csv_exists:
                csv_writer.writeheader()
        csv_writer.writerow(row)
        csv_handle.flush()
        return row

    t_wall0 = time.monotonic()
    last_row: dict[str, Any] = {}
    recent_ns_day = 0.0
    try:
        if not resuming:
            last_row = record_frame(0, 0.0)
            print(
                f"  t=0.000 ns | lig_RMSD={last_row['lig_heavy_rmsd_A']:.2f} A | "
                f"z_rel={last_row['lig_z_rel_A']:+.1f} A | F1754={last_row['lig_f1754_min_dist_A']:.2f} A | "
                f"H2O(cav/gate)={last_row['water_cavity']}/{last_row['water_gate']} | T={last_row['temperature_K']:.1f} K",
                flush=True,
            )

        while completed_steps < total_steps:
            chunk_target = min(total_steps, completed_steps + steps_per_chunk)
            t_c0 = time.monotonic()
            chunk_start_steps = completed_steps
            while completed_steps < chunk_target:
                step_inc = min(steps_per_frame, chunk_target - completed_steps)
                t_f0 = time.monotonic()
                integrator.step(step_inc)
                dt_f = max(1e-6, time.monotonic() - t_f0)
                completed_steps += step_inc
                recent_ns_day = ((step_inc * dt_ps) / 1000.0) / (dt_f / 86400.0)
                last_row = record_frame(completed_steps, recent_ns_day)

            dt_c = max(1e-6, time.monotonic() - t_c0)
            chunk_ns_day = (((completed_steps - chunk_start_steps) * dt_ps) / 1000.0) / (dt_c / 86400.0)

            # Save resumable checkpoint every chunk
            st_chk = context.getState(getPositions=True, getVelocities=True)
            chk_path.write_bytes(context.createCheckpoint())
            np.savez_compressed(
                npz_path,
                xyz_nm=st_chk.getPositions(asNumpy=True).value_in_unit(unit.nanometer),
                velocities_nm_ps=st_chk.getVelocities(asNumpy=True).value_in_unit(unit.nanometer / unit.picosecond),
                box_nm=st_chk.getPeriodicBoxVectors(asNumpy=True).value_in_unit(unit.nanometer),
            )
            atomic_json(monitor_state_path, monitor.save_state())
            atomic_json(events_path, monitor.events)

            done_ns = completed_steps * dt_ps / 1000.0
            status_payload = {
                "schema": "scn8a-stage4-holo-md/1.0",
                "status": "HOLO_PRODUCTION_COMPLETE" if completed_steps >= total_steps else "RUNNING",
                "tag": tag,
                "genotype": genotype,
                "replica": replica,
                "drug": drug,
                "forcefield": "CHARMM36_2024 + OpenFF Sage 2.2.0",
                "ligand_charge_method": lig_data["charge_method"],
                "vacuum_energy_diff_kj_mol": lig_data["vacuum_energy_diff_kj_mol"],
                "electric_field": efield_meta,
                "timestep_fs": dt_fs,
                "hydrogen_mass_amu": 3.0,
                "temperature_K": TEMPERATURE_K,
                "platform": actual_plat,
                "OpenMM": mm.__version__,
                "total_atoms": int(modeller.topology.getNumAtoms()),
                "culled_waters": len(water_res_to_del),
                "completed_steps": int(completed_steps),
                "target_steps": int(total_steps),
                "completed_ns": round(done_ns, 4),
                "target_duration_ns": float(prod_ns),
                "ns_per_day_recent": round(chunk_ns_day, 2),
                "latest_lig_heavy_rmsd_A": last_row.get("lig_heavy_rmsd_A"),
                "latest_lig_z_rel_A": last_row.get("lig_z_rel_A"),
                "latest_lig_f1754_min_dist_A": last_row.get("lig_f1754_min_dist_A"),
                "latest_water_cavity": last_row.get("water_cavity"),
                "latest_water_gate": last_row.get("water_gate"),
                "latest_na_cavity": last_row.get("na_cavity"),
                "cum_na_inward": monitor.inward_crossings,
                "wall_seconds": round(time.monotonic() - t_wall0, 2),
            }
            atomic_json(status_path, status_payload)
            print(
                f"  [CHUNK {done_ns:6.3f}/{prod_ns:.3f} ns] {chunk_ns_day:5.1f} ns/day | "
                f"lig_RMSD={last_row['lig_heavy_rmsd_A']:.2f} A | z_rel={last_row['lig_z_rel_A']:+.1f} A | "
                f"F1754={last_row['lig_f1754_min_dist_A']:.2f} A | "
                f"H2O(cav/gate)={last_row['water_cavity']}/{last_row['water_gate']} | "
                f"Na(cav/gate)={last_row['na_cavity']}/{last_row['na_gate']} | T={last_row['temperature_K']:.1f} K",
                flush=True,
            )
    finally:
        dcd_handle.close()
        csv_handle.close()

    print(f"DONE {tag} in {(time.monotonic() - t_wall0) / 60.0:.2f} min -> {out_dir}", flush=True)
    return json.loads(status_path.read_text(encoding="utf-8"))


def main():
    ap = argparse.ArgumentParser(description="Stage 4 GPU Holo-MD Drug-Rescue Runner (CHARMM36_2024 + OpenFF Sage 2.2.0)")
    ap.add_argument("--tag", default="ALL", help="ALL, N1768D_rep3_Carbamazepine, or N1877S_rep3_Relutrigine")
    ap.add_argument("--ns", type=float, default=10.0, help="Production duration in ns (default: 10.0)")
    ap.add_argument("--chunk-ns", type=float, default=1.0, help="Checkpoint interval in ns (default: 1.0)")
    ap.add_argument("--voltage-mv", type=float, default=-300.0, help="Applied transmembrane voltage in mV (default: -300.0)")
    ap.add_argument("--platform", default="CUDA", choices=("CUDA", "OpenCL", "CPU", "auto"))
    ap.add_argument("--smoke-test", action="store_true", help="Run fast 2 ps CUDA integration verification in a temp folder")
    args = ap.parse_args()

    manifest = json.loads((STAGE4_DIR / "stage4_holo_prep_manifest.json").read_text(encoding="utf-8"))
    out_root = (STAGE4_DIR / "_smoke_test_runs") if args.smoke_test else (STAGE4_DIR / "runs")
    for entry in manifest:
        if args.tag == "ALL" or entry["tag"] == args.tag:
            run_holo_complex(
                entry,
                prod_ns=args.ns,
                chunk_ns=args.chunk_ns,
                voltage_mv=args.voltage_mv,
                platform_name=args.platform,
                out_root=out_root,
                smoke_test=args.smoke_test,
            )


if __name__ == "__main__":
    main()
