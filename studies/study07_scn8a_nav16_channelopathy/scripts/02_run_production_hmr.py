#!/usr/bin/env python3
"""4 fs HMR production MD (unbiased NPT) and applied transmembrane electric-field
Na+ conduction runner for the 10-genotype SCN8A/Nav1.6 panel.

Features:
- CHARMM36 2024 + rigid TIP3P + 3.0 amu Hydrogen Mass Repartitioning (4 fs timestep)
  with LangevinMiddleIntegrator (310.15 K, 1/ps).
- Unbiased mode (--mode unbiased): semi-isotropic MonteCarloMembraneBarostat (1 bar,
  zero surface tension, XYIsotropic, ZFree).
- Electric-field mode (--mode efield --voltage-mv -300): fixed-box NVT (avoiding
  barostat/unwrapped-potential artifacts) applying F_z = q_i * (V_m / L_z) to every
  charged particle (+z extracellular -> -z intracellular inward driving force for V_m < 0).
- Chunked checkpointing (.chk + portable .npz) for seamless resume after interruption.
- Compact subset DCD output (all protein + all Na+/Cl- ions + all POPC P atoms, ~21x
  smaller than full 724k-atom trajectories) PLUS on-the-fly full-system pore hydration,
  hydrophobic water-wire connectivity, mutation-site hydration, electroporation check,
  and unwrapped Na+ transmembrane permeation event tracking.
"""
from __future__ import annotations

import argparse
import csv
import json
import time
from collections import deque
from pathlib import Path
from typing import Any

import numpy as np
import openmm as mm
from openmm import app, unit
from scipy.spatial import cKDTree

from panel_config import (
    DEKA_RESIDUES,
    LIPID_RESNAMES,
    MUTANT_SPECS,
    PANEL_GENOTYPES,
    WATER_RESNAMES,
    add_transmembrane_electric_field,
    atomic_json,
    create_charmm36_system,
    load_replica_plan,
    minimum_image,
    read_packed_model,
    select_platform,
    sha256,
    wrap,
)

TEMPERATURE_K = 310.15
PRESSURE_BAR = 1.0
ALL_MUT_POSITIONS: tuple[int, ...] = tuple(sorted(spec["position"] for spec in MUTANT_SPECS.values()))


def build_subset_topology(full_topology: app.Topology, selected_indices: np.ndarray) -> app.Topology:
    selected_set = set(map(int, selected_indices.tolist()))
    sub = app.Topology()
    sub.setPeriodicBoxVectors(full_topology.getPeriodicBoxVectors())
    amap = {}
    for chain in full_topology.chains():
        residues = [r for r in chain.residues() if any(a.index in selected_set for a in r.atoms())]
        if not residues:
            continue
        nc = sub.addChain(chain.id)
        for res in residues:
            nr = sub.addResidue(res.name, nc, res.id, res.insertionCode)
            for atom in res.atoms():
                if atom.index in selected_set:
                    amap[atom.index] = sub.addAtom(atom.name, atom.element, nr, atom.id)
    for a, b in full_topology.bonds():
        if a.index in amap and b.index in amap:
            sub.addBond(amap[a.index], amap[b.index])
    return sub


def circular_mean_z(z_vals: np.ndarray, lz: float) -> float:
    phase = 2.0 * np.pi * z_vals / lz
    mean = np.mean(np.exp(1j * phase))
    return float((np.angle(mean) * lz / (2.0 * np.pi)) % lz)


def water_wire_connectivity(pore_water_xyz: np.ndarray, cutoff_nm: float = 0.35) -> tuple[bool, float]:
    """Check whether waters form an unbroken <=0.35 nm O-O path across the S6 gate.

    pore_water_xyz has coordinates centered in (x_rel, y_rel, z_rel) in nm.
    Top reservoir: z_rel >= -0.30 nm (central cavity)
    Bottom reservoir: z_rel <= -1.70 nm (intracellular mouth)
    """
    if len(pore_water_xyz) < 2:
        return False, float("inf")
    top = set(np.flatnonzero(pore_water_xyz[:, 2] >= -0.30).tolist())
    bottom = set(np.flatnonzero(pore_water_xyz[:, 2] <= -1.70).tolist())
    if not top or not bottom:
        return False, float("inf")
    if top & bottom:
        return True, 0.0

    # Pairwise distances among pore waters (typically 10-80 waters -> microseconds)
    diff = pore_water_xyz[:, None, :] - pore_water_xyz[None, :, :]
    dmat = np.linalg.norm(diff, axis=-1)

    # Check BFS connectivity at cutoff_nm
    visited = set(top)
    queue = deque(top)
    connected = False
    while queue:
        u = queue.popleft()
        if u in bottom:
            connected = True
            break
        nbrs = np.flatnonzero((dmat[u] <= cutoff_nm) & (dmat[u] > 0.0))
        for v in nbrs:
            vi = int(v)
            if vi not in visited:
                visited.add(vi)
                queue.append(vi)

    # Minimax bottleneck edge length from top to bottom via Dijkstra
    n = len(pore_water_xyz)
    best = np.full(n, np.inf)
    done = np.zeros(n, dtype=bool)
    for t in top:
        best[t] = 0.0
    for _ in range(n):
        candidates = np.where(~done, best, np.inf)
        u = int(np.argmin(candidates))
        if not np.isfinite(candidates[u]):
            break
        done[u] = True
        if u in bottom:
            return connected, float(10.0 * best[u])
        new_max = np.maximum(best[u], dmat[u])
        improve = (~done) & (new_max < best)
        best[improve] = new_max[improve]
    return connected, float("inf")


class PoreMonitor:
    """On-the-fly full-system pore hydration, water-wire, electroporation, and Na+ permeation tracker."""

    def __init__(self, topology: app.Topology, initial_xyz: np.ndarray, initial_lengths: np.ndarray, genotype: str):
        atoms = list(topology.atoms())
        protein = next(topology.chains())
        self.genotype = genotype
        self.deka_ca = np.array(
            [a.index for a in protein.atoms() if a.name == "CA" and int(a.residue.id) in DEKA_RESIDUES], dtype=int
        )
        self.phosphorus = np.array(
            [a.index for a in atoms if a.name == "P" and a.residue.name in LIPID_RESNAMES], dtype=int
        )
        self.water_o = np.array(
            [a.index for a in atoms if a.residue.name in WATER_RESNAMES and a.element == app.element.oxygen], dtype=int
        )
        self.na_indices = np.array([a.index for a in atoms if a.residue.name == "NA"], dtype=int)
        self.cl_indices = np.array([a.index for a in atoms if a.residue.name == "CL"], dtype=int)

        # Heavy atoms for each of the 9 panel mutation sites (enables exact WT vs mutant hydration at every site)
        self.site_heavy: dict[int, np.ndarray] = {}
        for pos in ALL_MUT_POSITIONS:
            self.site_heavy[pos] = np.array(
                [a.index for a in protein.atoms() if int(a.residue.id) == pos and a.element.atomic_number > 1],
                dtype=int,
            )

        # Leaflet sign from initial phosphorus Z
        z_mid = circular_mean_z(initial_xyz[self.phosphorus, 2], float(initial_lengths[2]))
        pz = minimum_image(initial_xyz[self.phosphorus, 2] - z_mid, float(initial_lengths[2]))
        self.upper_leaflet = pz > np.median(pz)

        # Per-Na+ permeation state machine: None | "EXTRA" | "INTRA" | "FROM_EXTRA_IN_PORE" | "FROM_INTRA_IN_PORE"
        self.na_state: dict[int, str | None] = {int(i): None for i in self.na_indices}
        self.inward_crossings = 0
        self.outward_crossings = 0
        self.events: list[dict[str, Any]] = []
        self._init_na_states(initial_xyz, initial_lengths)

    def _frame_reference(self, xyz: np.ndarray, lengths: np.ndarray) -> tuple[np.ndarray, float, float]:
        z_mid = circular_mean_z(xyz[self.phosphorus, 2], float(lengths[2]))
        pz = minimum_image(xyz[self.phosphorus, 2] - z_mid, float(lengths[2]))
        p_to_p = float(abs(pz[self.upper_leaflet].mean() - pz[~self.upper_leaflet].mean()))
        # Unwrap DEKA CAs around the first DEKA CA to get an image-safe pore XY axis
        deka_pts = xyz[self.deka_ca]
        deka_unwrapped = deka_pts[0] + minimum_image(deka_pts - deka_pts[0], lengths)
        pore_xy = deka_unwrapped[:, :2].mean(axis=0)
        return pore_xy, z_mid, p_to_p

    def _init_na_states(self, xyz: np.ndarray, lengths: np.ndarray) -> None:
        if not len(self.na_indices):
            return
        _, z_mid, _ = self._frame_reference(xyz, lengths)
        z_rel = minimum_image(xyz[self.na_indices, 2] - z_mid, float(lengths[2]))
        for idx, z in zip(self.na_indices, z_rel):
            if z > 2.2:
                self.na_state[int(idx)] = "EXTRA"
            elif z < -2.2:
                self.na_state[int(idx)] = "INTRA"

    def save_state(self) -> dict[str, Any]:
        return {
            "na_state": {str(k): v for k, v in self.na_state.items()},
            "inward_crossings": self.inward_crossings,
            "outward_crossings": self.outward_crossings,
            "events": self.events,
        }

    def load_state(self, state: dict[str, Any]) -> None:
        self.na_state = {int(k): v for k, v in state.get("na_state", {}).items()}
        self.inward_crossings = int(state.get("inward_crossings", 0))
        self.outward_crossings = int(state.get("outward_crossings", 0))
        self.events = list(state.get("events", []))

    def evaluate(self, time_ps: float, step: int, xyz: np.ndarray, lengths: np.ndarray) -> dict[str, Any]:
        pore_xy, z_mid, p_to_p = self._frame_reference(xyz, lengths)

        # Relative coordinates of all water O atoms
        w_xy = minimum_image(xyz[self.water_o, :2] - pore_xy, lengths[:2])
        w_r = np.hypot(w_xy[:, 0], w_xy[:, 1])
        w_z = minimum_image(xyz[self.water_o, 2] - z_mid, float(lengths[2]))

        water_deka = int(np.count_nonzero((w_r <= 0.8) & (w_z >= 0.6) & (w_z <= 1.4)))
        water_cavity = int(np.count_nonzero((w_r <= 1.0) & (w_z >= -0.6) & (w_z < 0.6)))
        water_gate = int(np.count_nonzero((w_r <= 0.8) & (w_z >= -1.8) & (w_z < -0.6)))
        bilayer_core_water_outside_pore = int(np.count_nonzero((w_r > 2.8) & (np.abs(w_z) <= 0.8)))

        wire_mask = (w_r <= 0.9) & (w_z >= -2.0) & (w_z <= 0.4)
        pore_w_rel = np.column_stack((w_xy[wire_mask], w_z[wire_mask]))
        wire_ok, wire_gap_a = water_wire_connectivity(pore_w_rel, cutoff_nm=0.35)

        # Mutation-site first-shell hydration (<=0.35 nm from site heavy atoms) for all 9 panel sites
        # Filter water O atoms within 6 nm of protein to keep KD-tree query super fast
        w_tree = cKDTree(wrap(xyz[self.water_o], lengths), boxsize=lengths)
        site_hyd: dict[str, int] = {}
        for pos, h_idx in self.site_heavy.items():
            if not len(h_idx):
                site_hyd[f"hyd_site_{pos}"] = 0
                continue
            hits = w_tree.query_ball_point(wrap(xyz[h_idx], lengths), r=0.35)
            unique_waters = set()
            for h_list in hits:
                unique_waters.update(h_list)
            site_hyd[f"hyd_site_{pos}"] = len(unique_waters)

        # Na+ occupancy & transmembrane permeation tracking
        na_outer = na_deka = na_cavity = na_gate = 0
        na_min_z_a = float("nan")
        if len(self.na_indices):
            na_xy = minimum_image(xyz[self.na_indices, :2] - pore_xy, lengths[:2])
            na_r = np.hypot(na_xy[:, 0], na_xy[:, 1])
            na_z = minimum_image(xyz[self.na_indices, 2] - z_mid, float(lengths[2]))
            na_outer = int(np.count_nonzero((na_r <= 1.2) & (na_z > 1.4) & (na_z <= 2.4)))
            na_deka = int(np.count_nonzero((na_r <= 0.9) & (na_z >= 0.6) & (na_z <= 1.4)))
            na_cavity = int(np.count_nonzero((na_r <= 1.0) & (na_z >= -0.6) & (na_z < 0.6)))
            na_gate = int(np.count_nonzero((na_r <= 0.9) & (na_z >= -1.8) & (na_z < -0.6)))
            in_pore_mask = (na_r <= 0.9) & (na_z >= -2.0) & (na_z <= 1.8)
            if np.any(in_pore_mask):
                na_min_z_a = float(10.0 * np.min(na_z[in_pore_mask]))

            for idx, r, z in zip(self.na_indices, na_r, na_z):
                ii = int(idx)
                st = self.na_state.get(ii)
                if z > 2.2:
                    if st == "FROM_INTRA_IN_PORE":
                        self.outward_crossings += 1
                        self.events.append({"time_ps": time_ps, "step": step, "na_atom_index": ii, "direction": "outward"})
                    self.na_state[ii] = "EXTRA"
                elif z < -2.2:
                    if st == "FROM_EXTRA_IN_PORE":
                        self.inward_crossings += 1
                        self.events.append({"time_ps": time_ps, "step": step, "na_atom_index": ii, "direction": "inward"})
                    self.na_state[ii] = "INTRA"
                elif r <= 1.5 and abs(z) <= 1.2:
                    if st == "EXTRA":
                        self.na_state[ii] = "FROM_EXTRA_IN_PORE"
                    elif st == "INTRA":
                        self.na_state[ii] = "FROM_INTRA_IN_PORE"

        row: dict[str, Any] = {
            "step": int(step),
            "time_ps": float(time_ps),
            "box_x_nm": float(lengths[0]),
            "box_y_nm": float(lengths[1]),
            "box_z_nm": float(lengths[2]),
            "P_to_P_nm": p_to_p,
            "water_deka": water_deka,
            "water_cavity": water_cavity,
            "water_gate": water_gate,
            "gate_water_wire": int(wire_ok),
            "gate_water_wire_gap_A": float(wire_gap_a) if np.isfinite(wire_gap_a) else -1.0,
            "bilayer_core_water_outside_pore": bilayer_core_water_outside_pore,
            "na_outer_vestibule": na_outer,
            "na_deka": na_deka,
            "na_cavity": na_cavity,
            "na_gate": na_gate,
            "na_min_z_in_pore_A": na_min_z_a,
            "cum_na_inward": self.inward_crossings,
            "cum_na_outward": self.outward_crossings,
        }
        row.update(site_hyd)
        return row


def run_production(
    *,
    packed_dir: Path,
    start_npz: Path,
    output_dir: Path,
    genotype: str,
    replica: int,
    mode: str = "unbiased",
    duration_ns: float = 50.0,
    chunk_ns: float = 2.0,
    report_interval_ps: float = 20.0,
    timestep_fs: float = 4.0,
    hydrogen_mass_amu: float | None = 3.0,
    voltage_mv: float = -300.0,
    seed: int | None = None,
    platform_name: str = "auto",
    device_index: str = "0",
    precision: str = "mixed",
    thermalize_ps: float = 5.0,
) -> dict[str, Any]:
    if genotype not in PANEL_GENOTYPES:
        raise ValueError(f"Unknown genotype: {genotype}")
    if mode not in ("unbiased", "efield"):
        raise ValueError("mode must be 'unbiased' or 'efield'")
    if timestep_fs > 2.5 and hydrogen_mass_amu is None:
        raise ValueError("Timestep > 2.5 fs requires hydrogenMass repartitioning (e.g. --hydrogen-mass-amu 3.0)")

    output_dir.mkdir(parents=True, exist_ok=True)
    status_path = output_dir / "production-status.json"
    csv_path = output_dir / "pore-hydration-ions.csv"
    dcd_path = output_dir / "trajectory_subset.dcd"
    subset_pdb = output_dir / "subset_topology.pdb"
    subset_meta = output_dir / "subset_atoms.npz"
    chk_path = output_dir / "latest.chk"
    npz_path = output_dir / "latest.npz"
    monitor_state_path = output_dir / "monitor-state.json"
    events_path = output_dir / "permeation-events.json"

    dt_ps = timestep_fs / 1000.0
    total_steps = int(round((duration_ns * 1000.0) / dt_ps))
    if chk_path.is_file() and status_path.is_file() and dcd_path.is_file():
        prev_check = json.loads(status_path.read_text(encoding="utf-8"))
        if (
            prev_check.get("genotype") == genotype
            and prev_check.get("mode") == mode
            and prev_check.get("status") == "PRODUCTION_COMPLETE"
            and int(prev_check.get("completed_steps", 0)) >= total_steps
        ):
            print(
                json.dumps(
                    {
                        "action": "ALREADY_COMPLETE_SKIPPED",
                        "genotype": genotype,
                        "replica": replica,
                        "mode": mode,
                        "completed_ns": round(float(prev_check.get("completed_ns", 0.0)), 3),
                    }
                ),
                flush=True,
            )
            return prev_check

    t0 = time.monotonic()
    model, atoms, _, _, _, manifest, _ = read_packed_model(packed_dir)
    if manifest.get("genotype", "WT") != genotype:
        raise ValueError(f"Packed genotype '{manifest.get('genotype')}' != '{genotype}'")

    with np.load(start_npz, allow_pickle=False) as src:
        start_xyz = np.asarray(src["xyz_nm"], dtype=np.float64)
        start_box = np.asarray(src["box_nm"], dtype=np.float64)
        start_vel = np.asarray(src["velocities_nm_ps"], dtype=np.float64) if "velocities_nm_ps" in src else None
    start_lengths = np.diag(start_box)

    plan = load_replica_plan()
    plan_entry = plan[(genotype, replica)]
    run_seed = int(seed) if seed is not None else int(plan_entry["velocity_seed"] + (50000 if mode == "efield" else 0))

    # Build compact subset selection: all protein + all NA/CL ions + all POPC P atoms
    protein = next(model.topology.chains())
    prot_idx = [a.index for a in protein.atoms()]
    ion_idx = [a.index for a in atoms if a.residue.name in ("NA", "CL")]
    phos_idx = [a.index for a in atoms if a.residue.name in LIPID_RESNAMES and a.name == "P"]
    subset_indices = np.asarray(prot_idx + ion_idx + phos_idx, dtype=np.int32)
    subset_top = build_subset_topology(model.topology, subset_indices)

    if not subset_pdb.is_file():
        with subset_pdb.open("w", encoding="utf-8") as handle:
            app.PDBFile.writeFile(subset_top, start_xyz[subset_indices] * unit.nanometer, handle, keepIds=True)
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

    # Create OpenMM CHARMM36 2024 PME + HMR System
    system, xmls = create_charmm36_system(
        model.topology,
        constraints_hbonds=True,
        rigid_water=True,
        hydrogen_mass_amu=hydrogen_mass_amu,
        remove_cm_motion=True,
    )

    efield_meta = None
    if mode == "unbiased":
        baro = mm.MonteCarloMembraneBarostat(
            PRESSURE_BAR * unit.bar,
            0.0 * unit.bar * unit.nanometer,
            TEMPERATURE_K * unit.kelvin,
            mm.MonteCarloMembraneBarostat.XYIsotropic,
            mm.MonteCarloMembraneBarostat.ZFree,
            25,
        )
        baro.setRandomNumberSeed(run_seed + 1)
        system.addForce(baro)
    else:
        # Electric-field conduction pass: NVT fixed box (eliminates barostat work artifacts on linear U(z))
        _, efield_meta = add_transmembrane_electric_field(system, voltage_mv=voltage_mv, box_z_nm=float(start_lengths[2]))

    dt_ps = timestep_fs / 1000.0
    total_steps = int(round((duration_ns * 1000.0) / dt_ps))
    steps_per_frame = max(1, int(round(report_interval_ps / dt_ps)))
    steps_per_chunk = max(steps_per_frame, int(round((chunk_ns * 1000.0) / dt_ps)))
    # Align chunk size to exact multiple of steps_per_frame
    steps_per_chunk = ((steps_per_chunk + steps_per_frame - 1) // steps_per_frame) * steps_per_frame

    integrator = mm.LangevinMiddleIntegrator(TEMPERATURE_K * unit.kelvin, 1.0 / unit.picosecond, dt_ps * unit.picosecond)
    integrator.setConstraintTolerance(1e-6)
    integrator.setRandomNumberSeed(run_seed)

    platform, props, actual_plat = select_platform(platform_name, device_index, precision)
    context = mm.Context(system, integrator, platform, props)

    monitor = PoreMonitor(model.topology, start_xyz, start_lengths, genotype)

    resuming = chk_path.is_file() and status_path.is_file() and dcd_path.is_file()
    if resuming:
        prev = json.loads(status_path.read_text(encoding="utf-8"))
        if prev.get("genotype") != genotype or prev.get("mode") != mode:
            raise ValueError("Existing output directory belongs to a different genotype or mode")
        context.loadCheckpoint(chk_path.read_bytes())
        completed_steps = int(prev.get("completed_steps", context.getStepCount()))
        if monitor_state_path.is_file():
            monitor.load_state(json.loads(monitor_state_path.read_text(encoding="utf-8")))
        print(
            json.dumps(
                {
                    "action": "RESUMING",
                    "genotype": genotype,
                    "replica": replica,
                    "mode": mode,
                    "completed_steps": completed_steps,
                    "target_steps": total_steps,
                }
            ),
            flush=True,
        )
    else:
        context.setPeriodicBoxVectors(*(mm.Vec3(*row) * unit.nanometer for row in start_box))
        context.setPositions(start_xyz * unit.nanometer)
        context.applyConstraints(1e-6)
        if start_vel is not None and hydrogen_mass_amu is None:
            context.setVelocities(start_vel * (unit.nanometer / unit.picosecond))
        else:
            # Fresh velocities match the repartitioned HMR mass distribution cleanly
            context.setVelocitiesToTemperature(TEMPERATURE_K * unit.kelvin, run_seed + 2)
        context.applyVelocityConstraints(1e-6)
        # Brief 2 fs thermalization bridge before 4 fs HMR integration
        if thermalize_ps > 0:
            bridge_dt = min(0.002, dt_ps)
            bridge_steps = max(1, int(round(thermalize_ps / bridge_dt)))
            integrator.setStepSize(bridge_dt * unit.picosecond)
            integrator.step(bridge_steps)
            integrator.setStepSize(dt_ps * unit.picosecond)
            context.setTime(0.0 * unit.picosecond)
            context.setStepCount(0)
        completed_steps = 0

    report: dict[str, Any] = {
        "schema": "scn8a-panel-production-hmr/1.0",
        "status": "PRODUCTION_RUNNING",
        "genotype": genotype,
        "replica": replica,
        "mode": mode,
        "ensemble": "NPT (XYIsotropic, ZFree, 1 bar)" if mode == "unbiased" else "NVT (fixed box, applied E_z)",
        "electric_field": efield_meta,
        "timestep_fs": timestep_fs,
        "hydrogen_mass_amu": hydrogen_mass_amu,
        "temperature_K": TEMPERATURE_K,
        "seed": run_seed,
        "platform": actual_plat,
        "OpenMM": mm.__version__,
        "packed_dir": str(packed_dir.resolve()),
        "start_npz": str(start_npz.resolve()),
        "start_npz_sha256": sha256(start_npz),
        "subset_atom_count": int(len(subset_indices)),
        "target_duration_ns": duration_ns,
        "target_steps": total_steps,
        "steps_per_frame": steps_per_frame,
        "report_interval_ps": steps_per_frame * dt_ps,
        "completed_steps": completed_steps,
        "completed_ns": completed_steps * dt_ps / 1000.0,
    }
    atomic_json(status_path, report)

    csv_fields = [
        "step",
        "time_ps",
        "box_x_nm",
        "box_y_nm",
        "box_z_nm",
        "P_to_P_nm",
        "water_deka",
        "water_cavity",
        "water_gate",
        "gate_water_wire",
        "gate_water_wire_gap_A",
        "bilayer_core_water_outside_pore",
        "na_outer_vestibule",
        "na_deka",
        "na_cavity",
        "na_gate",
        "na_min_z_in_pore_A",
        "cum_na_inward",
        "cum_na_outward",
    ] + [f"hyd_site_{pos}" for pos in ALL_MUT_POSITIONS]

    dcd_mode = "r+b" if resuming else "wb"
    csv_mode = "a" if (resuming and csv_path.is_file()) else "w"

    with dcd_path.open(dcd_mode) as dcd_file, csv_path.open(csv_mode, newline="", encoding="utf-8") as csv_file:
        dcd = app.DCDFile(
            dcd_file,
            subset_top,
            dt_ps * unit.picosecond,
            firstStep=steps_per_frame,
            interval=steps_per_frame,
            append=resuming,
        )
        writer = csv.DictWriter(csv_file, fieldnames=csv_fields)
        if csv_mode == "w":
            writer.writeheader()
            csv_file.flush()

        chunk_t0 = time.monotonic()
        steps_since_chunk = 0
        while completed_steps < total_steps:
            step_block = min(steps_per_frame, total_steps - completed_steps)
            integrator.step(step_block)
            completed_steps += step_block
            steps_since_chunk += step_block

            st = context.getState(positions=True, energy=True)
            pos = np.asarray(st.getPositions(asNumpy=True).value_in_unit(unit.nanometer), dtype=np.float64)
            bx = np.asarray(st.getPeriodicBoxVectors(asNumpy=True).value_in_unit(unit.nanometer), dtype=np.float64)
            e_pot = st.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
            if not np.isfinite(e_pot) or not np.isfinite(pos).all():
                raise ValueError(f"Non-finite energy/coordinates at step {completed_steps} (E={e_pot})")

            # Write compact subset DCD frame
            dcd.writeModel(
                pos[subset_indices] * unit.nanometer,
                periodicBoxVectors=st.getPeriodicBoxVectors(),
            )
            # Evaluate full-system hydration, water-wire, electroporation & Na+ crossings
            row = monitor.evaluate(completed_steps * dt_ps, completed_steps, pos, np.diag(bx))
            writer.writerow(row)

            # Save rolling checkpoint at every chunk boundary or completion
            if steps_since_chunk >= steps_per_chunk or completed_steps >= total_steps:
                csv_file.flush()
                dcd_file.flush()
                st_full = context.getState(positions=True, velocities=True)
                vel = np.asarray(st_full.getVelocities(asNumpy=True).value_in_unit(unit.nanometer / unit.picosecond), dtype=np.float64)
                chk_path.write_bytes(context.createCheckpoint())
                np.savez_compressed(npz_path, xyz_nm=pos, velocities_nm_ps=vel, box_nm=bx)
                atomic_json(monitor_state_path, monitor.save_state())
                atomic_json(events_path, {"genotype": genotype, "replica": replica, "mode": mode, "events": monitor.events})

                elapsed_chunk = max(1e-6, time.monotonic() - chunk_t0)
                ns_per_day = (steps_since_chunk * dt_ps / 1000.0) / (elapsed_chunk / 86400.0)
                report.update(
                    completed_steps=completed_steps,
                    completed_ns=completed_steps * dt_ps / 1000.0,
                    ns_per_day_recent=round(ns_per_day, 2),
                    cum_na_inward=monitor.inward_crossings,
                    cum_na_outward=monitor.outward_crossings,
                    latest_bilayer_core_water_outside_pore=row["bilayer_core_water_outside_pore"],
                    electroporation_warning=bool(row["bilayer_core_water_outside_pore"] > 20),
                    wall_seconds=time.monotonic() - t0,
                )
                atomic_json(status_path, report)
                print(
                    json.dumps(
                        {
                            "genotype": genotype,
                            "replica": replica,
                            "mode": mode,
                            "completed_ns": round(report["completed_ns"], 3),
                            "ns_per_day": report["ns_per_day_recent"],
                            "water_gate": row["water_gate"],
                            "wire": row["gate_water_wire"],
                            "na_inward": monitor.inward_crossings,
                            "bilayer_defects": row["bilayer_core_water_outside_pore"],
                        }
                    ),
                    flush=True,
                )
                steps_since_chunk = 0
                chunk_t0 = time.monotonic()

    report["status"] = "PRODUCTION_COMPLETE"
    report["final_checkpoint_npz_sha256"] = sha256(npz_path)
    report["final_checkpoint_chk_sha256"] = sha256(chk_path)
    report["dcd_sha256"] = sha256(dcd_path)
    report["wall_seconds"] = time.monotonic() - t0
    atomic_json(status_path, report)
    return report


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--packed", required=True, type=Path, help="Packed WT or mutant membrane directory")
    parser.add_argument("--start-npz", required=True, type=Path, help="Equilibrated (or production) .npz checkpoint")
    parser.add_argument("--output", required=True, type=Path, help="Production run output directory")
    parser.add_argument("--genotype", required=True, choices=PANEL_GENOTYPES)
    parser.add_argument("--replica", type=int, default=1, choices=(1, 2, 3))
    parser.add_argument("--mode", default="unbiased", choices=("unbiased", "efield"))
    parser.add_argument("--duration-ns", type=float, default=50.0)
    parser.add_argument("--chunk-ns", type=float, default=2.0)
    parser.add_argument("--report-interval-ps", type=float, default=20.0)
    parser.add_argument("--timestep-fs", type=float, default=4.0)
    parser.add_argument("--hydrogen-mass-amu", type=float, default=3.0)
    parser.add_argument("--no-hmr", action="store_true", help="Disable HMR (use with --timestep-fs 2.0)")
    parser.add_argument("--voltage-mv", type=float, default=-300.0, help="Membrane voltage in mV for --mode efield")
    parser.add_argument("--seed", type=int, help="Override deterministic seed from md-replica-plan.csv")
    parser.add_argument("--thermalize-ps", type=float, default=5.0)
    parser.add_argument("--platform", default="auto", choices=("auto", "CUDA", "OpenCL", "CPU", "Reference"))
    parser.add_argument("--device-index", default="0")
    parser.add_argument("--precision", default="mixed", choices=("mixed", "single", "double"))
    args = parser.parse_args(argv)

    run_production(
        packed_dir=args.packed,
        start_npz=args.start_npz,
        output_dir=args.output,
        genotype=args.genotype,
        replica=args.replica,
        mode=args.mode,
        duration_ns=args.duration_ns,
        chunk_ns=args.chunk_ns,
        report_interval_ps=args.report_interval_ps,
        timestep_fs=args.timestep_fs,
        hydrogen_mass_amu=None if args.no_hmr else args.hydrogen_mass_amu,
        voltage_mv=args.voltage_mv,
        seed=args.seed,
        platform_name=args.platform,
        device_index=args.device_index,
        precision=args.precision,
        thermalize_ps=args.thermalize_ps,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
