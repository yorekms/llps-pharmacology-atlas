#!/usr/bin/env python3
"""Stage 4 (Option F) Full CPU-Only Trajectory Analysis & OPM Snapshot Exporter:
Compares completed 10.0 ns (-300 mV NVT) Holo-MD vs. exact matched Apo-MD runs:
  1. N1768D rep3 Apo vs. N1768D rep3 + Carbamazepine
  2. N1877S rep3 Apo vs. N1877S rep3 + Relutrigine (PRAX-562)

Computes:
  - Per-frame S6 activation-gate cross-diagonal CA dilation (S6_CONSTRICTION_RING)
  - Per-frame IFM inactivation-latch to receptor-pocket distance
  - Full all-atom ligand-to-protein residue contact persistence (<= 4.0 A & <= 4.5 A) across all 501 frames
  - OPM-aligned Na+ pore occupancy, deepest excursions, and cavity-hydration statistics (full 0-10 ns & steady-state 5-10 ns)
  - Exports 51 synchronized OPM-aligned PDB frames (0.0 -> 10.0 ns, dt = 0.2 ns) per run (protein + LIG + pore Na+)
    for 4K PyMOL 3D rescue poster (fig31), interactive .pse sessions, and QHD split-screen movie!

100% CPU-ONLY (0% GPU load) & 100% NON-DESTRUCTIVE.
"""
from __future__ import annotations

import json
import struct
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

WORK = Path(r"C:\Users\patel\.gemini\antigravity\scratch\SCN8A_Panel_Campaign\work")
RUNNER_DIR = Path(r"C:\Users\patel\.gemini\antigravity\scratch\SCN8A_Panel_Campaign\runner\scn8a_panel_runner")
STAGE4_DIR = WORK / "06-docking" / "stage4_holo_md"
ANA_DIR = STAGE4_DIR / "analysis"
OPM_FRAMES_DIR = ANA_DIR / "opm_frames"
ANA_DIR.mkdir(parents=True, exist_ok=True)
OPM_FRAMES_DIR.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(RUNNER_DIR))

from panel_config import (  # noqa: E402
    DEKA_RESIDUES,
    IFM_POCKET_RESIDUES,
    IFM_RESIDUES,
    OPM_8FHD,
    S6_CONSTRICTION_RING,
    kabsch_transform,
    minimum_image,
)

CORE_CA_RES = set(range(370, 415)) | set(range(936, 985)) | set(range(1413, 1468)) | set(range(1705, 1770))


def read_dcd_frames(dcd_path: Path) -> tuple[np.ndarray, np.ndarray]:
    """Fast pure-NumPy CHARMM/OpenMM DCD reader returning (coords_A [N_frames, N_atoms, 3], box_A [N_frames, 3])."""
    with dcd_path.open("rb") as f:
        def read_rec() -> bytes:
            raw = f.read(4)
            if len(raw) < 4:
                return b""
            n = struct.unpack("<i", raw)[0]
            data = f.read(n)
            end = struct.unpack("<i", f.read(4))[0]
            if end != n:
                raise ValueError(f"DCD Fortran record length mismatch: {n} != {end}")
            return data

        hdr = read_rec()
        assert hdr[:4] == b"CORD", f"Not a CORD DCD file: {hdr[:4]!r}"
        icntrl = struct.unpack("<20i", hdr[4:84])
        has_unitcell = bool(icntrl[10])
        _ = read_rec()  # title block
        natoms = struct.unpack("<i", read_rec())[0]

        coords = []
        boxes = []
        while True:
            if has_unitcell:
                uc = read_rec()
                if not uc:
                    break
                # OpenMM writes 6 doubles: [A, gamma, B, beta, alpha, C]
                vals = struct.unpack("<6d", uc)
                boxes.append([vals[0], vals[2], vals[5]])
            xb = read_rec()
            if not xb:
                break
            yb = read_rec()
            zb = read_rec()
            x = np.frombuffer(xb, dtype="<f4")
            y = np.frombuffer(yb, dtype="<f4")
            z = np.frombuffer(zb, dtype="<f4")
            coords.append(np.column_stack((x, y, z)))
            if not has_unitcell:
                boxes.append([190.0, 190.0, 190.0])

    return np.asarray(coords, dtype=np.float32), np.asarray(boxes, dtype=np.float64)


def parse_subset_pdb(pdb_path: Path) -> list[dict[str, Any]]:
    """Parse OpenMM subset_topology.pdb atom metadata cleanly matching DCD atom order."""
    atoms: list[dict[str, Any]] = []
    for ln in pdb_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if ln.startswith(("ATOM  ", "HETATM")):
            an = ln[12:16].strip()
            rn = ln[17:20].strip()
            ch = ln[21:22].strip() or "A"
            ri = int(ln[22:26])
            el = ln[76:78].strip() if len(ln) >= 78 else an[0]
            atoms.append({
                "rec": ln[:6].strip(),
                "name": an,
                "resname": rn,
                "chain": ch,
                "resid": ri,
                "elem": el.capitalize() if len(el) == 2 else el.upper(),
            })
    return atoms


def load_opm_ref_ca() -> dict[int, np.ndarray]:
    ca: dict[int, np.ndarray] = {}
    for ln in OPM_8FHD.read_text(encoding="utf-8", errors="ignore").splitlines():
        if ln.startswith("ATOM  ") and ln[21] == "A" and ln[12:16].strip() == "CA":
            ca[int(ln[22:26])] = np.array(
                [float(ln[30:38]), float(ln[38:46]), float(ln[46:54])], dtype=np.float64
            )
    return ca


def write_opm_pdb_snapshot(
    out_pdb: Path,
    atoms: list[dict[str, Any]],
    coords_opm: np.ndarray,
    prot_keep_idx: np.ndarray,
    lig_idx: np.ndarray,
    na_idx: np.ndarray,
    na_keep_mask: np.ndarray,
) -> None:
    lines: list[str] = []
    serial = 1
    for i in prot_keep_idx:
        a = atoms[int(i)]
        p = coords_opm[int(i)]
        an = f" {a['name']:<3s}" if len(a["name"]) < 4 else a["name"][:4]
        lines.append(
            f"ATOM  {serial:5d} {an:4s} {a['resname']:>3s} A{a['resid']:4d}    "
            f"{p[0]:8.3f}{p[1]:8.3f}{p[2]:8.3f}  1.00  0.00          {a['elem']:>2s}\n"
        )
        serial += 1
    for i in lig_idx:
        a = atoms[int(i)]
        if a["elem"] == "H":
            continue
        p = coords_opm[int(i)]
        an = f" {a['name']:<3s}" if len(a["name"]) < 4 else a["name"][:4]
        lines.append(
            f"HETATM{serial:5d} {an:4s} LIG L   1    "
            f"{p[0]:8.3f}{p[1]:8.3f}{p[2]:8.3f}  1.00  0.00          {a['elem']:>2s}\n"
        )
        serial += 1
    na_res = 1
    for k, i in enumerate(na_idx):
        if not na_keep_mask[k]:
            continue
        p = coords_opm[int(i)]
        lines.append(
            f"HETATM{serial:5d}  NA   NA I{na_res:4d}    "
            f"{p[0]:8.3f}{p[1]:8.3f}{p[2]:8.3f}  1.00  0.00          NA\n"
        )
        serial += 1
        na_res += 1
    lines.append("END\n")
    out_pdb.write_text("".join(lines), encoding="utf-8")


def analyze_single_run(
    run_tag: str,
    run_dir: Path,
    opm_ca: dict[int, np.ndarray],
    is_holo: bool,
) -> dict[str, Any]:
    print(f"\n--- Analyzing {run_tag} ({run_dir}) ---", flush=True)
    csv_df = pd.read_csv(run_dir / "pore-hydration-ions.csv")
    atoms = parse_subset_pdb(run_dir / "subset_topology.pdb")
    coords, boxes = read_dcd_frames(run_dir / "trajectory_subset.dcd")
    n_frames, n_atoms, _ = coords.shape
    assert n_atoms == len(atoms), f"Atom count mismatch: DCD {n_atoms} vs PDB {len(atoms)}"
    # Reconcile DCD vs subset_topology.pdb atom ordering when subset_indices was unsorted (Apo runs: prot+ion+POP)
    meta_npz = run_dir / "subset_atoms.npz"
    if meta_npz.is_file():
        fi = np.load(meta_npz, allow_pickle=False)["full_atom_indices"]
        if len(fi) == n_atoms and not np.all(np.diff(fi) > 0):
            perm = np.argsort(fi)
            coords = coords[:, perm, :]
            print("  Aligned unsorted Apo DCD atom order (prot+ion+POP) -> subset_topology.pdb order!", flush=True)
    print(f"  Loaded {n_frames} DCD frames x {n_atoms:,} subset atoms; CSV rows={len(csv_df)}", flush=True)

    # Align frame counts cleanly (Holo has frame 0..500 = 501 frames; Apo has 1..500 = 500 frames)
    if len(csv_df) != n_frames:
        m = min(len(csv_df), n_frames)
        csv_df = csv_df.iloc[:m].reset_index(drop=True)
        coords = coords[:m]
        boxes = boxes[:m]
        n_frames = m

    # Index key selections
    prot_idx = np.array([i for i, a in enumerate(atoms) if a["chain"] == "A"], dtype=int)
    prot_heavy_idx = np.array(
        [i for i, a in enumerate(atoms) if a["chain"] == "A" and a["elem"] != "H"], dtype=int
    )
    prot_heavy_resids = np.array([atoms[int(i)]["resid"] for i in prot_heavy_idx], dtype=int)
    prot_heavy_resnames = [atoms[int(i)]["resname"] for i in prot_heavy_idx]
    resid_to_resname = {int(r): rn for r, rn in zip(prot_heavy_resids, prot_heavy_resnames)}

    ca_by_res = {atoms[i]["resid"]: i for i in prot_idx if atoms[i]["name"] == "CA"}
    common_core = sorted(set(CORE_CA_RES) & set(ca_by_res.keys()) & set(opm_ca.keys()))
    core_idx = np.array([ca_by_res[r] for r in common_core], dtype=int)
    opm_core_ref = np.array([opm_ca[r] for r in common_core], dtype=np.float64)
    deka_anchor_idx = ca_by_res[DEKA_RESIDUES[0]]

    s6_idx = [ca_by_res[r] for r in S6_CONSTRICTION_RING]
    ifm_idx = np.array([i for i in prot_heavy_idx if atoms[int(i)]["resid"] in IFM_RESIDUES], dtype=int)
    ifm_pock_idx = np.array([i for i in prot_heavy_idx if atoms[int(i)]["resid"] in IFM_POCKET_RESIDUES], dtype=int)

    lig_idx = np.array([i for i, a in enumerate(atoms) if a["resname"] == "LIG"], dtype=int)
    lig_heavy_idx = np.array(
        [i for i in lig_idx if atoms[int(i)]["elem"] != "H"], dtype=int
    )
    na_idx = np.array([i for i, a in enumerate(atoms) if a["resname"] == "NA"], dtype=int)

    # Export indices: 51 evenly spaced frames, snapping one slot to deepest Na+ frame in Apo so plunges appear live!
    export_frame_indices = np.linspace(0, n_frames - 1, 51).round().astype(int)
    if not is_holo and "na_min_z_in_pore_A" in csv_df.columns:
        idx_deep = int(csv_df["na_min_z_in_pore_A"].idxmin())
        nearest_slot = int(np.argmin(np.abs(export_frame_indices - idx_deep)))
        export_frame_indices[nearest_slot] = idx_deep
    export_map = {int(fi): k for k, fi in enumerate(export_frame_indices)}
    out_fdir = OPM_FRAMES_DIR / run_tag
    out_fdir.mkdir(parents=True, exist_ok=True)
    cloud_na_pts: list[np.ndarray] = []

    s6_diag = np.zeros(n_frames, dtype=np.float64)
    ifm_dist = np.zeros(n_frames, dtype=np.float64)
    opm_na_min_z = np.full(n_frames, np.nan, dtype=np.float64)
    opm_na_pore_tracks: list[list[list[float]]] = []
    opm_lig_com = np.full((n_frames, 3), np.nan, dtype=np.float64)

    # Contact tracking across all 501 frames for Holo runs
    res_unique = sorted(set(prot_heavy_resids.tolist()))
    res_to_pos = {r: k for k, r in enumerate(res_unique)}
    res_atom_lists = {r: prot_heavy_idx[prot_heavy_resids == r] for r in res_unique}
    # Pre-filter candidate residues near cavity (within 22 A of frame 0 ligand in OPM) for fast exact contact scan
    contact_counts_40 = np.zeros(len(res_unique), dtype=np.int32)
    contact_counts_45 = np.zeros(len(res_unique), dtype=np.int32)
    contact_min_d_sum = np.zeros(len(res_unique), dtype=np.float64)
    cand_res: list[int] = []

    for fi in range(n_frames):
        xyz = coords[fi].astype(np.float64)
        L = boxes[fi]
        anc = xyz[deka_anchor_idx]

        # Unwrap protein + ligand + Na+ around DEKA[0] cleanly via minimum image
        xyz_unw = anc + minimum_image(xyz - anc, L)

        # Rigid Kabsch align onto canonical 8FHD OPM frame
        rot, trans, _ = kabsch_transform(xyz_unw[core_idx], opm_core_ref)
        xyz_opm = xyz_unw @ rot + trans

        # 1. S6 activation-gate cross-diagonal CA distance (mean of DI-DIII & DII-DIV)
        d13 = float(np.linalg.norm(xyz_opm[s6_idx[0]] - xyz_opm[s6_idx[2]]))
        d24 = float(np.linalg.norm(xyz_opm[s6_idx[1]] - xyz_opm[s6_idx[3]]))
        s6_diag[fi] = 0.5 * (d13 + d24)

        # 2. IFM motif COM to IFM receptor pocket COM
        ifm_dist[fi] = float(np.linalg.norm(xyz_opm[ifm_idx].mean(axis=0) - xyz_opm[ifm_pock_idx].mean(axis=0)))

        # 3. Pore-axis Na+ ions in OPM frame (r_xy <= 10 A, z in [-24, +24] A)
        na_pts = xyz_opm[na_idx]
        na_r = np.hypot(na_pts[:, 0], na_pts[:, 1])
        na_z = na_pts[:, 2]
        in_pore = (na_r <= 9.5) & (na_z >= -22.0) & (na_z <= 18.0)
        if np.any(in_pore):
            opm_na_min_z[fi] = float(na_z[in_pore].min())
        keep_na_viz = (na_r <= 11.5) & (na_z >= -22.0) & (na_z <= 18.0)
        opm_na_pore_tracks.append(
            [[round(float(p[0]), 2), round(float(p[1]), 2), round(float(p[2]), 2)] for p in na_pts[keep_na_viz]]
        )
        # Collect dense 10-ns Na+ trajectory cloud (every 5th frame + EVERY deep-plunge frame z < -4 A!)
        pore_strict = (na_r <= 9.5) & (na_z >= -22.0) & (na_z <= 15.0)
        if fi % 5 == 0:
            for p in na_pts[pore_strict]:
                cloud_na_pts.append(p.copy())
        else:
            for p in na_pts[pore_strict & (na_z < -4.0)]:
                cloud_na_pts.append(p.copy())

        # 4. Holo ligand contacts & OPM COM
        if is_holo and len(lig_heavy_idx) > 0:
            lpts = xyz_opm[lig_heavy_idx]
            lcom = lpts.mean(axis=0)
            opm_lig_com[fi] = lcom
            if fi == 0:
                # Select all residues whose heavy atoms come within 22 A of initial cavity center
                for r in res_unique:
                    rpts0 = xyz_opm[res_atom_lists[r]]
                    if float(np.linalg.norm(rpts0.mean(axis=0) - lcom)) <= 22.0:
                        cand_res.append(r)
            for r in cand_res:
                rpts = xyz_opm[res_atom_lists[r]]
                dmin = float(np.linalg.norm(lpts[:, None, :] - rpts[None, :, :], axis=2).min())
                k = res_to_pos[r]
                contact_min_d_sum[k] += dmin
                if dmin <= 4.0:
                    contact_counts_40[k] += 1
                if dmin <= 4.5:
                    contact_counts_45[k] += 1

        # 5. Export 51 OPM-aligned PDB snapshots for PyMOL 3D poster & QHD movie
        if fi in export_map:
            slot = export_map[fi]
            write_opm_pdb_snapshot(
                out_fdir / f"frame_{slot:02d}.pdb",
                atoms,
                xyz_opm,
                prot_heavy_idx,
                lig_idx,
                na_idx,
                keep_na_viz,
            )

    # Export complete 10-ns pore Na+ cloud PDB for crisp 4K PyMOL overlay!
    cloud_lines = []
    for k_i, p in enumerate(cloud_na_pts, start=1):
        rid_c = (k_i - 1) % 9999 + 1
        cloud_lines.append(
            f"HETATM{min(k_i, 99999):5d}  NA   NA I{rid_c:4d}    {p[0]:8.3f}{p[1]:8.3f}{p[2]:8.3f}  1.00  0.00          NA\n"
        )
    cloud_lines.append("END\n")
    (out_fdir / "na_cloud_10ns.pdb").write_text("".join(cloud_lines), encoding="utf-8")

    # Assemble per-frame enriched DataFrame
    ts = csv_df.copy()
    ts["run_tag"] = run_tag
    ts["time_ns"] = ts["time_ps"] / 1000.0
    ts["s6_dilation_A"] = np.round(s6_diag, 3)
    ts["ifm_pocket_dist_A"] = np.round(ifm_dist, 3)
    ts["opm_na_min_z_A"] = np.round(opm_na_min_z, 3)
    if is_holo:
        ts["opm_lig_x_A"] = np.round(opm_lig_com[:, 0], 3)
        ts["opm_lig_y_A"] = np.round(opm_lig_com[:, 1], 3)
        ts["opm_lig_z_A"] = np.round(opm_lig_com[:, 2], 3)

    # Contact table for Holo
    contacts: list[dict[str, Any]] = []
    if is_holo:
        for r in cand_res:
            k = res_to_pos[r]
            pct40 = 100.0 * contact_counts_40[k] / n_frames
            pct45 = 100.0 * contact_counts_45[k] / n_frames
            if pct45 >= 5.0:
                contacts.append({
                    "run_tag": run_tag,
                    "resid": int(r),
                    "resname": resid_to_resname[r],
                    "label": f"{resid_to_resname[r]}{r}",
                    "pct_le_40A": round(pct40, 1),
                    "pct_le_45A": round(pct45, 1),
                    "mean_min_dist_A": round(float(contact_min_d_sum[k] / n_frames), 2),
                })
        contacts.sort(key=lambda x: (-x["pct_le_40A"], -x["pct_le_45A"], x["mean_min_dist_A"]))

    # Summary statistics (Full 0-10 ns AND Steady-State 5-10 ns)
    ss = ts[ts["time_ns"] >= 5.0]
    summary = {
        "run_tag": run_tag,
        "is_holo": is_holo,
        "n_frames": int(n_frames),
        "water_cavity_mean": round(float(ts["water_cavity"].mean()), 2),
        "water_cavity_sd": round(float(ts["water_cavity"].std()), 2),
        "water_cavity_ss_mean": round(float(ss["water_cavity"].mean()), 2),
        "water_gate_mean": round(float(ts["water_gate"].mean()), 2),
        "water_gate_ss_mean": round(float(ss["water_gate"].mean()), 2),
        "water_deka_mean": round(float(ts["water_deka"].mean()), 2),
        "wire_occ_pct": round(float(ts["gate_water_wire"].mean() * 100.0), 2),
        "wire_gap_median_A": round(float(ts.loc[ts["gate_water_wire_gap_A"] > 0, "gate_water_wire_gap_A"].median()), 2),
        "na_cavity_occ_pct": round(float((ts["na_cavity"] > 0).mean() * 100.0), 1),
        "na_gate_occ_pct": round(float((ts["na_gate"] > 0).mean() * 100.0), 2),
        "na_deka_occ_pct": round(float((ts["na_deka"] > 0).mean() * 100.0), 1),
        "na_min_z_mean_A": round(float(ts["na_min_z_in_pore_A"].mean()), 2),
        "na_min_z_ss_mean_A": round(float(ss["na_min_z_in_pore_A"].mean()), 2),
        "na_deepest_z_A": round(float(ts["na_min_z_in_pore_A"].min()), 2),
        "s6_dilation_mean_A": round(float(ts["s6_dilation_A"].mean()), 2),
        "s6_dilation_sd_A": round(float(ts["s6_dilation_A"].std()), 2),
        "s6_dilation_ss_mean_A": round(float(ss["s6_dilation_A"].mean()), 2),
        "ifm_dist_mean_A": round(float(ts["ifm_pocket_dist_A"].mean()), 2),
        "ifm_dist_ss_mean_A": round(float(ss["ifm_pocket_dist_A"].mean()), 2),
        "export_frame_indices": export_frame_indices.tolist(),
    }
    if is_holo:
        summary.update({
            "lig_rmsd_mean_A": round(float(ts["lig_heavy_rmsd_A"].mean()), 2),
            "lig_rmsd_ss_mean_A": round(float(ss["lig_heavy_rmsd_A"].mean()), 2),
            "lig_rmsd_final_A": round(float(ts["lig_heavy_rmsd_A"].iloc[-1]), 2),
            "lig_f1754_mean_A": round(float(ts["lig_f1754_min_dist_A"].mean()), 2),
            "lig_f1754_le40_pct": round(float((ts["lig_f1754_min_dist_A"] <= 4.0).mean() * 100.0), 1),
            "lig_f1754_le45_pct": round(float((ts["lig_f1754_min_dist_A"] <= 4.5).mean() * 100.0), 1),
            "lig_z_rel_mean_A": round(float(ts["lig_z_rel_A"].mean()), 2),
            "lig_z_rel_sd_A": round(float(ts["lig_z_rel_A"].std()), 2),
            "lig_r_xy_mean_A": round(float(ts["lig_r_xy_A"].mean()), 2),
            "top_10_contacts": contacts[:10],
        })

    print(
        f"  S6 dilation={summary['s6_dilation_mean_A']:.2f} A (ss={summary['s6_dilation_ss_mean_A']:.2f}) | "
        f"IFM={summary['ifm_dist_mean_A']:.2f} A | H2O_cav={summary['water_cavity_mean']:.1f} | "
        f"Na_min_z={summary['na_min_z_mean_A']:+.2f} (deepest={summary['na_deepest_z_A']:+.2f} A)",
        flush=True,
    )
    if contacts:
        top_str = ", ".join(f"{c['label']}({c['pct_le_40A']:.0f}%)" for c in contacts[:8])
        print(f"  Top <=4.0 A contacts: {top_str}", flush=True)

    return {"ts": ts, "summary": summary, "contacts": contacts}


def main():
    opm_ca = load_opm_ref_ca()
    specs = [
        ("N1768D_rep3_Apo",           WORK / "04-production-efield" / "efield_-300mV" / "N1768D" / "rep3", False),
        ("N1768D_rep3_Carbamazepine", STAGE4_DIR / "runs" / "N1768D_rep3_Carbamazepine",                  True),
        ("N1877S_rep3_Apo",           WORK / "04-production-efield" / "efield_-300mV" / "N1877S" / "rep3", False),
        ("N1877S_rep3_Relutrigine",   STAGE4_DIR / "runs" / "N1877S_rep3_Relutrigine",                    True),
    ]

    results = {}
    all_ts = []
    all_contacts = []
    for tag, rdir, is_holo in specs:
        res = analyze_single_run(tag, rdir, opm_ca, is_holo)
        results[tag] = res
        all_ts.append(res["ts"])
        all_contacts.extend(res["contacts"])

    # Pairwise Welch & Mann-Whitney stats (Apo vs Holo, full & steady-state 5-10 ns)
    comparisons = {}
    for pair_key, apo_tag, holo_tag in [
        ("N1768D_Carbamazepine", "N1768D_rep3_Apo", "N1768D_rep3_Carbamazepine"),
        ("N1877S_Relutrigine",   "N1877S_rep3_Apo", "N1877S_rep3_Relutrigine"),
    ]:
        a_df = results[apo_tag]["ts"]
        h_df = results[holo_tag]["ts"]
        comp = {}
        for col in ["water_cavity", "water_gate", "water_deka", "na_min_z_in_pore_A", "s6_dilation_A", "ifm_pocket_dist_A"]:
            av = a_df[col].dropna().values
            hv = h_df[col].dropna().values
            _, p_welch = stats.ttest_ind(hv, av, equal_var=False)
            _, p_mw = stats.mannwhitneyu(hv, av, alternative="two-sided")
            comp[col] = {
                "apo_mean": round(float(av.mean()), 3),
                "holo_mean": round(float(hv.mean()), 3),
                "delta": round(float(hv.mean() - av.mean()), 3),
                "pct_change": round(float(100.0 * (hv.mean() - av.mean()) / av.mean()), 2) if abs(av.mean()) > 1e-9 else 0.0,
                "p_welch": float(p_welch),
                "p_mannwhitney": float(p_mw),
            }
        comparisons[pair_key] = comp

    pd.concat(all_ts, ignore_index=True).to_csv(ANA_DIR / "stage4_holo_vs_apo_timeseries.csv", index=False)
    pd.DataFrame(all_contacts).to_csv(ANA_DIR / "stage4_ligand_contact_persistence.csv", index=False)
    payload = {
        "runs": {k: v["summary"] for k, v in results.items()},
        "comparisons": comparisons,
    }
    (ANA_DIR / "stage4_holo_vs_apo_summary.json").write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(f"\nDONE Stage 4 full trajectory analysis -> {ANA_DIR}", flush=True)


if __name__ == "__main__":
    main()
