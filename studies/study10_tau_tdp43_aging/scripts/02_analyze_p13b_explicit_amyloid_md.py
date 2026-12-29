#!/usr/bin/env python3
"""
Sim_P13 CPU-Only Analysis Script 02:
Complete Explicit-Water 4-Layer Amyloid Fibril MD Structural, Cross-Beta Stacking,
Backbone H-Bond, Latch, RMSF, and Inferential Statistical Analysis (Suite P13B: 12 x 15 ns = 180 ns).
100% CPU-ONLY (CUDA_VISIBLE_DEVICES="").
"""
from __future__ import annotations

import json
import math
import os
from pathlib import Path
from typing import Any

os.environ["CUDA_VISIBLE_DEVICES"] = ""

import numpy as np
import pandas as pd
from scipy import stats
from scipy.spatial.distance import cdist

ROOT = Path(r"Z:\Matt\Sim_P13_Tau_TDP43_Aging_and_cMod_Rescue")
OUT_ROOT = ROOT / "01_COMPLETE_ANALYSIS_AND_FIGURES"
TAB_DIR = OUT_ROOT / "03_Master_Tables_and_Statistics"
CACHE_DIR = TAB_DIR / "cached_arrays"
TAB_DIR.mkdir(parents=True, exist_ok=True)
CACHE_DIR.mkdir(parents=True, exist_ok=True)

MANIFEST_PATH = ROOT / "p13_manifest.json"
RESULTS_DIR = ROOT / "results"


def unwrap_triclinic_against_ref(xyz_raw: np.ndarray, box_raw: np.ndarray, ref_nm: np.ndarray) -> np.ndarray:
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


def parse_protein_pdb(pdb_path: Path) -> dict[str, Any]:
    """Parse protein_init.pdb: 0-based atom index matches xyz_nm axis 1."""
    atoms = []
    coords_A = []
    for line in pdb_path.read_text(encoding="utf-8").splitlines():
        if not line.startswith("ATOM"):
            continue
        aname = line[12:16].strip()
        resname = line[17:20].strip()
        chain = line[21].strip()
        resid = int(line[22:26].strip())
        x = float(line[30:38])
        y = float(line[38:46])
        z = float(line[46:54])
        elem = line[76:78].strip() if len(line) >= 78 else aname[0]
        idx = len(atoms)
        atoms.append((idx, chain, resid, resname, aname, elem))
        coords_A.append((x, y, z))
    return {"atoms": atoms, "coords_A": np.asarray(coords_A, dtype=np.float64)}


def kabsch_align(traj_A: np.ndarray, ref_A: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Align each frame of traj_A (F, N, 3) onto ref_A (N, 3)."""
    ref0 = ref_A - np.mean(ref_A, axis=0, keepdims=True)
    n_f = traj_A.shape[0]
    aln = np.empty_like(traj_A)
    rmsd = np.empty(n_f, dtype=np.float64)
    for f in range(n_f):
        mob = traj_A[f] - np.mean(traj_A[f], axis=0, keepdims=True)
        u_m, _, vt_m = np.linalg.svd(mob.T @ ref0)
        d_s = np.sign(np.linalg.det(u_m @ vt_m))
        rot = u_m @ np.diag([1.0, 1.0, d_s]) @ vt_m
        a = mob @ rot
        aln[f] = a
        rmsd[f] = math.sqrt(float(np.mean(np.sum((a - ref0) ** 2, axis=-1))))
    return aln, rmsd


def compute_hbond_occupancy(
    xyz_A: np.ndarray,
    donor_N_idx: int,
    donor_H_idx: int | None,
    acc_O_idx: int,
    dist_cut: float = 3.5,
    angle_cut_deg: float = 120.0,
) -> np.ndarray:
    """Return boolean array (n_frames,) for N(-H)...O H-bond."""
    if donor_H_idx is None:
        # Proline or N-terminus without amide H cannot donate standard backbone NH->O H-bond
        return np.zeros(xyz_A.shape[0], dtype=bool)
    pN = xyz_A[:, donor_N_idx, :]
    pH = xyz_A[:, donor_H_idx, :]
    pO = xyz_A[:, acc_O_idx, :]
    d_NO = np.linalg.norm(pN - pO, axis=-1)
    v_HN = pN - pH
    v_HO = pO - pH
    n1 = np.linalg.norm(v_HN, axis=-1)
    n2 = np.linalg.norm(v_HO, axis=-1)
    cos_ang = np.sum(v_HN * v_HO, axis=-1) / np.maximum(1e-8, n1 * n2)
    cos_cut = math.cos(math.radians(angle_cut_deg))
    # angle N-H...O >= 120 deg means cos(angle) <= cos(120) = -0.5
    return (d_NO <= dist_cut) & (cos_ang <= cos_cut)


def hedges_g(a: np.ndarray, b: np.ndarray) -> float:
    na, nb = len(a), len(b)
    if na < 2 or nb < 2:
        return math.nan
    va, vb = float(np.var(a, ddof=1)), float(np.var(b, ddof=1))
    sp = math.sqrt(((na - 1) * va + (nb - 1) * vb) / (na + nb - 2))
    if sp < 1e-12:
        return math.nan
    d = (float(np.mean(a)) - float(np.mean(b))) / sp
    j = 1.0 - 3.0 / (4.0 * (na + nb - 2) - 1.0)
    return d * j


def ordered_stack_chains(pdb_coords_A: np.ndarray, chain_ca_map: dict[str, list[int]]) -> list[str]:
    """Order the 4 chains spatially along the principal fibril stacking axis (PC1 of chain COMs)."""
    chs = sorted(chain_ca_map.keys())
    coms = np.array([np.mean(pdb_coords_A[chain_ca_map[c]], axis=0) for c in chs])
    coms_c = coms - np.mean(coms, axis=0, keepdims=True)
    _, _, vt = np.linalg.svd(coms_c)
    proj = coms_c @ vt[0]
    order = np.argsort(proj)
    return [chs[i] for i in order]


def main() -> None:
    manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    per_job_rows = []
    cached: dict[str, np.ndarray] = {}
    block_metrics: dict[str, dict[str, np.ndarray]] = {}
    rep_metrics: dict[str, dict[str, list[float]]] = {}

    for job in manifest["jobs"]:
        if job["engine"] != "p13_explicit_amyloid_md":
            continue
        jid = job["job_id"]
        params = job["params"]
        jdir = RESULTS_DIR / jid
        res = json.loads((jdir / "result_summary.json").read_text(encoding="utf-8"))
        meta = json.loads((jdir / "atom_indices.json").read_text(encoding="utf-8"))
        pdb_info = parse_protein_pdb(jdir / "protein_init.pdb")
        atoms = pdb_info["atoms"]
        ref_A = pdb_info["coords_A"]
        ref_nm = ref_A / 10.0

        npz = np.load(jdir / "protein_frames_nm.npz")
        xyz_raw = npz["xyz_nm"]
        box_raw = npz["box_vecs_nm"]
        n_frames = xyz_raw.shape[0]
        t_ns = (np.arange(1, n_frames + 1) * float(params["save_every_ps"]) / 1000.0)

        xyz_u_nm = unwrap_triclinic_against_ref(xyz_raw, box_raw, ref_nm)
        xyz_u_A = xyz_u_nm * 10.0

        # Build residue/chain lookup maps
        ca_by_ch_res: dict[tuple[str, int], int] = {}
        bb_by_ch_res: dict[tuple[str, int], dict[str, int]] = {}
        heavy_by_ch_res: dict[tuple[str, int], list[int]] = {}
        og1_by_ch_res: dict[tuple[str, int], int] = {}
        resname_by_res: dict[int, str] = {}
        chain_ca_map: dict[str, list[int]] = {}
        chain_rids_map: dict[str, list[int]] = {}

        for idx, ch, rid, rname, aname, elem in atoms:
            resname_by_res[rid] = rname
            if aname == "CA":
                ca_by_ch_res[(ch, rid)] = idx
                chain_ca_map.setdefault(ch, []).append(idx)
                chain_rids_map.setdefault(ch, []).append(rid)
            if aname in ("N", "H", "HN", "O"):
                key = "H" if aname in ("H", "HN") else aname
                bb_by_ch_res.setdefault((ch, rid), {})[key] = idx
            if aname == "OG1":
                og1_by_ch_res[(ch, rid)] = idx
            if elem != "H" and not aname.startswith("H"):
                heavy_by_ch_res.setdefault((ch, rid), []).append(idx)

        # Determine true spatial stacking order of the 4 chains
        stack_order = ordered_stack_chains(ref_A, chain_ca_map)
        adj_pairs = [(stack_order[i], stack_order[i + 1]) for i in range(len(stack_order) - 1)]
        core_chains = [stack_order[1], stack_order[2]]
        edge_chains = [stack_order[0], stack_order[3]]
        rids_unique = sorted(set(chain_rids_map[stack_order[0]]))
        n_res = len(rids_unique)

        # Verify PBC integrity (max single-frame CA displacement)
        ca_idx_all = np.asarray(meta["ca_idx"], dtype=int)
        ca_rids_all = np.asarray(meta["ca_rids"], dtype=int)
        ca_ch_all = np.asarray(meta["ca_chains"])
        ca_A = xyz_u_A[:, ca_idx_all, :]
        max_ca_jump_A = float(np.max(np.linalg.norm(np.diff(ca_A, axis=0), axis=-1)))

        # Alignment & RMSD (vs frame 0 matching runner, AND vs cryo-EM ref_A)
        aln_f0, rmsd_vs_f0 = kabsch_align(ca_A, ca_A[0])
        _, rmsd_vs_cryo = kabsch_align(ca_A, ref_A[ca_idx_all])

        # Core 2 layers & Edge 2 layers RMSD
        core_mask = np.isin(ca_ch_all, core_chains)
        edge_mask = np.isin(ca_ch_all, edge_chains)
        aln_core, rmsd_core_f0 = kabsch_align(ca_A[:, core_mask, :], ca_A[0, core_mask, :])
        _, rmsd_edge_f0 = kabsch_align(ca_A[:, edge_mask, :], ca_A[0, edge_mask, :])

        # Equilibration slice: last 75% (frames 150..599 -> 3.75..15.0 ns, identical to runner)
        eq = slice(max(0, n_frames // 4), n_frames)
        n_eq = n_frames - (n_frames // 4)

        # Per-residue RMSF (averaged over all 4 chains, plus core vs edge)
        eq_mean_pos = np.mean(aln_f0[eq], axis=0, keepdims=True)
        rmsf_all_ca = np.sqrt(np.mean(np.sum((aln_f0[eq] - eq_mean_pos) ** 2, axis=-1), axis=0))

        # Per-residue averaged across 4 chains, core 2 chains, edge 2 chains
        rmsf_res_4ch = np.zeros(n_res)
        rmsf_res_core = np.zeros(n_res)
        rmsf_res_edge = np.zeros(n_res)
        for ri, rid in enumerate(rids_unique):
            m_all = ca_rids_all == rid
            rmsf_res_4ch[ri] = float(np.mean(rmsf_all_ca[m_all]))
            rmsf_res_core[ri] = float(np.mean(rmsf_all_ca[m_all & core_mask]))
            rmsf_res_edge[ri] = float(np.mean(rmsf_all_ca[m_all & edge_mask]))

        r1_lo, r1_hi = params["region1_range"]
        r2_lo, r2_hi = params["region2_range"]
        m1 = (ca_rids_all >= r1_lo) & (ca_rids_all <= r1_hi)
        m2 = (ca_rids_all >= r2_lo) & (ca_rids_all <= r2_hi)

        # Interlayer CA-CA stacking distances across ALL 3 true adjacent interfaces
        # shape: (3, n_frames, n_res)
        stack_3if = np.zeros((3, n_frames, n_res), dtype=np.float64)
        for pi, (cA, cB) in enumerate(adj_pairs):
            idxA = np.array([ca_by_ch_res[(cA, r)] for r in rids_unique], dtype=int)
            idxB = np.array([ca_by_ch_res[(cB, r)] for r in rids_unique], dtype=int)
            stack_3if[pi] = np.linalg.norm(xyz_u_A[:, idxA, :] - xyz_u_A[:, idxB, :], axis=-1)

        stack_t_all3 = np.mean(stack_3if, axis=(0, 2))  # (n_frames,)
        stack_t_core = np.mean(stack_3if[1], axis=1)     # (n_frames,) interior core-core pair!
        stack_t_if0 = np.mean(stack_3if[0], axis=1)
        stack_t_if2 = np.mean(stack_3if[2], axis=1)

        stack_res_all3 = np.mean(stack_3if[:, eq, :], axis=(0, 1))  # (n_res,)
        stack_res_core = np.mean(stack_3if[1, eq, :], axis=0)       # (n_res,)

        # Inter-layer parallel cross-beta backbone H-bonds across all 3 adjacent interfaces
        # In parallel in-register cross-beta sheets, peptide planes alternate so N(r) on layer k
        # donates to O(r-1), O(r), or O(r+1) on adjacent layer k+1 (and vice versa).
        # Count donor-site occupancy at residue r (whether N(r)-H on cA or cB donates an inter-layer H-bond to O(r+dr), dr in {-1,0,+1}).
        hb_3if = np.zeros((3, n_frames, n_res), dtype=np.float64)
        for pi, (cA, cB) in enumerate(adj_pairs):
            for ri, rid in enumerate(rids_unique):
                bbA = bb_by_ch_res.get((cA, rid), {})
                bbB = bb_by_ch_res.get((cB, rid), {})
                hb_hit = np.zeros(n_frames, dtype=bool)
                for dr in (-1, 0, 1):
                    bbB_acc = bb_by_ch_res.get((cB, rid + dr), {})
                    bbA_acc = bb_by_ch_res.get((cA, rid + dr), {})
                    if "N" in bbA and "O" in bbB_acc:
                        hb_hit |= compute_hbond_occupancy(xyz_u_A, bbA["N"], bbA.get("H"), bbB_acc["O"])
                    if "N" in bbB and "O" in bbA_acc:
                        hb_hit |= compute_hbond_occupancy(xyz_u_A, bbB["N"], bbB.get("H"), bbA_acc["O"])
                hb_3if[pi, :, ri] = hb_hit.astype(np.float64)

        hb_count_t = np.sum(hb_3if, axis=(0, 2))  # total inter-layer backbone H-bonds per frame (max 3*n_res)
        hb_frac_t = hb_count_t / float(3 * n_res)
        hb_res_occ = np.mean(hb_3if[:, eq, :], axis=(0, 1))  # per-residue occupancy [0..1] across all 3 interfaces
        hb_core_occ = np.mean(hb_3if[1, eq, :], axis=0)      # interior core-core interface per-residue occupancy

        # Native contact fraction Q(t): CA pairs < 8.0 A in ref_A (|res_i - res_j| >= 4 if same chain, or inter-chain)
        ref_ca = ref_A[ca_idx_all]
        d_ref = cdist(ref_ca, ref_ca)
        n_ca = len(ca_idx_all)
        nat_i, nat_j, nat_d0 = [], [], []
        for i in range(n_ca):
            for j in range(i + 1, n_ca):
                same_ch = ca_ch_all[i] == ca_ch_all[j]
                if same_ch and abs(int(ca_rids_all[i]) - int(ca_rids_all[j])) < 4:
                    continue
                if d_ref[i, j] < 8.0:
                    nat_i.append(i)
                    nat_j.append(j)
                    nat_d0.append(d_ref[i, j])
        nat_i = np.asarray(nat_i, dtype=int)
        nat_j = np.asarray(nat_j, dtype=int)
        nat_d0 = np.asarray(nat_d0, dtype=np.float64)
        d_nat_t = np.linalg.norm(ca_A[:, nat_i, :] - ca_A[:, nat_j, :], axis=-1)
        # Best-Hummer-Eaton smooth native contact fraction Q(t) (beta=5 A^-1, lambda=1.8 -> or standard 1.2*d0)
        q_nat_t = np.mean(1.0 / (1.0 + np.exp(5.0 * (d_nat_t - 1.2 * nat_d0[None, :]))), axis=1)

        # Radius of gyration Rg(t) of CA atoms
        ca_centered = ca_A - np.mean(ca_A, axis=1, keepdims=True)
        rg_t = np.sqrt(np.mean(np.sum(ca_centered**2, axis=-1), axis=1))

        # Runner latches (time series)
        def min_heavy_dist_t(ia: list[int], ib: list[int]) -> np.ndarray:
            arr_a = np.asarray(ia, dtype=int)
            arr_b = np.asarray(ib, dtype=int)
            return np.array([float(np.min(cdist(xyz_u_A[f, arr_a, :], xyz_u_A[f, arr_b, :]))) for f in range(n_frames)])

        l1_t = min_heavy_dist_t(meta["p1_a"], meta["p1_b"])
        l2_t = min_heavy_dist_t(meta["p2_a"], meta["p2_b"])

        # Scaffold-specific local site metrics
        is_5o3l = "5O3L" in jid
        if is_5o3l:
            scaffold = "5O3L_TauPHF"
            cond = "TauPHF_I308P" if "I308P" in jid else "TauPHF_WT"
            phf6_mask = np.array([(306 <= r <= 311) for r in rids_unique])
            r1_res_mask = np.array([(r1_lo <= r <= r1_hi) for r in rids_unique])
            r2_res_mask = np.array([(r2_lo <= r <= r2_hi) for r in rids_unique])
            site_idx = rids_unique.index(308)
            site_stack_t = np.mean(stack_3if[:, :, site_idx], axis=0)
            phf6_stack_t = np.mean(stack_3if[:, :, phf6_mask], axis=(0, 2))
            r1_stack_t = np.mean(stack_3if[:, :, r1_res_mask], axis=(0, 2))
            r2_stack_t = np.mean(stack_3if[:, :, r2_res_mask], axis=(0, 2))
            phf6_hb_t = np.mean(hb_3if[:, :, phf6_mask], axis=(0, 2))
            site_hb_t = np.mean(hb_3if[:, :, site_idx], axis=0)
            # Inter-layer 308-308 heavy atom min dist across all 3 interfaces
            site_heavy_3if = np.mean(
                [min_heavy_dist_t(heavy_by_ch_res[(cA, 308)], heavy_by_ch_res[(cB, 308)]) for cA, cB in adj_pairs],
                axis=0,
            )
            extra_site = {
                "site308_CA_stack_A": round(float(np.mean(site_stack_t[eq])), 3),
                "phf6_306_311_CA_stack_A": round(float(np.mean(phf6_stack_t[eq])), 3),
                "region1_CA_stack_A": round(float(np.mean(r1_stack_t[eq])), 3),
                "region2_CA_stack_A": round(float(np.mean(r2_stack_t[eq])), 3),
                "site308_hbond_occ_pct": round(float(100.0 * np.mean(site_hb_t[eq])), 2),
                "phf6_hbond_occ_pct": round(float(100.0 * np.mean(phf6_hb_t[eq])), 2),
                "site308_heavy_min_A": round(float(np.mean(site_heavy_3if[eq])), 3),
                "site315_CA_stack_A": math.nan,
                "site337_CA_stack_A": math.nan,
                "site315_all3if_heavy_min_A": math.nan,
                "site337_all3if_heavy_min_A": math.nan,
                "site315_OG1_hbond_dist_A": math.nan,
            }
            cached[f"{jid}__phf6_stack_t"] = phf6_stack_t.astype(np.float32)
            cached[f"{jid}__site308_stack_t"] = site_stack_t.astype(np.float32)
        else:
            scaffold = "7PY2_TDP43"
            if "M337V" in jid:
                cond = "TDP43_M337V"
            elif "A315T" in jid:
                cond = "TDP43_A315T"
            else:
                cond = "TDP43_WT"
            r1_res_mask = np.array([(r1_lo <= r <= r1_hi) for r in rids_unique])
            r2_res_mask = np.array([(r2_lo <= r <= r2_hi) for r in rids_unique])
            idx315 = rids_unique.index(315)
            idx337 = rids_unique.index(337)
            s315_t = np.mean(stack_3if[:, :, idx315], axis=0)
            s337_t = np.mean(stack_3if[:, :, idx337], axis=0)
            r1_stack_t = np.mean(stack_3if[:, :, r1_res_mask], axis=(0, 2))
            r2_stack_t = np.mean(stack_3if[:, :, r2_res_mask], axis=(0, 2))
            # All 3 interfaces heavy-atom min dist at 315-315 and 337-337
            d315_ifs = [min_heavy_dist_t(heavy_by_ch_res[(cA, 315)], heavy_by_ch_res[(cB, 315)]) for cA, cB in adj_pairs]
            d337_ifs = [min_heavy_dist_t(heavy_by_ch_res[(cA, 337)], heavy_by_ch_res[(cB, 337)]) for cA, cB in adj_pairs]
            # Check Thr315 OG1-OG1 interlayer distance if A315T
            og1_dist = math.nan
            if all((c, 315) in og1_by_ch_res for c in stack_order):
                og_d = [
                    np.linalg.norm(xyz_u_A[eq, og1_by_ch_res[(cA, 315)], :] - xyz_u_A[eq, og1_by_ch_res[(cB, 315)], :], axis=-1)
                    for cA, cB in adj_pairs
                ]
                og1_dist = round(float(np.mean(og_d)), 3)
                # Also save per-interface OG1-OG1 for A315T inspection
                cached[f"{jid}__thr315_og1_ifs_eq"] = np.array([float(np.mean(x)) for x in og_d], dtype=np.float32)

            extra_site = {
                "site308_CA_stack_A": math.nan,
                "phf6_306_311_CA_stack_A": math.nan,
                "region1_CA_stack_A": round(float(np.mean(r1_stack_t[eq])), 3),
                "region2_CA_stack_A": round(float(np.mean(r2_stack_t[eq])), 3),
                "site308_hbond_occ_pct": math.nan,
                "phf6_hbond_occ_pct": math.nan,
                "site308_heavy_min_A": math.nan,
                "site315_CA_stack_A": round(float(np.mean(s315_t[eq])), 3),
                "site337_CA_stack_A": round(float(np.mean(s337_t[eq])), 3),
                "site315_all3if_heavy_min_A": round(float(np.mean([np.mean(x[eq]) for x in d315_ifs])), 3),
                "site337_all3if_heavy_min_A": round(float(np.mean([np.mean(x[eq]) for x in d337_ifs])), 3),
                "site315_OG1_hbond_dist_A": og1_dist,
            }
            cached[f"{jid}__d315_3if_t"] = np.asarray(d315_ifs, dtype=np.float32)
            cached[f"{jid}__d337_3if_t"] = np.asarray(d337_ifs, dtype=np.float32)

        # 5 equilibrium blocks for block-SEM and pooled-block inferential stats
        def split5(arr1d: np.ndarray) -> np.ndarray:
            return np.array([float(np.mean(b)) for b in np.array_split(arr1d[eq], 5)], dtype=np.float64)

        b_rmsd = split5(rmsd_vs_f0)
        b_rmsd_core = split5(rmsd_core_f0)
        b_stack_if0 = split5(stack_t_if0)
        b_stack_core = split5(stack_t_core)
        b_stack_all3 = split5(stack_t_all3)
        b_hb_frac = split5(hb_frac_t) * 100.0
        b_q_nat = split5(q_nat_t)
        b_rg = split5(rg_t)
        b_l1 = split5(l1_t)
        b_l2 = split5(l2_t)

        block_metrics[jid] = {
            "cond": cond,
            "scaffold": scaffold,
            "rmsd_all": b_rmsd,
            "rmsd_core": b_rmsd_core,
            "stack_runner_if": split5(np.mean(np.linalg.norm(
                ca_A[:, ca_ch_all == sorted(set(ca_ch_all))[0], :] - ca_A[:, ca_ch_all == sorted(set(ca_ch_all))[1], :], axis=-1
            ), axis=1)),
            "stack_all3": b_stack_all3,
            "stack_core": b_stack_core,
            "hb_pct": b_hb_frac,
            "q_nat": b_q_nat,
            "rg": b_rg,
            "l1": b_l1,
            "l2": b_l2,
            "r1_stack": split5(r1_stack_t),
            "r2_stack": split5(r2_stack_t),
        }
        if is_5o3l:
            block_metrics[jid]["phf6_stack"] = split5(phf6_stack_t)
            block_metrics[jid]["site308_stack"] = split5(site_stack_t)
            block_metrics[jid]["phf6_hb_pct"] = split5(phf6_hb_t) * 100.0
        else:
            block_metrics[jid]["site315_stack"] = split5(s315_t)
            block_metrics[jid]["site337_stack"] = split5(s337_t)

        # Save cached traces for plotting
        cached[f"{jid}__t_ns"] = t_ns.astype(np.float32)
        cached[f"{jid}__rids"] = np.asarray(rids_unique, dtype=np.int32)
        cached[f"{jid}__rmsd_all_t"] = rmsd_vs_f0.astype(np.float32)
        cached[f"{jid}__rmsd_core_t"] = rmsd_core_f0.astype(np.float32)
        cached[f"{jid}__rmsd_edge_t"] = rmsd_edge_f0.astype(np.float32)
        cached[f"{jid}__stack_all3_t"] = stack_t_all3.astype(np.float32)
        cached[f"{jid}__stack_core_t"] = stack_t_core.astype(np.float32)
        cached[f"{jid}__stack_res_all3"] = stack_res_all3.astype(np.float32)
        cached[f"{jid}__stack_res_core"] = stack_res_core.astype(np.float32)
        cached[f"{jid}__hb_count_t"] = hb_count_t.astype(np.float32)
        cached[f"{jid}__hb_frac_t"] = hb_frac_t.astype(np.float32)
        cached[f"{jid}__hb_res_occ"] = hb_res_occ.astype(np.float32)
        cached[f"{jid}__hb_core_occ"] = hb_core_occ.astype(np.float32)
        cached[f"{jid}__rmsf_res_4ch"] = rmsf_res_4ch.astype(np.float32)
        cached[f"{jid}__rmsf_res_core"] = rmsf_res_core.astype(np.float32)
        cached[f"{jid}__rmsf_res_edge"] = rmsf_res_edge.astype(np.float32)
        cached[f"{jid}__q_nat_t"] = q_nat_t.astype(np.float32)
        cached[f"{jid}__rg_t"] = rg_t.astype(np.float32)
        cached[f"{jid}__l1_t"] = l1_t.astype(np.float32)
        cached[f"{jid}__l2_t"] = l2_t.astype(np.float32)

        row = {
            "job_id": jid,
            "scaffold": scaffold,
            "condition": cond,
            "stack_order": "-".join(stack_order),
            "n_solvated_atoms": int(meta["n_solvated_atoms"]),
            "n_prot_atoms": int(meta["n_prot_atoms"]),
            "prod_ns": float(params["prod_ns"]),
            "max_ca_frame_jump_A": round(max_ca_jump_A, 3),
            "pbc_clean": max_ca_jump_A < 10.0,
            "rmsd_all_eq_A": round(float(np.mean(rmsd_vs_f0[eq])), 3),
            "rmsd_all_block_SEM": round(float(np.std(b_rmsd, ddof=1) / math.sqrt(5)), 3),
            "rmsd_vs_cryo_eq_A": round(float(np.mean(rmsd_vs_cryo[eq])), 3),
            "rmsd_core2_eq_A": round(float(np.mean(rmsd_core_f0[eq])), 3),
            "rmsd_edge2_eq_A": round(float(np.mean(rmsd_edge_f0[eq])), 3),
            "stack_runner_if_A": res["mean_interlayer_CA_A"],
            "stack_if0_A": round(float(np.mean(stack_t_if0[eq])), 3),
            "stack_core_if1_A": round(float(np.mean(stack_t_core[eq])), 3),
            "stack_if2_A": round(float(np.mean(stack_t_if2[eq])), 3),
            "stack_all3_mean_A": round(float(np.mean(stack_t_all3[eq])), 3),
            "stack_all3_block_SEM": round(float(np.std(b_stack_all3, ddof=1) / math.sqrt(5)), 3),
            "rmsf_all_mean_A": round(float(np.mean(rmsf_all_ca)), 3),
            "rmsf_core2_mean_A": round(float(np.mean(rmsf_res_core)), 3),
            "rmsf_edge2_mean_A": round(float(np.mean(rmsf_res_edge)), 3),
            "rmsf_region1_mean_A": round(float(np.mean(rmsf_all_ca[m1])), 3),
            "rmsf_region2_mean_A": round(float(np.mean(rmsf_all_ca[m2])), 3),
            "hbond_total_eq": round(float(np.mean(hb_count_t[eq])), 2),
            "hbond_occ_all3_pct": round(float(100.0 * np.mean(hb_frac_t[eq])), 2),
            "hbond_occ_core_pct": round(float(100.0 * np.mean(hb_core_occ)), 2),
            "q_native_eq": round(float(np.mean(q_nat_t[eq])), 4),
            "rg_eq_A": round(float(np.mean(rg_t[eq])), 3),
            "latch1_dist_A": round(float(np.mean(l1_t[eq])), 3),
            "latch1_occ_le4p5A_pct": round(float(100.0 * np.mean(l1_t[eq] <= 4.5)), 2),
            "latch2_dist_A": round(float(np.mean(l2_t[eq])), 3),
            "latch2_occ_le4p5A_pct": round(float(100.0 * np.mean(l2_t[eq] <= 4.5)), 2),
            **extra_site,
            "elapsed_min": res["elapsed_min"],
            "worker_id": res["worker_id"],
        }
        per_job_rows.append(row)

    df_jobs = pd.DataFrame(per_job_rows)
    df_jobs.to_csv(TAB_DIR / "Table_S3_P13B_ExplicitMD_PerJob.csv", index=False)

    # =========================================================================
    # Table S4: Condition-level summary (across independent replicates)
    # =========================================================================
    summary_cols = [
        "rmsd_all_eq_A", "rmsd_core2_eq_A", "rmsd_edge2_eq_A",
        "stack_runner_if_A", "stack_core_if1_A", "stack_all3_mean_A",
        "rmsf_all_mean_A", "rmsf_core2_mean_A", "rmsf_region1_mean_A", "rmsf_region2_mean_A",
        "hbond_occ_all3_pct", "hbond_occ_core_pct", "q_native_eq", "rg_eq_A",
        "latch1_dist_A", "latch2_dist_A",
        "site308_CA_stack_A", "phf6_306_311_CA_stack_A", "site308_hbond_occ_pct", "phf6_hbond_occ_pct",
        "site315_CA_stack_A", "site337_CA_stack_A", "site315_all3if_heavy_min_A", "site337_all3if_heavy_min_A",
        "site315_OG1_hbond_dist_A",
    ]
    cond_rows = []
    for cond in ["TauPHF_WT", "TauPHF_I308P", "TDP43_WT", "TDP43_M337V", "TDP43_A315T"]:
        sub = df_jobs[df_jobs["condition"] == cond]
        rec: dict[str, Any] = {
            "scaffold": sub["scaffold"].iloc[0],
            "condition": cond,
            "n_replicates": len(sub),
            "total_sim_ns": float(sub["prod_ns"].sum()),
        }
        for col in summary_cols:
            vals = sub[col].dropna().to_numpy(dtype=float)
            if len(vals) == 0:
                rec[f"{col}_mean"] = math.nan
                rec[f"{col}_SD"] = math.nan
                rec[f"{col}_SEM"] = math.nan
            else:
                rec[f"{col}_mean"] = round(float(np.mean(vals)), 3)
                rec[f"{col}_SD"] = round(float(np.std(vals, ddof=1)), 3) if len(vals) > 1 else 0.0
                rec[f"{col}_SEM"] = round(float(np.std(vals, ddof=1) / math.sqrt(len(vals))), 3) if len(vals) > 1 else 0.0
        cond_rows.append(rec)
    df_cond = pd.DataFrame(cond_rows)
    df_cond.to_csv(TAB_DIR / "Table_S4_P13B_ExplicitMD_Condition_Summary.csv", index=False)

    # =========================================================================
    # Table S5: Inferential Statistics (both Replicate-level AND Pooled-Block-level)
    # =========================================================================
    stat_pairs = [
        ("5O3L: I308P vs WT", "TauPHF_I308P", "TauPHF_WT", [
            ("stack_runner_if_A", "stack_runner_if", "Runner Interface (A-C) CA Stacking (A)"),
            ("stack_all3_mean_A", "stack_all3", "All-3-Interface Mean CA Stacking (A)"),
            ("stack_core_if1_A", "stack_core", "Interior Core (C-E) CA Stacking (A)"),
            ("phf6_306_311_CA_stack_A", "phf6_stack", "PHF6 (306-311) Local CA Stacking (A)"),
            ("site308_CA_stack_A", "site308_stack", "Site 308 (I308P) CA Stacking (A)"),
            ("hbond_occ_all3_pct", "hb_pct", "Total Cross-Beta Backbone H-Bond Occupancy (%)"),
            ("phf6_hbond_occ_pct", "phf6_hb_pct", "PHF6 (306-311) Backbone H-Bond Occupancy (%)"),
            ("rmsd_all_eq_A", "rmsd_all", "Full 4-Layer CA RMSD (A)"),
            ("rmsd_core2_eq_A", "rmsd_core", "Interior Core (C+E) CA RMSD (A)"),
            ("rmsf_region1_mean_A", None, "Region 1 (306-316) Mean RMSF (A)"),
            ("rmsf_region2_mean_A", None, "Region 2 (330-355) Mean RMSF (A)"),
            ("rmsf_all_mean_A", None, "Global Mean CA RMSF (A)"),
            ("q_native_eq", "q_nat", "Native Contact Fraction Q"),
        ]),
        ("7PY2: M337V vs WT", "TDP43_M337V", "TDP43_WT", [
            ("rmsd_all_eq_A", "rmsd_all", "Full 4-Layer CA RMSD (A)"),
            ("rmsd_core2_eq_A", "rmsd_core", "Interior Core (A+D) CA RMSD (A)"),
            ("stack_runner_if_A", "stack_runner_if", "Runner Interface (B-A) CA Stacking (A)"),
            ("stack_all3_mean_A", "stack_all3", "All-3-Interface Mean CA Stacking (A)"),
            ("stack_core_if1_A", "stack_core", "Interior Core (A-D) CA Stacking (A)"),
            ("site337_CA_stack_A", "site337_stack", "Site 337 (M337V) CA Stacking (A)"),
            ("hbond_occ_all3_pct", "hb_pct", "Total Cross-Beta Backbone H-Bond Occupancy (%)"),
            ("rmsf_region1_mean_A", None, "Region 1 (310-325) Mean RMSF (A)"),
            ("rmsf_region2_mean_A", None, "Region 2 (326-345) Mean RMSF (A)"),
            ("latch1_dist_A", "l1", "Latch 1 (A:315-B:315) Heavy Min Dist (A)"),
            ("latch2_dist_A", "l2", "Latch 2 (A:337-B:337) Heavy Min Dist (A)"),
            ("q_native_eq", "q_nat", "Native Contact Fraction Q"),
        ]),
        ("7PY2: A315T vs WT", "TDP43_A315T", "TDP43_WT", [
            ("rmsd_all_eq_A", "rmsd_all", "Full 4-Layer CA RMSD (A)"),
            ("rmsd_core2_eq_A", "rmsd_core", "Interior Core (A+D) CA RMSD (A)"),
            ("stack_runner_if_A", "stack_runner_if", "Runner Interface (B-A) CA Stacking (A)"),
            ("stack_all3_mean_A", "stack_all3", "All-3-Interface Mean CA Stacking (A)"),
            ("stack_core_if1_A", "stack_core", "Interior Core (A-D) CA Stacking (A)"),
            ("site315_CA_stack_A", "site315_stack", "Site 315 (A315T) CA Stacking (A)"),
            ("hbond_occ_all3_pct", "hb_pct", "Total Cross-Beta Backbone H-Bond Occupancy (%)"),
            ("rmsf_region1_mean_A", None, "Region 1 (310-325) Mean RMSF (A)"),
            ("rmsf_region2_mean_A", None, "Region 2 (326-345) Mean RMSF (A)"),
            ("latch1_dist_A", "l1", "Latch 1 (A:315-B:315) Heavy Min Dist (A)"),
            ("latch2_dist_A", "l2", "Latch 2 (A:337-B:337) Heavy Min Dist (A)"),
            ("q_native_eq", "q_nat", "Native Contact Fraction Q"),
        ]),
    ]

    stat_rows = []
    for comp_name, cA, cB, metrics_spec in stat_pairs:
        subA = df_jobs[df_jobs["condition"] == cA]
        subB = df_jobs[df_jobs["condition"] == cB]
        jidsA = subA["job_id"].tolist()
        jidsB = subB["job_id"].tolist()
        for col, bkey, desc in metrics_spec:
            vA = subA[col].to_numpy(dtype=float)
            vB = subB[col].to_numpy(dtype=float)
            diff = float(np.mean(vA) - np.mean(vB))
            t_rep, p_rep = stats.ttest_ind(vA, vB, equal_var=False)
            g_rep = hedges_g(vA, vB)
            p_blk, pu_blk, g_blk, n_blk = math.nan, math.nan, math.nan, 0
            if bkey is not None:
                blkA = np.concatenate([block_metrics[j][bkey] for j in jidsA])
                blkB = np.concatenate([block_metrics[j][bkey] for j in jidsB])
                _, p_blk = stats.ttest_ind(blkA, blkB, equal_var=False)
                _, pu_blk = stats.mannwhitneyu(blkA, blkB, alternative="two-sided")
                g_blk = hedges_g(blkA, blkB)
                n_blk = len(blkA)
            stat_rows.append({
                "comparison": comp_name,
                "metric": desc,
                "col_key": col,
                "mean_mut": round(float(np.mean(vA)), 3),
                "sd_mut": round(float(np.std(vA, ddof=1)), 3),
                "mean_wt": round(float(np.mean(vB)), 3),
                "sd_wt": round(float(np.std(vB, ddof=1)), 3),
                "delta_mut_minus_wt": round(diff, 3),
                "pct_change": round(100.0 * diff / max(1e-6, abs(float(np.mean(vB)))), 2),
                "n_reps_per_group": len(vA),
                "rep_welch_p": round(float(p_rep), 5),
                "rep_hedges_g": round(g_rep, 3),
                "n_blocks_per_group": n_blk,
                "block_welch_p": round(float(p_blk), 6) if math.isfinite(p_blk) else math.nan,
                "block_mwu_p": round(float(pu_blk), 6) if math.isfinite(pu_blk) else math.nan,
                "block_hedges_g": round(g_blk, 3) if math.isfinite(g_blk) else math.nan,
            })
    df_stats = pd.DataFrame(stat_rows)
    df_stats.to_csv(TAB_DIR / "Table_S5_P13B_ExplicitMD_Inferential_Stats.csv", index=False)

    # Save cached arrays
    np.savez_compressed(CACHE_DIR / "p13b_explicit_md_traces.npz", **cached)

    # Print key findings
    print("=== P13B PER-JOB VALIDATED METRICS ===")
    print(df_jobs[[
        "job_id", "stack_order", "max_ca_frame_jump_A", "rmsd_all_eq_A", "rmsd_core2_eq_A",
        "stack_runner_if_A", "stack_core_if1_A", "stack_all3_mean_A",
        "hbond_occ_all3_pct", "q_native_eq", "latch1_dist_A", "latch2_dist_A"
    ]].to_string(index=False))

    print("\n=== P13B SITE-SPECIFIC METRICS (5O3L & 7PY2) ===")
    print(df_jobs[[
        "job_id", "site308_CA_stack_A", "phf6_306_311_CA_stack_A", "site308_hbond_occ_pct", "phf6_hbond_occ_pct",
        "site315_CA_stack_A", "site337_CA_stack_A", "site315_all3if_heavy_min_A", "site337_all3if_heavy_min_A", "site315_OG1_hbond_dist_A"
    ]].to_string(index=False))

    print("\n=== P13B INFERENTIAL STATS ===")
    print(df_stats[[
        "comparison", "metric", "mean_mut", "mean_wt", "delta_mut_minus_wt", "rep_welch_p", "rep_hedges_g", "block_welch_p", "block_hedges_g"
    ]].to_string(index=False))


if __name__ == "__main__":
    main()
