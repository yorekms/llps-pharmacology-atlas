#!/usr/bin/env python3
"""
Sim_P15 CPU-Only Deep Analysis Script 02:
Complete Explicit-Water Amber14/TIP3P-FB/150 mM KCl All-Atom MD Analysis (12 x 15 ns = 180 ns total):
  - 4MX3 PRKAR1A WT (n=3) vs Carney Complex p.Arg335Cys [ARG-333-CYS in 4MX3] (n=3)
  - 4WB5 PKA-Ca WT (n=3) vs 4WB7 DNAJB1-PRKACA FLC Oncofusion (n=3)

Computes:
  - Chain-aware PBC unwrapping & Kabsch alignment (full-chain AND shared kinase-core alignment for 4WB5/4WB7)
  - Full 0-15 ns RMSD(t), Rg(t), Latch 1 & Latch 2 distance traces, inter-domain distances
  - Per-residue RMSF & Delta-RMSF (mean +/- SEM across n=3 replicates)
  - Primary replicate-level statistical tests (n=3 vs n=3: Student t, Welch t, permutation exact p, Hedges' g)
  - Secondary independent time-block tests (n=15 blocks of 1.5 ns in equilibrated 7.5-15 ns window: Welch t, MWU)
  - Secondary-domain breakdowns (4MX3: CNB-A, B/C-helix hinge, CNB-B, PBC R333 loop;
    4WB5/4WB7: J-domain, N-lobe, Gly-rich P-loop, alphaC-helix, HRD catalytic loop, Activation loop, C-lobe)

STRICTLY 100% CPU-ONLY (NumPy / SciPy / Pandas). Zero GPU usage.
"""
from __future__ import annotations

import itertools
import json
import math
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(r"Z:\Matt\Sim_P15_PRKAR1A_PKA_and_AR_PolyQ_Clinical_Atlas")
MANIFEST_PATH = ROOT / "p15_manifest.json"
RESULTS_DIR = ROOT / "results"
OUT_TABLES = ROOT / "01_COMPLETE_ANALYSIS_AND_FIGURES" / "03_Master_Tables_and_Statistics"
OUT_TABLES.mkdir(parents=True, exist_ok=True)


def unwrap_chainwise(xyz_raw: np.ndarray, box_raw: np.ndarray, chain_ids: np.ndarray) -> np.ndarray:
    out = xyz_raw.astype(np.float64).copy()
    n_frames = out.shape[0]
    unique_ch = list(dict.fromkeys(chain_ids.tolist()))
    for ch in unique_ch:
        idx = np.where(chain_ids == ch)[0]
        if idx.size == 0:
            continue
        for f in range(1, n_frames):
            box_diag = np.diag(box_raw[f])
            d_com = np.mean(out[f, idx], axis=0) - np.mean(out[f - 1, idx], axis=0)
            out[f, idx] -= np.round(d_com / box_diag) * box_diag
    return out


def kabsch_align(P: np.ndarray, Q: np.ndarray, fit_idx: np.ndarray | None = None) -> tuple[float, np.ndarray]:
    """Align full P onto Q using Kabsch fit on fit_idx (or all atoms if None). Returns RMSD on fit_idx (nm) and rotated P."""
    if fit_idx is None:
        P_fit, Q_fit = P, Q
    else:
        P_fit, Q_fit = P[fit_idx], Q[fit_idx]
    p_com = P_fit.mean(axis=0)
    q_com = Q_fit.mean(axis=0)
    Pc = P_fit - p_com
    Qc = Q_fit - q_com
    U, _, Vt = np.linalg.svd(Pc.T @ Qc)
    d = np.linalg.det(Vt.T @ U.T)
    R = Vt.T @ np.diag([1.0, 1.0, 1.0 if d >= 0 else -1.0]) @ U.T
    P_rot_full = (P - p_com) @ R.T
    P_rot_fit = Pc @ R.T
    rmsd_fit = float(np.sqrt(np.mean(np.sum((P_rot_fit - Qc) ** 2, axis=1))))
    return rmsd_fit, P_rot_full


def hedges_g(x: np.ndarray, y: np.ndarray) -> float:
    nx, ny = len(x), len(y)
    if nx < 2 or ny < 2:
        return float("nan")
    vx = float(np.var(x, ddof=1))
    vy = float(np.var(y, ddof=1))
    sp = math.sqrt(((nx - 1) * vx + (ny - 1) * vy) / max(1, nx + ny - 2))
    if sp < 1e-12:
        return 0.0
    d = (float(np.mean(x)) - float(np.mean(y))) / sp
    df = nx + ny - 2
    J = 1.0 - 3.0 / max(1.0, 4.0 * df - 1.0)
    return float(d * J)


def exact_perm_pvalue_2sided(x: np.ndarray, y: np.ndarray) -> float:
    """Exact two-sided permutation test p-value for small n (e.g., n=3 vs n=3 -> 20 combinations)."""
    comb = np.concatenate([x, y])
    nx = len(x)
    obs = abs(float(np.mean(x)) - float(np.mean(y)))
    n_tot = 0
    n_ext = 0
    for idx in itertools.combinations(range(len(comb)), nx):
        n_tot += 1
        mask = np.zeros(len(comb), dtype=bool)
        mask[list(idx)] = True
        diff = abs(float(np.mean(comb[mask])) - float(np.mean(comb[~mask])))
        if diff >= obs - 1e-12:
            n_ext += 1
    return n_ext / max(1, n_tot)


def analyze_single_md_job(job: dict[str, Any]) -> dict[str, Any]:
    jid = job["job_id"]
    params = job["params"]
    jdir = RESULTS_DIR / jid
    res = json.loads((jdir / "result_summary.json").read_text(encoding="utf-8"))
    npz = np.load(jdir / "ca_trajectory.npz")
    ca_nm = npz["ca_nm"]
    box_nm = npz["box_nm"]
    ca_res = npz["ca_res"].astype(int)
    ca_ch = npz["ca_ch"].astype(str)

    xyz_u = unwrap_chainwise(ca_nm, box_nm, ca_ch)
    n_frames = len(xyz_u)
    time_ns = np.arange(n_frames, dtype=float) * 0.1  # 50,000 steps * 2 fs = 0.1 ns/frame -> 0..15.0 ns
    eq_start = max(1, n_frames // 2)  # frame 75 = 7.5 ns -> frames 75..150 (76 frames)

    ref = xyz_u[0]
    rmsd_full_ts = np.zeros(n_frames, dtype=float)
    rg_full_ts = np.zeros(n_frames, dtype=float)
    aligned_all = np.zeros_like(xyz_u)
    for f in range(n_frames):
        r_nm, p_rot = kabsch_align(xyz_u[f], ref)
        rmsd_full_ts[f] = r_nm * 10.0
        aligned_all[f] = p_rot
        c = xyz_u[f] - xyz_u[f].mean(axis=0)
        rg_full_ts[f] = float(np.sqrt(np.mean(np.sum(c**2, axis=1)))) * 10.0

    # Equilibrated RMSF (full-chain alignment, matching runner exactly)
    eq_aligned = aligned_all[eq_start:]
    mean_pos = np.mean(eq_aligned, axis=0)
    rmsf_A = np.sqrt(np.mean(np.sum((eq_aligned - mean_pos) ** 2, axis=2), axis=0)) * 10.0

    # Check exact agreement with runner result_summary.json
    rmsd_eq_mean = float(np.mean(rmsd_full_ts[eq_start:]))
    assert abs(rmsd_eq_mean - float(res["unwrapped_rmsd_eq_A"])) < 0.015, f"RMSD mismatch in {jid}: {rmsd_eq_mean} vs {res['unwrapped_rmsd_eq_A']}"

    # Region 1 & Region 2 from manifest
    r1_lo, r1_hi = params["region1_res"]
    r2_lo, r2_hi = params["region2_res"]
    m1 = (ca_res >= r1_lo) & (ca_res <= r1_hi)
    m2 = (ca_res >= r2_lo) & (ca_res <= r2_hi)
    rmsf_r1 = float(np.mean(rmsf_A[m1]))
    rmsf_r2 = float(np.mean(rmsf_A[m2]))

    # Latch 1 & Latch 2 distance time series
    def pair_ts(pair: list[Any]) -> np.ndarray:
        (c1, r1), (c2, r2) = pair
        i1 = int(np.where((ca_ch == c1) & (ca_res == r1))[0][0])
        i2 = int(np.where((ca_ch == c2) & (ca_res == r2))[0][0])
        return np.linalg.norm(xyz_u[:, i1, :] - xyz_u[:, i2, :], axis=1) * 10.0

    l1_ts = pair_ts(params["latch1_pair"])
    l2_ts = pair_ts(params["latch2_pair"])

    # 5 independent 1.5 ns blocks in equilibrated window (7.5 - 15.0 ns)
    eq_blocks_idx = np.array_split(np.arange(eq_start, n_frames), 5)
    b_rmsd = np.array([float(np.mean(rmsd_full_ts[bi])) for bi in eq_blocks_idx])
    b_rg = np.array([float(np.mean(rg_full_ts[bi])) for bi in eq_blocks_idx])
    b_l1 = np.array([float(np.mean(l1_ts[bi])) for bi in eq_blocks_idx])
    b_l2 = np.array([float(np.mean(l2_ts[bi])) for bi in eq_blocks_idx])
    b_rmsf_r1 = []
    b_rmsf_r2 = []
    for bi in eq_blocks_idx:
        sub = aligned_all[bi]
        mp = np.mean(sub, axis=0)
        rf = np.sqrt(np.mean(np.sum((sub - mp) ** 2, axis=2), axis=0)) * 10.0
        b_rmsf_r1.append(float(np.mean(rf[m1])))
        b_rmsf_r2.append(float(np.mean(rf[m2])))
    b_rmsf_r1_arr = np.array(b_rmsf_r1)
    b_rmsf_r2_arr = np.array(b_rmsf_r2)

    # System-specific structural domain metrics
    extra: dict[str, Any] = {}
    extra_blocks: dict[str, np.ndarray] = {}
    pdb_file = params["pdb_file"]

    if pdb_file == "4MX3.pdb":
        # Domains: CNB-A (113-233), B/C-helix hinge (234-262), CNB-B (263-376), PBC-A (199-212), PBC-B (323-336)
        doms = {
            "rmsf_CNB_A_113_233": (ca_res >= 113) & (ca_res <= 233),
            "rmsf_BC_hinge_234_262": (ca_res >= 234) & (ca_res <= 262),
            "rmsf_CNB_B_263_376": (ca_res >= 263) & (ca_res <= 376),
            "rmsf_PBC_A_199_212": (ca_res >= 199) & (ca_res <= 212),
            "rmsf_PBC_B_323_336": (ca_res >= 323) & (ca_res <= 336),
            "rmsf_R333_site": (ca_res == 333),
            "rmsf_W260_lid": (ca_res == 260),
            "rmsf_all_CA": np.ones(len(ca_res), dtype=bool),
        }
        for k, msk in doms.items():
            extra[k] = round(float(np.mean(rmsf_A[msk])), 4)
            extra_blocks[k] = np.array([
                float(np.mean(np.sqrt(np.mean(np.sum((aligned_all[bi] - np.mean(aligned_all[bi], axis=0)) ** 2, axis=2), axis=0)) * 10.0))
                if k == "rmsf_all_CA"
                else float(np.mean((np.sqrt(np.mean(np.sum((aligned_all[bi] - np.mean(aligned_all[bi], axis=0)) ** 2, axis=2), axis=0)) * 10.0)[msk]))
                for bi in eq_blocks_idx
            ])
        # Inter-domain CNB-A COM to CNB-B COM distance
        m_a = (ca_res >= 113) & (ca_res <= 233)
        m_b = (ca_res >= 263) & (ca_res <= 376)
        d_ab_ts = np.linalg.norm(np.mean(xyz_u[:, m_a, :], axis=1) - np.mean(xyz_u[:, m_b, :], axis=1), axis=1) * 10.0
        extra["dist_CNBA_CNBB_COM_A"] = round(float(np.mean(d_ab_ts[eq_start:])), 3)
        extra["dist_CNBA_CNBB_COM_SD_A"] = round(float(np.std(d_ab_ts[eq_start:], ddof=1)), 3)
        extra_blocks["dist_CNBA_CNBB_COM_A"] = np.array([float(np.mean(d_ab_ts[bi])) for bi in eq_blocks_idx])
        # Also RMSF of R333 loop after aligning on CNB-B core only
        core_b_idx = np.where((ca_res >= 263) & (ca_res <= 376))[0]
        al_b = np.array([kabsch_align(xyz_u[f], ref, core_b_idx)[1] for f in range(eq_start, n_frames)])
        rmsf_b_local = np.sqrt(np.mean(np.sum((al_b - np.mean(al_b, axis=0)) ** 2, axis=2), axis=0)) * 10.0
        extra["rmsf_CNBB_local_PBC_B"] = round(float(np.mean(rmsf_b_local[(ca_res >= 323) & (ca_res <= 336)])), 4)
        extra["rmsf_CNBB_local_all"] = round(float(np.mean(rmsf_b_local[core_b_idx])), 4)

    else:
        # 4WB5 (offset 0, res 13..350) vs 4WB7 (offset +55, shared kinase core res 70..405 <-> 4WB5 15..350)
        off = 0 if pdb_file == "4WB5.pdb" else 55
        core_mask = (ca_res >= 15 + off) & (ca_res <= 350 + off)
        core_idx = np.where(core_mask)[0]

        # Align on conserved kinase core (15..350 in 4WB5 numbering)
        rmsd_core_ts = np.zeros(n_frames, dtype=float)
        al_core = np.zeros_like(xyz_u)
        for f in range(n_frames):
            r_nm, p_rot = kabsch_align(xyz_u[f], ref, core_idx)
            rmsd_core_ts[f] = r_nm * 10.0
            al_core[f] = p_rot
        eq_core = al_core[eq_start:]
        rmsf_core_aligned = np.sqrt(np.mean(np.sum((eq_core - np.mean(eq_core, axis=0)) ** 2, axis=2), axis=0)) * 10.0

        extra["rmsd_kinase_core_eq_A"] = round(float(np.mean(rmsd_core_ts[eq_start:])), 4)
        extra_blocks["rmsd_kinase_core_eq_A"] = np.array([float(np.mean(rmsd_core_ts[bi])) for bi in eq_blocks_idx])

        doms_k = {
            "rmsf_N_lobe_40_120_coreal": (ca_res >= 40 + off) & (ca_res <= 120 + off),
            "rmsf_GlyLoop_48_57_coreal": (ca_res >= 48 + off) & (ca_res <= 57 + off),
            "rmsf_alphaC_84_98_coreal": (ca_res >= 84 + off) & (ca_res <= 98 + off),
            "rmsf_HRD_cat_164_172_coreal": (ca_res >= 164 + off) & (ca_res <= 172 + off),
            "rmsf_ActLoop_185_210_coreal": (ca_res >= 185 + off) & (ca_res <= 210 + off),
            "rmsf_Clobe_125_300_coreal": (ca_res >= 125 + off) & (ca_res <= 300 + off),
            "rmsf_Ctail_301_350_coreal": (ca_res >= 301 + off) & (ca_res <= 350 + off),
            "rmsf_kinase_core_all_coreal": core_mask,
        }
        for k, msk in doms_k.items():
            extra[k] = round(float(np.mean(rmsf_core_aligned[msk])), 4)
            extra_blocks[k] = np.array([
                float(np.mean((np.sqrt(np.mean(np.sum((al_core[bi] - np.mean(al_core[bi], axis=0)) ** 2, axis=2), axis=0)) * 10.0)[msk]))
                for bi in eq_blocks_idx
            ])
        if pdb_file == "4WB7.pdb":
            j_mask = (ca_res >= 1) & (ca_res <= 70)
            extra["rmsf_Jdomain_1_70_coreal"] = round(float(np.mean(rmsf_core_aligned[j_mask])), 4)
            # Distance from J-domain COM to Kinase C-lobe COM
            d_jc_ts = np.linalg.norm(
                np.mean(xyz_u[:, j_mask, :], axis=1) - np.mean(xyz_u[:, (ca_res >= 125 + off) & (ca_res <= 300 + off), :], axis=1),
                axis=1,
            ) * 10.0
            extra["dist_Jdom_Clobe_COM_A"] = round(float(np.mean(d_jc_ts[eq_start:])), 3)
            extra["dist_Jdom_Clobe_COM_SD_A"] = round(float(np.std(d_jc_ts[eq_start:], ddof=1)), 3)
        else:
            extra["rmsf_Jdomain_1_70_coreal"] = np.nan
            extra["dist_Jdom_Clobe_COM_A"] = np.nan
            extra["dist_Jdom_Clobe_COM_SD_A"] = np.nan

        extra["rmsf_core_aligned_vec"] = rmsf_core_aligned
        extra["rmsd_core_ts"] = rmsd_core_ts

    return {
        "job_id": jid,
        "pdb_file": pdb_file,
        "state": (
            "4MX3_PRKAR1A_WT" if "4MX3_PRKAR1A_WT" in jid else
            "4MX3_PRKAR1A_R335C" if "Carney_R335C" in jid else
            "4WB5_PKACa_WT" if "4WB5_PKACa_WT" in jid else
            "4WB7_DNAJB1_PRKACA_FLC"
        ),
        "n_solvated_atoms": res["n_solvated_atoms"],
        "n_ca": int(len(ca_res)),
        "elapsed_min": res["elapsed_min"],
        "worker_id": res.get("worker_id", ""),
        "rmsd_eq_A": round(rmsd_eq_mean, 4),
        "rmsd_eq_SD_A": round(float(np.std(rmsd_full_ts[eq_start:], ddof=1)), 4),
        "rg_eq_A": round(float(np.mean(rg_full_ts[eq_start:])), 4),
        "rg_eq_SD_A": round(float(np.std(rg_full_ts[eq_start:], ddof=1)), 4),
        "rmsf_region1_A": round(rmsf_r1, 4),
        "rmsf_region2_A": round(rmsf_r2, 4),
        "latch1_mean_A": round(float(np.mean(l1_ts[eq_start:])), 4),
        "latch1_SD_A": round(float(np.std(l1_ts[eq_start:], ddof=1)), 4),
        "latch2_mean_A": round(float(np.mean(l2_ts[eq_start:])), 4),
        "latch2_SD_A": round(float(np.std(l2_ts[eq_start:], ddof=1)), 4),
        "ca_res": ca_res,
        "time_ns": time_ns,
        "rmsd_ts": rmsd_full_ts,
        "rg_ts": rg_full_ts,
        "l1_ts": l1_ts,
        "l2_ts": l2_ts,
        "rmsf_A": rmsf_A,
        "blocks": {
            "rmsd_eq_A": b_rmsd,
            "rg_eq_A": b_rg,
            "rmsf_region1_A": b_rmsf_r1_arr,
            "rmsf_region2_A": b_rmsf_r2_arr,
            "latch1_mean_A": b_l1,
            "latch2_mean_A": b_l2,
            **extra_blocks,
        },
        "extra": extra,
    }


def compare_groups(
    label: str,
    metric: str,
    reps_a: list[dict[str, Any]],
    reps_b: list[dict[str, Any]],
    from_extra: bool = False,
) -> dict[str, Any]:
    xa = np.array([r["extra"][metric] if from_extra else r[metric] for r in reps_a], dtype=float)
    xb = np.array([r["extra"][metric] if from_extra else r[metric] for r in reps_b], dtype=float)

    t_stud, p_stud = stats.ttest_ind(xb, xa, equal_var=True)
    t_welch, p_welch = stats.ttest_ind(xb, xa, equal_var=False)
    p_perm = exact_perm_pvalue_2sided(xb, xa)
    g_rep = hedges_g(xb, xa)

    # Pooled block-level test (n=15 vs n=15 blocks of 1.5 ns)
    p_blk_welch = np.nan
    p_blk_mwu = np.nan
    g_blk = np.nan
    if metric in reps_a[0]["blocks"] and metric in reps_b[0]["blocks"]:
        ba = np.concatenate([r["blocks"][metric] for r in reps_a])
        bb = np.concatenate([r["blocks"][metric] for r in reps_b])
        _, p_blk_welch = stats.ttest_ind(bb, ba, equal_var=False)
        _, p_blk_mwu = stats.mannwhitneyu(bb, ba, alternative="two-sided")
        g_blk = hedges_g(bb, ba)

    m_a, sd_a = float(np.mean(xa)), float(np.std(xa, ddof=1))
    m_b, sd_b = float(np.mean(xb)), float(np.std(xb, ddof=1))
    pct = 100.0 * (m_b - m_a) / max(1e-9, abs(m_a))
    return {
        "system_comparison": label,
        "metric": metric,
        "n_WT": len(xa),
        "n_Mut": len(xb),
        "WT_mean": round(m_a, 4),
        "WT_SD": round(sd_a, 4),
        "WT_SEM": round(sd_a / math.sqrt(len(xa)), 4),
        "Mut_mean": round(m_b, 4),
        "Mut_SD": round(sd_b, 4),
        "Mut_SEM": round(sd_b / math.sqrt(len(xb)), 4),
        "delta_Mut_minus_WT": round(m_b - m_a, 4),
        "pct_change": round(pct, 2),
        "ratio_Mut_over_WT": round(m_b / max(1e-9, m_a), 3),
        "t_rep_student": round(float(t_stud), 3),
        "p_rep_student": float(f"{p_stud:.4g}"),
        "t_rep_welch": round(float(t_welch), 3),
        "p_rep_welch": float(f"{p_welch:.4g}"),
        "p_rep_exact_perm": round(float(p_perm), 4),
        "hedges_g_rep": round(float(g_rep), 3),
        "p_block_welch_n15": float(f"{p_blk_welch:.3e}") if np.isfinite(p_blk_welch) else np.nan,
        "p_block_mwu_n15": float(f"{p_blk_mwu:.3e}") if np.isfinite(p_blk_mwu) else np.nan,
        "hedges_g_block": round(float(g_blk), 3) if np.isfinite(g_blk) else np.nan,
    }


def main() -> None:
    manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    md_jobs = [j for j in manifest["jobs"] if j["engine"] == "p15_explicit_allatom_md"]
    print("=" * 84)
    print(f"SIM_P15 CPU-ONLY EXPLICIT-WATER ALL-ATOM MD ANALYSIS ({len(md_jobs)} x 15 ns = {len(md_jobs)*15} ns)")
    print("=" * 84)

    analyzed = [analyze_single_md_job(j) for j in md_jobs]
    by_state: dict[str, list[dict[str, Any]]] = {}
    for r in analyzed:
        by_state.setdefault(r["state"], []).append(r)

    # Sort replicates cleanly by job_id
    for k in by_state:
        by_state[k].sort(key=lambda d: d["job_id"])

    # Table 6: All 12 replicates
    rep_rows = []
    for st_name in ["4MX3_PRKAR1A_WT", "4MX3_PRKAR1A_R335C", "4WB5_PKACa_WT", "4WB7_DNAJB1_PRKACA_FLC"]:
        for r in by_state[st_name]:
            row = {
                "job_id": r["job_id"],
                "state": st_name,
                "pdb_file": r["pdb_file"],
                "n_solvated_atoms": r["n_solvated_atoms"],
                "n_ca": r["n_ca"],
                "elapsed_min": r["elapsed_min"],
                "worker_id": r["worker_id"],
                "rmsd_eq_A": r["rmsd_eq_A"],
                "rmsd_eq_SD_A": r["rmsd_eq_SD_A"],
                "rg_eq_A": r["rg_eq_A"],
                "rmsf_region1_A": r["rmsf_region1_A"],
                "rmsf_region2_A": r["rmsf_region2_A"],
                "latch1_mean_A": r["latch1_mean_A"],
                "latch1_SD_A": r["latch1_SD_A"],
                "latch2_mean_A": r["latch2_mean_A"],
                "latch2_SD_A": r["latch2_SD_A"],
            }
            for ek, ev in r["extra"].items():
                if not isinstance(ev, np.ndarray):
                    row[ek] = ev
            rep_rows.append(row)
    df_reps = pd.DataFrame(rep_rows)
    df_reps.to_csv(OUT_TABLES / "Table6_P15B_ExplicitWater_MD_AllReplicates.csv", index=False)

    # Table 7: Replicate-level (n=3 vs n=3) & Block-level (n=15 vs n=15) Statistical Summary
    stat_rows = []
    # 4MX3 WT vs Carney R335C
    wt_4mx3 = by_state["4MX3_PRKAR1A_WT"]
    mut_4mx3 = by_state["4MX3_PRKAR1A_R335C"]
    for m, is_ex in [
        ("rmsd_eq_A", False),
        ("rg_eq_A", False),
        ("rmsf_region1_A", False),
        ("rmsf_region2_A", False),
        ("latch1_mean_A", False),
        ("latch2_mean_A", False),
        ("rmsf_all_CA", True),
        ("rmsf_CNB_A_113_233", True),
        ("rmsf_BC_hinge_234_262", True),
        ("rmsf_CNB_B_263_376", True),
        ("rmsf_PBC_A_199_212", True),
        ("rmsf_PBC_B_323_336", True),
        ("rmsf_R333_site", True),
        ("rmsf_W260_lid", True),
        ("rmsf_CNBB_local_PBC_B", True),
        ("rmsf_CNBB_local_all", True),
        ("dist_CNBA_CNBB_COM_A", True),
    ]:
        stat_rows.append(compare_groups("4MX3 PRKAR1A: R335C vs WT", m, wt_4mx3, mut_4mx3, from_extra=is_ex))

    # 4WB5 WT vs 4WB7 FLC
    wt_4wb5 = by_state["4WB5_PKACa_WT"]
    flc_4wb7 = by_state["4WB7_DNAJB1_PRKACA_FLC"]
    for m, is_ex in [
        ("rmsd_eq_A", False),
        ("rg_eq_A", False),
        ("rmsf_region1_A", False),
        ("rmsf_region2_A", False),
        ("latch1_mean_A", False),
        ("latch2_mean_A", False),
        ("rmsd_kinase_core_eq_A", True),
        ("rmsf_kinase_core_all_coreal", True),
        ("rmsf_N_lobe_40_120_coreal", True),
        ("rmsf_GlyLoop_48_57_coreal", True),
        ("rmsf_alphaC_84_98_coreal", True),
        ("rmsf_HRD_cat_164_172_coreal", True),
        ("rmsf_ActLoop_185_210_coreal", True),
        ("rmsf_Clobe_125_300_coreal", True),
        ("rmsf_Ctail_301_350_coreal", True),
    ]:
        stat_rows.append(compare_groups("4WB7 FLC vs 4WB5 PKA-Ca WT", m, wt_4wb5, flc_4wb7, from_extra=is_ex))

    df_stats = pd.DataFrame(stat_rows)
    df_stats.to_csv(OUT_TABLES / "Table7_P15B_ExplicitWater_MD_Statistical_Summary.csv", index=False)

    # Table S3: Per-residue RMSF for 4MX3 WT vs R335C
    res_4mx3 = wt_4mx3[0]["ca_res"]
    wt_rmsf_mat = np.array([r["rmsf_A"] for r in wt_4mx3])
    mut_rmsf_mat = np.array([r["rmsf_A"] for r in mut_4mx3])
    t_res, p_res = stats.ttest_ind(mut_rmsf_mat, wt_rmsf_mat, axis=0, equal_var=True)
    df_s3 = pd.DataFrame({
        "res_4MX3": res_4mx3,
        "res_UniProt_P10644": res_4mx3 + 2,
        "WT_RMSF_mean_A": np.round(np.mean(wt_rmsf_mat, axis=0), 4),
        "WT_RMSF_SEM_A": np.round(np.std(wt_rmsf_mat, axis=0, ddof=1) / math.sqrt(3), 4),
        "R335C_RMSF_mean_A": np.round(np.mean(mut_rmsf_mat, axis=0), 4),
        "R335C_RMSF_SEM_A": np.round(np.std(mut_rmsf_mat, axis=0, ddof=1) / math.sqrt(3), 4),
        "dRMSF_R335C_minus_WT_A": np.round(np.mean(mut_rmsf_mat, axis=0) - np.mean(wt_rmsf_mat, axis=0), 4),
        "p_rep_student": np.round(p_res, 5),
    })
    df_s3.to_csv(OUT_TABLES / "TableS3_4MX3_PerResidue_RMSF_WT_vs_R335C.csv", index=False)

    # Table S4: Per-residue RMSF for 4WB5 WT vs 4WB7 FLC (both full-chain and shared kinase-core aligned!)
    res_5 = wt_4wb5[0]["ca_res"]
    res_7 = flc_4wb7[0]["ca_res"]
    wt5_full = np.array([r["rmsf_A"] for r in wt_4wb5])
    flc7_full = np.array([r["rmsf_A"] for r in flc_4wb7])
    wt5_core = np.array([r["extra"]["rmsf_core_aligned_vec"] for r in wt_4wb5])
    flc7_core = np.array([r["extra"]["rmsf_core_aligned_vec"] for r in flc_4wb7])

    # Shared kinase core: 4WB5 res 15..350 <-> 4WB7 res 70..405
    m5_sh = (res_5 >= 15) & (res_5 <= 350)
    m7_sh = (res_7 >= 70) & (res_7 <= 405)
    assert np.sum(m5_sh) == np.sum(m7_sh) == 336, f"Shared core count mismatch: {np.sum(m5_sh)} vs {np.sum(m7_sh)}"
    _, p_sh = stats.ttest_ind(flc7_core[:, m7_sh], wt5_core[:, m5_sh], axis=0, equal_var=True)
    df_s4 = pd.DataFrame({
        "res_4WB5_WT": res_5[m5_sh],
        "res_4WB7_FLC": res_7[m7_sh],
        "WT_RMSF_coreal_mean_A": np.round(np.mean(wt5_core[:, m5_sh], axis=0), 4),
        "WT_RMSF_coreal_SEM_A": np.round(np.std(wt5_core[:, m5_sh], axis=0, ddof=1) / math.sqrt(3), 4),
        "FLC_RMSF_coreal_mean_A": np.round(np.mean(flc7_core[:, m7_sh], axis=0), 4),
        "FLC_RMSF_coreal_SEM_A": np.round(np.std(flc7_core[:, m7_sh], axis=0, ddof=1) / math.sqrt(3), 4),
        "dRMSF_FLC_minus_WT_A": np.round(np.mean(flc7_core[:, m7_sh], axis=0) - np.mean(wt5_core[:, m5_sh], axis=0), 4),
        "p_rep_student": np.round(p_sh, 5),
    })
    df_s4.to_csv(OUT_TABLES / "TableS4_4WB5_vs_4WB7_SharedKinaseCore_RMSF.csv", index=False)

    # Also save full 4WB7 (1..405) J-domain + kinase RMSF
    df_s4b = pd.DataFrame({
        "res_4WB7": res_7,
        "domain": np.where(res_7 <= 69, "DNAJB1_J_domain", "PRKACA_kinase_core"),
        "FLC_RMSF_fullal_mean_A": np.round(np.mean(flc7_full, axis=0), 4),
        "FLC_RMSF_fullal_SEM_A": np.round(np.std(flc7_full, axis=0, ddof=1) / math.sqrt(3), 4),
        "FLC_RMSF_coreal_mean_A": np.round(np.mean(flc7_core, axis=0), 4),
        "FLC_RMSF_coreal_SEM_A": np.round(np.std(flc7_core, axis=0, ddof=1) / math.sqrt(3), 4),
    })
    df_s4b.to_csv(OUT_TABLES / "TableS4B_4WB7_FullChain_Jdomain_RMSF.csv", index=False)

    # Save time-series & RMSF JSON cache for figures
    md_cache = {}
    for st_name, reps in by_state.items():
        md_cache[st_name] = {
            "time_ns": reps[0]["time_ns"].tolist(),
            "ca_res": reps[0]["ca_res"].tolist(),
            "reps": [
                {
                    "job_id": r["job_id"],
                    "rmsd_ts": np.round(r["rmsd_ts"], 4).tolist(),
                    "rg_ts": np.round(r["rg_ts"], 4).tolist(),
                    "l1_ts": np.round(r["l1_ts"], 4).tolist(),
                    "l2_ts": np.round(r["l2_ts"], 4).tolist(),
                    "rmsf_A": np.round(r["rmsf_A"], 4).tolist(),
                    "rmsf_coreal_A": np.round(r["extra"]["rmsf_core_aligned_vec"], 4).tolist() if "rmsf_core_aligned_vec" in r["extra"] else None,
                    "rmsd_core_ts": np.round(r["extra"]["rmsd_core_ts"], 4).tolist() if "rmsd_core_ts" in r["extra"] else None,
                }
                for r in reps
            ],
        }
    (OUT_TABLES / "_md_trajectories_cache.json").write_text(json.dumps(md_cache), encoding="utf-8")

    print("\n--- TABLE 7: STATISTICAL SUMMARY (n=3 vs n=3 REPLICATE TESTS + n=15 BLOCK TESTS) ---")
    cols_p = ["system_comparison", "metric", "WT_mean", "WT_SD", "Mut_mean", "Mut_SD", "pct_change", "p_rep_student", "p_rep_welch", "hedges_g_rep", "p_block_welch_n15"]
    print(df_stats[cols_p].to_string(index=False))

    print("\n--- TOP 10 MOST DESTABILIZED RESIDUES IN 4MX3 R335C ---")
    print(df_s3.sort_values("dRMSF_R335C_minus_WT_A", ascending=False).head(10).to_string(index=False))


if __name__ == "__main__":
    main()
