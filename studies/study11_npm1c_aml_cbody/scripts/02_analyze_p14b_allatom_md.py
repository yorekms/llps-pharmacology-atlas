#!/usr/bin/env python3
"""
Sim_P14 Complete CPU-ONLY Structural & Statistical Dynamics Analysis:
Suite P14B (12 x 15 ns Explicit-Water Amber14/TIP3P-FB/150 mM KCl MD):
  - System 1: 2VXD NPM1 C-terminal 3-Helix Bundle (WT n=3 vs W288C/W290A n=3)
  - System 2: 4GQ6 Menin-MLL1 Complex (WT n=2 vs M327I n=2 vs G331R n=2)

STRICTLY CPU-ONLY (NumPy, SciPy, Pandas). Zero GPU / OpenMM calls.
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

CAMPAIGN_ROOT = Path(r"Z:\Matt\Sim_P14_NPM1c_AML_CBody_and_Oncology_DrugSponge")
RESULTS_DIR = CAMPAIGN_ROOT / "results"
MANIFEST_PATH = CAMPAIGN_ROOT / "p14_manifest.json"
OUT_ROOT = CAMPAIGN_ROOT / "01_COMPLETE_ANALYSIS_AND_FIGURES"
OUT_TABLES = OUT_ROOT / "03_Master_Tables_and_Statistics"
OUT_CACHE = OUT_TABLES / "cache"
OUT_TABLES.mkdir(parents=True, exist_ok=True)
OUT_CACHE.mkdir(parents=True, exist_ok=True)


def unwrap_chainwise_against_ref(xyz_raw: np.ndarray, box_raw: np.ndarray, chain_ids: np.ndarray) -> np.ndarray:
    """Identical PBC-safe chain-aware unwrapping used in run_p14_npm1c_campaign.py."""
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
            shift = np.round(d_com / box_diag) * box_diag
            out[f, idx] -= shift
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


def kabsch_align(P: np.ndarray, Q: np.ndarray, fit_mask: np.ndarray | None = None) -> tuple[float, np.ndarray]:
    """Align P onto Q using optional fit_mask; returns RMSD over fit_mask and rotated full P (centered at Q_fit_mean)."""
    if fit_mask is None:
        fit_mask = np.ones(P.shape[0], dtype=bool)
    p_mean = P[fit_mask].mean(axis=0)
    q_mean = Q[fit_mask].mean(axis=0)
    Pc = P[fit_mask] - p_mean
    Qc = Q[fit_mask] - q_mean
    H = Pc.T @ Qc
    U, _, Vt = np.linalg.svd(H)
    d = np.linalg.det(Vt.T @ U.T)
    R = Vt.T @ np.diag([1.0, 1.0, 1.0 if d >= 0 else -1.0]) @ U.T
    P_rot_full = (P - p_mean) @ R.T
    Q_shift_full = Q - q_mean
    rmsd = float(np.sqrt(np.mean(np.sum((P_rot_full[fit_mask] - Q_shift_full[fit_mask]) ** 2, axis=1))))
    return rmsd, P_rot_full


def radius_of_gyration(coords_A: np.ndarray) -> float:
    c = coords_A - coords_A.mean(axis=0)
    return float(np.sqrt(np.mean(np.sum(c**2, axis=1))))


def helix_axis(coords: np.ndarray) -> np.ndarray:
    """Principal axis oriented from N-term to C-term of helix CA atoms."""
    c = coords - coords.mean(axis=0)
    _, _, Vt = np.linalg.svd(c)
    v = Vt[0]
    if np.dot(v, coords[-1] - coords[0]) < 0:
        v = -v
    return v / np.linalg.norm(v)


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
    return float(d * j)


def exact_perm_p(a: np.ndarray, b: np.ndarray) -> float:
    pooled = np.concatenate([a, b])
    na = len(a)
    obs = abs(float(np.mean(a)) - float(np.mean(b)))
    n_tot = len(pooled)
    count = 0
    extreme = 0
    for idxs in itertools.combinations(range(n_tot), na):
        count += 1
        mask = np.zeros(n_tot, dtype=bool)
        mask[list(idxs)] = True
        diff = abs(float(np.mean(pooled[mask])) - float(np.mean(pooled[~mask])))
        if diff >= obs - 1e-12:
            extreme += 1
    return extreme / max(1, count)


def analyze_allatom_suite() -> None:
    manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    md_jobs = [j for j in manifest["jobs"] if "allatom" in j["engine"]]
    print(f"[P14B MD] Analyzing {len(md_jobs)} explicit-water 15 ns trajectories on CPU...")

    job_rows = []
    cache_2vxd: dict[str, Any] = {"jobs": {}}
    cache_4gq6: dict[str, Any] = {"jobs": {}}

    for j in md_jobs:
        jid = j["job_id"]
        params = j["params"]
        pdb_file = params["pdb_file"]
        jdir = RESULTS_DIR / jid
        res = json.loads((jdir / "result_summary.json").read_text(encoding="utf-8"))
        npz = np.load(jdir / "ca_trajectory.npz", allow_pickle=True)
        ca_nm = npz["ca_nm"]
        box_nm = npz["box_nm"]
        ca_res = npz["ca_res"].astype(int)
        ca_ch = npz["ca_ch"].astype(str)

        xyz_u = unwrap_chainwise_against_ref(ca_nm, box_nm, ca_ch)  # (151, N, 3) nm
        xyz_A = xyz_u * 10.0  # Angstroms
        n_frames = xyz_A.shape[0]
        time_ns = np.linspace(0.0, 15.0, n_frames)
        eq_start = max(1, n_frames // 2)  # frame 75..150 (7.5-15.0 ns)

        ref = xyz_A[0]
        all_rmsd = []
        aligned_all = []
        for f in range(n_frames):
            r_a, p_rot = kabsch_align(xyz_A[f], ref)
            all_rmsd.append(r_a)
            aligned_all.append(p_rot)
        all_rmsd = np.asarray(all_rmsd)
        aligned_all = np.asarray(aligned_all)  # (151, N, 3)

        eq_aligned = aligned_all[eq_start:]
        mean_eq = eq_aligned.mean(axis=0)
        rmsf_A = np.sqrt(np.mean(np.sum((eq_aligned - mean_eq) ** 2, axis=2), axis=0))

        # Helper to get residue index
        def ridx(ch: str, rnum: int) -> int:
            m = np.where((ca_ch == ch) & (ca_res == rnum))[0]
            return int(m[0]) if m.size > 0 else -1

        def pair_series(pair: list[Any]) -> np.ndarray:
            (c1, r1), (c2, r2) = pair
            i1, i2 = ridx(c1, int(r1)), ridx(c2, int(r2))
            return np.linalg.norm(xyz_A[:, i1, :] - xyz_A[:, i2, :], axis=1)

        l1_t = pair_series(params["latch1_pair"])
        l2_t = pair_series(params["latch2_pair"])
        l1_eq = l1_t[eq_start:]
        l2_eq = l2_t[eq_start:]

        # 5 equilibrium blocks for time-series SEM
        l1_b = [float(np.mean(b)) for b in np.array_split(l1_eq, 5)]
        l2_b = [float(np.mean(b)) for b in np.array_split(l2_eq, 5)]

        if pdb_file == "2VXD.pdb":
            cond = "W288C_W290A" if params.get("mutations") else "WT"
            # Helices: H1 (2-17), H2 (24-37), H3 (40-54)
            m_h1 = (ca_res >= 2) & (ca_res <= 17)
            m_l1 = (ca_res >= 18) & (ca_res <= 23)
            m_h2 = (ca_res >= 24) & (ca_res <= 37)
            m_h3 = (ca_res >= 40) & (ca_res <= 54)
            # Hydrophobic core pocket around W288 (48) & W290 (50)
            core_res = [8, 11, 12, 15, 22, 24, 28, 29, 32, 36, 44, 47, 48, 50]
            m_core = np.isin(ca_res, core_res)

            rg_t = np.asarray([radius_of_gyration(xyz_A[f]) for f in range(n_frames)])
            rg_core_t = np.asarray([radius_of_gyration(xyz_A[f, m_core]) for f in range(n_frames)])

            # Inter-helix COM distances & crossing angles
            d_h1h2 = np.linalg.norm(xyz_A[:, m_h1].mean(axis=1) - xyz_A[:, m_h2].mean(axis=1), axis=1)
            d_h1h3 = np.linalg.norm(xyz_A[:, m_h1].mean(axis=1) - xyz_A[:, m_h3].mean(axis=1), axis=1)
            d_h2h3 = np.linalg.norm(xyz_A[:, m_h2].mean(axis=1) - xyz_A[:, m_h3].mean(axis=1), axis=1)
            ang_h1h3 = []
            ang_h2h3 = []
            for f in range(n_frames):
                v1 = helix_axis(xyz_A[f, m_h1])
                v2 = helix_axis(xyz_A[f, m_h2])
                v3 = helix_axis(xyz_A[f, m_h3])
                ang_h1h3.append(math.degrees(math.acos(np.clip(np.dot(v1, v3), -1.0, 1.0))))
                ang_h2h3.append(math.degrees(math.acos(np.clip(np.dot(v2, v3), -1.0, 1.0))))
            ang_h1h3 = np.asarray(ang_h1h3)
            ang_h2h3 = np.asarray(ang_h2h3)

            # Native contact fraction Q(t) (|i-j| >= 4, d0 <= 8.0 A)
            d0_mat = np.linalg.norm(ref[:, None, :] - ref[None, :, :], axis=2)
            idx_i, idx_j = np.where((d0_mat <= 8.0) & (np.abs(ca_res[:, None] - ca_res[None, :]) >= 4) & (ca_res[:, None] < ca_res[None, :]))
            # H3 native contacts specifically (res j >= 40)
            h3_mask = ca_res[idx_j] >= 40
            q_all_t = []
            q_h3_t = []
            for f in range(n_frames):
                df_ij = np.linalg.norm(xyz_A[f, idx_i] - xyz_A[f, idx_j], axis=1)
                q_all_t.append(float(np.mean(df_ij <= 9.0)))
                q_h3_t.append(float(np.mean(df_ij[h3_mask] <= 9.0)))
            q_all_t = np.asarray(q_all_t)
            q_h3_t = np.asarray(q_h3_t)

            # Secondary structure proxy: local i->i+4 helical distance along H3 (res 40..50)
            h3_i4 = []
            for f in range(n_frames):
                ds = []
                for r0 in range(40, 51):
                    i1, i2 = ridx("A", r0), ridx("A", r0 + 4)
                    if i1 >= 0 and i2 >= 0:
                        ds.append(float(np.linalg.norm(xyz_A[f, i1] - xyz_A[f, i2])))
                h3_i4.append(float(np.mean(ds)))
            h3_i4 = np.asarray(h3_i4)

            job_rows.append({
                "job_id": jid,
                "system": "2VXD_NPM1_3HB",
                "condition": cond,
                "n_solvated_atoms": res["n_solvated_atoms"],
                "elapsed_min": res["elapsed_min"],
                "rmsd_eq_A": round(float(np.mean(all_rmsd[eq_start:])), 3),
                "rmsd_eq_SD": round(float(np.std(all_rmsd[eq_start:], ddof=1)), 3),
                "rg_eq_A": round(float(np.mean(rg_t[eq_start:])), 3),
                "rg_core_eq_A": round(float(np.mean(rg_core_t[eq_start:])), 3),
                "rmsf_region1_A": round(float(np.mean(rmsf_A)), 3),
                "rmsf_region2_H3_A": round(float(np.mean(rmsf_A[(ca_res >= 38) & (ca_res <= 54)])), 3),
                "rmsf_H1_A": round(float(np.mean(rmsf_A[m_h1])), 3),
                "rmsf_H2_A": round(float(np.mean(rmsf_A[m_h2])), 3),
                "rmsf_H3_A": round(float(np.mean(rmsf_A[m_h3])), 3),
                "rmsf_Loop1_A": round(float(np.mean(rmsf_A[m_l1])), 3),
                "latch1_eq_A": round(float(np.mean(l1_eq)), 3),
                "latch1_block_SEM": round(float(np.std(l1_b, ddof=1) / math.sqrt(5)), 3),
                "latch2_eq_A": round(float(np.mean(l2_eq)), 3),
                "latch2_block_SEM": round(float(np.std(l2_b, ddof=1) / math.sqrt(5)), 3),
                "d_H1_H2_eq_A": round(float(np.mean(d_h1h2[eq_start:])), 3),
                "d_H1_H3_eq_A": round(float(np.mean(d_h1h3[eq_start:])), 3),
                "d_H2_H3_eq_A": round(float(np.mean(d_h2h3[eq_start:])), 3),
                "ang_H1_H3_deg": round(float(np.mean(ang_h1h3[eq_start:])), 2),
                "ang_H2_H3_deg": round(float(np.mean(ang_h2h3[eq_start:])), 2),
                "Q_native_all": round(float(np.mean(q_all_t[eq_start:])), 4),
                "Q_native_H3": round(float(np.mean(q_h3_t[eq_start:])), 4),
                "H3_helical_i4_A": round(float(np.mean(h3_i4[eq_start:])), 3),
                "mll1_peptide_rmsd_A": None,
                "interface_contacts_8A": None,
                "interface_contacts_10A": None,
                "pocket_width_322_326_A": None,
            })

            cache_2vxd["jobs"][jid] = {
                "condition": cond,
                "time_ns": time_ns.tolist(),
                "ca_res": ca_res.tolist(),
                "rmsd_t": all_rmsd.tolist(),
                "rg_t": rg_t.tolist(),
                "rg_core_t": rg_core_t.tolist(),
                "l1_t": l1_t.tolist(),
                "l2_t": l2_t.tolist(),
                "d_h1h3_t": d_h1h3.tolist(),
                "d_h2h3_t": d_h2h3.tolist(),
                "q_h3_t": q_h3_t.tolist(),
                "rmsf_A": rmsf_A.tolist(),
                "l1_blocks": l1_b,
                "l2_blocks": l2_b,
            }

        else:  # 4GQ6 Menin-MLL1
            if "M327I" in jid:
                cond = "M327I"
            elif "G331R" in jid:
                cond = "G331R"
            else:
                cond = "WT"

            m_A = ca_ch == "A"
            m_B = ca_ch == "B"
            m_r1 = m_A & (ca_res >= 315) & (ca_res <= 345)  # Revumenib pocket loop/helix
            m_r2 = m_A & (ca_res >= 275) & (ca_res <= 345)  # Extended MLL1/Revumenib binding cleft

            # Align on Menin (Chain A) to measure MLL1 peptide (Chain B) displacement directly
            menin_rmsd = []
            mll1_rmsd = []
            aligned_on_A = []
            ref_A_mean = ref[m_A].mean(axis=0)
            ref_shift = ref - ref_A_mean
            for f in range(n_frames):
                rA, p_rot = kabsch_align(xyz_A[f], ref, fit_mask=m_A)
                menin_rmsd.append(rA)
                rB = float(np.sqrt(np.mean(np.sum((p_rot[m_B] - ref_shift[m_B]) ** 2, axis=1))))
                mll1_rmsd.append(rB)
                aligned_on_A.append(p_rot)
            menin_rmsd = np.asarray(menin_rmsd)
            mll1_rmsd = np.asarray(mll1_rmsd)
            aligned_on_A = np.asarray(aligned_on_A)
            eq_A = aligned_on_A[eq_start:]
            rmsf_on_A = np.sqrt(np.mean(np.sum((eq_A - eq_A.mean(axis=0)) ** 2, axis=2), axis=0))

            # Menin-MLL1 CA-CA interface contacts
            idxA = np.where(m_A)[0]
            idxB = np.where(m_B)[0]
            c8_t, c10_t = [], []
            for f in range(n_frames):
                dmat = np.linalg.norm(xyz_A[f, idxA][:, None, :] - xyz_A[f, idxB][None, :, :], axis=2)
                c8_t.append(int(np.sum(dmat <= 8.0)))
                c10_t.append(int(np.sum(dmat <= 10.0)))
            c8_t = np.asarray(c8_t, dtype=float)
            c10_t = np.asarray(c10_t, dtype=float)

            # Intra-pocket geometry around M322(M327) and G326(G331)
            i322, i326 = ridx("A", 322), ridx("A", 326)
            d_322_326_t = np.linalg.norm(xyz_A[:, i322, :] - xyz_A[:, i326, :], axis=1)

            # Pocket RMSF blocks (5 equilibrium blocks)
            eq_blocks = np.array_split(eq_aligned, 5)
            b_rmsf_r1 = []
            for blk in eq_blocks:
                m_blk = blk.mean(axis=0)
                rf_blk = np.sqrt(np.mean(np.sum((blk - m_blk) ** 2, axis=2), axis=0))
                b_rmsf_r1.append(float(np.mean(rf_blk[m_r1])))

            job_rows.append({
                "job_id": jid,
                "system": "4GQ6_Menin_MLL1",
                "condition": cond,
                "n_solvated_atoms": res["n_solvated_atoms"],
                "elapsed_min": res["elapsed_min"],
                "rmsd_eq_A": round(float(np.mean(all_rmsd[eq_start:])), 3),
                "rmsd_eq_SD": round(float(np.std(all_rmsd[eq_start:], ddof=1)), 3),
                "rg_eq_A": round(float(np.mean([radius_of_gyration(xyz_A[f]) for f in range(eq_start, n_frames)])), 3),
                "rg_core_eq_A": None,
                "rmsf_region1_A": round(float(np.mean(rmsf_A[m_r1])), 3),
                "rmsf_region2_H3_A": round(float(np.mean(rmsf_A[m_r2])), 3),
                "rmsf_H1_A": None,
                "rmsf_H2_A": None,
                "rmsf_H3_A": None,
                "rmsf_Loop1_A": round(float(np.mean(rmsf_on_A[m_B])), 3),  # MLL1 peptide RMSF
                "latch1_eq_A": round(float(np.mean(l1_eq)), 3),
                "latch1_block_SEM": round(float(np.std(l1_b, ddof=1) / math.sqrt(5)), 3),
                "latch2_eq_A": round(float(np.mean(l2_eq)), 3),
                "latch2_block_SEM": round(float(np.std(l2_b, ddof=1) / math.sqrt(5)), 3),
                "d_H1_H2_eq_A": None,
                "d_H1_H3_eq_A": None,
                "d_H2_H3_eq_A": None,
                "ang_H1_H3_deg": None,
                "ang_H2_H3_deg": None,
                "Q_native_all": None,
                "Q_native_H3": None,
                "H3_helical_i4_A": None,
                "mll1_peptide_rmsd_A": round(float(np.mean(mll1_rmsd[eq_start:])), 3),
                "interface_contacts_8A": round(float(np.mean(c8_t[eq_start:])), 2),
                "interface_contacts_10A": round(float(np.mean(c10_t[eq_start:])), 2),
                "pocket_width_322_326_A": round(float(np.mean(d_322_326_t[eq_start:])), 3),
            })

            cache_4gq6["jobs"][jid] = {
                "condition": cond,
                "time_ns": time_ns.tolist(),
                "ca_res": ca_res.tolist(),
                "ca_ch": ca_ch.tolist(),
                "rmsd_t": all_rmsd.tolist(),
                "menin_rmsd_t": menin_rmsd.tolist(),
                "mll1_rmsd_t": mll1_rmsd.tolist(),
                "l1_t": l1_t.tolist(),
                "l2_t": l2_t.tolist(),
                "c8_t": c8_t.tolist(),
                "c10_t": c10_t.tolist(),
                "d_322_326_t": d_322_326_t.tolist(),
                "rmsf_A": rmsf_A.tolist(),
                "rmsf_on_A": rmsf_on_A.tolist(),
                "l1_blocks": l1_b,
                "l2_blocks": l2_b,
                "rmsf_r1_blocks": b_rmsf_r1,
            }

    df_md = pd.DataFrame(job_rows)
    df_md.to_csv(OUT_TABLES / "Table6_P14B_ExplicitWater_MD_AllReplicates.csv", index=False)

    # Statistical comparisons (replicate-level AND pooled block-level)
    stat_rows = []

    def add_md_contrast(system: str, metric_col: str, cond_a: str, cond_b: str, block_key: str | None = None, cache_dict: dict | None = None):
        sub = df_md[df_md["system"] == system]
        va = sub[sub["condition"] == cond_a][metric_col].dropna().to_numpy(dtype=float)
        vb = sub[sub["condition"] == cond_b][metric_col].dropna().to_numpy(dtype=float)
        t_rep, p_rep_welch = stats.ttest_ind(va, vb, equal_var=False)
        _, p_rep_stud = stats.ttest_ind(va, vb, equal_var=True)
        p_perm = exact_perm_p(va, vb)
        g_rep = hedges_g(va, vb)

        p_blk = None
        if block_key and cache_dict:
            ba = np.concatenate([v[block_key] for v in cache_dict["jobs"].values() if v["condition"] == cond_a])
            bb = np.concatenate([v[block_key] for v in cache_dict["jobs"].values() if v["condition"] == cond_b])
            _, p_blk = stats.ttest_ind(ba, bb, equal_var=False)
            p_blk = float(p_blk)

        stat_rows.append({
            "system": system,
            "comparison": f"{cond_a} vs {cond_b}",
            "metric": metric_col,
            "n_A": len(va),
            "n_B": len(vb),
            "mean_A": round(float(np.mean(va)), 3),
            "SD_A": round(float(np.std(va, ddof=1)), 3),
            "mean_B": round(float(np.mean(vb)), 3),
            "SD_B": round(float(np.std(vb, ddof=1)), 3),
            "diff_A_minus_B": round(float(np.mean(va) - np.mean(vb)), 3),
            "welch_t_rep": round(float(t_rep), 3) if math.isfinite(t_rep) else None,
            "welch_p_rep": round(float(p_rep_welch), 5) if math.isfinite(p_rep_welch) else None,
            "student_p_rep": round(float(p_rep_stud), 5) if math.isfinite(p_rep_stud) else None,
            "exact_perm_p_rep": round(float(p_perm), 4),
            "hedges_g_rep": round(float(g_rep), 3) if math.isfinite(g_rep) else None,
            "pooled_block_welch_p": p_blk,
        })

    # 2VXD contrasts (n=3 vs n=3)
    for col, bkey in [
        ("latch2_eq_A", "l2_blocks"),
        ("latch1_eq_A", "l1_blocks"),
        ("rmsf_region2_H3_A", None),
        ("rmsf_region1_A", None),
        ("rg_eq_A", None),
        ("rg_core_eq_A", None),
        ("d_H1_H3_eq_A", None),
        ("d_H2_H3_eq_A", None),
        ("Q_native_H3", None),
        ("H3_helical_i4_A", None),
        ("rmsd_eq_A", None),
    ]:
        add_md_contrast("2VXD_NPM1_3HB", col, "W288C_W290A", "WT", bkey, cache_2vxd)

    # 4GQ6 contrasts (n=2 vs n=2)
    for mut in ("M327I", "G331R"):
        for col, bkey in [
            ("latch2_eq_A", "l2_blocks"),
            ("latch1_eq_A", "l1_blocks"),
            ("rmsf_region1_A", "rmsf_r1_blocks"),
            ("rmsf_region2_H3_A", None),
            ("mll1_peptide_rmsd_A", None),
            ("interface_contacts_8A", None),
            ("interface_contacts_10A", None),
            ("pocket_width_322_326_A", None),
            ("rmsd_eq_A", None),
        ]:
            add_md_contrast("4GQ6_Menin_MLL1", col, mut, "WT", bkey, cache_4gq6)
    add_md_contrast("4GQ6_Menin_MLL1", "latch2_eq_A", "M327I", "G331R", "l2_blocks", cache_4gq6)
    add_md_contrast("4GQ6_Menin_MLL1", "latch1_eq_A", "M327I", "G331R", "l1_blocks", cache_4gq6)

    df_md_stats = pd.DataFrame(stat_rows)
    df_md_stats.to_csv(OUT_TABLES / "Table7_P14B_ExplicitWater_MD_Statistical_Summary.csv", index=False)

    # Save per-residue RMSF tables for 2VXD and 4GQ6 pocket
    # 2VXD
    vxd_wt = np.asarray([v["rmsf_A"] for v in cache_2vxd["jobs"].values() if v["condition"] == "WT"])
    vxd_mut = np.asarray([v["rmsf_A"] for v in cache_2vxd["jobs"].values() if v["condition"] == "W288C_W290A"])
    vxd_res = np.asarray(next(iter(cache_2vxd["jobs"].values()))["ca_res"])
    df_vxd_rmsf = pd.DataFrame({
        "res_2VXD": vxd_res,
        "res_human_NPM1": vxd_res + 240,
        "WT_mean_RMSF_A": np.round(vxd_wt.mean(axis=0), 4),
        "WT_SEM_RMSF_A": np.round(vxd_wt.std(axis=0, ddof=1) / math.sqrt(len(vxd_wt)), 4),
        "W288C_W290A_mean_RMSF_A": np.round(vxd_mut.mean(axis=0), 4),
        "W288C_W290A_SEM_RMSF_A": np.round(vxd_mut.std(axis=0, ddof=1) / math.sqrt(len(vxd_mut)), 4),
        "delta_RMSF_mut_minus_WT_A": np.round(vxd_mut.mean(axis=0) - vxd_wt.mean(axis=0), 4),
    })
    df_vxd_rmsf.to_csv(OUT_TABLES / "TableS3_2VXD_PerResidue_RMSF.csv", index=False)

    # 4GQ6 pocket (Chain A 275-345 + Chain B 4-15)
    g_wt = np.asarray([v["rmsf_A"] for v in cache_4gq6["jobs"].values() if v["condition"] == "WT"])
    g_m327 = np.asarray([v["rmsf_A"] for v in cache_4gq6["jobs"].values() if v["condition"] == "M327I"])
    g_g331 = np.asarray([v["rmsf_A"] for v in cache_4gq6["jobs"].values() if v["condition"] == "G331R"])
    first_4 = next(iter(cache_4gq6["jobs"].values()))
    r4 = np.asarray(first_4["ca_res"])
    c4 = np.asarray(first_4["ca_ch"])
    mask_sub = ((c4 == "A") & (r4 >= 275) & (r4 <= 345)) | (c4 == "B")
    df_4gq6_rmsf = pd.DataFrame({
        "chain": c4[mask_sub],
        "res_4GQ6": r4[mask_sub],
        "res_canonical": np.where(c4[mask_sub] == "A", r4[mask_sub] + 5, r4[mask_sub]),
        "WT_mean_RMSF_A": np.round(g_wt[:, mask_sub].mean(axis=0), 4),
        "M327I_mean_RMSF_A": np.round(g_m327[:, mask_sub].mean(axis=0), 4),
        "G331R_mean_RMSF_A": np.round(g_g331[:, mask_sub].mean(axis=0), 4),
        "delta_M327I_minus_WT_A": np.round(g_m327[:, mask_sub].mean(axis=0) - g_wt[:, mask_sub].mean(axis=0), 4),
        "delta_G331R_minus_WT_A": np.round(g_g331[:, mask_sub].mean(axis=0) - g_wt[:, mask_sub].mean(axis=0), 4),
    })
    df_4gq6_rmsf.to_csv(OUT_TABLES / "TableS4_4GQ6_Pocket_and_MLL1_PerResidue_RMSF.csv", index=False)

    (OUT_CACHE / "p14b_2vxd_cache.json").write_text(json.dumps(cache_2vxd), encoding="utf-8")
    (OUT_CACHE / "p14b_4gq6_cache.json").write_text(json.dumps(cache_4gq6), encoding="utf-8")

    print("\n=== KEY VERIFIED FINDINGS (EXPLICIT-WATER MD SUITE P14B) ===")
    print(df_md[["job_id", "condition", "rmsd_eq_A", "rmsf_region1_A", "rmsf_region2_H3_A", "latch1_eq_A", "latch2_eq_A", "Q_native_H3", "mll1_peptide_rmsd_A", "interface_contacts_8A"]].to_string(index=False))
    print("\n--- P14B Statistical Contrasts ---")
    print(df_md_stats[["system", "comparison", "metric", "mean_A", "SD_A", "mean_B", "SD_B", "diff_A_minus_B", "welch_p_rep", "hedges_g_rep", "pooled_block_welch_p"]].to_string(index=False))


if __name__ == "__main__":
    analyze_allatom_suite()
