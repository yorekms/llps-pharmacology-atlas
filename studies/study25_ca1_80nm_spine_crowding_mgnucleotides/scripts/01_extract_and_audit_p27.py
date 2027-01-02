#!/usr/bin/env python3
"""
Complete CPU-Only Statistical, Thermodynamic & Trajectory Post-Analysis Audit for Sim_P27:
CA1 80 nm Excitatory Dendritic Spine Phase 1 — Crowding, Additive Spine Ladder,
Exact Mg2+-Chelated GMP/GDP/GTP/cAMP Partitioning & 3LL8 PP2B-AKAP79 Explicit-Water MD (36/36 Jobs).

Strictly CPU-only (CUDA_VISIBLE_DEVICES=""). Zero GPU usage.
"""
from __future__ import annotations

import os
os.environ["CUDA_VISIBLE_DEVICES"] = ""

import csv
import json
import math
from pathlib import Path
from typing import Any

import numpy as np
from scipy import stats

SIM_ROOT = Path(r"Z:\Matt\Sim_P27_CA1_Spine_Crowding_MgNucleotides")
OUT_ROOT = Path(r"Z:\Matt\Sim_P27_CA1_Spine_Crowding_Analysis")
TABLES_DIR = OUT_ROOT / "tables"
CACHE_DIR = OUT_ROOT / "cache"
TABLES_DIR.mkdir(parents=True, exist_ok=True)
CACHE_DIR.mkdir(parents=True, exist_ok=True)

R_KJ = 8.314462618e-3  # kJ/(mol*K)
R_J = 8.314462618
FARADAY = 96485.33212

# Molecular weights & formal charges of probe beads in runner
PROBE_META: dict[str, dict[str, float]] = {
    "MgGTP_2m": {"mw": 547.2, "q": -2.0, "lam": 0.320, "sig": 0.620},
    "GTP_4m":   {"mw": 523.2, "q": -4.0, "lam": 0.250, "sig": 0.620},
    "MgGDP_1m": {"mw": 467.2, "q": -1.0, "lam": 0.350, "sig": 0.580},
    "GDP_3m":   {"mw": 443.2, "q": -3.0, "lam": 0.280, "sig": 0.580},
    "GMP_2m":   {"mw": 363.2, "q": -2.0, "lam": 0.380, "sig": 0.540},
    "cAMP_1m":  {"mw": 329.2, "q": -1.0, "lam": 0.420, "sig": 0.520},
    "Mg2_free": {"mw":  24.3, "q": +2.0, "lam": 0.050, "sig": 0.480},
}


def compute_physical_k_dh(temp_k: float, ionic_m: float) -> tuple[float, float, float]:
    eps_r = 5321.0 / temp_k + 233.76 - 0.9297 * temp_k + 0.001417 * temp_k**2 - 8.292e-7 * temp_k**3
    bjerrum = 1.602176634e-19**2 / (4.0 * math.pi * 8.8541878128e-12 * eps_r * 1.380649e-23 * temp_k) * 1e9
    k_dh = math.sqrt(8.0 * math.pi * bjerrum * ionic_m * 6.02214076e23 * 1e-24)
    felec = 138.935458 / eps_r
    return k_dh, felec, 1.0 / k_dh


def hedges_g(x: np.ndarray, y: np.ndarray) -> float:
    nx, ny = len(x), len(y)
    if nx < 2 or ny < 2:
        return float("nan")
    vx, vy = np.var(x, ddof=1), np.var(y, ddof=1)
    sp = math.sqrt(((nx - 1) * vx + (ny - 1) * vy) / max(1, nx + ny - 2))
    if sp < 1e-12:
        return 0.0
    d = (float(np.mean(x)) - float(np.mean(y))) / sp
    j = 1.0 - 3.0 / (4.0 * (nx + ny) - 9.0)
    return float(d * j)


def two_group_stats(wt_vals: list[float], mut_vals: list[float]) -> dict[str, float]:
    a = np.asarray(wt_vals, dtype=float)
    b = np.asarray(mut_vals, dtype=float)
    t_res = stats.ttest_ind(b, a, equal_var=False)
    try:
        u_res = stats.mannwhitneyu(b, a, alternative="two-sided")
        p_mwu = float(u_res.pvalue)
    except Exception:
        p_mwu = float("nan")
    return {
        "wt_mean": float(np.mean(a)),
        "wt_sd": float(np.std(a, ddof=1)) if len(a) > 1 else 0.0,
        "wt_sem": float(np.std(a, ddof=1) / math.sqrt(len(a))) if len(a) > 1 else 0.0,
        "mut_mean": float(np.mean(b)),
        "mut_sd": float(np.std(b, ddof=1)) if len(b) > 1 else 0.0,
        "mut_sem": float(np.std(b, ddof=1) / math.sqrt(len(b))) if len(b) > 1 else 0.0,
        "delta_mut_minus_wt": float(np.mean(b) - np.mean(a)),
        "fold_mut_over_wt": float(np.mean(b) / np.mean(a)) if abs(float(np.mean(a))) > 1e-12 else float("nan"),
        "p_welch": float(t_res.pvalue),
        "p_mwu": p_mwu,
        "hedges_g": hedges_g(b, a),
    }


def _kabsch_fit(P: np.ndarray, Q: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return R, p_cent, q_cent mapping P onto Q: (P - p_cent) @ R.T + q_cent."""
    p_c = P.mean(axis=0)
    q_c = Q.mean(axis=0)
    Pc, Qc = P - p_c, Q - q_c
    U, _, Vt = np.linalg.svd(Pc.T @ Qc)
    d = np.linalg.det(Vt.T @ U.T)
    R = Vt.T @ np.diag([1.0, 1.0, 1.0 if d >= 0 else -1.0]) @ U.T
    return R, p_c, q_c


def _apply_kabsch(X: np.ndarray, R: np.ndarray, p_c: np.ndarray, q_c: np.ndarray) -> np.ndarray:
    return (X - p_c) @ R.T + q_c


def _unwrap_voronoi_segmentwise(xyz_raw: np.ndarray, box_raw: np.ndarray, seg_ids: np.ndarray) -> np.ndarray:
    """Exact 27-image Voronoi triclinic PBC unwrapping per segment + inter-segment minimum-image docking."""
    out = xyz_raw.astype(np.float64).copy()
    n_frames = out.shape[0]
    shifts_27 = np.array([[i, j, k] for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1)], dtype=np.float64)
    segs = list(dict.fromkeys(seg_ids.tolist()))

    # 1) Intra-segment sequential residue unwrap within each frame (guaranteeing no split peptide/chain)
    for f in range(n_frames):
        b = box_raw[f].astype(np.float64)
        cand_vecs = shifts_27 @ b
        for sg in segs:
            idx = np.where(seg_ids == sg)[0]
            for k in range(1, len(idx)):
                prev_pt = out[f, idx[k - 1]]
                cur_pt = out[f, idx[k]]
                cands = cur_pt[None, :] + cand_vecs
                best = int(np.argmin(np.sum((cands - prev_pt[None, :]) ** 2, axis=1)))
                out[f, idx[k]] = cands[best]

    # 2) Dock secondary segments onto primary segment 0 via minimum-image inter-interface distance per frame
    if len(segs) > 1:
        idx0 = np.where(seg_ids == segs[0])[0]
        # pick largest segment as anchor (Chain A PP2B = 357 CA vs Chain E = 11 CA)
        seg_sizes = [(len(np.where(seg_ids == sg)[0]), sg) for sg in segs]
        anchor_sg = max(seg_sizes)[1]
        idx_anc = np.where(seg_ids == anchor_sg)[0]
        # Temporal continuity on anchor segment COM
        for f in range(1, n_frames):
            b = box_raw[f].astype(np.float64)
            cand_vecs = shifts_27 @ b
            prev_com = np.mean(out[f - 1, idx_anc], axis=0)
            cur_com = np.mean(out[f, idx_anc], axis=0)
            cands = cur_com[None, :] + cand_vecs
            best = int(np.argmin(np.sum((cands - prev_com[None, :]) ** 2, axis=1)))
            out[f, idx_anc] += cand_vecs[best]
        # Minimum-image dock every other segment to anchor segment
        for sg in segs:
            if sg == anchor_sg:
                continue
            idx_s = np.where(seg_ids == sg)[0]
            for f in range(n_frames):
                b = box_raw[f].astype(np.float64)
                cand_vecs = shifts_27 @ b
                anc_pts = out[f, idx_anc]
                seg_com = np.mean(out[f, idx_s], axis=0)
                # Minimize minimum pairwise CA-CA distance between segment and anchor
                best_s = 0
                best_d2 = float("inf")
                for si in range(27):
                    shifted = out[f, idx_s] + cand_vecs[si]
                    diff = shifted[:, None, :] - anc_pts[None, :, :]
                    d2_min = float(np.min(np.sum(diff ** 2, axis=2)))
                    if d2_min < best_d2:
                        best_d2 = d2_min
                        best_s = si
                out[f, idx_s] += cand_vecs[best_s]
    return out


def audit_cg_job(job: dict[str, Any], res_dir: Path) -> tuple[dict[str, Any], list[dict[str, Any]], dict[str, Any]]:
    js = json.loads((res_dir / "result_summary.json").read_text(encoding="utf-8"))
    z_npz = np.load(res_dir / "species_z_profiles.npz")
    p_meta = json.loads((res_dir / "particles.json").read_text(encoding="utf-8"))
    lz_nm = float(z_npz["lz_nm"])
    box_nm = [float(x) for x in p_meta["box_nm"]]
    lx, ly = box_nm[0], box_nm[1]

    params = job["params"]
    temp_k = float(params.get("temperature_K", 310.15))
    ionic_m = float(params.get("ionic_M", 0.153))
    _, _, ld_theory = compute_physical_k_dh(temp_k, ionic_m)

    z_bins = 80
    core_sl = slice(int(z_bins * 0.42), int(z_bins * 0.58))       # bins 33..46 (13 bins = 16.25% of box)
    core40_sl = slice(int(z_bins * 0.30), int(z_bins * 0.70))     # bins 24..56 (32 bins = 40.00% of box)
    rim_idx = np.r_[int(z_bins * 0.28):int(z_bins * 0.42), int(z_bins * 0.58):int(z_bins * 0.72)]
    dil_idx = np.r_[0:int(z_bins * 0.18), int(z_bins * 0.82):z_bins]  # 28 bins = 35.00% of box

    q_arr_hist = np.asarray(z_npz["charge_e_nm3"], dtype=float)
    n_frames = q_arr_hist.shape[0]
    eq_idx = slice(n_frames // 2, n_frames)      # 15-30 ns (50 frames)
    early_idx = slice(n_frames // 4, n_frames // 2)  # 7.5-15 ns (25 frames)

    q_eq_prof = np.mean(q_arr_hist[eq_idx], axis=0)
    rho_q_core_M = float(np.mean(q_eq_prof[core_sl])) / 0.602214076
    rho_q_rim_M = float(np.mean(q_eq_prof[rim_idx])) / 0.602214076
    rho_q_dil_M = float(np.mean(q_eq_prof[dil_idx])) / 0.602214076

    rt_over_f_mV = (R_J * temp_k / FARADAY) * 1000.0
    vd_core_mV = rt_over_f_mV * math.asinh(rho_q_core_M / (2.0 * ionic_m))
    vd_rim_mV = rt_over_f_mV * math.asinh(rho_q_rim_M / (2.0 * ionic_m))
    vd_dil_mV = rt_over_f_mV * math.asinh(rho_q_dil_M / (2.0 * ionic_m))
    vd_z_mV = rt_over_f_mV * np.arcsinh((q_eq_prof / 0.602214076) / (2.0 * ionic_m))
    # Block-averaged Donnan core SEM (5 blocks of 10 frames)
    q_blocks = np.array_split(q_arr_hist[eq_idx], 5)
    vd_blocks = [
        rt_over_f_mV * math.asinh((float(np.mean(qb[:, core_sl])) / 0.602214076) / (2.0 * ionic_m))
        for qb in q_blocks
    ]
    vd_core_sem = float(np.std(vd_blocks, ddof=1) / math.sqrt(len(vd_blocks)))

    # Net charge per component from particles.json
    sp_labels = np.asarray(p_meta["species"])
    sp_charges = np.asarray(p_meta["charges_e"], dtype=float)
    sp_masses = np.asarray(p_meta["masses_da"], dtype=float)

    comp_rows: list[dict[str, Any]] = []
    mean_profs: dict[str, np.ndarray] = {}
    block_c_core: dict[str, list[float]] = {}
    block_c_dil: dict[str, list[float]] = {}
    comp_map = {c["name"]: c for c in params["components"]}

    for comp in params["components"]:
        nm = comp["name"]
        n_mol = int(comp["n_molecules"])
        seq = comp["sequence"]
        arr = np.asarray(z_npz[nm], dtype=float)
        eq = arr[eq_idx]
        early = arr[early_idx]
        mean_p = np.mean(eq, axis=0)
        mean_profs[nm] = mean_p

        msk = sp_labels == nm
        mol_charge = float(np.sum(sp_charges[msk]) / max(1, n_mol))
        mol_mw_da = float(np.sum(sp_masses[msk]) / max(1, n_mol))

        c_core = float(np.mean(mean_p[core_sl]))
        c_rim = float(np.mean(mean_p[rim_idx]))
        c_dil = float(np.mean(mean_p[dil_idx]))
        c_box_mean = float(np.mean(mean_p))

        kp_clipped = c_core / max(0.02, c_dil)
        kp_exact = (c_core / c_dil) if c_dil > 1e-9 else float("inf")
        kp_core40_vs_dil = float(np.mean(mean_p[core40_sl]) / c_dil) if c_dil > 1e-9 else float("inf")
        kp_rim_exact = (c_rim / c_dil) if c_dil > 1e-9 else float("inf")
        rim_to_core = (c_rim / c_core) if c_core > 1e-9 else float("nan")
        f_core40 = float(np.sum(mean_p[core40_sl]) / max(1e-12, np.sum(mean_p)))

        # Early vs late convergence check
        early_p = np.mean(early, axis=0)
        f_core40_early = float(np.sum(early_p[core40_sl]) / max(1e-12, np.sum(early_p)))

        # 5-block SEMs
        blocks = np.array_split(eq, 5)
        b_cc = [float(np.mean(b[:, core_sl])) for b in blocks]
        b_cd = [float(np.mean(b[:, dil_idx])) for b in blocks]
        block_c_core[nm] = b_cc
        block_c_dil[nm] = b_cd

        b_kp_clip = [cc / max(0.02, cd) for cc, cd in zip(b_cc, b_cd)]
        kp_clip_sem = float(np.std(b_kp_clip, ddof=1) / math.sqrt(5))

        # Ratio-of-means jackknife SEM for exact unclipped Kp (robust for low-copy probes!)
        jk_kps = []
        for j in range(5):
            cc_j = float(np.mean([b_cc[k] for k in range(5) if k != j]))
            cd_j = float(np.mean([b_cd[k] for k in range(5) if k != j]))
            if cd_j > 1e-9:
                jk_kps.append(cc_j / cd_j)
        if len(jk_kps) == 5:
            jk_mean = float(np.mean(jk_kps))
            kp_exact_sem = float(math.sqrt((4.0 / 5.0) * np.sum((np.asarray(jk_kps) - jk_mean) ** 2)))
        else:
            kp_exact_sem = float("nan")

        b_fc40 = [float(np.sum(np.mean(b, axis=0)[core40_sl]) / max(1e-12, np.sum(np.mean(b, axis=0)))) for b in blocks]
        fc40_sem = float(np.std(b_fc40, ddof=1) / math.sqrt(5))

        dg_kj = -R_KJ * temp_k * math.log(kp_exact) if (math.isfinite(kp_exact) and kp_exact > 1e-9) else float("nan")
        # Pure Donnan Boltzmann prediction for small probes
        if nm in PROBE_META:
            zi = PROBE_META[nm]["q"]
            kp_donnan_theory = math.exp(-zi * (vd_core_mV - vd_dil_mV) / rt_over_f_mV)
            dg_donnan_kj = -R_KJ * temp_k * math.log(kp_donnan_theory)
            ddg_non_donnan_kj = dg_kj - dg_donnan_kj if math.isfinite(dg_kj) else float("nan")
        else:
            kp_donnan_theory = float("nan")
            dg_donnan_kj = float("nan")
            ddg_non_donnan_kj = float("nan")

        # Correlation with primary scaffold
        scaf_nm = params.get("scaffold_species", params["components"][0]["name"])
        comp_rows.append({
            "job_id": job["job_id"],
            "suite": job["suite"],
            "init_geometry": params["init_geometry"],
            "temperature_K": temp_k,
            "ionic_M": ionic_m,
            "species": nm,
            "is_probe": len(seq) < 10,
            "n_molecules": n_mol,
            "seq_len": len(seq),
            "mol_mw_Da": round(mol_mw_da, 2),
            "mol_net_charge_e": round(mol_charge, 3),
            "c_box_mean_mg_mL": round(c_box_mean, 5),
            "c_core_mg_mL": round(c_core, 5),
            "c_rim_mg_mL": round(c_rim, 5),
            "c_dil_raw_mg_mL": round(c_dil, 5),
            "c_dil_floored_flag": bool(c_dil < 0.02),
            "Kp_clipped_0p02": round(kp_clipped, 4),
            "Kp_clipped_SEM": round(kp_clip_sem, 4),
            "Kp_exact_unclipped": round(kp_exact, 4) if math.isfinite(kp_exact) else None,
            "Kp_exact_jackknife_SEM": round(kp_exact_sem, 4) if math.isfinite(kp_exact_sem) else None,
            "Kp_rim_exact": round(kp_rim_exact, 4) if math.isfinite(kp_rim_exact) else None,
            "rim_to_core_ratio": round(rim_to_core, 4) if math.isfinite(rim_to_core) else None,
            "f_core40": round(f_core40, 4),
            "f_core40_SEM": round(fc40_sem, 4),
            "f_core40_early_drift": round(f_core40 - f_core40_early, 4),
            "dG_transfer_kJ_mol": round(dg_kj, 4) if math.isfinite(dg_kj) else None,
            "Kp_Donnan_Boltzmann_pred": round(kp_donnan_theory, 4) if math.isfinite(kp_donnan_theory) else None,
            "ddG_non_Donnan_kJ_mol": round(ddg_non_donnan_kj, 4) if math.isfinite(ddg_non_donnan_kj) else None,
            "scaffold_species": scaf_nm,
        })

    # Add correlation with scaffold_species to comp_rows
    scaf_nm = params.get("scaffold_species", params["components"][0]["name"])
    scaf_p = mean_profs[scaf_nm]
    for r in comp_rows:
        p_i = mean_profs[r["species"]]
        if np.std(scaf_p) > 1e-12 and np.std(p_i) > 1e-12:
            r["r_coloc_vs_scaffold"] = round(float(np.corrcoef(scaf_p, p_i)[0, 1]), 4)
        else:
            r["r_coloc_vs_scaffold"] = None

    # Total macromolecular dense-phase concentration (crowding mg/mL!)
    total_prot_core_mg_mL = sum(r["c_core_mg_mL"] for r in comp_rows if not r["is_probe"])
    total_prot_rim_mg_mL = sum(r["c_rim_mg_mL"] for r in comp_rows if not r["is_probe"])
    total_prot_dil_mg_mL = sum(r["c_dil_raw_mg_mL"] for r in comp_rows if not r["is_probe"])

    # Nucleotide pool ratios if P27B
    nuc_summary: dict[str, Any] = {}
    if "MgGTP_2m" in block_c_core and "MgGDP_1m" in block_c_core:
        # Exact unclipped Chelated [Mg-GTP2-] / [Mg-GDP1-] ratio
        cc_gtp, cd_gtp = np.mean(block_c_core["MgGTP_2m"]), np.mean(block_c_dil["MgGTP_2m"])
        cc_gdp, cd_gdp = np.mean(block_c_core["MgGDP_1m"]), np.mean(block_c_dil["MgGDP_1m"])
        kp_mggtp = float(cc_gtp / cd_gtp)
        kp_mggdp = float(cc_gdp / cd_gdp)
        ratio_chelated = kp_mggtp / kp_mggdp

        # Jackknife SEM on ratio_chelated
        jk_rat = []
        for j in range(5):
            k1 = np.mean([block_c_core["MgGTP_2m"][k] for k in range(5) if k != j]) / np.mean([block_c_dil["MgGTP_2m"][k] for k in range(5) if k != j])
            k2 = np.mean([block_c_core["MgGDP_1m"][k] for k in range(5) if k != j]) / np.mean([block_c_dil["MgGDP_1m"][k] for k in range(5) if k != j])
            jk_rat.append(float(k1 / k2))
        ratio_chelated_sem = float(math.sqrt((4.0 / 5.0) * np.sum((np.asarray(jk_rat) - np.mean(jk_rat)) ** 2)))

        # Total molar GTP pool (MgGTP_2m + GTP_4m) vs Total molar GDP pool (MgGDP_1m + GDP_3m)
        # Note: c_i(z) / MW_i is proportional to molar concentration; sum(c_i / MW_i) across pool species gives exact total molarity!
        mw_mggtp, mw_gtp4 = PROBE_META["MgGTP_2m"]["mw"], PROBE_META["GTP_4m"]["mw"]
        mw_mggdp, mw_gdp3 = PROBE_META["MgGDP_1m"]["mw"], PROBE_META["GDP_3m"]["mw"]

        m_gtp_core_b = np.asarray(block_c_core["MgGTP_2m"]) / mw_mggtp + np.asarray(block_c_core["GTP_4m"]) / mw_gtp4
        m_gtp_dil_b  = np.asarray(block_c_dil["MgGTP_2m"]) / mw_mggtp + np.asarray(block_c_dil["GTP_4m"]) / mw_gtp4
        m_gdp_core_b = np.asarray(block_c_core["MgGDP_1m"]) / mw_mggdp + np.asarray(block_c_core["GDP_3m"]) / mw_gdp3
        m_gdp_dil_b  = np.asarray(block_c_dil["MgGDP_1m"]) / mw_mggdp + np.asarray(block_c_dil["GDP_3m"]) / mw_gdp3

        kp_gtp_tot = float(np.mean(m_gtp_core_b) / np.mean(m_gtp_dil_b))
        kp_gdp_tot = float(np.mean(m_gdp_core_b) / np.mean(m_gdp_dil_b))
        ratio_tot = kp_gtp_tot / kp_gdp_tot
        jk_tot = []
        for j in range(5):
            kt1 = np.mean([m_gtp_core_b[k] for k in range(5) if k != j]) / np.mean([m_gtp_dil_b[k] for k in range(5) if k != j])
            kt2 = np.mean([m_gdp_core_b[k] for k in range(5) if k != j]) / np.mean([m_gdp_dil_b[k] for k in range(5) if k != j])
            jk_tot.append(float(kt1 / kt2))
        ratio_tot_sem = float(math.sqrt((4.0 / 5.0) * np.sum((np.asarray(jk_tot) - np.mean(jk_tot)) ** 2)))

        # Rim total GTP/GDP ratio too!
        m_gtp_rim = mean_profs["MgGTP_2m"][rim_idx].mean() / mw_mggtp + mean_profs["GTP_4m"][rim_idx].mean() / mw_gtp4
        m_gdp_rim = mean_profs["MgGDP_1m"][rim_idx].mean() / mw_mggdp + mean_profs["GDP_3m"][rim_idx].mean() / mw_gdp3
        kp_gtp_rim_tot = float(m_gtp_rim / np.mean(m_gtp_dil_b))
        kp_gdp_rim_tot = float(m_gdp_rim / np.mean(m_gdp_dil_b))

        nuc_summary = {
            "Kp_MgGTP_exact": round(kp_mggtp, 4),
            "Kp_MgGDP_exact": round(kp_mggdp, 4),
            "Gamma_MgGTP_over_MgGDP": round(ratio_chelated, 4),
            "Gamma_MgGTP_over_MgGDP_SEM": round(ratio_chelated_sem, 4),
            "pct_shift_MgGTP_vs_MgGDP": round(100.0 * (ratio_chelated - 1.0), 2),
            "Kp_GTP_total_molar": round(kp_gtp_tot, 4),
            "Kp_GDP_total_molar": round(kp_gdp_tot, 4),
            "Gamma_GTPtot_over_GDPtot": round(ratio_tot, 4),
            "Gamma_GTPtot_over_GDPtot_SEM": round(ratio_tot_sem, 4),
            "pct_shift_GTPtot_vs_GDPtot": round(100.0 * (ratio_tot - 1.0), 2),
            "Kp_GTP_rim_total": round(kp_gtp_rim_tot, 4),
            "Kp_GDP_rim_total": round(kp_gdp_rim_tot, 4),
            "Gamma_rim_GTPtot_over_GDPtot": round(kp_gtp_rim_tot / kp_gdp_rim_tot, 4),
        }

    job_summary = {
        "job_id": job["job_id"],
        "suite": job["suite"],
        "engine": job["engine"],
        "status": js["status"],
        "worker_id": js.get("worker_id", ""),
        "elapsed_min": js.get("elapsed_min", 0.0),
        "particle_count": js.get("particle_count", 0),
        "lx_nm": lx,
        "ly_nm": ly,
        "lz_nm": round(lz_nm, 3),
        "temperature_K": temp_k,
        "ionic_M": ionic_m,
        "debye_length_nm": round(ld_theory, 4),
        "init_geometry": params["init_geometry"],
        "n_species": len(params["components"]),
        "total_prot_core_mg_mL": round(total_prot_core_mg_mL, 2),
        "total_prot_rim_mg_mL": round(total_prot_rim_mg_mL, 2),
        "total_prot_dil_mg_mL": round(total_prot_dil_mg_mL, 2),
        "donnan_Vm_core_mV": round(vd_core_mV, 3),
        "donnan_Vm_core_SEM_mV": round(vd_core_sem, 3),
        "donnan_Vm_rim_mV": round(vd_rim_mV, 3),
        "donnan_Vm_dil_mV": round(vd_dil_mV, 3),
        "donnan_delta_core_minus_dil_mV": round(vd_core_mV - vd_dil_mV, 3),
        "focal_species": js.get("focal_species", ""),
        "Kp_focal_runner": js.get("Kp_focal"),
        **nuc_summary,
    }

    cache_payload = {
        "lz_nm": lz_nm,
        "z_nm": np.linspace(0.5 * lz_nm / z_bins, lz_nm - 0.5 * lz_nm / z_bins, z_bins).tolist(),
        "vd_z_mV": vd_z_mV.tolist(),
        "q_eq_e_nm3": q_eq_prof.tolist(),
        "mean_profiles": {k: v.tolist() for k, v in mean_profs.items()},
    }
    return job_summary, comp_rows, cache_payload


def audit_md_job(job: dict[str, Any], res_dir: Path) -> tuple[dict[str, Any], dict[str, Any]]:
    js = json.loads((res_dir / "result_summary.json").read_text(encoding="utf-8"))
    npz = np.load(res_dir / "ca_trajectory.npz")
    ca_nm = np.asarray(npz["ca_nm"], dtype=np.float64)    # (151, 368, 3)
    box_nm = np.asarray(npz["box_nm"], dtype=np.float64)  # (151, 3, 3)
    ca_res = np.asarray(npz["ca_res"], dtype=int)
    ca_ch = np.asarray(npz["ca_ch"])
    ca_seg = np.asarray(npz["ca_seg"], dtype=int)

    # Read residue names from solvated.pdb
    res_names = []
    with (res_dir / "solvated.pdb").open("r", encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            if line.startswith("ATOM  ") and line[12:16].strip() == "CA":
                res_names.append(line[17:20].strip())
    res_names_arr = np.asarray(res_names)

    xyz_u = _unwrap_voronoi_segmentwise(ca_nm, box_nm, ca_seg)
    xyz_A = xyz_u * 10.0  # Angstroms
    n_frames = xyz_A.shape[0]
    eq_start = n_frames // 2  # frame 75..150 (7.5 to 15.0 ns, 76 frames)
    t_ns = np.linspace(0.0, 15.0, n_frames)

    # Verify zero PBC tears: max sequential intra-segment CA-CA distance
    max_seq_bond_A = 0.0
    for sg in np.unique(ca_seg):
        idx = np.where(ca_seg == sg)[0]
        if len(idx) > 1:
            d_seq = np.linalg.norm(np.diff(xyz_A[:, idx, :], axis=1), axis=2)
            max_seq_bond_A = max(max_seq_bond_A, float(np.max(d_seq)))

    idx_A = np.where(ca_ch == "A")[0]
    idx_E = np.where(ca_ch == "E")[0]
    # Core of PP2B Chain A (exclude flexible N/C-terminal 5 residues: A:20..365)
    idx_A_core = np.where((ca_ch == "A") & (ca_res >= 20) & (ca_res <= 365))[0]
    idx_A_nir = np.where((ca_ch == "A") & (ca_res >= 290) & (ca_res <= 340))[0]
    idx_A_b14 = np.where((ca_ch == "A") & (ca_res >= 326) & (ca_res <= 333))[0]  # beta14 PxIxIT docking strand!

    # 1) Global complex RMSD (all CA)
    rmsd_complex_t = []
    for f in range(n_frames):
        R, pc, qc = _kabsch_fit(xyz_A[f], xyz_A[0])
        aligned = _apply_kabsch(xyz_A[f], R, pc, qc)
        rmsd_complex_t.append(float(np.sqrt(np.mean(np.sum((aligned - xyz_A[0]) ** 2, axis=1)))))

    # 2) Align strictly on PP2B Chain A core (A:20..365) -> measure PP2B core RMSD AND AKAP79 Ligand-in-Groove RMSD (L-RMSD)!
    aligned_on_A = np.zeros_like(xyz_A)
    rmsd_pp2b_core_t = []
    lrmsd_akap_in_groove_t = []
    for f in range(n_frames):
        R, pc, qc = _kabsch_fit(xyz_A[f, idx_A_core], xyz_A[0, idx_A_core])
        al = _apply_kabsch(xyz_A[f], R, pc, qc)
        aligned_on_A[f] = al
        rmsd_pp2b_core_t.append(float(np.sqrt(np.mean(np.sum((al[idx_A_core] - xyz_A[0, idx_A_core]) ** 2, axis=1)))))
        lrmsd_akap_in_groove_t.append(float(np.sqrt(np.mean(np.sum((al[idx_E] - xyz_A[0, idx_E]) ** 2, axis=1)))))

    # Per-residue RMSF in PP2B-core frame over equilibrated second half (7.5-15 ns)
    eq_al_A = aligned_on_A[eq_start:]
    mean_pos_Aframe = np.mean(eq_al_A, axis=0)
    rmsf_in_pp2b_frame = np.sqrt(np.mean(np.sum((eq_al_A - mean_pos_Aframe[None, :, :]) ** 2, axis=2), axis=0))

    # 3) Intrinsic self-aligned AKAP79 peptide RMSD & RMSF (Chain E aligned on itself)
    eq_E_self = []
    rmsd_E_self_t = []
    for f in range(n_frames):
        R, pc, qc = _kabsch_fit(xyz_A[f, idx_E], xyz_A[0, idx_E])
        al_e = _apply_kabsch(xyz_A[f, idx_E], R, pc, qc)
        rmsd_E_self_t.append(float(np.sqrt(np.mean(np.sum((al_e - xyz_A[0, idx_E]) ** 2, axis=1)))))
        if f >= eq_start:
            eq_E_self.append(al_e)
    eq_E_self_arr = np.asarray(eq_E_self)
    rmsf_E_intrinsic = np.sqrt(np.mean(np.sum((eq_E_self_arr - np.mean(eq_E_self_arr, axis=0)[None, :, :]) ** 2, axis=2), axis=0))

    # 4) Interface CA-CA contact analysis & per-residue minimum distance from E(4..14) to PP2B Chain A
    # Pairwise distance matrix over eq frames: (n_eq, 11, 357)
    d_EA = np.linalg.norm(xyz_A[eq_start:, idx_E, None, :] - xyz_A[eq_start:, None, idx_A, :], axis=3)
    d_EA_all = np.linalg.norm(xyz_A[:, idx_E, None, :] - xyz_A[:, None, idx_A, :], axis=3)
    contacts_6p5_t = np.sum(d_EA_all < 6.5, axis=(1, 2)).astype(float)
    contacts_8p0_t = np.sum(d_EA_all < 8.0, axis=(1, 2)).astype(float)
    min_dist_per_E_eq = np.mean(np.min(d_EA, axis=2), axis=0)  # (11,) mean min CA distance to PP2B

    # Specific PxIxIT anchor latches:
    # In 3LL8 crystal structure, beta14 of PP2B runs parallel/antiparallel alongside E:5..11 (P5-I6-A7-I8-I9-I10-T11)
    def _pair_t(ch1: str, r1: int, ch2: str, r2: int) -> np.ndarray:
        i1 = np.where((ca_ch == ch1) & (ca_res == r1))[0][0]
        i2 = np.where((ca_ch == ch2) & (ca_res == r2))[0][0]
        return np.linalg.norm(xyz_A[:, i1, :] - xyz_A[:, i2, :], axis=1)

    d_P5_pocket_t = np.min(d_EA_all[:, np.where(ca_res[idx_E] == 5)[0][0], :], axis=1)
    d_I6_pocket_t = np.min(d_EA_all[:, np.where(ca_res[idx_E] == 6)[0][0], :], axis=1)
    d_I8_A330_t = _pair_t("E", 8, "A", 330)
    d_T11_A328_t = _pair_t("E", 11, "A", 328)
    d_P5_A332_t = _pair_t("E", 5, "A", 332)
    d_E14_pocket_t = np.min(d_EA_all[:, np.where(ca_res[idx_E] == 14)[0][0], :], axis=1)

    # Peptide end-to-end beta-strand extension E5..E11 and E4..E14
    i_e4 = np.where((ca_ch == "E") & (ca_res == 4))[0][0]
    i_e5 = np.where((ca_ch == "E") & (ca_res == 5))[0][0]
    i_e11 = np.where((ca_ch == "E") & (ca_res == 11))[0][0]
    i_e14 = np.where((ca_ch == "E") & (ca_res == 14))[0][0]
    ree_5_11_t = np.linalg.norm(xyz_A[:, i_e11, :] - xyz_A[:, i_e5, :], axis=1)
    ree_4_14_t = np.linalg.norm(xyz_A[:, i_e14, :] - xyz_A[:, i_e4, :], axis=1)

    # Angle between peptide vector (E5->E11) and PP2B beta14 strand vector (A333->A328)
    i_a333 = np.where((ca_ch == "A") & (ca_res == 333))[0][0]
    i_a328 = np.where((ca_ch == "A") & (ca_res == 328))[0][0]
    v_pep = xyz_A[:, i_e11, :] - xyz_A[:, i_e5, :]
    v_b14 = xyz_A[:, i_a328, :] - xyz_A[:, i_a333, :]
    cos_ang = np.sum(v_pep * v_b14, axis=1) / (np.linalg.norm(v_pep, axis=1) * np.linalg.norm(v_b14, axis=1))
    strand_angle_deg_t = np.degrees(np.arccos(np.clip(cos_ang, -1.0, 1.0)))

    # Mask subsets on Chain E
    e_res_nums = ca_res[idx_E]
    m_e_core_5_11 = (e_res_nums >= 5) & (e_res_nums <= 11)
    m_e_nterm_4_6 = (e_res_nums >= 4) & (e_res_nums <= 6)
    m_e_cterm_11_14 = (e_res_nums >= 11) & (e_res_nums <= 14)

    genotype = "WT_PxIxIT" if "WT" in job["job_id"] else "AxxAxA_KillSwitch"
    md_summary = {
        "job_id": job["job_id"],
        "genotype": genotype,
        "status": js["status"],
        "worker_id": js.get("worker_id", ""),
        "elapsed_min": js.get("elapsed_min", 0.0),
        "n_solvated_atoms": js["n_solvated_atoms"],
        "max_seq_CA_bond_A": round(max_seq_bond_A, 3),
        "rmsd_complex_eq_A": round(float(np.mean(rmsd_complex_t[eq_start:])), 3),
        "rmsd_pp2b_core_eq_A": round(float(np.mean(rmsd_pp2b_core_t[eq_start:])), 3),
        "lrmsd_akap_in_groove_eq_A": round(float(np.mean(lrmsd_akap_in_groove_t[eq_start:])), 3),
        "rmsd_akap_intrinsic_eq_A": round(float(np.mean(rmsd_E_self_t[eq_start:])), 3),
        "rmsf_pp2b_NIR_290_340_A": round(float(np.mean(rmsf_in_pp2b_frame[idx_A_nir])), 3),
        "rmsf_pp2b_beta14_326_333_A": round(float(np.mean(rmsf_in_pp2b_frame[idx_A_b14])), 3),
        "rmsf_akap_all_4_14_groove_A": round(float(np.mean(rmsf_in_pp2b_frame[idx_E])), 3),
        "rmsf_akap_core_5_11_groove_A": round(float(np.mean(rmsf_in_pp2b_frame[idx_E][m_e_core_5_11])), 3),
        "rmsf_akap_nterm_4_6_groove_A": round(float(np.mean(rmsf_in_pp2b_frame[idx_E][m_e_nterm_4_6])), 3),
        "rmsf_akap_cterm_11_14_groove_A": round(float(np.mean(rmsf_in_pp2b_frame[idx_E][m_e_cterm_11_14])), 3),
        "rmsf_akap_intrinsic_4_14_A": round(float(np.mean(rmsf_E_intrinsic)), 3),
        "contacts_CA_6p5A_eq": round(float(np.mean(contacts_6p5_t[eq_start:])), 3),
        "contacts_CA_8p0A_eq": round(float(np.mean(contacts_8p0_t[eq_start:])), 3),
        "latch_P5_A332_eq_A": round(float(np.mean(d_P5_A332_t[eq_start:])), 3),
        "latch_I8_A330_eq_A": round(float(np.mean(d_I8_A330_t[eq_start:])), 3),
        "latch_T11_A328_eq_A": round(float(np.mean(d_T11_A328_t[eq_start:])), 3),
        "min_dist_P5_pocket_A": round(float(np.mean(d_P5_pocket_t[eq_start:])), 3),
        "min_dist_I8_pocket_A": round(float(min_dist_per_E_eq[np.where(e_res_nums == 8)[0][0]]), 3),
        "min_dist_T11_pocket_A": round(float(min_dist_per_E_eq[np.where(e_res_nums == 11)[0][0]]), 3),
        "ree_5_11_eq_A": round(float(np.mean(ree_5_11_t[eq_start:])), 3),
        "ree_4_14_eq_A": round(float(np.mean(ree_4_14_t[eq_start:])), 3),
        "strand_angle_deg_eq": round(float(np.mean(strand_angle_deg_t[eq_start:])), 3),
        "runner_bug_note_region2_A14_A": js.get("rmsf_region2_mean_A"),
    }

    md_cache = {
        "t_ns": t_ns.tolist(),
        "rmsd_pp2b_core_t": rmsd_pp2b_core_t,
        "lrmsd_akap_in_groove_t": lrmsd_akap_in_groove_t,
        "contacts_6p5_t": contacts_6p5_t.tolist(),
        "contacts_8p0_t": contacts_8p0_t.tolist(),
        "d_P5_A332_t": d_P5_A332_t.tolist(),
        "d_I8_A330_t": d_I8_A330_t.tolist(),
        "d_T11_A328_t": d_T11_A328_t.tolist(),
        "ree_5_11_t": ree_5_11_t.tolist(),
        "strand_angle_deg_t": strand_angle_deg_t.tolist(),
        "e_res": e_res_nums.tolist(),
        "e_res_names": res_names_arr[idx_E].tolist(),
        "e_rmsf_groove_A": rmsf_in_pp2b_frame[idx_E].tolist(),
        "e_rmsf_intrinsic_A": rmsf_E_intrinsic.tolist(),
        "e_min_dist_pocket_A": min_dist_per_E_eq.tolist(),
        "a_res": ca_res[idx_A].tolist(),
        "a_rmsf_A": rmsf_in_pp2b_frame[idx_A].tolist(),
        # Mean CA-CA contact probability matrix < 7.5 A between E(4..14) and A(288..340)
        "a_groove_res": ca_res[idx_A_nir].tolist(),
        "contact_prob_E_vs_Anir_7p5A": np.mean(
            np.linalg.norm(xyz_A[eq_start:, idx_E, None, :] - xyz_A[eq_start:, None, idx_A_nir, :], axis=3) < 7.5,
            axis=0
        ).tolist(),
    }
    return md_summary, md_cache


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    if not rows:
        return
    cols = list(dict.fromkeys(k for r in rows for k in r.keys()))
    with path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        for r in rows:
            w.writerow(r)


def main() -> None:
    manifest = json.loads((SIM_ROOT / "p27_manifest.json").read_text(encoding="utf-8"))
    jobs = manifest["jobs"]
    assert len(jobs) == 36, f"Expected 36 jobs, got {len(jobs)}"

    cg_job_summaries: list[dict[str, Any]] = []
    p27a_species_rows: list[dict[str, Any]] = []
    p27b_species_rows: list[dict[str, Any]] = []
    cg_caches: dict[str, Any] = {}

    md_job_summaries: list[dict[str, Any]] = []
    md_caches: dict[str, Any] = {}

    for job in jobs:
        jid = job["job_id"]
        rdir = SIM_ROOT / "results" / jid
        assert rdir.is_dir(), f"Missing result folder: {rdir}"
        if job["engine"] == "calvados2_slab_cg":
            jsum, crows, ccache = audit_cg_job(job, rdir)
            cg_job_summaries.append(jsum)
            cg_caches[jid] = ccache
            if job["suite"].startswith("P27A"):
                p27a_species_rows.extend(crows)
            else:
                p27b_species_rows.extend(crows)
        else:
            msum, mcache = audit_md_job(job, rdir)
            md_job_summaries.append(msum)
            md_caches[jid] = mcache

    # Save master CSVs
    write_csv(TABLES_DIR / "Table_P27_CG_30Jobs_JobLevel_Audit.csv", cg_job_summaries)
    write_csv(TABLES_DIR / "Table_P27A_Additive_Spine_Ladder_Species_Audit.csv", p27a_species_rows)
    write_csv(TABLES_DIR / "Table_P27B_MgNucleotide_3Env_Species_Audit.csv", p27b_species_rows)
    write_csv(TABLES_DIR / "Table_P27C_3LL8_PP2B_AKAP79_6Jobs_Audit.csv", md_job_summaries)

    # Statistical comparison for P27C (WT n=3 vs AxxAxA n=3)
    wt_md = [m for m in md_job_summaries if m["genotype"] == "WT_PxIxIT"]
    mut_md = [m for m in md_job_summaries if m["genotype"] == "AxxAxA_KillSwitch"]
    md_metrics_to_test = [
        "rmsd_complex_eq_A", "rmsd_pp2b_core_eq_A", "lrmsd_akap_in_groove_eq_A",
        "rmsd_akap_intrinsic_eq_A", "rmsf_pp2b_NIR_290_340_A", "rmsf_pp2b_beta14_326_333_A",
        "rmsf_akap_all_4_14_groove_A", "rmsf_akap_core_5_11_groove_A",
        "rmsf_akap_nterm_4_6_groove_A", "rmsf_akap_cterm_11_14_groove_A",
        "rmsf_akap_intrinsic_4_14_A", "contacts_CA_6p5A_eq", "contacts_CA_8p0A_eq",
        "latch_P5_A332_eq_A", "latch_I8_A330_eq_A", "latch_T11_A328_eq_A",
        "min_dist_P5_pocket_A", "min_dist_I8_pocket_A", "min_dist_T11_pocket_A",
        "ree_5_11_eq_A", "ree_4_14_eq_A", "strand_angle_deg_eq",
    ]
    md_stat_rows = []
    for met in md_metrics_to_test:
        st = two_group_stats([m[met] for m in wt_md], [m[met] for m in mut_md])
        md_stat_rows.append({"metric": met, **st})
    write_csv(TABLES_DIR / "Table_P27C_3LL8_WT_vs_AxxAxA_TwoSample_Stats.csv", md_stat_rows)

    # Per-residue Chain E (res 4..14) stats across n=3 WT vs n=3 AxxAxA
    wt_ids = [m["job_id"] for m in wt_md]
    mut_ids = [m["job_id"] for m in mut_md]
    per_res_e_rows = []
    for i_r in range(11):
        rnum = md_caches[wt_ids[0]]["e_res"][i_r]
        wt_rn = md_caches[wt_ids[0]]["e_res_names"][i_r]
        mut_rn = md_caches[mut_ids[0]]["e_res_names"][i_r]
        st_rmsf = two_group_stats(
            [md_caches[j]["e_rmsf_groove_A"][i_r] for j in wt_ids],
            [md_caches[j]["e_rmsf_groove_A"][i_r] for j in mut_ids],
        )
        st_dmin = two_group_stats(
            [md_caches[j]["e_min_dist_pocket_A"][i_r] for j in wt_ids],
            [md_caches[j]["e_min_dist_pocket_A"][i_r] for j in mut_ids],
        )
        per_res_e_rows.append({
            "chain": "E",
            "res_num": rnum,
            "akap79_human_res": rnum + 332,  # E4 = Glu336, P5 = Pro337, I8 = Ile340, T11 = Thr343
            "wt_res": wt_rn,
            "mut_res": mut_rn,
            "rmsf_groove_wt_mean_A": round(st_rmsf["wt_mean"], 4),
            "rmsf_groove_wt_sem_A": round(st_rmsf["wt_sem"], 4),
            "rmsf_groove_mut_mean_A": round(st_rmsf["mut_mean"], 4),
            "rmsf_groove_mut_sem_A": round(st_rmsf["mut_sem"], 4),
            "rmsf_delta_A": round(st_rmsf["delta_mut_minus_wt"], 4),
            "rmsf_p_welch": round(st_rmsf["p_welch"], 5),
            "rmsf_hedges_g": round(st_rmsf["hedges_g"], 3),
            "dmin_wt_mean_A": round(st_dmin["wt_mean"], 4),
            "dmin_wt_sem_A": round(st_dmin["wt_sem"], 4),
            "dmin_mut_mean_A": round(st_dmin["mut_mean"], 4),
            "dmin_mut_sem_A": round(st_dmin["mut_sem"], 4),
            "dmin_delta_A": round(st_dmin["delta_mut_minus_wt"], 4),
            "dmin_p_welch": round(st_dmin["p_welch"], 5),
            "dmin_hedges_g": round(st_dmin["hedges_g"], 3),
        })
    write_csv(TABLES_DIR / "Table_P27C_3LL8_AKAP79_PerResidue_Stats.csv", per_res_e_rows)

    # Save rich caches for figure generation
    (CACHE_DIR / "p27_cg_profiles_cache.json").write_text(json.dumps(cg_caches), encoding="utf-8")
    (CACHE_DIR / "p27_md_trajectories_cache.json").write_text(json.dumps(md_caches), encoding="utf-8")

    # Print crisp audit digest to stdout so we can inspect every single number!
    print("=== SUITE P27A: ADDITIVE SPINE LADDER DIGEST ===")
    key_sp_a = ["PSD95", "PDE4B1", "PDE4D5", "AKAP5", "CaV12", "CaMKIIa", "CaMKIIa_pT286", "PP2B", "PKA_RIIb", "Shank3", "AC5_IDR", "Gas", "PDE2A", "HRas"]
    by_job_a = {}
    for r in p27a_species_rows:
        by_job_a.setdefault(r["job_id"], {})[r["species"]] = r
    for jsum in [j for j in cg_job_summaries if j["suite"].startswith("P27A")]:
        jid = jsum["job_id"]
        print(f"\n{jid} | geom={jsum['init_geometry']} | Lz={jsum['lz_nm']}nm | C_prot_core={jsum['total_prot_core_mg_mL']} mg/mL | Vd_core={jsum['donnan_Vm_core_mV']:+.2f}+/-{jsum['donnan_Vm_core_SEM_mV']:.2f} mV (Vd_rim={jsum['donnan_Vm_rim_mV']:+.2f})")
        parts = []
        for sp in key_sp_a:
            if sp in by_job_a[jid]:
                rr = by_job_a[jid][sp]
                parts.append(f"{sp}: Kp_ex={rr['Kp_exact_unclipped']}(clip={rr['Kp_clipped_0p02']},fc40={rr['f_core40']:.3f},rim/c={rr['rim_to_core_ratio']})")
        print("  " + " | ".join(parts))

    print("\n=== SUITE P27B: MG2+-NUCLEOTIDE SPECIATION & [GTP]/[GDP] GRADIENT DIGEST ===")
    by_job_b = {}
    for r in p27b_species_rows:
        by_job_b.setdefault(r["job_id"], {})[r["species"]] = r
    probes = ["MgGTP_2m", "GTP_4m", "MgGDP_1m", "GDP_3m", "GMP_2m", "cAMP_1m", "Mg2_free"]
    for jsum in [j for j in cg_job_summaries if j["suite"].startswith("P27B")]:
        jid = jsum["job_id"]
        print(f"\n{jid} | Vd_core={jsum['donnan_Vm_core_mV']:+.2f}+/-{jsum['donnan_Vm_core_SEM_mV']:.2f} mV | Gamma_Mg={jsum.get('Gamma_MgGTP_over_MgGDP')}+/-{jsum.get('Gamma_MgGTP_over_MgGDP_SEM')} ({jsum.get('pct_shift_MgGTP_vs_MgGDP'):+.1f}%) | Gamma_tot={jsum.get('Gamma_GTPtot_over_GDPtot')}+/-{jsum.get('Gamma_GTPtot_over_GDPtot_SEM')} ({jsum.get('pct_shift_GTPtot_vs_GDPtot'):+.1f}%) | Rim_Gamma_tot={jsum.get('Gamma_rim_GTPtot_over_GDPtot')}")
        pp = []
        for pr in probes:
            rr = by_job_b[jid][pr]
            fl = "*" if rr["c_dil_floored_flag"] else ""
            pp.append(f"{pr}: Kp_ex={rr['Kp_exact_unclipped']}+/-{rr['Kp_exact_jackknife_SEM']}[clip={rr['Kp_clipped_0p02']}{fl},Don={rr['Kp_Donnan_Boltzmann_pred']},fc40={rr['f_core40']:.3f}]")
        print("  " + " | ".join(pp))

    print("\n=== SUITE P27C: 3LL8 PP2B-AKAP79 EXPLICIT-WATER MD DIGEST ===")
    for m in md_job_summaries:
        print(f"  {m['job_id']}: maxBond={m['max_seq_CA_bond_A']}A | PP2B_RMSD={m['rmsd_pp2b_core_eq_A']}A | AKAP_L-RMSD={m['lrmsd_akap_in_groove_eq_A']}A | AKAP_RMSF_groove={m['rmsf_akap_all_4_14_groove_A']}A (5-11:{m['rmsf_akap_core_5_11_groove_A']}A, N4-6:{m['rmsf_akap_nterm_4_6_groove_A']}A, C11-14:{m['rmsf_akap_cterm_11_14_groove_A']}A) | Cont6.5={m['contacts_CA_6p5A_eq']} | Cont8.0={m['contacts_CA_8p0A_eq']} | P5_dmin={m['min_dist_P5_pocket_A']} | I8_dmin={m['min_dist_I8_pocket_A']} | T11_dmin={m['min_dist_T11_pocket_A']}")
    print("\n--- P27C Two-Sample Stats (AxxAxA vs WT) ---")
    for sr in md_stat_rows:
        print(f"  {sr['metric']:32s}: WT={sr['wt_mean']:.3f}+/-{sr['wt_sem']:.3f} vs Mut={sr['mut_mean']:.3f}+/-{sr['mut_sem']:.3f} | diff={sr['delta_mut_minus_wt']:+.3f} | p_welch={sr['p_welch']:.4f} | g={sr['hedges_g']:+.2f}")
    print("\n--- P27C AKAP79 Per-Residue Stats (E4..E14 = AKAP79 336..346) ---")
    for pr in per_res_e_rows:
        print(f"  E{pr['res_num']:2d} (AKAP79 {pr['akap79_human_res']}) {pr['wt_res']}->{pr['mut_res']}: RMSF_groove WT={pr['rmsf_groove_wt_mean_A']:.3f}+/-{pr['rmsf_groove_wt_sem_A']:.3f} vs Mut={pr['rmsf_groove_mut_mean_A']:.3f}+/-{pr['rmsf_groove_mut_sem_A']:.3f} (p={pr['rmsf_p_welch']:.4f}, g={pr['rmsf_hedges_g']:+.2f}) | dmin WT={pr['dmin_wt_mean_A']:.3f} vs Mut={pr['dmin_mut_mean_A']:.3f} (p={pr['dmin_p_welch']:.4f})")


if __name__ == "__main__":
    main()
