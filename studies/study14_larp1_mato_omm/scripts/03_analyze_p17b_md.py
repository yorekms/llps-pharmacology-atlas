#!/usr/bin/env python3
"""Full CPU-only re-unwrapping, domain analysis, contact audit, and statistical testing of Suite P17B (12 All-Atom MD jobs)."""
import os
os.environ["CUDA_VISIBLE_DEVICES"] = ""

import itertools
import json
import math
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(r"Z:\Matt\Sim_P17_LARP1_MATOs_and_OMM_ContactSites")
RES = ROOT / "results"
OUT_ROOT = Path(r"Z:\Matt\Sim_P17_LARP1_MATOs_Analysis_Results")
TABLES_DIR = OUT_ROOT / "tables"
TABLES_DIR.mkdir(parents=True, exist_ok=True)

MANIFEST = json.loads((ROOT / "p17_manifest.json").read_text(encoding="utf-8"))

def read_pdb_ca(pdb_path: Path):
    coords, resids, chains, resnames = [], [], [], []
    for line in pdb_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if line.startswith("ATOM  ") and line[12:16].strip() == "CA":
            chains.append(line[21])
            resids.append(int(line[22:26]))
            resnames.append(line[17:20].strip())
            coords.append([float(line[30:38]) / 10.0, float(line[38:46]) / 10.0, float(line[46:54]) / 10.0])
    return np.asarray(coords, dtype=np.float64), np.asarray(resids, dtype=int), np.asarray(chains), np.asarray(resnames)

def kabsch_rmsd(P: np.ndarray, Q: np.ndarray):
    Pc = P - P.mean(axis=0)
    Qc = Q - Q.mean(axis=0)
    U, _, Vt = np.linalg.svd(Pc.T @ Qc)
    d = np.linalg.det(Vt.T @ U.T)
    R = Vt.T @ np.diag([1.0, 1.0, 1.0 if d >= 0 else -1.0]) @ U.T
    P_rot = Pc @ R.T
    return float(np.sqrt(np.mean(np.sum((P_rot - Qc) ** 2, axis=1)))), P_rot

def calc_rg(xyz: np.ndarray) -> float:
    c = xyz - xyz.mean(axis=0)
    return float(np.sqrt(np.mean(np.sum(c ** 2, axis=1))))

def unwrap_segments_exact(ca_nm: np.ndarray, box_nm: np.ndarray, ca_res: np.ndarray, ca_ch: np.ndarray, crystal_ca_nm: np.ndarray):
    out = ca_nm.astype(np.float64).copy()
    n_fr, n_ca, _ = out.shape
    breaks = [0]
    for i in range(1, n_ca):
        if ca_ch[i] != ca_ch[i - 1] or (int(ca_res[i]) - int(ca_res[i - 1]) > 1):
            breaks.append(i)
    breaks.append(n_ca)
    seg_slices = [slice(breaks[j], breaks[j + 1]) for j in range(len(breaks) - 1)]

    # 1. Internal bond continuity per segment in every frame (exact triclinic min-image)
    for f in range(n_fr):
        H = box_nm[f].astype(np.float64)
        invH = np.linalg.inv(H)
        for sl in seg_slices:
            seg = out[f, sl]
            for k in range(1, len(seg)):
                dv = seg[k] - seg[k - 1]
                shift = np.round(dv @ invH)
                if np.any(shift != 0):
                    seg[k:] -= shift @ H
            out[f, sl] = seg

    # 2. Re-anchor segments s >= 1 to segment 0 at frame 0 using crystal relative COM
    H0 = box_nm[0].astype(np.float64)
    invH0 = np.linalg.inv(H0)
    com0_cryst = crystal_ca_nm[seg_slices[0]].mean(axis=0)
    com0_f0 = out[0, seg_slices[0]].mean(axis=0)
    for s_idx in range(1, len(seg_slices)):
        sl = seg_slices[s_idx]
        d_cryst = crystal_ca_nm[sl].mean(axis=0) - com0_cryst
        d_raw = out[0, sl].mean(axis=0) - com0_f0
        shift = np.round((d_raw - d_cryst) @ invH0)
        out[0, sl] -= shift @ H0

    # 3. Continuous time unwrapping per segment from f-1 -> f
    for f in range(1, n_fr):
        H = box_nm[f].astype(np.float64)
        invH = np.linalg.inv(H)
        for sl in seg_slices:
            d_com = out[f, sl].mean(axis=0) - out[f - 1, sl].mean(axis=0)
            shift = np.round(d_com @ invH)
            if np.any(shift != 0):
                out[f, sl] -= shift @ H

    return out, seg_slices

def min_image_pair_dist_A(ca_raw_nm: np.ndarray, box_nm: np.ndarray, i1: int, i2: int) -> np.ndarray:
    """Exact triclinic minimum-image pairwise distance in Angstroms across all frames."""
    n_fr = ca_raw_nm.shape[0]
    dists = np.empty(n_fr, dtype=np.float64)
    for f in range(n_fr):
        H = box_nm[f].astype(np.float64)
        invH = np.linalg.inv(H)
        dv = ca_raw_nm[f, i1].astype(np.float64) - ca_raw_nm[f, i2].astype(np.float64)
        frac = dv @ invH
        frac -= np.round(frac)
        dists[f] = float(np.linalg.norm(frac @ H) * 10.0)
    return dists

def compare_two_groups(x_mut: list[float], x_wt: list[float], name: str, metric: str):
    a = np.asarray(x_mut, dtype=float)
    b = np.asarray(x_wt, dtype=float)
    n1, n2 = len(a), len(b)
    m1, m2 = float(a.mean()), float(b.mean())
    sd1 = float(a.std(ddof=1)) if n1 > 1 else 0.0
    sd2 = float(b.std(ddof=1)) if n2 > 1 else 0.0
    diff = m1 - m2
    # Welch t-test
    t_w, p_w = stats.ttest_ind(a, b, equal_var=False)
    t_s, p_s = stats.ttest_ind(a, b, equal_var=True)
    # Mann-Whitney U exact
    try:
        u_stat, p_mwu = stats.mannwhitneyu(a, b, alternative="two-sided", method="exact")
    except Exception:
        u_stat, p_mwu = stats.mannwhitneyu(a, b, alternative="two-sided")
    # Exact two-sided permutation test
    pooled = np.concatenate([a, b])
    obs = abs(diff)
    n_ext, n_tot = 0, 0
    for comb in itertools.combinations(range(n1 + n2), n1):
        n_tot += 1
        idx = np.zeros(n1 + n2, dtype=bool)
        idx[list(comb)] = True
        if abs(pooled[idx].mean() - pooled[~idx].mean()) >= obs - 1e-12:
            n_ext += 1
    p_perm = n_ext / n_tot
    # Hedges' g (bias-corrected Cohen's d)
    df_pool = n1 + n2 - 2
    s_pool = math.sqrt(((n1 - 1) * sd1**2 + (n2 - 1) * sd2**2) / max(1, df_pool))
    d_cohen = diff / s_pool if s_pool > 1e-12 else 0.0
    J = 1.0 - 3.0 / max(1.0, (4.0 * df_pool - 1.0))
    g_hedges = d_cohen * J
    return {
        "comparison": name,
        "metric": metric,
        "n_mut": n1,
        "n_wt": n2,
        "mut_mean": round(m1, 3),
        "mut_SD": round(sd1, 3),
        "wt_mean": round(m2, 3),
        "wt_SD": round(sd2, 3),
        "delta_mut_minus_wt": round(diff, 3),
        "pct_change": round(100.0 * diff / max(1e-9, abs(m2)), 2),
        "welch_t": round(float(t_w), 3),
        "welch_p": round(float(p_w), 4),
        "student_p": round(float(p_s), 4),
        "mwu_exact_p": round(float(p_mwu), 4),
        "perm_exact_p": round(float(p_perm), 4),
        "cohens_d": round(float(d_cohen), 3),
        "hedges_g": round(float(g_hedges), 3),
    }

def compute_p17b():
    rows_5v4r = []
    rows_4bej = []
    traj_cache = {"5V4R": {}, "4BEJ": {}}

    # First identify native crystal contacts around G362 and A395 in 4BEJ WT rep1 solvated.pdb
    cryst_4bej_ca, cryst_4bej_res, _, cryst_4bej_rn = read_pdb_ca(RES / "P17B_07_4BEJ_DRP1_WT_rep1" / "solvated.pdb")
    idx_362 = int(np.where(cryst_4bej_res == 362)[0][0])
    idx_395 = int(np.where(cryst_4bej_res == 395)[0][0])
    d_from_362 = np.linalg.norm(cryst_4bej_ca - cryst_4bej_ca[idx_362], axis=1) * 10.0
    d_from_395 = np.linalg.norm(cryst_4bej_ca - cryst_4bej_ca[idx_395], axis=1) * 10.0
    contacts_362 = [(int(cryst_4bej_res[j]), str(cryst_4bej_rn[j]), float(d_from_362[j]))
                    for j in np.argsort(d_from_362) if abs(int(cryst_4bej_res[j]) - 362) >= 5 and d_from_362[j] <= 10.0]
    contacts_395 = [(int(cryst_4bej_res[j]), str(cryst_4bej_rn[j]), float(d_from_395[j]))
                    for j in np.argsort(d_from_395) if abs(int(cryst_4bej_res[j]) - 395) >= 5 and d_from_395[j] <= 10.0]
    print("4BEJ Native Crystal Contacts (|di|>=5, <=10 A) around G362:")
    for r, rn, dist in contacts_362[:12]:
        print(f"   362 -- {rn}{r}: {dist:.2f} A")
    print("4BEJ Native Crystal Contacts (|di|>=5, <=10 A) around A395:")
    for r, rn, dist in contacts_395[:12]:
        print(f"   395 -- {rn}{r}: {dist:.2f} A")

    # Select top cross-segment / inter-helix contacts around 362 and 395
    # Note: 362 is in seg1 (360-401); cross-segment contacts are residues outside 360-401!
    xseg_362 = [c for c in contacts_362 if not (360 <= c[0] <= 401)]
    xseg_395 = [c for c in contacts_395 if not (360 <= c[0] <= 401)]
    print("Cross-segment contacts of 362:", xseg_362[:8])
    print("Cross-segment contacts of 395:", xseg_395[:8])

    for job in MANIFEST["jobs"]:
        jid = job["job_id"]
        if not jid.startswith("P17B"):
            continue
        d = RES / jid
        rs = json.loads((d / "result_summary.json").read_text(encoding="utf-8"))
        z = np.load(d / "ca_trajectory.npz")
        ca_nm, box_nm, ca_res, ca_ch = z["ca_nm"], z["box_nm"], z["ca_res"], z["ca_ch"]
        cryst_ca, cryst_res, cryst_ch, cryst_rn = read_pdb_ca(d / "solvated.pdb")
        n_fr = ca_nm.shape[0]
        eq_start = n_fr // 2  # frame 75..150 = 7.5..15.0 ns
        t_ns = np.arange(n_fr) * 0.1  # 50,000 steps * 2 fs = 100 ps = 0.1 ns

        xyz_u, segs = unwrap_segments_exact(ca_nm, box_nm, ca_res, ca_ch, cryst_ca)

        if "5V4R" in jid:
            variant = "Y883A_R847E" if "Y883A" in jid else "WT"
            # Whole protein RMSD vs frame 0 and vs crystal
            rmsd_f0 = np.array([kabsch_rmsd(xyz_u[f], xyz_u[0])[0] * 10.0 for f in range(n_fr)])
            rmsd_cr = np.array([kabsch_rmsd(xyz_u[f], cryst_ca)[0] * 10.0 for f in range(n_fr)])
            # Equilibrated aligned coords for RMSF
            aligned_eq = np.array([kabsch_rmsd(xyz_u[f], xyz_u[0])[1] for f in range(eq_start, n_fr)])
            rmsf_A = np.sqrt(np.mean(np.sum((aligned_eq - aligned_eq.mean(axis=0)) ** 2, axis=2), axis=0)) * 10.0

            m_all = (ca_res >= 794) & (ca_res <= 945)
            m_cap = (ca_res >= 840) & (ca_res <= 930)
            # Key 5'TOP cap-binding pocket residues (Lahr et al. 2017 Nature Struct Mol Biol, 5V4R):
            # R847 (phosphate/cap), R879, Y883 (m7G stack), F884, E886 (m7G H-bond), K915, H919, Y922 (m7G sandwich!)
            pocket_res = [847, 879, 883, 884, 886, 915, 919, 922]
            m_pocket = np.isin(ca_res, pocket_res)

            def pdist(r1, r2):
                i1 = int(np.where(ca_res == r1)[0][0])
                i2 = int(np.where(ca_res == r2)[0][0])
                ts = np.linalg.norm(xyz_u[:, i1] - xyz_u[:, i2], axis=1) * 10.0
                cr = float(np.linalg.norm(cryst_ca[i1] - cryst_ca[i2]) * 10.0)
                return ts, cr

            l1_ts, l1_cr = pdist(847, 883)
            l2_ts, l2_cr = pdist(883, 922)
            l3_ts, l3_cr = pdist(847, 922)  # cross-pocket aperture
            l4_ts, l4_cr = pdist(879, 922)  # Arg879-Tyr922 groove width

            # Pocket Rg (equilibrated)
            rg_all_eq = float(np.mean([calc_rg(xyz_u[f]) * 10.0 for f in range(eq_start, n_fr)]))
            rg_pock_eq = float(np.mean([calc_rg(xyz_u[f, m_pocket]) * 10.0 for f in range(eq_start, n_fr)]))
            rg_pock_cr = calc_rg(cryst_ca[m_pocket]) * 10.0

            # Block SEM for latch1 & latch2 (5 blocks over eq half)
            l1_sem = float(np.std([b.mean() for b in np.array_split(l1_ts[eq_start:], 5)], ddof=1) / math.sqrt(5))
            l2_sem = float(np.std([b.mean() for b in np.array_split(l2_ts[eq_start:], 5)], ddof=1) / math.sqrt(5))

            rows_5v4r.append({
                "job_id": jid,
                "variant": variant,
                "n_solvated_atoms": rs["n_solvated_atoms"],
                "rmsd_eq_vs_f0_A": round(float(rmsd_f0[eq_start:].mean()), 3),
                "rmsd_eq_vs_crystal_A": round(float(rmsd_cr[eq_start:].mean()), 3),
                "rmsf_all_794_945_A": round(float(rmsf_A[m_all].mean()), 3),
                "rmsf_cap_840_930_A": round(float(rmsf_A[m_cap].mean()), 3),
                "rmsf_pocket8_A": round(float(rmsf_A[m_pocket].mean()), 3),
                "rmsf_res847_A": round(float(rmsf_A[ca_res == 847][0]), 3),
                "rmsf_res883_A": round(float(rmsf_A[ca_res == 883][0]), 3),
                "rmsf_res922_A": round(float(rmsf_A[ca_res == 922][0]), 3),
                "latch1_847_883_eq_A": round(float(l1_ts[eq_start:].mean()), 3),
                "latch1_SEM_A": round(l1_sem, 3),
                "latch1_crystal_A": round(l1_cr, 3),
                "latch2_883_922_eq_A": round(float(l2_ts[eq_start:].mean()), 3),
                "latch2_SEM_A": round(l2_sem, 3),
                "latch2_crystal_A": round(l2_cr, 3),
                "aperture_847_922_eq_A": round(float(l3_ts[eq_start:].mean()), 3),
                "groove_879_922_eq_A": round(float(l4_ts[eq_start:].mean()), 3),
                "Rg_all_eq_A": round(rg_all_eq, 3),
                "Rg_pocket8_eq_A": round(rg_pock_eq, 3),
                "Rg_pocket8_crystal_A": round(rg_pock_cr, 3),
            })

            traj_cache["5V4R"][jid] = {
                "variant": variant,
                "t_ns": t_ns.tolist(),
                "ca_res": ca_res.tolist(),
                "rmsd_cr_A": rmsd_cr.tolist(),
                "rmsf_A": rmsf_A.tolist(),
                "latch1_A": l1_ts.tolist(),
                "latch2_A": l2_ts.tolist(),
                "aperture_A": l3_ts.tolist(),
            }

        else:
            # 4BEJ DRP1 Stalk+BSE (P17B_07..12)
            if "G362D" in jid:
                variant = "G362D_Enceph"
            elif "A395D" in jid:
                variant = "A395D_Waterham"
            else:
                variant = "WT"

            # Define structural domains of 4BEJ (res 330-703):
            # seg0: 330-350 (BSE-Stalk hinge / alpha1N)
            # seg1: 360-401 (Stalk alpha1M-alpha1C: hosts G362 & A395, Interface-2/3!)
            # seg2: 408-449 (Stalk alpha2)
            # seg3: 454-507 (Stalk alpha3)
            # seg4_stalk: 616-674 (Stalk alpha4 / GED stalk)
            # seg4_bse:   675-703 (BSE alphaC C-terminal helix)
            # stalk_core: (330-507) + (616-674) -> intact 4-helix Stalk bundle excluding flexible BSE alphaC!
            m_seg0 = (ca_res >= 330) & (ca_res <= 350)
            m_seg1 = (ca_res >= 360) & (ca_res <= 401)
            m_seg2 = (ca_res >= 408) & (ca_res <= 449)
            m_seg3 = (ca_res >= 454) & (ca_res <= 507)
            m_stalk_a4 = (ca_res >= 616) & (ca_res <= 674)
            m_bse_ac = (ca_res >= 675) & (ca_res <= 703)
            m_stalk_core = m_seg0 | m_seg1 | m_seg2 | m_seg3 | m_stalk_a4
            m_r1 = (ca_res >= 350) & (ca_res <= 420)
            m_r2 = (ca_res >= 620) & (ca_res <= 695)
            m_g362_loc = (ca_res >= 360) & (ca_res <= 370)
            m_a395_loc = (ca_res >= 388) & (ca_res <= 401)

            rmsd_whole_cr = np.array([kabsch_rmsd(xyz_u[f], cryst_ca)[0] * 10.0 for f in range(n_fr)])
            rmsd_whole_f0 = np.array([kabsch_rmsd(xyz_u[f], xyz_u[0])[0] * 10.0 for f in range(n_fr)])
            rmsd_stalk_cr = np.array([kabsch_rmsd(xyz_u[f, m_stalk_core], cryst_ca[m_stalk_core])[0] * 10.0 for f in range(n_fr)])
            rmsd_seg1_cr = np.array([kabsch_rmsd(xyz_u[f, m_seg1], cryst_ca[m_seg1])[0] * 10.0 for f in range(n_fr)])
            rmsd_seg2_cr = np.array([kabsch_rmsd(xyz_u[f, m_seg2], cryst_ca[m_seg2])[0] * 10.0 for f in range(n_fr)])
            rmsd_seg3_cr = np.array([kabsch_rmsd(xyz_u[f, m_seg3], cryst_ca[m_seg3])[0] * 10.0 for f in range(n_fr)])
            rmsd_a4_cr = np.array([kabsch_rmsd(xyz_u[f, m_stalk_a4], cryst_ca[m_stalk_a4])[0] * 10.0 for f in range(n_fr)])
            rmsd_bse_cr = np.array([kabsch_rmsd(xyz_u[f, m_bse_ac], cryst_ca[m_bse_ac])[0] * 10.0 for f in range(n_fr)])

            # RMSF aligned on intact Stalk Core (330-507 + 616-674) so BSE hinge swing doesn't blur stalk RMSF!
            aligned_stalk = []
            aligned_whole = []
            for f in range(eq_start, n_fr):
                # Kabsch fit on stalk_core, apply transform to all atoms
                P = xyz_u[f, m_stalk_core]
                Q = cryst_ca[m_stalk_core]
                Pc = P - P.mean(axis=0)
                Qc = Q - Q.mean(axis=0)
                U, _, Vt = np.linalg.svd(Pc.T @ Qc)
                det = np.linalg.det(Vt.T @ U.T)
                R = Vt.T @ np.diag([1.0, 1.0, 1.0 if det >= 0 else -1.0]) @ U.T
                all_rot = (xyz_u[f] - P.mean(axis=0)) @ R.T
                aligned_stalk.append(all_rot)
                aligned_whole.append(kabsch_rmsd(xyz_u[f], cryst_ca)[1])
            aligned_stalk = np.asarray(aligned_stalk)
            aligned_whole = np.asarray(aligned_whole)
            rmsf_stalk_aligned = np.sqrt(np.mean(np.sum((aligned_stalk - aligned_stalk.mean(axis=0)) ** 2, axis=2), axis=0)) * 10.0
            rmsf_whole_aligned = np.sqrt(np.mean(np.sum((aligned_whole - aligned_whole.mean(axis=0)) ** 2, axis=2), axis=0)) * 10.0

            # Exact minimum-image AND re-unwrapped distances (verify agreement!)
            def pair_metrics(r1, r2):
                i1 = int(np.where(ca_res == r1)[0][0])
                i2 = int(np.where(ca_res == r2)[0][0])
                d_unw = np.linalg.norm(xyz_u[:, i1] - xyz_u[:, i2], axis=1) * 10.0
                d_mic = min_image_pair_dist_A(ca_nm, box_nm, i1, i2)
                d_cr = float(np.linalg.norm(cryst_ca[i1] - cryst_ca[i2]) * 10.0)
                max_diff = float(np.max(np.abs(d_unw - d_mic)))
                return d_unw, d_mic, d_cr, max_diff

            l1_unw, l1_mic, l1_cr, l1_chk = pair_metrics(362, 395)
            l2_unw, l2_mic, l2_cr, l2_chk = pair_metrics(362, 650)

            # Top native cross-segment contacts of 362 and 395!
            # Check top 3 cross-segment crystal contacts of 362 and 395
            c362_res = [r for r, _, _ in xseg_362[:4]]
            c395_res = [r for r, _, _ in xseg_395[:4]]
            c362_means, c362_crs = [], []
            c362_dict = {}
            for r_nb in c362_res:
                du, dm, dc, _ = pair_metrics(362, r_nb)
                c362_means.append(float(du[eq_start:].mean()))
                c362_crs.append(dc)
                c362_dict[f"d_362_{r_nb}_A"] = round(float(du[eq_start:].mean()), 3)
            c395_means, c395_crs = [], []
            c395_dict = {}
            for r_nb in c395_res:
                du, dm, dc, _ = pair_metrics(395, r_nb)
                c395_means.append(float(du[eq_start:].mean()))
                c395_crs.append(dc)
                c395_dict[f"d_395_{r_nb}_A"] = round(float(du[eq_start:].mean()), 3)

            # Also check inter-segment junction continuity (max jump in 350-360, 401-408, 449-454)
            j1, _, j1_cr, _ = pair_metrics(350, 360)
            j2, _, j2_cr, _ = pair_metrics(401, 408)
            j3, _, j3_cr, _ = pair_metrics(449, 454)

            # Verify Stalk Core Rg
            rg_stalk = float(np.mean([calc_rg(xyz_u[f, m_stalk_core]) * 10.0 for f in range(eq_start, n_fr)]))

            row4 = {
                "job_id": jid,
                "variant": variant,
                "n_solvated_atoms": rs["n_solvated_atoms"],
                "live_csv_corrupted_RMSD_A": rs["unwrapped_rmsd_eq_A"],
                "live_csv_corrupted_latch2_A": rs["latch2_dist_A"],
                "f0_vs_crystal_RMSD_A": round(float(rmsd_whole_cr[0]), 3),
                "pbc_corr_whole_RMSD_eq_A": round(float(rmsd_whole_cr[eq_start:].mean()), 3),
                "pbc_corr_stalk_core_RMSD_eq_A": round(float(rmsd_stalk_cr[eq_start:].mean()), 3),
                "seg1_360_401_RMSD_eq_A": round(float(rmsd_seg1_cr[eq_start:].mean()), 3),
                "seg2_408_449_RMSD_eq_A": round(float(rmsd_seg2_cr[eq_start:].mean()), 3),
                "seg3_454_507_RMSD_eq_A": round(float(rmsd_seg3_cr[eq_start:].mean()), 3),
                "stalk_a4_616_674_RMSD_eq_A": round(float(rmsd_a4_cr[eq_start:].mean()), 3),
                "bse_aC_675_703_RMSD_eq_A": round(float(rmsd_bse_cr[eq_start:].mean()), 3),
                "rmsf_stalk_r1_350_420_A": round(float(rmsf_stalk_aligned[m_r1].mean()), 3),
                "rmsf_stalk_a4_616_674_A": round(float(rmsf_stalk_aligned[m_stalk_a4].mean()), 3),
                "rmsf_bse_aC_675_703_A": round(float(rmsf_stalk_aligned[m_bse_ac].mean()), 3),
                "rmsf_G362_local_360_370_A": round(float(rmsf_stalk_aligned[m_g362_loc].mean()), 3),
                "rmsf_A395_local_388_401_A": round(float(rmsf_stalk_aligned[m_a395_loc].mean()), 3),
                "latch1_362_395_eq_A": round(float(l1_unw[eq_start:].mean()), 3),
                "latch1_crystal_A": round(l1_cr, 3),
                "latch2_362_650_pbc_corr_eq_A": round(float(l2_unw[eq_start:].mean()), 3),
                "latch2_crystal_A": round(l2_cr, 3),
                "latch2_unw_vs_mic_maxerr_A": round(l2_chk, 5),
                "mean_xseg_362_contacts_A": round(float(np.mean(c362_means)), 3),
                "mean_xseg_362_crystal_A": round(float(np.mean(c362_crs)), 3),
                "mean_xseg_395_contacts_A": round(float(np.mean(c395_means)), 3),
                "mean_xseg_395_crystal_A": round(float(np.mean(c395_crs)), 3),
                "Rg_stalk_core_eq_A": round(rg_stalk, 3),
                "junc_350_360_eq_A": round(float(j1[eq_start:].mean()), 2),
                "junc_401_408_eq_A": round(float(j2[eq_start:].mean()), 2),
                "junc_449_454_eq_A": round(float(j3[eq_start:].mean()), 2),
                **c362_dict,
                **c395_dict,
            }
            rows_4bej.append(row4)

            traj_cache["4BEJ"][jid] = {
                "variant": variant,
                "t_ns": t_ns.tolist(),
                "ca_res": ca_res.tolist(),
                "rmsd_whole_cr_A": rmsd_whole_cr.tolist(),
                "rmsd_stalk_cr_A": rmsd_stalk_cr.tolist(),
                "rmsd_seg1_cr_A": rmsd_seg1_cr.tolist(),
                "rmsf_stalk_A": rmsf_stalk_aligned.tolist(),
                "latch1_362_395_A": l1_unw.tolist(),
                "latch2_362_650_A": l2_unw.tolist(),
                "live_corrupted_rmsd_A": rs["unwrapped_rmsd_eq_A"],
                "live_corrupted_latch2_A": rs["latch2_dist_A"],
            }

    df_5v4r = pd.DataFrame(rows_5v4r).sort_values(["variant", "job_id"])
    df_4bej = pd.DataFrame(rows_4bej).sort_values(["variant", "job_id"])

    # --- Statistical Hypothesis Audit Table (Table 7) ---
    stat_rows = []
    # 5V4R Y883A/R847E vs WT (n=3 vs n=3)
    wt5 = df_5v4r[df_5v4r["variant"] == "WT"]
    mut5 = df_5v4r[df_5v4r["variant"] == "Y883A_R847E"]
    for col in [
        "latch1_847_883_eq_A", "latch2_883_922_eq_A", "aperture_847_922_eq_A",
        "groove_879_922_eq_A", "rmsf_all_794_945_A", "rmsf_cap_840_930_A",
        "rmsf_pocket8_A", "rmsf_res883_A", "rmsd_eq_vs_crystal_A", "Rg_pocket8_eq_A"
    ]:
        stat_rows.append(compare_two_groups(mut5[col].tolist(), wt5[col].tolist(), "5V4R_Y883A_R847E_vs_WT", col))

    # 4BEJ G362D vs WT and A395D vs WT (n=2 vs n=2)
    wt4 = df_4bej[df_4bej["variant"] == "WT"]
    g362 = df_4bej[df_4bej["variant"] == "G362D_Enceph"]
    a395 = df_4bej[df_4bej["variant"] == "A395D_Waterham"]
    for col in [
        "latch2_362_650_pbc_corr_eq_A", "latch1_362_395_eq_A", "pbc_corr_stalk_core_RMSD_eq_A",
        "seg1_360_401_RMSD_eq_A", "rmsf_G362_local_360_370_A", "rmsf_A395_local_388_401_A",
        "mean_xseg_362_contacts_A", "mean_xseg_395_contacts_A"
    ]:
        stat_rows.append(compare_two_groups(g362[col].tolist(), wt4[col].tolist(), "4BEJ_G362D_Enceph_vs_WT", col))
        stat_rows.append(compare_two_groups(a395[col].tolist(), wt4[col].tolist(), "4BEJ_A395D_Waterham_vs_WT", col))

    # Also add key Suite P17A comparisons (paired slab+disp n=2 vs n=2) from Table1!
    df_p17a = pd.read_csv(TABLES_DIR / "Table1_P17A_CG_Master_All20.csv")
    mato_kp = df_p17a[df_p17a["job_id"].str.contains("P17A_03|P17A_04")]["Kp_focal_center"].tolist()
    apo_kp = df_p17a[df_p17a["job_id"].str.contains("P17A_01|P17A_02")]["Kp_focal_center"].tolist()
    p6s_kp = df_p17a[df_p17a["job_id"].str.contains("P17A_05|P17A_06")]["Kp_focal_center"].tolist()
    rgq_kp = df_p17a[df_p17a["job_id"].str.contains("P17A_07|P17A_08")]["Kp_focal_center"].tolist()
    hs_kp = df_p17a[df_p17a["job_id"].str.contains("P17A_17|P17A_18")]["Kp_focal_center"].tolist()

    mato_cdil = df_p17a[df_p17a["job_id"].str.contains("P17A_03|P17A_04")]["c_dil_raw_focal_mg_mL"].tolist()
    apo_cdil = df_p17a[df_p17a["job_id"].str.contains("P17A_01|P17A_02")]["c_dil_raw_focal_mg_mL"].tolist()
    p6s_cdil = df_p17a[df_p17a["job_id"].str.contains("P17A_05|P17A_06")]["c_dil_raw_focal_mg_mL"].tolist()
    rgq_cdil = df_p17a[df_p17a["job_id"].str.contains("P17A_07|P17A_08")]["c_dil_raw_focal_mg_mL"].tolist()

    stat_rows.append(compare_two_groups(mato_kp, apo_kp, "P17A_MATO_vs_Apo", "Kp_focal"))
    stat_rows.append(compare_two_groups(mato_cdil, apo_cdil, "P17A_MATO_vs_Apo", "c_dil_raw_mg_mL"))
    stat_rows.append(compare_two_groups(p6s_kp, mato_kp, "P17A_mTOR_6pS_vs_MATO", "Kp_focal"))
    stat_rows.append(compare_two_groups(p6s_cdil, mato_cdil, "P17A_mTOR_6pS_vs_MATO", "c_dil_raw_mg_mL"))
    stat_rows.append(compare_two_groups(rgq_kp, mato_kp, "P17A_RG2Q_KillSwitch_vs_MATO", "Kp_focal"))
    stat_rows.append(compare_two_groups(rgq_cdil, mato_cdil, "P17A_RG2Q_KillSwitch_vs_MATO", "c_dil_raw_mg_mL"))
    stat_rows.append(compare_two_groups(hs_kp, mato_kp, "P17A_HighSalt300mM_vs_MATO", "Kp_focal"))

    df_stats = pd.DataFrame(stat_rows)

    df_5v4r.to_csv(TABLES_DIR / "Table5_P17B_5V4R_LARP1_DM15_MD_Audit.csv", index=False)
    df_4bej.to_csv(TABLES_DIR / "Table6_P17B_4BEJ_DRP1_PBC_Corrected_MD.csv", index=False)
    df_stats.to_csv(TABLES_DIR / "Table7_Statistical_Hypothesis_Audit.csv", index=False)
    (TABLES_DIR / "p17b_traj_cache.json").write_text(json.dumps(traj_cache), encoding="utf-8")

    print("\n=== TABLE 5: 5V4R LARP1 DM15 MD AUDIT ===")
    print(df_5v4r[["job_id", "variant", "rmsd_eq_vs_crystal_A", "rmsf_cap_840_930_A", "rmsf_pocket8_A", "latch1_847_883_eq_A", "latch2_883_922_eq_A", "aperture_847_922_eq_A", "Rg_pocket8_eq_A"]].to_string(index=False))

    print("\n=== TABLE 6: 4BEJ DRP1 PBC-CORRECTED MD AUDIT ===")
    print(df_4bej[["job_id", "variant", "live_csv_corrupted_RMSD_A", "pbc_corr_whole_RMSD_eq_A", "pbc_corr_stalk_core_RMSD_eq_A", "seg1_360_401_RMSD_eq_A", "stalk_a4_616_674_RMSD_eq_A", "bse_aC_675_703_RMSD_eq_A", "latch1_362_395_eq_A", "latch2_362_650_pbc_corr_eq_A", "mean_xseg_362_contacts_A", "mean_xseg_395_contacts_A"]].to_string(index=False))

    print("\n=== TABLE 7: STATISTICAL HYPOTHESIS AUDIT ===")
    print(df_stats[["comparison", "metric", "mut_mean", "mut_SD", "wt_mean", "wt_SD", "delta_mut_minus_wt", "welch_p", "mwu_exact_p", "hedges_g"]].to_string(index=False))

if __name__ == "__main__":
    compute_p17b()
