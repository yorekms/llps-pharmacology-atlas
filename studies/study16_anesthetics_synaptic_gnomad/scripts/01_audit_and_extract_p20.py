#!/usr/bin/env python3
"""
CPU-Only Comprehensive Audit & Deep Physics Extraction for Sim_P20
(General Anesthetics x Synaptic Condensates & gnomAD Ancestry Pharmacogenomics)
"""
import os
os.environ["CUDA_VISIBLE_DEVICES"] = ""

import json
import math
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

DATA_ROOT = Path(r"Z:\Matt\Sim_P20_Anesthetics_Synaptic_Condensates_gnomAD")
RESULTS_DIR = DATA_ROOT / "results"
MANIFEST_PATH = DATA_ROOT / "p20_manifest.json"
LIVE_CSV_PATH = DATA_ROOT / "LIVE_SIM_P20_ANESTHETICS_SUMMARY.csv"
OUT_ROOT = Path(r"Z:\Matt\Sim_P20_Anesthetics_Analysis_Results")
OUT_TABLES = OUT_ROOT / "tables"
OUT_CACHE = OUT_ROOT / "cache"
OUT_TABLES.mkdir(parents=True, exist_ok=True)
OUT_CACHE.mkdir(parents=True, exist_ok=True)

R_KJ = 8.314462618e-3  # kJ/(mol*K)
KCAL_PER_KJ = 1.0 / 4.184
TEMP_K = 310.15
RT_KJ = R_KJ * TEMP_K
RT_KCAL = RT_KJ * KCAL_PER_KJ

CALVADOS2_AA = {
    "A": (0.504, 0.337, 71.08, None), "R": (0.656, 0.730, 156.19, None), "N": (0.568, 0.371, 114.10, None),
    "D": (0.558, 0.092, 115.09, None), "C": (0.548, 0.562, 103.14, None), "Q": (0.602, 0.393, 128.13, None),
    "E": (0.592, 0.071, 129.12, None), "G": (0.450, 0.706, 57.05, None), "H": (0.608, 0.409, 137.14, None),
    "I": (0.618, 0.513, 113.16, None), "L": (0.618, 0.555, 113.16, None), "K": (0.636, 0.138, 128.17, None),
    "M": (0.618, 0.517, 131.20, None), "F": (0.636, 0.891, 147.18, None), "P": (0.556, 0.347, 97.12, None),
    "S": (0.518, 0.447, 87.08, None), "T": (0.562, 0.267, 101.11, None), "W": (0.678, 0.993, 186.21, None),
    "Y": (0.646, 0.951, 163.18, None), "V": (0.586, 0.293, 99.13, None), "p": (0.560, 0.200, 167.08, None),
    "f": (0.560, 0.860, 89.1, 0.0),
    "i": (0.540, 0.680, 92.2, 0.0),
    "v": (0.550, 0.650, 100.0, 0.0),
    "k": (0.570, 0.660, 118.9, +0.5),
    "e": (0.580, 0.780, 122.1, 0.0),
    "l": (0.570, 0.540, 117.2, +0.5),
}


def residue_charge_hh(aa: str, ph: float = 7.4) -> float:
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


def seq_biophysics(seq: str, ph: float = 7.4) -> dict:
    n = len(seq)
    qs = np.array([residue_charge_hh(a, ph) for a in seq], dtype=float)
    lams = np.array([CALVADOS2_AA[a][1] for a in seq], dtype=float)
    sigs = np.array([CALVADOS2_AA[a][0] for a in seq], dtype=float)
    mw = sum(CALVADOS2_AA[a][2] for a in seq)
    net_q = float(np.sum(qs))
    if n >= 10:
        # terminal +0.5 / -0.5 cancel out in net charge
        pass
    fcr = float(np.mean(np.abs(qs)))
    ncpr = net_q / n
    arom = sum(a in "FWY" for a in seq) / n
    pos_f = sum(a in "KR" for a in seq) / n
    neg_f = sum(a in "DE" for a in seq) / n
    return {
        "len": n,
        "MW_Da": round(mw, 2),
        "net_Q_pH74": round(net_q, 3),
        "NCPR": round(ncpr, 4),
        "FCR": round(fcr, 4),
        "f_arom": round(arom, 4),
        "f_pos": round(pos_f, 4),
        "f_neg": round(neg_f, 4),
        "mean_lambda": round(float(np.mean(lams)), 4),
        "sum_lambda": round(float(np.sum(lams)), 3),
        "mean_sigma_nm": round(float(np.mean(sigs)), 4),
    }


def _unwrap_segmentwise(xyz_raw: np.ndarray, box_raw: np.ndarray, seg_ids: np.ndarray) -> np.ndarray:
    out = xyz_raw.astype(np.float64).copy()
    n_frames = out.shape[0]
    segs = list(dict.fromkeys(seg_ids.tolist()))
    for sg in segs:
        idx = np.where(seg_ids == sg)[0]
        if idx.size == 0:
            continue
        for f in range(1, n_frames):
            b = box_raw[f].astype(np.float64)
            inv_b = np.linalg.inv(b)
            d_com = np.mean(out[f, idx], axis=0) - np.mean(out[f - 1, idx], axis=0)
            out[f, idx] -= np.round(d_com @ inv_b) @ b
    if len(segs) > 1:
        idx0 = np.where(seg_ids == segs[0])[0]
        for sg in segs[1:]:
            idx = np.where(seg_ids == sg)[0]
            for f in range(n_frames):
                b = box_raw[f].astype(np.float64)
                inv_b = np.linalg.inv(b)
                d_com = np.mean(out[f, idx], axis=0) - np.mean(out[f, idx0], axis=0)
                out[f, idx] -= np.round(d_com @ inv_b) @ b
    return out


def _kabsch_rmsd(P: np.ndarray, Q: np.ndarray) -> tuple[float, np.ndarray]:
    Pc, Qc = P - P.mean(axis=0), Q - Q.mean(axis=0)
    U, _, Vt = np.linalg.svd(Pc.T @ Qc)
    d = np.linalg.det(Vt.T @ U.T)
    R = Vt.T @ np.diag([1.0, 1.0, 1.0 if d >= 0 else -1.0]) @ U.T
    P_rot = Pc @ R.T
    return float(np.sqrt(np.mean(np.sum((P_rot - Qc) ** 2, axis=1)))), P_rot


def two_group_stats(x, y):
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    n1, n2 = len(x), len(y)
    m1, m2 = float(np.mean(x)), float(np.mean(y))
    s1, s2 = float(np.std(x, ddof=1)), float(np.std(y, ddof=1))
    sem1, sem2 = s1 / math.sqrt(n1), s2 / math.sqrt(n2)
    diff = m2 - m1
    # Welch t-test
    t_w, p_w = stats.ttest_ind(y, x, equal_var=False)
    # Welch-Satterthwaite df
    v1, v2 = s1**2 / n1, s2**2 / n2
    df_w = (v1 + v2)**2 / (v1**2 / (n1 - 1) + v2**2 / (n2 - 1)) if (v1 + v2) > 0 else n1 + n2 - 2
    se_diff = math.sqrt(v1 + v2)
    t_crit = float(stats.t.ppf(0.975, df_w))
    ci_lo, ci_hi = diff - t_crit * se_diff, diff + t_crit * se_diff
    # Student t-test
    t_s, p_s = stats.ttest_ind(y, x, equal_var=True)
    # Exact Mann-Whitney U
    u_stat, p_mwu = stats.mannwhitneyu(y, x, alternative="two-sided", method="exact")
    # Pooled SD, Cohen's d, Hedges' g
    sp = math.sqrt(((n1 - 1) * s1**2 + (n2 - 1) * s2**2) / (n1 + n2 - 2))
    cohen_d = diff / sp if sp > 0 else 0.0
    J = 1.0 - 3.0 / (4.0 * (n1 + n2 - 2) - 1.0)
    hedges_g = cohen_d * J
    return {
        "n1": n1, "n2": n2,
        "mean1": m1, "sd1": s1, "sem1": sem1,
        "mean2": m2, "sd2": s2, "sem2": sem2,
        "diff": diff, "pct_change": 100.0 * diff / m1 if abs(m1) > 1e-12 else np.nan,
        "ci95_lo": ci_lo, "ci95_hi": ci_hi,
        "welch_t": float(t_w), "welch_df": float(df_w), "welch_p": float(p_w),
        "student_t": float(t_s), "student_p": float(p_s),
        "mwu_U": float(u_stat), "mwu_p_exact": float(p_mwu),
        "cohen_d": float(cohen_d), "hedges_g": float(hedges_g),
    }


def main():
    manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    live_df = pd.read_csv(LIVE_CSV_PATH)
    print(f"Manifest jobs: {len(manifest['jobs'])} | Live CSV rows: {len(live_df)}")
    print(f"Live CSV statuses: {live_df['status'].value_counts().to_dict()}")

    # 1. Sequence biophysics audit
    print("\n=== SEQUENCE & PHARMACOPHORE BIOPHYSICS AUDIT ===")
    seen_comp = {}
    for j in manifest["jobs"]:
        if j["engine"] == "calvados2_slab_cg":
            for c in j["params"]["components"]:
                key = (c["name"], c["sequence"])
                if key not in seen_comp:
                    seen_comp[key] = seq_biophysics(c["sequence"], j["params"].get("pH", 7.4))
    seq_rows = []
    for (nm, sq), props in seen_comp.items():
        seq_rows.append({"species": nm, **props, "seq_preview": sq[:30] + ("..." if len(sq) > 30 else "")})
    seq_df = pd.DataFrame(seq_rows)
    print(seq_df.to_string(index=False))

    # Verify exact point mutations between WT and variant sequences in manifest
    print("\n=== EXACT MANIFEST VARIANT MUTATION VERIFICATION ===")
    def diff_seq(nm1, nm2, offset):
        s1 = [sq for (n, sq) in seen_comp if n == nm1][0]
        s2 = [sq for (n, sq) in seen_comp if n == nm2][0]
        diffs = [(i + 1, i + offset, a, b, CALVADOS2_AA[b][1] - CALVADOS2_AA[a][1],
                  residue_charge_hh(b) - residue_charge_hh(a))
                 for i, (a, b) in enumerate(zip(s1, s2)) if a != b]
        print(f"  {nm1} -> {nm2} (len {len(s1)} vs {len(s2)}): {diffs}")
    diff_seq("SYN1", "SYN1_T567A", 416)
    diff_seq("SYN1", "SYN1_H433Y", 416)
    diff_seq("SynGAP1", "SynGAP1_EAS", 990)
    diff_seq("PSD95", "PSD95_H267R", 240)
    diff_seq("GPHN", "GPHN_N298S", 180)

    # 2. Deep audit of ALL 24 CG jobs (P20A + P20C)
    print("\n=== DEEP CG PROFILE AUDIT (P20A + P20C, 24 JOBS) ===")
    cg_records = []
    cg_profiles_cache = {}
    for j in manifest["jobs"]:
        if j["engine"] != "calvados2_slab_cg":
            continue
        jid = j["job_id"]
        d = RESULTS_DIR / jid
        rs = json.loads((d / "result_summary.json").read_text(encoding="utf-8"))
        npz = np.load(d / "species_z_profiles.npz")
        lz = float(npz["lz_nm"])
        comps = j["params"]["components"]
        sp_names = [c["name"] for c in comps]
        n_mols = {c["name"]: c["n_molecules"] for c in comps}
        scaf = j["params"]["scaffold_species"]
        focal = j["params"]["focal_species"]

        # Extract equilibrated half (frames 50..99, i.e., 15-30 ns)
        n_frames = npz[sp_names[0]].shape[0]
        z_bins = npz[sp_names[0]].shape[1]
        eq_start = n_frames // 2
        z_centers = (np.arange(z_bins) + 0.5) * (lz / z_bins) - 0.5 * lz

        # Runner window definitions
        core_sl = slice(int(z_bins * 0.42), int(z_bins * 0.58))
        core40_sl = slice(int(z_bins * 0.30), int(z_bins * 0.70))
        dil_idx = np.r_[0:int(z_bins * 0.18), int(z_bins * 0.82):z_bins]

        # Build total protein profile (macros: len >= 10)
        prot_names = [c["name"] for c in comps if len(c["sequence"]) >= 10]
        drug_names = [c["name"] for c in comps if len(c["sequence"]) < 10]

        eq_profiles = {nm: npz[nm][eq_start:].astype(float) for nm in sp_names}
        all_profiles = {nm: npz[nm].astype(float) for nm in sp_names}
        mean_profiles = {nm: eq_profiles[nm].mean(axis=0) for nm in sp_names}
        sem_profiles = {nm: eq_profiles[nm].std(axis=0, ddof=1) / math.sqrt(len(eq_profiles[nm])) for nm in sp_names}
        tot_prot_eq = sum(eq_profiles[nm] for nm in prot_names)
        tot_prot_mean = tot_prot_eq.mean(axis=0)

        # Peak-centered shift based on total protein density peak (circular roll)
        peak_bin_prot = int(np.argmax(tot_prot_mean))
        target_bin = z_bins // 2
        shift_prot = target_bin - peak_bin_prot
        peak_bin_scaf = int(np.argmax(mean_profiles[scaf]))
        shift_scaf = target_bin - peak_bin_scaf

        # Compute scaffold-centered vs total-protein-peak-centered metrics
        rec = {
            "job_id": jid,
            "suite": j["suite"],
            "init_geometry": j["params"]["init_geometry"],
            "scaffold": scaf,
            "focal": focal,
            "proteins": "+".join(prot_names),
            "drug": drug_names[0] if drug_names else "None",
            "n_drug": n_mols[drug_names[0]] if drug_names else 0,
            "n_frames": n_frames,
            "lz_nm": lz,
            "debye_nm": rs["debye_length_nm"],
            "donnan_mV": rs["donnan_Vm_core_mV"],
            "elapsed_min": rs["elapsed_min"],
            "worker_id": rs.get("worker_id", ""),
            "r_coloc_runner": rs.get("r_coloc"),
            "peak_offset_scaf_nm": round((peak_bin_scaf - target_bin) * (lz / z_bins), 2),
            "peak_offset_prot_nm": round((peak_bin_prot - target_bin) * (lz / z_bins), 2),
        }

        # Per-species exact metrics (standard fixed window + 5-block SEM + peak-centered + interfacial)
        # Define protein-based zones on total-protein-peak-centered coordinates:
        tp_roll = np.roll(tot_prot_mean, shift_prot)
        # Also define scaffold-centered zones (original coordinates)
        # Core: [0.42, 0.58] = bins 33..45 (13 bins, ~15 nm)
        # Interface: flanking shoulders [0.24, 0.42) U (0.58, 0.76] = bins 19..32 & 46..60 (approx |z| in 8..24 nm)
        # Let's ALSO compute adaptive density-defined core/interface/dilute using scaffold or total protein excess!
        p_dil_tp = float(np.mean(tp_roll[dil_idx]))
        p_max_tp = float(np.max(tp_roll))
        p_exc = p_max_tp - p_dil_tp

        # Fixed geometric interface bands around center: |z| in [0.08*Lz, 0.24*Lz] -> bins [21..33) & [46..58)
        iface_sl_fixed = np.r_[int(z_bins * 0.26):int(z_bins * 0.42), int(z_bins * 0.58):int(z_bins * 0.74)]

        # Adaptive density-based zones on tp_roll (core: >60% excess, interface: 15%-60% excess, dilute: <15% excess)
        if p_exc > 5.0:
            norm_tp = (tp_roll - p_dil_tp) / p_exc
            core_adapt = norm_tp >= 0.60
            iface_adapt = (norm_tp >= 0.15) & (norm_tp < 0.60)
            dil_adapt = norm_tp < 0.15
        else:
            core_adapt = np.zeros(z_bins, dtype=bool); core_adapt[core_sl] = True
            iface_adapt = np.zeros(z_bins, dtype=bool); iface_adapt[iface_sl_fixed] = True
            dil_adapt = np.zeros(z_bins, dtype=bool); dil_adapt[dil_idx] = True

        rec["tot_prot_core_mgmL"] = round(float(np.mean(tot_prot_mean[core_sl])), 3)
        rec["tot_prot_dil_mgmL"] = round(float(np.mean(tot_prot_mean[dil_idx])), 3)
        rec["tot_prot_Kp"] = round(float(np.mean(tot_prot_mean[core_sl])) / max(0.02, float(np.mean(tot_prot_mean[dil_idx]))), 3)
        rec["tot_prot_peak_mgmL"] = round(p_max_tp, 3)

        # Pairwise correlations across all species
        if len(prot_names) >= 2:
            p0, p1 = mean_profiles[prot_names[0]], mean_profiles[prot_names[1]]
            rec["r_prot_prot"] = round(float(np.corrcoef(p0, p1)[0, 1]), 4)
            # Block-level r_prot_prot SEM
            blocks0 = np.array_split(eq_profiles[prot_names[0]], 5)
            blocks1 = np.array_split(eq_profiles[prot_names[1]], 5)
            br = [float(np.corrcoef(b0.mean(0), b1.mean(0))[0, 1]) for b0, b1 in zip(blocks0, blocks1)]
            rec["r_prot_prot_block_mean"] = round(float(np.mean(br)), 4)
            rec["r_prot_prot_block_SEM"] = round(float(np.std(br, ddof=1) / math.sqrt(len(br))), 4)
            rec["r_prot_prot_blocks"] = [round(v, 4) for v in br]
        else:
            rec["r_prot_prot"] = np.nan

        if drug_names:
            dn = drug_names[0]
            pdrug = mean_profiles[dn]
            rec["r_drug_scaf"] = round(float(np.corrcoef(mean_profiles[scaf], pdrug)[0, 1]), 4)
            rec["r_drug_totprot"] = round(float(np.corrcoef(tot_prot_mean, pdrug)[0, 1]), 4)
            if len(prot_names) >= 2:
                rec["r_drug_client"] = round(float(np.corrcoef(mean_profiles[prot_names[1]], pdrug)[0, 1]), 4)
            else:
                rec["r_drug_client"] = np.nan
            # Check correlation with |d(tot_prot)/dz| (interfacial gradient!)
            grad_tp = np.abs(np.gradient(tot_prot_mean))
            rec["r_drug_gradprot"] = round(float(np.corrcoef(grad_tp, pdrug)[0, 1]), 4)

        # Store species-specific metrics
        sp_detail = {}
        for nm in sp_names:
            arr = eq_profiles[nm]
            mp = mean_profiles[nm]
            mp_roll = np.roll(mp, shift_prot)
            blocks = np.array_split(arr, 5)
            c_core = float(np.mean(mp[core_sl]))
            c_dil = float(np.mean(mp[dil_idx]))
            kp = c_core / max(0.02, c_dil)
            b_kps = [float(np.mean(b[:, core_sl])) / max(0.02, float(np.mean(b[:, dil_idx]))) for b in blocks]
            b_cdils = [float(np.mean(b[:, dil_idx])) for b in blocks]
            kp_sem = float(np.std(b_kps, ddof=1) / math.sqrt(len(b_kps)))
            cdil_sem = float(np.std(b_cdils, ddof=1) / math.sqrt(len(b_cdils)))
            f40 = float(np.sum(mp[core40_sl]) / max(1e-8, np.sum(mp)))

            # Peak-centered (on total protein peak) core / interface / dilute
            c_core_pk = float(np.mean(mp_roll[core_sl]))
            c_iface_pk = float(np.mean(mp_roll[iface_sl_fixed]))
            c_dil_pk = float(np.mean(mp_roll[dil_idx]))
            kp_core_pk = c_core_pk / max(0.02, c_dil_pk)
            kp_iface_pk = c_iface_pk / max(0.02, c_dil_pk)

            # Adaptive zones
            c_core_ad = float(np.mean(mp_roll[core_adapt])) if np.any(core_adapt) else c_core_pk
            c_iface_ad = float(np.mean(mp_roll[iface_adapt])) if np.any(iface_adapt) else c_iface_pk
            c_dil_ad = float(np.mean(mp_roll[dil_adapt])) if np.any(dil_adapt) else c_dil_pk
            kp_core_ad = c_core_ad / max(0.02, c_dil_ad)
            kp_iface_ad = c_iface_ad / max(0.02, c_dil_ad)

            # Own-peak density & Kp (in case species formed its OWN droplet elsewhere!)
            own_pk_bin = int(np.argmax(mp))
            mp_own = np.roll(mp, target_bin - own_pk_bin)
            kp_own_peak = float(np.mean(mp_own[core_sl])) / max(0.02, float(np.mean(mp_own[dil_idx])))

            # Block SEM for peak-centered core & interface
            arr_roll = np.roll(arr, shift_prot, axis=1)
            b_roll = np.array_split(arr_roll, 5)
            b_kp_pk = [float(np.mean(b[:, core_sl])) / max(0.02, float(np.mean(b[:, dil_idx]))) for b in b_roll]
            b_kp_if = [float(np.mean(b[:, iface_sl_fixed])) / max(0.02, float(np.mean(b[:, dil_idx]))) for b in b_roll]
            b_kp_ad_c = [float(np.mean(b[:, core_adapt])) / max(0.02, float(np.mean(b[:, dil_adapt]))) for b in b_roll] if (np.any(core_adapt) and np.any(dil_adapt)) else b_kp_pk
            b_kp_ad_i = [float(np.mean(b[:, iface_adapt])) / max(0.02, float(np.mean(b[:, dil_adapt]))) for b in b_roll] if (np.any(iface_adapt) and np.any(dil_adapt)) else b_kp_if

            dG_core_kJ = -RT_KJ * math.log(max(1e-6, kp))
            dG_core_pk_kJ = -RT_KJ * math.log(max(1e-6, kp_core_pk))
            dG_iface_pk_kJ = -RT_KJ * math.log(max(1e-6, kp_iface_pk))

            # Time series of Kp across all 100 frames (for convergence check)
            kp_ts = np.mean(all_profiles[nm][:, core_sl], axis=1) / np.maximum(0.02, np.mean(all_profiles[nm][:, dil_idx], axis=1))

            sp_detail[nm] = {
                "c_core": round(c_core, 4), "c_dil": round(c_dil, 4), "c_dil_SEM": round(cdil_sem, 4),
                "Kp": round(kp, 4), "Kp_SEM": round(kp_sem, 4), "f_core40": round(f40, 4),
                "Kp_blocks": [round(v, 4) for v in b_kps],
                "cdil_blocks": [round(v, 4) for v in b_cdils],
                "Kp_core_pk": round(kp_core_pk, 4), "Kp_core_pk_SEM": round(float(np.std(b_kp_pk, ddof=1)/math.sqrt(5)), 4),
                "Kp_iface_pk": round(kp_iface_pk, 4), "Kp_iface_pk_SEM": round(float(np.std(b_kp_if, ddof=1)/math.sqrt(5)), 4),
                "Kp_core_ad": round(kp_core_ad, 4), "Kp_core_ad_SEM": round(float(np.std(b_kp_ad_c, ddof=1)/math.sqrt(5)), 4),
                "Kp_iface_ad": round(kp_iface_ad, 4), "Kp_iface_ad_SEM": round(float(np.std(b_kp_ad_i, ddof=1)/math.sqrt(5)), 4),
                "iface_to_core_pk": round(c_iface_pk / max(1e-6, c_core_pk), 4),
                "iface_to_core_ad": round(c_iface_ad / max(1e-6, c_core_ad), 4),
                "own_peak_z_nm": round((own_pk_bin - target_bin) * (lz / z_bins), 2),
                "Kp_own_peak": round(kp_own_peak, 4),
                "dG_core_kJ": round(dG_core_kJ, 4), "dG_core_kcal": round(dG_core_kJ * KCAL_PER_KJ, 4),
                "dG_core_pk_kJ": round(dG_core_pk_kJ, 4), "dG_core_pk_kcal": round(dG_core_pk_kJ * KCAL_PER_KJ, 4),
                "dG_iface_pk_kJ": round(dG_iface_pk_kJ, 4), "dG_iface_pk_kcal": round(dG_iface_pk_kJ * KCAL_PER_KJ, 4),
                "Kp_first_half_mean": round(float(np.mean(kp_ts[10:eq_start])), 4),
                "Kp_second_half_mean": round(float(np.mean(kp_ts[eq_start:])), 4),
            }

        rec["species_detail"] = sp_detail
        # Flatten scaffold, client, focal, drug into top-level for easy reading
        rec["Kp_scaffold"] = sp_detail[scaf]["Kp"]
        rec["Kp_scaffold_SEM"] = sp_detail[scaf]["Kp_SEM"]
        rec["c_dil_scaffold"] = sp_detail[scaf]["c_dil"]
        rec["Kp_focal"] = sp_detail[focal]["Kp"]
        rec["Kp_focal_SEM"] = sp_detail[focal]["Kp_SEM"]
        rec["c_dil_focal"] = sp_detail[focal]["c_dil"]
        rec["c_dil_focal_SEM"] = sp_detail[focal]["c_dil_SEM"]
        rec["f_core40_focal"] = sp_detail[focal]["f_core40"]
        rec["dG_focal_kJ"] = sp_detail[focal]["dG_core_kJ"]
        if len(prot_names) >= 2:
            cl = prot_names[1]
            rec["client_species"] = cl
            rec["Kp_client"] = sp_detail[cl]["Kp"]
            rec["Kp_client_SEM"] = sp_detail[cl]["Kp_SEM"]
            rec["c_dil_client"] = sp_detail[cl]["c_dil"]
            rec["Kp_client_own_peak"] = sp_detail[cl]["Kp_own_peak"]
            rec["client_own_peak_z_nm"] = sp_detail[cl]["own_peak_z_nm"]
        if drug_names:
            dn = drug_names[0]
            rec["Kp_drug_core"] = sp_detail[dn]["Kp"]
            rec["Kp_drug_core_SEM"] = sp_detail[dn]["Kp_SEM"]
            rec["Kp_drug_core_pk"] = sp_detail[dn]["Kp_core_pk"]
            rec["Kp_drug_iface_pk"] = sp_detail[dn]["Kp_iface_pk"]
            rec["Kp_drug_core_ad"] = sp_detail[dn]["Kp_core_ad"]
            rec["Kp_drug_iface_ad"] = sp_detail[dn]["Kp_iface_ad"]
            rec["drug_iface_to_core_pk"] = sp_detail[dn]["iface_to_core_pk"]
            rec["drug_iface_to_core_ad"] = sp_detail[dn]["iface_to_core_ad"]
            rec["dG_drug_core_kJ"] = sp_detail[dn]["dG_core_kJ"]
            rec["dG_drug_core_pk_kJ"] = sp_detail[dn]["dG_core_pk_kJ"]
            rec["dG_drug_iface_pk_kJ"] = sp_detail[dn]["dG_iface_pk_kJ"]

        cg_records.append(rec)
        cg_profiles_cache[jid] = {
            "z_nm": z_centers,
            "mean": mean_profiles,
            "sem": sem_profiles,
            "tot_prot_mean": tot_prot_mean,
            "charge_mean": npz["charge_e_nm3"][eq_start:].mean(axis=0),
            "shift_prot": shift_prot,
        }

    cg_df = pd.DataFrame([{k: v for k, v in r.items() if k not in ("species_detail", "r_prot_prot_blocks")} for r in cg_records])
    pd.set_option("display.max_columns", 30)
    pd.set_option("display.width", 220)
    cols_show = ["job_id", "Kp_scaffold", "Kp_focal", "Kp_focal_SEM", "c_dil_focal", "r_prot_prot",
                 "Kp_client", "Kp_client_own_peak", "client_own_peak_z_nm",
                 "Kp_drug_core", "Kp_drug_iface_pk", "r_drug_scaf", "r_drug_totprot", "r_drug_gradprot"]
    print(cg_df[[c for c in cols_show if c in cg_df.columns]].to_string(index=False))

    # Print detailed PSD95/SynGAP1 dose-response & GPHN/GABRA1 comparison
    print("\n=== DETAILED MULTI-COMPONENT BREAKDOWN (PSD95/SynGAP1 & GPHN/GABRA1) ===")
    for r in cg_records:
        if "PSD95" in r["job_id"] or "GPHN" in r["job_id"] or "SYN1" in r["job_id"]:
            sd = r["species_detail"]
            sp_str = " | ".join(
                f"{nm}: Kp={v['Kp']:.3f}+/-{v['Kp_SEM']:.3f} (cdil={v['c_dil']:.2f}, ownPk={v['Kp_own_peak']:.2f}@{v['own_peak_z_nm']:+.1f}nm, pkCore={v['Kp_core_pk']:.3f}, pkIf={v['Kp_iface_pk']:.3f})"
                for nm, v in sd.items()
            )
            print(f"{r['job_id']:<46} | r_pp={str(r.get('r_prot_prot')):<7} | {sp_str}")

    # 3. Deep Audit of ALL 12 All-Atom MD Jobs (Suite P20B)
    print("\n=== DEEP ALL-ATOM MD AUDIT (P20B, 12 JOBS, UNIFORM n=3) ===")
    md_records = []
    md_trajs = {}
    for j in manifest["jobs"]:
        if j["engine"] != "amber14_explicit_md":
            continue
        jid = j["job_id"]
        d = RESULTS_DIR / jid
        rs = json.loads((d / "result_summary.json").read_text(encoding="utf-8"))
        npz = np.load(d / "ca_trajectory.npz")
        ca_nm = npz["ca_nm"].astype(np.float64)
        box_nm = npz["box_nm"].astype(np.float64)
        ca_res = npz["ca_res"].astype(int)
        ca_ch = npz["ca_ch"]
        ca_seg = npz["ca_seg"].astype(int)

        xyz_u = _unwrap_segmentwise(ca_nm, box_nm, ca_seg)
        # Check max frame-to-frame jump after unwrapping (verify zero PBC artifacts!)
        step_dr = np.linalg.norm(np.diff(xyz_u, axis=0), axis=2) * 10.0  # Angstroms
        max_jump_A = float(np.max(step_dr))
        com_jumps_A = np.linalg.norm(np.diff(xyz_u.mean(axis=1), axis=0), axis=1) * 10.0
        max_com_jump_A = float(np.max(com_jumps_A))

        # Full RMSD(t) and Rg(t) across all 151 frames (0 to 15 ns, 0.1 ns/frame)
        n_f = len(xyz_u)
        eq_start = max(1, n_f // 2)  # frame 75..150 = 7.5-15.0 ns
        rmsds_all = np.zeros(n_f)
        aligned_all = np.zeros_like(xyz_u)
        rgs_all = np.zeros(n_f)
        for f in range(n_f):
            r_nm, p_rot = _kabsch_rmsd(xyz_u[f], xyz_u[0])
            rmsds_all[f] = r_nm * 10.0
            aligned_all[f] = p_rot
            c = xyz_u[f] - xyz_u[f].mean(axis=0)
            rgs_all[f] = math.sqrt(float(np.mean(np.sum(c**2, axis=1)))) * 10.0

        aligned_eq = aligned_all[eq_start:]
        rmsf_A = np.sqrt(np.mean(np.sum((aligned_eq - aligned_eq.mean(axis=0))**2, axis=2), axis=0)) * 10.0

        # Regions & latches
        p = j["params"]
        ch0 = p["keep_chains"][0]
        r1_lo, r1_hi = p["region1_res"]
        r2_lo, r2_hi = p["region2_res"]
        m1 = (ca_ch == ch0) & (ca_res >= r1_lo) & (ca_res <= r1_hi)
        m2 = (ca_ch == ch0) & (ca_res >= r2_lo) & (ca_res <= r2_hi)

        def latch_ts(pair):
            (c1, r1), (c2, r2) = pair
            i1 = np.where((ca_ch == c1) & (ca_res == r1))[0][0]
            i2 = np.where((ca_ch == c2) & (ca_res == r2))[0][0]
            return np.linalg.norm(xyz_u[:, i1, :] - xyz_u[:, i2, :], axis=1) * 10.0

        l1_ts = latch_ts(p["latch1_pair"])
        l2_ts = latch_ts(p["latch2_pair"])

        # Native contact fraction Q (CA-CA pairs < 8 A in frame 0, |i-j| >= 4)
        d0 = np.linalg.norm(xyz_u[0, :, None, :] - xyz_u[0, None, :, :], axis=2) * 10.0
        ii, jj = np.where((d0 < 8.0) & (np.abs(np.arange(len(ca_res))[:, None] - np.arange(len(ca_res))[None, :]) >= 4))
        nat_d0 = d0[ii, jj]
        q_eq_vals = []
        for f in range(eq_start, n_f):
            df_v = np.linalg.norm(xyz_u[f, ii] - xyz_u[f, jj], axis=1) * 10.0
            q_eq_vals.append(float(np.mean(df_v < 1.2 * nat_d0)))
        q_native_eq = float(np.mean(q_eq_vals))

        # Mean pairwise CA distance matrix in eq (for delta-distance map)
        # Keep memory light by computing mean over every 3rd eq frame
        dmat_eq = np.mean([np.linalg.norm(xyz_u[f, :, None, :] - xyz_u[f, None, :, :], axis=2) * 10.0
                           for f in range(eq_start, n_f, 3)], axis=0)

        system_id = "1PK8_SYN1_Cdom" if "1PK8" in jid else "2FU3_GPHN_Edom"
        cond_id = "WT" if "_WT_" in jid else ("K269A" if "K269A" in jid else "V720G")

        md_records.append({
            "job_id": jid,
            "system": system_id,
            "condition": cond_id,
            "n_atoms": rs["n_solvated_atoms"],
            "n_ca": len(ca_res),
            "n_frames": n_f,
            "n_segs": len(set(ca_seg.tolist())),
            "max_atom_jump_A": round(max_jump_A, 3),
            "max_com_jump_A": round(max_com_jump_A, 3),
            "rmsd_eq_A": round(float(np.mean(rmsds_all[eq_start:])), 4),
            "rmsd_eq_sd_A": round(float(np.std(rmsds_all[eq_start:], ddof=1)), 4),
            "rmsd_runner_A": rs["unwrapped_rmsd_eq_A"],
            "rg_eq_A": round(float(np.mean(rgs_all[eq_start:])), 4),
            "rg_eq_sd_A": round(float(np.std(rgs_all[eq_start:], ddof=1)), 4),
            "q_native_eq": round(q_native_eq, 4),
            "rmsf_all_mean_A": round(float(np.mean(rmsf_A)), 4),
            "rmsf_region1_A": round(float(np.mean(rmsf_A[m1])), 4),
            "rmsf_region2_A": round(float(np.mean(rmsf_A[m2])), 4),
            "latch1_eq_A": round(float(np.mean(l1_ts[eq_start:])), 4),
            "latch1_eq_sd_A": round(float(np.std(l1_ts[eq_start:], ddof=1)), 4),
            "latch2_eq_A": round(float(np.mean(l2_ts[eq_start:])), 4),
            "latch2_eq_sd_A": round(float(np.std(l2_ts[eq_start:], ddof=1)), 4),
            "elapsed_min": rs["elapsed_min"],
            "worker_id": rs.get("worker_id", ""),
        })
        md_trajs[jid] = {
            "ca_res": ca_res,
            "rmsds_all": rmsds_all,
            "rgs_all": rgs_all,
            "rmsf_A": rmsf_A,
            "l1_ts": l1_ts,
            "l2_ts": l2_ts,
            "dmat_eq": dmat_eq,
        }

    md_df = pd.DataFrame(md_records)
    print(md_df[["job_id", "n_atoms", "n_ca", "n_segs", "max_com_jump_A", "rmsd_eq_A", "rg_eq_A",
                 "q_native_eq", "rmsf_all_mean_A", "rmsf_region1_A", "rmsf_region2_A",
                 "latch1_eq_A", "latch2_eq_A"]].to_string(index=False))

    # Uniform n=3 Statistical Tests for P20B
    print("\n=== SUITE P20B UNIFORM n=3 STATISTICAL AUDIT ===")
    md_stats_rows = []
    for sys_id, wt_c, mut_c in [("1PK8_SYN1_Cdom", "WT", "K269A"), ("2FU3_GPHN_Edom", "WT", "V720G")]:
        sub_wt = md_df[(md_df["system"] == sys_id) & (md_df["condition"] == wt_c)]
        sub_mut = md_df[(md_df["system"] == sys_id) & (md_df["condition"] == mut_c)]
        for metric in ["rmsd_eq_A", "rg_eq_A", "q_native_eq", "rmsf_all_mean_A", "rmsf_region1_A", "rmsf_region2_A", "latch1_eq_A", "latch2_eq_A"]:
            st = two_group_stats(sub_wt[metric].values, sub_mut[metric].values)
            row = {"system": sys_id, "comparison": f"{mut_c} vs {wt_c}", "metric": metric, **st}
            md_stats_rows.append(row)
            print(f"  {sys_id} {metric:<16}: WT={st['mean1']:.3f}+/-{st['sd1']:.3f} -> {mut_c}={st['mean2']:.3f}+/-{st['sd2']:.3f} "
                  f"| diff={st['diff']:+.3f} ({st['pct_change']:+.1f}%) | Welch p={st['welch_p']:.4f} | MWU p={st['mwu_p_exact']:.3f} | g={st['hedges_g']:+.2f}")

        # Top per-residue RMSF shifts
        wt_jids = sub_wt["job_id"].tolist()
        mut_jids = sub_mut["job_id"].tolist()
        ca_res = md_trajs[wt_jids[0]]["ca_res"]
        rmsf_wt = np.mean([md_trajs[k]["rmsf_A"] for k in wt_jids], axis=0)
        rmsf_mut = np.mean([md_trajs[k]["rmsf_A"] for k in mut_jids], axis=0)
        drmsf = rmsf_mut - rmsf_wt
        top_inc = np.argsort(drmsf)[::-1][:8]
        top_dec = np.argsort(drmsf)[:8]
        print(f"  {sys_id} top +dRMSF residues: " + ", ".join(f"{ca_res[i]}({drmsf[i]:+.2f}A)" for i in top_inc))
        print(f"  {sys_id} top -dRMSF residues: " + ", ".join(f"{ca_res[i]}({drmsf[i]:+.2f}A)" for i in top_dec))

        # Top pairwise distance shifts (|i-j| >= 10)
        dmat_wt = np.mean([md_trajs[k]["dmat_eq"] for k in wt_jids], axis=0)
        dmat_mut = np.mean([md_trajs[k]["dmat_eq"] for k in mut_jids], axis=0)
        ddmat = dmat_mut - dmat_wt
        idx_mut_site = np.where(ca_res == (269 if "1PK8" in sys_id else 720))[0][0]
        # Mean distance change from mutation site to all other residues
        dd_from_mut = ddmat[idx_mut_site]
        print(f"  {sys_id} mean dDist from mut site {ca_res[idx_mut_site]}: {np.mean(dd_from_mut):+.3f} A "
              f"(max open: res {ca_res[np.argmax(dd_from_mut)]} {np.max(dd_from_mut):+.2f} A; "
              f"max close: res {ca_res[np.argmin(dd_from_mut)]} {np.min(dd_from_mut):+.2f} A)")

    # Save structured cache for downstream table & figure scripts
    np.savez_compressed(
        OUT_CACHE / "p20_extracted_cache.npz",
        cg_json=json.dumps(cg_records),
        md_json=json.dumps(md_records),
        md_stats_json=json.dumps(md_stats_rows),
        seq_json=seq_df.to_json(orient="records"),
    )
    # Also save profiles & trajectories separately
    prof_save = {}
    for jid, d in cg_profiles_cache.items():
        prof_save[f"{jid}__z_nm"] = d["z_nm"]
        prof_save[f"{jid}__tot_prot"] = d["tot_prot_mean"]
        prof_save[f"{jid}__charge"] = d["charge_mean"]
        prof_save[f"{jid}__shift_prot"] = np.array([d["shift_prot"]])
        for sp, arr in d["mean"].items():
            prof_save[f"{jid}__mean__{sp}"] = arr
            prof_save[f"{jid}__sem__{sp}"] = d["sem"][sp]
    np.savez_compressed(OUT_CACHE / "p20_cg_profiles.npz", **prof_save)

    md_save = {}
    for jid, d in md_trajs.items():
        md_save[f"{jid}__ca_res"] = d["ca_res"]
        md_save[f"{jid}__rmsds"] = d["rmsds_all"]
        md_save[f"{jid}__rgs"] = d["rgs_all"]
        md_save[f"{jid}__rmsf"] = d["rmsf_A"]
        md_save[f"{jid}__l1"] = d["l1_ts"]
        md_save[f"{jid}__l2"] = d["l2_ts"]
        md_save[f"{jid}__dmat"] = d["dmat_eq"]
    np.savez_compressed(OUT_CACHE / "p20_md_trajs.npz", **md_save)

    print(f"\nSaved extracted cache to {OUT_CACHE}")


if __name__ == "__main__":
    main()
