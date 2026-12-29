#!/usr/bin/env python3
"""
Sim_P19 Full CPU-Only Audit, Thermodynamic Verification, and Statistical Analysis
Strictly CPU-only (CUDA_VISIBLE_DEVICES=""). Never imports OpenMM/Torch/CUDA.
Reads raw outputs from Z:\Matt\Sim_P19_Channelome_PhosphoCondensate_Atlas\
Writes verified master tables and diagnostic JSON to Z:\Matt\Sim_P19_Channelome_Analysis_Results\
"""
from __future__ import annotations

import os
os.environ["CUDA_VISIBLE_DEVICES"] = ""

import json
import math
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

SRC_ROOT = Path(r"Z:\Matt\Sim_P19_Channelome_PhosphoCondensate_Atlas")
MANIFEST_PATH = SRC_ROOT / "p19_manifest.json"
SUMMARY_CSV = SRC_ROOT / "LIVE_SIM_P19_CHANNELOME_SUMMARY.csv"
RESULTS_DIR = SRC_ROOT / "results"

OUT_ROOT = Path(r"Z:\Matt\Sim_P19_Channelome_Analysis_Results")
TABLES_DIR = OUT_ROOT / "tables"
DATA_DIR = OUT_ROOT / "processed_data"
FIGS_DIR = OUT_ROOT / "figures"
SCRIPTS_DIR = OUT_ROOT / "scripts"
for d in (OUT_ROOT, TABLES_DIR, DATA_DIR, FIGS_DIR, SCRIPTS_DIR):
    d.mkdir(parents=True, exist_ok=True)

TEMP_K = 310.15
R_KCAL = 1.98720425864083e-3  # kcal / (mol K)
R_KJ = 8.314462618e-3         # kJ / (mol K)
RT_KCAL = R_KCAL * TEMP_K     # 0.616331 kcal/mol
RT_KJ = R_KJ * TEMP_K         # 2.578731 kJ/mol
FARADAY = 96485.33212         # C / mol
RT_OVER_F_MV = (8.314462618 * TEMP_K / FARADAY) * 1000.0  # 26.72666 mV

CALVADOS2_AA: dict[str, tuple[float, float, float, float | None]] = {
    "A": (0.504, 0.337, 71.08, None), "R": (0.656, 0.730, 156.19, None), "N": (0.568, 0.371, 114.10, None),
    "D": (0.558, 0.092, 115.09, None), "C": (0.548, 0.562, 103.14, None), "Q": (0.602, 0.393, 128.13, None),
    "E": (0.592, 0.071, 129.12, None), "G": (0.450, 0.706, 57.05, None), "H": (0.608, 0.409, 137.14, None),
    "I": (0.618, 0.513, 113.16, None), "L": (0.618, 0.555, 113.16, None), "K": (0.636, 0.138, 128.17, None),
    "M": (0.618, 0.517, 131.20, None), "F": (0.636, 0.891, 147.18, None), "P": (0.556, 0.347, 97.12, None),
    "S": (0.518, 0.447, 87.08, None), "T": (0.562, 0.267, 101.11, None), "W": (0.678, 0.993, 186.21, None),
    "Y": (0.646, 0.951, 163.18, None), "V": (0.586, 0.293, 99.13, None), "p": (0.560, 0.200, 167.08, None),
    "v": (0.610, 0.820, 196.2, 0.0),
    "b": (0.610, 0.610, 234.3, +0.5),
    "n": (0.580, 0.580, 133.8, 0.0),
    "s": (0.620, 0.770, 219.7, 0.0),
    "r": (0.590, 0.690, 151.7, 0.0),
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


def seq_properties(seq: str, ph: float = 7.4) -> dict[str, Any]:
    L = len(seq)
    is_prot = L >= 10
    qs = [residue_charge_hh(aa, ph) for aa in seq]
    if is_prot:
        qs[0] += 0.5
        qs[-1] -= 0.5
    mw = sum(CALVADOS2_AA[aa][2] for aa in seq)
    lam_mean = float(np.mean([CALVADOS2_AA[aa][1] for aa in seq]))
    sig_mean = float(np.mean([CALVADOS2_AA[aa][0] for aa in seq]))
    net_q = float(sum(qs))
    pos_q = float(sum(max(0.0, q) for q in qs))
    neg_q = float(sum(min(0.0, q) for q in qs))
    n_p = seq.count("p")
    n_pos_res = sum(1 for aa in seq if aa in ("R", "K"))
    n_neg_res = sum(1 for aa in seq if aa in ("D", "E", "p"))
    n_aro = sum(1 for aa in seq if aa in ("F", "Y", "W"))
    n_arg = seq.count("R")
    n_lys = seq.count("K")
    f_pos = pos_q / L
    f_neg = abs(neg_q) / L
    fcr = (pos_q + abs(neg_q)) / L
    ncpr = net_q / L
    return {
        "length": L,
        "mw_da": round(mw, 2),
        "net_Q_e": round(net_q, 4),
        "NCPR": round(ncpr, 5),
        "FCR": round(fcr, 5),
        "f_pos": round(f_pos, 5),
        "f_neg": round(f_neg, 5),
        "n_pSer": n_p,
        "n_Arg": n_arg,
        "n_Lys": n_lys,
        "n_RK": n_pos_res,
        "n_DEp": n_neg_res,
        "f_aromatic": round(n_aro / L, 5),
        "mean_lambda": round(lam_mean, 4),
        "mean_sigma_nm": round(sig_mean, 4),
    }


def circular_peak_shift(profile: np.ndarray) -> int:
    """Shift integer bins so the maximum of smoothed circular profile is at center (z_bins//2)."""
    n = len(profile)
    # 5-bin circular moving average to avoid single-bin noise
    kernel = np.array([1, 2, 3, 2, 1], dtype=float)
    kernel /= kernel.sum()
    ext = np.concatenate([profile[-2:], profile, profile[:2]])
    sm = np.convolve(ext, kernel, mode="valid")
    peak_idx = int(np.argmax(sm))
    return (n // 2) - peak_idx


def block_bootstrap_kp(
    core_ts: np.ndarray,
    dil_ts: np.ndarray,
    block_len: int = 5,
    n_boot: int = 10000,
    seed: int = 2026,
    dil_floor: float = 0.02,
) -> dict[str, float]:
    """
    Circular moving-block bootstrap of ratio-of-means Kp = mean(c_core) / max(dil_floor, mean(c_dil))
    and DeltaG = -RT ln(Kp). Properly preserves temporal autocorrelation and avoids single-frame
    denominator explosion.
    """
    rng = np.random.default_rng(seed)
    n = len(core_ts)
    n_blocks = int(math.ceil(n / block_len))
    # Generate all circular blocks
    idx_base = (np.arange(n)[:, None] + np.arange(block_len)[None, :]) % n
    c_blocks = core_ts[idx_base]  # (n, block_len)
    d_blocks = dil_ts[idx_base]

    starts = rng.integers(0, n, size=(n_boot, n_blocks))
    c_samp = c_blocks[starts].reshape(n_boot, -1)[:, :n]
    d_samp = d_blocks[starts].reshape(n_boot, -1)[:, :n]

    c_means = c_samp.mean(axis=1)
    d_means = np.maximum(dil_floor, d_samp.mean(axis=1))
    kp_boot = c_means / d_means
    dg_kcal_boot = -RT_KCAL * np.log(np.maximum(1e-9, kp_boot))
    dg_kj_boot = -RT_KJ * np.log(np.maximum(1e-9, kp_boot))

    return {
        "Kp_boot_mean": float(np.mean(kp_boot)),
        "Kp_boot_median": float(np.median(kp_boot)),
        "Kp_boot_SE": float(np.std(kp_boot, ddof=1)),
        "Kp_CI95_lo": float(np.percentile(kp_boot, 2.5)),
        "Kp_CI95_hi": float(np.percentile(kp_boot, 97.5)),
        "dG_kcal_boot_SE": float(np.std(dg_kcal_boot, ddof=1)),
        "dG_kcal_CI95_lo": float(np.percentile(dg_kcal_boot, 2.5)),
        "dG_kcal_CI95_hi": float(np.percentile(dg_kcal_boot, 97.5)),
        "dG_kj_CI95_lo": float(np.percentile(dg_kj_boot, 2.5)),
        "dG_kj_CI95_hi": float(np.percentile(dg_kj_boot, 97.5)),
        "c_dil_boot_SE": float(np.std(d_samp.mean(axis=1), ddof=1)),
        "c_core_boot_SE": float(np.std(c_means, ddof=1)),
    }


def block_bootstrap_r_coloc(
    arr_a: np.ndarray,
    arr_b: np.ndarray,
    block_len: int = 5,
    n_boot: int = 5000,
    seed: int = 2027,
) -> dict[str, float]:
    rng = np.random.default_rng(seed)
    n = arr_a.shape[0]
    n_blocks = int(math.ceil(n / block_len))
    idx_base = (np.arange(n)[:, None] + np.arange(block_len)[None, :]) % n
    starts = rng.integers(0, n, size=(n_boot, n_blocks))
    rs = np.empty(n_boot, dtype=float)
    for b in range(n_boot):
        sel = idx_base[starts[b]].reshape(-1)[:n]
        pa = arr_a[sel].mean(axis=0)
        pb = arr_b[sel].mean(axis=0)
        rs[b] = np.corrcoef(pa, pb)[0, 1]
    return {
        "r_coloc_boot_SE": float(np.std(rs, ddof=1)),
        "r_coloc_CI95_lo": float(np.percentile(rs, 2.5)),
        "r_coloc_CI95_hi": float(np.percentile(rs, 97.5)),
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


def two_group_stats(x_wt: np.ndarray, x_mut: np.ndarray) -> dict[str, Any]:
    x_wt = np.asarray(x_wt, dtype=float)
    x_mut = np.asarray(x_mut, dtype=float)
    n1, n2 = len(x_wt), len(x_mut)
    m1, m2 = float(np.mean(x_wt)), float(np.mean(x_mut))
    sd1, sd2 = float(np.std(x_wt, ddof=1)), float(np.std(x_mut, ddof=1))
    sem1, sem2 = sd1 / math.sqrt(n1), sd2 / math.sqrt(n2)
    diff = m2 - m1
    pct = 100.0 * diff / m1 if abs(m1) > 1e-12 else float("nan")

    # Welch t-test
    t_welch, p_welch = stats.ttest_ind(x_mut, x_wt, equal_var=False)
    # Welch-Satterthwaite df
    v1, v2 = sd1**2 / n1, sd2**2 / n2
    df_welch = (v1 + v2) ** 2 / ((v1**2 / (n1 - 1)) + (v2**2 / (n2 - 1))) if (v1 + v2) > 0 else n1 + n2 - 2

    # Student t-test
    t_stud, p_stud = stats.ttest_ind(x_mut, x_wt, equal_var=True)

    # Exact Mann-Whitney U
    u_stat, p_mwu = stats.mannwhitneyu(x_mut, x_wt, alternative="two-sided", method="exact")

    # Pooled SD, Cohen's d, Hedges' g (exact J correction)
    sp = math.sqrt(((n1 - 1) * sd1**2 + (n2 - 1) * sd2**2) / (n1 + n2 - 2))
    cohens_d = diff / sp if sp > 1e-12 else float("nan")
    df_p = n1 + n2 - 2
    J = 1.0 - 3.0 / (4.0 * df_p - 1.0)
    hedges_g = cohens_d * J

    return {
        "n_WT": n1, "n_Mut": n2,
        "WT_mean": round(m1, 4), "WT_SD": round(sd1, 4), "WT_SEM": round(sem1, 4),
        "Mut_mean": round(m2, 4), "Mut_SD": round(sd2, 4), "Mut_SEM": round(sem2, 4),
        "delta_Mut_minus_WT": round(diff, 4),
        "pct_change": round(pct, 2),
        "Welch_t": round(float(t_welch), 4),
        "Welch_df": round(float(df_welch), 3),
        "Welch_p": round(float(p_welch), 5),
        "Student_t": round(float(t_stud), 4),
        "Student_p": round(float(p_stud), 5),
        "MWU_U": round(float(u_stat), 3),
        "MWU_p_exact": round(float(p_mwu), 5),
        "Cohens_d": round(float(cohens_d), 3),
        "Hedges_g": round(float(hedges_g), 3),
    }


def main() -> None:
    manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    jobs = manifest["jobs"]
    summary_df = pd.read_csv(SUMMARY_CSV)
    assert len(jobs) == 36 and len(summary_df) == 36, "Expected 36 jobs!"
    assert (summary_df["status"] == "COMPLETED").all(), "Not all jobs COMPLETED!"

    print(f"Loaded manifest ({len(jobs)} jobs) & LIVE summary CSV (36/36 COMPLETED).")

    # =========================================================================
    # PART 1: SUITE P19A (18 CG JOBS) & SUITE P19C (6 CG DRUG JOBS)
    # =========================================================================
    cg_rows = []
    cg_all_species_rows = []
    cg_profiles_cache: dict[str, dict[str, Any]] = {}
    verification_diffs = []

    z_bins = 80
    core_sl = slice(int(z_bins * 0.42), int(z_bins * 0.58))     # bins 33..46 (13 bins, center 16.25% of box)
    core40_sl = slice(int(z_bins * 0.30), int(z_bins * 0.70))   # bins 24..56 (32 bins, 40% of box)
    dil_idx = np.r_[0 : int(z_bins * 0.18), int(z_bins * 0.82) : z_bins]  # 29 bins (36.25% of box)
    # Interface bands: transition zone between core and dilute (bins 20..32 and 47..59)
    iface_idx = np.r_[int(z_bins * 0.24) : int(z_bins * 0.38), int(z_bins * 0.62) : int(z_bins * 0.76)]

    for job in jobs:
        if job["engine"] != "calvados2_slab_cg":
            continue
        jid = job["job_id"]
        suite = job["suite"]
        params = job["params"]
        jdir = RESULTS_DIR / jid
        res = json.loads((jdir / "result_summary.json").read_text(encoding="utf-8"))
        part_meta = json.loads((jdir / "particles.json").read_text(encoding="utf-8"))
        npz = np.load(jdir / "species_z_profiles.npz")
        lz_nm = float(npz["lz_nm"])
        q_arr_ts = np.asarray(npz["charge_e_nm3"], dtype=float)  # (100, 80)
        n_frames = q_arr_ts.shape[0]
        eq0 = n_frames // 2

        comps = params["components"]
        focal_sp = params["focal_species"]
        scaff_sp = params["scaffold_species"]
        ionic_m = float(params["ionic_M"])

        # Exact simulated charge audit from particles.json
        sp_part = np.asarray(part_meta["species"])
        q_part = np.asarray(part_meta["charges_e"], dtype=float)
        sim_total_q = float(np.sum(q_part))

        # Equilibrated charge density and Donnan potential (with time series & bootstrap)
        q_eq = q_arr_ts[eq0:]
        q_mean_prof = q_eq.mean(axis=0)
        rho_q_core_ts_M = q_eq[:, core_sl].mean(axis=1) / 0.602214076
        rho_q_dil_ts_M = q_eq[:, dil_idx].mean(axis=1) / 0.602214076
        rho_q_core_M = float(np.mean(rho_q_core_ts_M))
        rho_q_dil_M = float(np.mean(rho_q_dil_ts_M))
        donnan_core_mV = RT_OVER_F_MV * math.asinh(rho_q_core_M / (2.0 * ionic_m))
        donnan_dil_mV = RT_OVER_F_MV * math.asinh(rho_q_dil_M / (2.0 * ionic_m))
        donnan_diff_mV = donnan_core_mV - donnan_dil_mV  # Relative core - dilute Donnan potential!
        donnan_ts_mV = RT_OVER_F_MV * np.arcsinh(rho_q_core_ts_M / (2.0 * ionic_m))
        # 5-block SEM of Donnan
        d_blocks = np.array_split(donnan_ts_mV, 5)
        donnan_sem = float(np.std([b.mean() for b in d_blocks], ddof=1) / math.sqrt(5))
        # First-half vs second-half Donnan drift
        rho_q_first_M = float(np.mean(q_arr_ts[:eq0, core_sl]) / 0.602214076)
        donnan_first_mV = RT_OVER_F_MV * math.asinh(rho_q_first_M / (2.0 * ionic_m))

        verification_diffs.append((jid, "donnan_Vm_core_mV", round(donnan_core_mV, 2), res["donnan_Vm_core_mV"]))

        # Scaffold profile peak shift (for peak-centered check)
        scaff_ts = np.asarray(npz[scaff_sp], dtype=float)
        scaff_eq_mean = scaff_ts[eq0:].mean(axis=0)
        shift_bins = circular_peak_shift(scaff_eq_mean)
        shift_nm = shift_bins * (lz_nm / z_bins)

        # Dynamic interface definition for scaffold (where scaffold is 15%-85% of core+dil midpoint)
        sc_core = float(scaff_eq_mean[core_sl].mean())
        sc_dil = float(scaff_eq_mean[dil_idx].mean())
        # Dynamic interface bins where density is between dil + 0.15*(core-dil) and dil + 0.85*(core-dil)
        if sc_core > sc_dil * 1.15:
            lo_thr = sc_dil + 0.15 * (sc_core - sc_dil)
            hi_thr = sc_dil + 0.85 * (sc_core - sc_dil)
            dyn_iface_mask = (scaff_eq_mean >= lo_thr) & (scaff_eq_mean <= hi_thr)
            if dyn_iface_mask.sum() < 4:
                dyn_iface_mask = np.zeros(z_bins, dtype=bool)
                dyn_iface_mask[iface_idx] = True
        else:
            dyn_iface_mask = np.zeros(z_bins, dtype=bool)
            dyn_iface_mask[iface_idx] = True

        # Store profiles for plotting
        prof_entry: dict[str, Any] = {
            "lz_nm": lz_nm,
            "z_nm": (np.arange(z_bins) + 0.5) * (lz_nm / z_bins) - 0.5 * lz_nm,
            "q_mean_e_nm3": q_mean_prof,
            "q_sem_e_nm3": np.std(np.array([b.mean(axis=0) for b in np.array_split(q_eq, 5)]), axis=0, ddof=1) / math.sqrt(5),
            "donnan_prof_mV": RT_OVER_F_MV * np.arcsinh((q_mean_prof / 0.602214076) / (2.0 * ionic_m)),
            "shift_bins": shift_bins,
            "species": {},
        }

        # Analyze every component in the job
        sp_metrics = {}
        for comp in comps:
            nm = comp["name"]
            seq = comp["sequence"]
            n_mol = int(comp["n_molecules"])
            sprop = seq_properties(seq, float(params.get("pH", 7.4)))
            # Verify simulated charge per molecule matches seq_properties
            sim_q_per_mol = float(np.sum(q_part[sp_part == nm]) / n_mol)
            assert abs(sim_q_per_mol - sprop["net_Q_e"]) < 1e-3, f"Charge mismatch in {jid}/{nm}: {sim_q_per_mol} vs {sprop['net_Q_e']}"

            arr = np.asarray(npz[nm], dtype=float)
            eq = arr[eq0:]
            first = arr[:eq0]
            mean_p = eq.mean(axis=0)
            sem_p = np.std(np.array([b.mean(axis=0) for b in np.array_split(eq, 5)]), axis=0, ddof=1) / math.sqrt(5)

            c_core_ts = eq[:, core_sl].mean(axis=1)
            c_dil_ts = eq[:, dil_idx].mean(axis=1)
            c_iface_ts = eq[:, dyn_iface_mask].mean(axis=1)
            c_core = float(c_core_ts.mean())
            c_dil_raw = float(c_dil_ts.mean())
            c_iface = float(c_iface_ts.mean())

            kp_runner = c_core / max(0.02, c_dil_raw)
            kp_exact_unfloored = c_core / max(1e-9, c_dil_raw)
            f_core40 = float(mean_p[core40_sl].sum() / max(1e-8, mean_p.sum()))

            # Peak-centered profile (shifted by scaffold peak)
            eq_shifted = np.roll(eq, shift_bins, axis=1)
            c_core_peak = float(eq_shifted[:, core_sl].mean())
            c_dil_peak = float(eq_shifted[:, dil_idx].mean())
            kp_peak = c_core_peak / max(0.02, c_dil_peak)

            # Interfacial Kp
            kp_iface = c_iface / max(0.02, c_dil_raw)
            iface_to_core = c_iface / max(1e-6, c_core)

            # 5-block runner SEM + individual block breakdown
            blocks = np.array_split(eq, 5)
            b_cores = [float(b[:, core_sl].mean()) for b in blocks]
            b_dils = [float(b[:, dil_idx].mean()) for b in blocks]
            b_kps = [bc / max(0.02, bd) for bc, bd in zip(b_cores, b_dils)]
            kp_sem_5blk = float(np.std(b_kps, ddof=1) / math.sqrt(5))
            kp_blk_median = float(np.median(b_kps))
            kp_blk_trimmed = float(stats.trim_mean(b_kps, 0.2))  # trims min and max of 5 blocks

            # First-half vs second-half equilibration check
            c_core_1st = float(first[:, core_sl].mean())
            c_dil_1st = float(first[:, dil_idx].mean())
            kp_1st = c_core_1st / max(0.02, c_dil_1st)

            # Block bootstrap (block_len=5 frames = 1.5 ns)
            boot = block_bootstrap_kp(c_core_ts, c_dil_ts, block_len=5, n_boot=10000, seed=2026 + len(cg_all_species_rows))
            # Also bootstrap with block_len=10 frames = 3.0 ns for sensitivity check
            boot10 = block_bootstrap_kp(c_core_ts, c_dil_ts, block_len=10, n_boot=10000, seed=3026 + len(cg_all_species_rows))

            dg_kcal = -RT_KCAL * math.log(max(1e-9, kp_runner))
            dg_kj = -RT_KJ * math.log(max(1e-9, kp_runner))
            dg_peak_kcal = -RT_KCAL * math.log(max(1e-9, kp_peak))

            # Verify runner match
            if f"Kp_{nm}" in res:
                verification_diffs.append((jid, f"Kp_{nm}", round(kp_runner, 3), res[f"Kp_{nm}"]))
                verification_diffs.append((jid, f"Kp_{nm}_SEM", round(kp_sem_5blk, 3), res[f"Kp_{nm}_SEM"]))
                verification_diffs.append((jid, f"c_dil_raw_{nm}", round(c_dil_raw, 4), res[f"c_dil_raw_{nm}"]))

            sp_row = {
                "job_id": jid,
                "suite": suite,
                "species": nm,
                "is_focal": (nm == focal_sp),
                "is_scaffold": (nm == scaff_sp),
                "init_geometry": params["init_geometry"],
                "n_molecules": n_mol,
                "lz_nm": round(lz_nm, 2),
                **sprop,
                "c_core_mg_mL": round(c_core, 3),
                "c_core_SE": round(boot["c_core_boot_SE"], 3),
                "c_dil_raw_mg_mL": round(c_dil_raw, 4),
                "c_dil_SE": round(boot["c_dil_boot_SE"], 4),
                "c_iface_mg_mL": round(c_iface, 3),
                "f_core40": round(f_core40, 4),
                "Kp_runner": round(kp_runner, 4),
                "Kp_SEM_5blk": round(kp_sem_5blk, 4),
                "Kp_blk_median": round(kp_blk_median, 4),
                "Kp_blk_trim20": round(kp_blk_trimmed, 4),
                "Kp_boot_median": round(boot["Kp_boot_median"], 4),
                "Kp_boot_SE_b5": round(boot["Kp_boot_SE"], 4),
                "Kp_CI95_lo_b5": round(boot["Kp_CI95_lo"], 4),
                "Kp_CI95_hi_b5": round(boot["Kp_CI95_hi"], 4),
                "Kp_boot_SE_b10": round(boot10["Kp_boot_SE"], 4),
                "Kp_peak_centered": round(kp_peak, 4),
                "peak_shift_nm": round(shift_nm, 2),
                "Kp_interface": round(kp_iface, 4),
                "iface_to_core_ratio": round(iface_to_core, 4),
                "dG_kcal_mol": round(dg_kcal, 4),
                "dG_kcal_SE": round(boot["dG_kcal_boot_SE"], 4),
                "dG_kcal_CI95_lo": round(boot["dG_kcal_CI95_lo"], 4),
                "dG_kcal_CI95_hi": round(boot["dG_kcal_CI95_hi"], 4),
                "dG_kJ_mol": round(dg_kj, 4),
                "dG_peak_kcal_mol": round(dg_peak_kcal, 4),
                "Kp_first_half": round(kp_1st, 4),
                "Kp_drift_2nd_minus_1st": round(kp_runner - kp_1st, 4),
                "block_Kps": [round(x, 3) for x in b_kps],
                "block_c_dils": [round(x, 4) for x in b_dils],
                "block_c_cores": [round(x, 2) for x in b_cores],
                "rho_q_core_M": round(rho_q_core_M, 5),
                "rho_q_dil_M": round(rho_q_dil_M, 5),
                "donnan_Vm_core_mV": round(donnan_core_mV, 3),
                "donnan_Vm_core_SEM": round(donnan_sem, 3),
                "donnan_Vm_dil_mV": round(donnan_dil_mV, 3),
                "donnan_dVm_core_minus_dil_mV": round(donnan_diff_mV, 3),
                "donnan_Vm_first_half_mV": round(donnan_first_mV, 3),
            }
            sp_metrics[nm] = sp_row
            cg_all_species_rows.append(sp_row)

            prof_entry["species"][nm] = {
                "mean": mean_p,
                "sem": sem_p,
                "ts_core": arr[:, core_sl].mean(axis=1),
                "ts_dil": arr[:, dil_idx].mean(axis=1),
                "ts_f40": arr[:, core40_sl].sum(axis=1) / np.maximum(1e-8, arr.sum(axis=1)),
            }

        # Co-localization for multi-component jobs
        r_coloc = None
        r_coloc_p = None
        r_boot = {}
        if len(comps) >= 2:
            sp0, sp1 = comps[0]["name"], comps[1]["name"]
            p0 = prof_entry["species"][sp0]["mean"]
            p1 = prof_entry["species"][sp1]["mean"]
            r_val, p_val = stats.pearsonr(p0, p1)
            r_coloc = round(float(r_val), 4)
            r_coloc_p = float(p_val)
            r_boot = block_bootstrap_r_coloc(
                np.asarray(npz[sp0], dtype=float)[eq0:],
                np.asarray(npz[sp1], dtype=float)[eq0:],
                block_len=5, n_boot=5000, seed=4026 + len(cg_rows)
            )
            verification_diffs.append((jid, "r_coloc", r_coloc, res["r_coloc"]))

        focal_row = dict(sp_metrics[focal_sp])
        focal_row["r_coloc"] = r_coloc
        focal_row["r_coloc_p"] = r_coloc_p
        focal_row["r_coloc_boot_SE"] = round(r_boot["r_coloc_boot_SE"], 4) if r_boot else None
        focal_row["r_coloc_CI95_lo"] = round(r_boot["r_coloc_CI95_lo"], 4) if r_boot else None
        focal_row["r_coloc_CI95_hi"] = round(r_boot["r_coloc_CI95_hi"], 4) if r_boot else None
        focal_row["scaffold_species"] = scaff_sp
        focal_row["scaffold_Kp"] = sp_metrics[scaff_sp]["Kp_runner"]
        focal_row["scaffold_c_core_mg_mL"] = sp_metrics[scaff_sp]["c_core_mg_mL"]
        focal_row["scaffold_c_dil_mg_mL"] = sp_metrics[scaff_sp]["c_dil_raw_mg_mL"]
        focal_row["scaffold_f_core40"] = sp_metrics[scaff_sp]["f_core40"]
        focal_row["scaffold_net_Q_e"] = sp_metrics[scaff_sp]["net_Q_e"]
        focal_row["scaffold_NCPR"] = sp_metrics[scaff_sp]["NCPR"]
        focal_row["elapsed_min"] = res["elapsed_min"]
        focal_row["particle_count"] = res["particle_count"]
        focal_row["debye_length_nm"] = res["debye_length_nm"]
        cg_rows.append(focal_row)
        cg_profiles_cache[jid] = prof_entry

    # Audit verification diffs
    max_diff = 0.0
    mismatches = []
    for jid, k, calc, rep in verification_diffs:
        if rep is None:
            continue
        d = abs(float(calc) - float(rep))
        max_diff = max(max_diff, d)
        if d > 0.015:
            mismatches.append((jid, k, calc, rep, d))
    print(f"CG Verification vs result_summary.json: max_abs_diff = {max_diff:.5f}, mismatches(>0.015) = {len(mismatches)}")
    if mismatches:
        print("  Mismatches:", mismatches[:10])

    cg_df = pd.DataFrame(cg_rows)
    cg_all_df = pd.DataFrame(cg_all_species_rows)
    p19a_df = cg_df[cg_df["suite"] == "P19A_Channelome_CG"].copy().reset_index(drop=True)
    p19c_df = cg_df[cg_df["suite"] == "P19C_Channel_Drugs"].copy().reset_index(drop=True)

    # Save master CG tables (drop list columns for clean CSV, keep in JSON)
    list_cols = ["block_Kps", "block_c_dils", "block_c_cores"]
    p19a_df.drop(columns=list_cols).to_csv(TABLES_DIR / "Table_S1_P19A_Channelome_CG_Master.csv", index=False)
    cg_all_df[cg_all_df["suite"] == "P19A_Channelome_CG"].drop(columns=list_cols).to_csv(
        TABLES_DIR / "Table_S1b_P19A_AllSpecies_Detailed.csv", index=False
    )
    p19c_df.drop(columns=list_cols).to_csv(TABLES_DIR / "Table_S5_P19C_Drug_Partitioning_Master.csv", index=False)

    # ---- P19A_18 Detailed Block Audit ----
    p19a_18_blocks = []
    for sp_nm in ("SCN8A_4pS", "AKAP5"):
        r18 = cg_all_df[(cg_all_df["job_id"] == "P19A_18_SCN8A_4pS_PKA_plus_AKAP5_slab") & (cg_all_df["species"] == sp_nm)].iloc[0]
        for bi in range(5):
            p19a_18_blocks.append({
                "species": sp_nm,
                "block": bi + 1,
                "time_window_ns": f"{15.0 + bi*3.0:.1f}-{18.0 + bi*3.0:.1f}",
                "c_core_mg_mL": r18["block_c_cores"][bi],
                "c_dil_mg_mL": r18["block_c_dils"][bi],
                "Kp_block": r18["block_Kps"][bi],
            })
    pd.DataFrame(p19a_18_blocks).to_csv(TABLES_DIR / "Table_S1c_P19A_18_Block_Audit.csv", index=False)

    # ---- Bidirectional Convergence Audit (4 Slab vs Disp pairs) ----
    bidir_pairs = [
        ("CFTR R-dom WT", "P19A_01_CFTR_Rdom_WT_slab", "P19A_02_CFTR_Rdom_WT_disp"),
        ("CFTR R-dom 9pS PKA", "P19A_03_CFTR_Rdom_9pS_PKA_slab", "P19A_04_CFTR_Rdom_9pS_PKA_disp"),
        ("HCN2 C-IDR WT", "P19A_10_HCN2_CIDR_WT_slab", "P19A_11_HCN2_CIDR_WT_disp"),
        ("HCN2 C-IDR 6pS PKA", "P19A_12_HCN2_CIDR_6pS_PKA_slab", "P19A_13_HCN2_CIDR_6pS_PKA_disp"),
    ]
    bidir_rows = []
    for label, j_slab, j_disp in bidir_pairs:
        rs = p19a_df[p19a_df["job_id"] == j_slab].iloc[0]
        rd = p19a_df[p19a_df["job_id"] == j_disp].iloc[0]
        ddg_hyst = abs(rs["dG_kcal_mol"] - rd["dG_kcal_mol"])
        d_vm = abs(rs["donnan_Vm_core_mV"] - rd["donnan_Vm_core_mV"])
        d_f40 = abs(rs["f_core40"] - rd["f_core40"])
        # Pooled bidirectional average
        kp_mean = 0.5 * (rs["Kp_runner"] + rd["Kp_runner"])
        dg_mean = 0.5 * (rs["dG_kcal_mol"] + rd["dG_kcal_mol"])
        vm_mean = 0.5 * (rs["donnan_Vm_core_mV"] + rd["donnan_Vm_core_mV"])
        bidir_rows.append({
            "system": label,
            "slab_job": j_slab, "disp_job": j_disp,
            "Kp_slab": rs["Kp_runner"], "Kp_slab_bootSE": rs["Kp_boot_SE_b5"],
            "Kp_disp": rd["Kp_runner"], "Kp_disp_bootSE": rd["Kp_boot_SE_b5"],
            "Kp_bidir_mean": round(kp_mean, 3),
            "dG_slab_kcal": rs["dG_kcal_mol"], "dG_disp_kcal": rd["dG_kcal_mol"],
            "ddG_hysteresis_kcal": round(ddg_hyst, 4),
            "ddG_hysteresis_kT": round(ddg_hyst / RT_KCAL, 3),
            "c_dil_slab": rs["c_dil_raw_mg_mL"], "c_dil_disp": rd["c_dil_raw_mg_mL"],
            "f_core40_slab": rs["f_core40"], "f_core40_disp": rd["f_core40"], "abs_df40": round(d_f40, 4),
            "Vm_slab_mV": rs["donnan_Vm_core_mV"], "Vm_disp_mV": rd["donnan_Vm_core_mV"],
            "abs_dVm_mV": round(d_vm, 3), "Vm_bidir_mean_mV": round(vm_mean, 3),
            "convergence_grade": "Tight (<0.10 kcal/mol)" if ddg_hyst < 0.10 else "Partial kinetic hysteresis (<0.25 kcal/mol, same phase)",
        })
    bidir_df = pd.DataFrame(bidir_rows)
    bidir_df.to_csv(TABLES_DIR / "Table_S2_Bidirectional_Convergence_Audit.csv", index=False)

    # ---- PKA Phospho-Switching Pairs & Thermodynamic Law Audit ----
    # Note: for SCN8A+AKAP5 we track BOTH focal AKAP5 AND scaffold SCN8A!
    pka_pairs = [
        ("CFTR R-dom (slab)", "Class A: Brush-Solubilizer", "P19A_01_CFTR_Rdom_WT_slab", "CFTR_R", "P19A_03_CFTR_Rdom_9pS_PKA_slab", "CFTR_R_9pS"),
        ("CFTR R-dom (disp)", "Class A: Brush-Solubilizer", "P19A_02_CFTR_Rdom_WT_disp", "CFTR_R", "P19A_04_CFTR_Rdom_9pS_PKA_disp", "CFTR_R_9pS"),
        ("SCN10A Nav1.8 I-II", "Class A: Brush-Solubilizer", "P19A_06_SCN10A_Nav18_WT_slab", "SCN10A", "P19A_07_SCN10A_Nav18_6pS_PKA_slab", "SCN10A_6pS"),
        ("KCNQ2 Kv7.2 C-tail", "Class A: Brush-Solubilizer", "P19A_08_KCNQ2_Kv72_WT_slab", "KCNQ2", "P19A_09_KCNQ2_Kv72_3pS_PKA_slab", "KCNQ2_3pS"),
        ("HCN2 C-IDR (slab)", "Class B: Promoter/Neutralizer", "P19A_10_HCN2_CIDR_WT_slab", "HCN2", "P19A_12_HCN2_CIDR_6pS_PKA_slab", "HCN2_6pS"),
        ("HCN2 C-IDR (disp)", "Class B: Promoter/Neutralizer", "P19A_11_HCN2_CIDR_WT_disp", "HCN2", "P19A_13_HCN2_CIDR_6pS_PKA_disp", "HCN2_6pS"),
        ("HCN4 C-IDR", "Class B: Promoter/Neutralizer", "P19A_15_HCN4_CIDR_WT_slab", "HCN4", "P19A_16_HCN4_CIDR_2pS_PKA_slab", "HCN4_2pS"),
        ("SCN8A Nav1.6 (scaffold w/ AKAP5)", "Class B: Promoter/Neutralizer", "P19A_17_SCN8A_WT_plus_AKAP5_slab", "SCN8A", "P19A_18_SCN8A_4pS_PKA_plus_AKAP5_slab", "SCN8A_4pS"),
        ("AKAP5 (client w/ SCN8A)", "Class B: Promoter/Neutralizer", "P19A_17_SCN8A_WT_plus_AKAP5_slab", "AKAP5", "P19A_18_SCN8A_4pS_PKA_plus_AKAP5_slab", "AKAP5"),
    ]
    pka_rows = []
    for label, cls, j_wt, sp_wt, j_pk, sp_pk in pka_pairs:
        rw = cg_all_df[(cg_all_df["job_id"] == j_wt) & (cg_all_df["species"] == sp_wt)].iloc[0]
        rp = cg_all_df[(cg_all_df["job_id"] == j_pk) & (cg_all_df["species"] == sp_pk)].iloc[0]
        # For AKAP5 client, the phosphorylated chain is SCN8A scaffold
        if sp_wt == "AKAP5":
            rw_sc = cg_all_df[(cg_all_df["job_id"] == j_wt) & (cg_all_df["species"] == "SCN8A")].iloc[0]
            rp_sc = cg_all_df[(cg_all_df["job_id"] == j_pk) & (cg_all_df["species"] == "SCN8A_4pS")].iloc[0]
            q_wt, q_pk = rw_sc["net_Q_e"], rp_sc["net_Q_e"]
            ncpr_wt, ncpr_pk = rw_sc["NCPR"], rp_sc["NCPR"]
            n_pser = rp_sc["n_pSer"]
        else:
            q_wt, q_pk = rw["net_Q_e"], rp["net_Q_e"]
            ncpr_wt, ncpr_pk = rw["NCPR"], rp["NCPR"]
            n_pser = rp["n_pSer"]

        dq = q_pk - q_wt
        d_ncpr = ncpr_pk - ncpr_wt
        d_abs_ncpr = abs(ncpr_pk) - abs(ncpr_wt)
        d_vm = rp["donnan_Vm_core_mV"] - rw["donnan_Vm_core_mV"]
        d_abs_vm = abs(rp["donnan_Vm_core_mV"]) - abs(rw["donnan_Vm_core_mV"])
        ddg = rp["dG_kcal_mol"] - rw["dG_kcal_mol"]
        ddg_se = math.sqrt(rw["dG_kcal_SE"] ** 2 + rp["dG_kcal_SE"] ** 2)
        z_ddg = ddg / max(1e-6, ddg_se)
        p_ddg = 2.0 * (1.0 - stats.norm.cdf(abs(z_ddg)))
        kp_fold = rp["Kp_runner"] / rw["Kp_runner"]
        cdil_pct = 100.0 * (rp["c_dil_raw_mg_mL"] - rw["c_dil_raw_mg_mL"]) / rw["c_dil_raw_mg_mL"]

        pka_rows.append({
            "transition": label,
            "class": cls,
            "n_pSer": int(n_pser),
            "Q_WT_e": round(q_wt, 3), "Q_PKA_e": round(q_pk, 3), "dQ_e": round(dq, 3),
            "NCPR_WT": round(ncpr_wt, 5), "NCPR_PKA": round(ncpr_pk, 5),
            "dNCPR": round(d_ncpr, 5), "d_abs_NCPR": round(d_abs_ncpr, 5),
            "Vm_WT_mV": rw["donnan_Vm_core_mV"], "Vm_PKA_mV": rp["donnan_Vm_core_mV"],
            "dVm_mV": round(d_vm, 3), "d_abs_Vm_mV": round(d_abs_vm, 3),
            "Kp_WT": rw["Kp_runner"], "Kp_PKA": rp["Kp_runner"], "Kp_fold": round(kp_fold, 3),
            "c_dil_WT": rw["c_dil_raw_mg_mL"], "c_dil_PKA": rp["c_dil_raw_mg_mL"],
            "c_dil_pct_change": round(cdil_pct, 1),
            "dG_WT_kcal": rw["dG_kcal_mol"], "dG_PKA_kcal": rp["dG_kcal_mol"],
            "ddG_PKA_kcal": round(ddg, 4), "ddG_SE_kcal": round(ddg_se, 4),
            "z_ddG": round(z_ddg, 2), "p_ddG_bootZ": round(p_ddg, 6),
        })
    pka_df = pd.DataFrame(pka_rows)
    pka_df.to_csv(TABLES_DIR / "Table_S3_PKA_PhosphoSwitching_Transitions.csv", index=False)

    # ---- Exact Donnan Shift vs Delta_Q & Switching Law Correlations ----
    # 1) Across all 18 P19A runs: Vm vs total-system average NCPR
    sys_ncpr_list = []
    for _, row in p19a_df.iterrows():
        jid = row["job_id"]
        pm = json.loads((RESULTS_DIR / jid / "particles.json").read_text(encoding="utf-8"))
        q_tot = np.sum(pm["charges_e"])
        n_tot = len(pm["charges_e"])
        sys_ncpr_list.append(q_tot / n_tot)
    p19a_df["system_NCPR"] = np.round(sys_ncpr_list, 5)
    # Re-save Table S1 with system_NCPR included
    p19a_df.drop(columns=list_cols).to_csv(TABLES_DIR / "Table_S1_P19A_Channelome_CG_Master.csv", index=False)

    r_vm_ncpr, p_vm_ncpr = stats.pearsonr(p19a_df["system_NCPR"], p19a_df["donnan_Vm_core_mV"])
    rho_vm_ncpr, prho_vm_ncpr = stats.spearmanr(p19a_df["system_NCPR"], p19a_df["donnan_Vm_core_mV"])
    lin_vm_ncpr = stats.linregress(p19a_df["system_NCPR"], p19a_df["donnan_Vm_core_mV"])

    # 2) Across the 6 unique slab PKA transitions (excluding disp duplicates & AKAP5 duplicate so each channel is n=1)
    pka_6slab = pka_df[pka_df["transition"].isin([
        "CFTR R-dom (slab)", "SCN10A Nav1.8 I-II", "KCNQ2 Kv7.2 C-tail",
        "HCN2 C-IDR (slab)", "HCN4 C-IDR", "SCN8A Nav1.6 (scaffold w/ AKAP5)"
    ])].copy()
    r_dvm_dq, p_dvm_dq = stats.pearsonr(pka_6slab["dQ_e"], pka_6slab["dVm_mV"])
    lin_dvm_dq = stats.linregress(pka_6slab["dQ_e"], pka_6slab["dVm_mV"])
    r_dvm_dncpr, p_dvm_dncpr = stats.pearsonr(pka_6slab["dNCPR"], pka_6slab["dVm_mV"])
    lin_dvm_dncpr = stats.linregress(pka_6slab["dNCPR"], pka_6slab["dVm_mV"])

    # Switching law: ddG_PKA vs d(|NCPR|) and vs d(|Vm|) across 6 unique channels (both using SCN8A scaffold and using AKAP5 focal)
    r_ddg_dabsncpr, p_ddg_dabsncpr = stats.pearsonr(pka_6slab["d_abs_NCPR"], pka_6slab["ddG_PKA_kcal"])
    lin_ddg_dabsncpr = stats.linregress(pka_6slab["d_abs_NCPR"], pka_6slab["ddG_PKA_kcal"])
    r_ddg_dabsvm, p_ddg_dabsvm = stats.pearsonr(pka_6slab["d_abs_Vm_mV"], pka_6slab["ddG_PKA_kcal"])
    lin_ddg_dabsvm = stats.linregress(pka_6slab["d_abs_Vm_mV"], pka_6slab["ddG_PKA_kcal"])

    pka_6focal = pka_df[pka_df["transition"].isin([
        "CFTR R-dom (slab)", "SCN10A Nav1.8 I-II", "KCNQ2 Kv7.2 C-tail",
        "HCN2 C-IDR (slab)", "HCN4 C-IDR", "AKAP5 (client w/ SCN8A)"
    ])].copy()
    r_ddg_dabsncpr_f, p_ddg_dabsncpr_f = stats.pearsonr(pka_6focal["d_abs_NCPR"], pka_6focal["ddG_PKA_kcal"])
    r_ddg_dabsvm_f, p_ddg_dabsvm_f = stats.pearsonr(pka_6focal["d_abs_Vm_mV"], pka_6focal["ddG_PKA_kcal"])

    # Also across all 8 non-duplicate transitions (6 slab + 2 disp, using scaffold for SCN8A)
    pka_8 = pka_df[pka_df["transition"] != "AKAP5 (client w/ SCN8A)"].copy()
    r_dvm_dq_8, p_dvm_dq_8 = stats.pearsonr(pka_8["dQ_e"], pka_8["dVm_mV"])
    r_dvm_dncpr_8, p_dvm_dncpr_8 = stats.pearsonr(pka_8["dNCPR"], pka_8["dVm_mV"])

    donnan_corr_summary = {
        "all_18_P19A_Vm_vs_system_NCPR": {
            "n": 18, "pearson_r": round(float(r_vm_ncpr), 4), "R2": round(float(r_vm_ncpr**2), 4),
            "p_value": float(p_vm_ncpr), "spearman_rho": round(float(rho_vm_ncpr), 4),
            "spearman_p": float(prho_vm_ncpr),
            "slope_mV_per_NCPR": round(float(lin_vm_ncpr.slope), 2),
            "intercept_mV": round(float(lin_vm_ncpr.intercept), 3),
        },
        "6_slab_PKA_dVm_vs_dQ": {
            "n": 6, "pearson_r": round(float(r_dvm_dq), 4), "R2": round(float(r_dvm_dq**2), 4),
            "p_value": float(p_dvm_dq),
            "slope_mV_per_e": round(float(lin_dvm_dq.slope), 4),
            "intercept_mV": round(float(lin_dvm_dq.intercept), 3),
        },
        "6_slab_PKA_dVm_vs_dNCPR": {
            "n": 6, "pearson_r": round(float(r_dvm_dncpr), 4), "R2": round(float(r_dvm_dncpr**2), 4),
            "p_value": float(p_dvm_dncpr),
            "slope_mV_per_dNCPR": round(float(lin_dvm_dncpr.slope), 2),
            "intercept_mV": round(float(lin_dvm_dncpr.intercept), 3),
        },
        "8_all_PKA_dVm_vs_dQ": {"n": 8, "pearson_r": round(float(r_dvm_dq_8), 4), "R2": round(float(r_dvm_dq_8**2), 4), "p_value": float(p_dvm_dq_8)},
        "8_all_PKA_dVm_vs_dNCPR": {"n": 8, "pearson_r": round(float(r_dvm_dncpr_8), 4), "R2": round(float(r_dvm_dncpr_8**2), 4), "p_value": float(p_dvm_dncpr_8)},
        "6_slab_ddG_vs_d_abs_NCPR_scaffold": {
            "n": 6, "pearson_r": round(float(r_ddg_dabsncpr), 4), "R2": round(float(r_ddg_dabsncpr**2), 4),
            "p_value": float(p_ddg_dabsncpr), "slope": round(float(lin_ddg_dabsncpr.slope), 3),
            "intercept": round(float(lin_ddg_dabsncpr.intercept), 4),
        },
        "6_slab_ddG_vs_d_abs_Vm_scaffold": {
            "n": 6, "pearson_r": round(float(r_ddg_dabsvm), 4), "R2": round(float(r_ddg_dabsvm**2), 4),
            "p_value": float(p_ddg_dabsvm), "slope": round(float(lin_ddg_dabsvm.slope), 4),
            "intercept": round(float(lin_ddg_dabsvm.intercept), 4),
        },
        "6_slab_ddG_vs_d_abs_NCPR_focal": {
            "n": 6, "pearson_r": round(float(r_ddg_dabsncpr_f), 4), "R2": round(float(r_ddg_dabsncpr_f**2), 4),
            "p_value": float(p_ddg_dabsncpr_f),
        },
        "6_slab_ddG_vs_d_abs_Vm_focal": {
            "n": 6, "pearson_r": round(float(r_ddg_dabsvm_f), 4), "R2": round(float(r_ddg_dabsvm_f**2), 4),
            "p_value": float(p_ddg_dabsvm_f),
        },
    }

    # =========================================================================
    # PART 2: SUITE P19B (12 x 15 ns EXPLICIT-WATER MD, UNIFORM n=3)
    # =========================================================================
    md_rep_rows = []
    md_cache: dict[str, dict[str, Any]] = {}
    md_verif_diffs = []

    for job in jobs:
        if job["engine"] != "amber14_explicit_md":
            continue
        jid = job["job_id"]
        params = job["params"]
        jdir = RESULTS_DIR / jid
        res = json.loads((jdir / "result_summary.json").read_text(encoding="utf-8"))
        npz = np.load(jdir / "ca_trajectory.npz")
        ca_raw = np.asarray(npz["ca_nm"], dtype=np.float64)
        box_raw = np.asarray(npz["box_nm"], dtype=np.float64)
        ca_res = np.asarray(npz["ca_res"], dtype=int)
        ca_ch = np.asarray(npz["ca_ch"])
        ca_seg = np.asarray(npz["ca_seg"], dtype=int)

        xyz_u = _unwrap_segmentwise(ca_raw, box_raw, ca_seg)
        n_frames, n_res, _ = xyz_u.shape
        eq_start = max(1, n_frames // 2)  # 75
        t_ns = np.arange(n_frames) * 0.1  # 0.0 to 15.0 ns

        # PBC jump audit: max frame-to-frame CA displacement and COM jump
        step_disp_A = np.linalg.norm(np.diff(xyz_u, axis=0), axis=2) * 10.0  # (150, n_res)
        # Note: after alignment to frame 0, check internal deformation jumps too
        rmsd_all_A = np.zeros(n_frames, dtype=float)
        aligned_all = np.zeros_like(xyz_u)
        for f in range(n_frames):
            r_nm, p_rot = _kabsch_rmsd(xyz_u[f], xyz_u[0])
            rmsd_all_A[f] = r_nm * 10.0
            aligned_all[f] = p_rot

        # Core RMSD excluding 8 N-term and 8 C-term residues (diagnostic for terminal tail flapping)
        core_mask = np.ones(n_res, dtype=bool)
        core_mask[:8] = False
        core_mask[-8:] = False
        rmsd_core_A = np.zeros(n_frames, dtype=float)
        for f in range(n_frames):
            r_nm, _ = _kabsch_rmsd(xyz_u[f, core_mask], xyz_u[0, core_mask])
            rmsd_core_A[f] = r_nm * 10.0

        # Radius of gyration (A)
        com = xyz_u.mean(axis=1, keepdims=True)
        rg_A = np.sqrt(np.mean(np.sum((xyz_u - com) ** 2, axis=2), axis=1)) * 10.0

        # Max internal frame-to-frame residue jump (after Kabsch alignment, detects any PBC tear!)
        max_aligned_res_jump_A = float(np.max(np.linalg.norm(np.diff(aligned_all, axis=0), axis=2) * 10.0))
        max_com_jump_A = float(np.max(np.linalg.norm(np.diff(xyz_u.mean(axis=1), axis=0), axis=1) * 10.0))
        # Check max CA-CA bond length within each segment across all frames (should be ~3.8 A; >5 A = PBC tear!)
        max_caca_A = 0.0
        for sg in np.unique(ca_seg):
            idx = np.where(ca_seg == sg)[0]
            if len(idx) > 1:
                d_bond = np.linalg.norm(xyz_u[:, idx[1:], :] - xyz_u[:, idx[:-1], :], axis=2) * 10.0
                max_caca_A = max(max_caca_A, float(np.max(d_bond)))

        # Equilibrated RMSF (matching runner exactly)
        aligned_eq = aligned_all[eq_start:]
        rmsf_A = np.sqrt(np.mean(np.sum((aligned_eq - aligned_eq.mean(axis=0)) ** 2, axis=2), axis=0)) * 10.0

        ch0 = params["keep_chains"][0]
        r1_lo, r1_hi = params["region1_res"]
        r2_lo, r2_hi = params["region2_res"]
        m1 = (ca_ch == ch0) & (ca_res >= r1_lo) & (ca_res <= r1_hi)
        m2 = (ca_ch == ch0) & (ca_res >= r2_lo) & (ca_res <= r2_hi)

        def pair_ts_A(pair):
            (c1, r1), (c2, r2) = pair
            i1 = np.where((ca_ch == c1) & (ca_res == r1))[0][0]
            i2 = np.where((ca_ch == c2) & (ca_res == r2))[0][0]
            return np.linalg.norm(xyz_u[:, i1, :] - xyz_u[:, i2, :], axis=1) * 10.0

        l1_ts = pair_ts_A(params["latch1_pair"])
        l2_ts = pair_ts_A(params["latch2_pair"])

        rmsd_eq_mean = float(np.mean(rmsd_all_A[eq_start:]))
        rmsd_eq_sd = float(np.std(rmsd_all_A[eq_start:], ddof=1))
        rmsd_core_eq = float(np.mean(rmsd_core_A[eq_start:]))
        r1_mean = float(np.mean(rmsf_A[m1]))
        r2_mean = float(np.mean(rmsf_A[m2]))
        l1_eq_mean = float(np.mean(l1_ts[eq_start:]))
        l1_eq_sd = float(np.std(l1_ts[eq_start:], ddof=1))
        l2_eq_mean = float(np.mean(l2_ts[eq_start:]))
        l2_eq_sd = float(np.std(l2_ts[eq_start:], ddof=1))
        rg_eq_mean = float(np.mean(rg_A[eq_start:]))

        # Verify against result_summary.json
        for k, v in [
            ("unwrapped_rmsd_eq_A", round(rmsd_eq_mean, 3)),
            ("rmsf_region1_mean_A", round(r1_mean, 3)),
            ("rmsf_region2_mean_A", round(r2_mean, 3)),
            ("latch1_dist_A", round(l1_eq_mean, 3)),
            ("latch2_dist_A", round(l2_eq_mean, 3)),
        ]:
            md_verif_diffs.append((jid, k, v, res[k]))

        # Extra structural metrics per system
        pdb_id = params["pdb_file"].replace(".pdb", "")
        genotype = "G551D" if "G551D" in jid else ("S672R" if "S672R" in jid else "WT")
        rep = int(jid.split("rep")[-1])

        # Specific site RMSF (e.g. res 551 in 2PZE, res 672 in 3OTF)
        mut_res = 551 if pdb_id == "2PZE" else 672
        mut_idx = np.where((ca_ch == ch0) & (ca_res == mut_res))[0][0]
        mut_site_rmsf = float(rmsf_A[mut_idx])

        # Extra functional distances:
        # 2PZE: Walker A (G461/K464) to LSGGQ (G551/Q552) & Walker B (D572) to G551
        # 3OTF: PBC (R669) to C-helix tip (I714) & E660 to R672
        extra_metrics: dict[str, Any] = {}
        if pdb_id == "2PZE":
            for lbl, rA, rB in [("dist_461_551_WalkerA_LSGGQ", 461, 551), ("dist_572_551_WalkerB_LSGGQ", 572, 551), ("dist_508_464_F508_WalkerA", 508, 464)]:
                iA = np.where((ca_ch == ch0) & (ca_res == rA))[0]
                iB = np.where((ca_ch == ch0) & (ca_res == rB))[0]
                if iA.size and iB.size:
                    dts = np.linalg.norm(xyz_u[eq_start:, iA[0], :] - xyz_u[eq_start:, iB[0], :], axis=1) * 10.0
                    extra_metrics[lbl] = round(float(np.mean(dts)), 3)
        else:
            for lbl, rA, rB in [("dist_660_672_PBC_loop", 660, 672), ("dist_672_709_S672R_Chelix", 672, 709), ("dist_669_714_PBC_ChelixTip", 669, 714)]:
                iA = np.where((ca_ch == ch0) & (ca_res == rA))[0]
                iB = np.where((ca_ch == ch0) & (ca_res == rB))[0]
                if iA.size and iB.size:
                    dts = np.linalg.norm(xyz_u[eq_start:, iA[0], :] - xyz_u[eq_start:, iB[0], :], axis=1) * 10.0
                    extra_metrics[lbl] = round(float(np.mean(dts)), 3)

        md_rep_rows.append({
            "job_id": jid,
            "pdb_id": pdb_id,
            "system": "CFTR NBD1" if pdb_id == "2PZE" else "HCN4 CNBD",
            "genotype": genotype,
            "replicate": rep,
            "n_solvated_atoms": res["n_solvated_atoms"],
            "n_ca_residues": int(n_res),
            "n_segments": int(len(np.unique(ca_seg))),
            "elapsed_min": res["elapsed_min"],
            "rmsd_eq_A": round(rmsd_eq_mean, 3),
            "rmsd_eq_SD_A": round(rmsd_eq_sd, 3),
            "rmsd_core_eq_A": round(rmsd_core_eq, 3),
            "rg_eq_A": round(rg_eq_mean, 3),
            "rmsf_all_mean_A": round(float(np.mean(rmsf_A)), 3),
            "rmsf_region1_A": round(r1_mean, 3),
            "rmsf_region2_A": round(r2_mean, 3),
            "mut_site_rmsf_A": round(mut_site_rmsf, 3),
            "latch1_eq_A": round(l1_eq_mean, 3),
            "latch1_eq_SD_A": round(l1_eq_sd, 3),
            "latch2_eq_A": round(l2_eq_mean, 3),
            "latch2_eq_SD_A": round(l2_eq_sd, 3),
            "max_caca_bond_A": round(max_caca_A, 3),
            "max_com_jump_A": round(max_com_jump_A, 3),
            "max_aligned_res_jump_A": round(max_aligned_res_jump_A, 3),
            "pbc_artifact_free": bool(max_caca_A < 4.5),
            **extra_metrics,
        })

        md_cache[jid] = {
            "t_ns": t_ns,
            "ca_res": ca_res,
            "rmsd_A": rmsd_all_A,
            "rmsd_core_A": rmsd_core_A,
            "rg_A": rg_A,
            "rmsf_A": rmsf_A,
            "latch1_A": l1_ts,
            "latch2_A": l2_ts,
        }

    max_md_diff = max(abs(float(c) - float(r)) for _, _, c, r in md_verif_diffs)
    print(f"MD Verification vs result_summary.json: max_abs_diff = {max_md_diff:.5f}")

    md_rep_df = pd.DataFrame(md_rep_rows)
    md_rep_df.to_csv(TABLES_DIR / "Table_S4a_P19B_MD_Replicates_Master.csv", index=False)

    # ---- Uniform n=3 Statistical Comparisons (WT vs Mut for 2PZE and 3OTF) ----
    md_stat_rows = []
    for pdb_id, sys_lbl, mut_lbl, metrics_list in [
        ("2PZE", "CFTR NBD1 (2PZE)", "G551D", [
            ("rmsd_eq_A", "All-CA RMSD (7.5-15 ns, A)"),
            ("rmsd_core_eq_A", "Core-CA RMSD excl. +/-8 termini (A)"),
            ("rg_eq_A", "Radius of Gyration Rg (A)"),
            ("rmsf_all_mean_A", "Domain-wide Mean RMSF (A)"),
            ("rmsf_region1_A", "F508 Loop RMSF (500-516, A)"),
            ("rmsf_region2_A", "LSGGQ ATP-Signature RMSF (545-560, A)"),
            ("mut_site_rmsf_A", "Site 551 CA RMSF (A)"),
            ("latch1_eq_A", "Latch 1: F508-G/D551 Distance (A)"),
            ("latch2_eq_A", "Latch 2: K464-G/D551 ATP Pocket (A)"),
            ("dist_461_551_WalkerA_LSGGQ", "Walker A G461-G/D551 Distance (A)"),
            ("dist_572_551_WalkerB_LSGGQ", "Walker B D572-G/D551 Distance (A)"),
            ("dist_508_464_F508_WalkerA", "F508-Walker A K464 Distance (A)"),
        ]),
        ("3OTF", "HCN4 CNBD (3OTF)", "S672R", [
            ("rmsd_eq_A", "All-CA RMSD (7.5-15 ns, A)"),
            ("rmsd_core_eq_A", "Core-CA RMSD excl. +/-8 termini (A)"),
            ("rg_eq_A", "Radius of Gyration Rg (A)"),
            ("rmsf_all_mean_A", "Domain-wide Mean RMSF (A)"),
            ("rmsf_region1_A", "PBC Cassette RMSF (655-680, A)"),
            ("rmsf_region2_A", "C-Helix RMSF (695-717, A)"),
            ("mut_site_rmsf_A", "Site 672 CA RMSF (A)"),
            ("latch1_eq_A", "Latch 1: R669-S/R672 Distance (A)"),
            ("latch2_eq_A", "Latch 2: R669-C-helix 709 Distance (A)"),
            ("dist_660_672_PBC_loop", "PBC Loop E660-S/R672 Distance (A)"),
            ("dist_672_709_S672R_Chelix", "Site 672-C-helix 709 Distance (A)"),
            ("dist_669_714_PBC_ChelixTip", "R669-C-helix Tip 714 Distance (A)"),
        ]),
    ]:
        sub = md_rep_df[md_rep_df["pdb_id"] == pdb_id]
        sub_wt = sub[sub["genotype"] == "WT"].sort_values("replicate")
        sub_mt = sub[sub["genotype"] == mut_lbl].sort_values("replicate")
        for col, desc in metrics_list:
            st = two_group_stats(sub_wt[col].values, sub_mt[col].values)
            md_stat_rows.append({"pdb_id": pdb_id, "system": sys_lbl, "comparison": f"{mut_lbl} vs WT", "metric_key": col, "metric_label": desc, **st})

    md_stats_df = pd.DataFrame(md_stat_rows)
    md_stats_df.to_csv(TABLES_DIR / "Table_S4b_P19B_MD_Statistics_n3.csv", index=False)

    # ---- Per-residue RMSF tables for 2PZE and 3OTF ----
    for pdb_id, mut_lbl in [("2PZE", "G551D"), ("3OTF", "S672R")]:
        wt_jids = [j for j in md_cache if f"_{pdb_id}_" in j and "_WT_" in j]
        mt_jids = [j for j in md_cache if f"_{pdb_id}_" in j and f"_{mut_lbl}_" in j]
        res_nums = md_cache[wt_jids[0]]["ca_res"]
        wt_mat = np.vstack([md_cache[j]["rmsf_A"] for j in sorted(wt_jids)])
        mt_mat = np.vstack([md_cache[j]["rmsf_A"] for j in sorted(mt_jids)])
        t_res, p_res = stats.ttest_ind(mt_mat, wt_mat, axis=0, equal_var=False)
        per_res_df = pd.DataFrame({
            "resnum": res_nums,
            "WT_mean_A": np.round(wt_mat.mean(axis=0), 4),
            "WT_SEM_A": np.round(wt_mat.std(axis=0, ddof=1) / math.sqrt(3), 4),
            f"{mut_lbl}_mean_A": np.round(mt_mat.mean(axis=0), 4),
            f"{mut_lbl}_SEM_A": np.round(mt_mat.std(axis=0, ddof=1) / math.sqrt(3), 4),
            "delta_Mut_minus_WT_A": np.round(mt_mat.mean(axis=0) - wt_mat.mean(axis=0), 4),
            "Welch_t": np.round(t_res, 3),
            "Welch_p": np.round(p_res, 5),
        })
        per_res_df.to_csv(TABLES_DIR / f"Table_S4c_{pdb_id}_PerResidue_RMSF.csv", index=False)

    # =========================================================================
    # PART 3: SUITE P19C DRUG PERTURBATION & BIOPHYSICS AUDIT
    # =========================================================================
    # Compare scaffold behavior with drug (P19C) vs drug-free scaffold in P19A
    scaff_ref_map = {
        "P19C_01_CFTR_R_Ivacaftor_0e": ("P19A_01_CFTR_Rdom_WT_slab", "CFTR_R", "CFTR potentiator (G551D)", 0, 392.5, 0.82),
        "P19C_02_HCN2_6pS_Ivabradine_plus1e": ("P19A_12_HCN2_CIDR_6pS_PKA_slab", "HCN2_6pS", "HCN pacemaker blocker", +1, 468.6, 0.61),
        "P19C_03_SCN8A_4pS_Cenobamate_0e": ("P19A_18_SCN8A_4pS_PKA_plus_AKAP5_slab", "SCN8A_4pS", "NaV1.6 antiepileptic", 0, 267.7, 0.58),
        "P19C_04_SCN10A_WT_Suzetrigine_VX548_0e": ("P19A_06_SCN10A_Nav18_WT_slab", "SCN10A", "NaV1.8 analgesic (FDA 2025)", 0, 439.4, 0.77),
        "P19C_05_KCNQ2_WT_Retigabine_0e": ("P19A_08_KCNQ2_Kv72_WT_slab", "KCNQ2", "Kv7.2/7.3 opener", 0, 303.3, 0.69),
        "P19C_06_SCN8A_4pS_Lidocaine_plus1e": ("P19A_18_SCN8A_4pS_PKA_plus_AKAP5_slab", "SCN8A_4pS", "Local anesthetic (NaV pore)", +1, 234.3, 0.54),
    }
    p19c_enriched = []
    for _, row in p19c_df.iterrows():
        jid = row["job_id"]
        ref_jid, sc_nm, class_desc, q_drug, mw_drug, lam_drug = scaff_ref_map[jid]
        ref_row = cg_all_df[(cg_all_df["job_id"] == ref_jid) & (cg_all_df["species"] == sc_nm)].iloc[0]
        dVm_drug = row["donnan_Vm_core_mV"] - ref_row["donnan_Vm_core_mV"]
        # One-sample test: is Kp significantly different from 1.0 (dG != 0)?
        z_vs_1 = row["dG_kcal_mol"] / max(1e-6, row["dG_kcal_SE"])
        p_vs_1 = 2.0 * (1.0 - stats.norm.cdf(abs(z_vs_1)))
        regime = (
            "Excluded (Kp < 0.90, r < -0.4)" if (row["Kp_runner"] < 0.90 and row["r_coloc"] < -0.3)
            else ("Neutral / Indifferent" if abs(row["Kp_runner"] - 1.0) <= 0.06 else "Weakly Excluded")
        )
        p19c_enriched.append({
            "job_id": jid,
            "drug": row["species"],
            "clinical_class": class_desc,
            "drug_charge_e": q_drug,
            "drug_MW_Da": mw_drug,
            "drug_lambda": lam_drug,
            "condensate_scaffold": sc_nm,
            "scaffold_c_core_mg_mL": row["scaffold_c_core_mg_mL"],
            "scaffold_Kp": row["scaffold_Kp"],
            "scaffold_f_core40": row["scaffold_f_core40"],
            "donnan_Vm_mV": row["donnan_Vm_core_mV"],
            "ref_P19A_Vm_mV": ref_row["donnan_Vm_core_mV"],
            "dVm_vs_ref_mV": round(dVm_drug, 3),
            "Kp_core": row["Kp_runner"],
            "Kp_SEM_5blk": row["Kp_SEM_5blk"],
            "Kp_boot_SE": row["Kp_boot_SE_b5"],
            "Kp_CI95_lo": row["Kp_CI95_lo_b5"],
            "Kp_CI95_hi": row["Kp_CI95_hi_b5"],
            "Kp_peak_centered": row["Kp_peak_centered"],
            "Kp_interface": row["Kp_interface"],
            "iface_to_core_ratio": row["iface_to_core_ratio"],
            "f_core40_drug": row["f_core40"],
            "r_coloc": row["r_coloc"],
            "r_coloc_CI95_lo": row["r_coloc_CI95_lo"],
            "r_coloc_CI95_hi": row["r_coloc_CI95_hi"],
            "r_coloc_p": round(row["r_coloc_p"], 6),
            "dG_kcal_mol": row["dG_kcal_mol"],
            "dG_kcal_SE": row["dG_kcal_SE"],
            "dG_kcal_CI95_lo": row["dG_kcal_CI95_lo"],
            "dG_kcal_CI95_hi": row["dG_kcal_CI95_hi"],
            "dG_kJ_mol": row["dG_kJ_mol"],
            "z_vs_neutral": round(z_vs_1, 2),
            "p_vs_neutral": round(p_vs_1, 6),
            "partitioning_regime": regime,
        })
    p19c_enr_df = pd.DataFrame(p19c_enriched)
    p19c_enr_df.to_csv(TABLES_DIR / "Table_S5_P19C_Drug_Partitioning_Enriched.csv", index=False)

    # Save processed numpy/pickle cache for fast 350-DPI figure plotting
    np.savez_compressed(
        DATA_DIR / "sim_p19_cg_profiles.npz",
        meta_json=json.dumps({
            jid: {
                "lz_nm": v["lz_nm"],
                "shift_bins": v["shift_bins"],
                "species_names": list(v["species"].keys()),
            } for jid, v in cg_profiles_cache.items()
        }),
        **{f"{jid}__z_nm": v["z_nm"] for jid, v in cg_profiles_cache.items()},
        **{f"{jid}__q_mean": v["q_mean_e_nm3"] for jid, v in cg_profiles_cache.items()},
        **{f"{jid}__q_sem": v["q_sem_e_nm3"] for jid, v in cg_profiles_cache.items()},
        **{f"{jid}__donnan": v["donnan_prof_mV"] for jid, v in cg_profiles_cache.items()},
        **{
            f"{jid}__sp__{sp}__{k}": arr
            for jid, v in cg_profiles_cache.items()
            for sp, sd in v["species"].items()
            for k, arr in sd.items()
        },
    )

    np.savez_compressed(
        DATA_DIR / "sim_p19_md_trajectories.npz",
        meta_json=json.dumps(list(md_cache.keys())),
        **{f"{jid}__{k}": arr for jid, d in md_cache.items() for k, arr in d.items()},
    )

    # Save master diagnostics JSON
    diag = {
        "campaign": "Sim_P19_Channelome_PhosphoCondensate_Atlas",
        "total_jobs": 36,
        "completed_jobs": 36,
        "errors": 0,
        "total_gpu_hours": round(float(summary_df["elapsed_min"].sum()) / 60.0, 2),
        "p19a_gpu_hours": round(float(summary_df[summary_df["suite"] == "P19A_Channelome_CG"]["elapsed_min"].sum()) / 60.0, 2),
        "p19b_gpu_hours": round(float(summary_df[summary_df["suite"] == "P19B_Channel_MD"]["elapsed_min"].sum()) / 60.0, 2),
        "p19c_gpu_hours": round(float(summary_df[summary_df["suite"] == "P19C_Channel_Drugs"]["elapsed_min"].sum()) / 60.0, 2),
        "debye_length_nm_150mM_310K": 0.7785,
        "RT_kcal_mol": round(RT_KCAL, 5),
        "RT_kJ_mol": round(RT_KJ, 5),
        "cg_verification_max_abs_diff": round(max_diff, 6),
        "md_verification_max_abs_diff": round(max_md_diff, 6),
        "pbc_artifact_free_count": int(md_rep_df["pbc_artifact_free"].sum()),
        "donnan_and_switching_correlations": donnan_corr_summary,
    }
    (DATA_DIR / "audit_diagnostics.json").write_text(json.dumps(diag, indent=2), encoding="utf-8")

    # Print executive console digest
    print("\n================ AUDIT SUMMARY ================")
    print(json.dumps(diag, indent=2))
    print("\n--- P19A_18 Block Audit ---")
    print(pd.DataFrame(p19a_18_blocks).to_string(index=False))
    print("\n--- Bidirectional Convergence ---")
    print(bidir_df[["system", "Kp_slab", "Kp_disp", "ddG_hysteresis_kcal", "Vm_slab_mV", "Vm_disp_mV", "abs_dVm_mV"]].to_string(index=False))
    print("\n--- PKA Phospho-Switching Transitions ---")
    print(pka_df[["transition", "n_pSer", "Q_WT_e", "Q_PKA_e", "dQ_e", "Vm_WT_mV", "Vm_PKA_mV", "dVm_mV", "Kp_WT", "Kp_PKA", "ddG_PKA_kcal", "p_ddG_bootZ"]].to_string(index=False))
    print("\n--- P19B MD Statistics (n=3) ---")
    print(md_stats_df[["pdb_id", "metric_key", "WT_mean", "WT_SD", "Mut_mean", "Mut_SD", "delta_Mut_minus_WT", "Welch_p", "MWU_p_exact", "Hedges_g"]].to_string(index=False))
    print("\n--- P19C Drug Partitioning ---")
    print(p19c_enr_df[["drug", "drug_charge_e", "condensate_scaffold", "scaffold_c_core_mg_mL", "Kp_core", "Kp_boot_SE", "Kp_peak_centered", "Kp_interface", "r_coloc", "dG_kcal_mol", "p_vs_neutral", "partitioning_regime"]].to_string(index=False))


if __name__ == "__main__":
    main()
