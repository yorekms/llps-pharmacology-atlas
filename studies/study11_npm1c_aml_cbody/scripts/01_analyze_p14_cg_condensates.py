#!/usr/bin/env python3
"""
Sim_P14 Complete CPU-ONLY Statistical & Condensate-Physics Analysis:
Suites P14A (18 CG jobs) & P14C (6 CG drug-sponge jobs) + Cross-Atlas Comparison
(Sim_P10_v2 NLRP3, Sim_P12 cGAS-dsDNA, Sim_P13 Tau/TDP-43, Clinical Genetics & 60 FDA Drugs).

STRICTLY CPU-ONLY (NumPy, SciPy, Pandas). Zero GPU / OpenMM calls.
"""
from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import optimize, stats

# Paths
CAMPAIGN_ROOT = Path(r"Z:\Matt\Sim_P14_NPM1c_AML_CBody_and_Oncology_DrugSponge")
RESULTS_DIR = CAMPAIGN_ROOT / "results"
MANIFEST_PATH = CAMPAIGN_ROOT / "p14_manifest.json"
LIVE_SUMMARY_CSV = CAMPAIGN_ROOT / "LIVE_SIM_P14_NPM1C_SUMMARY.csv"

OUT_ROOT = CAMPAIGN_ROOT / "01_COMPLETE_ANALYSIS_AND_FIGURES"
OUT_TABLES = OUT_ROOT / "03_Master_Tables_and_Statistics"
OUT_CACHE = OUT_TABLES / "cache"
OUT_TABLES.mkdir(parents=True, exist_ok=True)
OUT_CACHE.mkdir(parents=True, exist_ok=True)

# Optional external cross-atlas datasets
P10_CSV = Path(r"Z:\Matt\Sim_P10_v2_NLRP3_CG_kdh_Corrected\LIVE_SIM_P10_V2_CG_SUMMARY.csv")
P12_CSV = Path(r"Z:\Matt\Sim_P12_cGAS_STING_dsDNA_Condensate_Switch\LIVE_SIM_P12_CGAS_STING_SUMMARY.csv")
P13_CSV = Path(r"Z:\Matt\Sim_P13_Tau_TDP43_Aging_and_cMod_Rescue\LIVE_SIM_P13_TAU_TDP43_SUMMARY.csv")
CLINICAL_GENETICS_CSV = Path(r"C:\Users\patel\.gemini\antigravity\scratch\contact-site-idr-llps\results\clinical_condensate_genetics_tier1.csv")
FDA_60_CSV = Path(r"C:\Users\patel\.gemini\antigravity\scratch\contact-site-idr-llps\results\atlas_60_fda_drugs_condensate_reassessment.csv")

# Constants matching run_p14_npm1c_campaign.py exactly
R_KJ_MOL_K = 8.314462618e-3
T_K = 310.15
RT_KJ = R_KJ_MOL_K * T_K  # 2.57873 kJ/mol
RT_KCAL = RT_KJ / 4.184   # 0.61633 kcal/mol

CALVADOS2_AA: dict[str, tuple[float, float, float, float | None]] = {
    "A": (0.504, 0.337, 71.08, None),
    "R": (0.656, 0.730, 156.19, None),
    "N": (0.568, 0.371, 114.10, None),
    "D": (0.558, 0.092, 115.09, None),
    "C": (0.548, 0.562, 103.14, None),
    "Q": (0.602, 0.393, 128.13, None),
    "E": (0.592, 0.071, 129.12, None),
    "G": (0.450, 0.706, 57.05, None),
    "H": (0.608, 0.409, 137.14, None),
    "I": (0.618, 0.513, 113.16, None),
    "L": (0.618, 0.555, 113.16, None),
    "K": (0.636, 0.138, 128.17, None),
    "M": (0.618, 0.517, 131.20, None),
    "F": (0.636, 0.891, 147.18, None),
    "P": (0.556, 0.347, 97.12, None),
    "S": (0.518, 0.447, 87.08, None),
    "T": (0.562, 0.267, 101.11, None),
    "W": (0.678, 0.993, 186.21, None),
    "Y": (0.646, 0.951, 163.18, None),
    "V": (0.586, 0.293, 99.13, None),
    "p": (0.560, 0.200, 167.08, None),
    "v": (0.660, 0.840, 434.2, +0.5),
    "i": (0.610, 0.680, 246.8, +1.0),
    "o": (0.610, 0.650, 247.3, 0.0),
    "x": (0.620, 0.720, 271.8, +0.5),
    "r": (0.630, 0.660, 315.4, +0.5),
    "c": (0.590, 0.460, 234.2, -1.0),
}


def compute_physical_k_dh(temp_k: float, ionic_m: float) -> tuple[float, float, float]:
    eps_r = 5321.0 / temp_k + 233.76 - 0.9297 * temp_k + 0.001417 * temp_k**2 - 8.292e-7 * temp_k**3
    bjerrum = 1.602176634e-19**2 / (4.0 * math.pi * 8.8541878128e-12 * eps_r * 1.380649e-23 * temp_k) * 1e9
    k_dh = math.sqrt(8.0 * math.pi * bjerrum * ionic_m * 6.02214076e23 * 1e-24)
    felec = 138.935458 / eps_r
    return k_dh, felec, 1.0 / k_dh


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


def compute_das_pappu_kappa(seq: str) -> float:
    """Compute charge-patterning parameter delta (proxy for Das-Pappu kappa using 5- and 6-residue blobs)."""
    pos = sum(1 for a in seq if a in ("K", "R"))
    neg = sum(1 for a in seq if a in ("D", "E"))
    n = len(seq)
    if n < 10 or pos == 0 or neg == 0:
        return float("nan")
    f_pos = pos / n
    f_neg = neg / n
    sigma_global = ((f_pos - f_neg) ** 2) / (f_pos + f_neg)

    def _delta(blob: int) -> float:
        vals = []
        for i in range(n - blob + 1):
            sub = seq[i : i + blob]
            fp = sum(1 for a in sub if a in ("K", "R")) / blob
            fn = sum(1 for a in sub if a in ("D", "E")) / blob
            sig = ((fp - fn) ** 2) / (fp + fn) if (fp + fn) > 0 else 0.0
            vals.append((sig - sigma_global) ** 2)
        return float(np.mean(vals))

    # Normalize by exact max-segregated sequence (all K/R then all neutral then all D/E)
    seq_max = "K" * pos + "A" * (n - pos - neg) + "E" * neg

    def _delta_seq(s: str) -> float:
        d_list = []
        for blob in (5, 6):
            vals = []
            for i in range(len(s) - blob + 1):
                sub = s[i : i + blob]
                fp = sum(1 for a in sub if a in ("K", "R")) / blob
                fn = sum(1 for a in sub if a in ("D", "E")) / blob
                sig = ((fp - fn) ** 2) / (fp + fn) if (fp + fn) > 0 else 0.0
                vals.append((sig - sigma_global) ** 2)
            d_list.append(float(np.mean(vals)))
        return float(np.mean(d_list))

    d_obs = _delta_seq(seq)
    d_max = _delta_seq(seq_max)
    return float(d_obs / d_max) if d_max > 1e-12 else 0.0


def sequence_biophysics(name: str, seq: str, valency: int, folded_shield: bool, ph: float = 7.4) -> dict[str, Any]:
    n = len(seq)
    is_prot = n >= 10
    fold_start = n - 52 if (folded_shield and n > 60) else n
    qs, lams, masses = [], [], []
    for ri, aa in enumerate(seq):
        sig, lam0, m_da, _ = CALVADOS2_AA.get(aa, CALVADOS2_AA["S"])
        if ri >= fold_start:
            lam0 = lam0 * 0.55
        qv = residue_charge_hh(aa, ph)
        if is_prot and valency == 1 and ri == 0:
            qv += 0.5
        if is_prot and ri == n - 1:
            qv -= 0.5
        qs.append(qv)
        lams.append(lam0)
        masses.append(m_da)
    q_arm = float(np.sum(qs))
    q_mol = q_arm * valency
    mw_kda = (float(np.sum(masses)) * valency + (450.0 * valency if valency > 1 else 0.0)) / 1000.0
    n_pos = sum(1 for a in seq if a in ("K", "R"))
    n_neg = sum(1 for a in seq if a in ("D", "E"))
    n_aro = sum(1 for a in seq if a in ("F", "Y", "W"))
    fcr = (n_pos + n_neg) / n if is_prot else float("nan")
    ncpr = q_arm / n if is_prot else q_arm
    kappa = compute_das_pappu_kappa(seq) if is_prot else float("nan")
    return {
        "species": name,
        "type": "Protein/IDR" if is_prot else "Small-Molecule Probe",
        "length_beads": n,
        "oligomer_valency": valency,
        "folded_cterm_shield": folded_shield,
        "mw_kda": round(mw_kda, 3),
        "Q_monomer_pH74": round(q_arm, 2),
        "Q_molecule_pH74": round(q_mol, 2),
        "n_pos_KR": n_pos,
        "n_neg_DE": n_neg,
        "n_aro_FYW": n_aro,
        "frac_aro": round(n_aro / n, 4) if is_prot else float("nan"),
        "FCR": round(fcr, 4) if not math.isnan(fcr) else None,
        "NCPR": round(ncpr, 4),
        "kappa_charge_seg": round(kappa, 4) if not math.isnan(kappa) else None,
        "mean_lambda_CALVADOS2": round(float(np.mean(lams)), 4),
        "sum_lambda_arm": round(float(np.sum(lams)), 2),
    }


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


def welch_contrast(label: str, metric: str, a: np.ndarray, b: np.ndarray, name_a: str, name_b: str) -> dict[str, Any]:
    t_stat, p_welch = stats.ttest_ind(a, b, equal_var=False)
    try:
        u_stat, p_mwu = stats.mannwhitneyu(a, b, alternative="two-sided")
    except Exception:
        u_stat, p_mwu = float("nan"), float("nan")
    ma, mb = float(np.mean(a)), float(np.mean(b))
    sa, sb = float(np.std(a, ddof=1) / math.sqrt(len(a))), float(np.std(b, ddof=1) / math.sqrt(len(b)))
    diff = ma - mb
    ratio = ma / mb if abs(mb) > 1e-12 else float("nan")
    g = hedges_g(a, b)
    return {
        "contrast": label,
        "metric": metric,
        "group_A": name_a,
        "group_B": name_b,
        "n_A": len(a),
        "n_B": len(b),
        "mean_A": round(ma, 4),
        "SEM_A": round(sa, 4),
        "mean_B": round(mb, 4),
        "SEM_B": round(sb, 4),
        "diff_A_minus_B": round(diff, 4),
        "fold_ratio_A_over_B": round(ratio, 4) if math.isfinite(ratio) else None,
        "welch_t": round(float(t_stat), 4) if math.isfinite(t_stat) else None,
        "welch_p": float(p_welch) if math.isfinite(p_welch) else None,
        "mwu_p": float(p_mwu) if math.isfinite(p_mwu) else None,
        "hedges_g": round(g, 3) if math.isfinite(g) else None,
    }


def fit_tanh_profile(z_nm: np.ndarray, rho: np.ndarray, lz: float) -> dict[str, float | None]:
    """Fit symmetric slab density profile rho(z) = c_dil + 0.5*(c_den - c_dil)*(1 - tanh((|z - zc| - z0)/w))."""
    try:
        zc = 0.5 * lz
        r = np.abs(z_nm - zc)
        c_max = float(np.percentile(rho, 95))
        c_min = float(np.percentile(rho, 10))
        if c_max - c_min < 2.0:
            return {"tanh_c_dense": None, "tanh_c_dil": None, "tanh_halfwidth_nm": None, "tanh_interface_w_nm": None, "tanh_r2": None}

        def model(r_in, c_den, c_dil, z0, w):
            return c_dil + 0.5 * (c_den - c_dil) * (1.0 - np.tanh((r_in - z0) / w))

        p0 = [c_max, max(0.0, c_min), 0.16 * lz, 3.0]
        bounds = ([0.0, 0.0, 2.0, 0.4], [c_max * 2.5 + 10.0, c_max, 0.42 * lz, 25.0])
        popt, _ = optimize.curve_fit(model, r, rho, p0=p0, bounds=bounds, maxfev=8000)
        pred = model(r, *popt)
        ss_res = float(np.sum((rho - pred) ** 2))
        ss_tot = float(np.sum((rho - np.mean(rho)) ** 2))
        r2 = 1.0 - ss_res / max(1e-12, ss_tot)
        return {
            "tanh_c_dense": round(float(popt[0]), 3),
            "tanh_c_dil": round(float(popt[1]), 4),
            "tanh_halfwidth_nm": round(float(popt[2]), 2),
            "tanh_interface_w_nm": round(float(popt[3]), 2),
            "tanh_r2": round(r2, 4),
        }
    except Exception:
        return {"tanh_c_dense": None, "tanh_c_dil": None, "tanh_halfwidth_nm": None, "tanh_interface_w_nm": None, "tanh_r2": None}


def analyze_cg_suite() -> None:
    manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    cg_jobs = [j for j in manifest["jobs"] if "calvados" in j["engine"]]
    print(f"[P14 CG] Analyzing {len(cg_jobs)} CALVADOS-2 CG simulations on CPU...")

    # 1. Sequence & Probe Biophysics Table
    seen_species: dict[tuple[str, bool, int], dict[str, Any]] = {}
    for j in cg_jobs:
        ph = float(j["params"].get("pH", 7.4))
        for c in j["params"]["components"]:
            key = (c["name"], bool(c.get("folded_cterm_shield", False)), int(c.get("oligomer_valency", 1)))
            if key not in seen_species:
                seen_species[key] = sequence_biophysics(
                    c["name"], c["sequence"], int(c.get("oligomer_valency", 1)), bool(c.get("folded_cterm_shield", False)), ph
                )
    df_seq = pd.DataFrame(list(seen_species.values()))
    df_seq.to_csv(OUT_TABLES / "TableS1_Sequence_and_Probe_Biophysics.csv", index=False)
    print(f"  Saved TableS1 ({len(df_seq)} unique species/probes)")

    # 2. Per-job and per-species detailed trajectory analysis
    job_rows = []
    species_rows = []
    block_store: dict[str, dict[str, dict[str, list[float]]]] = {}
    profile_cache: dict[str, Any] = {}

    for j in cg_jobs:
        jid = j["job_id"]
        suite = j["suite"]
        params = j["params"]
        jdir = RESULTS_DIR / jid
        res = json.loads((jdir / "result_summary.json").read_text(encoding="utf-8"))
        npz = np.load(jdir / "species_z_profiles.npz", allow_pickle=True)
        lz = float(npz["lz_nm"])
        z_bins = 80
        z_centers = (np.arange(z_bins) + 0.5) * (lz / z_bins) - 0.5 * lz

        # Exact runner slices + interfacial shell slice
        core_sl = slice(int(z_bins * 0.42), int(z_bins * 0.58))    # 33..46 (13 bins, central 16%)
        core40_sl = slice(int(z_bins * 0.30), int(z_bins * 0.70))  # 24..56 (32 bins, central 40%)
        dil_idx = np.r_[0 : int(z_bins * 0.18), int(z_bins * 0.82) : z_bins]  # outer 36%
        shell_idx = np.r_[int(z_bins * 0.24) : int(z_bins * 0.42), int(z_bins * 0.58) : int(z_bins * 0.76)]  # interfacial shell

        ionic_m = float(params["ionic_M"])
        temp_k = float(params.get("temperature_K", 310.15))
        k_dh, felec, ld_calc = compute_physical_k_dh(temp_k, ionic_m)
        focal = params["focal_species"]
        scaffold = params["scaffold_species"]
        comp_names = [c["name"] for c in params["components"]]

        mean_profiles: dict[str, np.ndarray] = {}
        sem_profiles: dict[str, np.ndarray] = {}
        time_fcore40: dict[str, np.ndarray] = {}
        time_kp: dict[str, np.ndarray] = {}
        block_store[jid] = {}

        for nm in comp_names:
            arr = np.asarray(npz[nm], dtype=np.float64)  # (n_frames, 80)
            n_frames = arr.shape[0]
            eq = arr[n_frames // 2 :]  # frames 50..99
            blocks = np.array_split(eq, 5)
            b_means = np.asarray([np.mean(b, axis=0) for b in blocks])  # (5, 80)

            mean_p = np.mean(eq, axis=0)
            sem_p = np.std(b_means, axis=0, ddof=1) / math.sqrt(len(blocks))
            mean_profiles[nm] = mean_p
            sem_profiles[nm] = sem_p

            # Time series across all 100 frames
            f40_t = np.sum(arr[:, core40_sl], axis=1) / np.maximum(1e-8, np.sum(arr, axis=1))
            cd_t = np.mean(arr[:, core_sl], axis=1)
            cdil_t = np.maximum(0.02, np.mean(arr[:, dil_idx], axis=1))
            kp_t = cd_t / cdil_t
            time_fcore40[nm] = f40_t
            time_kp[nm] = kp_t

            # Equilibrium scalar metrics
            c_dense = float(np.mean(mean_p[core_sl]))
            c_dil_raw = float(np.mean(mean_p[dil_idx]))
            c_shell = float(np.mean(mean_p[shell_idx]))
            c_dil_clip = max(0.02, c_dil_raw)
            kp_clip = c_dense / c_dil_clip
            kp_raw = c_dense / c_dil_raw if c_dil_raw > 1e-6 else float("inf")
            f_core40 = float(np.sum(mean_p[core40_sl]) / max(1e-8, np.sum(mean_p)))
            f_inner16 = float(np.sum(mean_p[core_sl]) / max(1e-8, np.sum(mean_p)))
            f_shell = float(np.sum(mean_p[shell_idx]) / max(1e-8, np.sum(mean_p)))
            shell_to_core = c_shell / max(1e-6, c_dense)

            # Block metrics (5 independent equilibrium blocks)
            b_cd = [float(np.mean(b[:, core_sl])) for b in blocks]
            b_cdil_raw = [float(np.mean(b[:, dil_idx])) for b in blocks]
            b_kp = [float(np.mean(b[:, core_sl])) / max(0.02, float(np.mean(b[:, dil_idx]))) for b in blocks]
            b_log10kp = [math.log10(max(1e-6, v)) for v in b_kp]
            b_f40 = [float(np.sum(b[:, core40_sl]) / max(1e-8, np.sum(b))) for b in blocks]
            b_dg_kj = [-RT_KJ * math.log(max(1e-6, v)) for v in b_kp]
            b_dg_kcal = [-RT_KCAL * math.log(max(1e-6, v)) for v in b_kp]

            block_store[jid][nm] = {
                "c_dense": b_cd,
                "c_dil_raw": b_cdil_raw,
                "Kp": b_kp,
                "log10_Kp": b_log10kp,
                "f_core40": b_f40,
                "dG_kJ": b_dg_kj,
                "dG_kcal": b_dg_kcal,
            }

            kp_sem = float(np.std(b_kp, ddof=1) / math.sqrt(len(b_kp)))
            f40_sem = float(np.std(b_f40, ddof=1) / math.sqrt(len(b_f40)))
            dg_kj = -RT_KJ * math.log(max(1e-6, kp_clip))
            dg_kcal = -RT_KCAL * math.log(max(1e-6, kp_clip))
            dg_kcal_sem = float(np.std(b_dg_kcal, ddof=1) / math.sqrt(len(b_dg_kcal)))

            # Tanh interfacial fit on scaffold/dense proteins
            tanh_fit = fit_tanh_profile(z_centers, mean_p, lz)

            # Drift check: last 25 frames vs frames 50-74
            f40_q3 = float(np.mean(f40_t[50:75]))
            f40_q4 = float(np.mean(f40_t[75:100]))

            species_rows.append({
                "job_id": jid,
                "suite": suite,
                "ionic_M": ionic_m,
                "debye_length_nm": round(ld_calc, 4),
                "init_geometry": params["init_geometry"],
                "species": nm,
                "is_focal": nm == focal,
                "is_scaffold": nm == scaffold,
                "n_frames": n_frames,
                "c_dense_mg_mL": round(c_dense, 3),
                "c_dil_raw_mg_mL": round(c_dil_raw, 4),
                "c_shell_mg_mL": round(c_shell, 3),
                "Kp_clipped": round(kp_clip, 3),
                "Kp_SEM": round(kp_sem, 3),
                "Kp_unclipped": round(kp_raw, 2) if math.isfinite(kp_raw) else None,
                "log10_Kp": round(math.log10(max(1e-6, kp_clip)), 4),
                "dG_transfer_kJ_mol": round(dg_kj, 3),
                "dG_transfer_kcal_mol": round(dg_kcal, 3),
                "dG_kcal_SEM": round(dg_kcal_sem, 3),
                "f_core40": round(f_core40, 4),
                "f_core40_SEM": round(f40_sem, 4),
                "f_inner16": round(f_inner16, 4),
                "f_shell": round(f_shell, 4),
                "shell_to_core_ratio": round(shell_to_core, 4),
                "f_core40_drift_Q4_minus_Q3": round(f40_q4 - f40_q3, 4),
                **tanh_fit,
            })

        # Full pairwise Pearson r_coloc (all pairs, plus block-level SEM)
        pair_corrs: dict[str, float] = {}
        for i in range(len(comp_names)):
            for k in range(i + 1, len(comp_names)):
                n1, n2 = comp_names[i], comp_names[k]
                p1, p2 = mean_profiles[n1], mean_profiles[n2]
                if np.std(p1) > 1e-9 and np.std(p2) > 1e-9:
                    r_val = float(np.corrcoef(p1, p2)[0, 1])
                else:
                    r_val = float("nan")
                pair_corrs[f"r({n1},{n2})"] = round(r_val, 4)

        # Specific key correlations for job-level master table
        r_scaf_c2 = pair_corrs.get(f"r({comp_names[0]},{comp_names[1]})") if len(comp_names) >= 2 else None
        r_focal_scaf = None
        r_focal_kmt2a = None
        if focal != scaffold:
            r_focal_scaf = pair_corrs.get(f"r({scaffold},{focal})") or pair_corrs.get(f"r({focal},{scaffold})")
        if "KMT2A_IDR" in comp_names and focal != "KMT2A_IDR":
            r_focal_kmt2a = pair_corrs.get(f"r(KMT2A_IDR,{focal})") or pair_corrs.get(f"r({focal},KMT2A_IDR)")

        # Focal row lookup
        f_row = next(r for r in species_rows if r["job_id"] == jid and r["species"] == focal)
        s_row = next(r for r in species_rows if r["job_id"] == jid and r["species"] == scaffold)
        k_row = next((r for r in species_rows if r["job_id"] == jid and r["species"] == "KMT2A_IDR"), None)

        job_rows.append({
            "job_id": jid,
            "suite": suite,
            "worker_id": res.get("worker_id", ""),
            "elapsed_min": res.get("elapsed_min", None),
            "particle_count": res.get("particle_count", None),
            "ionic_M": ionic_m,
            "debye_length_nm": round(ld_calc, 4),
            "debye_runner_nm": res.get("debye_length_nm", None),
            "debye_verified": abs(ld_calc - float(res.get("debye_length_nm", -1))) < 0.0005,
            "init_geometry": params["init_geometry"],
            "lz_nm": round(lz, 2),
            "scaffold_species": scaffold,
            "focal_species": focal,
            "Kp_focal": f_row["Kp_clipped"],
            "Kp_focal_SEM": f_row["Kp_SEM"],
            "Kp_focal_unclipped": f_row["Kp_unclipped"],
            "c_dense_focal_mg_mL": f_row["c_dense_mg_mL"],
            "c_dil_raw_focal_mg_mL": f_row["c_dil_raw_mg_mL"],
            "f_core40_focal": f_row["f_core40"],
            "f_core40_focal_SEM": f_row["f_core40_SEM"],
            "dG_focal_kcal_mol": f_row["dG_transfer_kcal_mol"],
            "dG_focal_kcal_SEM": f_row["dG_kcal_SEM"],
            "shell_to_core_focal": f_row["shell_to_core_ratio"],
            "Kp_scaffold": s_row["Kp_clipped"],
            "f_core40_scaffold": s_row["f_core40"],
            "c_dense_scaffold_mg_mL": s_row["c_dense_mg_mL"],
            "Kp_KMT2A": k_row["Kp_clipped"] if k_row else None,
            "f_core40_KMT2A": k_row["f_core40"] if k_row else None,
            "r_coloc_runner_sp0_sp1": res.get("r_coloc", None),
            "r_coloc_focal_vs_scaffold": r_focal_scaf,
            "r_coloc_focal_vs_KMT2A": r_focal_kmt2a,
            "all_pair_corrs": json.dumps(pair_corrs),
        })

        profile_cache[jid] = {
            "lz_nm": lz,
            "z_centers": z_centers.tolist(),
            "species": comp_names,
            "mean_profiles": {k: v.tolist() for k, v in mean_profiles.items()},
            "sem_profiles": {k: v.tolist() for k, v in sem_profiles.items()},
            "time_fcore40": {k: v.tolist() for k, v in time_fcore40.items()},
            "time_kp": {k: v.tolist() for k, v in time_kp.items()},
            "pair_corrs": pair_corrs,
        }

    df_jobs = pd.DataFrame(job_rows)
    df_species = pd.DataFrame(species_rows)
    df_jobs.to_csv(OUT_TABLES / "Table1_Master_CG_Condensate_and_DrugSponge_Summary.csv", index=False)
    df_species.to_csv(OUT_TABLES / "TableS2_AllSpecies_Detailed_Thermodynamics_and_Interfaces.csv", index=False)

    # 3. Slab vs Dispersed Convergence Audit (Suite P14A: 9 paired conditions)
    p14a_pairs = [
        ("1. NPM1_WT Pentamer Alone", "P14A_01_NPM1_WT_Pentamer_slab", "P14A_02_NPM1_WT_Pentamer_disp", "NPM1_WT"),
        ("2. NPM1c_W288fs Pentamer Alone", "P14A_03_NPM1c_W288fs_Pentamer_slab", "P14A_04_NPM1c_W288fs_Pentamer_disp", "NPM1c_W288fs"),
        ("3. NPM1_WT + KMT2A", "P14A_05_NPM1_WT_KMT2A_slab", "P14A_06_NPM1_WT_KMT2A_disp", "KMT2A_IDR"),
        ("4. NPM1c_W288fs + KMT2A (AML C-Body)", "P14A_07_NPM1c_W288fs_KMT2A_CBody_slab", "P14A_08_NPM1c_W288fs_KMT2A_CBody_disp", "KMT2A_IDR"),
        ("5. 3-Comp: NPM1c + KMT2A + NUP98-FG", "P14A_09_NPM1c_KMT2A_NUP98FG_3Comp_slab", "P14A_10_NPM1c_KMT2A_NUP98FG_3Comp_disp", "NUP98_FG"),
        ("6. 3-Comp: NPM1c + KMT2A + Menin-IDR", "P14A_11_NPM1c_KMT2A_Menin_Client_slab", "P14A_12_NPM1c_KMT2A_Menin_Client_disp", "Menin_IDR"),
        ("7. Kill-Switch #1: AcidicNull + KMT2A", "P14A_13_KillSwitch_AcidicNull_KMT2A_slab", "P14A_14_KillSwitch_AcidicNull_KMT2A_disp", "KMT2A_IDR"),
        ("8. Kill-Switch #2: NES4A + KMT2A", "P14A_15_KillSwitch_NES4A_KMT2A_slab", "P14A_16_KillSwitch_NES4A_KMT2A_disp", "KMT2A_IDR"),
        ("9. High-Salt 300 mM Falsifier", "P14A_17_NPM1c_KMT2A_HighSalt300mM_slab", "P14A_18_NPM1c_KMT2A_HighSalt300mM_disp", "KMT2A_IDR"),
    ]
    conv_rows = []
    for cond, j_sl, j_dp, sp in p14a_pairs:
        r_sl = df_jobs.loc[df_jobs["job_id"] == j_sl].iloc[0]
        r_dp = df_jobs.loc[df_jobs["job_id"] == j_dp].iloc[0]
        conv_rows.append({
            "condition": cond,
            "focal_species": sp,
            "Kp_slab": r_sl["Kp_focal"],
            "Kp_slab_SEM": r_sl["Kp_focal_SEM"],
            "Kp_disp": r_dp["Kp_focal"],
            "Kp_disp_SEM": r_dp["Kp_focal_SEM"],
            "f_core40_slab": r_sl["f_core40_focal"],
            "f_core40_disp": r_dp["f_core40_focal"],
            "delta_f_core40_slab_minus_disp": round(r_sl["f_core40_focal"] - r_dp["f_core40_focal"], 4),
            "r_coloc_scaf_kmt2a_slab": r_sl["r_coloc_runner_sp0_sp1"],
            "r_coloc_scaf_kmt2a_disp": r_dp["r_coloc_runner_sp0_sp1"],
            "r_coloc_focal_scaf_slab": r_sl["r_coloc_focal_vs_scaffold"],
            "r_coloc_focal_scaf_disp": r_dp["r_coloc_focal_vs_scaffold"],
            "dG_slab_kcal": r_sl["dG_focal_kcal_mol"],
            "dG_disp_kcal": r_dp["dG_focal_kcal_mol"],
        })
    df_conv = pd.DataFrame(conv_rows)
    df_conv.to_csv(OUT_TABLES / "Table2_P14A_Slab_vs_Dispersed_Convergence.csv", index=False)

    # 4. Hypothesis Testing Matrix (Block-level Welch t-tests, MWU, Hedges' g)
    stat_rows = []
    contrasts = [
        # P14A C-body ignition & kill-switches (Slab)
        ("P14A: W288fs+KMT2A vs WT+KMT2A (Slab)", "P14A_07_NPM1c_W288fs_KMT2A_CBody_slab", "KMT2A_IDR", "P14A_05_NPM1_WT_KMT2A_slab", "KMT2A_IDR"),
        ("P14A: W288fs+KMT2A vs AcidicNull (Slab)", "P14A_07_NPM1c_W288fs_KMT2A_CBody_slab", "KMT2A_IDR", "P14A_13_KillSwitch_AcidicNull_KMT2A_slab", "KMT2A_IDR"),
        ("P14A: W288fs+KMT2A vs NES4A (Slab)", "P14A_07_NPM1c_W288fs_KMT2A_CBody_slab", "KMT2A_IDR", "P14A_15_KillSwitch_NES4A_KMT2A_slab", "KMT2A_IDR"),
        ("P14A: NES4A vs AcidicNull (Slab)", "P14A_15_KillSwitch_NES4A_KMT2A_slab", "KMT2A_IDR", "P14A_13_KillSwitch_AcidicNull_KMT2A_slab", "KMT2A_IDR"),
        ("P14A: W288fs+KMT2A 150mM vs 300mM (Slab)", "P14A_07_NPM1c_W288fs_KMT2A_CBody_slab", "KMT2A_IDR", "P14A_17_NPM1c_KMT2A_HighSalt300mM_slab", "KMT2A_IDR"),
        ("P14A: W288fs Alone vs WT Alone (Slab)", "P14A_03_NPM1c_W288fs_Pentamer_slab", "NPM1c_W288fs", "P14A_01_NPM1_WT_Pentamer_slab", "NPM1_WT"),
        ("P14A: AcidicNull vs WT+KMT2A (Disp)", "P14A_14_KillSwitch_AcidicNull_KMT2A_disp", "KMT2A_IDR", "P14A_06_NPM1_WT_KMT2A_disp", "KMT2A_IDR"),
        ("P14A: NES4A vs AcidicNull (Disp)", "P14A_16_KillSwitch_NES4A_KMT2A_disp", "KMT2A_IDR", "P14A_14_KillSwitch_AcidicNull_KMT2A_disp", "KMT2A_IDR"),
        # P14A 3-component client sorting
        ("P14A: NUP98-FG vs Menin-IDR in C-Body (Slab)", "P14A_09_NPM1c_KMT2A_NUP98FG_3Comp_slab", "NUP98_FG", "P14A_11_NPM1c_KMT2A_Menin_Client_slab", "Menin_IDR"),
        ("P14A: KMT2A in 3-Comp NUP98 vs 2-Comp C-Body (Slab)", "P14A_09_NPM1c_KMT2A_NUP98FG_3Comp_slab", "KMT2A_IDR", "P14A_07_NPM1c_W288fs_KMT2A_CBody_slab", "KMT2A_IDR"),
        ("P14A: KMT2A in 3-Comp Menin vs 2-Comp C-Body (Slab)", "P14A_11_NPM1c_KMT2A_Menin_Client_slab", "KMT2A_IDR", "P14A_07_NPM1c_W288fs_KMT2A_CBody_slab", "KMT2A_IDR"),
        # P14C Drug Sponge & IMAT_MOD1 Escape
        ("P14C: Imatinib (+2) vs IMAT_MOD1 (0) Escape", "P14C_02_DrugPart_Imatinib_Cat2_in_NPM1c", "Imatinib_Cat2", "P14C_03_DrugPart_IMAT_MOD1_Neutral_in_NPM1c", "IMAT_MOD1_Neutral"),
        ("P14C: Venetoclax (+1) vs IMAT_MOD1 (0)", "P14C_01_DrugPart_Venetoclax_Cat1_in_NPM1c", "Venetoclax_Cat1", "P14C_03_DrugPart_IMAT_MOD1_Neutral_in_NPM1c", "IMAT_MOD1_Neutral"),
        ("P14C: Revumenib (+1) vs IMAT_MOD1 (0)", "P14C_05_DrugPart_Revumenib_Cat1_in_NPM1c", "Revumenib_Cat1", "P14C_03_DrugPart_IMAT_MOD1_Neutral_in_NPM1c", "IMAT_MOD1_Neutral"),
        ("P14C: Doxorubicin (+1) vs IMAT_MOD1 (0)", "P14C_04_DrugPart_Doxorubicin_Cat1_in_NPM1c", "Doxorubicin_Cat1", "P14C_03_DrugPart_IMAT_MOD1_Neutral_in_NPM1c", "IMAT_MOD1_Neutral"),
        ("P14C: Cromolyn (-2) vs IMAT_MOD1 (0)", "P14C_06_DrugPart_Cromolyn_Dianion_in_NPM1c", "Cromolyn_Dianion", "P14C_03_DrugPart_IMAT_MOD1_Neutral_in_NPM1c", "IMAT_MOD1_Neutral"),
        ("P14C: Venetoclax (+1) vs Imatinib (+2)", "P14C_01_DrugPart_Venetoclax_Cat1_in_NPM1c", "Venetoclax_Cat1", "P14C_02_DrugPart_Imatinib_Cat2_in_NPM1c", "Imatinib_Cat2"),
        ("P14C: Venetoclax (+1) vs Revumenib (+1)", "P14C_01_DrugPart_Venetoclax_Cat1_in_NPM1c", "Venetoclax_Cat1", "P14C_05_DrugPart_Revumenib_Cat1_in_NPM1c", "Revumenib_Cat1"),
    ]
    for label, ja, spa, jb, spb in contrasts:
        for met in ("Kp", "log10_Kp", "f_core40", "dG_kcal"):
            a = np.asarray(block_store[ja][spa][met], dtype=float)
            b = np.asarray(block_store[jb][spb][met], dtype=float)
            stat_rows.append(welch_contrast(label, met, a, b, f"{ja}:{spa}", f"{jb}:{spb}"))

    # One-sample tests vs uniform baseline (Kp=1.0, f_core40=0.400) for all 6 P14C drugs
    drug_onesample = []
    for j in [jj for jj in cg_jobs if jj["suite"].startswith("P14C")]:
        jid = j["job_id"]
        sp = j["params"]["focal_species"]
        b_kp = np.asarray(block_store[jid][sp]["Kp"], dtype=float)
        b_f40 = np.asarray(block_store[jid][sp]["f_core40"], dtype=float)
        b_dg = np.asarray(block_store[jid][sp]["dG_kcal"], dtype=float)
        t_kp, p_kp = stats.ttest_1samp(b_kp, 1.0)
        t_f40, p_f40 = stats.ttest_1samp(b_f40, 0.400)
        r_job = df_jobs.loc[df_jobs["job_id"] == jid].iloc[0]
        drug_onesample.append({
            "job_id": jid,
            "drug": sp,
            "Kp": r_job["Kp_focal"],
            "Kp_SEM": r_job["Kp_focal_SEM"],
            "Kp_t_vs_1": round(float(t_kp), 3),
            "Kp_p_vs_1": float(p_kp),
            "f_core40": r_job["f_core40_focal"],
            "f_core40_SEM": r_job["f_core40_focal_SEM"],
            "f_core40_vs_0400_delta": round(r_job["f_core40_focal"] - 0.400, 4),
            "f_core40_t_vs_0400": round(float(t_f40), 3),
            "f_core40_p_vs_0400": float(p_f40),
            "dG_kcal_mol": r_job["dG_focal_kcal_mol"],
            "dG_kcal_SEM": r_job["dG_focal_kcal_SEM"],
            "r_drug_vs_NPM1c": r_job["r_coloc_focal_vs_scaffold"],
            "r_drug_vs_KMT2A": r_job["r_coloc_focal_vs_KMT2A"],
            "r_NPM1c_vs_KMT2A": r_job["r_coloc_runner_sp0_sp1"],
            "shell_to_core_drug": r_job["shell_to_core_focal"],
            "Kp_NPM1c_scaffold": r_job["Kp_scaffold"],
            "Kp_KMT2A_coscaffold": r_job["Kp_KMT2A"],
        })
    df_stats = pd.DataFrame(stat_rows)
    df_drugs = pd.DataFrame(drug_onesample)
    df_stats.to_csv(OUT_TABLES / "Table3_CG_Hypothesis_Tests_and_EffectSizes.csv", index=False)
    df_drugs.to_csv(OUT_TABLES / "Table4_P14C_Oncology_DrugSponge_and_IMAT_MOD1_Escape.csv", index=False)

    # 5. Cross-Atlas Drug-Charge Comparison (Sim_P10_v2 NLRP3 vs Sim_P12 cGAS-dsDNA vs Sim_P13 Tau/TDP43 vs Sim_P14C NPM1c+)
    cross_rows = []
    # P10C (Polybasic NLRP3 at 60 mM)
    if P10_CSV.exists():
        p10 = pd.read_csv(P10_CSV)
        p10c = p10[p10["suite"].str.contains("P10C", na=False)]
        q_map_p10 = {"MCC950_Anion": -1, "Colchicine_Neutral": 0, "Cromolyn_Dianion": -2, "Atorvastatin_Anion": -1, "Diflunisal_Anion": -1, "HCQ_Cation_Ctrl": +1}
        for _, r in p10c.iterrows():
            sp = r["focal_species"]
            cross_rows.append({
                "atlas": "Sim_P10_v2: NLRP3 Inflammasome",
                "condensate_polarity": "Polybasic (+)",
                "ionic_M": r["ionic_M"],
                "drug": sp,
                "drug_charge_Q": q_map_p10.get(sp, np.nan),
                "Kp": r["Kp_focal"],
                "Kp_SEM": r["Kp_focal_SEM"],
                "f_core40": r["f_core40_focal"],
                "dG_kcal_mol": round(-RT_KCAL * math.log(max(1e-6, float(r["Kp_focal"]))), 3),
            })
    # P12C (Polyanionic cGAS + 50bp dsDNA at 150 mM)
    if P12_CSV.exists():
        p12 = pd.read_csv(P12_CSV)
        p12c = p12[p12["suite"].str.contains("P12C", na=False)]
        q_map_p12 = {"RU521_Neutral": 0, "H151_Neutral": 0, "Cromolyn_Dianion": -2, "Atorvastatin_Anion": -1, "Suramin_Polyanion": -6, "HCQ_Cation": +1}
        for _, r in p12c.iterrows():
            sp = r["focal_species"]
            cross_rows.append({
                "atlas": "Sim_P12: cGAS + dsDNA",
                "condensate_polarity": "Polyanionic (-)",
                "ionic_M": r["ionic_M"],
                "drug": sp,
                "drug_charge_Q": q_map_p12.get(sp, np.nan),
                "Kp": r["Kp_focal"],
                "Kp_SEM": r["Kp_focal_SEM"],
                "f_core40": r["f_core40_focal"],
                "dG_kcal_mol": round(-RT_KCAL * math.log(max(1e-6, float(r["Kp_focal"]))), 3),
            })
    # P13C (Tau-RNA & TDP-43 at 150 mM)
    if P13_CSV.exists():
        p13 = pd.read_csv(P13_CSV)
        p13c = p13[p13["suite"].str.contains("P13C", na=False)]
        q_map_p13 = {"EGCG_Polyphenol": 0, "MethyleneBlue_Cation": +1, "Cromolyn_Dianion": -2, "Diflunisal_Anion": -1, "Atorvastatin_Anion": -1}
        for _, r in p13c.iterrows():
            sp = r["focal_species"]
            is_tdp = "TDP43" in str(r["job_id"])
            cross_rows.append({
                "atlas": "Sim_P13: TDP-43 LCD" if is_tdp else "Sim_P13: Tau-K18 + RNA",
                "condensate_polarity": "Aromatic/Neutral" if is_tdp else "Polyampholyte (Tau+RNA)",
                "ionic_M": r["ionic_M"],
                "drug": sp,
                "drug_charge_Q": q_map_p13.get(sp, np.nan),
                "Kp": r["Kp_focal"],
                "Kp_SEM": r["Kp_focal_SEM"],
                "f_core40": r["f_core40_focal"],
                "dG_kcal_mol": round(-RT_KCAL * math.log(max(1e-6, float(r["Kp_focal"]))), 3),
            })
    # P14C (NPM1c+ + KMT2A AML C-Body at 150 mM)
    q_map_p14 = {"Venetoclax_Cat1": +1, "Imatinib_Cat2": +2, "IMAT_MOD1_Neutral": 0, "Doxorubicin_Cat1": +1, "Revumenib_Cat1": +1, "Cromolyn_Dianion": -2}
    for _, r in df_drugs.iterrows():
        sp = r["drug"]
        cross_rows.append({
            "atlas": "Sim_P14: NPM1c+ + KMT2A AML C-Body",
            "condensate_polarity": "Acidic-Rich Polyampholyte",
            "ionic_M": 0.15,
            "drug": sp,
            "drug_charge_Q": q_map_p14.get(sp, np.nan),
            "Kp": r["Kp"],
            "Kp_SEM": r["Kp_SEM"],
            "f_core40": r["f_core40"],
            "dG_kcal_mol": r["dG_kcal_mol"],
        })

    df_cross = pd.DataFrame(cross_rows)
    df_cross.to_csv(OUT_TABLES / "Table5_CrossAtlas_DrugCharge_Partitioning_P10_P12_P13_P14.csv", index=False)

    # Save cached profiles & blocks for plotting
    (OUT_CACHE / "p14_cg_profiles.json").write_text(json.dumps(profile_cache), encoding="utf-8")
    (OUT_CACHE / "p14_cg_blocks.json").write_text(json.dumps(block_store), encoding="utf-8")

    # Print key findings summary to stdout for immediate verification
    print("\n=== KEY VERIFIED FINDINGS (CG SUITES P14A & P14C) ===")
    print("Debye verification: all 24 CG jobs verified =", bool(df_jobs["debye_verified"].all()))
    print("\n--- Sequence Biophysics ---")
    print(df_seq[["species", "length_beads", "oligomer_valency", "Q_monomer_pH74", "Q_molecule_pH74", "mean_lambda_CALVADOS2", "kappa_charge_seg"]].to_string(index=False))
    print("\n--- P14A Convergence & Colocalization ---")
    print(df_conv[["condition", "Kp_slab", "Kp_disp", "f_core40_slab", "f_core40_disp", "r_coloc_scaf_kmt2a_slab", "r_coloc_focal_scaf_slab"]].to_string(index=False))
    print("\n--- P14C Oncology Drug-Sponge & IMAT_MOD1 Escape ---")
    print(df_drugs[["drug", "Kp", "Kp_SEM", "f_core40", "f_core40_p_vs_0400", "dG_kcal_mol", "r_drug_vs_NPM1c", "r_drug_vs_KMT2A", "Kp_KMT2A_coscaffold"]].to_string(index=False))
    print("\n--- Key Statistical Contrasts (f_core40 & Kp) ---")
    key_c = df_stats[df_stats["metric"].isin(["Kp", "f_core40"])]
    print(key_c[["contrast", "metric", "mean_A", "mean_B", "welch_p", "hedges_g"]].to_string(index=False))


if __name__ == "__main__":
    analyze_cg_suite()
