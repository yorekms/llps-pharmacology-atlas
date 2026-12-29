#!/usr/bin/env python3
"""Wave 6 Statistical Power Validation, Monte Carlo Sensitivity & 5-Block CALVADOS-2 MD Triage.

Produces rigorous confidence intervals, effect sizes, exact p-values, and n=1 block power triage
strictly from the immutable SHA-256-verified files in wave06_airway_autoimmune/results/:
  1. Lombardo Human Airway/Autoimmune Cohort (n = 54): 10,000x bootstrap 95% CIs on Spearman rho
     (log10_Kp_Acid vs cLogP), paired bootstrap delta-rho test, Kruskal-Wallis across charge tiers
     and drug classes, and exact Mann-Whitney U + bootstrap fold-ratio CIs for Cation/Anion &
     Neutral/Anion splits.
  2. n = 500 Paired Monte Carlo Parameter-Uncertainty Ensembles (+/-25% CV log-normal) across ALL
     Module 6C PK/PD models:
     - Retinal RPE 4x Diprotic HCQ Lysosomal Trap Rescue (HCQ vs M5_3F_Quin, M7_3F_Morph, M5_CF3)
     - FPGS Polyglutamation SRRM2 Nuclear Speckle Lock (MTX-Glu1->Glu3->Glu5, PMX-Glu1->Glu5, CLK 11pST)
     - Montelukast Albumin-Masked CNS Trap Rescue (Montelukast vs M6_AirwayPolar, M5_PolarPy, Zafirlukast)
     - Cromolyn 55-Yr Oral Mast-Cell Rescue (MOD3_Mono vs Cromolyn) & H1 Zwitterion Mirror
  3. CALVADOS-2 Explicit 18-Slab 5-Block (1 ns per block, equilibrated 5-10 ns frames 20..40)
     Time-Series SEMs (including per-species SRRM2/NPM1 and LAT/LCP2 decomposition) and Welch
     t-test / Cohen's d triage across 16 headline contrasts with explicit Wave 1 n = 3 Epistemic Tiering.
"""

from __future__ import annotations

import importlib.util
import json
import math
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd
from scipy import stats

PROG_ROOT = Path("/home/yorekms/.gemini/antigravity/scratch/llps-pragmatic-simulations")
W1 = PROG_ROOT / "wave01_synaptic_cad_condensates"
W6 = PROG_ROOT / "wave06_airway_autoimmune"
OUT = W6 / "statistical_power_validation"
OUT.mkdir(parents=True, exist_ok=True)

RNG = np.random.default_rng(20261226)
K_MV = 61.50


def cohens_d(a: np.ndarray, b: np.ndarray) -> float:
    na, nb = len(a), len(b)
    if na < 2 or nb < 2:
        return float("nan")
    sa, sb = np.var(a, ddof=1), np.var(b, ddof=1)
    sp = math.sqrt(((na - 1) * sa + (nb - 1) * sb) / (na + nb - 2))
    if sp < 1e-12:
        return 0.0 if abs(np.mean(a) - np.mean(b)) < 1e-12 else float(np.sign(np.mean(a) - np.mean(b)) * 999.0)
    return float((np.mean(a) - np.mean(b)) / sp)


def run_lombardo_airway_bootstraps(n_boot: int = 10000) -> Dict:
    df = pd.read_csv(W6 / "results/lombardo_airway_autoimmune_cohort_audit.csv")
    for col in ("VDss_L_kg", "log10_VDss", "log10_Kp_Acid", "log10_Kp_Arg", "cLogP", "Q_pH74"):
        df[col] = pd.to_numeric(df[col], errors="coerce")
    df = df.dropna(subset=["log10_VDss", "log10_Kp_Acid", "cLogP"]).reset_index(drop=True)

    x_kp = df["log10_Kp_Acid"].to_numpy(dtype=float)
    x_lp = df["cLogP"].to_numpy(dtype=float)
    y = df["log10_VDss"].to_numpy(dtype=float)
    n = len(df)

    rho_kp, p_kp = stats.spearmanr(x_kp, y)
    rho_lp, p_lp = stats.spearmanr(x_lp, y)

    r_kp_b = np.empty(n_boot)
    r_lp_b = np.empty(n_boot)
    for i in range(n_boot):
        idx = RNG.integers(0, n, size=n)
        r_kp_b[i] = stats.spearmanr(x_kp[idx], y[idx])[0]
        r_lp_b[i] = stats.spearmanr(x_lp[idx], y[idx])[0]
    diff_b = r_kp_b - r_lp_b
    p_diff = max(float(2.0 * min(np.mean(diff_b <= 0.0), np.mean(diff_b >= 0.0))), 1.0 / n_boot)

    an = df[df["Q_pH74"] <= -1]["VDss_L_kg"].to_numpy(dtype=float)
    ne = df[df["Q_pH74"] == 0]["VDss_L_kg"].to_numpy(dtype=float)
    ca = df[df["Q_pH74"] >= 1]["VDss_L_kg"].to_numpy(dtype=float)

    kw_H, kw_p = stats.kruskal(an, ne, ca)
    _, p_ca_an = stats.mannwhitneyu(ca, an, alternative="two-sided")
    _, p_ne_an = stats.mannwhitneyu(ne, an, alternative="two-sided")
    _, p_ca_ne = stats.mannwhitneyu(ca, ne, alternative="two-sided")

    ca_an_b = np.empty(n_boot)
    ne_an_b = np.empty(n_boot)
    ca_ne_b = np.empty(n_boot)
    for i in range(n_boot):
        mc = np.median(RNG.choice(ca, size=len(ca)))
        mn = np.median(RNG.choice(ne, size=len(ne)))
        ma = np.median(RNG.choice(an, size=len(an)))
        ca_an_b[i] = mc / ma
        ne_an_b[i] = mn / ma
        ca_ne_b[i] = mc / mn

    # 4-class Kruskal-Wallis
    cls_groups = [g["VDss_L_kg"].to_numpy(dtype=float) for _, g in df.groupby("Airway_Immune_Class")]
    kw_cls_H, kw_cls_p = stats.kruskal(*cls_groups)

    dmap = df.set_index("Drug_ID")["VDss_L_kg"]
    return {
        "cohort": "Lombardo_Airway_Autoimmune_n54",
        "n": int(n),
        "n_boot": n_boot,
        "rho_log10_Kp_Acid": round(float(rho_kp), 4),
        "rho_Kp_95CI": [round(float(np.percentile(r_kp_b, 2.5)), 4), round(float(np.percentile(r_kp_b, 97.5)), 4)],
        "p_Kp_Acid": float(p_kp),
        "rho_cLogP": round(float(rho_lp), 4),
        "rho_cLogP_95CI": [round(float(np.percentile(r_lp_b, 2.5)), 4), round(float(np.percentile(r_lp_b, 97.5)), 4)],
        "p_cLogP": float(p_lp),
        "delta_rho_Kp_minus_cLogP": round(float(rho_kp - rho_lp), 4),
        "delta_rho_95CI": [round(float(np.percentile(diff_b, 2.5)), 4), round(float(np.percentile(diff_b, 97.5)), 4)],
        "p_bootstrap_Kp_beats_cLogP": p_diff,
        "charge_stratification": {
            "n_cation": int(len(ca)), "median_cation_L_kg": round(float(np.median(ca)), 3),
            "n_neutral": int(len(ne)), "median_neutral_L_kg": round(float(np.median(ne)), 3),
            "n_anion": int(len(an)), "median_anion_L_kg": round(float(np.median(an)), 3),
            "kruskal_3group_H": round(float(kw_H), 2), "kruskal_3group_p": float(kw_p),
            "kruskal_4class_H": round(float(kw_cls_H), 2), "kruskal_4class_p": float(kw_cls_p),
            "cation_over_anion_fold": round(float(np.median(ca) / np.median(an)), 2),
            "cation_over_anion_95CI": [round(float(np.percentile(ca_an_b, 2.5)), 2), round(float(np.percentile(ca_an_b, 97.5)), 2)],
            "mannwhitney_cation_vs_anion_p": float(p_ca_an),
            "neutral_over_anion_fold": round(float(np.median(ne) / np.median(an)), 2),
            "neutral_over_anion_95CI": [round(float(np.percentile(ne_an_b, 2.5)), 2), round(float(np.percentile(ne_an_b, 97.5)), 2)],
            "mannwhitney_neutral_vs_anion_p": float(p_ne_an),
            "cation_over_neutral_fold": round(float(np.median(ca) / np.median(ne)), 2),
            "cation_over_neutral_95CI": [round(float(np.percentile(ca_ne_b, 2.5)), 2), round(float(np.percentile(ca_ne_b, 97.5)), 2)],
            "mannwhitney_cation_vs_neutral_p": float(p_ca_ne),
        },
        "landmark_ratios": {
            "HCQ_over_Indomethacin": round(float(dmap["Hydroxychloroquine"] / dmap["Indomethacin"]), 1),
            "HCQ_over_Methotrexate": round(float(dmap["Hydroxychloroquine"] / dmap["Methotrexate"]), 1),
            "HCQ_over_Sulfasalazine": round(float(dmap["Hydroxychloroquine"] / dmap["Sulfasalazine"]), 1),
            "Azelastine_over_Carebastine": round(float(dmap["Azelastine"] / dmap["Carebastine"]), 2),
            "Diphenhydramine_over_Carebastine": round(float(dmap["Diphenhydramine"] / dmap["Carebastine"]), 2),
        },
    }


def _hh_lyso_vec(imode: str, pka1: np.ndarray | None, pka2: np.ndarray | None, ph_l: np.ndarray, ph_c: np.ndarray) -> np.ndarray:
    n = len(ph_l)
    if imode == "neutral" or pka1 is None:
        return np.ones(n)
    if imode == "base":
        return (1.0 + 10.0 ** (pka1 - ph_l)) / (1.0 + 10.0 ** (pka1 - ph_c))
    if imode == "dibase":
        p2 = pka2 if pka2 is not None else (pka1 - 1.5)
        num = 1.0 + 10.0 ** (pka1 - ph_l) + 10.0 ** (pka1 + p2 - 2.0 * ph_l)
        den = 1.0 + 10.0 ** (pka1 - ph_c) + 10.0 ** (pka1 + p2 - 2.0 * ph_c)
        return num / den
    if imode == "zwitterion":
        num = 1.0 + 10.0 ** (pka1 - ph_l)
        den = 1.0 + 10.0 ** (pka1 - ph_c)
        return np.maximum(0.5, num / den)
    if imode == "acid":
        return (1.0 + 10.0 ** (ph_l - pka1)) / (1.0 + 10.0 ** (ph_c - pka1))
    if imode.startswith("polyacid_"):
        n_ac = int(imode.split("_")[1])
        p2 = pka2 if pka2 is not None else np.full(n, 4.5)
        r1 = (1.0 + 10.0 ** (ph_l - pka1)) / (1.0 + 10.0 ** (ph_c - pka1))
        r2 = (1.0 + 10.0 ** (ph_l - p2)) / (1.0 + 10.0 ** (ph_c - p2))
        return np.maximum(1e-6, r1 * (r2 ** (n_ac - 1)))
    return np.ones(n)


def _hh_q_vec(imode: str, pka1: np.ndarray | None, pka2: np.ndarray | None, ph: np.ndarray) -> np.ndarray:
    n = len(ph)
    if imode == "neutral" or pka1 is None:
        return np.zeros(n)
    if imode == "base":
        return 1.0 / (1.0 + 10.0 ** (ph - pka1))
    if imode == "dibase":
        p2 = pka2 if pka2 is not None else (pka1 - 1.5)
        return 1.0 / (1.0 + 10.0 ** (ph - pka1)) + 1.0 / (1.0 + 10.0 ** (ph - p2))
    if imode == "zwitterion":
        p_b = pka2 if pka2 is not None else np.full(n, 8.3)
        return 1.0 / (1.0 + 10.0 ** (ph - p_b)) - 1.0 / (1.0 + 10.0 ** (pka1 - ph))
    if imode == "acid":
        return -1.0 / (1.0 + 10.0 ** (pka1 - ph))
    if imode.startswith("polyacid_"):
        n_ac = int(imode.split("_")[1])
        p2 = pka2 if pka2 is not None else np.full(n, 4.5)
        return -(1.0 / (1.0 + 10.0 ** (pka1 - ph)) + (n_ac - 1) / (1.0 + 10.0 ** (p2 - ph)))
    return np.zeros(n)


def run_monte_carlo_wave6(n_mc: int = 500) -> pd.DataFrame:
    """Paired n = 500 Monte Carlo parameter-uncertainty ensembles (+/-25% CV log-normal
    on physiological compartments/Kp, +/-0.25 pH units on pKa, +/-0.15 on lysosomal pH)."""
    df_drugs = pd.read_csv(W6 / "results/airway_autoimmune_drug_partitioning_and_redesigns.csv").set_index("Drug")
    sigma = math.sqrt(math.log(1.0 + 0.25 ** 2))  # ~25% CV log-normal

    # Shared biological environment draws across paired comparisons
    ph_lyso_rpe = RNG.normal(4.60, 0.12, size=n_mc)
    ph_lyso_basal = RNG.normal(4.80, 0.12, size=n_mc)
    ph_cyto = RNG.normal(7.40, 0.05, size=n_mc)
    phi_lyso_rpe = 0.060 * np.exp(RNG.normal(0.0, sigma, size=n_mc))
    phi_lyso_basal = 0.015 * np.exp(RNG.normal(0.0, sigma, size=n_mc))
    phi_speckle = 0.010 * np.exp(RNG.normal(0.0, sigma, size=n_mc))
    psi_srrm2_wt = 36.8 * np.exp(RNG.normal(0.0, 0.15, size=n_mc))
    psi_srrm2_clk = 32.0 * np.exp(RNG.normal(0.0, 0.15, size=n_mc))

    def eval_mtx_hcq(drug: str, phi_l: np.ndarray, ph_l: np.ndarray, psi_s: np.ndarray) -> Dict[str, np.ndarray]:
        r = df_drugs.loc[drug]
        imode = str(r["IonMode"])
        p1 = None if pd.isna(r["pKa1"]) else RNG.normal(float(r["pKa1"]), 0.25, size=n_mc)
        p2 = None if pd.isna(r["pKa2"]) else RNG.normal(float(r["pKa2"]), 0.25, size=n_mc)
        clogp = float(r["cLogP"]) + RNG.normal(0.0, 0.30, size=n_mc)
        arom, tpsa = int(r["AromRings"]), float(r["TPSA"])
        q_c = _hh_q_vec(imode, p1, p2, ph_cyto)
        k_hh = _hh_lyso_vec(imode, p1, p2, ph_l, ph_cyto)
        eff_lp = np.clip(clogp, -2.5, 6.5)
        k_mem = 10.0 ** np.maximum(-0.25, -0.25 + 0.16 * eff_lp + 0.14 * arom - 0.002 * max(0.0, tpsa - 50.0))
        kp_lyso = k_hh * k_mem * np.exp(RNG.normal(0.0, 0.15, size=n_mc))
        log_kp_s = -0.35 + 0.07 * eff_lp + 0.26 * arom - 0.0010 * max(0.0, tpsa - 80.0) - 0.65 * q_c * (psi_s / K_MV)
        kp_srrm2 = (10.0 ** np.minimum(6.0, log_kp_s)) * np.exp(RNG.normal(0.0, 0.15, size=n_mc))
        phi_c = np.maximum(0.5, 1.0 - phi_l - phi_speckle)
        denom = phi_c + phi_l * kp_lyso + phi_speckle * kp_srrm2
        frac_speckle = 100.0 * (phi_speckle * kp_srrm2) / denom
        lyso_d = 0.45 * (1.0 + 0.018 * (phi_l * kp_lyso))
        sp_d = 0.50 * (1.0 + 0.065 * (phi_speckle * kp_srrm2))
        t50 = np.minimum(120.0, np.maximum(lyso_d, sp_d))
        return {"K_lyso_HH": k_hh, "Kp_Lyso": kp_lyso, "Kp_SRRM2": kp_srrm2, "Frac_SRRM2_pct": frac_speckle, "t50_days": t50}

    def eval_montelukast(drug: str) -> Dict[str, np.ndarray]:
        r = df_drugs.loc[drug]
        imode = str(r["IonMode"])
        p1 = None if pd.isna(r["pKa1"]) else RNG.normal(float(r["pKa1"]), 0.25, size=n_mc)
        p2 = None if pd.isna(r["pKa2"]) else RNG.normal(float(r["pKa2"]), 0.25, size=n_mc)
        clogp = float(r["cLogP"]) + RNG.normal(0.0, 0.30, size=n_mc)
        arom, tpsa = int(r["AromRings"]), float(r["TPSA"]) + RNG.normal(0.0, 4.0, size=n_mc)
        q74 = _hh_q_vec(imode, p1, p2, ph_cyto)
        bbb_pen = (1.0 / (1.0 + np.exp((tpsa - 95.0) / 10.0))) * (1.0 / (1.0 + np.exp(-(clogp - 1.0) / 1.2)))
        kp_cns = (10.0 ** (-0.50 + 0.22 * clogp + 0.16 * arom - 0.0045 * tpsa - q74 * (+7.2 / K_MV))) * np.exp(RNG.normal(0.0, sigma, size=n_mc))
        cns_trap = bbb_pen * kp_cns
        kp_air = (10.0 ** (-0.30 + 0.09 * np.minimum(clogp, 6.0) + 0.24 * arom - 0.0012 * np.maximum(0.0, tpsa - 60.0) - q74 * (-4.6 / K_MV))) * np.exp(RNG.normal(0.0, sigma, size=n_mc))
        si = kp_air / np.maximum(0.01, cns_trap)
        return {"CNS_Trap": cns_trap, "Airway_CNS_SI": si}

    def eval_mast(drug: str) -> Dict[str, np.ndarray]:
        r = df_drugs.loc[drug]
        imode = str(r["IonMode"])
        p1 = None if pd.isna(r["pKa1"]) else RNG.normal(float(r["pKa1"]), 0.25, size=n_mc)
        p2 = None if pd.isna(r["pKa2"]) else RNG.normal(float(r["pKa2"]), 0.25, size=n_mc)
        clogp = float(r["cLogP"]) + RNG.normal(0.0, 0.30, size=n_mc)
        arom, tpsa = int(r["AromRings"]), float(r["TPSA"]) + RNG.normal(0.0, 4.0, size=n_mc)
        q74 = _hh_q_vec(imode, p1, p2, ph_cyto)
        perm = 1.0 / (1.0 + np.exp((tpsa - 130.0) / 12.0 + 1.8 * np.maximum(0.0, np.abs(q74) - 1.0)))
        kp_gran = (10.0 ** (-0.30 + 0.08 * np.minimum(clogp, 6.0) + 0.25 * arom - 0.0011 * np.maximum(0.0, tpsa - 60.0) - q74 * (+18.0 / K_MV))) * np.exp(RNG.normal(0.0, sigma, size=n_mc))
        k_hh = _hh_lyso_vec(imode, p1, p2, ph_lyso_basal, ph_cyto)
        return {"Oral_Mast_Deliv": perm * kp_gran, "K_lyso_HH": k_hh}

    mc_rows: List[Dict] = []

    def add_mc(model: str, comp: str, metric: str, a: np.ndarray, b: np.ndarray, expect_gt: bool = True, as_ratio: bool = True) -> None:
        _, p_mw = stats.mannwhitneyu(a, b, alternative="two-sided")
        eff = (a / np.maximum(1e-9, b)) if as_ratio else (a - b)
        conc = float(100.0 * np.mean(a > b if expect_gt else a < b))
        # Use log10 scale for Cohen's d on multi-order-of-magnitude ratios
        d_val = cohens_d(np.log10(np.maximum(a, 1e-9)), np.log10(np.maximum(b, 1e-9))) if as_ratio else cohens_d(a, b)
        mc_rows.append({
            "Model": model, "Comparison": comp, "Metric": metric, "n_MC": n_mc,
            "GroupA_median": round(float(np.median(a)), 3),
            "GroupA_95CI": f"[{np.percentile(a, 2.5):.3g}, {np.percentile(a, 97.5):.3g}]",
            "GroupB_median": round(float(np.median(b)), 3),
            "GroupB_95CI": f"[{np.percentile(b, 2.5):.3g}, {np.percentile(b, 97.5):.3g}]",
            "Effect_Type": "Fold_Ratio_A_over_B" if as_ratio else "Delta_A_minus_B",
            "Effect_median": round(float(np.median(eff)), 3),
            "Effect_95CI": f"[{np.percentile(eff, 2.5):.3g}, {np.percentile(eff, 97.5):.3g}]",
            "Cohens_d": round(d_val, 2),
            "MannWhitney_p": float(p_mw),
            "Pct_Draws_Concordant": round(conc, 2),
        })

    # 1. Retinal RPE 4x HCQ Diprotic Trap Rescues
    hcq_rpe = eval_mtx_hcq("Hydroxychloroquine", phi_lyso_rpe, ph_lyso_rpe, psi_srrm2_wt)
    m5q_rpe = eval_mtx_hcq("HCQ_M5_3F_Quin", phi_lyso_rpe, ph_lyso_rpe, psi_srrm2_wt)
    m7m_rpe = eval_mtx_hcq("HCQ_M7_3F_Morph", phi_lyso_rpe, ph_lyso_rpe, psi_srrm2_wt)
    m5c_rpe = eval_mtx_hcq("HCQ_M5_CF3", phi_lyso_rpe, ph_lyso_rpe, psi_srrm2_wt)

    add_mc("HCQ_Retinal_RPE_4x", "HCQ vs HCQ_M5_3F_Quin", "K_lyso_HH", hcq_rpe["K_lyso_HH"], m5q_rpe["K_lyso_HH"], True, True)
    add_mc("HCQ_Retinal_RPE_4x", "HCQ vs HCQ_M5_3F_Quin", "Kp_Lyso_Total", hcq_rpe["Kp_Lyso"], m5q_rpe["Kp_Lyso"], True, True)
    add_mc("HCQ_Retinal_RPE_4x", "HCQ vs HCQ_M7_3F_Morph", "K_lyso_HH", hcq_rpe["K_lyso_HH"], m7m_rpe["K_lyso_HH"], True, True)
    add_mc("HCQ_Retinal_RPE_4x", "HCQ_M5_CF3 (1-arm) vs HCQ_M5_3F_Quin (2-arm)", "K_lyso_HH", m5c_rpe["K_lyso_HH"], m5q_rpe["K_lyso_HH"], True, True)
    add_mc("HCQ_Retinal_RPE_4x", "HCQ vs HCQ_M5_3F_Quin", "Washout_t50_days", hcq_rpe["t50_days"], m5q_rpe["t50_days"], True, True)

    # 2. MTX/PMX Polyglutamation SRRM2 Speckle Lock & CLK 11pST Release
    mtx1_wt = eval_mtx_hcq("Methotrexate", phi_lyso_basal, ph_lyso_basal, psi_srrm2_wt)
    mtx3_wt = eval_mtx_hcq("MTX_Glu3", phi_lyso_basal, ph_lyso_basal, psi_srrm2_wt)
    mtx5_wt = eval_mtx_hcq("MTX_Glu5", phi_lyso_basal, ph_lyso_basal, psi_srrm2_wt)
    mtx5_clk = eval_mtx_hcq("MTX_Glu5", phi_lyso_basal, ph_lyso_basal, psi_srrm2_clk)
    pmx1_wt = eval_mtx_hcq("Pemetrexed", phi_lyso_basal, ph_lyso_basal, psi_srrm2_wt)
    pmx5_wt = eval_mtx_hcq("PMX_Glu5", phi_lyso_basal, ph_lyso_basal, psi_srrm2_wt)

    add_mc("MTX_SRRM2_Speckle", "MTX_Glu5 vs MTX_Glu1", "Frac_SRRM2_Speckle_pct", mtx5_wt["Frac_SRRM2_pct"], mtx1_wt["Frac_SRRM2_pct"], True, False)
    add_mc("MTX_SRRM2_Speckle", "MTX_Glu3 vs MTX_Glu1", "Frac_SRRM2_Speckle_pct", mtx3_wt["Frac_SRRM2_pct"], mtx1_wt["Frac_SRRM2_pct"], True, False)
    add_mc("MTX_SRRM2_Speckle", "PMX_Glu5 vs PMX_Glu1", "Frac_SRRM2_Speckle_pct", pmx5_wt["Frac_SRRM2_pct"], pmx1_wt["Frac_SRRM2_pct"], True, False)
    add_mc("MTX_SRRM2_Speckle", "MTX_Glu5: Basal WT vs CLK_11pST SRRM2", "Kp_SRRM2_Speckle", mtx5_wt["Kp_SRRM2"], mtx5_clk["Kp_SRRM2"], True, True)

    # 3. Montelukast Albumin-Masked CNS Trap Rescues
    mont = eval_montelukast("Montelukast")
    m6ap = eval_montelukast("Montelukast_M6_AirwayPolar")
    m5py = eval_montelukast("Montelukast_M5_PolarPy")
    zaf = eval_montelukast("Zafirlukast")

    add_mc("Montelukast_CNS_Trap", "Montelukast vs M6_AirwayPolar", "Effective_CNS_Trap", mont["CNS_Trap"], m6ap["CNS_Trap"], True, True)
    add_mc("Montelukast_CNS_Trap", "M6_AirwayPolar vs Montelukast", "Airway_to_CNS_SI", m6ap["Airway_CNS_SI"], mont["Airway_CNS_SI"], True, True)
    add_mc("Montelukast_CNS_Trap", "Montelukast vs M5_PolarPy", "Effective_CNS_Trap", mont["CNS_Trap"], m5py["CNS_Trap"], True, True)
    add_mc("Montelukast_CNS_Trap", "M6_AirwayPolar vs Zafirlukast", "Airway_to_CNS_SI", m6ap["Airway_CNS_SI"], zaf["Airway_CNS_SI"], True, True)

    # 4. Cromolyn Oral Rescue & H1 Zwitterion Mirror
    crom = eval_mast("Cromolyn")
    cmod3 = eval_mast("Cromolyn_MOD3_Mono")
    azel = eval_mast("Azelastine")
    cet = eval_mast("Cetirizine")
    diph = eval_mast("Diphenhydramine")
    fexo = eval_mast("Fexofenadine")

    add_mc("Cromolyn_MastCell", "Cromolyn_MOD3_Mono vs Cromolyn", "Oral_Mast_Delivery", cmod3["Oral_Mast_Deliv"], crom["Oral_Mast_Deliv"], True, True)
    add_mc("H1_Charge_Mirror", "Azelastine vs Cetirizine", "K_lyso_HH", azel["K_lyso_HH"], cet["K_lyso_HH"], True, True)
    add_mc("H1_Charge_Mirror", "Diphenhydramine vs Fexofenadine", "K_lyso_HH", diph["K_lyso_HH"], fexo["K_lyso_HH"], True, True)

    df_mc = pd.DataFrame(mc_rows)
    df_mc.to_csv(OUT / "monte_carlo_n500_wave6_pkpd_validation.csv", index=False)
    return df_mc


def run_wave6_calvados2_5block_triage() -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Exact 5-block (1 ns per block over equilibrated 5-10 ns frames 20..40) trajectory SEMs
    across all 18 completed Wave 6 CALVADOS-2 slabs (plus per-species SRRM2/NPM1 and LAT/LCP2
    decompositions) and Welch t-test / Cohen's d triage across 16 headline contrasts."""
    spec1 = importlib.util.spec_from_file_location("calv1", W1 / "scripts/04_calvados2_synaptic_slab_md.py")
    calv1 = importlib.util.module_from_spec(spec1)
    spec1.loader.exec_module(calv1)

    spec6 = importlib.util.spec_from_file_location("calv6", W6 / "scripts/04_calvados2_airway_autoimmune_slab_md.py")
    calv6 = importlib.util.module_from_spec(spec6)
    spec6.loader.exec_module(calv6)

    seqs = json.loads((W6 / "data/calvados_wave6_sequences.json").read_text())
    jobs_by_tag = {j["tag"]: j for j in calv6.build_wave6_job_manifest(seqs)}
    sdir = W6 / "results/calvados2_slabs"
    sum_df = pd.read_csv(W6 / "results/calvados2_wave6_summary.csv").set_index("job_tag")

    block_rows: List[Dict] = []
    block_raw: Dict[str, Dict[str, np.ndarray]] = {}

    for tag, row in sum_df.iterrows():
        zf = np.load(sdir / f"{tag}_zframes.npy")
        job = jobs_by_tag[tag]
        _, _, meta = calv1.build_calvados2_slab_system(
            job["chains"], box_nm=tuple(job.get("box_nm", (11.0, 11.0, 80.0))), ph=job["ph"], seed=job["seed"]
        )
        h2 = zf[zf.shape[0] // 2:]
        n_blocks = 5
        blocks = np.array_split(h2, n_blocks, axis=0)

        lx, ly, lz = meta["box_nm"]
        masses, charges = meta["masses"], meta["charges"]
        n_bins = 96
        bin_edges = np.linspace(0.0, lz, n_bins + 1)
        bin_centers = 0.5 * (bin_edges[:-1] + bin_edges[1:])
        dz = lz / n_bins
        bin_vol_mL = lx * ly * dz * 1e-21
        bin_vol_L = lx * ly * dz * 1e-24
        core_mask = np.abs(bin_centers - 0.5 * lz) <= 6.0
        dil_mask = np.abs(bin_centers - 0.5 * lz) >= 24.0

        # Build per-species masks for heterotypic slabs (SRRM2/NPM1 and LAT/LCP2)
        bead_sp = np.array(meta.get("species_per_bead", []))
        lat_mask = np.array(["LAT" in s for s in bead_sp], dtype=bool) if len(bead_sp) == len(masses) else None
        lcp_mask = np.array(["LCP2" in s for s in bead_sp], dtype=bool) if len(bead_sp) == len(masses) else None

        b_cd, b_cl, b_kp, b_psi, b_psipk, b_ord = [], [], [], [], [], []
        b_lat_kp, b_lat_cd, b_lcp_cd = [], [], []

        for blk in blocks:
            hm = np.zeros(n_bins); hq = np.zeros(n_bins); ords = []
            hm_lat = np.zeros(n_bins); hm_lcp = np.zeros(n_bins)
            for fr in blk:
                hm += np.histogram(fr, bins=bin_edges, weights=masses)[0]
                hq += np.histogram(fr, bins=bin_edges, weights=charges)[0]
                f_cent = float(np.sum(masses[np.abs(fr - 0.5 * lz) <= 12.0]) / np.sum(masses))
                ords.append((f_cent - 0.25) / 0.75)
                if lat_mask is not None and np.any(lat_mask):
                    hm_lat += np.histogram(fr[lat_mask], bins=bin_edges, weights=masses[lat_mask])[0]
                if lcp_mask is not None and np.any(lcp_mask):
                    hm_lcp += np.histogram(fr[lcp_mask], bins=bin_edges, weights=masses[lcp_mask])[0]
            hm /= len(blk); hq /= len(blk); hm_lat /= len(blk); hm_lcp /= len(blk)
            rho = (hm / 6.02214076e23) * 1e3 / bin_vol_mL
            c_fix = (hq / 6.02214076e23) / bin_vol_L
            psi = 26.71 * np.arcsinh(c_fix / (2.0 * meta["ionic_M"]))
            cd = float(np.mean(rho[core_mask]))
            cl = float(np.mean(rho[dil_mask]))
            kp = min(999.0, cd / max(1e-4, cl))
            psi_core = float(np.mean(psi[core_mask]))
            pk_idx = int(np.argmax(np.abs(psi)))
            psi_pk = float(psi[pk_idx])

            b_cd.append(cd); b_cl.append(cl); b_kp.append(kp)
            b_psi.append(psi_core); b_psipk.append(psi_pk); b_ord.append(float(np.mean(ords)))

            if lat_mask is not None and np.any(lat_mask):
                rho_lat = (hm_lat / 6.02214076e23) * 1e3 / bin_vol_mL
                cd_lat = float(np.mean(rho_lat[core_mask]))
                cl_lat = float(np.mean(rho_lat[dil_mask]))
                b_lat_cd.append(cd_lat)
                b_lat_kp.append(min(999.0, cd_lat / max(1e-4, cl_lat)))
            if lcp_mask is not None and np.any(lcp_mask):
                rho_lcp = (hm_lcp / 6.02214076e23) * 1e3 / bin_vol_mL
                b_lcp_cd.append(float(np.mean(rho_lcp[core_mask])))

        b_cd, b_cl, b_kp, b_psi, b_psipk, b_ord = map(np.array, (b_cd, b_cl, b_kp, b_psi, b_psipk, b_ord))
        entry_raw = {
            "c_dense": b_cd, "c_dilute": b_cl, "Kp": b_kp,
            "log10_Kp": np.log10(np.maximum(b_kp, 1e-3)),
            "psi_core": b_psi, "psi_peak": b_psipk, "order": b_ord,
        }
        if b_lat_kp:
            arr_lat = np.array(b_lat_kp)
            entry_raw["Kp_LAT"] = arr_lat
            entry_raw["log10_Kp_LAT"] = np.log10(np.maximum(arr_lat, 1e-3))
            entry_raw["c_dense_LAT"] = np.array(b_lat_cd)
        if b_lcp_cd:
            entry_raw["c_dense_LCP2"] = np.array(b_lcp_cd)
            entry_raw["LCP2_to_LAT_ratio"] = np.array(b_lcp_cd) / np.maximum(1.0, np.array(b_lat_cd))
        block_raw[tag] = entry_raw

        block_rows.append({
            "job_tag": tag, "suite": row["suite"], "pH": row["pH"],
            "n_seeds": 1, "n_blocks_1ns": n_blocks,
            "Kp_h2_authoritative": row["Kp_h2"],
            "Kp_block_mean": round(float(np.mean(b_kp)), 2),
            "Kp_block_SEM": round(float(np.std(b_kp, ddof=1) / math.sqrt(n_blocks)), 2),
            "c_dense_mean": round(float(np.mean(b_cd)), 2),
            "c_dense_SEM": round(float(np.std(b_cd, ddof=1) / math.sqrt(n_blocks)), 2),
            "psi_core_mean_mV": round(float(np.mean(b_psi)), 2),
            "psi_core_SEM_mV": round(float(np.std(b_psi, ddof=1) / math.sqrt(n_blocks)), 2),
            "psi_peak_mean_mV": round(float(np.mean(b_psipk)), 2),
            "psi_peak_SEM_mV": round(float(np.std(b_psipk, ddof=1) / math.sqrt(n_blocks)), 2),
            "order_mean": round(float(np.mean(b_ord)), 4),
            "order_SEM": round(float(np.std(b_ord, ddof=1) / math.sqrt(n_blocks)), 4),
            "LAT_Kp_block_mean": round(float(np.mean(b_lat_kp)), 2) if b_lat_kp else np.nan,
            "LAT_Kp_block_SEM": round(float(np.std(b_lat_kp, ddof=1) / math.sqrt(n_blocks)), 2) if b_lat_kp else np.nan,
        })

    df_blk = pd.DataFrame(block_rows)
    df_blk.to_csv(OUT / "calvados2_wave6_18slabs_block_sem.csv", index=False)

    # 16 Headline Wave 6 Contrasts with Wave 1 n=3 Epistemic Tiering
    contrasts = [
        # (Contrast, TagA, TagB, Metric, Epistemic_Class)
        ("Airway_Dipole_Core_SRRM2pH64_vs_LAT6pY",    "A1_SRRM2_NPM1_Acidosis_pH64", "A2_LAT_FcERI_TCR_6pY_Solo",  "psi_core", "Tier1_LargeAmplitude_Switch"),
        ("Airway_Dipole_Peak_SRRM2WT_vs_NPM1WT",      "A1_SRRM2_NPM1_Human_WT_pH74", "A1_NPM1_Human_WT_Solo",      "psi_peak", "Tier1_LargeAmplitude_Switch"),
        ("IntraNuclear_Dipole_SRRM2_vs_NPM1_Core",    "A1_SRRM2_NPM1_Human_WT_pH74", "A1_NPM1_Human_WT_Solo",      "psi_core", "Tier1_LargeAmplitude_Switch"),
        ("SRRM2_CLK_11pST_Neutralization_PsiCore",    "A1_SRRM2_NPM1_Human_WT_pH74", "A1_SRRM2_CLK11pST_NPM1_pH74","psi_core", "Tier1_LargeAmplitude_Switch"),
        ("SRRM2_Acidosis_pH64_PsiCore_Boost",         "A1_SRRM2_NPM1_Acidosis_pH64", "A1_SRRM2_NPM1_Human_WT_pH74","psi_core", "Tier1_LargeAmplitude_Switch"),
        ("NPM1_CK2_CDK_7pST_259x_Dispersal_Kp",       "A1_NPM1_Human_WT_Solo",       "A1_NPM1_CK2_CDK_7pST_Solo",  "log10_Kp", "Tier1_LargeAmplitude_Switch"),
        ("LAT_LCP2_93x_CoCondensation_Kp",            "A2_LAT_LCP2_Human_WT_pH74",   "A2_LAT_Human_WT_Solo",       "log10_Kp", "Tier1_LargeAmplitude_Switch"),
        ("LAT_6pY_Solo_Donnan_Surge_PsiCore",         "A2_LAT_Human_WT_Solo",        "A2_LAT_FcERI_TCR_6pY_Solo",  "psi_core", "Tier1_LargeAmplitude_Switch"),
        ("Mouse_vs_Human_LAT_LCP2_12x_Collapse_Kp",   "A2_LAT_LCP2_Human_WT_pH74",   "A2_LAT_LCP2_Mouse_WT",       "log10_Kp", "Tier1_LargeAmplitude_Switch"),
        ("NR3C1_GR_8pS_SteroidRes_23x_Dispersal_Kp",  "A3_NR3C1_GR_Human_WT_pH74",   "A3_NR3C1_GR_SteroidRes_8pS", "log10_Kp", "Tier1_LargeAmplitude_Switch"),
        ("NR3C1_GR_8pS_SteroidRes_PsiCore_Plunge",    "A3_NR3C1_GR_Human_WT_pH74",   "A3_NR3C1_GR_SteroidRes_8pS", "psi_core", "Tier1_LargeAmplitude_Switch"),
        ("Mouse_vs_Human_MAVS_PolarityFlip_PsiCore",  "A3_MAVS_Mouse_WT_pH74",       "A3_MAVS_Human_WT_pH74",      "psi_core", "Tier1_LargeAmplitude_Switch"),
        ("Mouse_vs_Human_MAVS_15x_Weakening_Kp",      "A3_MAVS_Human_WT_pH74",       "A3_MAVS_Mouse_WT_pH74",      "log10_Kp", "Tier1_LargeAmplitude_Switch"),
        # Tier-2 Single-Seed Point Mutations (MUST require n=3 independent seeds before promotion!)
        ("Variant_NR3C1_N363S_NFE_SingleSeed_Kp",     "A3_NR3C1_GR_Human_WT_pH74",   "A3_NR3C1_GR_N363S_NFE",      "log10_Kp", "Tier2_SingleSeed_Variant_Needs_n3"),
        ("Variant_MAVS_S409F_AFR_SingleSeed_Kp",      "A3_MAVS_Human_WT_pH74",       "A3_MAVS_S409F_AFR_pH74",     "log10_Kp", "Tier2_SingleSeed_Variant_Needs_n3"),
        ("Variant_LCP2_S410C_NFE_SingleSeed_PsiCore", "A2_LAT_LCP2_S410C_NFE",       "A2_LAT_LCP2_Human_WT_pH74",  "psi_core", "Tier2_SingleSeed_Variant_Needs_n3"),
        ("Variant_SRRM2_R682C_SAS_SingleSeed_PsiPeak","A1_SRRM2_NPM1_Human_WT_pH74", "A1_SRRM2_R682C_SAS_NPM1",    "psi_peak", "Tier2_SingleSeed_Variant_Needs_n3"),
    ]

    c_rows = []
    for cname, tagA, tagB, metric, e_cls in contrasts:
        a = block_raw[tagA][metric]
        b = block_raw[tagB][metric]
        t_stat, p_val = stats.ttest_ind(a, b, equal_var=False)
        if e_cls.startswith("Tier2"):
            tier = "PROVISIONAL_SINGLE_SEED_PRIORITY_N3"
        elif float(p_val) < 0.05:
            tier = "TIER1_BLOCK_ROBUST_CONFIRMED_LARGE_SWITCH"
        else:
            tier = "UNDERPOWERED_N1_PRIORITY_N3"
        c_rows.append({
            "Contrast": cname,
            "Epistemic_Class": e_cls,
            "Condition_A": tagA,
            "Condition_B": tagB,
            "Metric": metric,
            "n_blocks_each": 5,
            "n_seeds_current": 1,
            "Mean_A": round(float(np.mean(a)), 3),
            "SEM_A": round(float(np.std(a, ddof=1) / math.sqrt(5)), 3),
            "Mean_B": round(float(np.mean(b)), 3),
            "SEM_B": round(float(np.std(b, ddof=1) / math.sqrt(5)), 3),
            "Delta_A_minus_B": round(float(np.mean(a) - np.mean(b)), 3),
            "Welch_t_block": round(float(t_stat), 2) if math.isfinite(float(t_stat)) else np.nan,
            "Welch_p_block": float(p_val) if math.isfinite(float(p_val)) else np.nan,
            "Cohens_d_block": round(cohens_d(a, b), 2),
            "Triage_Tier": tier,
        })
    df_c = pd.DataFrame(c_rows)
    df_c.to_csv(OUT / "calvados2_wave6_block_contrasts.csv", index=False)
    return df_blk, df_c


def main() -> None:
    print("=== [1/3] Lombardo Airway/Autoimmune (n=54) 10,000x Bootstraps & Exact Tests ===")
    lomb = run_lombardo_airway_bootstraps(10000)
    print(json.dumps(lomb, indent=2))

    print("\n=== [2/3] n=500 Paired Monte Carlo Wave 6 PK/PD Ensembles ===")
    df_mc = run_monte_carlo_wave6(500)
    print(df_mc[["Model", "Comparison", "Metric", "Effect_median", "Effect_95CI", "Cohens_d", "MannWhitney_p", "Pct_Draws_Concordant"]].to_string(index=False))

    print("\n=== [3/3] CALVADOS-2 18-Slab 5-Block Trajectory Triage ===")
    df_blk, df_c = run_wave6_calvados2_5block_triage()
    print(df_c[["Contrast", "Metric", "Mean_A", "Mean_B", "Delta_A_minus_B", "Welch_p_block", "Cohens_d_block", "Triage_Tier"]].to_string(index=False))

    (OUT / "wave6_bootstrap_and_exact_tests_summary.json").write_text(
        json.dumps({"lombardo_airway_bootstrap": lomb}, indent=2)
    )
    print(f"\nAll Wave 6 statistical validation outputs saved to {OUT}")


if __name__ == "__main__":
    main()
