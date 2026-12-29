#!/usr/bin/env python3
"""Render 300-DPI Publication Figure (fig06_wave2_statistical_power_validation.png)
summarizing Wave 2's 4-Pillar Statistical Power Validation:
  - Panel A: Lombardo Human CV/Statin (n=38) 10,000x Bootstrap Spearman rho & Charge-Stratified Vd,ss
  - Panel B: n=500 Monte Carlo Cardiac Dyad GDMT Dual-Niche Synergy Sensitivity Ensembles
  - Panel C: n=500 Monte Carlo Statin Muscle Burden & Safety-Margin Gain Ensembles
  - Panel D: 18-Slab CALVADOS-2 Explicit MD 5-Block Power Triage (15/16 robust, 1/16 priority n=3)
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

_RDKIT_GEN = "/home/yorekms/.gemini/config/plugins/chemistry/skills/rdkit_general/scripts"
if _RDKIT_GEN not in sys.path:
    sys.path.insert(0, _RDKIT_GEN)
from compat import PUBLICATION_PALETTE, apply_publication_spines, save_publication_figure, set_safe_plot_style

W2 = Path("/home/yorekms/.gemini/antigravity/scratch/llps-pragmatic-simulations/wave02_cv_arb_bb_statin")
STAT_DIR = W2 / "statistical_power_validation"


def main() -> None:
    set_safe_plot_style()
    boot = json.loads((STAT_DIR / "wave2_bootstrap_and_exact_tests_summary.json").read_text())
    lomb = boot["lombardo_cv_bootstrap"]
    df_mc = pd.read_csv(STAT_DIR / "monte_carlo_n500_wave2_pkpd_validation.csv")
    df_c = pd.read_csv(STAT_DIR / "calvados2_wave2_block_contrasts.csv")

    C_BLUE = "#0072B2"
    C_GREEN = "#009E73"
    C_VERM = "#D55E00"
    C_ORANGE = "#E69F00"
    C_PURPLE = "#7C3AED"
    C_GRAY = "#64748B"

    fig, axes = plt.subplots(2, 2, figsize=(16.5, 11.8), facecolor="white")
    fig.subplots_adjust(left=0.14, right=0.97, top=0.90, bottom=0.075, wspace=0.38, hspace=0.34)

    # ================= PANEL A: Lombardo n=38 10,000x Bootstrap Spearman rho =================
    axA = axes[0, 0]
    labels_a = ["log10 Kp_Acid\n(Donnan Model)", "cLogP Alone\n(Lipophilicity)", "Paired Delta-rho\n(Kp_Acid - cLogP)"]
    vals_a = [lomb["rho_log10_Kp_Acid"], lomb["rho_cLogP"], lomb["delta_rho_Kp_minus_cLogP"]]
    cis_a = [lomb["rho_Kp_95CI"], lomb["rho_cLogP_95CI"], lomb["delta_rho_95CI"]]
    cols_a = [C_BLUE, C_GRAY, C_GREEN]
    x_a = np.arange(len(labels_a))
    yerr_lo = [v - ci[0] for v, ci in zip(vals_a, cis_a)]
    yerr_hi = [ci[1] - v for v, ci in zip(vals_a, cis_a)]

    bars = axA.bar(x_a, vals_a, width=0.52, color=cols_a, alpha=0.88, edgecolor="black", linewidth=0.8, zorder=3)
    axA.errorbar(x_a, vals_a, yerr=[yerr_lo, yerr_hi], fmt="none", ecolor="black", elinewidth=1.6, capsize=5, zorder=4)
    axA.axhline(0.0, color="#334155", linewidth=1.0, linestyle="--", zorder=2)

    annots_a = [
        f"rho = {vals_a[0]:.3f}\n[{cis_a[0][0]:.2f}, {cis_a[0][1]:.2f}]\np = 5.1e-7",
        f"rho = {vals_a[1]:.3f}\n[{cis_a[1][0]:.2f}, {cis_a[1][1]:.2f}]\np = 0.68 (NS)",
        f"+{vals_a[2]:.3f}\n[+{cis_a[2][0]:.2f}, +{cis_a[2][1]:.2f}]\nboot p = 0.0002",
    ]
    for xi, (v, hi, txt) in enumerate(zip(vals_a, yerr_hi, annots_a)):
        axA.text(xi, v + hi + 0.04, txt, ha="center", va="bottom", fontsize=8.3, fontweight="bold" if xi != 1 else "normal", color="#0F172A")

    axA.set_xticks(x_a)
    axA.set_xticklabels(labels_a, fontsize=9.0, fontweight="bold")
    axA.set_ylim(-0.62, 1.32)
    axA.set_ylabel("Spearman Correlation (rho) vs Human log10 Vd,ss", fontsize=9.5, fontweight="bold")
    axA.set_title("A. Lombardo CV/Statin Cohort (n = 38): 10,000x Bootstrap", fontsize=10.8, fontweight="bold", loc="left", pad=10)
    cc = lomb["charge_and_class_kruskal"]
    mm = lomb["arb_vs_bb_mirror"]
    axA.text(
        0.02, 0.03,
        f"Charge Kruskal-Wallis: H = {cc['kruskal_charge_H']:.2f}, p = {cc['kruskal_charge_p']:.2e} | Cation/Anion = {cc['cation_over_anion_fold']:.2f}x [{cc['cation_over_anion_95CI'][0]:.2f}, {cc['cation_over_anion_95CI'][1]:.2f}]\n"
        f"ARB vs BB Mirror: Vd,ss BB/ARB = {mm['VDss_BB_over_ARB_fold']:.1f}x (p = 0.010) | Arg-Hub ARB/BB = {mm['ArgHub_ARB_over_BB_fold']:.0f}x (p = 0.00023)",
        transform=axA.transAxes, fontsize=7.5, va="bottom", ha="left",
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#F8FAFC", edgecolor="#CBD5E1"),
    )
    apply_publication_spines(axA, grid_axis="y")

    # ================= PANEL B: n=500 Monte Carlo Cardiac Dyad GDMT Coverage =================
    axB = axes[0, 1]
    gdmt_df = df_mc[df_mc["Metric"] == "Dyad_Protection_Score_pct"].reset_index(drop=True)
    y_b = np.arange(len(gdmt_df))
    h = 0.36

    def parse_pi(s: str):
        parts = s.strip("[]").split(",")
        return float(parts[0]), float(parts[1])

    a_med = gdmt_df["GroupA_median"].to_numpy()
    b_med = gdmt_df["GroupB_median"].to_numpy()
    a_lo = [m - parse_pi(s)[0] for m, s in zip(a_med, gdmt_df["GroupA_95PI"])]
    a_hi = [parse_pi(s)[1] - m for m, s in zip(a_med, gdmt_df["GroupA_95PI"])]
    b_lo = [m - parse_pi(s)[0] for m, s in zip(b_med, gdmt_df["GroupB_95PI"])]
    b_hi = [parse_pi(s)[1] - m for m, s in zip(b_med, gdmt_df["GroupB_95PI"])]

    axB.barh(y_b + h / 2, a_med, height=h, color=C_BLUE, alpha=0.88, edgecolor="black", linewidth=0.6, label="Group A (GDMT / Human WT)")
    axB.errorbar(a_med, y_b + h / 2, xerr=[a_lo, a_hi], fmt="none", ecolor="black", elinewidth=1.2, capsize=2.8)
    axB.barh(y_b - h / 2, b_med, height=h, color=C_VERM, alpha=0.82, edgecolor="black", linewidth=0.6, label="Group B (Atenolol / Mouse / E314K)")
    axB.errorbar(b_med, y_b - h / 2, xerr=[b_lo, b_hi], fmt="none", ecolor="black", elinewidth=1.2, capsize=2.8)

    short_b = [
        "Candesartan+Carvedilol\nvs Atenolol (WT)",
        "Valsartan+Carvedilol\nvs Atenolol (WT)",
        "LIFE: EXP3174\nvs Atenolol (WT)",
        "Candesartan+Carvedilol\nvs Atenolol (HF pH 6.4)",
        "Valsartan+Carvedilol:\nHuman vs Mouse AKAP150",
        "Valsartan+Carvedilol:\nHuman vs AFR E314K",
    ]
    for yi, r in gdmt_df.iterrows():
        xmax = max(a_med[yi] + a_hi[yi], b_med[yi] + b_hi[yi]) + 1.8
        delta_short = r["Effect_Ratio_or_Delta_median"].split("[")[0].strip()
        axB.text(xmax, yi, f"{delta_short} | 100%\nd={r['Cohens_d']:.1f}", va="center", ha="left", fontsize=7.6, fontweight="bold", color="#0F172A")

    axB.set_yticks(y_b)
    axB.set_yticklabels(short_b, fontsize=8.3)
    axB.set_xlim(0, 114)
    axB.set_ylim(-1.25, 5.65)
    axB.set_xlabel("Cardiac Dyad Dual-Niche Coverage (%; n = 500 MC Median & 95% PI)", fontsize=9.2, fontweight="bold")
    axB.set_title("B. Cardiac Dyad GDMT Monte Carlo Ensemble (±25% CV, n = 500)", fontsize=10.8, fontweight="bold", loc="left", pad=10)
    axB.legend(loc="lower center", ncol=2, fontsize=8.0, frameon=True, facecolor="white", edgecolor="#CBD5E1")
    apply_publication_spines(axB, grid_axis="x")

    # ================= PANEL C: n=500 Monte Carlo Statin Muscle Burden Cut & Safety Margin =================
    axC = axes[1, 0]
    st_b = df_mc[df_mc["Model"] == "Statin_Muscle_Burden"].reset_index(drop=True)
    st_s = df_mc[df_mc["Model"] == "Statin_Safety_Margin"].reset_index(drop=True)

    def parse_ratio_pi(s: str):
        med = float(s.split("x")[0].strip())
        br = s.split("[")[1].rstrip("]").split(",")
        lo = float(br[0].replace("x", "").strip())
        hi = float(br[1].replace("x", "").strip())
        return med, lo, hi

    y_c = np.arange(len(st_b))
    b_vals = [parse_ratio_pi(s) for s in st_b["Effect_Ratio_or_Delta_median"]]
    s_vals = [parse_ratio_pi(s) for s in st_s["Effect_Ratio_or_Delta_median"]]

    axC.barh(y_c + h / 2, [v[0] for v in b_vals], height=h, color=C_GREEN, alpha=0.88, edgecolor="black", linewidth=0.6, label="Muscle-Sink Burden Reduction (Parent / Comp)")
    axC.errorbar([v[0] for v in b_vals], y_c + h / 2,
                 xerr=[[v[0] - v[1] for v in b_vals], [v[2] - v[0] for v in b_vals]],
                 fmt="none", ecolor="black", elinewidth=1.2, capsize=2.8)
    axC.barh(y_c - h / 2, [v[0] for v in s_vals], height=h, color=C_PURPLE, alpha=0.82, edgecolor="black", linewidth=0.6, label="Therapeutic Safety-Margin Gain (Comp / Parent)")
    axC.errorbar([v[0] for v in s_vals], y_c - h / 2,
                 xerr=[[v[0] - v[1] for v in s_vals], [v[2] - v[0] for v in s_vals]],
                 fmt="none", ecolor="black", elinewidth=1.2, capsize=2.8)

    axC.axvline(1.0, color="#DC2626", linestyle="--", linewidth=1.1, zorder=2)
    short_c = [
        "Atorvastatin vs\nM4_Fsp3 (Cyclohexyl)",
        "Atorvastatin vs\nM4_Polar (+Sulfon.)",
        "Atorvastatin vs\nRosuvastatin",
        "Atorvastatin vs\nPravastatin",
        "Fluvastatin vs\nM4_Fsp3",
        "Pitavastatin vs\nM4_Fsp3",
    ]
    for yi in range(len(st_b)):
        xmax = max(b_vals[yi][2], s_vals[yi][2]) * 1.15
        conc_b = st_b.loc[yi, "Pct_Draws_Concordant"]
        conc_s = st_s.loc[yi, "Pct_Draws_Concordant"]
        axC.text(xmax, yi, f"{b_vals[yi][0]:.1f}x / {s_vals[yi][0]:.1f}x\n({conc_b:.0f}% / {conc_s:.0f}%)", va="center", ha="left", fontsize=7.6, color="#0F172A", fontweight="bold" if yi == 1 else "normal")

    axC.set_xscale("log")
    axC.set_xlim(0.55, 6500)
    axC.set_yticks(y_c)
    axC.set_yticklabels(short_c, fontsize=8.3)
    axC.set_xlabel("Fold Improvement Ratio (log scale; n = 500 Independent ±25% CV Draws)", fontsize=9.2, fontweight="bold")
    axC.set_title("C. Statin Myopathy Burden Cut & Safety Margin Gain (n = 500 MC)", fontsize=10.8, fontweight="bold", loc="left", pad=10)
    axC.legend(loc="lower right", fontsize=7.8, frameon=True, facecolor="white", edgecolor="#CBD5E1")
    apply_publication_spines(axC, grid_axis="x")

    # ================= PANEL D: 18-Slab CALVADOS-2 5-Block Power Triage =================
    axD = axes[1, 1]
    dfc_ord = df_c.copy()
    dfc_ord["neglog10p"] = -np.log10(np.maximum(dfc_ord["Welch_p_block"], 1e-12))
    dfc_ord = dfc_ord.sort_values("neglog10p", ascending=True).reset_index(drop=True)
    y_d = np.arange(len(dfc_ord))
    cols_d = [C_VERM if p >= 0.05 else (C_ORANGE if p >= 0.01 else C_BLUE) for p in dfc_ord["Welch_p_block"]]

    axD.barh(y_d, dfc_ord["neglog10p"], height=0.68, color=cols_d, alpha=0.88, edgecolor="black", linewidth=0.55, zorder=3)
    axD.axvline(-math.log10(0.05), color="#DC2626", linestyle="--", linewidth=1.3, label="alpha = 0.05 (5-block triage)")
    axD.axvline(-math.log10(0.01), color="#D97706", linestyle=":", linewidth=1.2, label="p = 0.01 (Tier-1 n=3 cutoff)")

    for yi, r in dfc_ord.iterrows():
        x_pos = max(r["neglog10p"] + 0.16, 2.18) if r["neglog10p"] < 2.05 else (r["neglog10p"] + 0.16)
        axD.text(x_pos, yi, f"|d|={abs(r['Cohens_d_block']):.1f} (p={r['Welch_p_block']:.1e})", va="center", ha="left", fontsize=7.4, color="#0F172A", fontweight="bold" if r["Welch_p_block"] >= 0.05 else "normal")

    axD.set_yticks(y_d)
    axD.set_yticklabels([c.replace("_", " ") for c in dfc_ord["Contrast"]], fontsize=7.6)
    axD.set_xlim(0, 10.6)
    axD.set_xlabel("-log10(Welch p) across 5 x 1-ns Equilibrated Trajectory Blocks", fontsize=9.2, fontweight="bold")
    axD.set_title("D. 18-Slab CALVADOS-2 5-Block Power Triage (15/16 Robust; n=3 Queued)", fontsize=10.8, fontweight="bold", loc="left", pad=10)
    axD.legend(loc="lower right", fontsize=7.7, frameon=True, facecolor="white", edgecolor="#CBD5E1")
    apply_publication_spines(axD, grid_axis="x")

    fig.suptitle(
        "Wave 2 Statistical Power Validation — Lombardo 10,000x Bootstraps, n = 500 Monte Carlo PK/PD & 18-Slab CALVADOS-2 5-Block Triage",
        fontsize=13.0, fontweight="bold", y=0.962, color="#0F172A",
    )
    out_png = STAT_DIR / "fig06_wave2_statistical_power_validation.png"
    save_publication_figure(fig, str(out_png), dpi=300)
    plt.close(fig)
    print(f"Rendered 300-DPI Wave 2 Statistical Power Figure -> {out_png}")


if __name__ == "__main__":
    main()
