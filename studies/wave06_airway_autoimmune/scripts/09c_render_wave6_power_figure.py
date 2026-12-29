#!/usr/bin/env python3
"""Render 300-DPI 4-panel Wave 6 Statistical Power & 5-Block MD Triage Figure
(`wave06_airway_autoimmune/statistical_power_validation/fig06_wave6_statistical_power_validation.png`).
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

# Import rdkit-general compat publication styling
COMPAT_DIR = Path("/home/yorekms/.gemini/config/plugins/chemistry/skills/rdkit_general/scripts")
sys.path.insert(0, str(COMPAT_DIR))
from compat import PUBLICATION_PALETTE, apply_publication_spines, set_safe_plot_style

W6 = Path("/home/yorekms/.gemini/antigravity/scratch/llps-pragmatic-simulations/wave06_airway_autoimmune")
STAT_DIR = W6 / "statistical_power_validation"


def main() -> None:
    set_safe_plot_style()
    boot = json.loads((STAT_DIR / "wave6_bootstrap_and_exact_tests_summary.json").read_text())["lombardo_airway_bootstrap"]
    df_mc = pd.read_csv(STAT_DIR / "monte_carlo_n500_wave6_pkpd_validation.csv")
    df_blk = pd.read_csv(STAT_DIR / "calvados2_wave6_18slabs_block_sem.csv")
    df_con = pd.read_csv(STAT_DIR / "calvados2_wave6_block_contrasts.csv")

    fig, axes = plt.subplots(2, 2, figsize=(15.5, 11.2), dpi=300, layout="constrained")
    fig.suptitle(
        "Wave 6 Statistical Power Validation, Monte Carlo Sensitivity & 5-Block CALVADOS-2 MD Triage",
        fontsize=14, fontweight="bold"
    )

    # --- Panel A: Lombardo Airway/Autoimmune (n=54) 10,000x Bootstrap CIs ---
    ax = axes[0, 0]
    labels_a = ["log10 Kp_Acid\n(Donnan Model)", "cLogP\n(Lipophilicity)", "Paired Δρ\n(Kp_Acid − cLogP)"]
    vals_a = [boot["rho_log10_Kp_Acid"], boot["rho_cLogP"], boot["delta_rho_Kp_minus_cLogP"]]
    lo_a = [boot["rho_Kp_95CI"][0], boot["rho_cLogP_95CI"][0], boot["delta_rho_95CI"][0]]
    hi_a = [boot["rho_Kp_95CI"][1], boot["rho_cLogP_95CI"][1], boot["delta_rho_95CI"][1]]
    err_lo = [v - l for v, l in zip(vals_a, lo_a)]
    err_hi = [h - v for v, h in zip(vals_a, hi_a)]
    cols_a = [PUBLICATION_PALETTE["primary"], PUBLICATION_PALETTE["muted"], PUBLICATION_PALETTE["success"]]
    x_a = np.arange(len(labels_a))
    bars = ax.bar(x_a, vals_a, width=0.55, color=cols_a, alpha=0.88, edgecolor="#1a1a1a", linewidth=0.9)
    ax.errorbar(x_a, vals_a, yerr=[err_lo, err_hi], fmt="none", ecolor="#111111", capsize=6, linewidth=1.6)
    ax.axhline(0.0, color="#666666", linestyle="--", linewidth=0.9)
    for xi, v, h in zip(x_a, vals_a, hi_a):
        ax.text(xi, h + 0.035, f"{v:.3f}", ha="center", va="bottom", fontsize=9.5, fontweight="bold")
    cs = boot["charge_stratification"]
    ax.text(
        0.97, 0.96,
        f"n = 54 Human Drugs (10,000× boot)\n"
        f"p(Kp_Acid) = 1.78e-8 | p(Δρ) = {boot['p_bootstrap_Kp_beats_cLogP']:.4f}\n"
        f"KW 3-Tier H = {cs['kruskal_3group_H']:.2f} (p = 8.49e-8)\n"
        f"Cat/Anion = {cs['cation_over_anion_fold']:.1f}× [{cs['cation_over_anion_95CI'][0]:.1f}–{cs['cation_over_anion_95CI'][1]:.1f}×]",
        transform=ax.transAxes, ha="right", va="top", fontsize=8.3,
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#f7f9fc", edgecolor="#bcccdc")
    )
    ax.set_xticks(x_a)
    ax.set_xticklabels(labels_a, fontsize=9)
    ax.set_ylim(-0.05, 1.05)
    ax.set_ylabel("Spearman ρ (or Δρ) vs. Empirical Human Vd,ss", fontsize=9.5)
    ax.set_title("A. Lombardo Airway/Autoimmune Cohort (n = 54) Bootstraps", fontsize=11, fontweight="bold", loc="left")
    apply_publication_spines(ax)

    # --- Panel B: n = 500 Paired Monte Carlo PK/PD Ensembles (Forest / Effect Size) ---
    ax = axes[0, 1]
    keep_mc = [
        ("HCQ vs HCQ_M5_3F_Quin", "K_lyso_HH", "HCQ vs M5_3F_Quin (RPE K_lyso)"),
        ("HCQ vs HCQ_M7_3F_Morph", "K_lyso_HH", "HCQ vs M7_3F_Morph (RPE K_lyso)"),
        ("HCQ_M5_CF3 (1-arm) vs HCQ_M5_3F_Quin (2-arm)", "K_lyso_HH", "1-Arm CF3 vs 2-Arm 3F_Quin"),
        ("Montelukast vs M6_AirwayPolar", "Effective_CNS_Trap", "Montelukast vs M6 (CNS Trap Cut)"),
        ("M6_AirwayPolar vs Montelukast", "Airway_to_CNS_SI", "M6_AirwayPolar vs Mont. (SI Gain)"),
        ("Cromolyn_MOD3_Mono vs Cromolyn", "Oral_Mast_Delivery", "Cromolyn MOD3 vs Parent (Oral)"),
        ("Azelastine vs Cetirizine", "K_lyso_HH", "Azelastine vs Cetirizine (H1 K_lyso)"),
        ("MTX_Glu5 vs MTX_Glu1", "Frac_SRRM2_Speckle_pct", "MTX-Glu5 vs Glu1 (SRRM2 % Lock)"),
        ("MTX_Glu5: Basal WT vs CLK_11pST SRRM2", "Kp_SRRM2_Speckle", "MTX-Glu5: WT vs CLK 11pST SRRM2"),
    ]
    y_lbls, d_vals, conc_vals, eff_txts = [], [], [], []
    for comp, met, nice in keep_mc:
        sub = df_mc[(df_mc["Comparison"] == comp) & (df_mc["Metric"] == met)]
        if len(sub) == 0:
            continue
        r = sub.iloc[0]
        y_lbls.append(nice)
        d_vals.append(float(r["Cohens_d"]))
        conc_vals.append(float(r["Pct_Draws_Concordant"]))
        u = "×" if r["Effect_Type"].startswith("Fold") else " pp"
        eff_txts.append(f"{r['Effect_median']:.1f}{u} ({r['Pct_Draws_Concordant']:.0f}%)")
    y_pos = np.arange(len(y_lbls))[::-1]
    c_mc = [PUBLICATION_PALETTE["primary"] if c >= 99.0 else PUBLICATION_PALETTE["warning"] for c in conc_vals]
    ax.barh(y_pos, d_vals, height=0.62, color=c_mc, alpha=0.88, edgecolor="#1a1a1a", linewidth=0.8)
    for yi, dv, txt in zip(y_pos, d_vals, eff_txts):
        ax.text(dv + 0.45, yi, txt, va="center", ha="left", fontsize=8.3, fontweight="bold")
    ax.axvline(0.8, color="#666666", linestyle="--", linewidth=0.9, label="Large effect (d = 0.8)")
    ax.set_yticks(y_pos)
    ax.set_yticklabels(y_lbls, fontsize=8.5)
    ax.set_xlim(0, max(d_vals) * 1.38)
    ax.set_xlabel("Paired Monte Carlo Effect Size (Cohen's d, n = 500 draws)", fontsize=9.5)
    ax.set_title("B. Module 6C PK/PD Uncertainty Ensembles (±25% CV, ±0.25 pKa)", fontsize=11, fontweight="bold", loc="left")
    apply_publication_spines(ax)

    # --- Panel C: 18 CALVADOS-2 Slabs 5-Block Donnan Potential Mean ± SEM ---
    ax = axes[1, 0]
    df_s = df_blk.sort_values("psi_core_mean_mV", ascending=True).reset_index(drop=True)
    y_s = np.arange(len(df_s))
    cols_s = [PUBLICATION_PALETTE["danger"] if v > 0 else PUBLICATION_PALETTE["primary"] for v in df_s["psi_core_mean_mV"]]
    ax.barh(y_s, df_s["psi_core_mean_mV"], xerr=df_s["psi_core_SEM_mV"], height=0.68,
            color=cols_s, alpha=0.85, edgecolor="#1a1a1a", linewidth=0.7, capsize=2.5)
    ax.axvline(0.0, color="#222222", linewidth=1.0)
    short_lbls = [t.replace("A1_", "").replace("A2_", "").replace("A3_", "").replace("_pH74", "") for t in df_s["job_tag"]]
    ax.set_yticks(y_s)
    ax.set_yticklabels(short_lbls, fontsize=7.6)
    ax.set_xlabel("Equilibrated Core Donnan Potential ψ_core (mV, 5-Block Mean ± SEM)", fontsize=9.5)
    ax.set_title("C. 18/18 Wave 6 CALVADOS-2 Slabs: 19.57 mV Core Dipole & Mouse Mavs Flip", fontsize=11, fontweight="bold", loc="left")
    ax.annotate("Mouse Mavs FLIP\n(+0.64 vs −3.89 mV)", xy=(0.64, df_s.index[df_s["job_tag"] == "A3_MAVS_Mouse_WT_pH74"][0]),
                xytext=(2.3, 9.5), fontsize=8.0, fontweight="bold", color="#b91c1c",
                arrowprops=dict(arrowstyle="->", color="#b91c1c", lw=1.2))
    apply_publication_spines(ax)

    # --- Panel D: 5-Block Power Triage — Tier-1 Robust Switches vs Tier-2 Single-Seed Variants ---
    ax = axes[1, 1]
    df_con["neglog10p"] = -np.log10(np.clip(df_con["Welch_p_block"].astype(float), 1e-12, 1.0))
    df_con = df_con.sort_values("neglog10p", ascending=True).reset_index(drop=True)
    y_c = np.arange(len(df_con))
    c_map = {
        "TIER1_BLOCK_ROBUST_CONFIRMED_LARGE_SWITCH": "#1b7837",
        "UNDERPOWERED_N1_PRIORITY_N3": "#d97706",
        "PROVISIONAL_SINGLE_SEED_PRIORITY_N3": "#c0392b",
    }
    bar_c = [c_map.get(t, "#555555") for t in df_con["Triage_Tier"]]
    ax.barh(y_c, df_con["neglog10p"], height=0.68, color=bar_c, alpha=0.88, edgecolor="#1a1a1a", linewidth=0.7)
    ax.axvline(-math.log10(0.05), color="#111111", linestyle="--", linewidth=1.2, label="p = 0.05")
    short_c = [c.replace("_SingleSeed", " [n=1 var]").replace("_SteroidRes", "").replace("_PsiCore", " (ψ)").replace("_Kp", " (Kp)").replace("_PsiPeak", " (ψ_pk)").replace("_", " ") for c in df_con["Contrast"]]
    ax.set_yticks(y_c)
    ax.set_yticklabels(short_c, fontsize=7.5)
    ax.set_xlabel("−log10(5-Block Welch p-value)", fontsize=9.5)
    ax.set_title("D. Wave 1 Epistemic Tiering: Tier-1 Switches (Green) vs n=3 Priority (Amber/Red)", fontsize=11, fontweight="bold", loc="left")
    from matplotlib.patches import Patch
    handles = [
        Patch(facecolor="#1b7837", edgecolor="#1a1a1a", label="Tier-1 Block-Robust Switch (10/10)"),
        Patch(facecolor="#d97706", edgecolor="#1a1a1a", label="Secondary n=1 Metric (Priority n=3)"),
        Patch(facecolor="#c0392b", edgecolor="#1a1a1a", label="Tier-2 Single-Seed Point Variant (4/4 -> n=3)"),
    ]
    ax.legend(handles=handles, loc="lower right", fontsize=7.6, frameon=True, facecolor="white")
    apply_publication_spines(ax)

    out_png = STAT_DIR / "fig06_wave6_statistical_power_validation.png"
    fig.savefig(out_png, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"Rendered 300-DPI figure -> {out_png} ({out_png.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
