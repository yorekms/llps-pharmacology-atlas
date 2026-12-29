#!/usr/bin/env python3
r"""
Sim_P15 CPU-Only Publication Figure Generator (Script 04 — Polished Layout):
Generates 6 multi-panel, 350-DPI publication figures (both PNG and vector PDF) in:
  Z:\Matt\Sim_P15_PRKAR1A_PKA_and_AR_PolyQ_Clinical_Atlas\01_COMPLETE_ANALYSIS_AND_FIGURES\02_Publication_Figures_350DPI\

STRICTLY 100% CPU-ONLY (Matplotlib Agg backend). Zero GPU usage.
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.gridspec import GridSpec
import numpy as np
import pandas as pd

ROOT = Path(r"Z:\Matt\Sim_P15_PRKAR1A_PKA_and_AR_PolyQ_Clinical_Atlas")
OUT_BASE = ROOT / "01_COMPLETE_ANALYSIS_AND_FIGURES"
OUT_TABLES = OUT_BASE / "03_Master_Tables_and_Statistics"
OUT_FIGS = OUT_BASE / "02_Publication_Figures_350DPI"
OUT_FIGS.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
    "font.size": 9.2,
    "axes.titlesize": 10.2,
    "axes.titleweight": "bold",
    "axes.titlepad": 10,
    "axes.labelsize": 9.2,
    "axes.labelweight": "bold",
    "xtick.labelsize": 8.2,
    "ytick.labelsize": 8.2,
    "legend.fontsize": 7.6,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.linewidth": 1.0,
    "xtick.major.width": 0.9,
    "ytick.major.width": 0.9,
    "savefig.dpi": 350,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

C_NAVY = "#0F3D6E"
C_BLUE = "#0284C7"
C_TEAL = "#0F766E"
C_RED = "#B91C1C"
C_ORANGE = "#C2410C"
C_AMBER = "#D97706"
C_PURPLE = "#6D28D9"
C_MAGENTA = "#BE185D"
C_SLATE = "#475569"
C_GREEN = "#15803D"


def panel_label(ax: plt.Axes, letter: str, x: float = -0.14, y: float = 1.11) -> None:
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=13.5, fontweight="bold", va="top", ha="left", color="#0F172A")


def save_fig(fig: plt.Figure, stem: str) -> None:
    fig.savefig(OUT_FIGS / f"{stem}.png", dpi=350, bbox_inches="tight", facecolor="white")
    fig.savefig(OUT_FIGS / f"{stem}.pdf", bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"  [SAVED 350-DPI] {stem}.png / .pdf")


def smooth_3(y: np.ndarray) -> np.ndarray:
    k = np.array([0.25, 0.50, 0.25])
    out = np.convolve(np.pad(y, (1, 1), mode="wrap"), k, mode="valid")
    return out


def build_fig1(cg_cache: dict, df_cg: pd.DataFrame) -> None:
    fig = plt.figure(figsize=(14.0, 10.0), facecolor="white")
    gs = GridSpec(2, 2, figure=fig, wspace=0.34, hspace=0.40)
    fig.suptitle(
        "Sim_P15: PRKAR1A / PKA RIα Condensate Dissolution by FLC Oncofusion & Carney Axis vs. Dual-Pole cAMP Architecture",
        fontsize=12.2, fontweight="bold", y=0.985, color="#0F172A",
    )

    profs = cg_cache["profiles"]

    # Panel A: Slab z-density profiles
    ax = fig.add_subplot(gs[0, 0])
    panel_label(ax, "A")
    ax.axvspan(38.64, 53.36, color="#E0F2FE", alpha=0.55, label="Core zone (42–58% z)")
    ax.axvspan(0, 16.56, color="#F1F5F9", alpha=0.65)
    ax.axvspan(75.44, 92.0, color="#F1F5F9", alpha=0.65, label="Dilute flanks")

    specs_a = [
        ("P15A_01_PRKAR1A_RIa_PKACa_WT_slab", "PRKAR1A_RIa", "WT RIα + PKA-Cα (Kp=3.11)", C_NAVY, "-"),
        ("P15A_07_PRKAR1A_Carney_Monomer_slab", "PRKAR1A_Carney", "Carney Monomer (Kp=2.37)", C_PURPLE, "--"),
        ("P15A_03_PRKAR1A_cAMP_Activated_slab", "PRKAR1A_cAMP", "cAMP-Activated (Kp=1.88)", C_AMBER, "-."),
        ("P15A_05_PRKAR1A_DNAJB1_PRKACA_FLC_slab", "DNAJB1_PRKACA", "FLC DNAJB1-PRKACA (Kp=1.66)", C_RED, "-"),
    ]
    for jid, sp, lbl, col, ls in specs_a:
        z = np.array(profs[jid]["z_nm"])
        m = np.array(profs[jid]["species"][sp]["mean"])
        s = np.array(profs[jid]["species"][sp]["sem"])
        ax.plot(z, m, color=col, ls=ls, lw=2.1, label=lbl)
        ax.fill_between(z, np.maximum(0, m - s), m + s, color=col, alpha=0.14)
    ax.set_xlim(0, 92)
    ax.set_ylim(0, 72)
    ax.set_xlabel("Box z-coordinate (nm)")
    ax.set_ylabel("Equilibrated density (mg/mL)")
    ax.set_title("PRKAR1A / FLC Slab Profiles (λ_D = 0.7785 nm)")
    ax.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.94, fontsize=7.2)

    # Panel B: Bidirectional Slab vs Dispersed Kp & f_core40
    ax = fig.add_subplot(gs[0, 1])
    panel_label(ax, "B")
    states = [
        ("WT RIα\n+ PKA-Cα", "P15A_01_PRKAR1A_RIa_PKACa_WT_slab", "P15A_02_PRKAR1A_RIa_PKACa_WT_disp"),
        ("cAMP-\nActivated", "P15A_03_PRKAR1A_cAMP_Activated_slab", "P15A_04_PRKAR1A_cAMP_Activated_disp"),
        ("FLC Fusion\n(DNAJB1-Cα)", "P15A_05_PRKAR1A_DNAJB1_PRKACA_FLC_slab", "P15A_06_PRKAR1A_DNAJB1_PRKACA_FLC_disp"),
        ("Carney\nMonomer", "P15A_07_PRKAR1A_Carney_Monomer_slab", "P15A_08_PRKAR1A_Carney_Monomer_disp"),
    ]
    cg_idx = df_cg.set_index("job_id")
    x = np.arange(len(states))
    w = 0.34
    kp_sl = [float(cg_idx.loc[s[1], "Kp_focal"]) for s in states]
    se_sl = [float(cg_idx.loc[s[1], "Kp_focal_SEM"]) for s in states]
    kp_dp = [float(cg_idx.loc[s[2], "Kp_focal"]) for s in states]
    se_dp = [float(cg_idx.loc[s[2], "Kp_focal_SEM"]) for s in states]
    f40_sl = [float(cg_idx.loc[s[1], "f_core40_focal"]) for s in states]
    f40_dp = [float(cg_idx.loc[s[2], "f_core40_focal"]) for s in states]

    ax.bar(x - w / 2, kp_sl, w, yerr=se_sl, capsize=3.5, color=C_NAVY, edgecolor="#0F172A", lw=0.8, label="Slab init (Kp ± SEM)")
    ax.bar(x + w / 2, kp_dp, w, yerr=se_dp, capsize=3.5, color=C_BLUE, edgecolor="#0F172A", lw=0.8, alpha=0.88, label="Dispersed init (Kp ± SEM)")
    ax.axhline(1.0, color=C_SLATE, ls=":", lw=1.1, label="Uniform (Kp = 1.0)")

    for i in range(len(states)):
        ax.text(x[i] - w / 2, kp_sl[i] + se_sl[i] + 0.08, f"{kp_sl[i]:.2f}\n(f={f40_sl[i]:.2f})", ha="center", va="bottom", fontsize=7.0, fontweight="bold", color=C_NAVY)
        ax.text(x[i] + w / 2, kp_dp[i] + se_dp[i] + 0.08, f"{kp_dp[i]:.2f}\n(f={f40_dp[i]:.2f})", ha="center", va="bottom", fontsize=7.0, fontweight="bold", color=C_BLUE)

    # Clean bracket positioned well below legend
    ax.plot([0, 0, 2, 2], [4.45, 4.58, 4.58, 4.45], color=C_RED, lw=1.2)
    ax.text(1.0, 4.64, "FLC dissolution: f_core40 p = 0.0069 (g = 1.39)\nSlab Kp −47%  |  Disp Kp −27%", ha="center", va="bottom", fontsize=7.3, fontweight="bold", color=C_RED)

    ax.set_xticks(x)
    ax.set_xticklabels([s[0] for s in states])
    ax.set_ylim(0, 6.05)
    ax.set_ylabel("Partition coefficient Kp")
    ax.set_title("Bidirectional FLC & Carney Dissolution")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, 0.99), frameon=True, facecolor="white", fontsize=7.2, ncol=3)

    # Panel C: Dual-Pole cAMP Architecture (cleanly separated labels & badges)
    ax = fig.add_subplot(gs[1, 0])
    panel_label(ax, "C")
    dual_items = [
        ("Pole 2: PDE4D5 Basal\n(AKAP5/PSD95)", 63.97, C_TEAL, "P6Bv2"),
        ("Pole 2: PDE4D5 WT\n(3-Way Tug-of-War)", 1.68, C_TEAL, "P6Bv2"),
        ("Pole 2: PDE4D5 pS126\n(PKA Burst Evict)", 0.02, C_RED, "P6Bv2"),
        ("Pole 2: Zatolmilast (−1)\nin PDE4D5/PSD95", 0.536, C_ORANGE, "P6Bv2"),
        ("Pole 1: PRKAR1A WT\n(cAMP Sink Slab)", 3.109, C_NAVY, "P15A"),
        ("Pole 1: FLC Oncofusion\n(DNAJB1-PRKACA)", 1.658, C_RED, "P15A"),
        ("Pole 1: Carney Monomer\n(Dispersed)", 1.414, C_PURPLE, "P15A"),
        ("Pole 1: Zatolmilast (−1)\nin PRKAR1A RIα", 1.070, C_BLUE, "P15C"),
        ("Pole 1: H-89 (+1)\nin PRKAR1A RIα", 1.188, C_GREEN, "P15C"),
    ]
    y_pos = np.arange(len(dual_items))
    log_kps = [math.log10(max(0.015, d[1])) for d in dual_items]
    cols_d = [d[2] for d in dual_items]
    ax.barh(y_pos, log_kps, color=cols_d, edgecolor="#0F172A", lw=0.75, height=0.64, alpha=0.90)
    ax.axvline(0.0, color="#0F172A", lw=1.1, ls="--")
    ax.axhline(3.5, color=C_SLATE, lw=1.0, ls=":")
    for i, (lbl, val, col, camp) in enumerate(dual_items):
        lv = log_kps[i]
        ha = "left" if lv >= 0 else "right"
        dx = 0.06 if lv >= 0 else -0.06
        ax.text(lv + dx, i, f"Kp={val:.2f} [{camp}]", va="center", ha=ha, fontsize=7.1, fontweight="bold", color="#0F172A")
    # Place Pole callout badges in the 100% open negative-x space!
    ax.text(-2.95, 0.55, "POLE 2: PDE4D\nHydrolytic Sink\n(PKA pS126 evicts)", fontsize=7.2, fontweight="bold", color=C_TEAL, ha="left", va="center",
            bbox=dict(boxstyle="round,pad=0.28", fc="#F0FDFA", ec=C_TEAL, lw=0.8))
    ax.text(-2.95, 6.25, "POLE 1: PKA RIα\nBuffering Sink\n(2.0× Zatolmilast\nselectivity vs PDE)", fontsize=7.2, fontweight="bold", color=C_NAVY, ha="left", va="center",
            bbox=dict(boxstyle="round,pad=0.28", fc="#EFF6FF", ec=C_NAVY, lw=0.8))
    ax.set_yticks(y_pos)
    ax.set_yticklabels([d[0] for d in dual_items], fontsize=7.4)
    ax.invert_yaxis()
    ax.set_xlim(-3.15, 3.25)
    ax.set_xlabel("log10(Kp)  [← Core Eviction | Core Enrichment →]")
    ax.set_title("Dual-Pole cAMP Sinks (Both λ_D = 0.7785 nm)")

    # Panel D: Equilibration kinetics
    ax = fig.add_subplot(gs[1, 1])
    panel_label(ax, "D")
    steps_m = np.linspace(0.03, 3.0, 100)
    ax.axvspan(1.5, 3.0, color="#F8FAFC", alpha=0.95, label="Equilibrated (1.5–3.0M)")
    kin_specs = [
        ("P15A_01_PRKAR1A_RIa_PKACa_WT_slab", "PRKAR1A_RIa", "WT RIα (Slab)", C_NAVY, "-"),
        ("P15A_02_PRKAR1A_RIa_PKACa_WT_disp", "PRKAR1A_RIa", "WT RIα (Disp)", C_BLUE, "--"),
        ("P15A_05_PRKAR1A_DNAJB1_PRKACA_FLC_slab", "DNAJB1_PRKACA", "FLC Fusion (Slab)", C_RED, "-"),
        ("P15A_06_PRKAR1A_DNAJB1_PRKACA_FLC_disp", "DNAJB1_PRKACA", "FLC Fusion (Disp)", C_ORANGE, "--"),
        ("P15A_08_PRKAR1A_Carney_Monomer_disp", "PRKAR1A_Carney", "Carney Mono (Disp)", C_PURPLE, ":"),
    ]
    for jid, sp, lbl, col, ls in kin_specs:
        y_ts = np.array(profs[jid]["species"][sp]["ts_f40"])
        kernel = np.ones(5) / 5.0
        y_sm = np.convolve(y_ts, kernel, mode="same")
        y_sm[:2], y_sm[-2:] = y_ts[:2], y_ts[-2:]
        ax.plot(steps_m, y_ts, color=col, lw=0.6, alpha=0.22)
        ax.plot(steps_m, y_sm, color=col, ls=ls, lw=1.9, label=lbl)
    ax.axhline(0.40, color=C_SLATE, ls=":", lw=1.0, label="Uniform (f_core40 = 0.40)")
    ax.set_xlim(0, 3.05)
    ax.set_ylim(0.28, 0.84)
    ax.set_xlabel("Simulation progress (millions of CG steps)")
    ax.set_ylabel("Central 40% mass fraction (f_core40)")
    ax.set_title("Bidirectional Equilibration Kinetics")
    ax.legend(loc="upper right", frameon=True, facecolor="white", fontsize=7.0, ncol=2)

    save_fig(fig, "Fig1_PRKAR1A_FLC_Carney_Condensate_Dissolution_and_DualPole_cAMP")


def build_fig2(cg_cache: dict, df_cg: pd.DataFrame) -> None:
    fig = plt.figure(figsize=(14.0, 10.0), facecolor="white")
    gs = GridSpec(2, 2, figure=fig, wspace=0.34, hspace=0.40)
    fig.suptitle(
        "Sim_P15: Monotonic Human Ancestry & SBMA AR NTD PolyQ c_sat Ladder (19Q → 24Q → 46Q), Aro2A Kill-Switch & MED1",
        fontsize=12.2, fontweight="bold", y=0.985, color="#0F172A",
    )

    profs = cg_cache["profiles"]
    cg_idx = df_cg.set_index("job_id")
    polyq = cg_cache["polyq_trend"]

    # Panel A
    ax = fig.add_subplot(gs[0, 0])
    panel_label(ax, "A")
    ax.axvspan(38.64, 53.36, color="#FEF3C7", alpha=0.45, label="Core zone (42–58% z)")
    ax.axvspan(0, 16.56, color="#F1F5F9", alpha=0.65)
    ax.axvspan(75.44, 92.0, color="#F1F5F9", alpha=0.65, label="Dilute flanks (c_sat)")

    ar_specs = [
        ("P15A_09_AR_NTD_19Q_AFR_slab", "AR_NTD_19Q", "19Q AFR (c_dil=32.2, Kp=1.66)", C_BLUE, "-"),
        ("P15A_11_AR_NTD_24Q_EAS_slab", "AR_NTD_24Q", "24Q EAS (c_dil=30.0, Kp=2.27)", C_AMBER, "-"),
        ("P15A_13_AR_NTD_46Q_SBMA_slab", "AR_NTD_46Q", "46Q SBMA (c_dil=27.1, Kp=2.52)", C_RED, "-"),
        ("P15A_17_KillSwitch_AR_46Q_Aro2A_slab", "AR_NTD_46Q_Aro2A", "46Q Aro2A Kill-Switch (c_dil=37.0)", C_SLATE, "--"),
    ]
    for jid, sp, lbl, col, ls in ar_specs:
        z = np.array(profs[jid]["z_nm"])
        m = np.array(profs[jid]["species"][sp]["mean"])
        s = np.array(profs[jid]["species"][sp]["sem"])
        ax.plot(z, m, color=col, ls=ls, lw=2.1, label=lbl)
        ax.fill_between(z, np.maximum(0, m - s), m + s, color=col, alpha=0.14)
    ax.set_xlim(0, 92)
    ax.set_ylim(0, 94)
    ax.set_xlabel("Box z-coordinate (nm)")
    ax.set_ylabel("Equilibrated density (mg/mL)")
    ax.set_title("AR NTD PolyQ & Aro2A Slab Profiles")
    ax.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.94, fontsize=7.2)

    # Panel B
    ax = fig.add_subplot(gs[0, 1])
    panel_label(ax, "B")
    q_x = np.array([19, 24, 46])
    cd_sl = np.array([float(cg_idx.loc[j, "c_dil_raw_focal_mg_mL"]) for j in ["P15A_09_AR_NTD_19Q_AFR_slab", "P15A_11_AR_NTD_24Q_EAS_slab", "P15A_13_AR_NTD_46Q_SBMA_slab"]])
    cd_sl_se = np.array([float(cg_idx.loc[j, "c_dil_raw_focal_SEM"]) for j in ["P15A_09_AR_NTD_19Q_AFR_slab", "P15A_11_AR_NTD_24Q_EAS_slab", "P15A_13_AR_NTD_46Q_SBMA_slab"]])
    cd_dp = np.array([float(cg_idx.loc[j, "c_dil_raw_focal_mg_mL"]) for j in ["P15A_10_AR_NTD_19Q_AFR_disp", "P15A_12_AR_NTD_24Q_EAS_disp", "P15A_14_AR_NTD_46Q_SBMA_disp"]])
    cd_dp_se = np.array([float(cg_idx.loc[j, "c_dil_raw_focal_SEM"]) for j in ["P15A_10_AR_NTD_19Q_AFR_disp", "P15A_12_AR_NTD_24Q_EAS_disp", "P15A_14_AR_NTD_46Q_SBMA_disp"]])

    ax.errorbar(q_x, cd_sl, yerr=cd_sl_se, fmt="o-", color=C_RED, lw=2.2, ms=7.2, capsize=4, label="Slab init (c_dil ± SEM)")
    ax.errorbar(q_x, cd_dp, yerr=cd_dp_se, fmt="s--", color=C_ORANGE, lw=2.0, ms=6.8, capsize=4, label="Dispersed init (c_dil ± SEM)")

    q_line = np.linspace(16, 49, 100)
    y_line = polyq["c_dil_intercept_mg_mL"] + polyq["c_dil_slope_mg_mL_per_Q"] * q_line
    ax.plot(q_line, y_line, color="#0F172A", ls=":", lw=1.6, label=f"Fit: {polyq['c_dil_slope_mg_mL_per_Q']:.3f} mg/mL/Q (p={polyq['c_dil_linreg_p']:.3f})")

    aro_sl = float(cg_idx.loc["P15A_17_KillSwitch_AR_46Q_Aro2A_slab", "c_dil_raw_focal_mg_mL"])
    aro_sl_se = float(cg_idx.loc["P15A_17_KillSwitch_AR_46Q_Aro2A_slab", "c_dil_raw_focal_SEM"])
    aro_dp = float(cg_idx.loc["P15A_18_KillSwitch_AR_46Q_Aro2A_disp", "c_dil_raw_focal_mg_mL"])
    aro_dp_se = float(cg_idx.loc["P15A_18_KillSwitch_AR_46Q_Aro2A_disp", "c_dil_raw_focal_SEM"])
    ax.errorbar([54.3], [aro_sl], yerr=[aro_sl_se], fmt="D", color=C_SLATE, ms=8.0, capsize=4, markeredgecolor="#0F172A", label="46Q Aro2A (Slab)")
    ax.errorbar([56.2], [aro_dp], yerr=[aro_dp_se], fmt="^", color="#64748B", ms=7.8, capsize=4, markeredgecolor="#0F172A", label="46Q Aro2A (Disp)")

    ax.annotate(
        "Aro2A Kill-Switch\n+9.9 mg/mL (slab, p=0.028)\nPooled p=0.0032 (g=−1.49)",
        xy=(53.8, aro_sl + 0.1), xytext=(33.0, 39.2),
        arrowprops=dict(arrowstyle="->", color=C_SLATE, lw=1.3),
        fontsize=7.3, fontweight="bold", color="#0F172A",
        bbox=dict(boxstyle="round,pad=0.28", fc="#F8FAFC", ec=C_SLATE, lw=0.8),
    )
    ax.text(19, 37.3, "19Q\nAFR", ha="center", va="bottom", fontsize=7.5, fontweight="bold", color=C_BLUE)
    ax.text(24, 36.2, "24Q\nEAS", ha="center", va="bottom", fontsize=7.5, fontweight="bold", color=C_AMBER)
    ax.text(46, 23.8, "46Q\nSBMA", ha="center", va="top", fontsize=7.5, fontweight="bold", color=C_RED)

    ax.set_xlim(15, 60)
    ax.set_xticks([19, 24, 46, 55.2])
    ax.set_xticklabels(["19Q\n(AFR)", "24Q\n(EAS)", "46Q\n(SBMA)", "46Q\nAro2A"])
    ax.set_ylim(21.2, 43.2)
    ax.set_xlabel("AR NTD PolyQ Genotype / Aromatic Variant")
    ax.set_ylabel("Dilute-phase c_dil_raw (mg/mL)")
    ax.set_title("Monotonic c_sat Drop (Spearman ρ = −0.40, p = 0.028)")
    ax.legend(loc="lower left", frameon=True, facecolor="white", fontsize=6.9, ncol=1)

    # Panel C
    ax = fig.add_subplot(gs[1, 0])
    panel_label(ax, "C")
    conds = [
        ("19Q\nAFR", "P15A_09_AR_NTD_19Q_AFR_slab", "P15A_10_AR_NTD_19Q_AFR_disp", C_BLUE),
        ("24Q\nEAS", "P15A_11_AR_NTD_24Q_EAS_slab", "P15A_12_AR_NTD_24Q_EAS_disp", C_AMBER),
        ("46Q\nSBMA", "P15A_13_AR_NTD_46Q_SBMA_slab", "P15A_14_AR_NTD_46Q_SBMA_disp", C_RED),
        ("46Q\nAro2A", "P15A_17_KillSwitch_AR_46Q_Aro2A_slab", "P15A_18_KillSwitch_AR_46Q_Aro2A_disp", C_SLATE),
    ]
    xc = np.arange(len(conds))
    w = 0.34
    for i, (lbl, jsl, jdp, col) in enumerate(conds):
        ks, ses = float(cg_idx.loc[jsl, "Kp_focal"]), float(cg_idx.loc[jsl, "Kp_focal_SEM"])
        kd, sed = float(cg_idx.loc[jdp, "Kp_focal"]), float(cg_idx.loc[jdp, "Kp_focal_SEM"])
        ax.bar(i - w / 2, ks, w, yerr=ses, capsize=3.5, color=col, edgecolor="#0F172A", lw=0.8)
        ax.bar(i + w / 2, kd, w, yerr=sed, capsize=3.5, color=col, edgecolor="#0F172A", lw=0.8, alpha=0.45, hatch="//")
        ax.text(i - w / 2, ks + ses + 0.06, f"{ks:.2f}", ha="center", va="bottom", fontsize=7.4, fontweight="bold", color="#0F172A")
        ax.text(i + w / 2, kd + sed + 0.06, f"{kd:.2f}", ha="center", va="bottom", fontsize=7.4, fontweight="bold", color="#334155")
    ax.axhline(1.0, color=C_SLATE, ls=":", lw=1.0)
    ax.plot([0, 0, 1, 1], [2.65, 2.76, 2.76, 2.65], color="#0F172A", lw=1.0)
    ax.text(0.5, 2.80, "p=0.0076\n(g=2.03)", ha="center", va="bottom", fontsize=7.2, fontweight="bold")
    ax.plot([2, 2, 3, 3], [3.32, 3.43, 3.43, 3.32], color=C_RED, lw=1.1)
    ax.text(2.5, 3.47, "Aro2A collapse\n(Kp 2.52→1.43)", ha="center", va="bottom", fontsize=7.3, fontweight="bold", color=C_RED)

    ax.set_xticks(xc)
    ax.set_xticklabels([c[0] for c in conds])
    ax.set_ylim(0, 4.05)
    ax.set_ylabel("Partition coefficient Kp")
    ax.set_title("Cooperative PolyQ + Aromatic Sticker Grammar")
    h_sl = mpatches.Patch(facecolor=C_SLATE, edgecolor="#0F172A", label="Slab init (solid)")
    h_dp = mpatches.Patch(facecolor=C_SLATE, edgecolor="#0F172A", alpha=0.45, hatch="//", label="Dispersed init (hatched)")
    ax.legend(handles=[h_sl, h_dp], loc="upper left", frameon=True, facecolor="white", fontsize=7.4)

    # Panel D
    ax = fig.add_subplot(gs[1, 1])
    panel_label(ax, "D")
    z = np.array(profs["P15A_15_AR_24Q_MED1_CoCond_slab"]["z_nm"])
    for jid, ls, tag in [("P15A_15_AR_24Q_MED1_CoCond_slab", "-", "Slab"), ("P15A_16_AR_24Q_MED1_CoCond_disp", "--", "Disp")]:
        ar_m = np.array(profs[jid]["species"]["AR_NTD_24Q"]["mean"])
        ar_s = np.array(profs[jid]["species"]["AR_NTD_24Q"]["sem"])
        med_m = np.array(profs[jid]["species"]["MED1_IDR"]["mean"])
        med_s = np.array(profs[jid]["species"]["MED1_IDR"]["sem"])
        ax.plot(z, ar_m, color=C_AMBER, ls=ls, lw=2.0, label=f"AR_24Q ({tag}; −9.5e)")
        ax.fill_between(z, np.maximum(0, ar_m - ar_s), ar_m + ar_s, color=C_AMBER, alpha=0.11)
        ax.plot(z, med_m, color=C_MAGENTA, ls=ls, lw=2.0, label=f"MED1_IDR ({tag}; +20.8e)")
        ax.fill_between(z, np.maximum(0, med_m - med_s), med_m + med_s, color=C_MAGENTA, alpha=0.11)
    ax.text(
        46.0, 57.5,
        "Positive AR–MED1 Co-Localization\nSlab: r = +0.257 (MED1 Kp = 1.10)\nDisp: r = +0.373 (MED1 Kp = 1.12)\nHysteresis |ΔΔG| = 0.013 kcal/mol",
        ha="center", va="top", fontsize=7.4, fontweight="bold", color="#0F172A",
        bbox=dict(boxstyle="round,pad=0.3", fc="#FDF2F8", ec=C_MAGENTA, lw=0.8),
    )
    ax.set_xlim(0, 92)
    ax.set_ylim(0, 61)
    ax.set_xlabel("Box z-coordinate (nm)")
    ax.set_ylabel("Equilibrated density (mg/mL)")
    ax.set_title("AR_24Q + MED1_IDR Co-Condensation")
    ax.legend(loc="lower center", frameon=True, facecolor="white", fontsize=7.2, ncol=2)

    save_fig(fig, "Fig2_AR_NTD_PolyQ_Ancestry_SBMA_Ladder_and_Aro2A_KillSwitch")


def build_fig3(md_cache: dict, df_reps: pd.DataFrame, df_stats: pd.DataFrame, df_s3: pd.DataFrame) -> None:
    fig = plt.figure(figsize=(14.0, 10.2), facecolor="white")
    gs = GridSpec(2, 2, figure=fig, wspace=0.32, hspace=0.40)
    fig.suptitle(
        "Sim_P15B: Explicit-Water MD of 4MX3 PRKAR1A WT vs. Carney Complex p.Arg335Cys (ARG-333-CYS, n = 3 × 15 ns)",
        fontsize=12.2, fontweight="bold", y=0.985, color="#0F172A",
    )

    wt_d = md_cache["4MX3_PRKAR1A_WT"]
    mut_d = md_cache["4MX3_PRKAR1A_R335C"]
    t_ns = np.array(wt_d["time_ns"])

    # Panel A
    ax = fig.add_subplot(gs[0, 0])
    panel_label(ax, "A")
    ax.axvspan(7.5, 15.0, color="#F8FAFC", alpha=0.95, label="Equilibrated (7.5–15 ns)")
    wt_mat = np.array([r["rmsd_ts"] for r in wt_d["reps"]])
    mut_mat = np.array([r["rmsd_ts"] for r in mut_d["reps"]])
    for i in range(3):
        ax.plot(t_ns, wt_mat[i], color=C_NAVY, lw=0.9, alpha=0.32)
        ax.plot(t_ns, mut_mat[i], color=C_RED, lw=0.9, alpha=0.32)
    wt_m, wt_se = wt_mat.mean(axis=0), wt_mat.std(axis=0, ddof=1) / math.sqrt(3)
    mut_m, mut_se = mut_mat.mean(axis=0), mut_mat.std(axis=0, ddof=1) / math.sqrt(3)
    ax.plot(t_ns, wt_m, color=C_NAVY, lw=2.3, label="4MX3 WT mean ± SEM (eq: 2.15 ± 0.09 Å)")
    ax.fill_between(t_ns, wt_m - wt_se, wt_m + wt_se, color=C_NAVY, alpha=0.16)
    ax.plot(t_ns, mut_m, color=C_RED, lw=2.3, label="Carney R335C mean ± SEM (eq: 2.28 ± 0.15 Å)")
    ax.fill_between(t_ns, mut_m - mut_se, mut_m + mut_se, color=C_RED, alpha=0.16)
    ax.set_xlim(0, 15.2)
    ax.set_ylim(0, 3.45)
    ax.set_xlabel("Simulation time (ns)")
    ax.set_ylabel("Unwrapped Cα RMSD (Å)")
    ax.set_title("4MX3 Backbone RMSD (n = 3 Replicates)")
    ax.legend(loc="lower right", frameon=True, facecolor="white", fontsize=7.3)

    # Panel B
    gs_b = gs[0, 1].subgridspec(2, 1, height_ratios=[2.25, 1.0], hspace=0.08)
    ax_b1 = fig.add_subplot(gs_b[0])
    ax_b2 = fig.add_subplot(gs_b[1], sharex=ax_b1)
    panel_label(ax_b1, "B", x=-0.14, y=1.14)

    res = df_s3["res_4MX3"].values
    wt_r, wt_r_se = df_s3["WT_RMSF_mean_A"].values, df_s3["WT_RMSF_SEM_A"].values
    mut_r, mut_r_se = df_s3["R335C_RMSF_mean_A"].values, df_s3["R335C_RMSF_SEM_A"].values
    drmsf = df_s3["dRMSF_R335C_minus_WT_A"].values

    for a in (ax_b1, ax_b2):
        a.axvspan(113, 233, color="#EFF6FF", alpha=0.55)
        a.axvspan(263, 376, color="#FEF2F2", alpha=0.55)
        a.axvspan(318, 348, color="#FEE2E2", alpha=0.85)
        a.axvline(333, color=C_RED, ls="--", lw=1.1)

    ax_b1.plot(res, wt_r, color=C_NAVY, lw=1.7, label="4MX3 WT (n=3)")
    ax_b1.fill_between(res, wt_r - wt_r_se, wt_r + wt_r_se, color=C_NAVY, alpha=0.18)
    ax_b1.plot(res, mut_r, color=C_RED, lw=1.7, label="Carney R335C (n=3)")
    ax_b1.fill_between(res, mut_r - mut_r_se, mut_r + mut_r_se, color=C_RED, alpha=0.18)
    ax_b1.text(160, 1.88, "CNB-A\n(stable: +8.5%)", ha="center", fontsize=7.2, fontweight="bold", color=C_NAVY)
    ax_b1.text(302, 2.70, "CNB-B (+20.8%)\np_rep=0.047", ha="center", va="top", fontsize=7.2, fontweight="bold", color=C_RED)
    ax_b1.annotate("R333C\n(+48%, p=0.023)", xy=(333, 1.05), xytext=(228, 2.02),
                   arrowprops=dict(arrowstyle="->", color=C_RED, lw=1.1), fontsize=7.1, fontweight="bold", color=C_RED,
                   bbox=dict(boxstyle="round,pad=0.2", fc="white", ec=C_RED, lw=0.7, alpha=0.92))
    ax_b1.set_ylim(0.25, 2.95)
    ax_b1.set_ylabel("RMSF (Å)")
    ax_b1.set_title("Per-Residue RMSF & CNB-B Destabilization")
    ax_b1.legend(loc="upper left", frameon=True, facecolor="white", fontsize=7.1)
    plt.setp(ax_b1.get_xticklabels(), visible=False)

    ax_b2.axhline(0, color="#0F172A", lw=0.8)
    ax_b2.fill_between(res, 0, drmsf, where=(drmsf >= 0), color=C_RED, alpha=0.65)
    ax_b2.fill_between(res, 0, drmsf, where=(drmsf < 0), color=C_BLUE, alpha=0.55)
    ax_b2.set_xlim(105, 376)
    ax_b2.set_ylim(-0.45, 0.85)
    ax_b2.set_xlabel("4MX3 residue index (UniProt = res + 2; R333 ≡ p.R335C)")
    ax_b2.set_ylabel("ΔRMSF (Å)")

    # Panel C
    ax = fig.add_subplot(gs[1, 0])
    panel_label(ax, "C")
    st_sub = df_stats[df_stats["system_comparison"] == "4MX3 PRKAR1A: R335C vs WT"].set_index("metric")
    r_wt = df_reps[df_reps["state"] == "4MX3_PRKAR1A_WT"]
    r_mut = df_reps[df_reps["state"] == "4MX3_PRKAR1A_R335C"]

    dom_list = [
        ("CNB-A\n(113–233)", "rmsf_CNB_A_113_233"),
        ("CNB-B\n(263–376)", "rmsf_CNB_B_263_376"),
        ("Region 1\n(250–376)", "rmsf_region1_A"),
        ("Region 2\n(R335 loop)", "rmsf_region2_A"),
        ("CNB-B\nLocal Fold", "rmsf_CNBB_local_all"),
        ("Site R333\n(p.R335C)", "rmsf_R333_site"),
    ]
    xd = np.arange(len(dom_list))
    w = 0.34
    for i, (lbl, col_m) in enumerate(dom_list):
        yw = r_wt[col_m].values
        ym = r_mut[col_m].values
        ax.bar(i - w / 2, yw.mean(), w, yerr=yw.std(ddof=1), capsize=3, color=C_NAVY, alpha=0.84, edgecolor="#0F172A", lw=0.75, label="WT (n=3)" if i == 0 else None)
        ax.bar(i + w / 2, ym.mean(), w, yerr=ym.std(ddof=1), capsize=3, color=C_RED, alpha=0.84, edgecolor="#0F172A", lw=0.75, label="R335C (n=3)" if i == 0 else None)
        ax.scatter(np.full(3, i - w / 2) + np.array([-0.05, 0, 0.05]), yw, color="white", edgecolor=C_NAVY, s=24, zorder=5, lw=1.2)
        ax.scatter(np.full(3, i + w / 2) + np.array([-0.05, 0, 0.05]), ym, color="white", edgecolor=C_RED, s=24, zorder=5, lw=1.2)
        pr = float(st_sub.loc[col_m, "p_rep_student"])
        pct = float(st_sub.loc[col_m, "pct_change"])
        gval = float(st_sub.loc[col_m, "hedges_g_rep"])
        star = "*" if pr < 0.05 else ("†" if pr < 0.06 else "ns")
        top_y = max(yw.max(), ym.max()) + 0.06
        ax.text(i, top_y, f"+{pct:.0f}% ({star})\np={pr:.3f}\ng={gval:.2f}", ha="center", va="bottom", fontsize=6.6, fontweight="bold", color=C_RED if pr < 0.06 else C_SLATE)

    ax.set_xticks(xd)
    ax.set_xticklabels([d[0] for d in dom_list], fontsize=7.6)
    ax.set_ylim(0, 1.62)
    ax.set_ylabel("Equilibrated Cα RMSF (Å; mean ± SD)")
    ax.set_title("Domain-Specific CNB-B Destabilization (n = 3)")
    ax.legend(loc="upper left", frameon=True, facecolor="white", fontsize=7.4)

    # Panel D: Cleanly separated replicate points + bottom-right Latch summary
    ax = fig.add_subplot(gs[1, 1])
    panel_label(ax, "D")
    wt_offsets = {"rep1": (0.008, -0.015, "left"), "rep2": (0.008, -0.012, "left"), "rep3": (-0.008, 0.014, "right")}
    mut_offsets = {"rep1": (0.010, -0.004, "left"), "rep2": (-0.010, 0.010, "right"), "rep3": (0.010, 0.008, "left")}
    for _, row in r_wt.iterrows():
        ax.scatter(row["rmsf_CNBB_local_all"], row["rmsf_region1_A"], s=110, color=C_NAVY, edgecolor="white", lw=1.3, zorder=5)
        rn = row["job_id"].split("_")[-1]
        dx, dy, ha = wt_offsets[rn]
        ax.text(row["rmsf_CNBB_local_all"] + dx, row["rmsf_region1_A"] + dy, f"WT {rn}", fontsize=7.5, fontweight="bold", color=C_NAVY, ha=ha)
    for _, row in r_mut.iterrows():
        ax.scatter(row["rmsf_CNBB_local_all"], row["rmsf_region1_A"], s=110, marker="D", color=C_RED, edgecolor="white", lw=1.3, zorder=5)
        rn = row["job_id"].split("_")[-1]
        dx, dy, ha = mut_offsets[rn]
        ax.text(row["rmsf_CNBB_local_all"] + dx, row["rmsf_region1_A"] + dy, f"R335C {rn}", fontsize=7.5, fontweight="bold", color=C_RED, ha=ha)

    wx, wy = r_wt["rmsf_CNBB_local_all"].mean(), r_wt["rmsf_region1_A"].mean()
    mx, my = r_mut["rmsf_CNBB_local_all"].mean(), r_mut["rmsf_region1_A"].mean()
    ax.annotate("", xy=(mx, my), xytext=(wx, wy), arrowprops=dict(arrowstyle="->", color="#0F172A", lw=2.0, ls="--"))
    ax.text(0.675, 1.075, "100% Replicate Separation\nCNB-B local: +27.6%\np_rep = 0.0108, g = +2.94", fontsize=7.6, fontweight="bold", color="#0F172A", ha="center",
            bbox=dict(boxstyle="round,pad=0.3", fc="#FEF2F2", ec=C_RED, lw=0.85))

    ax.text(
        0.975, 0.795,
        f"CNB-B Latches (7.5–15 ns):\n"
        f"• Latch 1 (E324–R/C333): {r_wt['latch1_mean_A'].mean():.2f} vs {r_mut['latch1_mean_A'].mean():.2f} Å (ns)\n"
        f"• Latch 2 (W260–R/C333): {r_wt['latch2_mean_A'].mean():.2f} → {r_mut['latch2_mean_A'].mean():.2f} Å (p_blk=0.025)",
        fontsize=7.0, va="bottom", ha="right", color="#0F172A",
        bbox=dict(boxstyle="round,pad=0.28", fc="#F8FAFC", ec=C_SLATE, lw=0.75),
    )

    ax.set_xlim(0.56, 0.99)
    ax.set_ylim(0.78, 1.16)
    ax.set_xlabel("CNB-B Local-Aligned RMSF (Å)")
    ax.set_ylabel("Region 1 (CNB-B + Hinge) RMSF (Å)")
    ax.set_title("Zero-Overlap Replicate Separation")

    save_fig(fig, "Fig3_4MX3_PRKAR1A_Carney_R335C_ExplicitWater_MD_n3")


def build_fig4(md_cache: dict, df_reps: pd.DataFrame, df_stats: pd.DataFrame, df_s4: pd.DataFrame, df_s4b: pd.DataFrame) -> None:
    fig = plt.figure(figsize=(14.0, 10.2), facecolor="white")
    gs = GridSpec(2, 2, figure=fig, wspace=0.32, hspace=0.40)
    fig.suptitle(
        "Sim_P15B: 4WB7 DNAJB1-PRKACA FLC Oncofusion — 2.6× J-Domain Hyper-Mobility Over an Intact Catalytic Core (n = 3 × 15 ns)",
        fontsize=12.0, fontweight="bold", y=0.985, color="#0F172A",
    )

    wt_d = md_cache["4WB5_PKACa_WT"]
    flc_d = md_cache["4WB7_DNAJB1_PRKACA_FLC"]
    t_ns = np.array(wt_d["time_ns"])

    # Panel A
    ax = fig.add_subplot(gs[0, 0])
    panel_label(ax, "A")
    ax.axvspan(7.5, 15.0, color="#F8FAFC", alpha=0.95)
    wt_m = np.array([r["rmsd_ts"] for r in wt_d["reps"]])
    flc_m = np.array([r["rmsd_ts"] for r in flc_d["reps"]])
    flc_core_m = np.array([r["rmsd_core_ts"] for r in flc_d["reps"]])

    for i in range(3):
        ax.plot(t_ns, wt_m[i], color=C_NAVY, lw=0.8, alpha=0.30)
        ax.plot(t_ns, flc_m[i], color=C_RED, lw=0.8, alpha=0.30)
    ax.plot(t_ns, flc_m.mean(axis=0), color=C_RED, lw=2.3, label="4WB7 FLC full-chain (eq: 2.14 ± 0.46 Å, +39%)")
    ax.fill_between(t_ns, flc_m.mean(0) - flc_m.std(0, ddof=1) / math.sqrt(3), flc_m.mean(0) + flc_m.std(0, ddof=1) / math.sqrt(3), color=C_RED, alpha=0.14)
    ax.plot(t_ns, flc_core_m.mean(axis=0), color=C_AMBER, ls="--", lw=2.1, label="4WB7 FLC kinase core only (eq: 1.68 ± 0.40 Å)")
    ax.plot(t_ns, wt_m.mean(axis=0), color=C_NAVY, lw=2.3, label="4WB5 PKA-Cα WT (eq: 1.54 ± 0.12 Å)")
    ax.fill_between(t_ns, wt_m.mean(0) - wt_m.std(0, ddof=1) / math.sqrt(3), wt_m.mean(0) + wt_m.std(0, ddof=1) / math.sqrt(3), color=C_NAVY, alpha=0.15)
    ax.set_xlim(0, 15.2)
    ax.set_ylim(0, 3.6)
    ax.set_xlabel("Simulation time (ns)")
    ax.set_ylabel("Unwrapped Cα RMSD (Å)")
    ax.set_title("Global RMSD Rise Is Driven by the J-Domain")
    ax.legend(loc="lower right", frameon=True, facecolor="white", fontsize=7.2)

    # Panel B
    ax = fig.add_subplot(gs[0, 1])
    panel_label(ax, "B")
    ax.axvspan(1, 69, color="#FEE2E2", alpha=0.70, label="DNAJB1 J-domain (1–69)")
    ax.axvspan(240, 265, color="#DCFCE7", alpha=0.65, label="Activation loop (240–265)")
    ax.axvline(69.5, color=C_RED, ls="--", lw=1.2)

    r7 = df_s4b["res_4WB7"].values
    flc_ca_m = df_s4b["FLC_RMSF_coreal_mean_A"].values
    flc_ca_se = df_s4b["FLC_RMSF_coreal_SEM_A"].values
    r7_sh = df_s4["res_4WB7_FLC"].values
    wt_ca_m = df_s4["WT_RMSF_coreal_mean_A"].values
    wt_ca_se = df_s4["WT_RMSF_coreal_SEM_A"].values

    ax.plot(r7, flc_ca_m, color=C_RED, lw=1.8, label="4WB7 FLC (kinase-core aligned)")
    ax.fill_between(r7, np.maximum(0, flc_ca_m - flc_ca_se), flc_ca_m + flc_ca_se, color=C_RED, alpha=0.16)
    ax.plot(r7_sh, wt_ca_m, color=C_NAVY, lw=1.8, label="4WB5 WT (shared core 15–350)")
    ax.fill_between(r7_sh, np.maximum(0, wt_ca_m - wt_ca_se), wt_ca_m + wt_ca_se, color=C_NAVY, alpha=0.18)

    ax.annotate("Hyper-mobile J-domain\n(Region 1 = 1.65 Å full-al;\n2.59× WT, p = 7.0×10⁻⁵)", xy=(38, 3.15), xytext=(88, 2.75),
                arrowprops=dict(arrowstyle="->", color=C_RED, lw=1.3), fontsize=7.3, fontweight="bold", color=C_RED,
                bbox=dict(boxstyle="round,pad=0.25", fc="#FEF2F2", ec=C_RED, lw=0.8))
    ax.text(280, 2.05, "Preserved catalytic core\n(+0.44%, p_rep = 0.96)", ha="center", fontsize=7.4, fontweight="bold", color=C_GREEN,
            bbox=dict(boxstyle="round,pad=0.25", fc="#F0FDF4", ec=C_GREEN, lw=0.8))
    ax.set_xlim(1, 406)
    ax.set_ylim(0, 5.45)
    ax.set_xlabel("4WB7 residue index (70–405 ≡ 4WB5 WT 15–350)")
    ax.set_ylabel("Core-aligned Cα RMSF (Å)")
    ax.set_title("J-Domain Steric Propeller Over Intact Kinase Core")
    ax.legend(loc="upper right", frameon=True, facecolor="white", fontsize=7.1)

    # Panel C
    ax = fig.add_subplot(gs[1, 0])
    panel_label(ax, "C")
    st_f = df_stats[df_stats["system_comparison"] == "4WB7 FLC vs 4WB5 PKA-Ca WT"].set_index("metric")
    r_wt = df_reps[df_reps["state"] == "4WB5_PKACa_WT"]
    r_flc = df_reps[df_reps["state"] == "4WB7_DNAJB1_PRKACA_FLC"]

    m_list = [
        ("Region 1\n(N-lobe/J-dom)", "rmsf_region1_A"),
        ("Shared\nCore", "rmsf_kinase_core_all_coreal"),
        ("Gly-Rich\nP-Loop", "rmsf_GlyLoop_48_57_coreal"),
        ("αC-Helix\n(84–98)", "rmsf_alphaC_84_98_coreal"),
        ("HRD Cat.\nLoop", "rmsf_HRD_cat_164_172_coreal"),
        ("Activation\nLoop", "rmsf_ActLoop_185_210_coreal"),
    ]
    xm = np.arange(len(m_list))
    w = 0.34
    for i, (lbl, col_m) in enumerate(m_list):
        yw = r_wt[col_m].values
        yf = r_flc[col_m].values
        ax.bar(i - w / 2, yw.mean(), w, yerr=yw.std(ddof=1), capsize=3, color=C_NAVY, alpha=0.85, edgecolor="#0F172A", lw=0.75, label="4WB5 WT (n=3)" if i == 0 else None)
        ax.bar(i + w / 2, yf.mean(), w, yerr=yf.std(ddof=1), capsize=3, color=C_RED, alpha=0.85, edgecolor="#0F172A", lw=0.75, label="4WB7 FLC (n=3)" if i == 0 else None)
        ax.scatter(np.full(3, i - w / 2) + np.array([-0.05, 0, 0.05]), yw, color="white", edgecolor=C_NAVY, s=24, zorder=5, lw=1.2)
        ax.scatter(np.full(3, i + w / 2) + np.array([-0.05, 0, 0.05]), yf, color="white", edgecolor=C_RED, s=24, zorder=5, lw=1.2)
        pr = float(st_f.loc[col_m, "p_rep_student"])
        pct = float(st_f.loc[col_m, "pct_change"])
        top_y = max(yw.max(), yf.max()) + 0.06
        tag = "2.59×***\np=7.0e−5" if i == 0 else f"{pct:+.1f}%\np={pr:.2f} (ns)"
        ax.text(i, top_y, tag, ha="center", va="bottom", fontsize=6.7, fontweight="bold", color=C_RED if pr < 0.01 else C_SLATE)

    ax.set_xticks(xm)
    ax.set_xticklabels([m[0] for m in m_list], fontsize=7.5)
    ax.set_ylim(0, 2.25)
    ax.set_ylabel("Equilibrated Cα RMSF (Å; mean ± SD)")
    ax.set_title("2.59× J-Domain Spike vs. Null Core Drift (n = 3)")
    ax.legend(loc="upper right", frameon=True, facecolor="white", fontsize=7.4)

    # Panel D
    ax = fig.add_subplot(gs[1, 1])
    panel_label(ax, "D")
    geo_items = [
        ("Radius of\nGyration Rg", "rg_eq_A"),
        ("Latch 1\n(K72–E91)", "latch1_mean_A"),
        ("Latch 2\n(D166–pT197)", "latch2_mean_A"),
    ]
    xg = np.arange(len(geo_items))
    for i, (lbl, col_m) in enumerate(geo_items):
        yw = r_wt[col_m].values
        yf = r_flc[col_m].values
        ax.bar(i - 0.18, yw.mean(), 0.34, yerr=yw.std(ddof=1), capsize=3.5, color=C_NAVY, alpha=0.85, edgecolor="#0F172A", lw=0.8, label="4WB5 WT" if i == 0 else None)
        ax.bar(i + 0.18, yf.mean(), 0.34, yerr=yf.std(ddof=1), capsize=3.5, color=C_RED, alpha=0.85, edgecolor="#0F172A", lw=0.8, label="4WB7 FLC" if i == 0 else None)
        ax.scatter(np.full(3, i - 0.18) + np.array([-0.04, 0, 0.04]), yw, color="white", edgecolor=C_NAVY, s=26, zorder=5, lw=1.2)
        ax.scatter(np.full(3, i + 0.18) + np.array([-0.04, 0, 0.04]), yf, color="white", edgecolor=C_RED, s=26, zorder=5, lw=1.2)
        pr = float(st_f.loc[col_m, "p_rep_student"])
        pct = float(st_f.loc[col_m, "pct_change"])
        top_y = max(yw.max(), yf.max()) + 0.65
        txt = f"+{pct:.1f}%***\n(p=1.0e−6, g=30.3)" if i == 0 else f"{pct:+.1f}% (ns)\n(p={pr:.2f})"
        ax.text(i, top_y, txt, ha="center", va="bottom", fontsize=7.4, fontweight="bold", color=C_RED if pr < 0.01 else C_GREEN)

    # Box positioned cleanly in open upper-right region (y = 20..30) completely above Latch 1 & 2!
    ax.text(
        1.52, 26.8,
        "Drug-Discovery Implication:\n• Active-site latches (K72–E91, D166–pT197)\n  are conserved → ATP-pocket drugs lack\n  FLC selectivity over WT PKA-Cα.\n• +3.26 Å Rg & 2.59× J-dom break RIα LLPS\n  → target J-domain / RIα interface.",
        fontsize=7.2, va="top", ha="center", color="#0F172A",
        bbox=dict(boxstyle="round,pad=0.32", fc="#FFFBEB", ec=C_AMBER, lw=0.9),
    )
    ax.set_xticks(xg)
    ax.set_xticklabels([g[0] for g in geo_items], fontsize=8.3)
    ax.set_ylim(0, 32.5)
    ax.set_ylabel("Distance / Radius of Gyration (Å)")
    ax.set_title("Conserved Catalytic Latches & +16.3% Rg Jump")
    ax.legend(loc="upper right", frameon=True, facecolor="white", fontsize=7.4)

    save_fig(fig, "Fig4_4WB5_WT_vs_4WB7_DNAJB1_PRKACA_FLC_ExplicitWater_MD_n3")


def build_fig5(cg_cache: dict, df_p15c: pd.DataFrame) -> None:
    fig = plt.figure(figsize=(14.2, 10.0), facecolor="white")
    gs = GridSpec(2, 2, figure=fig, wspace=0.40, hspace=0.42)
    fig.suptitle(
        "Sim_P15C: Hormone (AR/MED1) & cAMP (PRKAR1A RIα) Condensate Pharmacology — Partitioning vs. Co-Condensate Remodeling",
        fontsize=12.0, fontweight="bold", y=0.985, color="#0F172A",
    )

    profs = cg_cache["profiles"]
    z = np.array(profs["P15C_01_DrugPart_Enzalutamide_in_AR_MED1"]["z_nm"])

    # Panel A: AR/MED1 drug density profiles (3-bin smooth for crisp readability + faint raw SEM)
    ax = fig.add_subplot(gs[0, 0])
    panel_label(ax, "A")
    ax.axvspan(38.64, 53.36, color="#FEF3C7", alpha=0.45, label="AR_24Q core zone")
    ax2 = ax.twinx()
    ar_ref = np.array(profs["P15C_01_DrugPart_Enzalutamide_in_AR_MED1"]["species"]["AR_NTD_24Q"]["mean"])
    ax2.fill_between(z, 0, ar_ref, color="#FDE68A", alpha=0.25)
    ax2.set_ylabel("AR_24Q scaffold (mg/mL)", color=C_AMBER, fontsize=8.4)
    ax2.tick_params(axis="y", colors=C_AMBER)
    ax2.set_ylim(0, 56)
    ax2.spines["right"].set_visible(True)
    ax2.spines["top"].set_visible(False)

    ar_drugs = [
        ("P15C_01_DrugPart_Enzalutamide_in_AR_MED1", "Enzalutamide_Q0", "Enzalutamide (Q=0, Kp=0.88, depleted)", C_RED, "-"),
        ("P15C_02_DrugPart_EPI001_in_AR_MED1", "EPI001_Q0", "EPI-001 (Q=0, Kp=1.00)", C_TEAL, "-"),
        ("P15C_03_DrugPart_Tamoxifen_Cat1_in_AR_MED1", "Tamoxifen_Cat1", "Tamoxifen (Q=+1, Kp=1.01)", C_MAGENTA, "--"),
    ]
    for jid, sp, lbl, col, ls in ar_drugs:
        m = np.array(profs[jid]["species"][sp]["mean"])
        s = np.array(profs[jid]["species"][sp]["sem"])
        ms = smooth_3(m)
        ax.plot(z, ms, color=col, ls=ls, lw=2.2, label=lbl)
        ax.fill_between(z, np.maximum(0, ms - s), ms + s, color=col, alpha=0.13)
    ax.set_xlim(0, 92)
    ax.set_ylim(0.55, 2.35)
    ax.set_xlabel("Box z-coordinate (nm)")
    ax.set_ylabel("Drug density (mg/mL)")
    ax.set_title("AR_24Q + MED1_IDR Drug Spatial Profiles")
    ax.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.94, fontsize=7.2)

    # Panel B: PRKAR1A drug density profiles
    ax = fig.add_subplot(gs[0, 1])
    panel_label(ax, "B")
    ax.axvspan(38.64, 53.36, color="#E0F2FE", alpha=0.50, label="PRKAR1A RIα core")
    ax2b = ax.twinx()
    ria_ref = np.array(profs["P15C_06_DrugPart_H89_Cat1_in_PRKAR1A"]["species"]["PRKAR1A_RIa"]["mean"])
    ax2b.fill_between(z, 0, ria_ref, color="#BAE6FD", alpha=0.30)
    ax2b.set_ylabel("PRKAR1A RIα scaffold (mg/mL)", color=C_NAVY, fontsize=8.4)
    ax2b.tick_params(axis="y", colors=C_NAVY)
    ax2b.set_ylim(0, 88)
    ax2b.spines["right"].set_visible(True)
    ax2b.spines["top"].set_visible(False)

    pka_drugs = [
        ("P15C_06_DrugPart_H89_Cat1_in_PRKAR1A", "H89_Cat1", "H-89 (Q=+1, Kp=1.19, enriched)", C_GREEN, "-"),
        ("P15C_05_DrugPart_Zatolmilast_Anion_in_PRKAR1A", "Zatolmilast_Anion", "Zatolmilast (Q=−1, Kp=1.07)", C_BLUE, "-"),
        ("P15C_04_DrugPart_RpcAMPS_Anion_in_PRKAR1A", "RpcAMPS_Anion", "Rp-cAMPS (Q=−1, Kp=0.95, excluded)", C_PURPLE, "--"),
    ]
    for jid, sp, lbl, col, ls in pka_drugs:
        m = np.array(profs[jid]["species"][sp]["mean"])
        s = np.array(profs[jid]["species"][sp]["sem"])
        ms = smooth_3(m)
        ax.plot(z, ms, color=col, ls=ls, lw=2.2, label=lbl)
        ax.fill_between(z, np.maximum(0, ms - s), ms + s, color=col, alpha=0.13)
    ax.set_xlim(0, 92)
    ax.set_ylim(0.55, 2.35)
    ax.set_xlabel("Box z-coordinate (nm)")
    ax.set_ylabel("Drug density (mg/mL)")
    ax.set_title("PRKAR1A RIα (−14.8e/Dimer) Drug Profiles")
    ax.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.94, fontsize=7.2)

    # Panel C
    ax = fig.add_subplot(gs[1, 0])
    panel_label(ax, "C")
    order_c = [
        ("Enzalutamide\n(Q=0)\nAR+MED1", "Enzalutamide_Q0", C_RED),
        ("EPI-001\n(Q=0)\nAR+MED1", "EPI001_Q0", C_TEAL),
        ("Tamoxifen\n(Q=+1)\nAR+MED1", "Tamoxifen_Cat1", C_MAGENTA),
        ("Rp-cAMPS\n(Q=−1)\nPRKAR1A", "RpcAMPS_Anion", C_PURPLE),
        ("Zatolmilast\n(Q=−1)\nPRKAR1A", "Zatolmilast_Anion", C_BLUE),
        ("H-89\n(Q=+1)\nPRKAR1A", "H89_Cat1", C_GREEN),
    ]
    p15c_idx = df_p15c.set_index("focal_species")
    xc = np.arange(len(order_c))
    w = 0.34
    for i, (lbl, sp, col) in enumerate(order_c):
        kb, seb = float(p15c_idx.loc[sp, "Kp_focal"]), float(p15c_idx.loc[sp, "Kp_focal_SEM"])
        ks, ses = float(p15c_idx.loc[sp, "Kp_focal_scaf"]), float(p15c_idx.loc[sp, "Kp_focal_scaf_SEM"])
        ax.bar(i - w / 2, kb, w, yerr=seb, capsize=3, color=col, edgecolor="#0F172A", lw=0.75)
        ax.bar(i + w / 2, ks, w, yerr=ses, capsize=3, color=col, edgecolor="#0F172A", lw=0.75, alpha=0.45, hatch="//")
        ax.text(i - w / 2, kb + seb + 0.035, f"{kb:.2f}", ha="center", va="bottom", fontsize=7.0, fontweight="bold")
        ax.text(i + w / 2, ks + ses + 0.035, f"{ks:.2f}", ha="center", va="bottom", fontsize=6.8, color="#334155")
    ax.axhline(1.0, color="#0F172A", ls="--", lw=1.0)
    ax.axvline(2.5, color=C_SLATE, ls=":", lw=1.1)
    ax.text(1.0, 1.48, "AR_24Q + MED1 Host", ha="center", fontsize=7.8, fontweight="bold", color=C_ORANGE)
    ax.text(4.0, 1.48, "PRKAR1A RIα Host (−14.8e)", ha="center", fontsize=7.8, fontweight="bold", color=C_NAVY)
    ax.set_xticks(xc)
    ax.set_xticklabels([o[0] for o in order_c], fontsize=7.3)
    ax.set_ylim(0, 1.60)
    ax.set_ylabel("Drug partition coefficient Kp")
    ax.set_title("Box vs. Scaffold-Masked Drug Kp")
    h1 = mpatches.Patch(facecolor=C_SLATE, edgecolor="#0F172A", label="Box Kp (solid)")
    h2 = mpatches.Patch(facecolor=C_SLATE, edgecolor="#0F172A", alpha=0.45, hatch="//", label="Scaffold-masked Kp (hatched)")
    ax.legend(handles=[h1, h2], loc="lower left", frameon=True, facecolor="white", fontsize=7.2)

    # Panel D
    ax = fig.add_subplot(gs[1, 1])
    panel_label(ax, "D")
    ax.axhline(0, color=C_SLATE, ls=":", lw=0.9)
    ax.axvline(0, color=C_SLATE, ls=":", lw=0.9)

    offsets = {
        "Enzalutamide_Q0": (-0.01, 0.06, "left"),
        "EPI001_Q0": (0.03, -0.01, "left"),
        "Tamoxifen_Cat1": (0.03, 0.02, "left"),
        "RpcAMPS_Anion": (0.03, 0.01, "left"),
        "Zatolmilast_Anion": (-0.03, -0.08, "right"),
        "H89_Cat1": (-0.03, 0.05, "right"),
    }
    for lbl, sp, col in order_c:
        rx = float(p15c_idx.loc[sp, "r_focal_scaffold"])
        ry = float(p15c_idx.loc[sp, "r_coloc_runner_sp0_sp1"])
        kp = float(p15c_idx.loc[sp, "Kp_focal"])
        ax.scatter(rx, ry, s=155 * kp, color=col, edgecolor="#0F172A", lw=1.2, zorder=5)
        dx, dy, ha = offsets[sp]
        short = lbl.split("\n")[0]
        ax.text(rx + dx, ry + dy, f"{short}\n(Kp={kp:.2f}, r_ds={rx:+.2f})", fontsize=7.2, fontweight="bold", color=col, ha=ha)

    ax.set_xlim(-0.44, 0.48)
    ax.set_ylim(-0.34, 0.88)
    ax.set_xlabel("Direct Drug–Scaffold Correlation  r(Drug, Scaffold)")
    ax.set_ylabel("Host–Partner Co-Localization  r(sp0, sp1)")
    ax.set_title("Drug Partitioning vs. Co-Condensate Remodeling")
    ax.text(
        0.02, -0.31,
        "Audit note: Runner r_coloc = r(sp0, sp1) — EPI-001 (+0.72) & Zatolmilast (+0.69)\nboost host–partner co-localization; H-89 (+0.30) & Zatolmilast (+0.25) co-localize with RIα.",
        fontsize=6.7, ha="center", va="bottom", color="#334155",
        bbox=dict(boxstyle="round,pad=0.22", fc="#F8FAFC", ec=C_SLATE, lw=0.7),
    )

    save_fig(fig, "Fig5_P15C_Hormone_and_cAMP_Condensate_Pharmacology")


def build_fig6(df_cross: pd.DataFrame, df_conv: pd.DataFrame, df_clin: pd.DataFrame) -> None:
    fig = plt.figure(figsize=(14.4, 10.4), facecolor="white")
    gs = GridSpec(2, 2, figure=fig, wspace=0.42, hspace=0.40)
    fig.suptitle(
        "Sim_P15 Synthesis: 5-Campaign Cross-Atlas Drug-Charge Grammar, Clinical Genetics Blindspots & Convergence",
        fontsize=12.2, fontweight="bold", y=0.985, color="#0F172A",
    )

    # Panel A: 5-campaign 30-drug Donnan map
    ax = fig.add_subplot(gs[0, 0])
    panel_label(ax, "A")
    ax.axhline(0, color="#0F172A", ls="--", lw=1.0)
    atlas_styles = {
        "Sim_P10_v2: NLRP3 Inflammasome": (C_RED, "o", "P10_v2: NLRP3 (+)"),
        "Sim_P12: cGAS + dsDNA": (C_BLUE, "s", "P12: cGAS-dsDNA (−)"),
        "Sim_P13: Tau-K18 + RNA": (C_AMBER, "^", "P13: Tau+RNA"),
        "Sim_P13: TDP-43 LCD": (C_SLATE, "v", "P13: TDP-43"),
        "Sim_P14: NPM1c+ + KMT2A AML C-Body": (C_PURPLE, "D", "P14: NPM1c+ (−)"),
        "Sim_P15: AR 24Q + MED1_IDR": (C_ORANGE, "P", "P15: AR 24Q+MED1"),
        "Sim_P15: PRKAR1A RIa + PKA-Ca": (C_TEAL, "*", "P15: PRKAR1A (−)"),
    }
    rng_jit = np.random.default_rng(42)
    placed_xy: dict[str, tuple[float, float]] = {}
    for atlas_name, (col, mk, lbl) in atlas_styles.items():
        sub = df_cross[df_cross["atlas"] == atlas_name]
        if sub.empty:
            continue
        q_plot = np.clip(sub["drug_charge_Q"].values.astype(float), -2.3, 2.3) + rng_jit.uniform(-0.10, 0.10, len(sub))
        dg_plot = sub["dG_kcal_mol"].values.astype(float)
        sz = 140 if "P15" in atlas_name else 62
        ax.scatter(q_plot, dg_plot, c=col, marker=mk, s=sz, edgecolor="#0F172A", lw=0.8, alpha=0.92, label=lbl, zorder=5 if "P15" in atlas_name else 3)
        for qv, dv, dn in zip(q_plot, dg_plot, sub["drug"].values):
            placed_xy[f"{atlas_name}|{dn}"] = (float(qv), float(dv))

    # Crisp arrowed callouts with zero text collisions
    callouts = [
        ("Sim_P15: PRKAR1A RIa + PKA-Ca|H89_Cat1", "H-89 (+1)\nPRKAR1A", (1.55, -0.34), C_TEAL),
        ("Sim_P15: PRKAR1A RIa + PKA-Ca|Zatolmilast_Anion", "Zatolmilast (−1)\nPRKAR1A", (-1.55, -0.27), C_TEAL),
        ("Sim_P15: AR 24Q + MED1_IDR|Enzalutamide_Q0", "Enzalutamide (0)\nAR/MED1", (0.55, 0.17), C_ORANGE),
        ("Sim_P12: cGAS + dsDNA|HCQ_Cation", "HCQ (+1)\ncGAS", (1.62, -0.50), C_BLUE),
        ("Sim_P10_v2: NLRP3 Inflammasome|Cromolyn_Dianion", "Cromolyn (−2)\nNLRP3 (+)", (-1.75, -0.49), C_RED),
    ]
    for key, txt, xy_t, col in callouts:
        if key in placed_xy:
            ax.annotate(txt, xy=placed_xy[key], xytext=xy_t,
                        arrowprops=dict(arrowstyle="->", color=col, lw=0.95),
                        fontsize=6.7, fontweight="bold", color=col, ha="center")

    ax.set_xlim(-2.65, 2.55)
    ax.set_xticks([-2, -1, 0, 1, 2])
    ax.set_xticklabels(["≤ −2", "−1", "0", "+1", "+2"])
    ax.set_ylim(-0.60, 0.56)
    ax.invert_yaxis()
    ax.set_xlabel("Small-Molecule Net Charge Q (pH 7.4)")
    ax.set_ylabel("Transfer Free Energy ΔG (kcal/mol) [↑ Enriched]")
    ax.set_title("5-Campaign Donnan Drug Grammar (30 Slabs)")
    ax.legend(loc="lower center", frameon=True, facecolor="white", fontsize=6.6, ncol=2)

    # Panel B: Tier-1 Clinical Condensate Genetics with clean 2-line short labels!
    ax = fig.add_subplot(gs[0, 1])
    panel_label(ax, "B")
    short_names = {
        "PDE4D (Acrodysostosis-2)": "PDE4D\n(Acrodysostosis-2)",
        "NPM1c+ (~30–35% Adult AML)": "NPM1c+\n(Adult AML)",
        "AR NTD PolyQ (AFR 19Q vs EAS 24Q / 46Q)": "AR NTD PolyQ\n(19Q / 24Q / 46Q)",
        "MED1 Expansion (ER+ Breast Cancer)": "MED1 Expansion\n(ER+ Breast Ca)",
        "PRKAR1A / DNAJB1-PRKACA (PKA RIα)": "PRKAR1A / FLC\n(PKA RIα)",
        "FUS ALS Type 6 (Arg-Rich IDR)": "FUS ALS6\n(Arg-Rich IDR)",
        "PDE4D7 → PDE4D2 Splicing (Cancer / HF)": "PDE4D7→4D2\n(Splicing)",
    }
    y_c = np.arange(len(df_clin))
    vals_c = df_clin["Phase_Magnitude_Log10"].values.astype(float)
    cols_c = df_clin["Bar_Color"].values
    ax.barh(y_c, vals_c, color=cols_c, edgecolor="#0F172A", lw=0.8, height=0.64, alpha=0.90)
    for i, row in df_clin.iterrows():
        is_p15 = any(k in str(row["Gene_Target"]) for k in ("PRKAR1A", "AR NTD", "MED1"))
        tag = f" {row['Magnitude_Label']}" + ("  [Sim_P15]" if is_p15 else "")
        ax.text(float(row["Phase_Magnitude_Log10"]) + 0.04, i, tag, va="center", ha="left", fontsize=7.0, fontweight="bold" if is_p15 else "normal", color="#0F172A")
    ax.set_yticks(y_c)
    ax.set_yticklabels([short_names.get(str(g), str(g)) for g in df_clin["Gene_Target"].values], fontsize=7.5)
    ax.invert_yaxis()
    ax.set_xlim(0, 3.20)
    ax.set_xlabel("Phase-Transition Magnitude (log10 fold-shift)")
    ax.set_title("Tier-1 Clinical Blindspots (100% WT Pockets)")

    # Panel C: Bidirectional Convergence Parity Plot
    ax = fig.add_subplot(gs[1, 0])
    panel_label(ax, "C")
    x_s = df_conv["Kp_slab"].values.astype(float)
    y_d = df_conv["Kp_disp"].values.astype(float)
    hyst = df_conv["abs_ddG_hysteresis_kcal_mol"].values.astype(float)
    lims = [0.9, 3.45]
    ax.plot(lims, lims, color="#0F172A", ls="--", lw=1.1, label="Slab = Dispersed")
    xx = np.linspace(0.9, 3.45, 100)
    ax.fill_between(xx, xx / 1.5, xx * 1.5, color="#E0F2FE", alpha=0.45, label="±0.25 kcal/mol band")

    sc = ax.scatter(x_s, y_d, c=hyst, cmap="viridis_r", vmin=0.0, vmax=0.35, s=95, edgecolor="#0F172A", lw=1.0, zorder=5)
    cbar = fig.colorbar(sc, ax=ax, fraction=0.046, pad=0.04)
    cbar.set_label("|ΔΔG_hyst| (kcal/mol)", fontsize=7.8)

    short_labels = {
        "PRKAR1A WT + PKA-Ca (RIa)": ("WT RIα", (-0.10, 0.14)),
        "PRKAR1A cAMP-Activated + PKA-Ca": ("cAMP RIα", (-0.28, 0.14)),
        "FLC Oncofusion: DNAJB1-PRKACA (focal)": ("FLC Fusion", (-0.12, -0.22)),
        "PRKAR1A Carney Monomer + PKA-Ca": ("Carney Mono", (0.05, -0.18)),
        "AR NTD 19Q (AFR Ancestry)": ("AR 19Q", (-0.30, 0.06)),
        "AR NTD 24Q (EAS Ancestry)": ("AR 24Q", (0.07, -0.06)),
        "AR NTD 46Q (SBMA Pathogenic)": ("AR 46Q", (0.07, 0.04)),
        "AR 24Q + MED1 IDR (MED1 focal)": ("MED1", (0.08, -0.07)),
        "Kill-Switch AR 46Q Aro2A": ("46Q Aro2A", (-0.30, 0.16)),
    }
    for _, r in df_conv.iterrows():
        cnd = r["condition"]
        if cnd in short_labels:
            t_lbl, (dx, dy) = short_labels[cnd]
            ax.text(float(r["Kp_slab"]) + dx, float(r["Kp_disp"]) + dy, t_lbl, fontsize=7.0, fontweight="bold", color="#0F172A")

    ax.text(1.00, 3.25, f"11/11 pairs converged\nMax |ΔΔG| = {hyst.max():.3f} kcal/mol\nMean |ΔΔG| = {hyst.mean():.3f} kcal/mol\nAll 24 CG: λ_D = 0.7785 nm",
            fontsize=7.3, va="top", ha="left", fontweight="bold", color=C_NAVY,
            bbox=dict(boxstyle="round,pad=0.28", fc="#EFF6FF", ec=C_NAVY, lw=0.8))
    ax.set_xlim(0.9, 3.45)
    ax.set_ylim(0.9, 3.45)
    ax.set_xlabel("Slab-Initialized Kp (Kp_slab)")
    ax.set_ylabel("Dispersed-Initialized Kp (Kp_disp)")
    ax.set_title("Bidirectional Convergence & Debye Audit")
    ax.legend(loc="lower right", frameon=True, facecolor="white", fontsize=7.2)

    # Panel D: Unclipped 3-card clinical scorecard
    ax = fig.add_subplot(gs[1, 1])
    panel_label(ax, "D", x=-0.06, y=1.11)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    ax.set_title("Mechanistic Synthesis & Falsifiable Predictions")

    cards = [
        (
            "1. FLC Oncofusion (DNAJB1-PRKACA) — Steric Propeller Dissolves RIα",
            "• CG LLPS: Weakens condensation (Kp 3.11→1.66 slab; 1.92→1.40 disp; p=0.0069)\n"
            "• MD (n=3): 2.59× J-domain RMSF (p=7.0e−5), Rg +16.3%; core intact (+0.44%, p=0.96)\n"
            "• Prediction: ATP-site PKA-i lacks FLC selectivity; target J-domain / RIα interface.",
            C_RED, "#FEF2F2", 0.695,
        ),
        (
            "2. Carney Complex (PRKAR1A p.R335C & Monomer) — CNB-B Failure",
            "• MD (n=3): CNB-B local RMSF +27.6% (p=0.011, g=2.94); R333 site +48.2% (p=0.023)\n"
            "• CG LLPS: D/D dimer loss drops disp Kp 1.92→1.41; H-89 (+1) enriches in RIα (1.19)\n"
            "• Prediction: Dual-pole Zatolmilast shows 2.0× core Kp in RIα (1.07) vs PDE4D5 (0.54).",
            C_NAVY, "#EFF6FF", 0.365,
        ),
        (
            "3. AR NTD PolyQ (19Q AFR → 24Q EAS → 46Q SBMA) & Aro2A Kill-Switch",
            "• CG LLPS: Monotonic c_sat drop (−0.186 mg/mL/Q, p=0.022) in Slab & Dispersed\n"
            "• Kill-Switch: Aro2A collapses 46Q below 19Q (c_dil 27.1→37.0; p=0.0032, g=−1.49)\n"
            "• Prediction: Enzalutamide (Kp=0.88) depleted vs EPI-001 (Kp=1.00) in AR/MED1.",
            C_ORANGE, "#FFF7ED", 0.035,
        ),
    ]
    for title, body, edge_c, bg_c, y0 in cards:
        rect = mpatches.FancyBboxPatch((0.02, y0), 0.96, 0.265, boxstyle="round,pad=0.016", facecolor=bg_c, edgecolor=edge_c, lw=1.4, clip_on=False)
        ax.add_patch(rect)
        ax.text(0.04, y0 + 0.242, title, fontsize=7.6, fontweight="bold", color=edge_c, va="top")
        ax.text(0.04, y0 + 0.184, body, fontsize=6.65, color="#0F172A", va="top", linespacing=1.35)

    save_fig(fig, "Fig6_CrossAtlas_Donnan_DrugGrammar_and_Clinical_Condensate_Genetics_Synthesis")


def main() -> None:
    print("=" * 80)
    print("SIM_P15 CPU-ONLY 350-DPI PUBLICATION FIGURE SUITE (POLISHED LAYOUT)")
    print("=" * 80)
    cg_cache = json.loads((OUT_TABLES / "_cg_profiles_and_stats_cache.json").read_text(encoding="utf-8"))
    md_cache = json.loads((OUT_TABLES / "_md_trajectories_cache.json").read_text(encoding="utf-8"))
    df_cg = pd.read_csv(OUT_TABLES / "Table1_Master_CG_Condensate_and_DrugPart_Summary.csv")
    df_conv = pd.read_csv(OUT_TABLES / "Table2_P15A_Slab_vs_Dispersed_Convergence.csv")
    df_p15c = pd.read_csv(OUT_TABLES / "Table4_P15C_Condensate_Pharmacology_Summary.csv")
    df_cross = pd.read_csv(OUT_TABLES / "Table5B_CrossAtlas_DrugCharge_Partitioning_P10_to_P15.csv")
    df_reps = pd.read_csv(OUT_TABLES / "Table6_P15B_ExplicitWater_MD_AllReplicates.csv")
    df_stats = pd.read_csv(OUT_TABLES / "Table7_P15B_ExplicitWater_MD_Statistical_Summary.csv")
    df_s3 = pd.read_csv(OUT_TABLES / "TableS3_4MX3_PerResidue_RMSF_WT_vs_R335C.csv")
    df_s4 = pd.read_csv(OUT_TABLES / "TableS4_4WB5_vs_4WB7_SharedKinaseCore_RMSF.csv")
    df_s4b = pd.read_csv(OUT_TABLES / "TableS4B_4WB7_FullChain_Jdomain_RMSF.csv")
    df_clin = pd.read_csv(OUT_TABLES / "TableS5_Clinical_Genetics_Tier1_Alignment.csv")

    build_fig1(cg_cache, df_cg)
    build_fig2(cg_cache, df_cg)
    build_fig3(md_cache, df_reps, df_stats, df_s3)
    build_fig4(md_cache, df_reps, df_stats, df_s4, df_s4b)
    build_fig5(cg_cache, df_p15c)
    build_fig6(df_cross, df_conv, df_clin)
    print("All 6 polished 350-DPI figures generated cleanly!")


if __name__ == "__main__":
    main()
