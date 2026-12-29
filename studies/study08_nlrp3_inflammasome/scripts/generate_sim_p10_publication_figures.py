#!/usr/bin/env python3
r"""CPU-Only 350-DPI Publication Figure Generator for Sim_P10:
Human NLRP3 Inflammasome Phase-Separation Ignition, K+-Efflux FISNA Switching,
CAPS R262W/D305N, PKA pSer295 Braking & MCC950/FDA c-Mod Pharmacology.

Generates 6 multi-panel publication figures (350 DPI PNG + vector PDF) in:
  Z:\Matt\Sim_P10_NLRP3_Inflammasome_Analysis\02_Publication_Figures_350DPI\
"""
from __future__ import annotations

import os
os.environ["CUDA_VISIBLE_DEVICES"] = ""

import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.patches import Patch
import numpy as np
import pandas as pd

OUT_ROOT = Path(r"Z:\Matt\Sim_P10_NLRP3_Inflammasome_Analysis")
TABLES_DIR = OUT_ROOT / "03_Master_Tables_and_Statistics"
CACHE_DIR = TABLES_DIR / "cached_arrays"
FIG_DIR = OUT_ROOT / "02_Publication_Figures_350DPI"
FIG_DIR.mkdir(parents=True, exist_ok=True)

# Global Nature/Science publication styling
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "DejaVu Sans", "Helvetica"],
    "font.size": 8.5,
    "axes.titlesize": 9.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 8.8,
    "axes.labelweight": "bold",
    "xtick.labelsize": 7.8,
    "ytick.labelsize": 7.8,
    "legend.fontsize": 7.4,
    "legend.frameon": True,
    "legend.framealpha": 0.90,
    "legend.edgecolor": "#CCCCCC",
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.linewidth": 0.9,
    "xtick.major.width": 0.8,
    "ytick.major.width": 0.8,
    "savefig.dpi": 350,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

# Colorblind-safe scientific palette
PAL = {
    "WT_Rest_150mM": "#2B5C8F",      # Deep steel blue (resting/locked)
    "WT_KEfflux_60mM": "#D95F02",    # Vivid burnt orange (K+-efflux activation)
    "CAPS_R262W_150mM": "#C02942",   # Crimson (Muckle-Wells CAPS)
    "CAPS_D305N_150mM": "#8E44AD",   # Royal purple (NOMID CAPS)
    "PKA_S295E_60mM": "#1B9E77",     # Emerald teal (PKA cAMP brake)
    "Mid_100mM": "#5A9BD5",
    "Poly10Q": "#7F8C8D",
    "JNK1": "#E6AB02",
    "NLRP3": "#2B5C8F",
    "ASC": "#D95F02",
    "NEK7": "#1B9E77",
}

COND_LABELS = {
    "WT_Rest_150mM": "WT Rest\n(150 mM K+)",
    "WT_KEfflux_60mM": "WT K+-Efflux\n(60 mM K+)",
    "CAPS_R262W_150mM": "CAPS R262W\n(150 mM K+)",
    "CAPS_D305N_150mM": "CAPS D305N\n(150 mM K+)",
    "PKA_S295E_60mM": "PKA S295E\n(60 mM K+)",
}
COND_SHORT = {
    "WT_Rest_150mM": "WT 150 mM (n=3)",
    "WT_KEfflux_60mM": "WT 60 mM (n=3)",
    "CAPS_R262W_150mM": "CAPS R262W 150 mM (n=2)",
    "CAPS_D305N_150mM": "CAPS D305N 150 mM (n=2)",
    "PKA_S295E_60mM": "PKA S295E 60 mM (n=2)",
}
COND_ORDER = list(COND_LABELS.keys())


def panel_tag(ax: plt.Axes, letter: str, x: float = -0.13, y: float = 1.07) -> None:
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=12, fontweight="bold", va="top", ha="left")


def save_pub_fig(fig: plt.Figure, stem: str) -> None:
    fig.savefig(FIG_DIR / f"{stem}.png", dpi=350, bbox_inches="tight", facecolor="white")
    fig.savefig(FIG_DIR / f"{stem}.pdf", bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"  [Saved 350-DPI PNG + PDF] {stem}")


# =============================================================================
# FIGURE 1: P10A Thermodynamic Convergence & Slab-vs-Dispersed Hysteresis
# =============================================================================
def make_fig1(cg: np.lib.npyio.NpzFile, df_p10a: pd.DataFrame, df_hyst: pd.DataFrame) -> None:
    fig = plt.figure(figsize=(13.2, 9.2))
    gs = gridspec.GridSpec(2, 2, figure=fig, hspace=0.34, wspace=0.26)

    # Panel A: Equilibrated 1D density profiles (slab vs dispersed, 150 / 100 / 60 mM)
    axA = fig.add_subplot(gs[0, 0])
    pairs_a = [
        ("150 mM K+ (Rest)", "P10A_01_NLRP3_ASC_NEK7_Rest150mM_slab", "P10A_02_NLRP3_ASC_NEK7_Rest150mM_disp", PAL["WT_Rest_150mM"]),
        ("100 mM K+ (Mid)", "P10A_03_NLRP3_ASC_NEK7_Mid100mM_slab", "P10A_04_NLRP3_ASC_NEK7_Mid100mM_disp", PAL["Mid_100mM"]),
        ("60 mM K+ (Efflux)", "P10A_05_NLRP3_ASC_NEK7_KEfflux60mM_slab", "P10A_06_NLRP3_ASC_NEK7_KEfflux60mM_disp", PAL["WT_KEfflux_60mM"]),
    ]
    for lbl, js, jd, col in pairs_a:
        L = float(cg[f"{js}__axis_len"])
        ms = cg[f"{js}__NLRP3_FISNA__mean_eq"]
        ss = cg[f"{js}__NLRP3_FISNA__std_eq"]
        md = cg[f"{jd}__NLRP3_FISNA__mean_eq"]
        z = (np.arange(len(ms)) + 0.5) * (L / len(ms)) - 0.5 * L
        axA.plot(z, ms, color=col, lw=1.8, label=f"{lbl} (slab)")
        axA.fill_between(z, np.maximum(0, ms - ss), ms + ss, color=col, alpha=0.11)
        axA.plot(z, md, color=col, lw=1.4, ls="--", label=f"{lbl} (disp)")
    axA.axvspan(-0.12 * 85.5, 0.12 * 85.5, color="#F2F2F2", alpha=0.5, zorder=0)
    axA.set_xlabel("Centered Slab Coordinate z (nm)")
    axA.set_ylabel("NLRP3(1–220) Density (mg/mL)")
    axA.set_title("3D Coexistence Profiles: Slab vs. Dispersed Convergence")
    axA.set_xlim(-42.5, 42.5)
    axA.set_ylim(-5, 200)
    axA.legend(ncol=2, fontsize=6.8, loc="upper right")
    panel_tag(axA, "A")

    # Panel B: Time-series convergence c_dense(t) 0-30 ns
    axB = fig.add_subplot(gs[0, 1])
    ts_specs = [
        ("WT 60 mM (slab)", "P10A_05_NLRP3_ASC_NEK7_KEfflux60mM_slab", PAL["WT_KEfflux_60mM"], "-"),
        ("WT 60 mM (disp)", "P10A_06_NLRP3_ASC_NEK7_KEfflux60mM_disp", PAL["WT_KEfflux_60mM"], "--"),
        ("WT 150 mM (slab)", "P10A_01_NLRP3_ASC_NEK7_Rest150mM_slab", PAL["WT_Rest_150mM"], "-"),
        ("WT 150 mM (disp)", "P10A_02_NLRP3_ASC_NEK7_Rest150mM_disp", PAL["WT_Rest_150mM"], "--"),
        ("CAPS 1–320 150 mM (slab)", "P10A_17_NLRP3_1_320_CAPS_R262W_D305N_Rest150mM_slab", PAL["CAPS_R262W_150mM"], "-"),
        ("CAPS 1–320 150 mM (disp)", "P10A_18_NLRP3_1_320_CAPS_R262W_D305N_Rest150mM_disp", PAL["CAPS_R262W_150mM"], "--"),
        ("2D-dTGN 60 mM (slab)", "P10A_09_2DdTGN_Palmitoyl_NLRP3_KEfflux60mM_slab", PAL["PKA_S295E_60mM"], "-"),
        ("2D-dTGN 60 mM (disp)", "P10A_10_2DdTGN_Palmitoyl_NLRP3_KEfflux60mM_disp", PAL["PKA_S295E_60mM"], "--"),
    ]
    for lbl, jid, col, ls in ts_specs:
        t = cg[f"{jid}__t_ns"]
        y = cg[f"{jid}__NLRP3_FISNA__c_core_t"]
        axB.plot(t, y, color=col, ls=ls, lw=1.55, label=lbl, alpha=0.92)
    axB.axvspan(15.0, 30.0, color="#E8F5E9", alpha=0.45, zorder=0)
    axB.axvline(15.0, color="#2E7D32", ls=":", lw=1.1)
    axB.text(22.5, 162, "Equilibrated Window\n(15–30 ns; Q3 vs Q4)", ha="center", va="top", fontsize=7.2, color="#1B5E20", fontweight="bold")
    axB.set_xlabel("CG Simulation Time (ns)")
    axB.set_ylabel("Dense-Core NLRP3 Density (mg/mL)")
    axB.set_title("Nucleation & Equilibrium Convergence (0–30 ns)")
    axB.set_xlim(0, 30)
    axB.set_ylim(20, 168)
    axB.legend(ncol=2, fontsize=6.6, loc="lower right")
    panel_tag(axB, "B")

    # Panel C: Bidirectional Hysteresis across all 7 matched pairs
    axC = fig.add_subplot(gs[1, 0])
    short_pairs = [
        "3D WT 150 mM",
        "3D WT 100 mM",
        "3D WT 60 mM",
        "2D-dTGN 150 mM",
        "2D-dTGN 60 mM",
        "3D Poly10Q 60 mM",
        "3D CAPS 150 mM",
    ]
    y_pos = np.arange(len(short_pairs))
    h = 0.36
    b1 = axC.barh(y_pos - h / 2, df_hyst["hyst_c_dense_pct"], height=h, color="#2B5C8F", label=r"$c_{\mathrm{dense}}$ Hysteresis (%)")
    b2 = axC.barh(y_pos + h / 2, df_hyst["hyst_r_NA_pct"], height=h, color="#D95F02", alpha=0.85, label=r"$r(\mathrm{NLRP3,ASC})$ Hysteresis (%)")
    axC.axvline(15.0, color="#C02942", ls="--", lw=1.2, label="15% Falsifier Threshold")
    for bar in b1:
        w = bar.get_width()
        axC.text(w + 0.5, bar.get_y() + bar.get_height() / 2, f"{w:.2f}%", va="center", fontsize=6.8, color="#1A3B5D", fontweight="bold")
    for bar in b2:
        w = bar.get_width()
        axC.text(w + 0.5, bar.get_y() + bar.get_height() / 2, f"{w:.1f}%", va="center", fontsize=6.8, color="#9C4100")
    axC.set_yticks(y_pos)
    axC.set_yticklabels(short_pairs)
    axC.invert_yaxis()
    axC.set_xlim(0, 36)
    axC.set_xlabel("Slab vs. Dispersed Relative Hysteresis (%)")
    axC.set_title("Bidirectional Hysteresis Audit (All 7 Matched Pairs)")
    axC.legend(loc="lower right", fontsize=7.0)
    panel_tag(axC, "C")

    # Panel D: Space-time kymographs (3 sub-strips: 60 mM slab, 60 mM disp, CAPS 150 mM disp)
    gsD = gridspec.GridSpecFromSubplotSpec(1, 3, subplot_spec=gs[1, 1], wspace=0.10)
    kymo_specs = [
        ("WT 60 mM\n(Slab)", "P10A_05_NLRP3_ASC_NEK7_KEfflux60mM_slab"),
        ("WT 60 mM\n(Dispersed)", "P10A_06_NLRP3_ASC_NEK7_KEfflux60mM_disp"),
        ("CAPS 1–320 150 mM\n(Dispersed)", "P10A_18_NLRP3_1_320_CAPS_R262W_D305N_Rest150mM_disp"),
    ]
    im_ref = None
    for idx, (ttl, jid) in enumerate(kymo_specs):
        axk = fig.add_subplot(gsD[0, idx])
        hm = cg[f"{jid}__NLRP3_heatmap"]  # (100, 80)
        L = float(cg[f"{jid}__axis_len"])
        im_ref = axk.imshow(
            hm.T, aspect="auto", origin="lower", cmap="inferno",
            extent=[0.0, 30.0, -0.5 * L, 0.5 * L], vmin=0.0, vmax=200.0,
        )
        axk.set_title(ttl, fontsize=8.0, fontweight="bold")
        axk.set_xlabel("Time (ns)", fontsize=7.8)
        if idx == 0:
            axk.set_ylabel("Centered z (nm)", fontsize=8.4)
            panel_tag(axk, "D", x=-0.38, y=1.10)
        else:
            axk.set_yticklabels([])
        axk.axvline(15.0, color="cyan", ls=":", lw=0.9, alpha=0.85)
    cbar = fig.colorbar(im_ref, ax=fig.axes[-3:], fraction=0.04, pad=0.03)
    cbar.set_label("NLRP3 Density (mg/mL)", fontsize=7.6)

    fig.suptitle("Sim_P10 Suite P10A: CALVADOS-2 Thermodynamic Convergence & Bidirectional Slab–Dispersed Hysteresis", fontsize=11.5, fontweight="bold", y=0.98)
    save_pub_fig(fig, "Fig1_P10A_Thermodynamic_Convergence_and_Hysteresis")


# =============================================================================
# FIGURE 2: P10A 2D-dTGN, Polybasic 10Q, JNK1 pS198, PKA pS295 & CAPS Switches
# =============================================================================
def make_fig2(cg: np.lib.npyio.NpzFile, df_p10a: pd.DataFrame) -> None:
    fig = plt.figure(figsize=(13.4, 9.2))
    gs = gridspec.GridSpec(2, 2, figure=fig, hspace=0.35, wspace=0.28)
    idx_a = df_p10a.set_index("job_id")

    # Panel A: 2D-dTGN Cys130 Palmitoylated Lateral Profiles (150 mM vs 60 mM)
    axA = fig.add_subplot(gs[0, 0])
    for lbl, jid, col_n, col_a, ls in [
        ("2D-dTGN 150 mM Rest", "P10A_07_2DdTGN_Palmitoyl_NLRP3_Rest150mM_slab", "#2B5C8F", "#6BAED6", "--"),
        ("2D-dTGN 60 mM K+-Efflux", "P10A_10_2DdTGN_Palmitoyl_NLRP3_KEfflux60mM_disp", "#C02942", "#F39C12", "-"),
    ]:
        L = float(cg[f"{jid}__axis_len"])
        pn = cg[f"{jid}__NLRP3_FISNA__mean_eq"]
        pa = cg[f"{jid}__ASC_PYCARD__mean_eq"]
        x = (np.arange(len(pn)) + 0.5) * (L / len(pn)) - 0.5 * L
        axA.plot(x, pn, color=col_n, lw=2.0, ls=ls, label=f"{lbl}: NLRP3")
        axA.plot(x, pa, color=col_a, lw=1.7, ls=ls, label=f"{lbl}: ASC")
    axA.annotate(
        "K+-Efflux Tightens 2D-dTGN\nNLRP3–ASC Co-Localization:\nr = 0.585 → 0.919 (+57%)",
        xy=(0.0, 42.5), xytext=(-10.2, 48.0),
        fontsize=7.4, fontweight="bold", color="#7B1A2B",
        bbox=dict(boxstyle="round,pad=0.35", fc="#FFF5F5", ec="#C02942", lw=0.9),
        arrowprops=dict(arrowstyle="->", color="#C02942", lw=1.1),
    )
    axA.set_xlabel("2D-dTGN Membrane Lateral Axis x (nm)")
    axA.set_ylabel("Lateral Mass Density (mg/mL)")
    axA.set_title("2D-dTGN Cys130 Palmitoylation: K+-Efflux Triggers NLRP3–ASC Locking")
    axA.set_xlim(-11, 11)
    axA.set_ylim(15, 56)
    axA.legend(ncol=2, fontsize=6.7, loc="lower center")
    panel_tag(axA, "A")

    # Panel B: Sequence Net Charge (pH 7.2) vs ASC Client Recruitment (log10 Kp_ASC)
    axB = fig.add_subplot(gs[0, 1])
    sel_jobs = [
        ("WT 1–220\n60 mM (disp)", "P10A_06_NLRP3_ASC_NEK7_KEfflux60mM_disp", PAL["WT_KEfflux_60mM"], "o"),
        ("WT 1–220\n150 mM (slab)", "P10A_01_NLRP3_ASC_NEK7_Rest150mM_slab", PAL["WT_Rest_150mM"], "o"),
        ("JNK1 pS198\n150 mM", "P10A_13_JNK1_Primed_pS198_Rest150mM_slab", PAL["JNK1"], "D"),
        ("WT 1–320\n60 mM", "P10A_15_NLRP3_1_320_WT_KEfflux60mM_slab", "#34495E", "s"),
        ("CAPS 1–320\n150 mM (disp)", "P10A_18_NLRP3_1_320_CAPS_R262W_D305N_Rest150mM_disp", PAL["CAPS_R262W_150mM"], "^"),
        ("PKA pS198/pS295\nBrake 60 mM", "P10A_16_NLRP3_1_320_PKA_pS295_Brake_60mM_slab", PAL["PKA_S295E_60mM"], "P"),
        ("Polybasic 10Q\n60 mM (slab)", "P10A_11_KillSwitch_Polybasic10Q_KEfflux60mM_slab", PAL["Poly10Q"], "X"),
        ("Polybasic 10Q\n60 mM (disp)", "P10A_12_KillSwitch_Polybasic10Q_KEfflux60mM_disp", "#95A5A6", "X"),
    ]
    axB.axvline(0.0, color="#666666", ls=":", lw=1.0)
    axB.axvspan(-7.2, 0.0, color="#FDEDEC", alpha=0.45, zorder=0)
    axB.axvspan(0.0, 4.2, color="#EBF5FB", alpha=0.45, zorder=0)
    axB.text(-3.6, 3.85, "Like-Charged with ASC (Q=-1.49)\n→ Electrostatic ASC Expulsion", ha="center", va="top", fontsize=7.0, color="#922B21", fontweight="bold")
    axB.text(2.1, 1.32, "Opposite Charge to ASC\n→ Complex Coacervation", ha="center", va="bottom", fontsize=7.0, color="#1B4F72", fontweight="bold")
    offsets = {
        "WT 1–220\n60 mM (disp)": (0.20, 0.14),
        "WT 1–220\n150 mM (slab)": (-0.15, -0.42),
        "JNK1 pS198\n150 mM": (-0.65, -0.58),
        "WT 1–320\n60 mM": (-1.55, 0.14),
        "CAPS 1–320\n150 mM (disp)": (-1.65, -0.22),
        "PKA pS198/pS295\nBrake 60 mM": (-1.75, 0.12),
        "Polybasic 10Q\n60 mM (slab)": (0.35, -0.08),
        "Polybasic 10Q\n60 mM (disp)": (0.35, 0.08),
    }
    for lbl, jid, col, mk in sel_jobs:
        row = idx_a.loc[jid]
        q = float(row["nlrp3_Q_pH72"])
        log_kp = math.log10(max(1.0, float(row["ASC_Kp_live_clipped"])))
        axB.scatter(q, log_kp, s=85, color=col, marker=mk, edgecolors="black", linewidths=0.7, zorder=4)
        dx, dy = offsets[lbl]
        axB.annotate(lbl, xy=(q, log_kp), xytext=(q + dx, log_kp + dy), fontsize=6.8, fontweight="bold",
                     arrowprops=dict(arrowstyle="-", color="#888888", lw=0.6))
    axB.annotate("208× ASC\nSuppression!", xy=(-1.49, math.log10(18.9)), xytext=(-4.2, 2.25),
                 fontsize=7.3, fontweight="bold", color="#117864",
                 bbox=dict(boxstyle="round,pad=0.25", fc="#E8F8F5", ec="#1B9E77"),
                 arrowprops=dict(arrowstyle="->", color="#1B9E77", lw=1.2))
    axB.set_xlabel("NLRP3 Construct Net Charge Q at pH 7.2 (e)")
    axB.set_ylabel(r"ASC Client Partitioning $\log_{10}(K_{p,\mathrm{ASC}})$")
    axB.set_title("Electrostatic Charge-Polarity Switch Controls ASC Recruitment")
    axB.set_xlim(-7.0, 4.0)
    axB.set_ylim(1.0, 4.0)
    panel_tag(axB, "B")

    # Panel C: Spatial Co-Localization r(NLRP3, ASC) across biological regimes
    axC = fig.add_subplot(gs[1, 0])
    regimes = [
        ("2D-dTGN\n150 mM", ["P10A_07_2DdTGN_Palmitoyl_NLRP3_Rest150mM_slab", "P10A_08_2DdTGN_Palmitoyl_NLRP3_Rest150mM_disp"], "#7FB3D5"),
        ("2D-dTGN\n60 mM K+", ["P10A_09_2DdTGN_Palmitoyl_NLRP3_KEfflux60mM_slab", "P10A_10_2DdTGN_Palmitoyl_NLRP3_KEfflux60mM_disp"], PAL["WT_KEfflux_60mM"]),
        ("3D WT\n150 mM", ["P10A_01_NLRP3_ASC_NEK7_Rest150mM_slab", "P10A_02_NLRP3_ASC_NEK7_Rest150mM_disp"], PAL["WT_Rest_150mM"]),
        ("3D WT\n100 mM", ["P10A_03_NLRP3_ASC_NEK7_Mid100mM_slab", "P10A_04_NLRP3_ASC_NEK7_Mid100mM_disp"], PAL["Mid_100mM"]),
        ("3D WT\n60 mM K+", ["P10A_05_NLRP3_ASC_NEK7_KEfflux60mM_slab", "P10A_06_NLRP3_ASC_NEK7_KEfflux60mM_disp"], "#E67E22"),
        ("Poly10Q\n60 mM", ["P10A_11_KillSwitch_Polybasic10Q_KEfflux60mM_slab", "P10A_12_KillSwitch_Polybasic10Q_KEfflux60mM_disp"], PAL["Poly10Q"]),
        ("JNK1\npS198", ["P10A_14_JNK1_Primed_pS198_KEfflux60mM_slab"], PAL["JNK1"]),
        ("PKA\nBrake", ["P10A_16_NLRP3_1_320_PKA_pS295_Brake_60mM_slab"], PAL["PKA_S295E_60mM"]),
        ("CAPS\n150 mM", ["P10A_17_NLRP3_1_320_CAPS_R262W_D305N_Rest150mM_slab", "P10A_18_NLRP3_1_320_CAPS_R262W_D305N_Rest150mM_disp"], PAL["CAPS_R262W_150mM"]),
    ]
    xs = np.arange(len(regimes))
    means, errs, cols = [], [], []
    for _, jlist, col in regimes:
        vals = [float(idx_a.loc[j, "r_NLRP3_ASC"]) for j in jlist]
        sems = [float(idx_a.loc[j, "r_NLRP3_ASC_SEM"]) for j in jlist]
        means.append(np.mean(vals))
        errs.append(np.std(vals, ddof=1) / math.sqrt(len(vals)) if len(vals) > 1 else sems[0])
        cols.append(col)
    bars = axC.bar(xs, means, yerr=errs, color=cols, edgecolor="black", linewidth=0.7, capsize=3, width=0.68, alpha=0.9)
    for i, (m, jlist) in enumerate(zip(means, [r[1] for r in regimes])):
        for j in jlist:
            axC.scatter(i, float(idx_a.loc[j, "r_NLRP3_ASC"]), color="white", edgecolor="black", s=22, zorder=5)
        axC.text(i, m + errs[i] + 0.025, f"{m:.2f}", ha="center", va="bottom", fontsize=6.7, fontweight="bold")
    axC.set_xticks(xs)
    axC.set_xticklabels([r[0] for r in regimes], fontsize=7.0)
    axC.set_ylim(0.40, 1.09)
    axC.set_ylabel("Spatial Pearson r (NLRP3, ASC)")
    axC.set_title("NLRP3–ASC Co-Localization Across All Phase-Ignition & Brake Switches")
    panel_tag(axC, "C")

    # Panel D: Extended NLRP3(1-320) profiles: WT 60 mM vs PKA Brake 60 mM vs CAPS 150 mM
    axD = fig.add_subplot(gs[1, 1])
    for lbl, jid, col, ls in [
        ("WT 1–320 (60 mM K+): NLRP3", "P10A_15_NLRP3_1_320_WT_KEfflux60mM_slab", "#34495E", "-"),
        ("PKA pS198/pS295 Brake (60 mM): NLRP3", "P10A_16_NLRP3_1_320_PKA_pS295_Brake_60mM_slab", PAL["PKA_S295E_60mM"], "-"),
        ("CAPS R262W/D305N (150 mM Rest): NLRP3", "P10A_17_NLRP3_1_320_CAPS_R262W_D305N_Rest150mM_slab", PAL["CAPS_R262W_150mM"], "-"),
    ]:
        L = float(cg[f"{jid}__axis_len"])
        pn = cg[f"{jid}__NLRP3_FISNA__mean_eq"]
        z = (np.arange(len(pn)) + 0.5) * (L / len(pn)) - 0.5 * L
        axD.plot(z, pn, color=col, lw=2.0, ls=ls, label=lbl)
    # Overlay ASC dilute tail inset (cleanly placed in right open flank z > +14 nm)
    ax_in = axD.inset_axes([0.62, 0.48, 0.35, 0.43])
    ax_in.set_facecolor("white")
    ax_in.set_zorder(6)
    asc_dil_vals = [
        float(idx_a.loc["P10A_15_NLRP3_1_320_WT_KEfflux60mM_slab", "ASC_c_dil_mg_mL"]),
        float(idx_a.loc["P10A_16_NLRP3_1_320_PKA_pS295_Brake_60mM_slab", "ASC_c_dil_mg_mL"]),
        float(idx_a.loc["P10A_18_NLRP3_1_320_CAPS_R262W_D305N_Rest150mM_disp", "ASC_c_dil_mg_mL"]),
    ]
    ax_in.bar([0, 1, 2], asc_dil_vals, color=["#34495E", PAL["PKA_S295E_60mM"], PAL["CAPS_R262W_150mM"]], edgecolor="black", lw=0.6)
    ax_in.set_xticks([0, 1, 2])
    ax_in.set_xticklabels(["WT\n60mM", "PKA\n60mM", "CAPS\n150mM"], fontsize=6.4)
    ax_in.set_ylabel("ASC Dilute\n(mg/mL)", fontsize=6.6)
    ax_in.set_title("ASC Expulsion", fontsize=7.0, fontweight="bold")
    for k_i, v in enumerate(asc_dil_vals):
        ax_in.text(k_i, v + 0.12, f"{v:.2f}", ha="center", va="bottom", fontsize=6.4, fontweight="bold")
    ax_in.set_ylim(0, 4.3)
    axD.set_xlabel("Centered Slab Coordinate z (nm)")
    axD.set_ylabel("NLRP3(1–320) Density (mg/mL)")
    axD.set_title("Extended NLRP3(1–320): CAPS Rest Condensation vs. PKA Client Expulsion")
    axD.set_xlim(-45, 45)
    axD.set_ylim(-5, 330)
    axD.legend(fontsize=6.8, loc="upper left")
    panel_tag(axD, "D")

    fig.suptitle("Sim_P10 Suite P10A: 2D-dTGN Palmitoylation, Polybasic Kill-Switch, PKA pSer295 Brake & CAPS Gain-of-Function", fontsize=11.3, fontweight="bold", y=0.98)
    save_pub_fig(fig, "Fig2_P10A_dTGN_Palmitoylation_Polybasic_PKA_CAPS_Switches")


# =============================================================================
# FIGURE 3: P10B Explicit-Water 7ALV Convergence & Per-Residue FISNA/WHD RMSF
# =============================================================================
def make_fig3(md: np.lib.npyio.NpzFile, df_jobs: pd.DataFrame, df_rmsf: pd.DataFrame) -> None:
    fig = plt.figure(figsize=(13.6, 9.6))
    gs = gridspec.GridSpec(2, 2, figure=fig, hspace=0.36, wspace=0.25)

    # Panel A: Unwrapped C-alpha RMSD time series (0-15 ns)
    axA = fig.add_subplot(gs[0, 0])
    for cond in COND_ORDER:
        jids = df_jobs[df_jobs["condition"] == cond]["job_id"].tolist()
        t = md[f"{jids[0]}__t_ns"]
        mat = np.vstack([md[f"{j}__rmsd_t"] for j in jids])
        m = mat.mean(axis=0)
        sem = mat.std(axis=0, ddof=1) / math.sqrt(len(jids))
        for row in mat:
            axA.plot(t, row, color=PAL[cond], lw=0.55, alpha=0.28)
        axA.plot(t, m, color=PAL[cond], lw=1.9, label=COND_SHORT[cond])
        axA.fill_between(t, m - sem, m + sem, color=PAL[cond], alpha=0.16)
    axA.axvline(3.75, color="#555555", ls="--", lw=1.0)
    axA.axvspan(3.75, 15.0, color="#F7F9F9", alpha=0.6, zorder=0)
    axA.text(4.0, 2.52, "Equilibrated Analysis Window (3.75–15 ns)\nWT 60 vs 150 mM: Δ=+0.43 Å, p=0.031 (g=2.57)", fontsize=6.9, color="#333333", fontweight="bold")
    axA.set_xlabel("Explicit-Water MD Production Time (ns)")
    axA.set_ylabel(r"Unwrapped C$\alpha$ RMSD ($\mathrm{\AA}$)")
    axA.set_title("180 ns Explicit-Water 7ALV Trajectory Convergence (12 × 15 ns)")
    axA.set_xlim(0, 15.0)
    axA.set_ylim(0.6, 2.75)
    axA.legend(loc="lower right", fontsize=6.8)
    panel_tag(axA, "A")

    # Panel B: Full 472-residue RMSF profile across all domains
    axB = fig.add_subplot(gs[0, 1])
    rids = df_rmsf["resid"].to_numpy()
    dom_bands = [
        ("FISNA", 134, 219, "#FDEBD0"),
        ("NBD", 220, 389, "#EBF5FB"),
        ("HD1", 390, 439, "#F4ECF7"),
        ("WHD", 440, 536, "#E8F8F5"),
        ("HD2", 537, 676, "#FDEDEC"),
    ]
    for dnm, lo, hi, bg in dom_bands:
        axB.axvspan(lo, hi, color=bg, alpha=0.55, zorder=0)
        axB.text(0.5 * (lo + hi), 3.32, dnm, ha="center", va="top", fontsize=7.0, fontweight="bold", color="#444444")
    for cond in ["WT_Rest_150mM", "WT_KEfflux_60mM", "CAPS_R262W_150mM", "PKA_S295E_60mM"]:
        axB.plot(rids, df_rmsf[f"{cond}_mean_A"], color=PAL[cond], lw=1.25, label=COND_SHORT[cond], alpha=0.92)
    for site, slbl in [(201, "S201"), (262, "R262"), (295, "S295"), (305, "D305"), (351, "R351"), (463, "C463"), (575, "F575"), (629, "E629")]:
        axB.axvline(site, color="#888888", ls=":", lw=0.65, alpha=0.7)
        if site in (201, 463):
            y_val = float(df_rmsf.loc[df_rmsf["resid"] == site, "CAPS_R262W_150mM_mean_A"].iloc[0])
            axB.text(site + 3, min(3.15, y_val + 0.08), slbl, fontsize=6.7, fontweight="bold", color="#C02942")
    axB.set_xlabel("Human NLRP3 Residue Index (PDB: 7ALV, 134–676)")
    axB.set_ylabel(r"Per-Residue C$\alpha$ RMSF ($\mathrm{\AA}$)")
    axB.set_title("Full-Length NACHT+FISNA Residue Flexibility Profile (472 Cα Atoms)")
    axB.set_xlim(130, 680)
    axB.set_ylim(0.25, 3.45)
    axB.legend(loc="upper center", bbox_to_anchor=(0.55, 0.90), ncol=2, fontsize=6.6)
    panel_tag(axB, "B")

    # Panel C: Delta-RMSF zoomed on FISNA (134-219) & WHD/HD2 hotspots
    gsC = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs[1, 0], wspace=0.18, width_ratios=[1.15, 1.0])
    axC1 = fig.add_subplot(gsC[0, 0])
    sub_f = df_rmsf[df_rmsf["domain"] == "FISNA"]
    rf = sub_f["resid"].to_numpy()
    axC1.axhline(0.0, color="black", lw=0.8)
    axC1.plot(rf, sub_f["dRMSF_KEfflux_minus_WT150"], color=PAL["WT_KEfflux_60mM"], lw=1.6, marker="o", ms=2.6, label="WT 60 mM − WT 150")
    axC1.plot(rf, sub_f["dRMSF_R262W_minus_WT150"], color=PAL["CAPS_R262W_150mM"], lw=1.6, marker="s", ms=2.6, label="R262W − WT 150")
    axC1.plot(rf, sub_f["PKA_S295E_60mM_mean_A"] - sub_f["WT_Rest_150mM_mean_A"], color=PAL["PKA_S295E_60mM"], lw=1.4, ls="--", label="PKA S295E − WT 150")
    for res_id, txt, xyoff in [(201, "Ser201\n(+1.62 Å)", (-18, 0.14)), (164, "Leu164\n(+1.21 Å)", (-12, 0.16)), (165, "Asn165", (5, -0.22))]:
        rrow = sub_f[sub_f["resid"] == res_id].iloc[0]
        yv = max(float(rrow["dRMSF_KEfflux_minus_WT150"]), float(rrow["dRMSF_R262W_minus_WT150"]))
        axC1.annotate(txt, xy=(res_id, yv), xytext=(res_id + xyoff[0], yv + xyoff[1]), fontsize=6.6, fontweight="bold",
                      arrowprops=dict(arrowstyle="->", lw=0.7, color="#333333"))
    axC1.set_xlabel("FISNA Residue (134–219)")
    axC1.set_ylabel(r"$\Delta$RMSF vs. WT 150 mM ($\mathrm{\AA}$)")
    axC1.set_title("FISNA K+-Sensor Hotspots", fontsize=8.8)
    axC1.set_ylim(-0.6, 2.08)
    axC1.legend(fontsize=6.0, loc="upper left")
    panel_tag(axC1, "C", x=-0.26, y=1.08)

    axC2 = fig.add_subplot(gsC[0, 1])
    hotspots = [201, 164, 165, 202, 463, 555, 506, 498]
    h_sub = df_rmsf[df_rmsf["resid"].isin(hotspots)].set_index("resid").loc[hotspots]
    h_lbls = [f"{r.resname}{rid}\n({r.domain})" for rid, r in h_sub.iterrows()]
    mat_h = h_sub[[f"{c}_mean_A" for c in COND_ORDER]].to_numpy()
    im = axC2.imshow(mat_h, aspect="auto", cmap="YlOrRd", vmin=0.7, vmax=3.2)
    axC2.set_yticks(np.arange(len(hotspots)))
    axC2.set_yticklabels(h_lbls, fontsize=6.6)
    axC2.set_xticks(np.arange(len(COND_ORDER)))
    axC2.set_xticklabels(["WT150", "WT60", "R262W", "D305N", "PKA"], fontsize=6.8, rotation=28, ha="right")
    for i in range(mat_h.shape[0]):
        for j in range(mat_h.shape[1]):
            axC2.text(j, i, f"{mat_h[i, j]:.2f}", ha="center", va="center", fontsize=6.0,
                      color="white" if mat_h[i, j] > 2.2 else "black", fontweight="bold")
    axC2.set_title("Top Mobilized Hotspots (Å)", fontsize=8.8)

    # Panel D: Domain-level RMSF summary grouped bars + individual replicates
    axD = fig.add_subplot(gs[1, 1])
    dom_cols = [("FISNA", "rmsf_FISNA_A"), ("NBD", "rmsf_NBD_A"), ("HD1", "rmsf_HD1_A"), ("WHD", "rmsf_WHD_A"), ("HD2", "rmsf_HD2_A")]
    x_dom = np.arange(len(dom_cols))
    w = 0.155
    for ci, cond in enumerate(COND_ORDER):
        sub = df_jobs[df_jobs["condition"] == cond]
        ms = [float(sub[col].mean()) for _, col in dom_cols]
        sems = [float(sub[col].std(ddof=1) / math.sqrt(len(sub))) for _, col in dom_cols]
        offs = (ci - 2.0) * w
        axD.bar(x_dom + offs, ms, yerr=sems, width=w * 0.92, color=PAL[cond], edgecolor="black", lw=0.55, capsize=2, label=COND_SHORT[cond], alpha=0.92)
        for di, (_, col) in enumerate(dom_cols):
            pts = sub[col].to_numpy()
            axD.scatter(np.full_like(pts, x_dom[di] + offs), pts, color="white", edgecolor="black", s=14, zorder=5, lw=0.6)
    axD.annotate("+20.6%\nFISNA", xy=(0.0, 1.24), xytext=(0.15, 1.37), ha="center", fontsize=7.0, fontweight="bold", color="#C02942",
                 arrowprops=dict(arrowstyle="->", color="#C02942", lw=0.9))
    axD.annotate("PKA S295E\nGlobal NBD/WHD\nRigidification", xy=(3 + 2 * w, 0.72), xytext=(2.45, 1.24), ha="center", fontsize=6.8, fontweight="bold", color="#117864",
                 bbox=dict(boxstyle="round,pad=0.22", fc="#E8F8F5", ec="#1B9E77"),
                 arrowprops=dict(arrowstyle="->", color="#1B9E77", lw=0.9))
    axD.set_xticks(x_dom)
    axD.set_xticklabels([d[0] for d in dom_cols], fontweight="bold")
    axD.set_ylabel(r"Domain Mean C$\alpha$ RMSF ($\mathrm{\AA}$)")
    axD.set_title("Domain-Level Flexibility: Selective FISNA Ignition vs. PKA Locking")
    axD.set_ylim(0.45, 1.48)
    axD.legend(loc="upper right", fontsize=6.4, ncol=2)
    panel_tag(axD, "D")

    fig.suptitle("Sim_P10 Suite P10B: Explicit-Water 7ALV Dynamics & Residue-Level FISNA / NACHT Flexibility Atlas", fontsize=11.4, fontweight="bold", y=0.98)
    save_pub_fig(fig, "Fig3_P10B_ExplicitMD_Convergence_and_PerResidue_FISNA_WHD_RMSF")


# =============================================================================
# FIGURE 4: P10B MCC950 Cleft-Latch & NBD–HD2 Hinge Opening Statistics
# =============================================================================
def make_fig4(md: np.lib.npyio.NpzFile, df_jobs: pd.DataFrame, df_stats: pd.DataFrame) -> None:
    fig = plt.figure(figsize=(13.4, 9.4))
    gs = gridspec.GridSpec(2, 2, figure=fig, hspace=0.36, wspace=0.27)
    eq_sl = slice(150, 600)

    def get_pooled(key_suffix: str) -> list[np.ndarray]:
        out = []
        for cond in COND_ORDER:
            jids = df_jobs[df_jobs["condition"] == cond]["job_id"].tolist()
            out.append(np.concatenate([md[f"{j}__{key_suffix}"][eq_sl] for j in jids]))
        return out

    # Panel A: Arg351-Glu629 Cleft Latch Violin + Replicate Dots
    axA = fig.add_subplot(gs[0, 0])
    d1_pooled = get_pooled("R351_E629_t")
    parts = axA.violinplot(d1_pooled, positions=np.arange(len(COND_ORDER)), showmeans=False, showmedians=True, showextrema=False, widths=0.68)
    for pc, cond in zip(parts["bodies"], COND_ORDER):
        pc.set_facecolor(PAL[cond])
        pc.set_edgecolor("black")
        pc.set_alpha(0.48)
    parts["cmedians"].set_color("black")
    parts["cmedians"].set_linewidth(1.5)
    for ci, cond in enumerate(COND_ORDER):
        sub = df_jobs[df_jobs["condition"] == cond]
        pts = sub["R351_E629_mean_A"].to_numpy()
        jit = np.linspace(-0.08, 0.08, len(pts))
        axA.scatter(ci + jit, pts, color=PAL[cond], edgecolor="black", s=55, zorder=6, lw=0.9)
        axA.errorbar(ci, pts.mean(), yerr=pts.std(ddof=1) / math.sqrt(len(pts)), fmt="D", color="black", ms=4.5, capsize=3.5, lw=1.2, zorder=7)
        occ_open = sub["occ_R351_E629_ge9A_pct"].mean()
        axA.text(ci, 10.62, f"≥9Å: {occ_open:.0f}%", ha="center", va="bottom", fontsize=6.7, fontweight="bold",
                 color="#C02942" if occ_open > 30 else ("#117864" if occ_open == 0 else "#333333"))
    axA.axhline(9.0, color="#C02942", ls="--", lw=1.0, label="Open-Cleft Threshold (9.0 Å)")
    axA.axhline(7.5, color="#1B9E77", ls=":", lw=1.0, label="Tight-Lock Threshold (7.5 Å)")
    # Significance bracket WT 60 vs PKA S295E
    axA.plot([1, 1, 4, 4], [10.1, 10.35, 10.35, 10.1], color="black", lw=0.9)
    axA.text(2.5, 10.38, r"$\Delta = -1.46\;\mathrm{\AA}$ | block MWU $p = 2.3\times 10^{-4}$ ($g = -2.04$)", ha="center", va="bottom", fontsize=6.8, fontweight="bold", color="#117864")
    axA.set_xticks(np.arange(len(COND_ORDER)))
    axA.set_xticklabels([COND_LABELS[c] for c in COND_ORDER], fontsize=7.2)
    axA.set_ylabel(r"Arg351–Glu629 Min Heavy-Atom Distance ($\mathrm{\AA}$)")
    axA.set_title("MCC950 Cleft Latch #1 (Arg351–Glu629): PKA Clamps Cleft Shut")
    axA.set_ylim(5.8, 11.2)
    axA.legend(loc="lower left", fontsize=6.6)
    panel_tag(axA, "A")

    # Panel B: Ala228-Phe575 Hydrophobic Latch Violin + Closed <=4A Occupancy
    axB = fig.add_subplot(gs[0, 1])
    d2_pooled = get_pooled("A228_F575_t")
    parts2 = axB.violinplot(d2_pooled, positions=np.arange(len(COND_ORDER)), showmeans=False, showmedians=True, showextrema=False, widths=0.68)
    for pc, cond in zip(parts2["bodies"], COND_ORDER):
        pc.set_facecolor(PAL[cond])
        pc.set_edgecolor("black")
        pc.set_alpha(0.48)
    parts2["cmedians"].set_color("black")
    parts2["cmedians"].set_linewidth(1.5)
    for ci, cond in enumerate(COND_ORDER):
        sub = df_jobs[df_jobs["condition"] == cond]
        pts = sub["A228_F575_mean_A"].to_numpy()
        jit = np.linspace(-0.08, 0.08, len(pts))
        axB.scatter(ci + jit, pts, color=PAL[cond], edgecolor="black", s=55, zorder=6, lw=0.9)
        axB.errorbar(ci, pts.mean(), yerr=pts.std(ddof=1) / math.sqrt(len(pts)), fmt="D", color="black", ms=4.5, capsize=3.5, lw=1.2, zorder=7)
        occ4 = sub["occ_A228_F575_le4A_pct"].mean()
        axB.text(ci, 2.92, f"≤4Å: {occ4:.0f}%", ha="center", va="bottom", fontsize=6.8, fontweight="bold",
                 color="#C02942" if occ4 < 45 else ("#117864" if occ4 > 78 else "#333333"))
    axB.axhline(4.0, color="#1B9E77", ls="--", lw=1.0, label="Closed Hydrophobic Lock (≤ 4.0 Å)")
    axB.axhline(4.5, color="#C02942", ls=":", lw=1.0, label="Breached Latch (≥ 4.5 Å)")
    axB.plot([0, 0, 2, 2], [7.28, 7.50, 7.50, 7.28], color="black", lw=0.9)
    axB.text(1.0, 7.53, r"CAPS R262W Breach: $\Delta=+1.01\;\mathrm{\AA}$, block $p=0.0099$", ha="center", va="bottom", fontsize=6.7, fontweight="bold", color="#C02942")
    axB.set_xticks(np.arange(len(COND_ORDER)))
    axB.set_xticklabels([COND_LABELS[c] for c in COND_ORDER], fontsize=7.2)
    axB.set_ylabel(r"Ala228–Phe575 Min Heavy-Atom Distance ($\mathrm{\AA}$)")
    axB.set_title("MCC950 Cleft Latch #2 (Ala228–Phe575): R262W Breach vs. PKA Lock")
    axB.set_ylim(2.78, 8.15)
    axB.legend(loc="upper right", fontsize=6.6)
    panel_tag(axB, "B")

    # Panel C: NBD-HD2 Inter-Domain Hinge COM Distance
    axC = fig.add_subplot(gs[1, 0])
    dh_pooled = get_pooled("d_NBD_HD2_t")
    bp = axC.boxplot(dh_pooled, positions=np.arange(len(COND_ORDER)), widths=0.45, patch_artist=True, showfliers=False,
                     medianprops=dict(color="black", lw=1.5))
    for patch, cond in zip(bp["boxes"], COND_ORDER):
        patch.set_facecolor(PAL[cond])
        patch.set_alpha(0.55)
    for ci, cond in enumerate(COND_ORDER):
        sub = df_jobs[df_jobs["condition"] == cond]
        pts = sub["d_NBD_HD2_COM_A"].to_numpy()
        jit = np.linspace(-0.09, 0.09, len(pts))
        axC.scatter(ci + jit, pts, color=PAL[cond], edgecolor="black", s=60, zorder=6, lw=0.9)
    axC.plot([1, 1, 4, 4], [34.25, 34.48, 34.48, 34.25], color="black", lw=1.0)
    axC.text(2.5, 34.52, r"PKA S295E Hinge Closure: $\Delta = -1.04\;\mathrm{\AA}$ | rep $p = 0.041$, block $p = 4\times 10^{-5}$", ha="center", va="bottom", fontsize=6.7, fontweight="bold", color="#117864")
    axC.plot([0, 0, 1, 1], [33.75, 33.95, 33.95, 33.75], color="#D95F02", lw=0.9)
    axC.text(0.5, 33.98, "+0.57 Å\n(blk p=0.008)", ha="center", va="bottom", fontsize=6.4, fontweight="bold", color="#D95F02")
    axC.set_xticks(np.arange(len(COND_ORDER)))
    axC.set_xticklabels([COND_LABELS[c] for c in COND_ORDER], fontsize=7.2)
    axC.set_ylabel(r"NBD–HD2 Center-of-Mass Distance ($\mathrm{\AA}$)")
    axC.set_title("Global NACHT NBD–HD2 Hinge Breathing (Allosteric Activation Coordinate)")
    axC.set_ylim(31.0, 35.0)
    panel_tag(axC, "C")

    # Panel D: 2D Joint Conformational State Landscape (Arg351-Glu629 vs Ala228-Phe575)
    axD = fig.add_subplot(gs[1, 1])
    axD.axvspan(5.8, 7.8, ymin=0.0, ymax=(4.0 - 3.0) / (7.2 - 3.0), color="#E8F8F5", alpha=0.65, zorder=0)
    axD.axvline(9.0, color="#C02942", ls="--", lw=0.9, alpha=0.7)
    axD.axhline(4.0, color="#1B9E77", ls="--", lw=0.9, alpha=0.7)
    for cond in COND_ORDER:
        jids = df_jobs[df_jobs["condition"] == cond]["job_id"].tolist()
        x_all = np.concatenate([md[f"{j}__R351_E629_t"][eq_sl] for j in jids])
        y_all = np.concatenate([md[f"{j}__A228_F575_t"][eq_sl] for j in jids])
        axD.scatter(x_all[::3], y_all[::3], s=9, color=PAL[cond], alpha=0.22, edgecolors="none")
        axD.scatter(x_all.mean(), y_all.mean(), s=130, color=PAL[cond], edgecolor="black", lw=1.2, zorder=8, label=COND_SHORT[cond])
        axD.errorbar(x_all.mean(), y_all.mean(), xerr=x_all.std() / 2.0, yerr=y_all.std() / 2.0, color=PAL[cond], lw=1.3, alpha=0.85, zorder=7)
    axD.text(6.15, 3.15, "LOCKED INACTIVE BASIN\n(PKA S295E & WT 150 mM)", fontsize=7.0, fontweight="bold", color="#117864")
    axD.text(8.8, 6.4, "R262W Hydrophobic\nLatch Breach", fontsize=7.0, fontweight="bold", color="#C02942", ha="center")
    axD.text(9.8, 3.25, "K+-Efflux & D305N\nElectrostatic Cleft Opening", fontsize=6.8, fontweight="bold", color="#A04000", ha="center")
    axD.set_xlabel(r"Arg351–Glu629 Cleft Distance ($\mathrm{\AA}$)")
    axD.set_ylabel(r"Ala228–Phe575 Latch Distance ($\mathrm{\AA}$)")
    axD.set_title("2D Dual-Latch Conformational Landscape (Equilibrated 3.75–15 ns)")
    axD.set_xlim(6.0, 10.9)
    axD.set_ylim(3.0, 7.2)
    axD.legend(loc="upper left", fontsize=6.6)
    panel_tag(axD, "D")

    fig.suptitle("Sim_P10 Suite P10B: Dual MCC950 Cleft-Latch & NBD–HD2 Hinge Mechanistics Across K+ Efflux, CAPS & PKA Brake", fontsize=11.2, fontweight="bold", y=0.98)
    save_pub_fig(fig, "Fig4_P10B_MCC950_Cleft_Latch_and_NBD_HD2_Hinge_Statistics")


# =============================================================================
# FIGURE 5: P10C Drug Partitioning Thermodynamics, Unbiased Influx & SAR
# =============================================================================
def make_fig5(cg: np.lib.npyio.NpzFile, df_p10c: pd.DataFrame) -> None:
    fig = plt.figure(figsize=(14.0, 9.2))
    gs = gridspec.GridSpec(2, 2, figure=fig, hspace=0.35, wspace=0.40)

    drug_colors = {
        "Cromolyn": "#C02942",
        "Atorvastatin": "#D95F02",
        "Diflunisal": "#E6AB02",
        "MCC950": "#2B5C8F",
        "Colchicine": "#7F8C8D",
        "Hydroxychloroquine": "#1B9E77",
    }

    # Panel A: Equilibrated drug concentration profiles overlaid on NLRP3 condensate
    axA = fig.add_subplot(gs[0, 0])
    axA2 = axA.twinx()
    jid_ref = df_p10c.iloc[0]["job_id"]
    L = float(cg[f"{jid_ref}__axis_len"])
    n_prof = cg[f"{jid_ref}__NLRP3_FISNA__mean_eq"]
    z = (np.arange(len(n_prof)) + 0.5) * (L / len(n_prof)) - 0.5 * L
    axA2.fill_between(z, 0, n_prof, color="#D6EAF8", alpha=0.45, label="NLRP3–FISNA Condensate")
    axA2.set_ylabel("NLRP3 Dense Core (mg/mL)", color="#2B5C8F", fontsize=8.0)
    axA2.tick_params(axis="y", colors="#2B5C8F")
    axA2.set_ylim(0, 210)
    axA2.spines["top"].set_visible(False)

    for _, row in df_p10c.iterrows():
        jid = row["job_id"]
        sp = row["drug_species"]
        dn = row["drug_name"]
        prof = cg[f"{jid}__{sp}__mean_eq"]
        q_str = "0" if abs(row["charge_Q"]) < 1e-6 else f"{row['charge_Q']:+.0f}"
        axA.plot(z, prof, color=drug_colors[dn], lw=1.9, label=f"{dn} (Q={q_str}, Kp={row['Kp_mean']:.2f})")
    axA.set_zorder(axA2.get_zorder() + 1)
    axA.patch.set_visible(False)
    axA.set_xlabel("Centered Slab Coordinate z (nm)")
    axA.set_ylabel("Drug Mass Concentration (mg/mL)")
    axA.set_title("Spatial Drug Enrichment Profiles in 60 mM NLRP3–FISNA–ASC Condensate")
    axA.set_xlim(-49.5, 49.5)
    axA.set_ylim(0, 3.45)
    axA.legend(loc="upper right", fontsize=6.6)
    panel_tag(axA, "A")

    # Panel B: Thermodynamic Rank-Order Bar Chart (Kp & dG_tr)
    axB = fig.add_subplot(gs[0, 1])
    y_pos = np.arange(len(df_p10c))
    cols = [drug_colors[d] for d in df_p10c["drug_name"]]
    bars = axB.barh(y_pos, df_p10c["Kp_mean"], xerr=df_p10c["Kp_SEM"], color=cols, edgecolor="black", lw=0.75, capsize=3.5, height=0.62, alpha=0.92)
    axB.axvline(1.0, color="black", ls="--", lw=1.1, label="Neutral Baseline (Kp = 1.0)")
    for i, (_, row) in enumerate(df_p10c.iterrows()):
        kp = row["Kp_mean"]
        sem = row["Kp_SEM"]
        dg = row["dG_tr_kcal_mol"]
        fld = row["fold_vs_HCQ"]
        axB.text(kp + sem + 0.14, i, f"Kp={kp:.2f}±{sem:.2f}  |  ΔG={dg:+.2f} kcal/mol  ({fld:.2f}× HCQ)", va="center", fontsize=6.9, fontweight="bold")
    axB.set_yticks(y_pos)
    def _q_lbl(r: pd.Series) -> str:
        qs = "0" if abs(r["charge_Q"]) < 1e-6 else f"{r['charge_Q']:+.0f}"
        nm = "HCQ (Ctrl)" if r["drug_name"] == "Hydroxychloroquine" else r["drug_name"]
        return f"{nm}\n(Q = {qs})"
    axB.set_yticklabels([_q_lbl(r) for _, r in df_p10c.iterrows()], fontweight="bold")
    axB.invert_yaxis()
    axB.set_xlim(0, 11.4)
    axB.set_xlabel(r"Equilibrium Partition Coefficient $K_p = c_{\mathrm{core}} / c_{\mathrm{dilute}}$")
    axB.set_title("Condensate Pharmacology Rank Order & Transfer Free Energy (310 K)")
    axB.legend(loc="lower right", fontsize=7.0)
    panel_tag(axB, "B")

    # Panel C: Unbiased Dilute-Flank Kinetic Influx Trajectories (0-30 ns)
    axC = fig.add_subplot(gs[1, 0])
    for _, row in df_p10c.iterrows():
        jid = row["job_id"]
        dn = row["drug_name"]
        t = cg[f"{jid}__t_ns"]
        f_t = cg[f"{jid}__drug_fmid_t"] * 100.0
        # 3-frame moving average for clean trajectory readability + raw faint trace
        axC.plot(t, f_t, color=drug_colors[dn], lw=0.6, alpha=0.28)
        kern = np.ones(3) / 3.0
        sm = np.convolve(f_t, kern, mode="same")
        sm[0], sm[-1] = f_t[0], f_t[-1]
        tau_str = f"τ={row['tau_influx_ns']:.2f} ns" if row["charge_Q"] < 0 else "flat/excluded"
        axC.plot(t, sm, color=drug_colors[dn], lw=1.9, label=f"{dn} ({tau_str})")
    axC.axhline(40.0, color="#555555", ls=":", lw=1.0, label="Uniform Distribution (40% vol)")
    axC.axvspan(15.0, 30.0, color="#E8F5E9", alpha=0.40, zorder=0)
    axC.axvline(15.0, color="#2E7D32", ls=":", lw=1.0)
    axC.set_xlabel("CG Simulation Time from Dilute-Flank Start (ns)")
    axC.set_ylabel("Drug Mass Fraction in Central 40% Slab (%)")
    axC.set_title("Unbiased Kinetic Influx & Equilibrium Plateau (All Probes Start Outside Slab)")
    axC.set_xlim(0, 30)
    axC.set_ylim(18, 86)
    axC.legend(loc="lower right", ncol=2, fontsize=6.5)
    panel_tag(axC, "C")

    # Panel D: Quantitative Structure-Partitioning Map (dG_tr vs Charge Q & Stickiness lambda)
    axD = fig.add_subplot(gs[1, 1])
    axD.axhline(0.0, color="black", ls="--", lw=1.0)
    axD.axvline(0.0, color="#888888", ls=":", lw=0.9)
    # Slight visual x-offset for overlapping Diflunisal / MCC950 at Q=-1
    x_plot = df_p10c["charge_Q"].to_numpy(dtype=float).copy()
    for i, dn in enumerate(df_p10c["drug_name"]):
        if dn == "Diflunisal":
            x_plot[i] -= 0.045
        elif dn == "MCC950":
            x_plot[i] += 0.045
    sc = axD.scatter(
        x_plot, df_p10c["dG_tr_kcal_mol"],
        s=df_p10c["mw_da"] * 0.42, c=df_p10c["lambda_bead"],
        cmap="viridis", vmin=0.62, vmax=0.88, edgecolors="black", lw=1.1, zorder=5,
    )
    axD.errorbar(x_plot, df_p10c["dG_tr_kcal_mol"], yerr=df_p10c["dG_tr_SEM"], fmt="none", ecolor="black", elinewidth=0.9, capsize=3, zorder=4)
    # Linear fit dG vs Q
    slope, intercept = np.polyfit(df_p10c["charge_Q"], df_p10c["dG_tr_kcal_mol"], 1)
    q_line = np.linspace(-2.2, 1.2, 50)
    axD.plot(q_line, slope * q_line + intercept, color="#C02942", ls="-.", lw=1.2, alpha=0.75,
             label=f"Electrostatic trend: {slope:+.2f} kcal/mol per e")
    lbl_pos = {
        "Cromolyn": (0.18, 0.02),
        "Atorvastatin": (0.20, -0.05),
        "Diflunisal": (-0.82, -0.14),
        "MCC950": (0.22, 0.07),
        "Colchicine": (-0.65, 0.14),
        "Hydroxychloroquine": (-0.95, 0.14),
    }
    for i, (_, row) in enumerate(df_p10c.iterrows()):
        dn = row["drug_name"]
        dx, dy = lbl_pos[dn]
        axD.annotate(f"{dn}\n(r={row['r_Drug_NLRP3']:+.2f})", xy=(x_plot[i], row["dG_tr_kcal_mol"]),
                     xytext=(x_plot[i] + dx, row["dG_tr_kcal_mol"] + dy), fontsize=6.9, fontweight="bold",
                     arrowprops=dict(arrowstyle="-", color="#666666", lw=0.6))
    cbar = fig.colorbar(sc, ax=axD, pad=0.02)
    cbar.set_label(r"Bead Aromatic/Hydrophobic Stickiness $\lambda$", fontsize=7.6)
    axD.set_xlabel("Physiological Drug Net Charge Q at pH 7.2 (e)")
    axD.set_ylabel(r"Condensate Transfer Free Energy $\Delta G_{\mathrm{tr}}$ (kcal/mol)")
    axD.set_title("Dual Electrostatic (Q < 0) + Lipophilic/Aromatic (λ) Pharmacophore")
    axD.set_xlim(-2.35, 1.35)
    axD.set_ylim(-1.35, 0.30)
    axD.legend(loc="lower right", fontsize=7.0)
    panel_tag(axD, "D")

    fig.suptitle("Sim_P10 Suite P10C: Small-Molecule c-Mod Partitioning Thermodynamics & Unbiased Kinetics in NLRP3 Condensates", fontsize=11.3, fontweight="bold", y=0.98)
    save_pub_fig(fig, "Fig5_P10C_Drug_Partitioning_Thermodynamics_and_Kinetics")


# =============================================================================
# FIGURE 6: Integrated Multiscale Synthesis Heatmap & Debye-Screening Audit
# =============================================================================
def make_fig6(df_p10b_cond: pd.DataFrame, df_p10a: pd.DataFrame) -> None:
    fig = plt.figure(figsize=(13.2, 5.6))
    gs = gridspec.GridSpec(1, 2, figure=fig, wspace=0.30, width_ratios=[1.22, 1.0])

    # Panel A: Standardized Z-score Multiscale Activation Matrix (Explicit MD + CG)
    axA = fig.add_subplot(gs[0, 0])
    c_idx = df_p10b_cond.set_index("condition")
    # Build 5 conditions x 7 activation observables (oriented so positive Z = more active / open / mobile!)
    metrics_spec = [
        ("Global RMSD (7ALV)", "rmsd_eq_A_mean", +1),
        ("FISNA RMSD (134–219)", "rmsd_fisna_eq_A_mean", +1),
        ("FISNA RMSF (134–219)", "rmsf_FISNA_A_mean", +1),
        ("Arg351–Glu629 Cleft", "R351_E629_mean_A_mean", +1),
        ("Ala228–Phe575 Breach", "A228_F575_mean_A_mean", +1),
        ("NBD–HD2 Hinge Open", "d_NBD_HD2_COM_A_mean", +1),
        ("Cleft Open ≥9Å (%)", "occ_R351_E629_ge9A_pct_mean", +1),
    ]
    raw_mat = np.zeros((len(COND_ORDER), len(metrics_spec)))
    z_mat = np.zeros_like(raw_mat)
    for j, (_, col, sgn) in enumerate(metrics_spec):
        vals = np.array([float(c_idx.loc[c, col]) for c in COND_ORDER])
        raw_mat[:, j] = vals
        z_mat[:, j] = sgn * (vals - vals.mean()) / max(1e-6, vals.std(ddof=0))

    im = axA.imshow(z_mat, aspect="auto", cmap="RdBu_r", vmin=-1.8, vmax=1.8)
    axA.set_yticks(np.arange(len(COND_ORDER)))
    axA.set_yticklabels([COND_LABELS[c].replace("\n", " ") for c in COND_ORDER], fontsize=7.8, fontweight="bold")
    axA.set_xticks(np.arange(len(metrics_spec)))
    axA.set_xticklabels([m[0] for m in metrics_spec], fontsize=7.3, rotation=26, ha="right", fontweight="bold")
    for i in range(z_mat.shape[0]):
        for j in range(z_mat.shape[1]):
            val_str = f"{raw_mat[i, j]:.1f}%" if j == 6 else f"{raw_mat[i, j]:.2f}"
            axA.text(j, i, val_str, ha="center", va="center", fontsize=7.0, fontweight="bold",
                     color="white" if abs(z_mat[i, j]) > 1.05 else "black")
    cbar = fig.colorbar(im, ax=axA, fraction=0.042, pad=0.02)
    cbar.set_label("Activation Z-Score\n(Red = Open/Active, Blue = Locked)", fontsize=7.5)
    axA.set_title("Integrated 7ALV Activation Signature Across All 5 Explicit-Water States")
    panel_tag(axA, "A", x=-0.25, y=1.08)

    # Panel B: Methodological Audit — Physical Debye Screening vs CALVADOS Runner kappa
    axB = fig.add_subplot(gs[0, 1])
    r = np.linspace(0.5, 4.0, 200)
    temp_k = 310.15
    eps_r = 5321.0 / temp_k + 233.76 - 0.9297 * temp_k + 0.001417 * temp_k**2 - 8.292e-7 * temp_k**3
    bjerrum = 1.602176634e-19**2 / (4.0 * math.pi * 8.8541878128e-12 * eps_r * 1.380649e-23 * temp_k) * 1e9
    felec = 138.935458 / eps_r

    for ionic_m, col, lbl in [(0.15, PAL["WT_Rest_150mM"], "150 mM K+"), (0.06, PAL["WT_KEfflux_60mM"], "60 mM K+")]:
        k_phys = math.sqrt(8.0 * math.pi * bjerrum * ionic_m * 6.02214076e23 * 1e-24)
        k_sim = k_phys / math.sqrt(1000.0)
        u_phys = felec * (np.exp(-k_phys * r) / r - math.exp(-k_phys * 4.0) / 4.0)
        u_sim = felec * (np.exp(-k_sim * r) / r - math.exp(-k_sim * 4.0) / 4.0)
        axB.plot(r, u_phys, color=col, lw=2.1, ls="-", label=f"Physical DH {lbl} (λ_D={1/k_phys:.2f} nm)")
        ls_sim = "--" if ionic_m == 0.06 else ":"
        axB.plot(r, u_sim, color=col, lw=1.8 if ionic_m == 0.06 else 2.0, ls=ls_sim, label=f"P10A/C Runner {lbl} (λ_D,eff={1/k_sim:.1f} nm)")
    axB.annotate(
        "Audit Finding (line 338):\nExtra /1000 in k_dh collapses\n150 & 60 mM CG screening curves\n(P10B explicit KCl/PME unaffected!)",
        xy=(1.5, 0.72), xytext=(1.55, 1.55),
        fontsize=6.9, fontweight="bold", color="#7B1A2B",
        bbox=dict(boxstyle="round,pad=0.32", fc="#FFF5F5", ec="#C02942", lw=0.9),
        arrowprops=dict(arrowstyle="->", color="#C02942", lw=1.0),
    )
    axB.set_xlabel("Pairwise Bead Separation r (nm)")
    axB.set_ylabel("Unit-Charge Yukawa Potential |u_DH(r)| (kJ/mol)")
    axB.set_title("Methodological Audit: CALVADOS-2 Debye Screening vs. Exact Physics")
    axB.set_xlim(0.5, 4.0)
    axB.set_ylim(-0.05, 2.8)
    axB.legend(loc="upper right", fontsize=6.5)
    panel_tag(axB, "B", x=-0.16, y=1.08)

    fig.suptitle("Sim_P10 Synthesis: Unified Multiscale Activation Matrix & Electrostatic Screening Audit", fontsize=11.3, fontweight="bold", y=1.02)
    save_pub_fig(fig, "Fig6_Sim_P10_Integrated_Multiscale_Synthesis_and_Audit")


def main() -> None:
    print("=== Generating 6 Publication Figures (350-DPI PNG + Vector PDF, CPU-Only) ===")
    cg = np.load(CACHE_DIR / "p10_cg_analysis_cache.npz")
    md = np.load(CACHE_DIR / "p10_md_analysis_cache.npz")
    df_p10a = pd.read_csv(TABLES_DIR / "Table_S1_P10A_CALVADOS_Thermodynamics_Convergence.csv")
    df_hyst = pd.read_csv(TABLES_DIR / "Table_S2_P10A_Slab_vs_Dispersed_Hysteresis.csv")
    df_p10b_jobs = pd.read_csv(TABLES_DIR / "Table_S3_P10B_ExplicitMD_PerJob_Metrics.csv")
    df_p10b_cond = pd.read_csv(TABLES_DIR / "Table_S4_P10B_ExplicitMD_Condition_Summary.csv")
    df_p10b_stats = pd.read_csv(TABLES_DIR / "Table_S5_P10B_ExplicitMD_Inferential_Stats.csv")
    df_rmsf = pd.read_csv(TABLES_DIR / "Table_S6_P10B_PerResidue_RMSF_472res.csv")
    df_p10c = pd.read_csv(TABLES_DIR / "Table_S8_P10C_Drug_Partitioning_Thermodynamics.csv")

    make_fig1(cg, df_p10a, df_hyst)
    make_fig2(cg, df_p10a)
    make_fig3(md, df_p10b_jobs, df_rmsf)
    make_fig4(md, df_p10b_jobs, df_p10b_stats)
    make_fig5(cg, df_p10c)
    make_fig6(df_p10b_cond, df_p10a)
    print("=== All 6 Publication Figures Generated Successfully ===")


if __name__ == "__main__":
    main()
