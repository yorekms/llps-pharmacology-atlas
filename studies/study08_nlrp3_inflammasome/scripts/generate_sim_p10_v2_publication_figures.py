#!/usr/bin/env python3
r"""CPU-Only 350-DPI Publication Figure Generator for Sim_P10 (Final v2):
  - Suite P10A (22 k_dh-corrected CG jobs incl. 4 pure FISNA-IDR 94-220 jobs)
  - Suite P10B (15 pooled uniform n=3 explicit-water 7ALV MD jobs = 225.0 ns)
  - Suite P10C ( 6 k_dh-corrected drug partitioning & active condensate fluidization jobs)
  - Methodological Audit comparing pre-fix v1 vs physical v2 Debye-Huckel screening

Generates 6 multi-panel 350-DPI PNG + editable vector PDF figures in:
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
import numpy as np
import pandas as pd

OUT_ROOT = Path(r"Z:\Matt\Sim_P10_NLRP3_Inflammasome_Analysis")
TABLES_DIR = OUT_ROOT / "03_Master_Tables_and_Statistics"
CACHE_DIR = TABLES_DIR / "cached_arrays"
FIG_DIR = OUT_ROOT / "02_Publication_Figures_350DPI"
FIG_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "DejaVu Sans", "Helvetica"],
    "font.size": 8.5,
    "axes.titlesize": 9.4,
    "axes.titleweight": "bold",
    "axes.labelsize": 8.7,
    "axes.labelweight": "bold",
    "xtick.labelsize": 7.7,
    "ytick.labelsize": 7.7,
    "legend.fontsize": 7.2,
    "legend.frameon": True,
    "legend.framealpha": 0.92,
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

PAL = {
    "WT_Rest_150mM": "#2B5C8F",
    "WT_KEfflux_60mM": "#D95F02",
    "CAPS_R262W_150mM": "#C02942",
    "CAPS_D305N_150mM": "#8E44AD",
    "PKA_S295E_60mM": "#1B9E77",
    "Mid_100mM": "#5A9BD5",
    "Poly10Q": "#7F8C8D",
    "JNK1": "#E6AB02",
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
    "CAPS_R262W_150mM": "CAPS R262W 150 mM (n=3)",
    "CAPS_D305N_150mM": "CAPS D305N 150 mM (n=3)",
    "PKA_S295E_60mM": "PKA S295E 60 mM (n=3)",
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
# FIGURE 1: P10A Physical K+-Efflux Phase Ignition (1-220 & Pure FISNA-IDR 94-220)
# =============================================================================
def make_fig1(cg: np.lib.npyio.NpzFile, df_p10a: pd.DataFrame, df_hyst: pd.DataFrame) -> None:
    fig = plt.figure(figsize=(13.6, 9.4))
    gs = gridspec.GridSpec(2, 2, figure=fig, hspace=0.35, wspace=0.28)
    idx_a = df_p10a.set_index("job_id")

    # Panel A: 3D NLRP3(1-220) physical 150 -> 100 -> 60 mM density profiles (slab & disp)
    axA = fig.add_subplot(gs[0, 0])
    for lbl, js, jd, col in [
        ("150 mM Rest (λ=0.78 nm)", "P10A_01_NLRP3_ASC_NEK7_Rest150mM_slab", "P10A_02_NLRP3_ASC_NEK7_Rest150mM_disp", PAL["WT_Rest_150mM"]),
        ("100 mM Mid (λ=0.95 nm)", "P10A_03_NLRP3_ASC_NEK7_Mid100mM_slab", "P10A_04_NLRP3_ASC_NEK7_Mid100mM_disp", PAL["Mid_100mM"]),
        ("60 mM K+-Efflux (λ=1.23 nm)", "P10A_05_NLRP3_ASC_NEK7_KEfflux60mM_slab", "P10A_06_NLRP3_ASC_NEK7_KEfflux60mM_disp", PAL["WT_KEfflux_60mM"]),
    ]:
        L = float(cg[f"{js}__axis_len"])
        ms = cg[f"{js}__NLRP3_FISNA__mean_eq"]
        ss = cg[f"{js}__NLRP3_FISNA__std_eq"]
        md = cg[f"{jd}__NLRP3_FISNA__mean_eq"]
        z = (np.arange(len(ms)) + 0.5) * (L / len(ms)) - 0.5 * L
        axA.plot(z, ms, color=col, lw=1.9, label=f"{lbl} (slab)")
        axA.fill_between(z, np.maximum(0, ms - ss), ms + ss, color=col, alpha=0.12)
        axA.plot(z, md, color=col, lw=1.35, ls="--", alpha=0.88, label=f"{lbl} (disp)")
    axA.annotate(
        "True K+-Efflux Ignition:\nc_dil: 22.8 → 0.00 mg/mL (>500×)\nf_core40: 0.59 → 0.99 (3.3% hyst)",
        xy=(-30, 22.8), xytext=(-41.0, 128),
        fontsize=6.9, fontweight="bold", color="#9C4100",
        bbox=dict(boxstyle="round,pad=0.3", fc="#FFF8F0", ec="#D95F02", lw=0.9),
        arrowprops=dict(arrowstyle="->", color="#D95F02", lw=1.1),
    )
    axA.set_xlabel("Centered Slab Coordinate z (nm)")
    axA.set_ylabel("NLRP3(1–220) Density (mg/mL)")
    axA.set_title("Physical Debye-Length Titration: 150 → 100 → 60 mM K+ Ignition")
    axA.set_xlim(-42.5, 42.5)
    axA.set_ylim(-5, 185)
    axA.legend(ncol=1, fontsize=6.4, loc="upper right")
    panel_tag(axA, "A")

    # Panel B: Pure disordered FISNA-IDR(94-220) (PYD 1-93 removed!) 150 vs 60 mM profiles + ASC inset
    axB = fig.add_subplot(gs[0, 1])
    for lbl, jid, col, ls in [
        ("FISNA-IDR(94–220) 150 mM (slab)", "P10A_19_FISNA_IDR_94_220_ASC_Rest150mM_slab", PAL["WT_Rest_150mM"], "-"),
        ("FISNA-IDR(94–220) 150 mM (disp)", "P10A_20_FISNA_IDR_94_220_ASC_Rest150mM_disp", PAL["WT_Rest_150mM"], "--"),
        ("FISNA-IDR(94–220) 60 mM (slab)", "P10A_21_FISNA_IDR_94_220_ASC_KEfflux60mM_slab", PAL["CAPS_R262W_150mM"], "-"),
        ("FISNA-IDR(94–220) 60 mM (disp)", "P10A_22_FISNA_IDR_94_220_ASC_KEfflux60mM_disp", PAL["CAPS_R262W_150mM"], "--"),
    ]:
        L = float(cg[f"{jid}__axis_len"])
        m = cg[f"{jid}__NLRP3_FISNA__mean_eq"]
        z = (np.arange(len(m)) + 0.5) * (L / len(m)) - 0.5 * L
        axB.plot(z, m, color=col, lw=1.8 if ls == "-" else 1.4, ls=ls, label=lbl)
    ax_in = axB.inset_axes([0.62, 0.44, 0.35, 0.44])
    ax_in.set_facecolor("white")
    ax_in.set_zorder(6)
    vals_in = [
        float(idx_a.loc["P10A_19_FISNA_IDR_94_220_ASC_Rest150mM_slab", "ASC_Kp_clipped"]),
        float(idx_a.loc["P10A_20_FISNA_IDR_94_220_ASC_Rest150mM_disp", "ASC_Kp_clipped"]),
        float(idx_a.loc["P10A_21_FISNA_IDR_94_220_ASC_KEfflux60mM_slab", "ASC_Kp_clipped"]),
        float(idx_a.loc["P10A_22_FISNA_IDR_94_220_ASC_KEfflux60mM_disp", "ASC_Kp_clipped"]),
    ]
    ax_in.bar([0, 1, 2, 3], vals_in, color=[PAL["WT_Rest_150mM"], "#6BAED6", PAL["CAPS_R262W_150mM"], "#F1948A"], edgecolor="black", lw=0.6)
    ax_in.set_xticks([0, 1, 2, 3])
    ax_in.set_xticklabels(["150\nslab", "150\ndisp", "60\nslab", "60\ndisp"], fontsize=6.0)
    ax_in.set_ylabel(r"$K_{p,\mathrm{ASC}}$", fontsize=6.8)
    ax_in.set_title("ASC Ignition (1.7% hyst!)", fontsize=6.6, fontweight="bold")
    for ki, v in enumerate(vals_in):
        ax_in.text(ki, v + 0.15, f"{v:.1f}", ha="center", va="bottom", fontsize=6.0, fontweight="bold")
    ax_in.set_ylim(0, 6.2)
    axB.set_xlabel("Centered Slab Coordinate z (nm)")
    axB.set_ylabel("Pure FISNA-IDR(94–220) Density (mg/mL)")
    axB.set_title("PYD-Free Pure FISNA-IDR(94–220): Autonomous K+-Efflux Switch")
    axB.set_xlim(-42.5, 42.5)
    axB.set_ylim(-4, 132)
    axB.legend(loc="upper left", fontsize=6.4)
    panel_tag(axB, "B")

    # Panel C: Bidirectional Hysteresis across key ignited & control pairs (f_core40 & ASC Kp)
    axC = fig.add_subplot(gs[1, 0])
    pair_short = [
        "3D WT(1–220) 60 mM",
        "Pure FISNA-IDR 60 mM",
        "3D WT(1–220) 100 mM",
        "2D-dTGN 60 mM",
        "2D-dTGN 150 mM",
        "3D CAPS(1–320) 150 mM",
        "3D Poly10Q 60 mM",
        "3D WT(1–220) 150 mM",
    ]
    row_order = [2, 8, 1, 4, 3, 6, 5, 0]
    sub_h = df_hyst.iloc[row_order]
    y_pos = np.arange(len(pair_short))
    h = 0.36
    b1 = axC.barh(y_pos - h / 2, sub_h["hyst_f_core40_pct"], height=h, color="#2B5C8F", label=r"$f_{\mathrm{core40}}$ Hysteresis (%)")
    b2 = axC.barh(y_pos + h / 2, np.minimum(45.0, sub_h["hyst_ASC_Kp_pct"]), height=h, color="#D95F02", alpha=0.85, label=r"$K_{p,\mathrm{ASC}}$ Hysteresis (%)")
    axC.axvline(15.0, color="#C02942", ls="--", lw=1.2, label="15% Falsifier Threshold")
    for bar in b1:
        w = bar.get_width()
        axC.text(w + 0.6, bar.get_y() + bar.get_height() / 2, f"{w:.1f}%", va="center", fontsize=6.6, color="#1A3B5D", fontweight="bold")
    for bar, raw_v in zip(b2, sub_h["hyst_ASC_Kp_pct"]):
        w = bar.get_width()
        txt = f"{raw_v:.1f}%" if raw_v <= 45 else f"{raw_v:.0f}% (off-scale)"
        axC.text(w + 0.6, bar.get_y() + bar.get_height() / 2, txt, va="center", fontsize=6.4, color="#9C4100")
    axC.set_yticks(y_pos)
    axC.set_yticklabels(pair_short, fontsize=7.3)
    axC.invert_yaxis()
    axC.set_xlim(0, 62)
    axC.set_xlabel("Slab vs. Dispersed Relative Hysteresis (%)")
    axC.set_title("Bidirectional Hysteresis: Tightest Convergence in Ignited 60 mM States")
    axC.legend(loc="upper right", fontsize=6.7)
    panel_tag(axC, "C")

    # Panel D: Space-time kymographs (WT 150 slab, WT 60 disp, FISNA-IDR 60 disp)
    gsD = gridspec.GridSpecFromSubplotSpec(1, 3, subplot_spec=gs[1, 1], wspace=0.10)
    kymo_specs = [
        ("WT(1–220) 150 mM\n(Slab Dissolves)", "P10A_01_NLRP3_ASC_NEK7_Rest150mM_slab"),
        ("WT(1–220) 60 mM\n(Disp Nucleates!)", "P10A_06_NLRP3_ASC_NEK7_KEfflux60mM_disp"),
        ("FISNA-IDR 60 mM\n(Disp Nucleates!)", "P10A_22_FISNA_IDR_94_220_ASC_KEfflux60mM_disp"),
    ]
    im_ref = None
    for idx, (ttl, jid) in enumerate(kymo_specs):
        axk = fig.add_subplot(gsD[0, idx])
        hm = cg[f"{jid}__NLRP3_heatmap"]
        L = float(cg[f"{jid}__axis_len"])
        im_ref = axk.imshow(
            hm.T, aspect="auto", origin="lower", cmap="inferno",
            extent=[0.0, 30.0, -0.5 * L, 0.5 * L], vmin=0.0, vmax=160.0,
        )
        axk.set_title(ttl, fontsize=7.7, fontweight="bold")
        axk.set_xlabel("Time (ns)", fontsize=7.6)
        if idx == 0:
            axk.set_ylabel("Centered z (nm)", fontsize=8.3)
            panel_tag(axk, "D", x=-0.38, y=1.10)
        else:
            axk.set_yticklabels([])
        axk.axvline(15.0, color="cyan", ls=":", lw=0.9, alpha=0.85)
    cbar = fig.colorbar(im_ref, ax=fig.axes[-3:], fraction=0.04, pad=0.03)
    cbar.set_label("NLRP3 Density (mg/mL)", fontsize=7.5)

    fig.suptitle("Sim_P10 (v2 Physical k_dh): K+-Efflux Phase Ignition of NLRP3(1–220) & Pure FISNA-IDR(94–220)", fontsize=11.4, fontweight="bold", y=0.98)
    save_pub_fig(fig, "Fig1_P10A_Thermodynamic_Convergence_and_Hysteresis")


# =============================================================================
# FIGURE 2: P10A Biological Switches (ASC/NEK7 Ignition, Poly10Q, JNK1, PKA, CAPS)
# =============================================================================
def make_fig2(cg: np.lib.npyio.NpzFile, df_p10a: pd.DataFrame) -> None:
    fig = plt.figure(figsize=(13.6, 9.4))
    gs = gridspec.GridSpec(2, 2, figure=fig, hspace=0.36, wspace=0.28)
    idx_a = df_p10a.set_index("job_id")

    # Panel A: Unclipped c_dil_raw (c_sat proxy) across all 3D biological switches!
    axA = fig.add_subplot(gs[0, 0])
    sw_defs = [
        ("WT 1–220\n150 mM", ["P10A_01_NLRP3_ASC_NEK7_Rest150mM_slab", "P10A_02_NLRP3_ASC_NEK7_Rest150mM_disp"], PAL["WT_Rest_150mM"]),
        ("WT 1–220\n100 mM", ["P10A_03_NLRP3_ASC_NEK7_Mid100mM_slab", "P10A_04_NLRP3_ASC_NEK7_Mid100mM_disp"], PAL["Mid_100mM"]),
        ("WT 1–220\n60 mM K+", ["P10A_05_NLRP3_ASC_NEK7_KEfflux60mM_slab", "P10A_06_NLRP3_ASC_NEK7_KEfflux60mM_disp"], PAL["WT_KEfflux_60mM"]),
        ("Poly10Q\n60 mM", ["P10A_11_KillSwitch_Polybasic10Q_KEfflux60mM_slab", "P10A_12_KillSwitch_Polybasic10Q_KEfflux60mM_disp"], PAL["Poly10Q"]),
        ("JNK1 pS198\n150 mM", ["P10A_13_JNK1_Primed_pS198_Rest150mM_slab"], PAL["JNK1"]),
        ("FISNA-IDR\n150 mM", ["P10A_19_FISNA_IDR_94_220_ASC_Rest150mM_slab", "P10A_20_FISNA_IDR_94_220_ASC_Rest150mM_disp"], "#5499C7"),
        ("FISNA-IDR\n60 mM K+", ["P10A_21_FISNA_IDR_94_220_ASC_KEfflux60mM_slab", "P10A_22_FISNA_IDR_94_220_ASC_KEfflux60mM_disp"], PAL["CAPS_R262W_150mM"]),
    ]
    xs = np.arange(len(sw_defs))
    ms_d = [np.mean([float(idx_a.loc[j, "NLRP3_c_dil_raw_mg_mL"]) for j in jl]) for _, jl, _ in sw_defs]
    axA.bar(xs, ms_d, color=[c for _, _, c in sw_defs], edgecolor="black", lw=0.75, width=0.66, alpha=0.90)
    for i, (_, jl, _) in enumerate(sw_defs):
        pts = [float(idx_a.loc[j, "NLRP3_c_dil_raw_mg_mL"]) for j in jl]
        axA.scatter(np.full(len(pts), i), pts, color="white", edgecolor="black", s=26, zorder=5)
        axA.text(i, max(pts) + 0.65, f"{ms_d[i]:.2f}" if ms_d[i] < 1 else f"{ms_d[i]:.1f}", ha="center", va="bottom", fontsize=6.7, fontweight="bold")
    axA.annotate("Poly10Q Kill-Switch:\nc_dil explodes ~280×\n(0.01 → 3.67 mg/mL)", xy=(3, 4.2), xytext=(2.2, 16.5),
                 fontsize=6.8, fontweight="bold", color="#4D5656",
                 bbox=dict(boxstyle="round,pad=0.25", fc="#F4F6F6", ec="#7F8C8D"),
                 arrowprops=dict(arrowstyle="->", color="#555555", lw=1.0))
    axA.set_xticks(xs)
    axA.set_xticklabels([s[0] for s in sw_defs], fontsize=6.9)
    axA.set_ylabel(r"Unclipped Dilute Saturation $c_{\mathrm{dil,raw}}$ (mg/mL)")
    axA.set_title("True Saturation Concentration Shift Across K+ Efflux, Kill-Switch & Priming")
    axA.set_ylim(0, 26.8)
    panel_tag(axA, "A")

    # Panel B: ASC Client Partitioning (Kp_ASC) — THE HEADLINE SIGNAL!
    axB = fig.add_subplot(gs[0, 1])
    asc_defs = [
        ("WT 1–220\n150 mM", ["P10A_01_NLRP3_ASC_NEK7_Rest150mM_slab", "P10A_02_NLRP3_ASC_NEK7_Rest150mM_disp"], PAL["WT_Rest_150mM"]),
        ("WT 1–220\n100 mM", ["P10A_03_NLRP3_ASC_NEK7_Mid100mM_slab", "P10A_04_NLRP3_ASC_NEK7_Mid100mM_disp"], PAL["Mid_100mM"]),
        ("WT 1–220\n60 mM K+", ["P10A_05_NLRP3_ASC_NEK7_KEfflux60mM_slab", "P10A_06_NLRP3_ASC_NEK7_KEfflux60mM_disp"], PAL["WT_KEfflux_60mM"]),
        ("FISNA-IDR\n150 mM", ["P10A_19_FISNA_IDR_94_220_ASC_Rest150mM_slab", "P10A_20_FISNA_IDR_94_220_ASC_Rest150mM_disp"], "#5499C7"),
        ("FISNA-IDR\n60 mM K+", ["P10A_21_FISNA_IDR_94_220_ASC_KEfflux60mM_slab", "P10A_22_FISNA_IDR_94_220_ASC_KEfflux60mM_disp"], "#E74C3C"),
        ("JNK1 pS198\n150 mM", ["P10A_13_JNK1_Primed_pS198_Rest150mM_slab"], PAL["JNK1"]),
        ("CAPS 1–320\n150 mM", ["P10A_17_NLRP3_1_320_CAPS_R262W_D305N_Rest150mM_slab", "P10A_18_NLRP3_1_320_CAPS_R262W_D305N_Rest150mM_disp"], PAL["CAPS_R262W_150mM"]),
        ("WT 1–320\n60 mM K+", ["P10A_15_NLRP3_1_320_WT_KEfflux60mM_slab"], "#34495E"),
        ("PKA Brake\n60 mM", ["P10A_16_NLRP3_1_320_PKA_pS295_Brake_60mM_slab"], PAL["PKA_S295E_60mM"]),
    ]
    xb = np.arange(len(asc_defs))
    ms_a = [np.mean([float(idx_a.loc[j, "ASC_Kp_clipped"]) for j in jl]) for _, jl, _ in asc_defs]
    axB.bar(xb, ms_a, color=[c for _, _, c in asc_defs], edgecolor="black", lw=0.72, width=0.66, alpha=0.92)
    axB.axhline(1.0, color="black", ls=":", lw=0.9)
    for i, (_, jl, _) in enumerate(asc_defs):
        pts = [float(idx_a.loc[j, "ASC_Kp_clipped"]) for j in jl]
        axB.scatter(np.full(len(pts), i), pts, color="white", edgecolor="black", s=22, zorder=5)
        axB.text(i, max(pts) + 0.35, f"{ms_a[i]:.1f}×", ha="center", va="bottom", fontsize=6.5, fontweight="bold")
    axB.annotate("PKA pS295 Brake:\n-54% ASC (16.2→7.4×)\n& -356× NEK7!", xy=(8, 8.2), xytext=(5.5, 13.5),
                 fontsize=6.7, fontweight="bold", color="#117864",
                 bbox=dict(boxstyle="round,pad=0.25", fc="#E8F8F5", ec="#1B9E77"),
                 arrowprops=dict(arrowstyle="->", color="#1B9E77", lw=1.1))
    axB.set_xticks(xb)
    axB.set_xticklabels([s[0] for s in asc_defs], fontsize=6.4)
    axB.set_ylabel(r"ASC Client Partition Coefficient $K_{p,\mathrm{ASC}}$")
    axB.set_title("ASC Client Recruitment Switch Across K+ Efflux, Priming, CAPS & PKA")
    axB.set_ylim(0, 18.5)
    panel_tag(axB, "B")

    # Panel C: NEK7 Recruitment Switch (log10 Kp_NEK7) showing excluded (<1) -> ignited (>100x) -> PKA brake!
    axC = fig.add_subplot(gs[1, 0])
    nek_defs = [
        ("WT 1–220\n150 mM", ["P10A_01_NLRP3_ASC_NEK7_Rest150mM_slab", "P10A_02_NLRP3_ASC_NEK7_Rest150mM_disp"], PAL["WT_Rest_150mM"]),
        ("WT 1–220\n100 mM", ["P10A_03_NLRP3_ASC_NEK7_Mid100mM_slab", "P10A_04_NLRP3_ASC_NEK7_Mid100mM_disp"], PAL["Mid_100mM"]),
        ("WT 1–220\n60 mM K+", ["P10A_05_NLRP3_ASC_NEK7_KEfflux60mM_slab", "P10A_06_NLRP3_ASC_NEK7_KEfflux60mM_disp"], PAL["WT_KEfflux_60mM"]),
        ("FISNA-IDR\n150 mM", ["P10A_19_FISNA_IDR_94_220_ASC_Rest150mM_slab", "P10A_20_FISNA_IDR_94_220_ASC_Rest150mM_disp"], "#5499C7"),
        ("FISNA-IDR\n60 mM K+", ["P10A_21_FISNA_IDR_94_220_ASC_KEfflux60mM_slab", "P10A_22_FISNA_IDR_94_220_ASC_KEfflux60mM_disp"], "#E74C3C"),
        ("JNK1 pS198\n150 mM", ["P10A_13_JNK1_Primed_pS198_Rest150mM_slab"], PAL["JNK1"]),
        ("CAPS 1–320\n150 mM", ["P10A_17_NLRP3_1_320_CAPS_R262W_D305N_Rest150mM_slab", "P10A_18_NLRP3_1_320_CAPS_R262W_D305N_Rest150mM_disp"], PAL["CAPS_R262W_150mM"]),
        ("WT 1–320\n60 mM K+", ["P10A_15_NLRP3_1_320_WT_KEfflux60mM_slab"], "#34495E"),
        ("PKA Brake\n60 mM", ["P10A_16_NLRP3_1_320_PKA_pS295_Brake_60mM_slab"], PAL["PKA_S295E_60mM"]),
    ]
    xc = np.arange(len(nek_defs))
    ms_n = [np.mean([math.log10(max(0.1, float(idx_a.loc[j, "NEK7_Kp_clipped"]))) for j in jl]) for _, jl, _ in nek_defs]
    axC.axhline(0.0, color="black", ls="--", lw=1.0, label="Exclusion Boundary (Kp = 1.0)")
    axC.axhspan(-0.88, 0.0, color="#FDEDEC", alpha=0.45, zorder=0)
    axC.bar(xc, ms_n, color=[c for _, _, c in nek_defs], edgecolor="black", lw=0.72, width=0.66, alpha=0.90)
    for i, (_, jl, _) in enumerate(nek_defs):
        pts = [math.log10(max(0.1, float(idx_a.loc[j, "NEK7_Kp_clipped"]))) for j in jl]
        axC.scatter(np.full(len(pts), i), pts, color="white", edgecolor="black", s=22, zorder=5)
        raw_m = np.mean([float(idx_a.loc[j, "NEK7_Kp_clipped"]) for j in jl])
        yt = max(pts) + 0.08 if ms_n[i] >= 0 else min(pts) - 0.12
        axC.text(i, yt, f"{raw_m:.1f}×" if raw_m < 100 else f"{raw_m:.0f}×", ha="center", va="bottom" if ms_n[i] >= 0 else "top", fontsize=6.4, fontweight="bold")
    axC.text(4.8, -0.78, "NEK7 Excluded at Resting 150 mM", fontsize=6.7, color="#922B21", fontweight="bold")
    axC.set_xticks(xc)
    axC.set_xticklabels([s[0] for s in nek_defs], fontsize=6.4)
    axC.set_ylabel(r"NEK7 Recruitment $\log_{10}(K_{p,\mathrm{NEK7}})$")
    axC.set_title("NEK7 Co-Activator Switching: Excluded at 150 mM → Ignited at 60 mM / CAPS")
    axC.set_ylim(-0.88, 3.85)
    panel_tag(axC, "C")

    # Panel D: Extended NLRP3(1-320) spatial profiles (WT 60 mM vs PKA Brake 60 mM vs CAPS 150 mM)
    axD = fig.add_subplot(gs[1, 1])
    for lbl, jid, col, ls in [
        ("WT 1–320 (60 mM): NLRP3", "P10A_15_NLRP3_1_320_WT_KEfflux60mM_slab", "#34495E", "-"),
        ("WT 1–320 (60 mM): ASC", "P10A_15_NLRP3_1_320_WT_KEfflux60mM_slab", "#5D6D7E", ":"),
        ("PKA pS295 Brake (60 mM): NLRP3", "P10A_16_NLRP3_1_320_PKA_pS295_Brake_60mM_slab", PAL["PKA_S295E_60mM"], "-"),
        ("PKA pS295 Brake (60 mM): ASC", "P10A_16_NLRP3_1_320_PKA_pS295_Brake_60mM_slab", "#52BE80", ":"),
        ("CAPS R262W/D305N (150 mM): NLRP3", "P10A_18_NLRP3_1_320_CAPS_R262W_D305N_Rest150mM_disp", PAL["CAPS_R262W_150mM"], "-"),
    ]:
        L = float(cg[f"{jid}__axis_len"])
        sp = "ASC_PYCARD" if ": ASC" in lbl else "NLRP3_FISNA"
        p = cg[f"{jid}__{sp}__mean_eq"]
        z = (np.arange(len(p)) + 0.5) * (L / len(p)) - 0.5 * L
        axD.plot(z, p, color=col, lw=1.9 if ls == "-" else 1.5, ls=ls, label=lbl)
    axD.annotate("PKA pS295 compacts NLRP3\nbut expels ASC (r: 0.90→0.67)\n& NEK7 (2456→6.9×)", xy=(16, 10), xytext=(15.5, 130),
                 fontsize=6.8, fontweight="bold", color="#117864",
                 bbox=dict(boxstyle="round,pad=0.28", fc="#E8F8F5", ec="#1B9E77"),
                 arrowprops=dict(arrowstyle="->", color="#1B9E77", lw=1.0))
    axD.set_xlabel("Centered Slab Coordinate z (nm)")
    axD.set_ylabel("Mass Concentration (mg/mL)")
    axD.set_title("Extended NLRP3(1–320): CAPS Rest Assembly vs. PKA Client Expulsion")
    axD.set_xlim(-45, 45)
    axD.set_ylim(-5, 260)
    axD.legend(loc="upper left", fontsize=6.4)
    panel_tag(axD, "D")

    fig.suptitle("Sim_P10 (v2 Physical k_dh): ASC & NEK7 Recruitment, Polybasic Kill-Switch, JNK1 Priming, PKA Brake & CAPS", fontsize=11.1, fontweight="bold", y=0.98)
    save_pub_fig(fig, "Fig2_P10A_dTGN_Palmitoylation_Polybasic_PKA_CAPS_Switches")


# =============================================================================
# FIGURE 3: Pooled Uniform n=3 Suite P10B (225.0 ns) Convergence & RMSF Atlas
# =============================================================================
def make_fig3(md: np.lib.npyio.NpzFile, df_jobs: pd.DataFrame, df_rmsf: pd.DataFrame) -> None:
    fig = plt.figure(figsize=(13.6, 9.6))
    gs = gridspec.GridSpec(2, 2, figure=fig, hspace=0.36, wspace=0.25)

    # Panel A: Unwrapped C-alpha RMSD (0-15 ns, uniform n=3 across ALL 5 states)
    axA = fig.add_subplot(gs[0, 0])
    for cond in COND_ORDER:
        jids = df_jobs[df_jobs["condition"] == cond]["job_id"].tolist()
        t = md[f"{jids[0]}__t_ns"]
        mat = np.vstack([md[f"{j}__rmsd_t"] for j in jids])
        m = mat.mean(axis=0)
        sem = mat.std(axis=0, ddof=1) / math.sqrt(len(jids))
        for row in mat:
            axA.plot(t, row, color=PAL[cond], lw=0.55, alpha=0.25)
        axA.plot(t, m, color=PAL[cond], lw=1.9, label=COND_SHORT[cond])
        axA.fill_between(t, m - sem, m + sem, color=PAL[cond], alpha=0.16)
    axA.axvline(3.75, color="#555555", ls="--", lw=1.0)
    axA.axvspan(3.75, 15.0, color="#F7F9F9", alpha=0.6, zorder=0)
    axA.text(4.0, 2.66, "Uniform n=3 Replicate Welch p vs. WT 150 mM:\nWT 60 mM: p=0.031 | R262W: p=0.0095 | D305N: p=0.048", fontsize=6.7, color="#222222", fontweight="bold", va="top")
    axA.set_xlabel("Explicit-Water MD Production Time (ns)")
    axA.set_ylabel(r"Unwrapped C$\alpha$ RMSD ($\mathrm{\AA}$)")
    axA.set_title("225 ns Explicit-Water 7ALV Convergence (15 × 15 ns, Uniform n=3)")
    axA.set_xlim(0, 15.0)
    axA.set_ylim(0.6, 2.75)
    axA.legend(loc="lower right", fontsize=6.7)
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
            y_val = max(float(df_rmsf.loc[df_rmsf["resid"] == site, "WT_KEfflux_60mM_mean_A"].iloc[0]),
                        float(df_rmsf.loc[df_rmsf["resid"] == site, "CAPS_R262W_150mM_mean_A"].iloc[0]))
            axB.text(site + 3, min(3.15, y_val + 0.05), slbl, fontsize=6.7, fontweight="bold", color="#C02942")
    axB.set_xlabel("Human NLRP3 Residue Index (PDB: 7ALV, 134–676)")
    axB.set_ylabel(r"Per-Residue C$\alpha$ RMSF ($\mathrm{\AA}$)")
    axB.set_title("Full-Length NACHT+FISNA Residue Flexibility Profile (Uniform n=3)")
    axB.set_xlim(130, 680)
    axB.set_ylim(0.25, 3.45)
    axB.legend(loc="upper center", bbox_to_anchor=(0.55, 0.90), ncol=2, fontsize=6.5)
    panel_tag(axB, "B")

    # Panel C: Delta-RMSF zoomed on FISNA (134-219) + Hotspot heatmap
    gsC = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs[1, 0], wspace=0.18, width_ratios=[1.15, 1.0])
    axC1 = fig.add_subplot(gsC[0, 0])
    sub_f = df_rmsf[df_rmsf["domain"] == "FISNA"]
    rf = sub_f["resid"].to_numpy()
    axC1.axhline(0.0, color="black", lw=0.8)
    axC1.plot(rf, sub_f["dRMSF_KEfflux_minus_WT150"], color=PAL["WT_KEfflux_60mM"], lw=1.6, marker="o", ms=2.5, label="WT 60 mM − WT 150")
    axC1.plot(rf, sub_f["dRMSF_R262W_minus_WT150"], color=PAL["CAPS_R262W_150mM"], lw=1.6, marker="s", ms=2.5, label="R262W − WT 150")
    axC1.plot(rf, sub_f["PKA_S295E_60mM_mean_A"] - sub_f["WT_Rest_150mM_mean_A"], color=PAL["PKA_S295E_60mM"], lw=1.4, ls="--", label="PKA S295E − WT 150")
    for res_id, txt, xyoff in [(201, "Ser201\n(+1.62 Å)", (-20, 0.14)), (164, "Leu164\n(+0.84 Å)", (-12, 0.25)), (165, "Asn165", (5, -0.22))]:
        rrow = sub_f[sub_f["resid"] == res_id].iloc[0]
        yv = max(float(rrow["dRMSF_KEfflux_minus_WT150"]), float(rrow["dRMSF_R262W_minus_WT150"]))
        axC1.annotate(txt, xy=(res_id, yv), xytext=(res_id + xyoff[0], yv + xyoff[1]), fontsize=6.5, fontweight="bold",
                      arrowprops=dict(arrowstyle="->", lw=0.7, color="#333333"))
    axC1.set_xlabel("FISNA Residue (134–219)")
    axC1.set_ylabel(r"$\Delta$RMSF vs. WT 150 mM ($\mathrm{\AA}$)")
    axC1.set_title("FISNA K+-Sensor Hotspots", fontsize=8.8)
    axC1.set_ylim(-0.55, 2.08)
    axC1.legend(fontsize=5.9, loc="upper left")
    panel_tag(axC1, "C", x=-0.26, y=1.08)

    axC2 = fig.add_subplot(gsC[0, 1])
    hotspots = [201, 164, 165, 202, 463, 506, 505, 555]
    h_sub = df_rmsf[df_rmsf["resid"].isin(hotspots)].set_index("resid").loc[hotspots]
    h_lbls = [f"{r.resname}{rid}\n({r.domain})" for rid, r in h_sub.iterrows()]
    mat_h = h_sub[[f"{c}_mean_A" for c in COND_ORDER]].to_numpy()
    axC2.imshow(mat_h, aspect="auto", cmap="YlOrRd", vmin=0.7, vmax=3.0)
    axC2.set_yticks(np.arange(len(hotspots)))
    axC2.set_yticklabels(h_lbls, fontsize=6.5)
    axC2.set_xticks(np.arange(len(COND_ORDER)))
    axC2.set_xticklabels(["WT150", "WT60", "R262W", "D305N", "PKA"], fontsize=6.7, rotation=28, ha="right")
    for i in range(mat_h.shape[0]):
        for j in range(mat_h.shape[1]):
            axC2.text(j, i, f"{mat_h[i, j]:.2f}", ha="center", va="center", fontsize=6.0,
                      color="white" if mat_h[i, j] > 2.1 else "black", fontweight="bold")
    axC2.set_title("Top Hotspots (n=3 Mean Å)", fontsize=8.8)

    # Panel D: Domain-level RMSF (uniform n=3)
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
    axD.annotate("+17.0% FISNA\n(blk p=0.0016)", xy=(0.0, 1.24), xytext=(0.22, 1.35), ha="center", fontsize=6.8, fontweight="bold", color="#C02942",
                 arrowprops=dict(arrowstyle="->", color="#C02942", lw=0.9))
    axD.annotate("PKA S295E:\nRestores FISNA (0.98 Å)\n& Locks NBD (0.69 Å)", xy=(1 + 2 * w, 0.72), xytext=(1.65, 1.18), ha="center", fontsize=6.6, fontweight="bold", color="#117864",
                 bbox=dict(boxstyle="round,pad=0.22", fc="#E8F8F5", ec="#1B9E77"),
                 arrowprops=dict(arrowstyle="->", color="#1B9E77", lw=0.9))
    axD.set_xticks(x_dom)
    axD.set_xticklabels([d[0] for d in dom_cols], fontweight="bold")
    axD.set_ylabel(r"Domain Mean C$\alpha$ RMSF ($\mathrm{\AA}$)")
    axD.set_title("Domain-Level Flexibility (Uniform n=3): FISNA Ignition vs. PKA Locking")
    axD.set_ylim(0.45, 1.48)
    axD.legend(loc="upper right", fontsize=6.3, ncol=2)
    panel_tag(axD, "D")

    fig.suptitle("Sim_P10 Suite P10B (Pooled Uniform n=3, 225 ns): Explicit-Water 7ALV Dynamics & FISNA/NACHT RMSF Atlas", fontsize=11.3, fontweight="bold", y=0.98)
    save_pub_fig(fig, "Fig3_P10B_ExplicitMD_Convergence_and_PerResidue_FISNA_WHD_RMSF")


# =============================================================================
# FIGURE 4: Pooled Uniform n=3 Suite P10B Dual Cleft-Latch & NBD–HD2 Hinge
# =============================================================================
def make_fig4(md: np.lib.npyio.NpzFile, df_jobs: pd.DataFrame) -> None:
    fig = plt.figure(figsize=(13.5, 9.4))
    gs = gridspec.GridSpec(2, 2, figure=fig, hspace=0.36, wspace=0.27)
    eq_sl = slice(150, 600)

    def get_pooled(key_suffix: str) -> list[np.ndarray]:
        out = []
        for cond in COND_ORDER:
            jids = df_jobs[df_jobs["condition"] == cond]["job_id"].tolist()
            out.append(np.concatenate([md[f"{j}__{key_suffix}"][eq_sl] for j in jids]))
        return out

    # Panel A: Arg351-Glu629 Cleft Latch (n=3)
    axA = fig.add_subplot(gs[0, 0])
    d1_pooled = get_pooled("R351_E629_t")
    parts = axA.violinplot(d1_pooled, positions=np.arange(len(COND_ORDER)), showmeans=False, showmedians=True, showextrema=False, widths=0.68)
    for pc, cond in zip(parts["bodies"], COND_ORDER):
        pc.set_facecolor(PAL[cond]); pc.set_edgecolor("black"); pc.set_alpha(0.48)
    parts["cmedians"].set_color("black"); parts["cmedians"].set_linewidth(1.5)
    for ci, cond in enumerate(COND_ORDER):
        sub = df_jobs[df_jobs["condition"] == cond]
        pts = sub["R351_E629_mean_A"].to_numpy()
        jit = np.linspace(-0.09, 0.09, len(pts))
        axA.scatter(ci + jit, pts, color=PAL[cond], edgecolor="black", s=52, zorder=6, lw=0.9)
        axA.errorbar(ci, pts.mean(), yerr=pts.std(ddof=1) / math.sqrt(len(pts)), fmt="D", color="black", ms=4.5, capsize=3.5, lw=1.2, zorder=7)
        occ_open = sub["occ_R351_E629_ge9A_pct"].mean()
        axA.text(ci, 10.62, f"≥9Å: {occ_open:.0f}%", ha="center", va="bottom", fontsize=6.7, fontweight="bold",
                 color="#C02942" if occ_open > 30 else ("#117864" if occ_open < 10 else "#333333"))
    axA.axhline(9.0, color="#C02942", ls="--", lw=1.0, label="Open-Cleft Threshold (9.0 Å)")
    axA.axhline(7.5, color="#1B9E77", ls=":", lw=1.0, label="Tight-Lock Threshold (7.5 Å)")
    axA.plot([1, 1, 4, 4], [10.12, 10.36, 10.36, 10.12], color="black", lw=0.9)
    axA.text(2.5, 10.39, r"PKA S295E Closure: $\Delta = -1.06\;\mathrm{\AA}$ | blk MWU $p = 0.0019$ ($g=-1.36$)", ha="center", va="bottom", fontsize=6.6, fontweight="bold", color="#117864")
    axA.set_xticks(np.arange(len(COND_ORDER)))
    axA.set_xticklabels([COND_LABELS[c] for c in COND_ORDER], fontsize=7.2)
    axA.set_ylabel(r"Arg351–Glu629 Min Heavy-Atom Distance ($\mathrm{\AA}$)")
    axA.set_title("MCC950 Cleft Latch #1 (Arg351–Glu629, Uniform n=3)")
    axA.set_ylim(5.8, 11.2)
    axA.legend(loc="lower left", fontsize=6.5)
    panel_tag(axA, "A")

    # Panel B: Ala228-Phe575 Hydrophobic Latch (n=3)
    axB = fig.add_subplot(gs[0, 1])
    d2_pooled = get_pooled("A228_F575_t")
    parts2 = axB.violinplot(d2_pooled, positions=np.arange(len(COND_ORDER)), showmeans=False, showmedians=True, showextrema=False, widths=0.68)
    for pc, cond in zip(parts2["bodies"], COND_ORDER):
        pc.set_facecolor(PAL[cond]); pc.set_edgecolor("black"); pc.set_alpha(0.48)
    parts2["cmedians"].set_color("black"); parts2["cmedians"].set_linewidth(1.5)
    for ci, cond in enumerate(COND_ORDER):
        sub = df_jobs[df_jobs["condition"] == cond]
        pts = sub["A228_F575_mean_A"].to_numpy()
        jit = np.linspace(-0.09, 0.09, len(pts))
        axB.scatter(ci + jit, pts, color=PAL[cond], edgecolor="black", s=52, zorder=6, lw=0.9)
        axB.errorbar(ci, pts.mean(), yerr=pts.std(ddof=1) / math.sqrt(len(pts)), fmt="D", color="black", ms=4.5, capsize=3.5, lw=1.2, zorder=7)
        occ4 = sub["occ_A228_F575_le4A_pct"].mean()
        axB.text(ci, 2.90, f"≤4Å: {occ4:.0f}%", ha="center", va="bottom", fontsize=6.7, fontweight="bold",
                 color="#C02942" if occ4 < 55 else "#333333")
    axB.axhline(4.0, color="#1B9E77", ls="--", lw=1.0, label="Closed Hydrophobic Lock (≤ 4.0 Å)")
    axB.axhline(4.5, color="#C02942", ls=":", lw=1.0, label="Breached Latch (≥ 4.5 Å)")
    axB.text(1.05, 7.52, r"CAPS R262W Breach Tail (rep2: 5.71 $\mathrm{\AA}$, 14% closed)", ha="center", va="bottom", fontsize=6.5, fontweight="bold", color="#C02942")
    axB.set_xticks(np.arange(len(COND_ORDER)))
    axB.set_xticklabels([COND_LABELS[c] for c in COND_ORDER], fontsize=7.2)
    axB.set_ylabel(r"Ala228–Phe575 Min Heavy-Atom Distance ($\mathrm{\AA}$)")
    axB.set_title("MCC950 Cleft Latch #2 (Ala228–Phe575, Uniform n=3)")
    axB.set_ylim(2.75, 8.1)
    axB.legend(loc="upper right", fontsize=6.5)
    panel_tag(axB, "B")

    # Panel C: NBD-HD2 Inter-Domain Hinge COM Distance (n=3)
    axC = fig.add_subplot(gs[1, 0])
    dh_pooled = get_pooled("d_NBD_HD2_t")
    bp = axC.boxplot(dh_pooled, positions=np.arange(len(COND_ORDER)), widths=0.45, patch_artist=True, showfliers=False,
                     medianprops=dict(color="black", lw=1.5))
    for patch, cond in zip(bp["boxes"], COND_ORDER):
        patch.set_facecolor(PAL[cond]); patch.set_alpha(0.55)
    for ci, cond in enumerate(COND_ORDER):
        sub = df_jobs[df_jobs["condition"] == cond]
        pts = sub["d_NBD_HD2_COM_A"].to_numpy()
        jit = np.linspace(-0.09, 0.09, len(pts))
        axC.scatter(ci + jit, pts, color=PAL[cond], edgecolor="black", s=55, zorder=6, lw=0.9)
    axC.plot([1, 1, 4, 4], [34.25, 34.48, 34.48, 34.25], color="black", lw=1.0)
    axC.text(2.5, 34.52, r"PKA S295E Closure: $\Delta = -0.70\;\mathrm{\AA}$ | blk MWU $p = 0.0042$ ($g=-1.42$)", ha="center", va="bottom", fontsize=6.6, fontweight="bold", color="#117864")
    axC.plot([0, 0, 2, 2], [33.75, 33.95, 33.95, 33.75], color="#C02942", lw=0.9)
    axC.text(1.0, 33.98, r"R262W & WT 60 mM: +0.57–0.60 $\mathrm{\AA}$ (blk $p \leq 0.008$)", ha="center", va="bottom", fontsize=6.3, fontweight="bold", color="#C02942")
    axC.set_xticks(np.arange(len(COND_ORDER)))
    axC.set_xticklabels([COND_LABELS[c] for c in COND_ORDER], fontsize=7.2)
    axC.set_ylabel(r"NBD–HD2 Center-of-Mass Distance ($\mathrm{\AA}$)")
    axC.set_title("Global NACHT NBD–HD2 Hinge Breathing (Uniform n=3)")
    axC.set_ylim(30.6, 35.0)
    panel_tag(axC, "C")

    # Panel D: 2D Dual-Latch Landscape (6,750 equilibrated frames across 15 trajectories!)
    axD = fig.add_subplot(gs[1, 1])
    axD.axvspan(5.8, 7.8, ymin=0.0, ymax=(4.0 - 3.0) / (7.2 - 3.0), color="#E8F8F5", alpha=0.65, zorder=0)
    axD.axvline(9.0, color="#C02942", ls="--", lw=0.9, alpha=0.7)
    axD.axhline(4.0, color="#1B9E77", ls="--", lw=0.9, alpha=0.7)
    for cond in COND_ORDER:
        jids = df_jobs[df_jobs["condition"] == cond]["job_id"].tolist()
        x_all = np.concatenate([md[f"{j}__R351_E629_t"][eq_sl] for j in jids])
        y_all = np.concatenate([md[f"{j}__A228_F575_t"][eq_sl] for j in jids])
        axD.scatter(x_all[::4], y_all[::4], s=9, color=PAL[cond], alpha=0.18, edgecolors="none")
        axD.scatter(x_all.mean(), y_all.mean(), s=130, color=PAL[cond], edgecolor="black", lw=1.2, zorder=8, label=COND_SHORT[cond])
        axD.errorbar(x_all.mean(), y_all.mean(), xerr=x_all.std() / 2.0, yerr=y_all.std() / 2.0, color=PAL[cond], lw=1.3, alpha=0.85, zorder=7)
    axD.text(6.15, 3.15, "LOCKED INACTIVE BASIN\n(PKA S295E & WT 150 mM)", fontsize=6.9, fontweight="bold", color="#117864")
    axD.text(8.8, 6.4, "R262W Dual-Latch\nEscape Basin", fontsize=6.9, fontweight="bold", color="#C02942", ha="center")
    axD.text(9.8, 3.25, "K+-Efflux & CAPS\nOpen-Cleft Basin", fontsize=6.8, fontweight="bold", color="#A04000", ha="center")
    axD.set_xlabel(r"Arg351–Glu629 Cleft Distance ($\mathrm{\AA}$)")
    axD.set_ylabel(r"Ala228–Phe575 Latch Distance ($\mathrm{\AA}$)")
    axD.set_title("2D Dual-Latch Landscape (6,750 Equilibrated Frames, n=3)")
    axD.set_xlim(6.0, 10.9)
    axD.set_ylim(3.0, 7.2)
    axD.legend(loc="upper left", fontsize=6.5)
    panel_tag(axD, "D")

    fig.suptitle("Sim_P10 Suite P10B (Uniform n=3, 225 ns): Dual MCC950 Cleft-Latch & NBD–HD2 Hinge Mechanistics", fontsize=11.3, fontweight="bold", y=0.98)
    save_pub_fig(fig, "Fig4_P10B_MCC950_Cleft_Latch_and_NBD_HD2_Hinge_Statistics")


# =============================================================================
# FIGURE 5: Suite P10C (Physical lambda_D=1.231 nm) Partitioning + ACTIVE FLUIDIZATION
# =============================================================================
def make_fig5(cg: np.lib.npyio.NpzFile, df_p10c: pd.DataFrame) -> None:
    fig = plt.figure(figsize=(14.0, 9.4))
    gs = gridspec.GridSpec(2, 2, figure=fig, hspace=0.36, wspace=0.38)

    drug_colors = {
        "Cromolyn": "#C02942",
        "MCC950": "#2B5C8F",
        "Atorvastatin": "#D95F02",
        "Diflunisal": "#E6AB02",
        "Colchicine": "#7F8C8D",
        "Hydroxychloroquine": "#1B9E77",
    }

    # Panel A: Equilibrated drug concentration profiles at physical lambda_D=1.231 nm
    axA = fig.add_subplot(gs[0, 0])
    axA2 = axA.twinx()
    ref_wt = "P10A_05_NLRP3_ASC_NEK7_KEfflux60mM_slab"
    L_wt = float(cg[f"{ref_wt}__axis_len"])
    n_wt = cg[f"{ref_wt}__NLRP3_FISNA__mean_eq"]
    z_wt = (np.arange(len(n_wt)) + 0.5) * (L_wt / len(n_wt)) - 0.5 * L_wt
    axA2.fill_between(z_wt, 0, n_wt, color="#D6EAF8", alpha=0.45)
    axA2.set_ylabel("WT 60 mM NLRP3 Core (mg/mL)", color="#2B5C8F", fontsize=7.8)
    axA2.tick_params(axis="y", colors="#2B5C8F")
    axA2.set_ylim(0, 195)
    axA2.spines["top"].set_visible(False)

    for _, row in df_p10c.iterrows():
        jid, sp, dn = row["job_id"], row["drug_species"], row["drug_name"]
        L = float(cg[f"{jid}__axis_len"])
        prof = cg[f"{jid}__{sp}__mean_eq"]
        z = (np.arange(len(prof)) + 0.5) * (L / len(prof)) - 0.5 * L
        qs = "0" if abs(row["charge_Q"]) < 1e-6 else f"{row['charge_Q']:+.0f}"
        axA.plot(z, prof, color=drug_colors[dn], lw=1.85, label=f"{dn} (Q={qs}, Kp={row['Kp_mean']:.2f})")
    axA.set_zorder(axA2.get_zorder() + 1)
    axA.patch.set_visible(False)
    axA.set_xlabel("Centered Slab Coordinate z (nm)")
    axA.set_ylabel("Drug Mass Concentration (mg/mL)")
    axA.set_title("Physical-Salt Drug Profiles (λ_D = 1.231 nm, 60 mM K+)")
    axA.set_xlim(-49.5, 49.5)
    axA.set_ylim(0, 1.95)
    axA.legend(loc="upper right", fontsize=6.5)
    panel_tag(axA, "A")

    # Panel B: Drug Partitioning Rank-Order (Kp & dG_tr)
    axB = fig.add_subplot(gs[0, 1])
    y_pos = np.arange(len(df_p10c))
    cols = [drug_colors[d] for d in df_p10c["drug_name"]]
    axB.barh(y_pos, df_p10c["Kp_mean"], xerr=df_p10c["Kp_SEM"], color=cols, edgecolor="black", lw=0.75, capsize=3.5, height=0.60, alpha=0.92)
    axB.axvline(1.0, color="black", ls="--", lw=1.1, label="Neutral Baseline (Kp = 1.0)")
    for i, (_, r) in enumerate(df_p10c.iterrows()):
        kp, sem, dg, fld = r["Kp_mean"], r["Kp_SEM"], r["dG_tr_kcal_mol"], r["fold_vs_HCQ"]
        axB.text(kp + sem + 0.05, i, f"Kp={kp:.2f}±{sem:.2f} | ΔG={dg:+.2f} kcal/mol ({fld:.2f}× HCQ)", va="center", fontsize=6.7, fontweight="bold")
    def _ql(r: pd.Series) -> str:
        qs = "0" if abs(r["charge_Q"]) < 1e-6 else f"{r['charge_Q']:+.0f}"
        nm = "HCQ (Ctrl)" if r["drug_name"] == "Hydroxychloroquine" else r["drug_name"]
        return f"{nm}\n(Q = {qs})"
    axB.set_yticks(y_pos)
    axB.set_yticklabels([_ql(r) for _, r in df_p10c.iterrows()], fontweight="bold")
    axB.invert_yaxis()
    axB.set_xlim(0, 3.85)
    axB.set_xlabel(r"Equilibrium Partition Coefficient $K_p = c_{\mathrm{core}} / c_{\mathrm{dilute}}$")
    axB.set_title("Electrostatic Partitioning Rank Order (Physical 60 mM)")
    axB.legend(loc="lower right", fontsize=6.8)
    panel_tag(axB, "B")

    # Panel C: ACTIVE CONDENSATE FLUIDIZATION (NLRP3 Kp drop & c_dil_raw surge!)
    axC = fig.add_subplot(gs[1, 0])
    fl_order = ["Cromolyn", "Atorvastatin", "MCC950", "Colchicine", "Hydroxychloroquine", "Diflunisal"]
    sub_c = df_p10c.set_index("drug_name").loc[fl_order]
    xc = np.arange(len(fl_order) + 1)
    log_kps = [math.log10(5467.95)] + [math.log10(max(1.0, float(sub_c.loc[d, "NLRP3_Kp_clipped"]))) for d in fl_order]
    c_bars = ["#34495E"] + [drug_colors[d] for d in fl_order]
    axC.bar(xc, log_kps, color=c_bars, edgecolor="black", lw=0.75, width=0.64, alpha=0.92)
    for i, val in enumerate(log_kps):
        if i == 0:
            lbl_t = "5468×\n(Solid)"
        else:
            dn = fl_order[i - 1]
            fl_f = float(sub_c.loc[dn, "NLRP3_Kp_fluidization_fold"])
            cdil = float(sub_c.loc[dn, "NLRP3_c_dil_raw_mg_mL"])
            lbl_t = f"{fl_f:.0f}× fluid.\n({cdil:.1f} mg/mL)" if fl_f > 20 else f"{float(sub_c.loc[dn, 'NLRP3_Kp_clipped']):.0f}×"
        axC.text(i, val + 0.08, lbl_t, ha="center", va="bottom", fontsize=6.2, fontweight="bold",
                 color="#C02942" if (i in (1, 2, 3)) else "#222222")
    axC.set_xticks(xc)
    axC.set_xticklabels(["Drug-Free\nWT 60mM", "Cromolyn\n(Q=-2)", "Atorvast.\n(Q=-1)", "MCC950\n(Q=-1)", "Colch.\n(Q=0)", "HCQ\n(Q=+1)", "Diflun.\n(Q=-1)"], fontsize=6.7)
    axC.set_ylabel(r"Host NLRP3 Condensate $\log_{10}(K_{p,\mathrm{NLRP3}})$")
    axC.set_title("Active c-Mod Condensate Fluidization (162×–484× NLRP3 Dissolution!)")
    axC.set_ylim(0, 4.45)
    panel_tag(axC, "C")

    # Panel D: Dual-Action Map — Drug Enrichment (Kp) vs NLRP3–ASC Decoupling & Dense Core Loss
    axD = fig.add_subplot(gs[1, 1])
    sc = axD.scatter(
        df_p10c["NLRP3_c_dense_pct_of_WT60"], df_p10c["r_NLRP3_ASC"],
        s=df_p10c["Kp_mean"] * 180.0, c=df_p10c["charge_Q"],
        cmap="coolwarm_r", vmin=-2.0, vmax=1.0, edgecolors="black", lw=1.2, zorder=5,
    )
    axD.scatter(100.0, 0.8548, s=140, marker="*", color="#34495E", edgecolor="black", lw=1.0, zorder=6, label="Drug-Free WT 60 mM")
    axD.axvline(80.0, color="#C02942", ls=":", lw=1.0)
    axD.axhline(0.65, color="#D95F02", ls=":", lw=1.0)
    axD.axvspan(35, 80, ymin=0, ymax=(0.65 - 0.25) / (1.05 - 0.25), color="#FDEDEC", alpha=0.45, zorder=0)
    axD.text(57.5, 0.28, "DUAL FLUIDIZATION + ASC-DECOUPLING ZONE\n(MCC950 & Atorvastatin)", ha="center", va="bottom", fontsize=6.7, fontweight="bold", color="#922B21")
    off_d = {
        "Cromolyn": (-19.5, -0.02),
        "Atorvastatin": (3.5, 0.04),
        "MCC950": (-16.5, 0.07),
        "Diflunisal": (-16.5, -0.08),
        "Colchicine": (3.0, 0.01),
        "Hydroxychloroquine": (3.5, -0.04),
    }
    for _, r in df_p10c.iterrows():
        dn = r["drug_name"]
        dx, dy = off_d[dn]
        axD.annotate(f"{dn}\n(Kp={r['Kp_mean']:.2f}, {r['NLRP3_Kp_fluidization_fold']:.0f}× fl.)",
                     xy=(r["NLRP3_c_dense_pct_of_WT60"], r["r_NLRP3_ASC"]),
                     xytext=(r["NLRP3_c_dense_pct_of_WT60"] + dx, r["r_NLRP3_ASC"] + dy),
                     fontsize=6.5, fontweight="bold",
                     arrowprops=dict(arrowstyle="-", color="#666666", lw=0.6))
    cbar = fig.colorbar(sc, ax=axD, pad=0.02)
    cbar.set_label("Drug Net Charge Q (pH 7.2)", fontsize=7.5)
    axD.set_xlabel("Remaining NLRP3 Core Density (% of Drug-Free WT 60 mM)")
    axD.set_ylabel("Host Spatial Co-Localization r (NLRP3, ASC)")
    axD.set_title("Dual-Action Mechanism: Core Fluidization vs. NLRP3–ASC Decoupling")
    axD.set_xlim(35, 106)
    axD.set_ylim(0.25, 1.05)
    axD.legend(loc="lower right", fontsize=6.8)
    panel_tag(axD, "D")

    fig.suptitle("Sim_P10 Suite P10C (Physical λ_D = 1.231 nm): c-Mod Partitioning & Active NLRP3 Condensate Fluidization", fontsize=11.3, fontweight="bold", y=0.98)
    save_pub_fig(fig, "Fig5_P10C_Drug_Partitioning_Thermodynamics_and_Kinetics")


# =============================================================================
# FIGURE 6: Integrated Uniform n=3 Multiscale Matrix & v1-vs-v2 k_dh Audit Proof
# =============================================================================
def make_fig6(df_p10b_cond: pd.DataFrame, df_audit: pd.DataFrame) -> None:
    fig = plt.figure(figsize=(13.6, 5.7))
    gs = gridspec.GridSpec(1, 2, figure=fig, wspace=0.30, width_ratios=[1.22, 1.0])

    # Panel A: Standardized Z-score Multiscale Activation Matrix (Uniform n=3)
    axA = fig.add_subplot(gs[0, 0])
    c_idx = df_p10b_cond.set_index("condition")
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
    cbar.set_label("Activation Z-Score (Uniform n=3)\n(Red = Open/Active, Blue = Locked)", fontsize=7.4)
    axA.set_title("Integrated 7ALV Activation Signature Across All 5 States (n=3 Each)")
    panel_tag(axA, "A", x=-0.25, y=1.08)

    # Panel B: Before-vs-After k_dh Audit Proof (v1 buggy 0.15/0.06 mM vs v2 physical 150/60 mM!)
    axB = fig.add_subplot(gs[0, 1])
    aud = df_audit.set_index("job_id")
    cmp_jobs = [
        ("WT 150 mM\n(slab)", "P10A_01_NLRP3_ASC_NEK7_Rest150mM_slab"),
        ("WT 100 mM\n(slab)", "P10A_03_NLRP3_ASC_NEK7_Mid100mM_slab"),
        ("WT 60 mM\n(slab)", "P10A_05_NLRP3_ASC_NEK7_KEfflux60mM_slab"),
        ("Poly10Q\n60 mM", "P10A_11_KillSwitch_Polybasic10Q_KEfflux60mM_slab"),
        ("CAPS 1–320\n150 mM", "P10A_17_NLRP3_1_320_CAPS_R262W_D305N_Rest150mM_slab"),
    ]
    xb = np.arange(len(cmp_jobs))
    w = 0.36
    v1_dil = [float(aud.loc[j, "v1_c_dil_raw"]) for _, j in cmp_jobs]
    v2_dil = [float(aud.loc[j, "v2_c_dil_raw"]) for _, j in cmp_jobs]
    axB.bar(xb - w / 2, v1_dil, width=w, color="#BDC3C7", edgecolor="black", lw=0.7, label=r"Pre-Fix v1 ($\lambda_D=24.6\text{–}38.9$ nm)")
    axB.bar(xb + w / 2, v2_dil, width=w, color="#D95F02", edgecolor="black", lw=0.7, label=r"Corrected v2 ($\lambda_D=0.78\text{–}1.23$ nm)")
    for i, (d1, d2) in enumerate(zip(v1_dil, v2_dil)):
        axB.text(i - w / 2, d1 + 0.4, f"{d1:.1f}", ha="center", va="bottom", fontsize=6.4, color="#555555")
        axB.text(i + w / 2, d2 + 0.4, f"{d2:.1f}" if d2 >= 0.1 else "0.00", ha="center", va="bottom", fontsize=6.6, fontweight="bold", color="#9C4100")
    axB.annotate("Fixing /1000 unlocks true\n150 → 60 mM c_sat drop\n& Poly10Q kill-switch!",
                 xy=(2 + w / 2, 0.8), xytext=(1.55, 13.5),
                 fontsize=6.8, fontweight="bold", color="#7B1A2B",
                 bbox=dict(boxstyle="round,pad=0.3", fc="#FFF5F5", ec="#C02942"),
                 arrowprops=dict(arrowstyle="->", color="#C02942", lw=1.0))
    axB.set_xticks(xb)
    axB.set_xticklabels([c[0] for c in cmp_jobs], fontsize=7.0)
    axB.set_ylabel(r"NLRP3 Unclipped Dilute $c_{\mathrm{dil,raw}}$ (mg/mL)")
    axB.set_title("Audit Proof: v1 (Under-Screened) vs. v2 (Physical Debye Length)")
    axB.set_ylim(0, 26.8)
    axB.legend(loc="upper right", fontsize=6.6)
    panel_tag(axB, "B", x=-0.16, y=1.08)

    fig.suptitle("Sim_P10 (Final v2): Unified Uniform-n=3 7ALV Synthesis & Physical k_dh Validation Proof", fontsize=11.3, fontweight="bold", y=1.02)
    save_pub_fig(fig, "Fig6_Sim_P10_Integrated_Multiscale_Synthesis_and_Audit")


def main() -> None:
    print("=== Generating 6 Final v2 Publication Figures (350-DPI PNG + Vector PDF, CPU-Only) ===")
    cg = np.load(CACHE_DIR / "p10_cg_analysis_cache.npz")
    md = np.load(CACHE_DIR / "p10_md_analysis_cache.npz")
    df_p10a = pd.read_csv(TABLES_DIR / "Table_S1_P10A_CALVADOS_Thermodynamics_Convergence.csv")
    df_hyst = pd.read_csv(TABLES_DIR / "Table_S2_P10A_Slab_vs_Dispersed_Hysteresis.csv")
    df_p10b_jobs = pd.read_csv(TABLES_DIR / "Table_S3_P10B_ExplicitMD_PerJob_Metrics.csv")
    df_p10b_cond = pd.read_csv(TABLES_DIR / "Table_S4_P10B_ExplicitMD_Condition_Summary.csv")
    df_rmsf = pd.read_csv(TABLES_DIR / "Table_S6_P10B_PerResidue_RMSF_472res.csv")
    df_p10c = pd.read_csv(TABLES_DIR / "Table_S8_P10C_Drug_Partitioning_Thermodynamics.csv")
    df_audit = pd.read_csv(TABLES_DIR / "Table_S10_Audit_v1_vs_v2_kdh_Comparison.csv")

    make_fig1(cg, df_p10a, df_hyst)
    make_fig2(cg, df_p10a)
    make_fig3(md, df_p10b_jobs, df_rmsf)
    make_fig4(md, df_p10b_jobs)
    make_fig5(cg, df_p10c)
    make_fig6(df_p10b_cond, df_audit)
    print("=== All 6 Final v2 Publication Figures Generated Successfully ===")


if __name__ == "__main__":
    main()
