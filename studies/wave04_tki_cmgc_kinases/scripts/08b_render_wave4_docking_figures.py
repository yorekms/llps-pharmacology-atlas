#!/usr/bin/env python3
"""Render visually polished 300-DPI Publication Figures for Wave 4 3D Kinase Docking Pareto Audit:
  - fig04_wave4_3d_kinase_pareto_frontier.png (2x3 Pareto frontier across all 6 human kinase
    families: ABL1, EGFR, VEGFR2, ALK, DYRK1A, CLK1/CLK2; n=5 Mean +/- 95% t-CI vs TRUE
    Henderson-Hasselbalch pH 5.0 lysosomal sequestration Kp)
  - fig05_wave4_pareto_winners_2d_grid.png (3x4 ACS-1996 RDKit Cairo 2D structure depictions
    + exact verbatim n=5 Vina, HH pH 5.0 escape, aqueous strain, and QED metrics)
"""

from __future__ import annotations

import io
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.image as mpimg
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Chem.Draw import rdMolDraw2D

_RDKIT_GEN = "/home/yorekms/.gemini/config/plugins/chemistry/skills/rdkit_general/scripts"
if _RDKIT_GEN not in sys.path:
    sys.path.insert(0, _RDKIT_GEN)
from compat import apply_publication_spines, save_publication_figure, set_safe_plot_style

W4 = Path("/home/yorekms/.gemini/antigravity/scratch/llps-pragmatic-simulations/wave04_tki_sponge_cmgc_ph")
RES_DIR = W4 / "docking_audit/results"
FIG_DIR = W4 / "docking_audit/figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)


def style_for_row(r: pd.Series) -> tuple[str, str, int]:
    t = str(r["tier"])
    if r["OBabel_Q74"] == 0 and t.startswith("Redesign"):
        return "#009E73", "D", 110  # Truly Q=0 at pH 4.6 bioisostere winner (emerald diamond)
    if t == "Redesign_M7":
        return "#0D9488", "^", 105  # Aliphatic M7 morpholine (teal triangle)
    if "Goldilocks" in t or "33diF" in t:
        return "#E69F00", "P", 110  # Goldilocks M6 fluoro-amine (amber plus)
    if t == "Redesign_M5":
        return "#D55E00", "X", 110  # M5 CF3 (vermilion X)
    if t in ("Clinical_Neutral", "Tool_Neutral"):
        return "#64748B", "*", 155  # Clinical neutral benchmark (slate star)
    if t == "Parent_Crystal":
        return "#7C3AED", "s", 105  # Crystal parent (violet square)
    return "#0072B2", "o", 95       # Clinical cationic parent (blue circle)


def plot_panel(
    ax: plt.Axes,
    sub: pd.DataFrame,
    offsets: dict,
    labels: dict,
    arrows: list[tuple[str, str, str]],
    xlim: tuple[float, float],
    ylim: tuple[float, float],
    title: str,
    ylabel: str,
    pareto_col: str = "is_pareto_HH_pH50",
    show_pareto_line: bool = True,
    zero_zone_max: float = 15.0,
) -> None:
    # Shade true Q=0 escape zone on right (x is inverted log: smaller Kp_Acid_Lyso_HH_pH50 = further right!)
    ax.axvspan(zero_zone_max, xlim[1], color="#ECFDF5", alpha=0.55, zorder=0)

    for _, r in sub.iterrows():
        col, mk, sz = style_for_row(r)
        is_p = bool(r[pareto_col])
        ec = "#000000" if is_p else "#334155"
        lw = 1.65 if is_p else 0.8
        ax.scatter(r["Kp_Acid_Lyso_HH_pH50"], r["primary_dG_mean"], s=sz, color=col, marker=mk, edgecolor=ec, linewidth=lw, zorder=5)
        ax.errorbar(r["Kp_Acid_Lyso_HH_pH50"], r["primary_dG_mean"], yerr=r["primary_dG_95CI"], fmt="none", ecolor="#1E293B", elinewidth=1.0, capsize=2.2, zorder=4)

    if show_pareto_line:
        pf = sub[sub[pareto_col]].sort_values("Kp_Acid_Lyso_HH_pH50", ascending=False)
        if len(pf) >= 2:
            ax.plot(pf["Kp_Acid_Lyso_HH_pH50"], pf["primary_dG_mean"], linestyle="--", color="#047857", lw=1.45, alpha=0.82, zorder=3)

    idx = sub.set_index("compound_id")
    for src, dst, acol in arrows:
        if src in idx.index and dst in idx.index:
            p0, p1 = idx.loc[src], idx.loc[dst]
            ax.annotate(
                "", xy=(p1["Kp_Acid_Lyso_HH_pH50"], p1["primary_dG_mean"]),
                xytext=(p0["Kp_Acid_Lyso_HH_pH50"], p0["primary_dG_mean"]),
                arrowprops=dict(arrowstyle="->", color=acol, lw=1.15, alpha=0.68), zorder=2,
            )

    for _, r in sub.iterrows():
        cid = r["compound_id"]
        if cid not in offsets:
            continue
        dx, dy, arr = offsets[cid]
        ha = "right" if dx < -5 else ("left" if dx > 5 else "center")
        bold = bool(r[pareto_col]) or (r["OBabel_Q74"] == 0 and str(r["tier"]).startswith("Redesign"))
        ax.annotate(
            labels[cid], (r["Kp_Acid_Lyso_HH_pH50"], r["primary_dG_mean"]),
            xytext=(dx, dy), textcoords="offset points", fontsize=7.3, ha=ha,
            fontweight="bold" if bold else "normal",
            color="#065F46" if (r["OBabel_Q74"] == 0 and str(r["tier"]).startswith("Redesign")) else "#0F172A",
            arrowprops=dict(arrowstyle="-", color="#94A3B8", lw=0.72) if arr else None,
        )

    ax.set_xscale("log")
    ax.set_xlim(xlim[0], xlim[1])  # xlim[0] > xlim[1] -> inverted log axis (Right = LOWER lysosomal trap = BETTER!)
    ax.set_ylim(ylim[0], ylim[1])  # ylim[0] > ylim[1] -> inverted y axis (Up = MORE NEGATIVE dG = TIGHTER!)
    ax.set_xlabel("True HH pH 5.0 Lysosomal Trap Kp (log; Right = Lower Trap)", fontsize=8.8, fontweight="bold")
    ax.set_ylabel(ylabel, fontsize=8.8, fontweight="bold")
    ax.set_title(title, fontsize=9.3, fontweight="bold", loc="left", pad=7)
    apply_publication_spines(ax, grid_axis="both")


def render_fig04_pareto(df: pd.DataFrame, redock: dict) -> Path:
    set_safe_plot_style()
    fig, axes = plt.subplots(2, 3, figsize=(21.5, 13.0), facecolor="white")
    fig.subplots_adjust(left=0.048, right=0.985, top=0.895, bottom=0.095, wspace=0.22, hspace=0.31)

    # ---------------- PANEL A: ABL1 2HYY (CML DFG-out) ----------------
    subA = df[df["target"] == "ABL1_2HYY"].copy()
    subA = subA[subA["compound_id"].isin([
        "Imatinib", "Imatinib_M7_Morph", "Imatinib_M7_CyclicUrea", "Imatinib_M7_Morph3One",
        "Imatinib_M7_Piperazinone", "Imatinib_M6_33diF_Pip", "Nilotinib", "Ponatinib", "Ponatinib_M7_Morph3One"
    ])]
    offsetsA = {
        "Imatinib": (12, -18, True),
        "Ponatinib": (12, 16, True),
        "Imatinib_M6_33diF_Pip": (-14, 20, True),
        "Imatinib_M7_Morph": (-16, -20, True),
        "Imatinib_M7_Piperazinone": (-22, 16, True),
        "Nilotinib": (14, 16, True),
        "Imatinib_M7_CyclicUrea": (-14, 18, True),
        "Imatinib_M7_Morph3One": (12, -16, True),
        "Ponatinib_M7_Morph3One": (-16, 2, True),
    }
    labelsA = {
        "Imatinib": "Imatinib (L+, 175×)",
        "Ponatinib": "Ponatinib (181×)",
        "Imatinib_M6_33diF_Pip": "Imat 3,3-diF (-12.90)",
        "Imatinib_M7_Morph": "Imat M7_Morph (-12.30)",
        "Imatinib_M7_Piperazinone": "Imat Piperazinone (-12.38)",
        "Nilotinib": "Nilotinib (Q=0, -12.86)",
        "Imatinib_M7_CyclicUrea": "Imat M7_CyclicUrea (Q=0)\n-13.15, Ile360 2.86 Å!",
        "Imatinib_M7_Morph3One": "Imat Morph3One\n(Q=0, 11.1×)",
        "Ponatinib_M7_Morph3One": "Pona Morph3One\n(Q=0, str 1.4)",
    }
    plot_panel(
        axes[0, 0], subA, offsetsA, labelsA,
        [("Imatinib", "Imatinib_M7_CyclicUrea", "#009E73"), ("Imatinib", "Imatinib_M7_Morph", "#0D9488"), ("Ponatinib", "Ponatinib_M7_Morph3One", "#009E73")],
        xlim=(280, 6.2), ylim=(-11.75, -13.65),
        title=f"A. Human ABL1 (2HYY, 2.40 Å; STI M1 = {redock['ABL1_2HYY']['mode1_rmsd_A']:.2f} Å)\nQ=0 CyclicUrea Beats Imatinib -0.71 kcal/mol (p=4.4e-9)",
        ylabel="ABL1 (2HYY) Vina ΔG (kcal/mol; Up = Tighter)",
        zero_zone_max=15.0,
    )

    # ---------------- PANEL B: EGFR 6LUD (2.05 A Non-Covalent L858R/T790M/C797S) + 4WKQ pair ----------------
    subB = df[df["target"] == "EGFR_6LUD"].copy()
    offsetsB = {
        "Osimertinib": (12, -20, True),
        "Osimertinib_M6_2FEt": (-14, -14, True),
        "Osimertinib_M6_FAzet": (-16, 16, True),
        "Osimertinib_M7_Morph": (16, -22, True),
        "Osimertinib_M5_CF3": (14, 22, True),
        "Osimertinib_M7_MethoxyEt": (-14, 18, True),
    }
    labelsB = {
        "Osimertinib": "Osimertinib\n(L+, 89.4×)",
        "Osimertinib_M6_2FEt": "Osi M6 2F-Et\n(-7.92)",
        "Osimertinib_M6_FAzet": "Osi M6 F-Azet\n(-8.68, p=2.3e-4!)",
        "Osimertinib_M7_Morph": "Osi M7_Morph\n(-8.42, NS p=0.32)",
        "Osimertinib_M5_CF3": "Osi M5_CF3\n(-8.43, NS p=0.84)",
        "Osimertinib_M7_MethoxyEt": "Osi M7_MethoxyEt\n(Q=0, str 4.0, 12.5×)",
    }
    plot_panel(
        axes[0, 1], subB, offsetsB, labelsB,
        [("Osimertinib", "Osimertinib_M6_FAzet", "#E69F00"), ("Osimertinib", "Osimertinib_M7_Morph", "#0D9488"), ("Osimertinib", "Osimertinib_M7_MethoxyEt", "#009E73")],
        xlim=(130, 6.2), ylim=(-7.50, -9.15),
        title=f"B. Human EGFR (6LUD, 2.05 Å; YY3 M1 = {redock['EGFR_6LUD']['mode1_rmsd_A']:.2f} Å)\nSolvent-Rim Asp800: Zero Cliff; M6_FAzet Beats Parent",
        ylabel="EGFR (6LUD) Vina ΔG (kcal/mol; Up = Tighter)",
        zero_zone_max=16.0,
    )
    axes[0, 1].text(
        0.97, 0.04,
        "WT EGFR 6JXT (2.31 Å) confirms:\n• M6_FAzet: -8.97 vs -8.74 (p=8.8e-5, 5/5 Cys797)\n• M7_Morph: -8.65 (NS, 4/5 Cys797)\n• 4WKQ Afat_M7: -8.31 vs -8.09 (p=0.0019)",
        transform=axes[0, 1].transAxes, fontsize=6.9, va="bottom", ha="right",
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#F8FAFC", edgecolor="#CBD5E1", alpha=0.95),
    )

    # ---------------- PANEL C: VEGFR2 4AGD (Sunitinib RCC) ----------------
    subC = df[df["target"] == "VEGFR2_4AGD"].copy()
    offsetsC = {
        "Sunitinib": (14, -14, True),
        "Axitinib": (-10, 24, True),
        "Sunitinib_M6_FAzet": (-16, 16, True),
        "Sunitinib_M7_Morph": (14, 14, True),
        "Semaxanib_SU5416": (10, -22, True),
        "Sunitinib_M7_MethoxyEt": (14, 18, True),
    }
    labelsC = {
        "Sunitinib": "Sunitinib (L+)\n(-9.05, 10.6×)",
        "Axitinib": "Axitinib\n(4AG8: -12.47!)",
        "Sunitinib_M6_FAzet": "Sun M6 F-Azet\n(-10.38, QED 0.68)",
        "Sunitinib_M7_Morph": "Sun M7_Morph\n(-10.78, -1.73!)",
        "Semaxanib_SU5416": "Semaxanib\n(Vd 0.98)",
        "Sunitinib_M7_MethoxyEt": "Sun M7_MethoxyEt\n(Q=0, -9.66, 2.5×)",
    }
    plot_panel(
        axes[0, 2], subC, offsetsC, labelsC,
        [("Sunitinib", "Sunitinib_M7_Morph", "#0D9488"), ("Sunitinib", "Sunitinib_M7_MethoxyEt", "#009E73"), ("Sunitinib", "Sunitinib_M6_FAzet", "#E69F00")],
        xlim=(22.0, 1.5), ylim=(-7.75, -11.35),
        title="C. Human VEGFR2 (4AGD, 2.81 Å; Core M1 = 0.80 Å)\nBulk-Solvent Exit: M7_Morph & Q=0 Ether Beat Parent",
        ylabel="VEGFR2 (4AGD) Vina ΔG (kcal/mol; Up = Tighter)",
        zero_zone_max=4.0,
    )

    # ---------------- PANEL D: ALK 2XP2 (Crizotinib NSCLC) ----------------
    subD = df[df["target"] == "ALK_2XP2"].copy()
    offsetsD = {
        "Crizotinib": (14, -18, True),
        "Crizotinib_M6_33diF_Pip": (14, 14, True),
        "Crizotinib_M5_CF3": (14, 22, True),
        "Crizotinib_M7_THP": (16, -20, True),
        "Crizotinib_M7_NAc": (-14, 14, True),
        "Lorlatinib": (-14, -18, True),
    }
    labelsD = {
        "Crizotinib": "Crizotinib (L+, 27.6×)",
        "Crizotinib_M6_33diF_Pip": "Criz 3,3-diF (-9.28, str 1.8)",
        "Crizotinib_M5_CF3": "Criz M5_CF3\n(QED 0.30, 18.6×)",
        "Crizotinib_M7_THP": "Criz M7_THP\n(Q=0, QED 0.52)",
        "Crizotinib_M7_NAc": "Criz M7_NAc (Q=0)\n-9.35 (p=2.2e-5!)",
        "Lorlatinib": "Lorlatinib\n(Q=0, 4.5×)",
    }
    plot_panel(
        axes[1, 0], subD, offsetsD, labelsD,
        [("Crizotinib", "Crizotinib_M7_NAc", "#009E73"), ("Crizotinib", "Crizotinib_M7_THP", "#009E73"), ("Crizotinib", "Crizotinib_M6_33diF_Pip", "#E69F00")],
        xlim=(42.0, 2.8), ylim=(-8.55, -9.65),
        title=f"D. Human ALK (2XP2, 1.90 Å; VGH M1 = {redock['ALK_2XP2']['mode1_rmsd_A']:.2f} Å)\nQ=0 M7_NAc & M7_THP Upgrade M5_CF3 (+0.22 QED)",
        ylabel="ALK (2XP2) Vina ΔG (kcal/mol; Up = Tighter)",
        zero_zone_max=10.0,
    )

    # ---------------- PANEL E: DYRK1A 3ANR (2.60 A Harmine) & 6S14 (1.05 A) ----------------
    subE = df[df["target"] == "DYRK1A_3ANR"].copy()
    offsetsE = {
        "Cirtuvivint_SM08502": (12, 16, True),
        "Lorecivivint": (14, 12, True),
        "Cirtuvivint_M6_2FEt_Pip": (-14, -18, True),
        "Harmine": (12, -14, True),
        "Cirtuvivint_M7_33diF_Pip": (18, 22, True),
        "Cirtuvivint_M7_Morph": (20, -2, True),
        "Cirtuvivint_M7_4OHPip": (18, -26, True),
        "TG003": (-12, 16, True),
    }
    labelsE = {
        "Cirtuvivint_SM08502": "Cirtuvivint (L+)\n(134× Lyso!)",
        "Lorecivivint": "Lorecivivint\n(Q=0, -11.38)",
        "Cirtuvivint_M6_2FEt_Pip": "Cirt M6 2F-Et (-9.68)",
        "Harmine": "Harmine (L+, 0.47 Å)",
        "Cirtuvivint_M7_33diF_Pip": "Cirt M7 3,3-diF (Q=0)\n-10.56 (p=2.7e-5!)",
        "Cirtuvivint_M7_Morph": "Cirt M7_Morph (Q=0)\n-10.29 (6S14: -10.01!)",
        "Cirtuvivint_M7_4OHPip": "Cirt M7 4-OH (-10.09)",
        "TG003": "TG003 (1.5×)",
    }
    plot_panel(
        axes[1, 1], subE, offsetsE, labelsE,
        [("Cirtuvivint_SM08502", "Cirtuvivint_M7_33diF_Pip", "#009E73"), ("Cirtuvivint_SM08502", "Cirtuvivint_M7_Morph", "#009E73")],
        xlim=(220.0, 1.0), ylim=(-6.9, -11.95),
        title=f"E. Human DYRK1A (3ANR, 2.60 Å; HRM M1 = {redock['DYRK1A_3ANR']['mode1_rmsd_A']:.2f} Å)\n2-Aryl-Pyridine Q=0 Escapes 134× Trap & pH 6.4 Wall",
        ylabel="DYRK1A (3ANR) Vina ΔG (kcal/mol; Up = Tighter)",
        zero_zone_max=15.0,
    )

    # ---------------- PANEL F: CLK1 6ZLN (1.70 A) & CLK2 6FYL (1.95 A) ----------------
    subF = df[(df["target"] == "CLK1_6ZLN") & (~df["source"].str.startswith("RCSB_"))].copy()
    offsetsF = {
        "Cirtuvivint_SM08502": (12, -20, True),
        "Lorecivivint": (-14, 0, True),
        "Cirtuvivint_M6_2FEt_Pip": (-14, -22, True),
        "Cirtuvivint_M7_33diF_Pip": (18, 18, True),
        "Cirtuvivint_M7_4OHPip": (18, -2, True),
        "Cirtuvivint_M7_Morph": (18, -24, True),
        "TG003": (-12, 16, True),
    }
    labelsF = {
        "Cirtuvivint_SM08502": "Cirtuvivint (L+)\n(-11.41, 134×)",
        "Lorecivivint": "Lorecivivint\n(-13.54, 60×)",
        "Cirtuvivint_M6_2FEt_Pip": "Cirt M6 2F-Et (-11.12)",
        "Cirtuvivint_M7_33diF_Pip": "Cirt M7 3,3-diF (Q=0)\n-12.53 (-1.12, p=2e-10!)",
        "Cirtuvivint_M7_4OHPip": "Cirt M7 4-OH (Q=0)\n-11.79 (5/5 hinge!)",
        "Cirtuvivint_M7_Morph": "Cirt M7_Morph (Q=0)\n-11.21 (str 4.4, QED 0.55)",
        "TG003": "TG003 (1.5×)",
    }
    plot_panel(
        axes[1, 2], subF, offsetsF, labelsF,
        [("Cirtuvivint_SM08502", "Cirtuvivint_M7_33diF_Pip", "#009E73"), ("Cirtuvivint_SM08502", "Cirtuvivint_M7_4OHPip", "#009E73"), ("Cirtuvivint_SM08502", "Cirtuvivint_M7_Morph", "#009E73")],
        xlim=(220.0, 1.0), ylim=(-7.1, -14.15),
        title=f"F. Human CLK1 (6ZLN, 1.70 Å; PKB M1 = {redock['CLK1_6ZLN']['mode1_rmsd_A']:.2f} Å)\nQ=0 3,3-diF-Pip & 4-OH-Pip Beat Parent -1.12 / -0.37",
        ylabel="CLK1 (6ZLN) Vina ΔG (kcal/mol; Up = Tighter)",
        zero_zone_max=15.0,
    )
    axes[1, 2].text(
        0.03, 0.04,
        "CLK2 6FYL (1.95 Å) confirms:\n• M7_4OHPip: -10.84 vs -10.61 (5/5 hinge)\n• M7_33diF:  -10.69 vs -10.61 (NS)\n• M7_Morph:  -10.32 (NS p=0.10, 5/5 hinge)",
        transform=axes[1, 2].transAxes, fontsize=7.0, va="bottom", ha="left",
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#F8FAFC", edgecolor="#CBD5E1", alpha=0.94),
    )

    handles = [
        Line2D([0], [0], marker="s", color="w", markerfacecolor="#7C3AED", markeredgecolor="k", markersize=8.5, label="Crystal / Clinical Cationic Parent"),
        Line2D([0], [0], marker="D", color="w", markerfacecolor="#009E73", markeredgecolor="k", markersize=8.5, label="True Zero-Basicity Q=0 (pH 4.6) Winner"),
        Line2D([0], [0], marker="^", color="w", markerfacecolor="#0D9488", markeredgecolor="k", markersize=8.5, label="Aliphatic M7 Morpholine (pKa ~6.6)"),
        Line2D([0], [0], marker="P", color="w", markerfacecolor="#E69F00", markeredgecolor="k", markersize=9.0, label="Goldilocks M6 Fluoro-Amine (pKa 5.8–7.0)"),
        Line2D([0], [0], marker="X", color="w", markerfacecolor="#D55E00", markeredgecolor="k", markersize=9.0, label="M5 N-CH2CF3 Redesign"),
        Line2D([0], [0], marker="*", color="w", markerfacecolor="#64748B", markeredgecolor="k", markersize=11.0, label="Clinical Neutral Benchmark"),
        Line2D([0], [0], linestyle="--", color="#047857", lw=1.5, label="HH pH 5.0 Pareto Frontier"),
    ]
    fig.legend(handles=handles, loc="lower center", ncol=4, fontsize=8.4, frameon=True, facecolor="white", edgecolor="#CBD5E1", bbox_to_anchor=(0.515, 0.006))

    fig.suptitle(
        "Wave 4 3D Kinase ATP-Site Pareto Audit — 15 Human Crystals, 6 Kinase Families, 575 AutoDock Vina Runs (n = 5 Seeds Mean ± 95% t-CI)",
        fontsize=13.8, fontweight="bold", y=0.962, color="#0F172A",
    )
    out_png = FIG_DIR / "fig04_wave4_3d_kinase_pareto_frontier.png"
    save_publication_figure(fig, str(out_png), dpi=300)
    plt.close(fig)
    print(f"Rendered 300-DPI Pareto Frontier -> {out_png}")
    return out_png


def mol_to_acs_png_array(smiles: str, w: int = 720, h: int = 430) -> np.ndarray:
    m = Chem.MolFromSmiles(smiles)
    AllChem.Compute2DCoords(m)
    drawer = rdMolDraw2D.MolDraw2DCairo(w, h)
    opts = drawer.drawOptions()
    try:
        rdMolDraw2D.SetACS1996Mode(opts, 0.72)
    except Exception:
        pass
    opts.bondLineWidth = 1.6
    opts.clearBackground = True
    opts.padding = 0.06
    drawer.DrawMolecule(m)
    drawer.FinishDrawing()
    return mpimg.imread(io.BytesIO(drawer.GetDrawingText()), format="png")


def render_fig05_2d_grid(df: pd.DataFrame) -> Path:
    pick_specs = [
        # Row 1: BCR-ABL1 & EGFR
        ("ABL1_2HYY", "Imatinib_M7_CyclicUrea", "#047857", "ABL1 Q=0 CHAMPION (Beats Imat -0.71, Ile360 2.86 Å)"),
        ("ABL1_2HYY", "Ponatinib_M7_Morph3One", "#047857", "T315I Q=0 UPGRADE (15.7× HH Escape, Str 1.38)"),
        ("EGFR_6LUD", "Osimertinib_M6_FAzet", "#B45309", "EGFR GOLDILOCKS TOP (Beats Parent WT & Triple Mut!)"),
        ("EGFR_6LUD", "Osimertinib_M7_MethoxyEt", "#047857", "EGFR Q=0 ETHER (7.2× HH Escape, Str 4.0, QED 0.32)"),
        # Row 2: EGFR Hero, VEGFR2, ALK
        ("EGFR_6LUD", "Osimertinib_M7_Morph", "#0F766E", "EGFR M7 HERO (NS vs Parent Both; 4/5 Cys797)"),
        ("VEGFR2_4AGD", "Sunitinib_M7_Morph", "#0F766E", "VEGFR2 M7 HERO (-10.78, Beats Parent -1.73, QED 0.66)"),
        ("VEGFR2_4AGD", "Sunitinib_M7_MethoxyEt", "#047857", "VEGFR2 Q=0 ETHER (-9.66, 4.3× HH Escape, 5/5 Hinge)"),
        ("ALK_2XP2", "Crizotinib_M7_NAc", "#047857", "ALK Q=0 CHAMPION (-9.35, Beats Parent p=2.2e-5!)"),
        # Row 3: ALK Isostere & CMGC Truly Q=0 2-Aminopyridine Splicing Kinase Champions
        ("ALK_2XP2", "Crizotinib_M7_THP", "#047857", "ALK Q=0 THP ISOSTERE (-8.96 NS, QED 0.521!)"),
        ("CLK1_6ZLN", "Cirtuvivint_M7_Morph", "#047857", "CMGC Q=0 HERO (13.8× Escape, 6S14 -0.39, QED 0.55)"),
        ("CLK1_6ZLN", "Cirtuvivint_M7_4OHPip", "#047857", "CMGC Q=0 HBD LEAD (Beats CLK1/CLK2/6S14, 5/5!)"),
        ("CLK1_6ZLN", "Cirtuvivint_M7_33diF_Pip", "#047857", "CMGC Q=0 PARETO TOP (CLK1 -12.53, -1.12 p=2e-10!)"),
    ]
    fig, axes = plt.subplots(3, 4, figsize=(19.5, 13.8), facecolor="white")
    fig.subplots_adjust(left=0.02, right=0.98, top=0.90, bottom=0.035, wspace=0.08, hspace=0.31)

    for ax, (tgt, cid, accent, badge) in zip(axes.flat, pick_specs):
        r = df[(df["target"] == tgt) & (df["compound_id"] == cid)].iloc[0]
        img = mol_to_acs_png_array(r["neutral_smiles"])
        ax.imshow(img)
        ax.set_xticks([])
        ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_edgecolor("#CBD5E1")
            sp.set_linewidth(1.1)

        title = cid.replace("_", " ")
        ax.set_title(title, fontsize=10.0, fontweight="bold", color="#0F172A", pad=15)
        ax.text(0.5, 1.015, badge, transform=ax.transAxes, ha="center", va="bottom", fontsize=7.3, fontweight="bold", color=accent)

        pdb = tgt.split("_")[1]
        fam = r["family"]
        q_lbl = "Q=0 (pH 4.6)" if r["OBabel_Q74"] == 0 else f"pKa~{r['pKa_basic']:.1f}"
        sub = (
            f"{fam} ({pdb}): {r['primary_dG_mean']:.2f} ± {r['primary_dG_sd']:.2f} (ΔΔG {r['ddG_vs_parent_kcal']:+.2f})  |  {q_lbl}\n"
            f"HH pH 5.0 Lyso: {r['Kp_Acid_Lyso_HH_pH50']:.1f}×  |  aq80 Str: {r['strain_aq80_kcal']:.1f}  |  QED: {r['QED']:.3f}"
        )
        ax.text(0.5, -0.04, sub, transform=ax.transAxes, ha="center", va="top", fontsize=7.6, color="#334155", linespacing=1.35)

    fig.suptitle(
        "Wave 4 3D Kinase Pareto Audit — ACS-1996 Structure Grid of Zero-Basicity (Q = 0 at pH 4.6) & Goldilocks Winners Across All 6 Kinase Families",
        fontsize=13.2, fontweight="bold", y=0.965, color="#0F172A",
    )
    out_png = FIG_DIR / "fig05_wave4_pareto_winners_2d_grid.png"
    save_publication_figure(fig, str(out_png), dpi=300)
    plt.close(fig)
    print(f"Rendered 300-DPI ACS-1996 2D Structure Grid -> {out_png}")
    return out_png


def main() -> None:
    df = pd.read_csv(RES_DIR / "wave4_docking_pareto_master.csv")
    redock = json.loads((RES_DIR / "wave4_crystal_redocking_validation.json").read_text())
    render_fig04_pareto(df, redock)
    render_fig05_2d_grid(df)


if __name__ == "__main__":
    main()
