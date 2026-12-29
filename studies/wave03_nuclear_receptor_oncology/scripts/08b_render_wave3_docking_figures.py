#!/usr/bin/env python3
"""Render visually polished 300-DPI Publication Figures for Wave 3 3D Docking Pareto Audit:
  - fig04_wave3_3d_docking_pareto_frontier.png (2x2 Pareto frontier across ERa 3ERT/1ERR/7TE7,
    CDK6 5L2S & CDK4 7SJ3, and WT Open-H12 AR-LBD 5T8E with zero-overlap leader-line annotations)
  - fig05_wave3_pareto_winners_2d_grid.png (3x4 ACS-1996 RDKit Cairo 2D depictions + exact n=5 metrics)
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

W3 = Path("/home/yorekms/.gemini/antigravity/scratch/llps-pragmatic-simulations/wave03_nuclear_receptor_oncology")
RES_DIR = W3 / "docking_audit/results"
FIG_DIR = W3 / "docking_audit/figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)


def render_fig04_pareto(df: pd.DataFrame, redock: dict) -> Path:
    set_safe_plot_style()
    fig, axes = plt.subplots(2, 2, figsize=(19.2, 13.6), facecolor="white")
    fig.subplots_adjust(left=0.055, right=0.98, top=0.90, bottom=0.10, wspace=0.22, hspace=0.28)

    C_BLUE = "#0072B2"
    C_GREEN = "#009E73"
    C_VERM = "#D55E00"
    C_ORANGE = "#E69F00"
    C_PURPLE = "#7C3AED"
    C_TEAL = "#0D9488"
    C_GRAY = "#64748B"

    # ---------------- PANEL A: ERa 3ERT (OHT / Tamoxifen / Fulvestrant) ----------------
    axA = axes[0, 0]
    subA = df[df["target"] == "ERA_3ERT"].copy().reset_index(drop=True)
    # Show key active series + Tamoxifen prodrug pair
    showA = [
        "4OH_Tamoxifen", "4OH_Tamoxifen_M5_CF3", "4OH_Tamoxifen_M7_Morph",
        "4OH_Tamoxifen_M6_FAzet", "4OH_Tamoxifen_M6_3FPip_S", "4OH_Tamoxifen_M6_2FEt",
        "Endoxifen", "Fulvestrant", "Bazedoxifene_3ERT", "Tamoxifen_M5_CF3", "Tamoxifen_M7_Morph",
    ]
    subA = subA[subA["compound_id"].isin(showA)].copy()
    for _, r in subA.iterrows():
        t = r["tier"]
        if t == "Redesign_M5":
            col, mk, sz = C_VERM, "X", 125
        elif "Goldilocks" in t:
            col, mk, sz = C_GREEN, "D", 105
        elif t == "Parent_Crystal":
            col, mk, sz = C_PURPLE, "s", 115
        elif t == "Parent_Clinical_Neutral":
            col, mk, sz = C_ORANGE, "*", 195
        else:
            col, mk, sz = C_BLUE, "o", 90
        ec = "#000000" if r["is_pareto_optimal"] else "#334155"
        lw = 1.7 if r["is_pareto_optimal"] else 0.8
        axA.scatter(r["MED1_vs_Lyso_Selectivity"], r["primary_dG_mean"], s=sz, color=col, marker=mk, edgecolor=ec, linewidth=lw, zorder=5)
        axA.errorbar(r["MED1_vs_Lyso_Selectivity"], r["primary_dG_mean"], yerr=r["primary_dG_95CI"], fmt="none", ecolor="#1E293B", elinewidth=1.0, capsize=2.2, zorder=4)

    axA.axvspan(0.60, 1.25, color="#ECFDF5", alpha=0.55, zorder=0)
    axA.text(0.87, -11.02, "Goldilocks pKa 6.6-7.2\n5/5 Asp351 Lock Zone", fontsize=8.0, color="#047857", ha="center", va="top", fontweight="bold")

    # Trajectory arrows from 4OH_Tamoxifen
    p0 = subA[subA["compound_id"] == "4OH_Tamoxifen"].iloc[0]
    for dest, acol in [("4OH_Tamoxifen_M6_3FPip_S", C_GREEN), ("4OH_Tamoxifen_M6_FAzet", C_GREEN), ("4OH_Tamoxifen_M7_Morph", C_GREEN), ("4OH_Tamoxifen_M5_CF3", C_VERM)]:
        p1 = subA[subA["compound_id"] == dest].iloc[0]
        axA.annotate("", xy=(p1["MED1_vs_Lyso_Selectivity"], p1["primary_dG_mean"]),
                     xytext=(p0["MED1_vs_Lyso_Selectivity"], p0["primary_dG_mean"]),
                     arrowprops=dict(arrowstyle="->", color=acol, lw=1.1, alpha=0.65), zorder=2)

    offsets_a = {
        "4OH_Tamoxifen": (14, 18, True),
        "Endoxifen": (14, -22, True),
        "Bazedoxifene_3ERT": (12, 0, False),
        "4OH_Tamoxifen_M6_3FPip_S": (-14, 16, True),
        "4OH_Tamoxifen_M6_FAzet": (-16, 20, True),
        "4OH_Tamoxifen_M7_Morph": (16, 16, True),
        "4OH_Tamoxifen_M6_2FEt": (-12, -20, True),
        "4OH_Tamoxifen_M5_CF3": (-20, 16, True),
        "Tamoxifen_M5_CF3": (-12, -20, True),
        "Tamoxifen_M7_Morph": (16, -20, True),
        "Fulvestrant": (-16, 14, True),
    }
    short_a = {
        "4OH_Tamoxifen": "4-OH-Tamoxifen (OHT)",
        "4OH_Tamoxifen_M6_3FPip_S": "OHT M6 (3S)-3F-Pip\n(-10.61, 5/5)",
        "4OH_Tamoxifen_M6_FAzet": "OHT M6 F-Azet\n(-9.54, strain 4.4)",
        "4OH_Tamoxifen_M7_Morph": "OHT M7 Morph (-9.35)",
        "4OH_Tamoxifen_M6_2FEt": "OHT M6 2F-Et (-8.87)",
        "4OH_Tamoxifen_M5_CF3": "OHT M5_CF3\n(+2.82 cliff, 0/5)",
        "Tamoxifen_M5_CF3": "Tamox M5_CF3 (+2.97)",
        "Tamoxifen_M7_Morph": "Tamox M7 Morph (-9.32)",
        "Endoxifen": "Endoxifen (-9.68)",
        "Fulvestrant": "Fulvestrant (Q=0 SERD)",
        "Bazedoxifene_3ERT": "Bazedoxifene (3ERT)",
    }
    for _, r in subA.iterrows():
        cid = r["compound_id"]
        dx, dy, arr = offsets_a[cid]
        ha = "right" if dx < -5 else "left"
        axA.annotate(
            short_a[cid], (r["MED1_vs_Lyso_Selectivity"], r["primary_dG_mean"]),
            xytext=(dx, dy), textcoords="offset points", fontsize=7.6, ha=ha,
            fontweight="bold" if r["is_pareto_optimal"] or cid in ("4OH_Tamoxifen_M6_FAzet", "4OH_Tamoxifen_M7_Morph", "4OH_Tamoxifen_M5_CF3") else "normal",
            color="#991B1B" if r["tier"] == "Redesign_M5" else "#0F172A",
            arrowprops=dict(arrowstyle="-", color="#94A3B8", lw=0.75) if arr else None,
        )
    axA.set_xscale("log")
    axA.set_xlim(0.14, 2.7)
    axA.set_ylim(-6.1, -11.2)
    axA.set_xlabel("MED1 / Acidic-Lysosome Selectivity Ratio (log; Right = Better)", fontsize=9.4, fontweight="bold")
    axA.set_ylabel("ERα (3ERT) ΔG_app,SB (kcal/mol; Up = Tighter)", fontsize=9.4, fontweight="bold")
    r_3 = redock["ERA_3ERT"]
    axA.set_title(f"A. Human ERα (3ERT, 1.90 Å) — 4-OH-Tamoxifen Asp351 Cliff & Goldilocks Rescue\nRedock OHT Mode 1 = {r_3['mode1_rmsd_A']:.2f} Å | M6 3F-Pip & F-Azet Lock 5/5 Asp351", fontsize=10.0, fontweight="bold", loc="left", pad=8)
    apply_publication_spines(axA, grid_axis="both")

    # ---------------- PANEL B: ERa 1ERR (Raloxifene) & 7TE7 (Elacestrant) ----------------
    axB = axes[0, 1]
    subB1 = df[df["target"] == "ERA_1ERR"].copy()
    subB2 = df[df["target"] == "ERA_7TE7"].copy()
    subB = pd.concat([subB1, subB2], ignore_index=True)
    subB = subB[subB["compound_id"] != "Bazedoxifene_1ERR"].copy()

    for _, r in subB.iterrows():
        is_ral = (r["target"] == "ERA_1ERR")
        if r["tier"] == "Parent_Crystal":
            col, mk, sz = (C_BLUE if is_ral else C_PURPLE), "s", 115
        elif r["tier"] in ("Redesign_M5", "Redesign_33diF_Pip"):
            col, mk, sz = (C_ORANGE if is_ral else C_VERM), "X", 125
        else:
            col, mk, sz = (C_TEAL if is_ral else C_GREEN), ("D" if is_ral else "^"), 105
        ec = "#000000" if r["is_pareto_optimal"] else "#334155"
        lw = 1.6 if r["is_pareto_optimal"] else 0.8
        axB.scatter(r["MED1_vs_Lyso_Selectivity"], r["primary_dG_mean"], s=sz, color=col, marker=mk, edgecolor=ec, linewidth=lw, zorder=5)
        axB.errorbar(r["MED1_vs_Lyso_Selectivity"], r["primary_dG_mean"], yerr=r["primary_dG_95CI"], fmt="none", ecolor="#1E293B", elinewidth=1.0, capsize=2.2, zorder=4)

    # Pareto frontier curves for 1ERR and 7TE7
    pf1 = subB1[subB1["is_pareto_optimal"]].sort_values("MED1_vs_Lyso_Selectivity")
    pf2 = subB2[subB2["is_pareto_optimal"]].sort_values("MED1_vs_Lyso_Selectivity")
    axB.plot(pf1["MED1_vs_Lyso_Selectivity"], pf1["primary_dG_mean"], linestyle="--", color=C_TEAL, lw=1.6, alpha=0.85, zorder=3)
    axB.plot(pf2["MED1_vs_Lyso_Selectivity"], pf2["primary_dG_mean"], linestyle=":", color=C_PURPLE, lw=1.8, alpha=0.85, zorder=3)

    axB.axvspan(0.58, 1.18, color="#ECFDF5", alpha=0.50, zorder=0)
    axB.text(0.84, -11.42, "Goldilocks pKa 6.6-7.2\n5/5 Asp351 Zone", fontsize=8.0, color="#047857", ha="center", va="top", fontweight="bold")

    offsets_b = {
        "Raloxifene": (12, -16, True),
        "Raloxifene_M6_3FPip_R": (-16, 16, True),
        "Raloxifene_M6_3FPip_S": (-22, -6, True),
        "Raloxifene_M6_FAzet": (-22, -14, True),
        "Raloxifene_M7_Morph": (-22, -16, True),
        "Raloxifene_33diF_Pip": (16, -14, True),
        "Elacestrant": (12, 14, True),
        "Elacestrant_M6_2FEt_Sec": (14, 16, True),
        "Elacestrant_M6_FAzet": (18, 16, True),
        "Elacestrant_M7_Morph": (-32, -26, True),
        "Elacestrant_M6_22diFEt_Sec": (14, 14, True),
        "Elacestrant_M5_CF3": (-14, -18, True),
    }
    short_b = {
        "Raloxifene": "Raloxifene (1ERR, -10.90)",
        "Raloxifene_M6_3FPip_R": "Ral (3R)-3F-Pip (-10.67)*",
        "Raloxifene_M6_3FPip_S": "Ral (3S)-3F-Pip (-10.37)",
        "Raloxifene_M6_FAzet": "Ral F-Azet (-9.82, str 5.5)",
        "Raloxifene_M7_Morph": "Ral M7 Morph (-9.27)",
        "Raloxifene_33diF_Pip": "Ral 3,3-diF-Pip (-8.94)",
        "Elacestrant": "Elacestrant (7TE7, -10.99)",
        "Elacestrant_M6_2FEt_Sec": "Elac 2F-Et Sec-NH\n(-10.34, str 6.8)",
        "Elacestrant_M6_FAzet": "Elac F-Azet (-9.48, 2.57 Å)",
        "Elacestrant_M7_Morph": "Elac M7 Morph (-9.21)",
        "Elacestrant_M6_22diFEt_Sec": "Elac 2,2-diFEt (-9.12)",
        "Elacestrant_M5_CF3": "Elac M5_CF3\n(+3.11 cliff!)",
    }
    for _, r in subB.iterrows():
        cid = r["compound_id"]
        dx, dy, arr = offsets_b[cid]
        ha = "right" if dx < -5 else "left"
        axB.annotate(
            short_b[cid], (r["MED1_vs_Lyso_Selectivity"], r["primary_dG_mean"]),
            xytext=(dx, dy), textcoords="offset points", fontsize=7.4, ha=ha,
            fontweight="bold" if cid in ("Raloxifene_M6_3FPip_R", "Raloxifene_M6_FAzet", "Elacestrant_M6_2FEt_Sec", "Elacestrant_M5_CF3") else "normal",
            color="#991B1B" if cid == "Elacestrant_M5_CF3" else "#0F172A",
            arrowprops=dict(arrowstyle="-", color="#94A3B8", lw=0.75) if arr else None,
        )
    axB.set_xscale("log")
    axB.set_xlim(0.14, 2.55)
    axB.set_ylim(-7.3, -11.55)
    axB.set_xlabel("MED1 / Acidic-Lysosome Selectivity Ratio (log; Right = Better)", fontsize=9.4, fontweight="bold")
    axB.set_ylabel("ERα (1ERR / 7TE7) ΔG_app,SB (kcal/mol; Up = Tighter)", fontsize=9.4, fontweight="bold")
    r_1, r_7 = redock["ERA_1ERR"], redock["ERA_7TE7"]
    axB.set_title(f"B. Human ERα 1ERR (RAL {r_1['mode1_rmsd_A']:.2f} Å) & 7TE7 (Elacestrant {r_7['mode1_rmsd_A']:.2f} Å)\nEnantioselective (3R)-3F-Pip & Sec-NH 2F-Et Rescue Asp351 Across Scaffolds", fontsize=10.0, fontweight="bold", loc="left", pad=8)
    apply_publication_spines(axB, grid_axis="both")

    # ---------------- PANEL C: CDK6 (5L2S) & Active CDK4-Cyclin D3 (7SJ3) ----------------
    axC = axes[1, 0]
    subC6 = df[df["target"] == "CDK6_5L2S"].copy()
    subC4 = df[df["target"] == "CDK4_7SJ3"].copy()
    subC = pd.concat([subC6, subC4], ignore_index=True)

    for _, r in subC.iterrows():
        is_c4 = (r["target"] == "CDK4_7SJ3")
        is_parent = r["tier"].startswith("Parent")
        if is_parent:
            col, mk, sz = (C_PURPLE if is_c4 else C_BLUE), ("s" if is_c4 else "o"), 105
        elif "M5" in r["tier"]:
            col, mk, sz = C_VERM, "X", 115
        else:
            col, mk, sz = (C_GREEN if is_c4 else C_TEAL), ("D" if is_c4 else "^"), 110
        ec = "#000000" if r["is_pareto_optimal"] else "#334155"
        lw = 1.7 if r["is_pareto_optimal"] else 0.8
        axC.scatter(r["MED1_vs_Lyso_Selectivity"], r["primary_dG_mean"], s=sz, color=col, marker=mk, edgecolor=ec, linewidth=lw, zorder=5)
        axC.errorbar(r["MED1_vs_Lyso_Selectivity"], r["primary_dG_mean"], yerr=r["primary_dG_95CI"], fmt="none", ecolor="#1E293B", elinewidth=1.0, capsize=2.2, zorder=4)

    # Horizontal flat arrows proving ZERO penalty at solvent-exposed Asp104/Asp99!
    c_idx = subC.set_index("compound_id")
    for src, dst, col in [
        ("Abemaciclib_CDK4", "Abemaciclib_M7_Morph_CDK4", C_GREEN),
        ("Abemaciclib_CDK4", "Abemaciclib_33diF_Pip_CDK4", C_GREEN),
        ("Abemaciclib_CDK6", "Abemaciclib_M7_Morph_CDK6", C_TEAL),
        ("Abemaciclib_CDK6", "Abemaciclib_33diF_Pip_CDK6", C_TEAL),
        ("Palbociclib_CDK4", "Palbociclib_M7_Morph_CDK4", C_GREEN),
        ("Palbociclib_CDK6", "Palbociclib_M7_Morph_CDK6", C_TEAL),
        ("Palbociclib_CDK6", "Palbociclib_M5_CF3_CDK6", C_VERM),
    ]:
        p0, p1 = c_idx.loc[src], c_idx.loc[dst]
        axC.annotate("", xy=(p1["MED1_vs_Lyso_Selectivity"], p1["primary_dG_mean"]),
                     xytext=(p0["MED1_vs_Lyso_Selectivity"], p0["primary_dG_mean"]),
                     arrowprops=dict(arrowstyle="->", color=col, lw=1.2, alpha=0.65), zorder=2)

    axC.axvspan(1.05, 1.75, color="#ECFDF5", alpha=0.55, zorder=0)
    axC.text(1.36, -12.66, "ZERO Affinity Loss!\n62-69× Selectivity Gain", fontsize=8.0, color="#047857", ha="center", va="top", fontweight="bold")

    offsets_c = {
        "Abemaciclib_CDK4": (12, 12, True),
        "Abemaciclib_CDK6": (12, -16, True),
        "Abemaciclib_33diF_Pip_CDK4": (-28, 12, True),
        "Abemaciclib_M7_Morph_CDK4": (-22, -16, True),
        "Abemaciclib_33diF_Pip_CDK6": (14, 10, True),
        "Abemaciclib_M7_Morph_CDK6": (-18, -16, True),
        "Palbociclib_CDK4": (12, 12, True),
        "Palbociclib_CDK6": (12, -10, True),
        "Palbociclib_M7_Morph_CDK4": (-18, 14, True),
        "Palbociclib_M5_CF3_CDK4": (14, -4, True),
        "Palbociclib_M7_Morph_CDK6": (-18, -12, True),
        "Palbociclib_M5_CF3_CDK6": (14, -14, True),
        "Ribociclib_CDK4": (-12, -18, True),
        "Ribociclib_CDK6": (12, -12, True),
        "Ribociclib_M7_Morph_CDK4": (-18, -14, True),
        "Ribociclib_M7_Morph_CDK6": (-18, -14, True),
    }
    short_c = {
        "Abemaciclib_CDK4": "Abemaciclib CDK4\n(Q=+2, Lyso 179×)",
        "Abemaciclib_CDK6": "Abemaciclib CDK6 (-11.00)",
        "Abemaciclib_33diF_Pip_CDK4": "Abem 3,3-diF-Pip CDK4 (-11.92)",
        "Abemaciclib_M7_Morph_CDK4": "Abem M7_Morph CDK4 (-11.78)",
        "Abemaciclib_33diF_Pip_CDK6": "Abem 3,3-diF CDK6 (-11.15)",
        "Abemaciclib_M7_Morph_CDK6": "Abem M7_Morph CDK6 (-11.07)",
        "Palbociclib_CDK4": "Palbo CDK4 (-10.03)",
        "Palbociclib_CDK6": "Palbo CDK6 (-9.38)",
        "Palbociclib_M7_Morph_CDK4": "Palbo M7_Morph CDK4 (-10.07)",
        "Palbociclib_M5_CF3_CDK4": "Palbo M5 CDK4 (-9.92)",
        "Palbociclib_M7_Morph_CDK6": "Palbo M7_Morph CDK6 (-9.46)",
        "Palbociclib_M5_CF3_CDK6": "Palbo M5 CDK6 (+0.65 pen.)",
        "Ribociclib_CDK4": "Ribo CDK4 (-9.62)",
        "Ribociclib_CDK6": "Ribo CDK6 (-8.51)",
        "Ribociclib_M7_Morph_CDK4": "Ribo M7 CDK4 (-9.68)",
        "Ribociclib_M7_Morph_CDK6": "Ribo M7 CDK6 (-8.73)",
    }
    for _, r in subC.iterrows():
        cid = r["compound_id"]
        dx, dy, arr = offsets_c[cid]
        ha = "right" if dx < -5 else "left"
        axC.annotate(
            short_c[cid], (r["MED1_vs_Lyso_Selectivity"], r["primary_dG_mean"]),
            xytext=(dx, dy), textcoords="offset points", fontsize=7.2, ha=ha,
            fontweight="bold" if "Abemaciclib_M7" in cid or "Abemaciclib_33diF" in cid or "Palbociclib_M7" in cid else "normal",
            color="#991B1B" if cid == "Palbociclib_M5_CF3_CDK6" else "#0F172A",
            arrowprops=dict(arrowstyle="-", color="#94A3B8", lw=0.7) if arr else None,
        )
    axC.set_xscale("log")
    axC.set_xlim(0.013, 3.3)
    axC.set_ylim(-8.05, -12.78)
    axC.set_xlabel("MED1 / Acidic-Lysosome Selectivity Ratio (log; Right = Better)", fontsize=9.4, fontweight="bold")
    axC.set_ylabel("CDK6 (5L2S) / CDK4 (7SJ3) Vina Affinity (kcal/mol; Up = Tighter)", fontsize=9.4, fontweight="bold")
    r_6, r_4 = redock["CDK6_5L2S"], redock["CDK4_7SJ3"]
    axC.set_title(f"C. Human CDK6 (5L2S, {r_6['mode1_rmsd_A']:.2f} Å) & CDK4–CycD3 (7SJ3, {r_4['best_rmsd_mode']['heavy_atom_rmsd_A']:.2f} Å)\nSolvent-Exposed Asp104/Asp99 Allows Q=0 M7_Morph & 3,3-diF-Pip with ZERO Loss", fontsize=10.0, fontweight="bold", loc="left", pad=8)
    apply_publication_spines(axC, grid_axis="both")

    # ---------------- PANEL D: Human WT Open-H12 AR-LBD (5T8E 671-889) vs MD_Kp_ARV7_MED1 ----------------
    axD = axes[1, 1]
    subD = df[df["target"] == "ARLBD_5T8E_OpenH12"].copy().reset_index(drop=True)
    for _, r in subD.iterrows():
        t = r["tier"]
        if t in ("AR_NTD_Control", "AR_NTD_Anionic_Redesign"):
            col, mk, sz = C_PURPLE, "*", 180
        elif t == "Endogenous_Control":
            col, mk, sz = C_GRAY, "v", 90
        elif t in ("Parent_Crystal", "Parent_Clinical"):
            col, mk, sz = C_BLUE, "s", 105
        elif t == "Redesign_M4":
            col, mk, sz = C_ORANGE, "X", 115
        else:
            col, mk, sz = C_GREEN, "D", 105
        ec = "#000000" if r["is_pareto_optimal"] else "#334155"
        lw = 1.7 if r["is_pareto_optimal"] else 0.8
        axD.scatter(r["MD_Kp_ARV7_MED1"], r["primary_dG_mean"], s=sz, color=col, marker=mk, edgecolor=ec, linewidth=lw, zorder=5)
        axD.errorbar(r["MD_Kp_ARV7_MED1"], r["primary_dG_mean"], yerr=r["primary_dG_95CI"], fmt="none", ecolor="#1E293B", elinewidth=1.0, capsize=2.2, zorder=4)

    pfD = subD[subD["is_pareto_optimal"]].sort_values("MD_Kp_ARV7_MED1")
    axD.plot(pfD["MD_Kp_ARV7_MED1"], pfD["primary_dG_mean"], linestyle="--", color=C_GREEN, lw=1.6, alpha=0.85, zorder=3)

    d_idx = subD.set_index("compound_id")
    p_enz = d_idx.loc["Enzalutamide_OpenH12"]
    for dst, acol in [
        ("Enzalutamide_M4_Tetrazole_OpenH12", C_GREEN),
        ("Enzalutamide_M4_OHIsoxazole_OpenH12", C_GREEN),
        ("Enzalutamide_Bz_COOH_OpenH12", C_TEAL),
        ("Enzalutamide_M4_cMod_OpenH12", C_ORANGE),
    ]:
        p1 = d_idx.loc[dst]
        axD.annotate("", xy=(p1["MD_Kp_ARV7_MED1"], p1["primary_dG_mean"]),
                     xytext=(p_enz["MD_Kp_ARV7_MED1"], p_enz["primary_dG_mean"]),
                     arrowprops=dict(arrowstyle="->", color=acol, lw=1.2, alpha=0.7), zorder=2)

    p_epi0, p_epi1 = d_idx.loc["EPI_7386_Masofaniten_OpenH12"], d_idx.loc["EPI_7386_Triflamide_OpenH12"]
    axD.annotate("", xy=(p_epi1["MD_Kp_ARV7_MED1"], p_epi1["primary_dG_mean"]),
                 xytext=(p_epi0["MD_Kp_ARV7_MED1"], p_epi0["primary_dG_mean"]),
                 arrowprops=dict(arrowstyle="->", color=C_PURPLE, lw=1.4), zorder=2)

    # Callout box noting closed-H12 agonist-switch barrier
    axD.text(
        0.025, 0.04,
        "Closed-H12 Agonist-Switch Control (5T8E / 1Z95):\n"
        "• DHT prefers closed H12 (-11.12 vs -6.43 kcal/mol)\n"
        "• (R)-Bicalutamide switches agonist on W741L 1Z95 (-10.62)\n"
        "• Enzalutamide & M4 anions clash closed H12 (+3.9 to +17.4)\n"
        "  → proves full H12-displacement antagonism!",
        transform=axD.transAxes, fontsize=7.2, va="bottom", ha="left",
        bbox=dict(boxstyle="round,pad=0.4", facecolor="#FEF3C7", edgecolor="#D97706", alpha=0.92),
        color="#78350F",
    )

    offsets_d = {
        "Bicalutamide_R_OpenH12": (12, 8, True),
        "Darolutamide_OpenH12": (12, 14, True),
        "DHT_1Z95_OpenH12": (10, -4, False),
        "Enzalutamide_OpenH12": (-16, 16, True),
        "Enzalutamide_M4_cMod_OpenH12": (-16, -24, True),
        "Enzalutamide_M4_Tetrazole_OpenH12": (24, 18, True),
        "Enzalutamide_M4_OHIsoxazole_OpenH12": (14, -10, True),
        "Enzalutamide_M4_Triflamide_OpenH12": (10, -14, True),
        "Enzalutamide_M4_AcylSulfon_OpenH12": (-10, -16, True),
        "Enzalutamide_Bz_Tetrazole_OpenH12": (12, 18, True),
        "Enzalutamide_Bz_COOH_OpenH12": (14, 30, True),
        "Apalutamide_OpenH12": (-16, -4, True),
        "Apalutamide_M4_cMod_OpenH12": (-14, 18, True),
        "Apalutamide_M4_Tetrazole_OpenH12": (12, -16, True),
        "Apalutamide_M4_OHIsoxazole_OpenH12": (12, -14, True),
        "EPI_7386_Masofaniten_OpenH12": (-18, 14, True),
        "EPI_7386_Triflamide_OpenH12": (-16, 18, True),
    }
    short_d = {
        "Bicalutamide_R_OpenH12": "(R)-Bicalutamide (-8.39)",
        "Darolutamide_OpenH12": "Darolutamide\n(-8.12, 5/5 Arg752)",
        "DHT_1Z95_OpenH12": "DHT (open H12)",
        "Enzalutamide_OpenH12": "Enzalutamide (-7.21)",
        "Enzalutamide_M4_cMod_OpenH12": "Enza M4_cMod\n(-6.37, dom.)",
        "Enzalutamide_M4_Tetrazole_OpenH12": "Enza M4_Tetrazole\n(-6.74, str 2.1, 7.0×)",
        "Enzalutamide_M4_OHIsoxazole_OpenH12": "Enza M4_OH-Isox\n(-6.59, 9.7×!)",
        "Enzalutamide_M4_Triflamide_OpenH12": "Enza M4_Trifl (-5.88)",
        "Enzalutamide_M4_AcylSulfon_OpenH12": "Enza M4_AcylS (-5.77)",
        "Enzalutamide_Bz_Tetrazole_OpenH12": "Enza Bz_Tetr (8.6×)",
        "Enzalutamide_Bz_COOH_OpenH12": "Enza Bz_COOH (-6.78)",
        "Apalutamide_OpenH12": "Apalutamide (-6.55)",
        "Apalutamide_M4_cMod_OpenH12": "Apal M4_cMod (-6.86)",
        "Apalutamide_M4_Tetrazole_OpenH12": "Apal M4_Tetr (5.7×)",
        "Apalutamide_M4_OHIsoxazole_OpenH12": "Apal M4_Isox (7.9×)",
        "EPI_7386_Masofaniten_OpenH12": "EPI-7386 (AR-NTD, 9.3×)",
        "EPI_7386_Triflamide_OpenH12": "EPI-7386 Triflamide\n(Q=-1, 13.5× AR-V7!)",
    }
    for _, r in subD.iterrows():
        cid = r["compound_id"]
        dx, dy, arr = offsets_d[cid]
        ha = "right" if dx < -5 else "left"
        axD.annotate(
            short_d[cid], (r["MD_Kp_ARV7_MED1"], r["primary_dG_mean"]),
            xytext=(dx, dy), textcoords="offset points", fontsize=7.2, ha=ha,
            fontweight="bold" if r["is_pareto_optimal"] or cid == "EPI_7386_Triflamide_OpenH12" else "normal",
            color="#5B21B6" if "EPI_7386" in cid else "#0F172A",
            arrowprops=dict(arrowstyle="-", color="#94A3B8", lw=0.7) if arr else None,
        )
    axD.set_xscale("log")
    axD.set_xlim(1.1, 21.0)
    axD.set_ylim(-4.65, -9.05)
    axD.set_xlabel("Explicit CALVADOS-2 MD AR-V7 (CE3) + MED1 Partitioning Kp (log; Right = Higher)", fontsize=9.4, fontweight="bold")
    axD.set_ylabel("WT Open-H12 AR-LBD (5T8E 671–889) Affinity (kcal/mol; Up = Tighter)", fontsize=9.4, fontweight="bold")
    axD.set_title("D. Human WT Open-H12 AR-LBD (5T8E 671–889) vs. AR-V7 + MED1 Slab Kp\nAromatic-Anion M4_Tetrazole & M4_OH-Isoxazole Beat M4_cMod; EPI-7386 Triflamide Hits 13.5×", fontsize=10.0, fontweight="bold", loc="left", pad=8)
    apply_publication_spines(axD, grid_axis="both")

    handles = [
        Line2D([0], [0], marker="s", color="w", markerfacecolor=C_PURPLE, markeredgecolor="k", markersize=8.5, label="Crystal / Clinical Parent"),
        Line2D([0], [0], marker="D", color="w", markerfacecolor=C_GREEN, markeredgecolor="k", markersize=8.5, label="Goldilocks / M7 / Aromatic-Anion Winner"),
        Line2D([0], [0], marker="X", color="w", markerfacecolor=C_VERM, markeredgecolor="k", markersize=9.5, label="M5_CF3 Cliff / Dominated Control"),
        Line2D([0], [0], marker="*", color="w", markerfacecolor=C_PURPLE, markeredgecolor="k", markersize=11, label="Fulvestrant (SERD) / EPI-7386 (AR-NTD)"),
        Line2D([0], [0], linestyle="--", color=C_GREEN, lw=1.6, label="Empirical Pareto Frontier"),
    ]
    fig.legend(handles=handles, loc="lower center", ncol=5, fontsize=8.6, frameon=True, facecolor="white", edgecolor="#CBD5E1", bbox_to_anchor=(0.51, 0.01))

    fig.suptitle(
        "Wave 3 3D Structure-Based Pareto Audit — ERα (3ERT/1ERR/7TE7), CDK6/CDK4 (5L2S/7SJ3) & AR-LBD (5T8E Open-H12 / 1Z95) (n = 5 Seeds Mean ± 95% t-CI)",
        fontsize=13.4, fontweight="bold", y=0.968, color="#0F172A",
    )
    out_png = FIG_DIR / "fig04_wave3_3d_docking_pareto_frontier.png"
    save_publication_figure(fig, str(out_png), dpi=300)
    plt.close(fig)
    print(f"Rendered 300-DPI Pareto Frontier -> {out_png}")
    return out_png


def mol_to_acs_png_array(smiles: str, w: int = 720, h: int = 440) -> np.ndarray:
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
        # Row 1: ERa Goldilocks Asp351 Winners across all 3 clinical scaffolds
        ("4OH_Tamoxifen_M6_3FPip_S", "#047857", "3ERT PARETO WINNER (Beats OHT -0.93)"),
        ("4OH_Tamoxifen_M6_FAzet", "#047857", "3ERT LOW-STRAIN WINNER (4.43 kcal/mol)"),
        ("Raloxifene_M6_3FPip_R", "#047857", "1ERR ENANTIO-WINNER (2.85 Å Asp351)"),
        ("Elacestrant_M6_2FEt_Sec", "#047857", "7TE7 ORAL SERD WINNER (Sec-NH -2.46 vs M5)"),
        # Row 2: CDK6/CDK4 Solvent-Exposed Zero-Penalty Winners vs Dication Parent
        ("Abemaciclib_CDK6", "#B91C1C", "Parent Dication (Q=+2, Lyso 179× Trap)"),
        ("Abemaciclib_M7_Morph_CDK6", "#047857", "CDK6/4 ZERO-LOSS HERO (62× Sel, QED 0.43)"),
        ("Abemaciclib_33diF_Pip_CDK6", "#047857", "CDK6/4 PARETO TOP (69× Sel, Str 6.4–6.8)"),
        ("Palbociclib_M7_Morph_CDK6", "#047857", "CLASS UPGRADE (Beats M5_CF3, QED 0.593)"),
        # Row 3: Prostate AR-LBD Open-H12 & AR-V7/MED1 Aromatic-Anion Winners
        ("Enzalutamide_OpenH12", "#1D4ED8", "Parent CRPC Antagonist (MD AR-V7 4.4×)"),
        ("Enzalutamide_M4_Tetrazole_OpenH12", "#047857", "AR-LBD PARETO WINNER (Str 2.1, AR-V7 7.0×)"),
        ("Enzalutamide_M4_OHIsoxazole_OpenH12", "#047857", "AR-V7 PARETO TOP (9.7× > EPI-7386!)"),
        ("EPI_7386_Triflamide_OpenH12", "#5B21B6", "ZERO-ΔTPSA AR-NTD LEAD (AR-V7 13.5×!)"),
    ]
    dmap = df.set_index("compound_id")
    fig, axes = plt.subplots(3, 4, figsize=(19.0, 13.4), facecolor="white")
    fig.subplots_adjust(left=0.02, right=0.98, top=0.90, bottom=0.035, wspace=0.08, hspace=0.30)

    for ax, (cid, accent, badge) in zip(axes.flat, pick_specs):
        r = dmap.loc[cid]
        img = mol_to_acs_png_array(r["SMILES_neutral"])
        ax.imshow(img)
        ax.set_xticks([])
        ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_edgecolor("#CBD5E1")
            sp.set_linewidth(1.1)

        title = cid.replace("_CDK6", "").replace("_OpenH12", "").replace("_", " ")
        ax.set_title(title, fontsize=10.3, fontweight="bold", color="#0F172A", pad=15)
        ax.text(0.5, 1.015, badge, transform=ax.transAxes, ha="center", va="bottom", fontsize=7.9, fontweight="bold", color=accent)

        if r["target"].startswith("ERA_"):
            pdb = r["target"].split("_")[1]
            sub = f"{pdb} ΔG_SB: {r['primary_dG_mean']:.2f} ± {r['primary_dG_sd']:.2f}  |  ΔΔG {r['ddG_vs_parent_kcal']:+.2f}\nAsp351: {r['primary_anchor_mean_A']:.2f} Å ({r['canonical_lock_rate']})  |  MED1/Lyso: {r['MED1_vs_Lyso_Selectivity']:.2f}×"
        elif r["target"] == "CDK6_5L2S":
            c4 = dmap.loc[cid.replace("_CDK6", "_CDK4")]
            sub = f"CDK6: {r['primary_dG_mean']:.2f}  |  CDK4: {c4['primary_dG_mean']:.2f} kcal/mol (5/5 Hinge)\nLyso Kp: {r['Kp_Acid_Lyso']:.1f}×  |  MED1/Lyso: {r['MED1_vs_Lyso_Selectivity']:.2f}×  |  QED: {r['QED']:.3f}"
        else:
            sub = f"Open-H12: {r['primary_dG_mean']:.2f} ± {r['primary_dG_sd']:.2f}  |  aq80 str: {r['strain_aq80_kcal']:.2f}\nMD AR-V7 Kp: {r['MD_Kp_ARV7_MED1']:.2f}×  |  Lyso: {r['Kp_Acid_Lyso']:.2f}×  |  TPSA: {r['TPSA']:.0f}"
        ax.text(0.5, -0.04, sub, transform=ax.transAxes, ha="center", va="top", fontsize=7.8, color="#334155", linespacing=1.35)

    fig.suptitle(
        "Wave 3 3D Docking Pareto Audit — ACS-1996 Structure Grid of ERα Goldilocks, CDK4/6 Zero-Loss & AR-V7 Bioisostere Winners",
        fontsize=13.5, fontweight="bold", y=0.965, color="#0F172A",
    )
    out_png = FIG_DIR / "fig05_wave3_pareto_winners_2d_grid.png"
    save_publication_figure(fig, str(out_png), dpi=300)
    plt.close(fig)
    print(f"Rendered 300-DPI ACS-1996 2D Structure Grid -> {out_png}")
    return out_png


def main() -> None:
    df = pd.read_csv(RES_DIR / "wave3_docking_pareto_master.csv")
    redock = json.loads((RES_DIR / "wave3_crystal_redocking_validation.json").read_text())
    render_fig04_pareto(df, redock)
    render_fig05_2d_grid(df)


if __name__ == "__main__":
    main()
