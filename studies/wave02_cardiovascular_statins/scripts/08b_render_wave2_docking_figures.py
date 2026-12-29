#!/usr/bin/env python3
"""Render visually polished 300-DPI Publication Figures for Wave 2 3D Docking Pareto Audit:
  - fig04_wave2_3d_docking_pareto_frontier.png (zero-overlap leader-line annotations, n=5 95% t-CIs)
  - fig05_wave2_pareto_winners_2d_grid.png (ACS-1996 RDKit Cairo depictions in clean 3x4 Matplotlib layout)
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

W2 = Path("/home/yorekms/.gemini/antigravity/scratch/llps-pragmatic-simulations/wave02_cv_arb_bb_statin")
RES_DIR = W2 / "docking_audit/results"
FIG_DIR = W2 / "docking_audit/figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)


def render_fig04_pareto(df: pd.DataFrame, redock: dict) -> Path:
    set_safe_plot_style()
    fig, axes = plt.subplots(1, 3, figsize=(20.2, 7.2), facecolor="white")
    fig.subplots_adjust(left=0.05, right=0.985, top=0.83, bottom=0.14, wspace=0.25)

    C_BLUE = "#0072B2"
    C_GREEN = "#009E73"
    C_VERM = "#D55E00"
    C_ORANGE = "#E69F00"
    C_PURPLE = "#7C3AED"
    C_GRAY = "#64748B"

    # ---------------- PANEL A: HMGCR 1HWK ----------------
    axA = axes[0]
    subA = df[df["target"] == "HMGCR_1HWK"].copy().reset_index(drop=True)
    for _, r in subA.iterrows():
        t = r["tier"]
        if t == "Negative_Prodrug":
            col, mk, sz = C_GRAY, "X", 100
        elif "Redesign" in t:
            col, mk, sz = C_GREEN, "D", 105
        elif t == "Parent_Crystal":
            col, mk, sz = C_VERM, "s", 115
        else:
            col, mk, sz = C_BLUE, "o", 90
        ec = "#000000" if r["is_pareto_optimal"] else "#334155"
        lw = 1.7 if r["is_pareto_optimal"] else 0.8
        axA.scatter(r["Kp_Muscle_Sink"], r["primary_dG_mean"], s=sz, color=col, marker=mk, edgecolor=ec, linewidth=lw, zorder=5)
        axA.errorbar(r["Kp_Muscle_Sink"], r["primary_dG_mean"], yerr=r["primary_dG_95CI"], fmt="none", ecolor="#1E293B", elinewidth=1.0, capsize=2.2, zorder=4)

    pfA = subA[subA["is_pareto_optimal"]].sort_values("Kp_Muscle_Sink")
    axA.plot(pfA["Kp_Muscle_Sink"], pfA["primary_dG_mean"], linestyle="--", color=C_GREEN, linewidth=1.6, alpha=0.85, zorder=3)

    for dest in ("Atorvastatin_M4_Fsp3", "Atorvastatin_M4_Pyridine", "Atorvastatin_M4_Polar"):
        p0 = subA[subA["compound_id"] == "Atorvastatin"].iloc[0]
        p1 = subA[subA["compound_id"] == dest].iloc[0]
        axA.annotate("", xy=(p1["Kp_Muscle_Sink"], p1["primary_dG_mean"]),
                     xytext=(p0["Kp_Muscle_Sink"], p0["primary_dG_mean"]),
                     arrowprops=dict(arrowstyle="->", color="#059669", lw=1.0, alpha=0.55), zorder=2)

    offsets_a = {
        "Atorvastatin": (-8, 18, True),
        "Atorvastatin_M4_Fsp3": (-6, 26, True),
        "Atorvastatin_M4_Pyridine": (-34, 16, True),
        "Atorvastatin_M4_Polar": (-16, -24, True),
        "Rosuvastatin": (10, -18, True),
        "Pravastatin": (2, -22, True),
        "Fluvastatin": (12, -6, True),
        "Fluvastatin_M4_Fsp3": (12, -14, True),
        "Pitavastatin": (12, -10, True),
        "Pitavastatin_M4_Fsp3": (-18, 18, True),
        "Simvastatin_Acid": (12, -6, False),
        "Simvastatin_Lactone": (-4, 16, True),
    }
    for _, r in subA.iterrows():
        dx, dy, arr = offsets_a[r["compound_id"]]
        ha = "right" if dx < -10 else ("center" if abs(dx) <= 6 else "left")
        lbl = r["compound_id"].replace("Atorvastatin_", "Atorv. ").replace("Fluvastatin_", "Fluv. ").replace("Pitavastatin_", "Pitav. ").replace("_", " ")
        axA.annotate(
            lbl, (r["Kp_Muscle_Sink"], r["primary_dG_mean"]),
            xytext=(dx, dy), textcoords="offset points", fontsize=7.5, ha=ha,
            fontweight="bold" if r["is_pareto_optimal"] else "normal", color="#0F172A",
            arrowprops=dict(arrowstyle="-", color="#94A3B8", lw=0.75) if arr else None,
        )

    axA.set_xscale("log")
    axA.set_xlim(0.38, 120)
    axA.set_ylim(-6.35, -9.85)
    axA.set_xlabel("Skeletal-Muscle Arg-Rich Sink Kp (log; Left = Safer)", fontsize=9.2, fontweight="bold")
    axA.set_ylabel("HMGCR (1HWK) Vina Affinity (kcal/mol; Up = Tighter)", fontsize=9.2, fontweight="bold")
    r_hmg = redock["HMGCR_1HWK"]
    axA.set_title(f"A. Human HMGCR (1HWK, 2.22 Å)\nRedock 117 Mode 1 = {r_hmg['mode1_rmsd_A']:.2f} Å | M4_Fsp3 & M4_Pyridine Pareto", fontsize=9.8, fontweight="bold", loc="left", pad=8)
    apply_publication_spines(axA, grid_axis="both")

    # ---------------- PANEL B: BETA1-AR 7BVQ ----------------
    axB = axes[1]
    subB = df[df["target"] == "BETA1AR_7BVQ"].copy().reset_index(drop=True)
    for _, r in subB.iterrows():
        t = r["tier"]
        if t == "Redesign_M5":
            col, mk, sz = C_VERM, "X", 120
        elif "Goldilocks" in t:
            col, mk, sz = C_GREEN, "D", 105
        elif t in ("Parent_Crystal", "Parent_GDMT"):
            col, mk, sz = C_PURPLE, "s", 110
        else:
            col, mk, sz = C_BLUE, "o", 85
        ec = "#000000" if r["is_pareto_optimal"] else "#334155"
        lw = 1.7 if r["is_pareto_optimal"] else 0.8
        axB.scatter(r["MD_RyR2_HF_Shock_Pct"], r["primary_dG_mean"], s=sz, color=col, marker=mk, edgecolor=ec, linewidth=lw, zorder=5)
        axB.errorbar(r["MD_RyR2_HF_Shock_Pct"], r["primary_dG_mean"], yerr=r["primary_dG_95CI"], fmt="none", ecolor="#1E293B", elinewidth=1.0, capsize=2.2, zorder=4)

    pfB = subB[subB["is_pareto_optimal"]].sort_values("MD_RyR2_HF_Shock_Pct")
    axB.plot(pfB["MD_RyR2_HF_Shock_Pct"], pfB["primary_dG_mean"], linestyle="--", color=C_GREEN, linewidth=1.6, alpha=0.85, zorder=3)

    axB.axvspan(0, 12.0, color="#ECFDF5", alpha=0.60, zorder=0)
    axB.text(6.0, -10.95, "HF-Buffered\nGoldilocks Zone", fontsize=7.8, color="#047857", ha="center", va="top", fontweight="bold")

    offsets_b = {
        "Carvedilol_S": (-14, -20, True),
        "Nebivolol_d": (0, 14, True),
        "Carazolol_S": (-10, -2, False),
        "Carvedilol_M7_Morph": (14, 14, True),
        "Carvedilol_M6_BetaF_Sec": (18, -22, True),
        "Carvedilol_M6_2FEt": (22, 6, True),
        "Carvedilol_M6_BetaF2_Sec": (14, 12, True),
        "Carvedilol_M6_22diFEt": (14, -14, True),
        "Carvedilol_M5_CF3": (12, -4, False),
        "Metoprolol_M7_Morph": (10, -4, False),
        "Propranolol_S": (-10, 0, False),
        "Atenolol_S": (-10, 4, False),
        "Sotalol_S": (-10, 2, False),
        "Metoprolol_S": (-10, -10, False),
    }
    for _, r in subB.iterrows():
        dx, dy, arr = offsets_b[r["compound_id"]]
        ha = "right" if dx < -5 else ("center" if dx == 0 else "left")
        lbl = r["compound_id"].replace("Carvedilol_", "Carv. ")
        if lbl.endswith("_S"):
            lbl = lbl[:-2] + " (S)"
        elif lbl.endswith("_d"):
            lbl = lbl[:-2] + " (d)"
        lbl = lbl.replace("_", " ")
        axB.annotate(
            lbl, (r["MD_RyR2_HF_Shock_Pct"], r["primary_dG_mean"]),
            xytext=(dx, dy), textcoords="offset points", fontsize=7.4, ha=ha,
            fontweight="bold" if r["is_pareto_optimal"] or r["compound_id"] == "Carvedilol_M6_BetaF_Sec" else "normal",
            color="#0F172A",
            arrowprops=dict(arrowstyle="-", color="#94A3B8", lw=0.75) if arr else None,
        )

    axB.set_xlim(-2.5, 48.0)
    axB.set_ylim(-5.85, -11.25)
    axB.set_xlabel("HF RyR2 (+6pS) Electrostatic Shock Drift (%; Left = Buffered)", fontsize=9.2, fontweight="bold")
    axB.set_ylabel("Human β1-AR (7BVQ) ΔG_app,SB (kcal/mol; Up = Tighter)", fontsize=9.2, fontweight="bold")
    r_b1 = redock["BETA1AR_7BVQ"]
    axB.set_title(f"B. Human β1-AR (7BVQ, 2.50 Å)\nRedock CAU Mode 1 = {r_b1['mode1_rmsd_A']:.2f} Å | M7_Morph Rescues M5 Cliff", fontsize=9.8, fontweight="bold", loc="left", pad=8)
    apply_publication_spines(axB, grid_axis="both")

    # ---------------- PANEL C: AT1R 4YAY XFEL ----------------
    axC = axes[2]
    subC = df[df["target"] == "AT1R_4YAY"].copy().reset_index(drop=True)
    for _, r in subC.iterrows():
        t = r["tier"]
        if t == "Redesign_M3_Meta":
            col, mk, sz = C_ORANGE, "D", 110
        elif t == "Redesign_M3_Ortho":
            col, mk, sz = C_GREEN, "D", 105
        elif t == "Active_Metabolite":
            col, mk, sz = C_PURPLE, "*", 185
        elif t == "Parent_Crystal":
            col, mk, sz = C_VERM, "s", 110
        else:
            col, mk, sz = C_BLUE, "o", 90
        ec = "#000000" if r["is_pareto_optimal"] else "#334155"
        lw = 1.7 if r["is_pareto_optimal"] else 0.8
        axC.scatter(r["Kp_PDE4D_Hub"], r["primary_dG_mean"], s=sz, color=col, marker=mk, edgecolor=ec, linewidth=lw, zorder=5)
        axC.errorbar(r["Kp_PDE4D_Hub"], r["primary_dG_mean"], yerr=r["primary_dG_95CI"], fmt="none", ecolor="#1E293B", elinewidth=1.0, capsize=2.2, zorder=4)

    # Arrow Losartan -> EXP3174
    p0 = subC[subC["compound_id"] == "Losartan"].iloc[0]
    p1 = subC[subC["compound_id"] == "EXP3174_Losartan_Metab"].iloc[0]
    axC.annotate("", xy=(p1["Kp_PDE4D_Hub"], p1["primary_dG_mean"]),
                 xytext=(p0["Kp_PDE4D_Hub"], p0["primary_dG_mean"]),
                 arrowprops=dict(arrowstyle="->", color=C_PURPLE, lw=1.6), zorder=3)

    offsets_c = {
        "Telmisartan": (-10, 12, False),
        "ZD7155": (10, 4, False),
        "Irbesartan": (10, 12, False),
        "Candesartan": (8, 16, True),
        "EXP3174_Losartan_Metab": (12, -10, True),
        "Olmesartan": (-12, 20, True),
        "Candesartan_M3_NonMet": (14, -4, True),
        "Candesartan_M3_OrthoCOOH": (14, -12, True),
        "Irbesartan_M3_NonMet": (10, 16, True),
        "Irbesartan_M3_OrthoCOOH": (10, -18, True),
        "Losartan": (-14, -2, False),
        "Valsartan": (10, -22, True),
    }
    for _, r in subC.iterrows():
        dx, dy, arr = offsets_c[r["compound_id"]]
        ha = "right" if dx < -5 else "left"
        lbl = (
            r["compound_id"]
            .replace("EXP3174_Losartan_Metab", "EXP3174 (CYP2C9)")
            .replace("Candesartan_", "Cand. ")
            .replace("Irbesartan_", "Irbe. ")
            .replace("_", " ")
        )
        axC.annotate(
            lbl, (r["Kp_PDE4D_Hub"], r["primary_dG_mean"]),
            xytext=(dx, dy), textcoords="offset points", fontsize=7.4, ha=ha,
            fontweight="bold" if r["compound_id"] in ("Telmisartan", "Candesartan", "Candesartan_M3_NonMet", "EXP3174_Losartan_Metab", "ZD7155") else "normal",
            color="#0F172A",
            arrowprops=dict(arrowstyle="-", color="#94A3B8", lw=0.75) if arr else None,
        )

    axC.set_xscale("log")
    axC.set_xlim(7.5, 480.0)
    axC.set_ylim(-8.35, -12.15)
    axC.set_xlabel("Cationic PDE4D Hub Partitioning Kp (log; Right = Higher)", fontsize=9.2, fontweight="bold")
    axC.set_ylabel("Human AT1R (4YAY XFEL) Vina Affinity (kcal/mol; Up = Tighter)", fontsize=9.2, fontweight="bold")
    r_at = redock["AT1R_4YAY"]
    axC.set_title(f"C. Human AT1R (4YAY XFEL, 2.90 Å)\nRedock ZD7 Mode 1 = {r_at['mode1_rmsd_A']:.2f} Å | M3 Meta 5/5 Clamp & EXP3174 Gain", fontsize=9.8, fontweight="bold", loc="left", pad=8)
    apply_publication_spines(axC, grid_axis="both")

    # Shared figure-level legend at bottom
    handles = [
        Line2D([0], [0], marker="s", color="w", markerfacecolor=C_VERM, markeredgecolor="k", markersize=8, label="Co-Crystal Reference (117 / ZD7)"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor=C_BLUE, markeredgecolor="k", markersize=8, label="Clinical Parent Drug"),
        Line2D([0], [0], marker="D", color="w", markerfacecolor=C_GREEN, markeredgecolor="k", markersize=8, label="M4 / Goldilocks M6-M7 / Ortho Redesign"),
        Line2D([0], [0], marker="D", color="w", markerfacecolor=C_ORANGE, markeredgecolor="k", markersize=8, label="M3_NonMet (meta-COOH, 5/5 Clamp)"),
        Line2D([0], [0], marker="X", color="w", markerfacecolor=C_VERM, markeredgecolor="k", markersize=9, label="M5_CF3 (Asp138 Cliff)"),
        Line2D([0], [0], marker="*", color="w", markerfacecolor=C_PURPLE, markeredgecolor="k", markersize=11, label="EXP3174 (CYP2C9 Active Dianion)"),
        Line2D([0], [0], linestyle="--", color=C_GREEN, lw=1.6, label="Empirical Pareto Frontier"),
    ]
    fig.legend(handles=handles, loc="lower center", ncol=4, fontsize=8.4, frameon=True, facecolor="white", edgecolor="#CBD5E1", bbox_to_anchor=(0.51, 0.005))

    fig.suptitle(
        "Wave 2 3D Structure-Based Pareto Audit — Human HMGCR (1HWK), β1-AR (7BVQ) & AT1R (4YAY XFEL) (n = 5 Independent Seeds Mean ± 95% t-CI)",
        fontsize=13.0, fontweight="bold", y=0.96, color="#0F172A",
    )
    out_png = FIG_DIR / "fig04_wave2_3d_docking_pareto_frontier.png"
    save_publication_figure(fig, str(out_png), dpi=300)
    plt.close(fig)
    print(f"Rendered polished 300-DPI Pareto Frontier Figure -> {out_png}")
    return out_png


def mol_to_acs_png_array(smiles: str, w: int = 720, h: int = 440) -> np.ndarray:
    m = Chem.MolFromSmiles(smiles)
    AllChem.Compute2DCoords(m)
    drawer = rdMolDraw2D.MolDraw2DCairo(w, h)
    opts = drawer.drawOptions()
    try:
        rdMolDraw2D.SetACS1996Mode(opts, 0.65)
    except Exception:
        pass
    opts.clearBackground = True
    opts.padding = 0.08
    drawer.DrawMolecule(m)
    drawer.FinishDrawing()
    png_bytes = drawer.GetDrawingText()
    return mpimg.imread(io.BytesIO(png_bytes), format="png")


def render_fig05_2d_grid(df: pd.DataFrame) -> Path:
    """Crisp 3x4 ACS-1996 2D Structure Grid rendered via Matplotlib + RDKit Cairo with clean two-line subtitles."""
    pick_specs = [
        # Row 1: HMGCR Statins
        ("Atorvastatin", "#B91C1C", "Parent Crystal (117)"),
        ("Atorvastatin_M4_Fsp3", "#047857", "PARETO WINNER (M4 Cyclohexyl)"),
        ("Atorvastatin_M4_Pyridine", "#047857", "PARETO WINNER (M4 + 4-Pyridyl)"),
        ("Atorvastatin_M4_Polar", "#D97706", "Steric Penalty (+1.14 kcal/mol)"),
        # Row 2: Human beta1-AR Blockers
        ("Carvedilol_S", "#5B21B6", "Parent HF GDMT (pKa 7.9)"),
        ("Carvedilol_M7_Morph", "#047857", "PARETO WINNER (Goldilocks pKa 6.6)"),
        ("Carvedilol_M6_BetaF_Sec", "#047857", "5/5 Asp138 Lock (Sec-NH pKa 6.7)"),
        ("Carvedilol_M5_CF3", "#B91C1C", "Asp138 Cliff (+2.81 kcal/mol, 0/5)"),
        # Row 3: Human AT1R ARBs
        ("Candesartan", "#1D4ED8", "Parent Dianion (Q = -2)"),
        ("Candesartan_M3_NonMet", "#047857", "5/5 Arg167+Tyr35 Clamp (meta-COO-)"),
        ("Candesartan_M3_OrthoCOOH", "#D97706", "0/5 Clamp (ortho-COO- Control)"),
        ("EXP3174_Losartan_Metab", "#5B21B6", "CYP2C9 Dual Gain (5/5 Clamp)"),
    ]
    dmap = df.set_index("compound_id")
    fig, axes = plt.subplots(3, 4, figsize=(18.5, 13.0), facecolor="white")
    fig.subplots_adjust(left=0.02, right=0.98, top=0.90, bottom=0.03, wspace=0.08, hspace=0.28)

    for ax, (cid, accent, badge) in zip(axes.flat, pick_specs):
        r = dmap.loc[cid]
        img = mol_to_acs_png_array(r["SMILES_neutral"])
        ax.imshow(img)
        ax.set_xticks([])
        ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_edgecolor("#CBD5E1")
            sp.set_linewidth(1.1)

        title = cid.replace("_Losartan_Metab", " (CYP2C9)")
        if title.endswith("_S"):
            title = title[:-2] + " (S)"
        title = title.replace("_", " ")
        ax.set_title(title, fontsize=10.5, fontweight="bold", color="#0F172A", pad=15)
        ax.text(0.5, 1.015, badge, transform=ax.transAxes, ha="center", va="bottom",
                fontsize=8.2, fontweight="bold", color=accent)

        if r["target"] == "HMGCR_1HWK":
            sub = f"1HWK: {r['primary_dG_mean']:.2f} ± {r['primary_dG_sd']:.2f} kcal/mol  |  ΔΔG {r['ddG_vs_parent_kcal']:+.2f}\nMuscle Kp: {r['Kp_Muscle_Sink']:.1f}×  |  aq80 strain: {r['strain_aq80_kcal']:.1f}  |  Lock {r['canonical_lock_rate']}"
        elif r["target"] == "BETA1AR_7BVQ":
            sub = f"7BVQ ΔG_SB: {r['primary_dG_mean']:.2f} ± {r['primary_dG_sd']:.2f}  |  ΔΔG {r['ddG_vs_parent_kcal']:+.2f}\nAsp138: {r['primary_anchor_mean_A']:.2f} Å ({r['canonical_lock_rate']})  |  HF Shock: {r['MD_RyR2_HF_Shock_Pct']:+.1f}%"
        else:
            sub = f"4YAY: {r['primary_dG_mean']:.2f} ± {r['primary_dG_sd']:.2f} kcal/mol  |  ΔΔG {r['ddG_vs_parent_kcal']:+.2f}\nPDE4D Kp: {r['Kp_PDE4D_Hub']:.1f}×  |  aq80 strain: {r['strain_aq80_kcal']:.1f}  |  Lock {r['canonical_lock_rate']}"
        ax.text(0.5, -0.04, sub, transform=ax.transAxes, ha="center", va="top",
                fontsize=7.9, color="#334155", linespacing=1.35)

    fig.suptitle(
        "Wave 2 3D Docking Audit — ACS-1996 Structure Grid of Parents, Pareto Winners & Structural Stress-Test Controls",
        fontsize=13.5, fontweight="bold", y=0.965, color="#0F172A",
    )
    out_png = FIG_DIR / "fig05_wave2_pareto_winners_2d_grid.png"
    save_publication_figure(fig, str(out_png), dpi=300)
    plt.close(fig)
    print(f"Rendered polished ACS-1996 2D Structure Grid -> {out_png}")
    return out_png


def main() -> None:
    df = pd.read_csv(RES_DIR / "wave2_docking_pareto_master.csv")
    redock = json.loads((RES_DIR / "wave2_crystal_redocking_validation.json").read_text())
    render_fig04_pareto(df, redock)
    render_fig05_2d_grid(df)


if __name__ == "__main__":
    main()
