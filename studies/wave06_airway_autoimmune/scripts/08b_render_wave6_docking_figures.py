#!/usr/bin/env python3
"""Render visually polished 300-DPI Publication Figures for Wave 6 3D Docking Pareto Audit:
  - fig04_wave6_3d_docking_pareto_frontier.png (2x3 Pareto frontier across all 6 airway &
    autoimmune target families: CysLT1R 6RZ5, DHFR 1U72 & TYMS 1JU6, PDE4D 1XOQ,
    TLR8 5WYZ / TLR7 5ZSF, hERG 8ZYP Counter-Screen, and H1R 8X64 Zwitterion Mirror)
  - fig05_wave6_pareto_winners_2d_grid.png (3x4 ACS-1996 RDKit Cairo 2D structure depictions
    + exact verbatim n=5 Vina, retinal/CNS escape folds, aqueous strain, and QED metrics)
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
import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Chem.Draw import rdMolDraw2D

COMPAT_DIR = Path("/home/yorekms/.gemini/config/plugins/chemistry/skills/rdkit_general/scripts")
sys.path.insert(0, str(COMPAT_DIR))
from compat import PUBLICATION_PALETTE, apply_publication_spines, set_safe_plot_style

W6 = Path("/home/yorekms/.gemini/antigravity/scratch/llps-pragmatic-simulations/wave06_airway_autoimmune")
RES_DIR = W6 / "docking_audit/results"
LIG_DIR = W6 / "docking_audit/ligands"
FIG_DIR = W6 / "docking_audit/figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)


def role_style(role: str) -> tuple[str, str, int]:
    if role.startswith("NEW_"):
        return "#059669", "D", 105  # Emerald diamond (NEW 3D Pareto rescue)
    if role.startswith("Wave6_"):
        return "#0891B2", "^", 105  # Cyan triangle (Wave 6 redesign)
    if role.startswith("Paper2_"):
        return "#D97706", "P", 105  # Amber plus (Paper 2 redesign)
    if "Zwitterion" in role:
        return "#7C3AED", "s", 100  # Violet square (Zwitterion)
    if "FPGS" in role:
        return "#2563EB", "o", 95   # Blue circle (Polyglutamate)
    if "Crystal" in role or "Clinical" in role:
        return "#64748B", "*", 145  # Slate star (Crystal/Clinical control)
    return "#DC2626", "o", 105      # Crimson circle (Parent trap)


def render_fig04(df: pd.DataFrame) -> None:
    set_safe_plot_style()
    fig, axes = plt.subplots(2, 3, figsize=(18.0, 11.2), dpi=300, layout="constrained")
    fig.suptitle(
        "Wave 6 3D Structure-Based AutoDock Vina n = 5 Pareto Frontiers Across All 6 Airway, Mast-Cell & Autoimmune Target Families",
        fontsize=13.5, fontweight="bold"
    )

    def plot_scatter(ax, sub, xcol, xlabel, title, logx=True, invert_x=False, short_fn=None, offsets=None, xlim_pad=None):
        offsets = offsets or {}
        for _, r in sub.iterrows():
            col, mk, sz = role_style(str(r["role"]))
            xv = max(0.01, float(r[xcol])) if logx else float(r[xcol])
            yv = float(r["vina_mean_kcal_mol"])
            sd = float(r["vina_sd_kcal_mol"]) if pd.notna(r["vina_sd_kcal_mol"]) else 0.0
            ax.scatter(xv, yv, s=sz, color=col, marker=mk, edgecolor="#0f172a", lw=1.0, zorder=5)
            ax.errorbar(xv, yv, yerr=sd, fmt="none", ecolor="#334155", elinewidth=1.0, capsize=2.5, zorder=4)
            lbl = short_fn(r) if short_fn else r["compound_id"]
            dx, dy, ha = offsets.get(r["compound_id"], (5, 4, "left"))
            ax.annotate(lbl, xy=(xv, yv), xytext=(dx, dy), textcoords="offset points",
                        ha=ha, fontsize=7.5, fontweight="bold", color="#1e293b")
        if logx:
            ax.set_xscale("log")
        if xlim_pad is not None:
            ax.set_xlim(*xlim_pad)
        elif invert_x:
            ax.invert_xaxis()
        ax.invert_yaxis()  # tighter (more negative) kcal/mol UP!
        ax.set_xlabel(xlabel, fontsize=9.0)
        ax.set_ylabel("AutoDock Vina ΔG (kcal/mol, n=5; Up = Tighter)", fontsize=8.8)
        ax.set_title(title, fontsize=10.2, fontweight="bold", loc="left")
        apply_publication_spines(ax)

    # Panel A: CysLT1R 6RZ5 (XFEL) — Vina vs Effective CNS Trap Index (Inverted X: Right = Safer!)
    sub_a = df[df["target_key"] == "CysLT1R_6RZ5"].copy()
    plot_scatter(
        axes[0, 0], sub_a, "Effective_CNS_Trap_Index",
        "Effective CNS SYN1 Trap Index (Log, Right = Safer BBB-Excluded)",
        "A. Human CysLT1R (6RZ5 XFEL): Montelukast CNS Trap Rescue",
        logx=True, invert_x=True, xlim_pad=(130.0, 0.012),
        short_fn=lambda r: r["compound_id"].replace("Montelukast_", "Mnt_").replace("AirwayPolar", "AirPolar"),
        offsets={
            "Montelukast": (6, -12, "left"),
            "Montelukast_MOD1_Dechlor": (4, 11, "left"),
            "Montelukast_M6_AzaQuin_Oxet": (4, 12, "left"),
            "Pranlukast": (6, -10, "left"),
            "Montelukast_M6_AirwayPolar": (-6, 6, "right"),
            "Montelukast_M6_MonoPyrim_Oxet": (6, 4, "left"),
            "Montelukast_M6_Pyrim_CycProp": (6, -4, "left"),
            "Montelukast_M5_PolarPy": (6, 4, "left"),
            "Zafirlukast": (7, -2, "left"),
        },
    )

    # Panel B: DHFR 1U72 & TYMS 1JU6 — Polyglutamation & M11 Ester vs SRRM2 Nuclear Speckle Kp
    ax_b = axes[0, 1]
    sub_dhfr = df[(df["target_key"] == "DHFR_1U72") & (~df["state"].isin(["L2-", "L-"]) | (~df["compound_id"].isin(["Methotrexate", "MTX_MOD1_MonoMe"])))].copy()
    sub_tyms = df[df["target_key"] == "TYMS_1JU6"].copy()
    b_off = {
        ("DHFR", "Methotrexate"): (7, 3, "left"),
        ("DHFR", "MTX_MOD1_MonoMe"): (6, 6, "left"),
        ("DHFR", "MTX_Glu3"): (-6, 6, "right"),
        ("DHFR", "MTX_Glu5"): (-6, -4, "right"),
        ("TYMS", "Pemetrexed"): (7, -8, "left"),
        ("TYMS", "PMX_MOD1_MonoMe"): (6, -11, "left"),
        ("TYMS", "PMX_Glu3"): (7, 4, "left"),
        ("TYMS", "PMX_Glu5"): (-6, 8, "right"),
    }
    for _, r in sub_dhfr.iterrows():
        xv = max(1.0, float(r["Kp_SRRM2_Speckle_6B"]))
        yv = float(r["vina_mean_kcal_mol"])
        ax_b.scatter(xv, yv, s=90, color="#2563EB", marker="o", edgecolor="#0f172a", lw=0.9, zorder=5)
        ax_b.errorbar(xv, yv, yerr=r["vina_sd_kcal_mol"], fmt="none", ecolor="#2563EB", lw=0.9, capsize=2)
        if ("DHFR", r["compound_id"]) in b_off:
            dx, dy, ha = b_off[("DHFR", r["compound_id"])]
            ax_b.annotate(r["compound_id"].replace("Methotrexate", "MTX-Glu1"), xy=(xv, yv), xytext=(dx, dy), textcoords="offset points", ha=ha, fontsize=7.4, color="#1D4ED8", fontweight="bold")
    for _, r in sub_tyms.iterrows():
        xv = max(1.0, float(r["Kp_SRRM2_Speckle_6B"]))
        yv = float(r["vina_mean_kcal_mol"])
        ax_b.scatter(xv, yv, s=95, color="#059669", marker="D", edgecolor="#0f172a", lw=0.9, zorder=5)
        ax_b.errorbar(xv, yv, yerr=r["vina_sd_kcal_mol"], fmt="none", ecolor="#059669", lw=0.9, capsize=2)
        if ("TYMS", r["compound_id"]) in b_off:
            dx, dy, ha = b_off[("TYMS", r["compound_id"])]
            ax_b.annotate(r["compound_id"].replace("Pemetrexed", "PMX-Glu1"), xy=(xv, yv), xytext=(dx, dy), textcoords="offset points", ha=ha, fontsize=7.4, color="#047857", fontweight="bold")
    ax_b.set_xscale("log")
    ax_b.set_xlim(4.0, 260.0)
    ax_b.invert_yaxis()
    ax_b.text(0.03, 0.05, "Note: Glu3/Glu5 Vina shift reflects Vina N_rot\ntorsional penalty (19–29 solvent-exposed bonds)",
              transform=ax_b.transAxes, fontsize=7.2, color="#475569",
              bbox=dict(boxstyle="round,pad=0.3", fc="#f8fafc", ec="#cbd5e1", lw=0.8))
    ax_b.set_xlabel("SRRM2 Nuclear Speckle Kp (Log, Right = Stronger Depot)", fontsize=9.0)
    ax_b.set_ylabel("AutoDock Vina ΔG (kcal/mol, n=5; Up = Tighter)", fontsize=8.8)
    ax_b.set_title("B. DHFR (1U72, Blue) & TYMS (1JU6, Green): FPGS Poly-Glu Retention", fontsize=10.2, fontweight="bold", loc="left")
    apply_publication_spines(ax_b)

    # Panel C: PDE4D 1XOQ & 7CBQ — Roflumilast & Apremilast c-Mods
    sub_c = df[df["target_key"] == "PDE4D_1XOQ"].copy()
    plot_scatter(
        axes[0, 2], sub_c, "MD_Kp_SRRM2_WT",
        "MD-Coupled Cationic Hub Kp (SRRM2 WT, Right = Stronger Hub Homing)",
        "C. Human PDE4D (1XOQ + Zn/Mg): Roflumilast & Apremilast c-Mods",
        logx=False, invert_x=False, xlim_pad=(1.0, 9.6),
        short_fn=lambda r: r["compound_id"].replace("Roflumilast_", "Rofl_").replace("Apremilast_", "Apre_"),
        offsets={
            "Roflumilast_MOD5_PyrCH2": (-6, 6, "right"),
            "Roflumilast": (-6, -11, "right"),
            "Roflumilast_M4_ExitCOOH": (-6, -12, "right"),
            "Apremilast": (6, 4, "left"),
            "Apremilast_M4_PhthalCOOH": (6, 4, "left"),
            "Apremilast_M4_cMod": (6, -11, "left"),
            "Pentoxifylline": (6, 4, "left"),
            "Theophylline": (6, 4, "left"),
        },
    )

    # Panel D: Innate Lupus TLR8 5WYZ (Antag) — HCQ Retinal RPE Trap Rescue
    sub_d = df[(df["target_key"] == "TLR8_5WYZ") & (df["drug_family"] == "HCQ_Antimalarial")].copy()
    plot_scatter(
        axes[1, 0], sub_d, "K_lyso_HH_RPE46",
        "Retinal RPE 4× Diprotic K_lyso_HH (Log, Right = Retinal-Safe!)",
        "D. Human TLR8 (5WYZ Antag): Dual 3-F-Quinoline Retinal Trap Rescue",
        logx=True, invert_x=True, xlim_pad=(8e5, 12.0),
        short_fn=lambda r: r["compound_id"].replace("Hydroxychloroquine", "HCQ (353k×)").replace("Chloroquine", "CQ").replace("HCQ_", ""),
        offsets={
            "Hydroxychloroquine": (6, -9, "left"),
            "Chloroquine": (6, 4, "left"),
            "HCQ_M7_3F_Morph3One": (-7, 6, "right"),
            "HCQ_M5_3F_Quin": (-6, 5, "right"),
            "HCQ_M6_3F_33diFPip": (6, 3, "left"),
            "HCQ_M7_3F_Morph": (6, 4, "left"),
            "HCQ_M5_CF3": (6, 4, "left"),
            "HCQ_M7_Morph": (6, 4, "left"),
        },
    )

    # Panel E: Human hERG 8ZYP Counter-Screen — Charge at pH 7.4 vs Vina Pore Score
    ax_e = axes[1, 1]
    sub_e = df[df["target_key"] == "hERG_8ZYP"].copy()
    risk_c = {
        "HIGH_CATION_PI_RISK": "#DC2626",
        "MODERATE_CATION_PI": "#D97706",
        "ZWITTERION_ESCAPED": "#7C3AED",
        "LOW_NEUTRAL_AT_PH74": "#059669",
    }
    e_off = {
        "E4031_A1L2J": (6, 3, "left"),
        "Astemizole": (6, 3, "left"),
        "Hydroxychloroquine": (-6, 7, "right"),
        "HCQ_M5_3F_Quin": (-7, -11, "right"),
        "HCQ_M7_3F_Morph": (7, 2, "left"),
        "HCQ_M7_3F_Morph3One": (6, 4, "left"),
        "Azelastine": (6, 3, "left"),
        "Carebastine": (6, 2, "left"),
        "Cetirizine": (6, -3, "left"),
        "Fexofenadine": (6, 3, "left"),
    }
    for _, r in sub_e.iterrows():
        col = risk_c.get(str(r["hERG_CationPi_Risk"]), "#475569")
        xv = float(r["Q_pH74"])
        yv = float(r["vina_mean_kcal_mol"])
        ax_e.scatter(xv, yv, s=95, color=col, marker="o", edgecolor="#0f172a", lw=0.9, zorder=5)
        ax_e.errorbar(xv, yv, yerr=r["vina_sd_kcal_mol"], fmt="none", ecolor="#334155", lw=0.9, capsize=2)
        if r["compound_id"] in e_off:
            dx, dy, ha = e_off[r["compound_id"]]
            lbl = r["compound_id"].replace("Hydroxychloroquine", "HCQ (L2+)").replace("HCQ_", "").replace("_A1L2J", "")
            ax_e.annotate(lbl, xy=(xv, yv), xytext=(dx, dy), textcoords="offset points", ha=ha, fontsize=7.3, fontweight="bold", color=col)
    ax_e.axvspan(-0.35, 0.35, color="#ECFDF5", alpha=0.6, zorder=0)
    ax_e.axvspan(0.80, 2.15, color="#FEF2F2", alpha=0.6, zorder=0)
    ax_e.invert_yaxis()
    ax_e.set_xlim(-0.35, 2.15)
    ax_e.set_xlabel("Physiological Net Charge Q(pH 7.4) [Green = Neutral/Zwitt; Red = Tyr652 Cation-π]", fontsize=8.4)
    ax_e.set_ylabel("hERG 8ZYP Pore Vina ΔG (kcal/mol, n=5)", fontsize=8.8)
    ax_e.set_title("E. Human hERG Pore (8ZYP, 3.19 Å): QT Counter-Screen", fontsize=10.2, fontweight="bold", loc="left")
    apply_publication_spines(ax_e)

    # Panel F: Human H1R 8X64 (Lys191 Resolved) — Cationic vs Zwitterionic Dual-Clamp Mirror
    sub_f = df[df["target_key"] == "H1R_8X64"].copy()
    plot_scatter(
        axes[1, 2], sub_f, "K_lyso_HH_RPE46",
        "Acidic Lysosomal K_lyso_HH (Log, Right = Zero-Trap Zwitterions!)",
        "F. Human H1R (8X64, Lys191): Cation vs. Zwitterion Dual-Clamp",
        logx=True, invert_x=True, xlim_pad=(1100.0, 0.55),
        short_fn=lambda r: r["compound_id"].replace("_Y5R", "").replace("_5EH", "").replace("Azelastine_Zwitt_COOH", "Azel_Zwitt"),
        offsets={
            "Fexofenadine": (-8, 6, "right"),
            "Carebastine": (-8, -11, "right"),
            "Cetirizine": (-8, 4, "right"),
            "Azelastine_Zwitt_COOH": (-8, -4, "right"),
            "Doxepin_5EH": (6, 4, "left"),
            "Azelastine": (6, 4, "left"),
            "Desloratadine_Y5R": (6, 6, "left"),
            "Diphenhydramine": (6, -10, "left"),
            "Ketotifen": (6, -3, "left"),
        },
    )

    out_png = FIG_DIR / "fig04_wave6_3d_docking_pareto_frontier.png"
    fig.savefig(out_png, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"Rendered 300-DPI Pareto Frontier -> {out_png} ({out_png.stat().st_size:,} bytes)")


def render_fig05_2d_grid(df: pd.DataFrame) -> None:
    """ACS-1996 3x4 2D Structure Grid of Wave 6 3D-Validated Pareto Winners & Benchmarks."""
    ligs = {x["id"]: x for x in json.loads((LIG_DIR / "wave6_ligands_manifest.json").read_text())}
    picks = [
        ("Montelukast", "CysLT1R_6RZ5", "L-", "Parent CNS Trap (cLogP 8.95)"),
        ("Montelukast_M6_AirwayPolar", "CysLT1R_6RZ5", "L-", "BBB-Excluded Lead (SI 780×)"),
        ("Montelukast_M6_AzaQuin_Oxet", "CysLT1R_6RZ5", "L-", "3D Bicyclic Polar Backup"),
        ("Roflumilast_M4_ExitCOOH", "PDE4D_1XOQ", "L-", "NEW Solvent-Exit c-Mod (QED 0.73)"),
        ("Hydroxychloroquine", "TLR8_5WYZ", "L2+", "Parent Retinal Trap (353,465×)"),
        ("HCQ_M5_3F_Quin", "TLR8_5WYZ", "L0", "Dual 3F-Quin (5,366× Cut)"),
        ("HCQ_M7_3F_Morph", "TLR8_5WYZ", "L0", "Dual 3F-Morph (QED 0.855)"),
        ("HCQ_M7_3F_Morph3One", "TLR8_5WYZ", "L0", "NEW Zero-Aliph-Base (11,365× Cut!)"),
        ("MTX_MOD1_MonoMe", "DHFR_1U72", "L0_N1H", "Paper 2 M11 γ-Ester (Arg70 Intact)"),
        ("Apremilast_M4_PhthalCOOH", "PDE4D_7CBQ", "L-", "NEW Phthalimide Exit c-Mod"),
        ("Carebastine", "H1R_8X64", "Zwitt", "Zwitterion Mirror (36.6× < Azel)"),
        ("Azelastine_Zwitt_COOH", "H1R_8X64", "Zwitt", "NEW Zwitterionic Azelastine"),
    ]

    fig, axes = plt.subplots(3, 4, figsize=(16.5, 11.8), dpi=300, layout="constrained")
    fig.suptitle(
        "Wave 6 3D-Validated Phase-Steering Pareto Winners & Clinical Mirrors (ACS-1996, 100% PAINS-Clean)",
        fontsize=13.5, fontweight="bold"
    )
    for ax, (cid, tkey, st, sub_lbl) in zip(axes.flat, picks):
        lig = ligs[cid]
        mol = Chem.MolFromSmiles(lig["neutral_smiles"])
        AllChem.Compute2DCoords(mol)
        drawer = rdMolDraw2D.MolDraw2DCairo(560, 380)
        opts = drawer.drawOptions()
        opts.bondLineWidth = 1.8
        opts.clearBackground = True
        opts.padding = 0.08
        drawer.DrawMolecule(mol)
        drawer.FinishDrawing()
        img = mpimg.imread(io.BytesIO(drawer.GetDrawingText()), format="png")
        ax.imshow(img)
        ax.set_xticks([]); ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_edgecolor("#cbd5e1"); sp.set_linewidth(1.0)
        row = df[(df["target_key"] == tkey) & (df["compound_id"] == cid) & (df["state"] == st)]
        if len(row):
            r = row.iloc[0]
            stats_line = f"{tkey.split('_')[1]}: {r['vina_mean_kcal_mol']:.2f}±{r['vina_sd_kcal_mol']:.2f} | Str {r['strain_aq80_kcal_mol']} | QED {r['QED']:.2f}"
        else:
            stats_line = f"QED {lig['QED']:.2f} | cLogP {lig['cLogP']:.2f}"
        ax.set_title(f"{cid}\n{sub_lbl}", fontsize=9.0, fontweight="bold", pad=4)
        ax.set_xlabel(stats_line, fontsize=8.0, color="#1e293b", labelpad=4)

    out_png = FIG_DIR / "fig05_wave6_pareto_winners_2d_grid.png"
    fig.savefig(out_png, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"Rendered 300-DPI 2D Pareto Grid -> {out_png} ({out_png.stat().st_size:,} bytes)")


def main() -> None:
    df = pd.read_csv(RES_DIR / "wave6_docking_pareto_master.csv")
    render_fig04(df)
    render_fig05_2d_grid(df)


if __name__ == "__main__":
    main()
