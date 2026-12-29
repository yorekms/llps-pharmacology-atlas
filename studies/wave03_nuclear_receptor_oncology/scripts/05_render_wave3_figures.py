#!/usr/bin/env python3
"""Wave 3 / Module 3E: Render Publication 300-DPI Figures (Figs 0-3) for
ER+ Breast Cancer (MED1-ERa / CDK4/6i) & Prostate Cancer (AR-NTD PolyQ / AR-V7).
"""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path("/home/yorekms/.gemini/antigravity/scratch/llps-pragmatic-simulations/wave03_nuclear_receptor_oncology")
RES_DIR = ROOT / "results"
SLAB_DIR = RES_DIR / "calvados2_slabs"
FIG_DIR = ROOT / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

DRAW_SCRIPT = Path("/home/yorekms/.gemini/config/plugins/chemistry/skills/rdkit_general/scripts/draw_molecules.py")

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial"],
    "axes.edgecolor": "#CBD5E1",
    "axes.linewidth": 0.9,
    "grid.color": "#E2E8F0",
    "grid.linestyle": "--",
    "grid.linewidth": 0.6,
})


def render_fig00_redesign_2d_grid() -> None:
    df = pd.read_csv(RES_DIR / "nr_drug_partitioning_and_redesigns.csv").set_index("Drug")
    picks = [
        ("Tamoxifen",            "Tamoxifen (Q=+1 | Lyso 33x)"),
        ("Tamoxifen_M5_CF3",     "Tamoxifen M5-CF3 (Q=0 | MED1 2.7x up)"),
        ("4OH_Tamoxifen_M5_CF3", "4-OH-Tamoxifen M5-CF3 (3ERT -10.4)"),
        ("Raloxifene",           "Raloxifene (Q=+1 | Vd 7.5 L/kg)"),
        ("Raloxifene_33diF_Pip", "Raloxifene 3,3-diF-Pip (Q=0 | 7.8x Sel)"),
        ("Elacestrant_M5_CF3",   "Elacestrant M5-CF3 (Q=0 Oral SERD)"),
        ("Abemaciclib",          "Abemaciclib (Q=+2 | Lyso 179x Trap!)"),
        ("Abemaciclib_M7_Morph", "Abemaciclib M7-Morph (Q=0 | 62x Sel!)"),
        ("Palbociclib_M5_CF3",   "Palbociclib M5-CF3 (Q=0 | MED1 3.0x)"),
        ("Enzalutamide",         "Enzalutamide (Q=0 | LBD Only)"),
        ("Enzalutamide_M4_cMod", "Enzalutamide M4-cMod (Q=-1 | AR-V7 Hub)"),
        ("EPI_7386_Masofaniten", "EPI-7386 Masofaniten (AR-NTD TAU5)"),
    ]
    smi_list = [str(df.loc[k, "SMILES"]) for k, _ in picks]
    lbl_list = [lbl for _, lbl in picks]
    out_png = FIG_DIR / "fig00_nr_oncology_redesigns_2d.png"
    cmd = [
        sys.executable, str(DRAW_SCRIPT),
        "--smiles", *smi_list,
        "--legends", *lbl_list,
        "--mols_per_row", "3",
        "--width", "440",
        "--height", "300",
        "--output", str(out_png),
    ]
    subprocess.run(cmd, check=True)
    print(f"Rendered {out_png}")


def render_fig01_lombardo_and_resistance_pkpd() -> None:
    df_lomb = pd.read_csv(RES_DIR / "lombardo_oncology_cohort_audit.csv")
    m3b = json.loads((RES_DIR / "module3B_summary.json").read_text())
    df_er = pd.read_csv(RES_DIR / "med1_era_tamoxifen_dilution_pkpd.csv")
    df_ar = pd.read_csv(RES_DIR / "ar_polyq_and_arv7_resistance_pkpd.csv")

    fig, axes = plt.subplots(1, 3, figsize=(18.8, 5.9), dpi=300)

    # --- Panel A: Lombardo Oncology/Hormonal Human Vd,ss Validation ---
    ax = axes[0]
    color_map = {
        "Nuclear_Receptor_Hormonal": "#0F766E",
        "Targeted_Kinase_mTOR": "#7C3AED",
        "Cytotoxic_Antineoplastic": "#DC2626",
    }
    marker_map = {2: "^", 1: "o", 0: "s", -1: "D", -2: "v"}
    for cls, grp in df_lomb.groupby("Oncology_Class"):
        for qv, sub in grp.groupby("Q_pH74"):
            ax.scatter(
                sub["log10_Kp_Acid"], sub["log10_VDss"],
                c=color_map.get(cls, "#64748B"),
                marker=marker_map.get(int(qv), "o"),
                s=64, alpha=0.86, edgecolors="white", linewidth=0.6,
            )
    # Trend line
    x = df_lomb["log10_Kp_Acid"].to_numpy()
    y = df_lomb["log10_VDss"].to_numpy()
    m, b = np.polyfit(x, y, 1)
    xs = np.linspace(x.min() - 0.15, x.max() + 0.15, 100)
    ax.plot(xs, m * xs + b, "--", color="#1E293B", lw=1.4, alpha=0.8)

    # Carefully placed non-overlapping callouts
    callouts = [
        ("Bazedoxifene", (1.713, 1.188), (-55, 16), "Bazedoxifene\n(Q=+1, 15.4 L/kg)"),
        ("Raloxifene", (1.693, 0.875), (-62, -26), "Raloxifene (7.5)"),
        ("Fulvestrant", (0.450, 0.618), (12, 16), "Fulvestrant (Q=0,\ncLogP 8.7, 4.15)"),
        ("Gefitinib", (1.269, 1.362), (-46, 14), "Gefitinib (23)"),
        ("Epirubicin", (0.703, 1.653), (12, 4), "Epirubicin (45)"),
        ("Ethinylestradiol-17-Sulfate", (-0.372, -0.215), (10, -18), "EE-17-SO4 (Q=-1, 0.61)"),
        ("Pemetrexed", (-0.770, -0.824), (10, 6), "Pemetrexed (Q=-2, 0.15)"),
    ]
    for _, (px, py), (dx, dy), txt in callouts:
        ax.annotate(
            txt, xy=(px, py), xytext=(dx, dy), textcoords="offset points",
            fontsize=7.3, fontweight="bold", color="#0F172A",
            arrowprops=dict(arrowstyle="-", color="#64748B", lw=0.75),
        )

    # Custom compact legend
    from matplotlib.lines import Line2D
    handles = [
        Line2D([0], [0], marker="o", color="w", label="Nuclear Rec / Hormonal", markerfacecolor="#0F766E", markersize=7),
        Line2D([0], [0], marker="o", color="w", label="Targeted Kinase", markerfacecolor="#7C3AED", markersize=7),
        Line2D([0], [0], marker="o", color="w", label="Cytotoxic Oncology", markerfacecolor="#DC2626", markersize=7),
    ]
    ax.legend(handles=handles, loc="lower right", fontsize=7.5, frameon=True, facecolor="white", framealpha=0.92)
    ax.set_title(
        f"A. Lombardo Oncology Human Vd,ss (n={m3b['lombardo_oncology_n']})\n"
        f"log10 Kp_Acid rho={m3b['lombardo_onc_kp_acid_spearman_rho']:.3f} (p=7.1e-6) vs cLogP NS (p=0.068)",
        fontsize=9.8, fontweight="bold", pad=8,
    )
    ax.set_xlabel("Predicted Acidic-Condensate Partitioning log10(Kp_Acid)", fontsize=9.2, fontweight="bold")
    ax.set_ylabel("Empirical Human log10(Vd,ss [L/kg])", fontsize=9.2, fontweight="bold")
    ax.set_ylim(-1.15, 2.05)
    ax.set_xlim(-0.95, 2.25)
    ax.grid(True, alpha=0.55)

    # --- Panel B: ER+ Breast Cancer MED1 Amp + Lysosomal Vacuolization Collapse vs M5/M7 Rescue ---
    ax = axes[1]
    er_show = [
        ("Tamoxifen", "Tamoxifen\n(Q=+1)"),
        ("Tamoxifen_M5_CF3", "Tamox M5-CF3\n(Q=0)"),
        ("Elacestrant", "Elacestrant\n(Q=+1)"),
        ("Elacestrant_M5_CF3", "Elac M5-CF3\n(Q=0)"),
        ("Fulvestrant", "Fulvestrant\n(Q=0)"),
        ("Abemaciclib", "Abemaciclib\n(Q=+2)"),
        ("Abemaciclib_M7_Morph", "Abem M7-Morph\n(Q=0)"),
        ("Palbociclib", "Palbociclib\n(Q=+1)"),
        ("Palbociclib_M5_CF3", "Palbo M5-CF3\n(Q=0)"),
    ]
    piv_er = df_er.pivot(index="Drug", columns="Regime", values="Target_Engagement_pct")
    lyso_dual = df_er[df_er["Regime"] == "MED1_Amp_Plus_Lyso_Exp"].set_index("Drug")["Frac_Lyso_Trapped_pct"]
    y_pos = np.arange(len(er_show))
    keys = [k for k, _ in er_show]
    lbls = [l for _, l in er_show]

    h = 0.36
    b1 = ax.barh(y_pos - h / 2, [piv_er.loc[k, "Basal_ER_WT"] for k in keys], height=h, color="#3B82F6", alpha=0.88, label="Basal ER+ WT")
    b2 = ax.barh(y_pos + h / 2, [piv_er.loc[k, "MED1_Amp_Plus_Lyso_Exp"] for k in keys], height=h, color="#DC2626", alpha=0.88, label="MED1 Amp + Lyso Exp")

    for i, k in enumerate(keys):
        v_dual = piv_er.loc[k, "MED1_Amp_Plus_Lyso_Exp"]
        lt = lyso_dual.loc[k]
        ax.text(v_dual + 1.2, i + h / 2, f"{v_dual:.0f}% (Lyso {lt:.0f}%)", va="center", fontsize=7.0, fontweight="bold", color="#7F1D1D")

    ax.set_yticks(y_pos)
    ax.set_yticklabels(lbls, fontsize=7.7, fontweight="bold")
    ax.set_ylim(len(keys) - 0.35, -1.25)
    ax.set_xlim(0, 134)
    ax.set_xlabel("Effective Nuclear / MED1 Target Engagement (%)", fontsize=9.2, fontweight="bold")
    ax.set_title("B. ER+ Breast MED1 Amp + Lysosome Trap\nAbemaciclib 93% Vacuolization vs M5/M7 Rescue", fontsize=9.8, fontweight="bold", pad=8)
    ax.legend(loc="upper center", ncol=2, fontsize=7.6, frameon=True, facecolor="white")
    ax.grid(True, axis="x", alpha=0.55)

    # --- Panel C: Prostate Cancer AR PolyQ -> CRPC 6pY -> AR-V7 Collapse vs M4_cMod & EPI-7386 ---
    ax = axes[2]
    ar_show = [
        "Enzalutamide", "Enzalutamide_M4_cMod", "Apalutamide", "Apalutamide_M4_cMod",
        "Darolutamide", "EPI_001_Ralaniten", "EPI_7386_Masofaniten",
    ]
    ar_short = [
        "Enzalutamide", "Enza M4-cMod\n(Q=-1)", "Apalutamide", "Apal M4-cMod\n(Q=-1)",
        "Darolutamide", "EPI-001\n(Ralaniten)", "EPI-7386\n(Masofaniten)",
    ]
    piv_ar = df_ar.pivot(index="Drug", columns="Regime", values="Transcriptional_Suppression_pct")
    x_pos = np.arange(len(ar_show))
    w = 0.24
    ax.bar(x_pos - w, [piv_ar.loc[k, "Human_AR_23Q_WT_HSPC"] for k in ar_show], width=w, color="#0EA5E9", label="23Q WT HSPC")
    ax.bar(x_pos,     [piv_ar.loc[k, "Human_AR_19Q_AFR_Aggr"] for k in ar_show], width=w, color="#F59E0B", label="19Q AFR High-Act")
    ax.bar(x_pos + w, [piv_ar.loc[k, "CRPC_AR_V7_LBD_Deleted"] for k in ar_show], width=w, color="#10B981", label="CRPC AR-V7 (No LBD)")

    for i, k in enumerate(ar_show):
        v_v7 = piv_ar.loc[k, "CRPC_AR_V7_LBD_Deleted"]
        ax.text(i + w, v_v7 + 1.8, f"{v_v7:.0f}%", ha="center", va="bottom", fontsize=7.2, fontweight="bold", color="#065F46")

    ax.set_xticks(x_pos)
    ax.set_xticklabels(ar_short, fontsize=7.6, fontweight="bold", rotation=18, ha="right")
    ax.set_ylim(0, 108)
    ax.set_ylabel("Predicted AR Transcriptional Suppression (%)", fontsize=9.2, fontweight="bold")
    ax.set_title("C. Prostate AR PolyQ & AR-V7 Resistance\nLBD Collapse vs Anionic M4-cMod & EPI-7386", fontsize=9.8, fontweight="bold", pad=8)
    ax.legend(loc="upper left", fontsize=7.3, frameon=True, facecolor="white")
    ax.grid(True, axis="y", alpha=0.55)

    plt.tight_layout()
    out_png = FIG_DIR / "fig01_lombardo_oncology_and_resistance_pkpd.png"
    fig.savefig(out_png, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Rendered {out_png}")


def render_fig02_cross_species_and_gnomad_polyq() -> None:
    df_sp = pd.read_csv(RES_DIR / "nr_cross_species_idr_grammar.csv")
    df_hu = pd.read_csv(RES_DIR / "nr_human_variants_idr_biophysics.csv")

    fig, axes = plt.subplots(1, 2, figsize=(15.5, 5.8), dpi=300)

    # --- Panel A: Cross-Species MED1 (+31e Conserved) vs AR PolyQ+TAU1 & ESR1 ---
    ax = axes[0]
    sp_order = ["Human", "Rhesus", "Dog", "Mouse", "Rat", "Chicken", "Zebrafish"]
    genes_plot = [
        ("MED1", "#DC2626", "MED1 C-IDR (+29 to +32e Conserved)"),
        ("ESR1", "#7C3AED", "ESR1 AF-1 IDR"),
        ("AR_PolyQ_TAU1", "#0284C7", "AR PolyQ+TAU1 (Human 23Q vs Mouse 0Q@58!)"),
        ("AR_TAU5_PolyG", "#0F766E", "AR TAU5+PolyG (9.0% Arom)"),
    ]
    x = np.arange(len(sp_order))
    w = 0.20
    for idx_g, (g, col, lbl) in enumerate(genes_plot):
        sub = df_sp[df_sp["Gene"] == g].set_index("Species")
        vals = [float(sub.loc[s, "Q_net"]) if s in sub.index else 0.0 for s in sp_order]
        ax.bar(x + (idx_g - 1.5) * w, vals, width=w, color=col, alpha=0.88, label=lbl)

    # Annotate AR PolyQ length cleanly below the lowest bar of each species (zero bar collision)
    ar_q_lbls = {"Human": "23Q@58", "Rhesus": "8Q@55", "Dog": "10Q@55", "Mouse": "NO Q@58!", "Rat": "0@58\n(22Q@174)", "Chicken": "0Q", "Zebrafish": "0Q"}
    sub_ar = df_sp[df_sp["Gene"] == "AR_PolyQ_TAU1"].set_index("Species")
    sub_t5 = df_sp[df_sp["Gene"] == "AR_TAU5_PolyG"].set_index("Species")
    for i, sp in enumerate(sp_order):
        if sp in sub_ar.index:
            qv1 = float(sub_ar.loc[sp, "Q_net"])
            qv2 = float(sub_t5.loc[sp, "Q_net"]) if sp in sub_t5.index else 0.0
            y_lbl = min(qv1, qv2, -2.0) - 1.1
            ax.text(i + 0.35 * w, y_lbl, ar_q_lbls[sp], ha="center", va="top", fontsize=7.0, fontweight="bold",
                    color="#B91C1C" if sp == "Mouse" else "#0369A1")

    ax.axhline(0, color="#0F172A", lw=0.9)
    ax.set_xticks(x)
    ax.set_xticklabels(sp_order, fontsize=8.8, fontweight="bold")
    ax.set_ylim(-21.5, 47.0)
    ax.set_ylabel("Net IDR Charge Q_net at pH 7.4 (e)", fontsize=9.5, fontweight="bold")
    ax.set_title("A. Cross-Species Nuclear Receptor IDR Grammar (7 Vertebrates)\nUltra-Conserved +31e MED1 vs. Mouse Ar Loss of Pos-58 PolyQ", fontsize=10.0, fontweight="bold", pad=8)
    ax.legend(loc="upper center", ncol=2, fontsize=7.3, frameon=True, facecolor="white")
    ax.grid(True, axis="y", alpha=0.55)

    # --- Panel B: Human Breast & Prostate IDR Intrinsic Donnan Polarity Map ---
    ax = axes[1]
    keep = [
        ("MED1", "Human_WT_Core_Acidosis_pH64", "MED1 Core Warburg pH 6.4 (+35.6e)"),
        ("AR_V7", "Human_ARV7_DBD_CE3_Tail", "AR-V7 DBD + CE3 Tail (+10.0e)"),
        ("MED1", "Human_WT_Core_pH74", "MED1 Core WT pH 7.4 (+31.0e)"),
        ("MED1", "Human_MAPK_CDK_8pST", "MED1 MAPK/CDK +8pST (+15.4e)"),
        ("ESR1", "Human_AF1_WT_pH74", "ESR1 AF-1 WT (-1.6e, 8.7% Arom)"),
        ("AR_V7", "Human_ARV7_TAU5_CE3_Fusion", "AR-V7 TAU5+CE3 Fusion (-3.8e)"),
        ("AR", "gnomAD_p.G216R_SAS", "AR p.G216R (1.25% SAS, -11.3e)"),
        ("AR", "Human_NTD_A_23Q_Ref_pH74", "AR NTD 23Q Ref (-12.3e, 17% QN)"),
        ("AR", "Human_NTD_A_19Q_AFR", "AR NTD 19Q AFR (-12.3e, Aggr PCa)"),
        ("AR", "Human_TAU5_PolyG_WT_pH74", "AR TAU5+23G WT (-11.1e, 9% Arom)"),
        ("ESR1", "Human_AF1_CDK2_MAPK_4pS", "ESR1 AF-1 CDK2/MAPK +4pS (-9.4e)"),
        ("AR", "Human_NTD_A_CDK9_5pSY", "AR NTD CDK9/CSK +5pSY (-22.1e)"),
        ("AR", "Human_TAU5_CRPC_Ack1_6pY", "AR TAU5 CRPC Ack1 +6pY (-22.8e)"),
    ]
    sub_rows = []
    for g, c, lbl in keep:
        m = df_hu[(df_hu["Gene"] == g) & (df_hu["Condition"] == c)].iloc[0]
        sub_rows.append((lbl, float(m["psi_Donnan_mV"])))

    y = np.arange(len(sub_rows))
    vals = [v for _, v in sub_rows]
    lbls = [l for l, _ in sub_rows]
    cols = ["#DC2626" if v > 0 else "#0284C7" for v in vals]
    ax.barh(y, vals, color=cols, alpha=0.88, height=0.68)
    for i, v in enumerate(vals):
        off = 0.45 if v >= 0 else -0.45
        ha = "left" if v >= 0 else "right"
        ax.text(v + off, i, f"{v:+.1f} mV", va="center", ha=ha, fontsize=7.6, fontweight="bold", color="#0F172A")

    ax.axvline(0, color="#0F172A", lw=1.0)
    ax.set_yticks(y)
    ax.set_yticklabels(lbls, fontsize=8.0, fontweight="bold")
    ax.invert_yaxis()
    ax.set_xlim(-12.5, 17.5)
    ax.set_xlabel("Analytical Donnan Potential psi (mV, 150 mM salt)", fontsize=9.5, fontweight="bold")
    ax.set_title("B. Human Breast & Prostate IDR Donnan Polarity Map\n23.0 mV Span: Cationic MED1/AR-V7 vs Anionic ERa+4pS & AR+6pY", fontsize=10.0, fontweight="bold", pad=8)
    ax.grid(True, axis="x", alpha=0.55)

    plt.tight_layout()
    out_png = FIG_DIR / "fig02_nr_cross_species_and_gnomad_polyq.png"
    fig.savefig(out_png, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Rendered {out_png}")


def render_fig03_calvados2_slabs() -> None:
    sum_csv = RES_DIR / "calvados2_wave3_summary.csv"
    if not sum_csv.exists():
        return
    df = pd.read_csv(sum_csv)
    if df.empty:
        return

    fig, axes = plt.subplots(1, 3, figsize=(19.2, 5.8), dpi=300)

    # Panel A: Suite O1 (MED1 + ESR1) & O2 (AR PolyQ) Density Profiles
    ax = axes[0]
    curves_a = [
        ("O1_MED1_ESR1_Human_WT", "MED1+ERa WT (pH 7.4)", "#1D4ED8", "-"),
        ("O1_MED1_ESR1_Phospho_4pS", "MED1+ERa +4pS (Endoc Res)", "#DC2626", "-"),
        ("O1_MED1_S1167F_ASJ_ESR1", "MED1 S1167F (ASJ)+ERa", "#7C3AED", "-."),
        ("O1_MED1_ESR1_TumorAcidosis_pH64", "MED1+ERa Acidosis pH 6.4", "#EA580C", "--"),
        ("O2_AR_NTD_19Q_AFR", "AR NTD 19Q (AFR)", "#0F766E", ":"),
        ("O2_AR_NTD_46Q_SBMA_Pathogenic", "AR NTD 46Q (SBMA)", "#065F46", "-."),
    ]
    for tag, lbl, col, ls in curves_a:
        pf = SLAB_DIR / f"{tag}_profiles.json"
        if pf.exists():
            p = json.loads(pf.read_text())
            ax.plot(np.array(p["z_nm"]) - 40.0, p["rho_mg_mL"], color=col, ls=ls, lw=2.0, label=lbl)
    ax.set_title("A. CALVADOS-2 Breast (MED1+ERa) &\nProstate (AR PolyQ) Density Profiles", fontsize=9.8, fontweight="bold", pad=8)
    ax.set_xlabel("Distance from Slab Center z (nm)", fontsize=9.2, fontweight="bold")
    ax.set_ylabel("Protein Density rho(z) [mg/mL]", fontsize=9.2, fontweight="bold")
    ax.legend(loc="upper right", fontsize=7.4, frameon=True, facecolor="white")
    ax.grid(True, alpha=0.5)

    # Panel B: Explicit Spatial Donnan Potential psi(z) Across Nuclear Oncology Condensates
    ax = axes[1]
    curves_b = [
        ("O1_MED1_Human_WT_Solo", "MED1 Solo (+psi Super-Enhancer)", "#DC2626", "-"),
        ("O1_MED1_ESR1_Phospho_4pS", "MED1 + ERa +4pS Co-Condensate", "#7C3AED", "-"),
        ("O3_AR_NTD_23Q_MED1_CoCond", "AR 23Q + MED1 Co-Condensate", "#EA580C", "--"),
        ("O3_AR_V7_TAU5_CE3_MED1", "AR-V7 (TAU5+CE3) + MED1", "#0F766E", "-."),
        ("O2_AR_NTD_23Q_Human_WT", "AR NTD 23Q Solo (-psi)", "#2563EB", "-"),
        ("O3_AR_TAU5_CRPC_6pY", "AR TAU5 CRPC +6pY (-psi Sink)", "#0369A1", "--"),
    ]
    for tag, lbl, col, ls in curves_b:
        pf = SLAB_DIR / f"{tag}_profiles.json"
        if pf.exists():
            p = json.loads(pf.read_text())
            ax.plot(np.array(p["z_nm"]) - 40.0, p["psi_mV"], color=col, ls=ls, lw=2.0, label=lbl)
    ax.axhline(0, color="#0F172A", lw=1.0)
    ax.set_title("B. Explicit Spatial Donnan Potential psi(z)\nCationic MED1 vs Anionic AR-NTD / CRPC +6pY", fontsize=9.8, fontweight="bold", pad=8)
    ax.set_xlabel("Distance from Slab Center z (nm)", fontsize=9.2, fontweight="bold")
    ax.set_ylabel("Local Donnan Potential psi(z) [mV]", fontsize=9.2, fontweight="bold")
    ax.legend(loc="lower left", fontsize=7.2, frameon=True, facecolor="white")
    ax.grid(True, alpha=0.5)

    # Panel C: All Completed Slabs Dense Concentration Stability Bars
    ax = axes[2]
    df_s = df.sort_values("job_tag")
    y = np.arange(len(df_s))
    cols = []
    for s in df_s["suite"]:
        if "O1" in s:
            cols.append("#DC2626")
        elif "O2" in s:
            cols.append("#7C3AED")
        else:
            cols.append("#0F766E")
    ax.barh(y, df_s["c_dense_mg_mL"], color=cols, alpha=0.88, height=0.68)
    ax.set_yticks(y)
    ax.set_yticklabels([t.replace("O1_", "").replace("O2_", "").replace("O3_", "") for t in df_s["job_tag"]], fontsize=7.4, fontweight="bold")
    ax.invert_yaxis()
    ax.set_xlabel("Dense Core Concentration c_dense (mg/mL)", fontsize=9.2, fontweight="bold")
    ax.set_title(f"C. CALVADOS-2 Oncology Stability ({len(df_s)} Slabs)\nRed=MED1/ERa | Purple=AR PolyQ | Green=TAU5/AR-V7", fontsize=9.8, fontweight="bold", pad=8)
    ax.grid(True, axis="x", alpha=0.5)

    plt.tight_layout()
    out_png = FIG_DIR / "fig03_calvados2_wave3_oncology_slabs.png"
    fig.savefig(out_png, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Rendered {out_png}")


def main() -> None:
    render_fig00_redesign_2d_grid()
    render_fig01_lombardo_and_resistance_pkpd()
    render_fig02_cross_species_and_gnomad_polyq()
    render_fig03_calvados2_slabs()


if __name__ == "__main__":
    main()
