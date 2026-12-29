#!/usr/bin/env python3
"""Wave 4 / Module 4E: Render Publication 300-DPI Figures (Figs 0-3) for
Oncology TKI Acidic-Sponge Resistance & pH-Gated His-Rich CMGC Splicing Kinases.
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

ROOT = Path("/home/yorekms/.gemini/antigravity/scratch/llps-pragmatic-simulations/wave04_tki_sponge_cmgc_ph")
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


def render_fig00_tki_cmgc_2d_grid() -> None:
    df = pd.read_csv(RES_DIR / "tki_cmgc_drug_partitioning_and_redesigns.csv").set_index("Drug")
    picks = [
        ("Imatinib",             "Imatinib (Lyso 175x | 15x Shift)"),
        ("Imatinib_M7_Morph",    "Imatinib M7-Morph (Q=0 | 36x Sel)"),
        ("Nilotinib",            "Nilotinib (Q=0 Clinical Benchmark)"),
        ("Osimertinib",          "Osimertinib (Lyso 89x | 8.4x Shift)"),
        ("Osimertinib_M7_Morph", "Osimertinib M7-Morph (Q=0 | 19x Sel)"),
        ("Osimertinib_M5_CF3",   "Osimertinib M5-CF3 (Q=0 | 19x Sel)"),
        ("Sunitinib",            "Sunitinib (Gotink Lyso Trap)"),
        ("Sunitinib_M7_Morph",   "Sunitinib M7-Morph (Q=0 | QED 0.66)"),
        ("Crizotinib_M5_CF3",    "Crizotinib M5-CF3 (Q=0 | 10x Sel)"),
        ("Cirtuvivint_SM08502",  "Cirtuvivint (Q=+1 | pH 6.4 Drop!)"),
        ("Cirtuvivint_M7_Morph", "Cirtuvivint M7-Morph (Q=0 | 37x Sel)"),
        ("Lorecivivint",         "Lorecivivint (Q=0 CLK2/DYRK1A)"),
    ]
    smi_list = [str(df.loc[k, "SMILES"]) for k, _ in picks]
    lbl_list = [lbl for _, lbl in picks]
    out_png = FIG_DIR / "fig00_tki_cmgc_redesigns_2d.png"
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


def render_fig01_lombardo_tki_and_pkpd() -> None:
    df_lomb = pd.read_csv(RES_DIR / "lombardo_tki_targeted_cohort_audit.csv")
    m4b = json.loads((RES_DIR / "module4B_summary.json").read_text())
    df_tki = pd.read_csv(RES_DIR / "tki_lysosomal_sponge_resistance_pkpd.csv")
    df_cmgc = pd.read_csv(RES_DIR / "cmgc_ph_switch_speckle_pkpd.csv")

    fig, axes = plt.subplots(1, 3, figsize=(19.2, 6.0), dpi=300)

    # --- Panel A: Lombardo Targeted-Oncology / Kinase Cohort (15.5x Cationic vs Neutral Split) ---
    ax = axes[0]
    cmap = {"TKI_Cationic": "#DC2626", "TKI_Neutral": "#0284C7", "Targeted_Other": "#64748B"}
    mmap = {"TKI_Cationic": "o", "TKI_Neutral": "s", "Targeted_Other": "D"}
    for cls, grp in df_lomb.groupby("Targeted_Class"):
        lbl = {"TKI_Cationic": "Cationic TKI (med 15.2 L/kg)", "TKI_Neutral": "Neutral TKI (med 0.98 L/kg)", "Targeted_Other": "Other Targeted (mTOR/HDAC/Prot)"}[cls]
        ax.scatter(grp["log10_Kp_Acid"], grp["log10_VDss"], c=cmap[cls], marker=mmap[cls], s=78, alpha=0.88, edgecolors="white", lw=0.7, label=lbl)

    # Highlight iconic 29.9x Gefitinib -> Erlotinib matched pair arrow
    gef = df_lomb[df_lomb["Drug_ID"] == "Gefitinib"].iloc[0]
    erl = df_lomb[df_lomb["Drug_ID"] == "Erlotinib"].iloc[0]
    ax.annotate(
        "", xy=(erl["log10_Kp_Acid"], erl["log10_VDss"]), xytext=(gef["log10_Kp_Acid"], gef["log10_VDss"]),
        arrowprops=dict(arrowstyle="->", color="#B91C1C", lw=1.7, ls="--"),
    )
    ax.text(0.84, 0.72, "29.9x drop\n(same EGFR\ncore!)", fontsize=7.4, fontweight="bold", color="#991B1B", ha="center")

    callouts = [
        ("Gefitinib", (1.269, 1.362), (-52, 10), "Gefitinib (Q=+1,\n23.0 L/kg)"),
        ("Nintedanib", (1.766, 1.176), (-62, -28), "Nintedanib\n(Q=+2, 15.0)"),
        ("Cobimetinib", (0.980, 1.188), (-78, 8), "Cobimetinib\n(15.4)"),
        ("Imatinib", (1.574, 0.591), (-10, -24), "Imatinib (3.9)"),
        ("Erlotinib", (0.762, -0.114), (10, -14), "Erlotinib (Q=0,\n0.77 L/kg)"),
        ("Semaxanib", (0.460, -0.009), (-62, -22), "Semaxanib\n(0.98)"),
        ("Pazopanib", (1.021, -0.796), (8, 4), "Pazopanib (0.16)"),
    ]
    for _, (px, py), (dx, dy), txt in callouts:
        ax.annotate(txt, xy=(px, py), xytext=(dx, dy), textcoords="offset points",
                    fontsize=7.2, fontweight="bold", color="#0F172A",
                    arrowprops=dict(arrowstyle="-", color="#64748B", lw=0.7))

    ax.set_title(
        f"A. Lombardo Targeted/Kinase Human Vd,ss (n={m4b['lombardo_targeted_n']})\n"
        f"Cationic TKIs 15.5x > Neutral (p=0.012) | cLogP NS (p=0.79)",
        fontsize=9.8, fontweight="bold", pad=8,
    )
    ax.set_xlabel("Predicted Acidic-Condensate Partitioning log10(Kp_Acid)", fontsize=9.2, fontweight="bold")
    ax.set_ylabel("Empirical Human log10(Vd,ss [L/kg])", fontsize=9.2, fontweight="bold")
    ax.set_xlim(-0.35, 2.05)
    ax.set_ylim(-1.10, 1.85)
    ax.legend(loc="lower left", fontsize=7.1, frameon=True, facecolor="white", framealpha=0.92)
    ax.grid(True, alpha=0.5)

    # --- Panel B: TKI Non-Mutational Lysosomal Sponge Resistance & M7/M5/BafA1 Rescue ---
    ax = axes[1]
    show_tki = [
        ("Imatinib", "Imatinib\n(Q=+2 Lyso)"),
        ("Imatinib_M7_Morph", "Imat M7-Morph\n(Q=0)"),
        ("Osimertinib", "Osimertinib\n(Q=+1.5)"),
        ("Osimertinib_M7_Morph", "Osim M7-Morph\n(Q=0)"),
        ("Gefitinib", "Gefitinib\n(Q=+1)"),
        ("Erlotinib", "Erlotinib\n(Q=0)"),
        ("Sunitinib", "Sunitinib\n(Q=+1)"),
        ("Sunitinib_M7_Morph", "Sunit M7-Morph\n(Q=0)"),
        ("Crizotinib", "Crizotinib\n(Q=+1)"),
        ("Crizotinib_M5_CF3", "Crizo M5-CF3\n(Q=0)"),
    ]
    piv = df_tki.pivot(index="Drug", columns="Regime", values="Target_Engagement_pct")
    shf = df_tki[df_tki["Regime"] == "Resistant_Gotink_6xLyso_pH46"].set_index("Drug")["Apparent_IC50_Shift_fold"]
    keys = [k for k, _ in show_tki]
    lbls = [l for _, l in show_tki]
    y = np.arange(len(keys))
    h = 0.27
    ax.barh(y - h, [piv.loc[k, "Sensitive_Baseline_Tumor"] for k in keys], height=h, color="#3B82F6", alpha=0.88, label="Sensitive Baseline")
    ax.barh(y,     [piv.loc[k, "Resistant_Gotink_6xLyso_pH46"] for k in keys], height=h, color="#DC2626", alpha=0.90, label="6x Lyso pH 4.6 Resist")
    ax.barh(y + h, [piv.loc[k, "BafA1_Lyso_Alkalinized_pH68"] for k in keys], height=h, color="#10B981", alpha=0.88, label="+ BafA1 Rescue (pH 6.8)")

    for i, k in enumerate(keys):
        v = piv.loc[k, "Resistant_Gotink_6xLyso_pH46"]
        sf = shf.loc[k]
        ax.text(max(v, piv.loc[k, "Sensitive_Baseline_Tumor"]) + 1.5, i, f"{sf:.1f}x IC50", va="center", fontsize=7.0,
                fontweight="bold", color="#991B1B" if sf >= 3.0 else "#065F46")

    ax.set_yticks(y)
    ax.set_yticklabels(lbls, fontsize=7.5, fontweight="bold")
    ax.set_ylim(len(keys) - 0.3, -1.35)
    ax.set_xlim(0, 125)
    ax.set_xlabel("Effective Cytosolic / Hub Kinase Engagement (%)", fontsize=9.2, fontweight="bold")
    ax.set_title("B. TKI Acidic-Sponge Resistance (Gotink 6x Lyso)\nM7/M5 Redesigns & BafA1 Alkalinization Rescue", fontsize=9.8, fontweight="bold", pad=8)
    ax.legend(loc="upper center", ncol=3, fontsize=6.6, frameon=True, facecolor="white")
    ax.grid(True, axis="x", alpha=0.5)

    # --- Panel C: Warburg pH 7.4 -> 6.4 -> 6.0 His-Rich CMGC Speckle Gating ---
    ax = axes[2]
    cmgc_show = ["Cirtuvivint_SM08502", "Cirtuvivint_M7_Morph", "Lorecivivint", "Harmine", "TG003", "SRPIN340"]
    cmgc_lbl = ["Cirtuvivint\n(Q=+1)", "Cirtuv M7-Morph\n(Q=0)", "Lorecivivint\n(Q=0)", "Harmine\n(pKa 7.6)", "TG003\n(Q=0)", "SRPIN340\n(Q=0)"]
    piv_c = df_cmgc.pivot(index="Drug", columns="Regime", values="CLK14_Engagement_pct")
    x = np.arange(len(cmgc_show))
    w = 0.25
    ax.bar(x - w, [piv_c.loc[k, "Physiological_pH74"] for k in cmgc_show], width=w, color="#0EA5E9", label="Physiological pH 7.4")
    ax.bar(x,     [piv_c.loc[k, "Warburg_Tumor_pH64"] for k in cmgc_show], width=w, color="#F59E0B", label="Warburg Tumor pH 6.4")
    ax.bar(x + w, [piv_c.loc[k, "Deep_Ischemic_pH60"] for k in cmgc_show], width=w, color="#DC2626", label="Deep Acidosis pH 6.0")

    for i, k in enumerate(cmgc_show):
        v64 = piv_c.loc[k, "Warburg_Tumor_pH64"]
        v60 = piv_c.loc[k, "Deep_Ischemic_pH60"]
        ax.text(i + w, v60 + 1.5, f"{v60:.0f}%", ha="center", va="bottom", fontsize=7.2, fontweight="bold",
                color="#991B1B" if v60 < 70 else "#065F46")

    ax.set_xticks(x)
    ax.set_xticklabels(cmgc_lbl, fontsize=7.7, fontweight="bold", rotation=16, ha="right")
    ax.set_ylim(0, 118)
    ax.set_ylabel("CLK1/4 & DYRK1A Speckle Engagement (%)", fontsize=9.2, fontweight="bold")
    ax.set_title("C. Warburg Acidosis pH-Gated CMGC Kinases\nCirtuvivint Collapse (84%->30%) vs M7-Morph (95%)", fontsize=9.8, fontweight="bold", pad=8)
    ax.legend(loc="upper center", ncol=3, fontsize=6.7, frameon=True, facecolor="white")
    ax.grid(True, axis="y", alpha=0.5)

    plt.tight_layout()
    out_png = FIG_DIR / "fig01_lombardo_tki_sponge_and_cmgc_ph.png"
    fig.savefig(out_png, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Rendered {out_png}")


def render_fig02_kinase_ph_switch_and_species() -> None:
    df_hu = pd.read_csv(RES_DIR / "kinase_human_variants_idr_biophysics.csv")
    df_sp = pd.read_csv(RES_DIR / "kinase_cross_species_idr_grammar.csv")

    fig, axes = plt.subplots(1, 2, figsize=(15.8, 6.0), dpi=300)

    # --- Panel A: pH 7.4 vs pH 6.4 Charge Switch Across Human CMGC & TKI Kinases ---
    ax = axes[0]
    pairs = [
        ("CLK2", "Human_WT_pH74", "Human_Acidosis_pH64", "CLK2\n(5.6% His)"),
        ("CLK1", "Human_WT_pH74", "Human_Acidosis_pH64", "CLK1\n(10.7% His)"),
        ("CLK4", "Human_WT_pH74", "Human_Acidosis_pH64", "CLK4\n(10.9% His)"),
        ("ABL1", "Human_CIDR_Core_pH74", None, "ABL1 C-IDR\n(CML)"),
        ("DYRK1A", "Human_WT_pH74", "Human_Acidosis_pH64", "DYRK1A\n(13-His!)"),
        ("EGFR", "Human_CTail_WT_pH74", "Human_CTail_Active_7pY", "EGFR\n(WT -> 7pY)"),
        ("VEGFR2", "Human_KDR_CTail_WT_pH74", "Human_KDR_Active_5pY", "VEGFR2\n(WT -> 5pY)"),
        ("SRPK1", "Human_WT_pH74", None, "SRPK1\n(Spacer)"),
        ("SRPK2", "Human_WT_pH74", "Human_HyperPhospho_9pST", "SRPK2\n(WT -> 9pST)"),
    ]
    x = np.arange(len(pairs))
    w = 0.36
    v74, v_pert = [], []
    for g, c1, c2, _ in pairs:
        q1 = float(df_hu[(df_hu["Gene"] == g) & (df_hu["Condition"] == c1)]["Q_net"].iloc[0])
        q2 = float(df_hu[(df_hu["Gene"] == g) & (df_hu["Condition"] == c2)]["Q_net"].iloc[0]) if c2 else q1
        v74.append(q1)
        v_pert.append(q2)

    ax.bar(x - w / 2, v74, width=w, color="#3B82F6", alpha=0.88, label="Basal pH 7.4 (WT)")
    ax.bar(x + w / 2, v_pert, width=w, color="#DC2626", alpha=0.88, label="Warburg pH 6.4 Acidosis / Oncogenic Phospho")
    ax.axhline(0, color="#0F172A", lw=1.0)

    # Annotate DYRK1A +13.7e inversion & EGFR -13.7e 7pY plunge
    ax.annotate("+13.7e\nFLIP!", xy=(4 + w / 2, 10.8), xytext=(4 + w / 2, 21.0),
                ha="center", fontsize=8.0, fontweight="bold", color="#B91C1C",
                arrowprops=dict(arrowstyle="->", color="#B91C1C", lw=1.3))
    ax.annotate("-13.7e\n7pY", xy=(5 + w / 2, -30.3), xytext=(5 + w / 2, -45.0),
                ha="center", fontsize=7.6, fontweight="bold", color="#1D4ED8",
                arrowprops=dict(arrowstyle="->", color="#1D4ED8", lw=1.1))

    ax.set_xticks(x)
    ax.set_xticklabels([p[3] for p in pairs], fontsize=7.8, fontweight="bold")
    ax.set_ylim(-68, 48)
    ax.set_ylabel("Net IDR Charge Q_net (e)", fontsize=9.4, fontweight="bold")
    ax.set_title("A. 98e Electrostatic Mirror & pH/Phospho Switches Across Kinases\nDYRK1A 13-His Flips -2.9e -> +10.8e at pH 6.4 | EGFR/SRPK2 Plunge on Phospho", fontsize=9.8, fontweight="bold", pad=8)
    ax.legend(loc="upper right", fontsize=7.8, frameon=True, facecolor="white")
    ax.grid(True, axis="y", alpha=0.5)

    # --- Panel B: 450-Myr Conservation of DYRK1A & CLK1/4 Acidosis Charge Swing (7 Vertebrates) ---
    ax = axes[1]
    sp_order = ["Human", "Rhesus", "Dog", "Mouse", "Rat", "Chicken", "Zebrafish"]
    genes_sp = [
        ("DYRK1A", "#DC2626", "DYRK1A (pLI=1.000, [4,13]-His Conserved!)"),
        ("CLK4", "#7C3AED", "CLK4 (10.9-15.4% His)"),
        ("CLK1", "#0284C7", "CLK1 (10.0-14.5% His)"),
        ("EGFR", "#10B981", "EGFR C-Tail (2.1-4.1% His)"),
        ("SRPK2", "#64748B", "SRPK2 Acidic Brush (1.5% His)"),
    ]
    x2 = np.arange(len(sp_order))
    w2 = 0.16
    for gi, (g, col, lbl) in enumerate(genes_sp):
        sub = df_sp[df_sp["Gene"] == g].set_index("Species")
        vals = [float(sub.loc[s, "Delta_Q_pH74_to_64"]) if s in sub.index else 0.0 for s in sp_order]
        ax.bar(x2 + (gi - 2.0) * w2, vals, width=w2, color=col, alpha=0.88, label=lbl)

    ax.set_xticks(x2)
    ax.set_xticklabels(sp_order, fontsize=8.8, fontweight="bold")
    ax.set_ylim(0, 19.5)
    ax.set_ylabel("Acidosis Protonation Surge Delta_Q (pH 7.4 -> 6.4) [e]", fontsize=9.4, fontweight="bold")
    ax.set_title("B. 450-Myr Evolutionary Conservation of His-Rich pH Gating\nDYRK1A +13.66e Surge Identical From Chicken to Human", fontsize=9.8, fontweight="bold", pad=8)
    ax.legend(loc="upper center", ncol=2, fontsize=7.3, frameon=True, facecolor="white")
    ax.grid(True, axis="y", alpha=0.5)

    plt.tight_layout()
    out_png = FIG_DIR / "fig02_kinase_ph_switch_and_species.png"
    fig.savefig(out_png, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Rendered {out_png}")


def render_fig03_calvados2_slabs() -> None:
    sum_csv = RES_DIR / "calvados2_wave4_summary.csv"
    if not sum_csv.exists():
        return
    df = pd.read_csv(sum_csv)
    if df.empty:
        return

    fig, axes = plt.subplots(1, 3, figsize=(19.2, 5.8), dpi=300)

    # Panel A: Warburg pH 7.4 -> 6.4 Switching Profiles (DYRK1A+SRPK1 & CLK1+SRPK1)
    ax = axes[0]
    curves_a = [
        ("K1_DYRK1A_SRPK1_pH74", "DYRK1A+SRPK1 pH 7.4 (Basal)", "#2563EB", "--"),
        ("K1_DYRK1A_SRPK1_Acidosis_pH64", "DYRK1A+SRPK1 pH 6.4 (Acidosis!)", "#DC2626", "-"),
        ("K1_CLK1_SRPK1_Human_WT_pH74", "CLK1+SRPK1 WT pH 7.4", "#0F766E", "-"),
        ("K1_CLK1_SRPK1_Acidosis_pH64", "CLK1+SRPK1 Acidosis pH 6.4", "#EA580C", "-."),
        ("K1_CLK1_N99D_AFR_SRPK1_pH74", "CLK1 N99D (AFR)+SRPK1", "#7C3AED", ":"),
        ("K2_CLK2_SRPK2_Human_WT_pH74", "CLK2+SRPK2 (Exp 11 Ref)", "#065F46", "-."),
    ]
    for tag, lbl, col, ls in curves_a:
        pf = SLAB_DIR / f"{tag}_profiles.json"
        if pf.exists():
            p = json.loads(pf.read_text())
            ax.plot(np.array(p["z_nm"]) - 40.0, p["rho_mg_mL"], color=col, ls=ls, lw=2.0, label=lbl)
    ax.set_title("A. CALVADOS-2 CMGC Warburg pH 7.4 -> 6.4\nDYRK1A/CLK1/CLK2 + SRPK1/2 Profiles", fontsize=9.8, fontweight="bold", pad=8)
    ax.set_xlabel("Distance from Slab Center z (nm)", fontsize=9.2, fontweight="bold")
    ax.set_ylabel("Protein Density rho(z) [mg/mL]", fontsize=9.2, fontweight="bold")
    ax.legend(loc="upper right", fontsize=7.2, frameon=True, facecolor="white")
    ax.grid(True, alpha=0.5)

    # Panel B: Explicit Spatial Donnan Potential psi(z) Across CMGC & TKI Target IDRs
    ax = axes[1]
    curves_b = [
        ("K3_ABL1_CIDR_S972L_ASJ_pH74", "ABL1 S972L ASJ (+10.5 mV!)", "#991B1B", "-"),
        ("K3_ABL1_CIDR_Human_WT_pH74", "ABL1 WT C-IDR (+7.7 mV)", "#EF4444", "--"),
        ("K1_DYRK1A_Human_Acidosis_pH64", "DYRK1A pH 6.4 (+7.5 mV Flip!)", "#EA580C", "-"),
        ("K1_DYRK1A_Human_WT_pH74", "DYRK1A pH 7.4 (-1.3 mV Basal)", "#7C3AED", "--"),
        ("K1_CLK1_SRPK1_Acidosis_pH64", "CLK1+SRPK1 pH 6.4 (+5.9 mV)", "#0F766E", "-."),
        ("K3_EGFR_CTail_Active_7pY", "EGFR Active 7pY (-10.3 mV)", "#2563EB", "-"),
        ("K3_VEGFR2_KDR_CTail_Human_WT", "VEGFR2/KDR C-Tail (-6.8 mV)", "#0369A1", "--"),
    ]
    for tag, lbl, col, ls in curves_b:
        pf = SLAB_DIR / f"{tag}_profiles.json"
        if pf.exists():
            p = json.loads(pf.read_text())
            ax.plot(np.array(p["z_nm"]) - 40.0, p["psi_mV"], color=col, ls=ls, lw=1.9, label=lbl)
    ax.axhline(0, color="#0F172A", lw=1.0)
    ax.set_ylim(-14.5, 16.5)
    ax.set_title("B. Explicit Spatial Donnan Potential psi(z)\n20.7 mV Core / 26.3 mV Peak Kinase Dipole", fontsize=9.8, fontweight="bold", pad=8)
    ax.set_xlabel("Distance from Slab Center z (nm)", fontsize=9.2, fontweight="bold")
    ax.set_ylabel("Local Donnan Potential psi(z) [mV]", fontsize=9.2, fontweight="bold")
    ax.legend(loc="upper left", fontsize=6.7, frameon=True, facecolor="white", framealpha=0.94)
    ax.grid(True, alpha=0.5)

    # Panel C: All Completed Slabs Dense Core Stability Bars (Explicit Clean Labels)
    ax = axes[2]
    clean_labels = {
        "K1_DYRK1A_Human_WT_pH74":       "DYRK1A WT (pH 7.4)",
        "K1_DYRK1A_Human_Acidosis_pH64": "DYRK1A Acidosis (pH 6.4)",
        "K1_DYRK1A_SRPK1_pH74":          "DYRK1A+SRPK1 (pH 7.4)",
        "K1_DYRK1A_SRPK1_Acidosis_pH64": "DYRK1A+SRPK1 (pH 6.4)",
        "K1_CLK1_SRPK1_Human_WT_pH74":   "CLK1+SRPK1 WT (pH 7.4)",
        "K1_CLK1_SRPK1_Acidosis_pH64":   "CLK1+SRPK1 (pH 6.4)",
        "K1_CLK1_N99D_AFR_SRPK1_pH74":   "CLK1 N99D (AFR)+SRPK1",
        "K2_CLK2_SRPK2_Human_WT_pH74":   "CLK2+SRPK2 WT (pH 7.4)",
        "K2_CLK2_SRPK2_Acidosis_pH64":   "CLK2+SRPK2 (pH 6.4)",
        "K2_CLK4_SRPK1_Human_WT_pH74":   "CLK4+SRPK1 WT (pH 7.4)",
        "K2_CLK1_SRPK1_R375G_EAS_pH74":  "CLK1+SRPK1 R375G (EAS)",
        "K2_CLK1_SRPK1_Mouse_WT_pH74":   "Mouse Clk1+Srpk1 (pH 7.4)",
        "K3_EGFR_CTail_Human_WT_pH74":   "EGFR C-Tail WT",
        "K3_EGFR_CTail_Active_7pY":      "EGFR C-Tail Active 7pY",
        "K3_EGFR_CTail_S1162N_AFR_pH74": "EGFR C-Tail S1162N (AFR)",
        "K3_ABL1_CIDR_Human_WT_pH74":    "ABL1 C-IDR WT",
        "K3_ABL1_CIDR_S972L_ASJ_pH74":   "ABL1 C-IDR S972L (ASJ)",
        "K3_VEGFR2_KDR_CTail_Human_WT":  "VEGFR2/KDR C-Tail WT",
    }
    order_tags = [t for t in clean_labels if t in set(df["job_tag"])]
    df_s = df.set_index("job_tag").loc[order_tags].reset_index()
    y = np.arange(len(df_s))
    cols = ["#DC2626" if "K1" in s else ("#7C3AED" if "K2" in s else "#0F766E") for s in df_s["suite"]]
    ax.barh(y, df_s["c_dense_mg_mL"], color=cols, alpha=0.88, height=0.68)
    for i, r in df_s.iterrows():
        ax.text(r["c_dense_mg_mL"] + 4.5, i, f"{r['psi_Donnan_core_mV']:+.1f} mV", va="center", fontsize=6.7, fontweight="bold", color="#1E293B")
    ax.set_yticks(y)
    ax.set_yticklabels([clean_labels[t] for t in df_s["job_tag"]], fontsize=7.4, fontweight="bold")
    ax.invert_yaxis()
    ax.set_xlim(0, 455)
    ax.set_xlabel("Dense Core Concentration c_dense (mg/mL) [label = psi_core]", fontsize=8.8, fontweight="bold")
    ax.set_title(f"C. CALVADOS-2 Kinase Stability ({len(df_s)} Slabs)\nRed=K1 pH-Switch | Purple=K2 CLK/SRPK | Teal=K3 TKI IDRs", fontsize=9.6, fontweight="bold", pad=8)
    ax.grid(True, axis="x", alpha=0.5)

    plt.tight_layout()
    out_png = FIG_DIR / "fig03_calvados2_wave4_tki_cmgc_slabs.png"
    fig.savefig(out_png, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Rendered {out_png}")


def main() -> None:
    render_fig00_tki_cmgc_2d_grid()
    render_fig01_lombardo_tki_and_pkpd()
    render_fig02_kinase_ph_switch_and_species()
    render_fig03_calvados2_slabs()


if __name__ == "__main__":
    main()
