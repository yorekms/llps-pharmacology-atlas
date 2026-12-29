#!/usr/bin/env python3
"""Wave 5 / Module 5E: Render Publication 300-DPI Figures (Figs 0-3) for
Cardiac Arrhythmia & Epilepsy Phospho-Gated Channelome (SCN5A, KCNH2/hERG,
HCN4, SCN2A, SCN8A, CFTR).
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

ROOT = Path("/home/yorekms/.gemini/antigravity/scratch/llps-pragmatic-simulations/wave05_channelome_phospho_llps")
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


def render_fig00_channelome_2d_grid() -> None:
    df = pd.read_csv(RES_DIR / "channelome_drug_partitioning_and_redesigns.csv").set_index("Drug")
    picks = [
        ("Amiodarone",            "Amiodarone (pKa 8.7 | Vd 60!)"),
        ("Amiodarone_M7_Morph",   "Amio M7-Morph (pKa 6.4 | 13x Cut)"),
        ("Amiodarone_M5_CF3",     "Amio M5-CF3 (pKa 4.9 | 201x Cut)"),
        ("Flecainide",            "Flecainide (pKa 9.3 | Vd 6.1)"),
        ("Flecainide_M7_Morph",   "Fleca 2-Morph (pKa 6.8 | 8x Cut)"),
        ("Flecainide_55diF_Pip",  "Fleca 5,5-diF-Pip (pKa 5.8 | 34x)"),
        ("Ivabradine",            "Ivabradine (pKa 8.5 | HCN4)"),
        ("Ivabradine_M5_CF3",     "Ivab M5-CF3 (pKa 4.9 | 133x Cut)"),
        ("Dofetilide_M5_CF3",     "Dofet M5-CF3 (pKa 4.8 | hERG)"),
        ("Lumacaftor",            "Lumacaftor (Q=-1 | CFTR/PDE4D)"),
        ("Lumacaftor_MOD1_Amide", "Luma MOD1-Amide (Q=0 | PKA-Inv)"),
        ("Tezacaftor",            "Tezacaftor (Trikafta Q=0)"),
    ]
    smi_list = [str(df.loc[k, "SMILES"]) for k, _ in picks]
    lbl_list = [lbl for _, lbl in picks]
    out_png = FIG_DIR / "fig00_channelome_redesigns_2d.png"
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


def render_fig01_lombardo_and_channelome_pkpd() -> None:
    df_lomb = pd.read_csv(RES_DIR / "lombardo_channelome_cohort_audit.csv")
    m5b = json.loads((RES_DIR / "module5B_summary.json").read_text())
    df_aa = pd.read_csv(RES_DIR / "antiarrhythmic_phospholipidosis_hysteresis_pkpd.csv")
    df_ec = pd.read_csv(RES_DIR / "epilepsy_ais_and_cftr_pka_pkpd.csv")

    fig, axes = plt.subplots(1, 3, figsize=(19.5, 6.2), dpi=300)

    # --- Panel A: Lombardo Channelome Cohort (Antiarrhythmics 4.1x > Antiseizure, 21.5x Amlodipine/Nifedipine) ---
    ax = axes[0]
    cmap = {"Antiarrhythmic_Cardiac": "#DC2626", "Antiseizure_Channel": "#0284C7", "CaV_NaV_Blocker_Other": "#64748B"}
    mmap = {"Antiarrhythmic_Cardiac": "o", "Antiseizure_Channel": "s", "CaV_NaV_Blocker_Other": "D"}
    lmap = {
        "Antiarrhythmic_Cardiac": f"Antiarrhythmics (med {m5b['antiarrhythmic_median_VDss']:.2f} L/kg)",
        "Antiseizure_Channel": f"Antiseizure AEDs (med {m5b['antiseizure_median_VDss']:.2f} L/kg)",
        "CaV_NaV_Blocker_Other": "CaV/NaV CCBs & Local Anesth.",
    }
    for cls, grp in df_lomb.groupby("Channel_Class"):
        ax.scatter(grp["log10_Kp_Acid"], grp["log10_VDss"], c=cmap[cls], marker=mmap[cls], s=74, alpha=0.88, edgecolors="white", lw=0.7, label=lmap[cls])

    # Iconic 21.5x Amlodipine -> Nifedipine DHP matched pair arrow
    amlo = df_lomb[df_lomb["Drug_ID"] == "Amlodipine"].iloc[0]
    nife = df_lomb[df_lomb["Drug_ID"] == "Nifedipine"].iloc[0]
    ax.annotate(
        "", xy=(nife["log10_Kp_Acid"], nife["log10_VDss"]), xytext=(amlo["log10_Kp_Acid"], amlo["log10_VDss"]),
        arrowprops=dict(arrowstyle="->", color="#B91C1C", lw=1.6, ls="--"),
    )
    ax.text(0.14, 0.78, "21.5x drop\n(same DHP\nCaV core!)", fontsize=7.2, fontweight="bold", color="#991B1B", ha="center")

    callouts = [
        ("Amiodarone",   (-58, -22), "Amiodarone\n(Q=+1, 60 L/kg)"),
        ("Dronedarone",  (-62, 10),  "Dronedarone (20)"),
        ("Amlodipine",   (-70, 8),   "Amlodipine\n(Q=+1, 17)"),
        ("Flecainide",   (12, 10),   "Flecainide (6.1)"),
        ("Nifedipine",   (-68, -16), "Nifedipine\n(Q=0, 0.79)"),
        ("Lacosamide",   (12, -14),  "Lacosamide (0.58)"),
        ("Valproic Acid",(10, 8),    "Valproate\n(Q=-1, 0.14)"),
        ("Fosphenytoin", (10, -8),   "Fosphenytoin\n(Q=-2, 0.06)"),
    ]
    lidx = df_lomb.set_index("Drug_ID")
    for name, (dx, dy), txt in callouts:
        if name in lidx.index:
            px, py = float(lidx.loc[name, "log10_Kp_Acid"]), float(lidx.loc[name, "log10_VDss"])
            ax.annotate(txt, xy=(px, py), xytext=(dx, dy), textcoords="offset points",
                        fontsize=7.0, fontweight="bold", color="#0F172A",
                        arrowprops=dict(arrowstyle="-", color="#64748B", lw=0.7))

    ax.set_title(
        f"A. Lombardo Channelome Human Vd,ss (n={m5b['lombardo_channelome_n']})\n"
        f"log10(Kp_Acid) rho={m5b['spearman_log10_Kp_Acid_vs_VDss']['rho']:.3f} (p=2.3e-5) | AAD 4.1x > AED",
        fontsize=9.6, fontweight="bold", pad=8,
    )
    ax.set_xlabel("Predicted Acidic-Condensate Partitioning log10(Kp_Acid)", fontsize=9.0, fontweight="bold")
    ax.set_ylabel("Empirical Human log10(Vd,ss [L/kg])", fontsize=9.0, fontweight="bold")
    ax.set_xlim(-1.15, 1.85)
    ax.set_ylim(-1.45, 2.05)
    ax.legend(loc="upper left", fontsize=6.9, frameon=True, facecolor="white", framealpha=0.93)
    ax.grid(True, alpha=0.5)

    # --- Panel B: Antiarrhythmic Phospholipidosis Ladder (Log10 Kp_Lyso_Total & Washout t50) ---
    ax = axes[1]
    p4 = df_aa[df_aa["Regime"] == "Pulmonary_Phospholipidosis_4x"].set_index("Drug")
    show_aa = [
        ("Amiodarone",           "Amiodarone (pKa 8.7)"),
        ("Amiodarone_M7_Morph",  "Amio M7-Morph (6.4)"),
        ("Amiodarone_M7_Polar",  "Amio M7-Polar (6.4)"),
        ("Amiodarone_33diF_Pip", "Amio 3,3-diF-Pip (5.6)"),
        ("Amiodarone_M5_CF3",    "Amio M5-CF3 (4.9)"),
        ("Dronedarone",          "Dronedarone (9.4)"),
        ("Dronedarone_M5_CF3",   "Droned M5-CF3 (4.9)"),
        ("Flecainide",           "Flecainide (9.3)"),
        ("Flecainide_55diF_Pip", "Fleca 5,5-diF-Pip (5.8)"),
        ("Ivabradine",           "Ivabradine (8.5)"),
        ("Ivabradine_M5_CF3",    "Ivab M5-CF3 (4.9)"),
        ("Vernakalant",          "Vernakalant (5.4 Ctrl)"),
    ]
    y = np.arange(len(show_aa))
    vals = [float(np.log10(p4.loc[k, "Kp_Lyso_Total"])) for k, _ in show_aa]
    t50s = [float(p4.loc[k, "Washout_t50_days"]) for k, _ in show_aa]
    cols = ["#DC2626" if v >= 3.0 else ("#F59E0B" if v >= 2.2 else "#10B981") for v in vals]
    ax.barh(y, vals, color=cols, alpha=0.88, height=0.68)
    for i, (v, t50) in enumerate(zip(vals, t50s)):
        ax.text(v + 0.08, i, f"{10**v:,.0f}x (t50={t50:.1f}d)", va="center", fontsize=6.9, fontweight="bold", color="#0F172A")
    ax.set_yticks(y)
    ax.set_yticklabels([l for _, l in show_aa], fontsize=7.5, fontweight="bold")
    ax.invert_yaxis()
    ax.set_xlim(0, 5.55)
    ax.set_xlabel("Pulmonary 4x Lysosome Sponge log10(Kp_Lyso_Total)", fontsize=9.0, fontweight="bold")
    ax.set_title("B. Antiarrhythmic Phospholipidosis & Washout Ladder\nM5/3,3-diF Cut Amiodarone Trap 55-201x (t50: 15.4->0.5d)", fontsize=9.6, fontweight="bold", pad=8)
    ax.grid(True, axis="x", alpha=0.5)

    # --- Panel C: Epilepsy Neutral AEDs vs Cationic NaV Blockers (3x Lyso) & CFTR PKA Gate ---
    ax = axes[2]
    ais = df_ec[(df_ec["System"] == "Epilepsy_AIS_SCN2A") & (df_ec["Regime"] == "AIS_Epileptic_LysoExpand_3x")].set_index("Drug")
    show_ais = [
        ("Carbamazepine",        "Carbamaz.\n(Q=0)"),
        ("Phenytoin",            "Phenytoin\n(Q=0)"),
        ("Cenobamate",           "Cenobam.\n(Q=0)"),
        ("Lacosamide",           "Lacosam.\n(Q=0)"),
        ("Lamotrigine",          "Lamotrig.\n(pKa 5.7)"),
        ("Flecainide_55diF_Pip", "Fleca-diF\n(pKa 5.8)"),
        ("Lidocaine",            "Lidocaine\n(pKa 7.9)"),
        ("Flecainide",           "Flecainide\n(pKa 9.3)"),
    ]
    x = np.arange(len(show_ais))
    eng = [float(ais.loc[k, "Target_Engagement_pct"]) for k, _ in show_ais]
    lyso = [float(ais.loc[k, "Frac_Lyso_Trapped_pct"]) for k, _ in show_ais]
    w = 0.36
    ax.bar(x - w/2, eng, width=w, color="#0EA5E9", alpha=0.90, label="AIS NaV1.2/1.6 Engagement (%)")
    ax.bar(x + w/2, lyso, width=w, color="#DC2626", alpha=0.88, label="Lysosomal Sequestration (%)")
    for i, (e, l) in enumerate(zip(eng, lyso)):
        ax.text(i - w/2, e + 1.5, f"{e:.0f}%", ha="center", va="bottom", fontsize=6.7, fontweight="bold", color="#0369A1")
    ax.set_xticks(x)
    ax.set_xticklabels([lbl for _, lbl in show_ais], fontsize=7.2, fontweight="bold", rotation=18, ha="right")
    ax.set_ylim(0, 115)
    ax.set_ylabel("Fraction (%)", fontsize=9.0, fontweight="bold")
    ax.set_title("C. Why Neutral Epilepsy AEDs Bypass Acidic-Sponge Collapse\nNeutral AEDs (83-87% AIS) vs Cationic Flecainide (36%)", fontsize=9.6, fontweight="bold", pad=8)
    ax.legend(loc="upper center", ncol=2, fontsize=6.9, frameon=True, facecolor="white")
    ax.grid(True, axis="y", alpha=0.5)

    plt.tight_layout()
    out_png = FIG_DIR / "fig01_lombardo_channelome_and_pkpd.png"
    fig.savefig(out_png, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Rendered {out_png}")


def render_fig02_channelome_phospho_and_species() -> None:
    df_hu = pd.read_csv(RES_DIR / "channelome_human_variants_idr_biophysics.csv")
    df_sp = pd.read_csv(RES_DIR / "channelome_cross_species_idr_grammar.csv")

    fig, axes = plt.subplots(1, 2, figsize=(16.0, 6.0), dpi=300)

    # --- Panel A: 41.4e Phospho & Acidosis Electrostatic Switches Across All 6 Human Channels ---
    ax = axes[0]
    pairs = [
        ("HCN4",  "Human_WT_pH74",        "Human_Acidosis_pH64",    "HCN4\n(SA Node)"),
        ("SCN2A", "Human_WT_pH74",        "Human_AIS_CK2_PKA_8pS",  "SCN2A\n(WT->8pS!)"),
        ("SCN8A", "Human_WT_pH74",        "Human_AIS_Phospho_4pS",  "SCN8A\n(WT->4pS)"),
        ("KCNH2", "Human_WT_pH74",        "Human_PKA_5pST",         "KCNH2/hERG\n(WT->5pST)"),
        ("SCN5A", "Human_Acidosis_pH64",  "Human_HF_CaMKII_8pST",   "SCN5A\n(pH6.4->8pST)"),
        ("CFTR",  "Human_Basal_0pS_pH74", "Human_PKA_8pS",          "CFTR R-Dom\n(0pS->8pS)"),
        ("CFTR",  "Human_Basal_0pS_pH74", "Human_PKA_10pS",         "CFTR R-Dom\n(0pS->10pS)"),
    ]
    x = np.arange(len(pairs))
    w = 0.36
    q1 = [float(df_hu[(df_hu["Gene"] == g) & (df_hu["Condition"] == c1)]["Q_net"].iloc[0]) for g, c1, _, _ in pairs]
    q2 = [float(df_hu[(df_hu["Gene"] == g) & (df_hu["Condition"] == c2)]["Q_net"].iloc[0]) for g, _, c2, _ in pairs]
    ax.bar(x - w/2, q1, width=w, color="#2563EB", alpha=0.88, label="Basal / Acidosis State")
    ax.bar(x + w/2, q2, width=w, color="#DC2626", alpha=0.88, label="Phosphorylated (CaMKII/PKA/CK2) / Acidosis Surge")
    ax.axhline(0, color="#0F172A", lw=1.0)

    ax.annotate("SIGN FLIP!\n+4.2 -> -11.4e", xy=(1 + w/2, -11.4), xytext=(1.35, -21.5),
                ha="center", fontsize=7.6, fontweight="bold", color="#991B1B",
                arrowprops=dict(arrowstyle="->", color="#991B1B", lw=1.2))
    ax.annotate("-21.0e HF\nSwing!", xy=(4 + w/2, -21.3), xytext=(3.8, -28.0),
                ha="center", fontsize=7.6, fontweight="bold", color="#991B1B",
                arrowprops=dict(arrowstyle="->", color="#991B1B", lw=1.2))
    ax.annotate("-19.5e PKA\nGate!", xy=(6 + w/2, -24.4), xytext=(5.6, -29.0),
                ha="center", fontsize=7.6, fontweight="bold", color="#1D4ED8",
                arrowprops=dict(arrowstyle="->", color="#1D4ED8", lw=1.2))

    ax.set_xticks(x)
    ax.set_xticklabels([p[3] for p in pairs], fontsize=8.0, fontweight="bold")
    ax.set_ylim(-32, 23)
    ax.set_ylabel("Net Channelome IDR Charge Q_net (e)", fontsize=9.2, fontweight="bold")
    ax.set_title("A. 41.4e Phospho-Gated Channelome Mirror (SCN5A/KCNH2/HCN4/SCN2A/8A/CFTR)\nEpilepsy SCN2A/8A Invert Sign on Phospho; Cardiac SCN5A/CFTR Plunge -21 to -24e", fontsize=9.4, fontweight="bold", pad=8)
    ax.legend(loc="upper right", fontsize=7.5, frameon=True, facecolor="white")
    ax.grid(True, axis="y", alpha=0.5)

    # --- Panel B: 7-Vertebrate Channelome Basal Charge & Mouse CFTR 0%-His / Dog HCN4 Divergence ---
    ax = axes[1]
    sp_order = ["Human", "Rhesus", "Dog", "Mouse", "Rat", "Chicken", "Zebrafish"]
    genes_sp = [
        ("HCN4",  "#DC2626", "HCN4 Pacemaker (Dog +21.6e!)"),
        ("SCN2A", "#EA580C", "SCN2A AIS (+2.1 to +4.2e)"),
        ("KCNH2", "#7C3AED", "KCNH2/hERG (Near-Zero Mamm.)"),
        ("CFTR",  "#0284C7", "CFTR R-Dom (Mouse 0% His!)"),
        ("SCN5A", "#0F766E", "SCN5A (Primate H558-H559 vs H-R)"),
    ]
    x2 = np.arange(len(sp_order))
    w2 = 0.16
    for gi, (g, col, lbl) in enumerate(genes_sp):
        sub = df_sp[df_sp["Gene"] == g].set_index("Species")
        vals = [float(sub.loc[s, "Q_net"]) if s in sub.index else 0.0 for s in sp_order]
        ax.bar(x2 + (gi - 2.0) * w2, vals, width=w2, color=col, alpha=0.88, label=lbl)
    ax.axhline(0, color="#0F172A", lw=1.0)
    ax.set_xticks(x2)
    ax.set_xticklabels(sp_order, fontsize=8.8, fontweight="bold")
    ax.set_ylim(-15, 29)
    ax.set_ylabel("Basal pH 7.4 IDR Net Charge Q_net (e)", fontsize=9.2, fontweight="bold")
    ax.set_title("B. 450-Myr Channelome Cross-Species IDR Conservation & Preclinical Gaps\nPrimate SCN5A di-His (H558-H559), Dog HCN4 (+21.6e), & Mouse CFTR (0% His)", fontsize=9.4, fontweight="bold", pad=8)
    ax.legend(loc="upper right", ncol=1, fontsize=7.2, frameon=True, facecolor="white", framealpha=0.93)
    ax.grid(True, axis="y", alpha=0.5)

    plt.tight_layout()
    out_png = FIG_DIR / "fig02_channelome_phospho_and_species.png"
    fig.savefig(out_png, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Rendered {out_png}")


def render_fig03_calvados2_slabs() -> None:
    sum_csv = RES_DIR / "calvados2_wave5_summary.csv"
    if not sum_csv.exists():
        return
    df = pd.read_csv(sum_csv)
    if df.empty:
        return

    fig, axes = plt.subplots(1, 3, figsize=(19.5, 6.0), dpi=300)

    # Panel A: Phospho-Gated Density Profiles (SCN5A, KCNH2, SCN2A, CFTR Exp 12)
    ax = axes[0]
    curves_a = [
        ("H1_SCN5A_Human_WT_pH74",      "SCN5A WT (pH 7.4)", "#2563EB", "-"),
        ("H1_SCN5A_HF_CaMKII_8pST",     "SCN5A HF CaMKII 8pST", "#DC2626", "--"),
        ("H2_KCNH2_Human_WT_pH74",      "KCNH2/hERG WT", "#7C3AED", "-"),
        ("H2_HCN4_Human_WT_pH74",       "HCN4 Pacemaker WT", "#EA580C", "-."),
        ("H3_CFTR_RDom_Human_0pS",      "CFTR R-Dom 0pS (Exp 12)", "#0F766E", "-"),
        ("H3_CFTR_RDom_Human_PKA_8pS",  "CFTR R-Dom PKA 8pS", "#10B981", ":"),
    ]
    for tag, lbl, col, ls in curves_a:
        pf = SLAB_DIR / f"{tag}_profiles.json"
        if pf.exists():
            p = json.loads(pf.read_text())
            ax.plot(np.array(p["z_nm"]) - 40.0, p["rho_mg_mL"], color=col, ls=ls, lw=2.0, label=lbl)
    ax.set_title("A. CALVADOS-2 Channelome Phase Profiles\nCardiac SCN5A/hERG/HCN4 & CFTR Exp 12", fontsize=9.6, fontweight="bold", pad=8)
    ax.set_xlabel("Distance from Slab Center z (nm)", fontsize=9.0, fontweight="bold")
    ax.set_ylabel("Protein Density rho(z) [mg/mL]", fontsize=9.0, fontweight="bold")
    ax.legend(loc="upper right", fontsize=7.0, frameon=True, facecolor="white")
    ax.grid(True, alpha=0.5)

    # Panel B: Explicit Spatial Donnan Potential psi(z) Across Channelome
    ax = axes[1]
    curves_b = [
        ("H2_HCN4_Acidosis_pH64",       "HCN4 Acidosis (+psi)", "#991B1B", "-"),
        ("H2_HCN4_Human_WT_pH74",       "HCN4 WT (+psi)", "#EA580C", "--"),
        ("H3_SCN2A_Human_WT_pH74",      "SCN2A AIS WT (+psi)", "#D97706", "-."),
        ("H3_SCN2A_AIS_CK2_PKA_8pS",    "SCN2A AIS 8pS (Flip!)", "#7C3AED", "-"),
        ("H1_SCN5A_HF_CaMKII_8pST",     "SCN5A HF 8pST (-psi)", "#2563EB", "-"),
        ("H3_CFTR_RDom_Human_PKA_8pS",  "CFTR PKA 8pS (-psi)", "#0F766E", "--"),
    ]
    for tag, lbl, col, ls in curves_b:
        pf = SLAB_DIR / f"{tag}_profiles.json"
        if pf.exists():
            p = json.loads(pf.read_text())
            ax.plot(np.array(p["z_nm"]) - 40.0, p["psi_mV"], color=col, ls=ls, lw=1.9, label=lbl)
    ax.axhline(0, color="#0F172A", lw=1.0)
    ax.set_title("B. Explicit Spatial Donnan Potential psi(z)\nCationic HCN4/SCN2A vs Phospho SCN5A/CFTR", fontsize=9.6, fontweight="bold", pad=8)
    ax.set_xlabel("Distance from Slab Center z (nm)", fontsize=9.0, fontweight="bold")
    ax.set_ylabel("Local Donnan Potential psi(z) [mV]", fontsize=9.0, fontweight="bold")
    ax.legend(loc="upper left", fontsize=6.9, frameon=True, facecolor="white", framealpha=0.93)
    ax.grid(True, alpha=0.5)

    # Panel C: Explicit Clean Labels for All 18 Channelome Slabs
    ax = axes[2]
    clean_labels = {
        "H1_SCN5A_Human_WT_pH74":     "SCN5A WT (pH 7.4)",
        "H1_SCN5A_Acidosis_pH64":     "SCN5A Acidosis (pH 6.4)",
        "H1_SCN5A_HF_CaMKII_8pST":    "SCN5A HF CaMKII 8pST",
        "H1_SCN5A_H558R_Global_pH74": "SCN5A H558R (23% Global)",
        "H1_SCN5A_A572D_FIN_pH74":    "SCN5A A572D (3.8% FIN)",
        "H1_SCN5A_Mouse_WT_pH74":     "Mouse Scn5a WT (H-R)",
        "H2_KCNH2_Human_WT_pH74":     "KCNH2/hERG WT",
        "H2_KCNH2_PKA_5pST":          "KCNH2/hERG PKA 5pST",
        "H2_KCNH2_K897T_Akt_pT897":   "KCNH2 K897T + pT897",
        "H2_KCNH2_R1047L_FIN_pH74":   "KCNH2 R1047L (7% FIN)",
        "H2_HCN4_Human_WT_pH74":      "HCN4 Pacemaker WT",
        "H2_HCN4_Acidosis_pH64":      "HCN4 Acidosis (pH 6.4)",
        "H3_SCN2A_Human_WT_pH74":     "SCN2A AIS WT",
        "H3_SCN2A_AIS_CK2_PKA_8pS":   "SCN2A AIS CK2/PKA 8pS",
        "H3_SCN8A_Human_WT_pH74":     "SCN8A AIS WT",
        "H3_CFTR_RDom_Human_0pS":     "CFTR R-Dom 0pS (Exp 12)",
        "H3_CFTR_RDom_Human_PKA_8pS": "CFTR R-Dom PKA 8pS",
        "H3_CFTR_RDom_Mouse_0pS":     "Mouse Cftr 0pS (0% His)",
    }
    order_tags = [t for t in clean_labels if t in set(df["job_tag"])]
    df_s = df.set_index("job_tag").loc[order_tags].reset_index()
    y = np.arange(len(df_s))
    cols = ["#DC2626" if "H1" in s else ("#7C3AED" if "H2" in s else "#0F766E") for s in df_s["suite"]]
    ax.barh(y, df_s["c_dense_mg_mL"], color=cols, alpha=0.88, height=0.68)
    for i, r in df_s.iterrows():
        ax.text(r["c_dense_mg_mL"] + 4.0, i, f"{r['psi_Donnan_core_mV']:+.1f} mV", va="center", fontsize=6.7, fontweight="bold", color="#1E293B")
    ax.set_yticks(y)
    ax.set_yticklabels([clean_labels[t] for t in df_s["job_tag"]], fontsize=7.4, fontweight="bold")
    ax.invert_yaxis()
    ax.set_xlim(0, max(260.0, float(df_s["c_dense_mg_mL"].max()) * 1.25))
    ax.set_xlabel("Dense Core Concentration c_dense (mg/mL) [label = psi_core]", fontsize=8.8, fontweight="bold")
    ax.set_title(f"C. CALVADOS-2 Channelome Stability ({len(df_s)} Slabs)\nRed=H1 SCN5A | Purple=H2 hERG/HCN4 | Teal=H3 AIS/CFTR", fontsize=9.4, fontweight="bold", pad=8)
    ax.grid(True, axis="x", alpha=0.5)

    plt.tight_layout()
    out_png = FIG_DIR / "fig03_calvados2_wave5_channelome_slabs.png"
    fig.savefig(out_png, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Rendered {out_png}")


def main() -> None:
    render_fig00_channelome_2d_grid()
    render_fig01_lombardo_and_channelome_pkpd()
    render_fig02_channelome_phospho_and_species()
    render_fig03_calvados2_slabs()


if __name__ == "__main__":
    main()
