#!/usr/bin/env python3
"""Wave 6 / Module 6E: Render Publication 300-DPI Figures (Figs 0-3) for
Chronic Airway, Mast-Cell & Autoimmune Condensates (`SRRM2`, `NPM1`, `LAT`,
`LCP2/SLP-76`, `NR3C1/GR`, `MAVS`).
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

ROOT = Path("/home/yorekms/.gemini/antigravity/scratch/llps-pragmatic-simulations/wave06_airway_autoimmune")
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


def render_fig00_wave6_2d_grid() -> None:
    df = pd.read_csv(RES_DIR / "airway_autoimmune_drug_partitioning_and_redesigns.csv").set_index("Drug")
    picks = [
        ("Montelukast",                "Montelukast (cLogP 8.95 | CNS Trap)"),
        ("Montelukast_M5_PolarPy",     "Mont M5-PolarPy (cLogP 6.55)"),
        ("Montelukast_M6_AirwayPolar", "Mont M6-Airway (cLogP 3.85 | 780x SI!)"),
        ("Cromolyn",                   "Cromolyn (Q=-2 | TPSA 174 | <1% F)"),
        ("Cromolyn_MOD3_Mono",         "Crom MOD3-Mono (Q=-1 | 136x Oral!)"),
        ("Roflumilast_MOD5_PyrCH2",    "Roflumilast MOD5 (Q=-1 | 3.3x Arg)"),
        ("Methotrexate",               "Methotrexate Glu1 (Q=-2 | Vd 0.43)"),
        ("MTX_MOD1_MonoMe",            "MTX M11-MonoMe (Q=-1 | Veber)"),
        ("MTX_Glu3",                   "MTX-Glu3 (Q=-4 | 31% SRRM2 Hub)"),
        ("Hydroxychloroquine",         "Hydroxychloroquine (Q=+2 | Vd 700!)"),
        ("HCQ_M7_3F_Morph",            "HCQ 3F-Morph (QED 0.86 | 154x Cut)"),
        ("HCQ_M5_3F_Quin",             "HCQ 3F-CF3 (pKa 4.9/6.1 | 5366x Cut!)"),
    ]
    smi_list = [str(df.loc[k, "SMILES"]) for k, _ in picks]
    lbl_list = [lbl for _, lbl in picks]
    out_png = FIG_DIR / "fig00_airway_autoimmune_redesigns_2d.png"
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


def render_fig01_lombardo_and_wave6_pkpd() -> None:
    df_lomb = pd.read_csv(RES_DIR / "lombardo_airway_autoimmune_cohort_audit.csv")
    m6b = json.loads((RES_DIR / "module6B_summary.json").read_text())
    df_m1 = pd.read_csv(RES_DIR / "mtx_polyglutamation_and_hcq_mirror_pkpd.csv")
    df_m2 = pd.read_csv(RES_DIR / "montelukast_cns_and_cromolyn_mastcell_pkpd.csv")

    fig, axes = plt.subplots(2, 2, figsize=(16.5, 11.2), dpi=300)

    # --- Panel A: Empirical Lombardo Airway & Autoimmune Cohort (n=54, 7,000x Span!) ---
    ax = axes[0, 0]
    cmap = {
        "Dication_Antimalarial_DMARD": "#991B1B",
        "Cation_Airway_H1": "#EA580C",
        "Neutral_ICS_JAKi_PDE4i": "#0284C7",
        "Anion_DMARD_LTRA_NSAID": "#0F766E",
    }
    mmap = {
        "Dication_Antimalarial_DMARD": "P",
        "Cation_Airway_H1": "o",
        "Neutral_ICS_JAKi_PDE4i": "s",
        "Anion_DMARD_LTRA_NSAID": "^",
    }
    lmap = {
        "Dication_Antimalarial_DMARD": "Dicationic DMARDs (Q=+2: HCQ 700, CQ 140)",
        "Cation_Airway_H1": "Cationic Airway/H1 (Q=+1; all Cat med 4.30)",
        "Neutral_ICS_JAKi_PDE4i": f"Neutral ICS/JAKi/PDE4i/H1 (med {m6b['neutral_median_VDss']:.2f})",
        "Anion_DMARD_LTRA_NSAID": f"Anionic DMARD/LTRA/NSAID (med {m6b['anion_median_VDss']:.2f})",
    }
    for cls in ["Dication_Antimalarial_DMARD", "Cation_Airway_H1", "Neutral_ICS_JAKi_PDE4i", "Anion_DMARD_LTRA_NSAID"]:
        grp = df_lomb[df_lomb["Airway_Immune_Class"] == cls]
        sz = 120 if cls == "Dication_Antimalarial_DMARD" else 70
        ax.scatter(grp["log10_Kp_Acid"], grp["log10_VDss"], c=cmap[cls], marker=mmap[cls], s=sz, alpha=0.90, edgecolors="white", lw=0.7, label=lmap[cls])

    # Iconic Azelastine -> Carebastine H1 Antihistamine Matched Charge Mirror arrow
    lidx = df_lomb.set_index("Drug_ID")
    az = lidx.loc["Azelastine"]
    cb = lidx.loc["Carebastine"]
    ax.annotate(
        "", xy=(cb["log10_Kp_Acid"], cb["log10_VDss"]), xytext=(az["log10_Kp_Acid"], az["log10_VDss"]),
        arrowprops=dict(arrowstyle="->", color="#B45309", lw=1.6, ls="--"),
    )
    ax.text(1.42, 0.28, "36.6x H1\nZwitterion\nDrop!", fontsize=7.1, fontweight="bold", color="#92400E", ha="center")

    callouts = [
        ("Hydroxychloroquine", (-95, -6),   "Hydroxychloroquine\n(Q=+2, 700 L/kg!!)"),
        ("Chloroquine",        (-82, -16),  "Chloroquine (140)"),
        ("Tiotropium",         (-74, 8),    "Tiotropium (32)"),
        ("Azelastine",         (10, 8),     "Azelastine (15)"),
        ("Budesonide",         (-72, 12),   "Budesonide (3.9)"),
        ("Roflumilast",        (-68, 12),   "Roflumilast (1.9)"),
        ("Carebastine",        (10, -14),   "Carebastine\n(Zwitterion 0.41)"),
        ("Methotrexate",       (-24, 24),   "Methotrexate\n(Q=-2, 0.43)"),
        ("Montelukast",        (8, -14),    "Montelukast\n(Albumin-masked 0.15!)"),
        ("Pemetrexed",         (-46, -22),  "Pemetrexed (0.15)"),
        ("Indomethacin",       (12, -16),   "Indomethacin (0.10)"),
    ]
    for name, (dx, dy), txt in callouts:
        if name in lidx.index:
            px, py = float(lidx.loc[name, "log10_Kp_Acid"]), float(lidx.loc[name, "log10_VDss"])
            ax.annotate(txt, xy=(px, py), xytext=(dx, dy), textcoords="offset points",
                        fontsize=6.9, fontweight="bold", color="#0F172A",
                        arrowprops=dict(arrowstyle="-", color="#64748B", lw=0.7))

    ax.set_title(
        f"A. Lombardo Airway & Autoimmune Human Vd,ss (n={m6b['lombardo_airway_autoimmune_n']}, 7,000x Span!)\n"
        f"log10(Kp_Acid) rho={m6b['spearman_log10_Kp_Acid_vs_VDss']['rho']:.3f} (p=1.8e-8) vs cLogP rho={m6b['spearman_cLogP_vs_VDss']['rho']:.3f} | Cat 22.6x > Anion",
        fontsize=9.4, fontweight="bold", pad=8,
    )
    ax.set_xlabel("Predicted Acidic-Condensate Partitioning log10(Kp_Acid)", fontsize=9.0, fontweight="bold")
    ax.set_ylabel("Empirical Human log10(Vd,ss [L/kg])", fontsize=9.0, fontweight="bold")
    ax.set_xlim(-1.25, 2.05)
    ax.set_ylim(-1.35, 3.15)
    ax.legend(loc="upper left", fontsize=6.9, frameon=True, facecolor="white", framealpha=0.94)
    ax.grid(True, alpha=0.5)

    # --- Panel B: Quadratic Diprotic Retinal RPE Lysosomal Trap Rescue (HCQ Ladder) ---
    ax = axes[0, 1]
    rpe = df_m1[df_m1["Regime"] == "Retinal_RPE_Lysosomal_4x_Toxic"].set_index("Drug")
    hcq_items = [
        ("Chloroquine",        "Chloroquine (pKa 10.2/8.4)"),
        ("Hydroxychloroquine", "Hydroxychloroquine (9.7/8.3)"),
        ("HCQ_M7_Morph",       "HCQ M7-Morph (6.5/8.1)"),
        ("HCQ_M5_CF3",         "HCQ M5-CF3 (4.9/8.1)"),
        ("HCQ_M7_3F_Morph",    "HCQ Dual 3F-Morph (6.5/6.1)"),
        ("HCQ_M5_3F_Quin",     "HCQ Dual 3F-CF3 (4.9/6.1)"),
        ("Tofacitinib",        "Tofacitinib (Neutral JAKi)"),
        ("Methotrexate",       "Methotrexate Glu1 (Q=-2)"),
    ]
    y = np.arange(len(hcq_items))
    vals_b = [float(np.log10(max(0.1, rpe.loc[k, "Kp_Lyso_Total"]))) for k, _ in hcq_items]
    t50s_b = [float(rpe.loc[k, "Depot_Washout_t50_days"]) for k, _ in hcq_items]
    cols_b = ["#991B1B" if v >= 5.0 else ("#EA580C" if v >= 3.5 else ("#10B981" if v >= 0.5 else "#0284C7")) for v in vals_b]
    ax.barh(y, vals_b, color=cols_b, alpha=0.88, height=0.65)
    for i, (v, t50, (k, _)) in enumerate(zip(vals_b, t50s_b, hcq_items)):
        kp_raw = float(rpe.loc[k, "Kp_Lyso_Total"])
        lbl_txt = f"0x (excluded)" if kp_raw < 0.2 else (f"{kp_raw/1e6:.2f}Mx (t50>{t50:.0f}d)" if kp_raw >= 5e5 else f"{kp_raw:,.0f}x (t50={t50:.1f}d)")
        ax.text(max(0.05, v) + 0.12, i, lbl_txt, va="center", fontsize=7.4, fontweight="bold", color="#0F172A")
    ax.set_yticks(y)
    ax.set_yticklabels([l for _, l in hcq_items], fontsize=7.8, fontweight="bold")
    ax.invert_yaxis()
    ax.set_xlim(-1.1, 8.2)
    ax.axvline(0, color="#0F172A", lw=0.9)
    ax.set_xlabel("Retinal RPE 4x Lysosomal Sequestration log10(Kp_Lyso_Total)", fontsize=9.0, fontweight="bold")
    ax.set_title("B. Dismantling HCQ's Quadratic Diprotic Retinal/Lysosomal Trap\nDual 3-F-Quinoline + M5-CF3 Cuts Kp_Lyso 4,177x (t50: >120d -> 0.6d!)", fontsize=9.4, fontweight="bold", pad=8)
    ax.grid(True, axis="x", alpha=0.5)

    # --- Panel C: Methotrexate & Pemetrexed Polyglutamation SRRM2 Nuclear Speckle Lock ---
    ax = axes[1, 0]
    bas = df_m1[df_m1["Regime"] == "Basal_Synoviocyte_pH74"].set_index("Drug")
    clk = df_m1[df_m1["Regime"] == "CLK_Phospho_SRRM2_Speckle"].set_index("Drug")
    pg_items = [
        ("MTX_MOD1_MonoMe", "MTX M11\n(Q=-1)"),
        ("Methotrexate",    "MTX-Glu1\n(Q=-2)"),
        ("MTX_Glu2",        "MTX-Glu2\n(Q=-3)"),
        ("MTX_Glu3",        "MTX-Glu3\n(Q=-4)"),
        ("MTX_Glu5",        "MTX-Glu5\n(Q=-6)"),
        ("Pemetrexed",      "PMX-Glu1\n(Q=-2)"),
        ("PMX_Glu3",        "PMX-Glu3\n(Q=-4)"),
        ("PMX_Glu5",        "PMX-Glu5\n(Q=-6)"),
        ("Hydroxychloroquine", "HCQ\n(Q=+2)"),
    ]
    x = np.arange(len(pg_items))
    w = 0.37
    f_bas = [float(bas.loc[k, "Frac_SRRM2_Speckle_pct"]) for k, _ in pg_items]
    f_clk = [float(clk.loc[k, "Frac_SRRM2_Speckle_pct"]) for k, _ in pg_items]
    ax.bar(x - w/2, f_bas, width=w, color="#0F766E", alpha=0.90, label="Basal SRRM2 Nuclear Speckle (+36.8 mV)")
    ax.bar(x + w/2, f_clk, width=w, color="#7C3AED", alpha=0.85, label="CLK/SRPK 11pST Phospho-SRRM2 (+32.0 mV)")
    for i, (vb, vc) in enumerate(zip(f_bas, f_clk)):
        if vb >= 4.0:
            ax.text(i - w/2, vb + 1.2, f"{vb:.0f}%", ha="center", va="bottom", fontsize=7.0, fontweight="bold", color="#0F766E")
        if vc >= 4.0:
            ax.text(i + w/2, vc + 1.2, f"{vc:.0f}%", ha="center", va="bottom", fontsize=6.7, fontweight="bold", color="#5B21B6")
    ax.set_xticks(x)
    ax.set_xticklabels([l for _, l in pg_items], fontsize=7.6, fontweight="bold")
    ax.set_ylim(0, 78)
    ax.set_ylabel("Intracellular Drug Locked in SRRM2 Speckles (%)", fontsize=9.0, fontweight="bold")
    ax.set_title("C. Why Weekly Methotrexate Works for 4-8 Weeks (0% Lysosomal Loss!)\nFPGS Polyglutamation Locks 62-65% in +115e SRRM2 Speckles (CLK-Gated Release)", fontsize=9.4, fontweight="bold", pad=8)
    ax.legend(loc="upper left", fontsize=7.4, frameon=True, facecolor="white")
    ax.grid(True, axis="y", alpha=0.5)

    # --- Panel D: Montelukast CNS Trap Rescue (780x SI) & Cromolyn 136x Oral Mast-Cell Rescue ---
    ax = axes[1, 1]
    m2a = df_m2[df_m2["Model"] == "Montelukast_Airway_vs_CNS_Trap"].set_index("Drug")
    m2b = df_m2[df_m2["Model"] == "Cromolyn_MastCell_Paradox"].set_index("Drug")
    air_items = [
        ("Montelukast",                "Montelukast (cLogP 8.95)", "CNS_SI"),
        ("Montelukast_MOD1_Dechlor",   "Mont MOD1-Dechlor (8.29)", "CNS_SI"),
        ("Montelukast_M5_PolarPy",     "Mont M5-PolarPy (6.55)",   "CNS_SI"),
        ("Montelukast_M6_AirwayPolar", "Mont M6-Airway (3.85!)",   "CNS_SI"),
        ("Zafirlukast",                "Zafirlukast (5.70 Ctrl)",  "CNS_SI"),
        ("Pranlukast",                 "Pranlukast (4.63 Ctrl)",   "CNS_SI"),
        ("Cromolyn",                   "Cromolyn (Q=-2, TPSA 174)","MAST_DELIV"),
        ("Cromolyn_MOD4_MonoEt",       "Crom MOD4-MonoEt (Q=-1)",  "MAST_DELIV"),
        ("Cromolyn_MOD3_Mono",         "Crom MOD3-Mono (TPSA 116!)","MAST_DELIV"),
        ("Cetirizine",                 "Cetirizine (Zwitterion)",  "MAST_DELIV"),
    ]
    yd = np.arange(len(air_items))
    vals_d = []
    cols_d = []
    txts_d = []
    for k, _, kind in air_items:
        if kind == "CNS_SI":
            v = float(m2a.loc[k, "Airway_to_CNS_Safety_Index"])
            cns = float(m2a.loc[k, "Effective_CNS_Trap_Index"])
            vals_d.append(np.log10(max(0.05, v)))
            cols_d.append("#DC2626" if v < 0.5 else ("#F59E0B" if v < 5.0 else "#10B981"))
            txts_d.append(f"SI={v:.1f}x (CNS trap={cns:.2f})")
        else:
            v = float(m2b.loc[k, "Airway_to_CNS_Safety_Index"])
            perm = float(m2b.loc[k, "Local_Mucosal_Bioavail_Score"])
            vals_d.append(np.log10(max(0.05, v)))
            cols_d.append("#64748B" if v < 0.3 else "#0284C7")
            txts_d.append(f"Oral={v:.2f} (Perm={100*perm:.1f}%)")
    ax.barh(yd, vals_d, color=cols_d, alpha=0.88, height=0.66)
    ax.axhline(5.5, color="#475569", lw=1.1, ls="--")
    ax.axvline(0, color="#0F172A", lw=0.9)
    for i, (v, txt) in enumerate(zip(vals_d, txts_d)):
        xpos = max(0.05, v) + 0.08 if v >= 0 else 0.08
        ax.text(xpos, i, txt, va="center", fontsize=7.0, fontweight="bold", color="#0F172A")
    ax.set_yticks(yd)
    ax.set_yticklabels([l for _, l, _ in air_items], fontsize=7.6, fontweight="bold")
    ax.invert_yaxis()
    ax.set_xlim(-1.35, 3.65)
    ax.set_xlabel("log10(Airway/CNS Safety Index [top])  |  log10(Oral Mast-Cell Delivery [bottom])", fontsize=8.4, fontweight="bold")
    ax.set_title("D. Montelukast CNS Trap Rescue (780x SI!) & Cromolyn 136x Oral Rescue\nM6-AirwayPolar Abolishes CNS Trap (74.6->0.03); CROM_MOD3 Unlocks Mucosal Entry", fontsize=9.3, fontweight="bold", pad=8)
    ax.grid(True, axis="x", alpha=0.5)

    plt.tight_layout()
    out_png = FIG_DIR / "fig01_lombardo_airway_autoimmune_and_pkpd.png"
    fig.savefig(out_png, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Rendered {out_png}")


def render_fig02_idr_mirror_and_species() -> None:
    df_hu = pd.read_csv(RES_DIR / "airway_autoimmune_human_idr_biophysics.csv")
    df_sp = pd.read_csv(RES_DIR / "airway_autoimmune_cross_species_idr_grammar.csv")

    fig, axes = plt.subplots(1, 2, figsize=(16.8, 6.2), dpi=300)

    # --- Panel A: 150e Airway & Autoimmune Electrostatic Mirror (Symlog Y so +115e & -35e both shine!) ---
    ax = axes[0]
    pairs = [
        ("SRRM2", "Human_WT_pH74", "Human_CLK_SRPK_11pST", "SRRM2\n(WT->11pST)"),
        ("MAVS",  "Human_WT_pH74", "Human_Viral_TBK1_8pS", "MAVS\n(WT->TBK1 8pS)"),
        ("LCP2",  "Human_WT_pH74", "Human_Phospho_3pS",    "LCP2/SLP-76\n(WT->3pS)"),
        ("NR3C1", "Human_WT_pH74", "Human_SteroidRes_8pS", "NR3C1/GR\n(WT->8pS!)"),
        ("NPM1",  "Human_WT_pH74", "Human_CK2_CDK_7pST",   "NPM1\n(WT->7pST)"),
        ("LAT",   "Human_WT_pH74", "Human_FcERI_TCR_6pY",  "LAT\n(WT->6pY!)"),
    ]
    x = np.arange(len(pairs))
    w = 0.36
    q1 = [float(df_hu[(df_hu["Gene"] == g) & (df_hu["Condition"] == c1)]["Q_net"].iloc[0]) for g, c1, _, _ in pairs]
    q2 = [float(df_hu[(df_hu["Gene"] == g) & (df_hu["Condition"] == c2)]["Q_net"].iloc[0]) for g, _, c2, _ in pairs]
    ax.bar(x - w/2, q1, width=w, color="#0284C7", alpha=0.88, label="Basal Human WT (pH 7.4)")
    ax.bar(x + w/2, q2, width=w, color="#DC2626", alpha=0.88, label="Activated / Disease Phospho-State")
    ax.axhline(0, color="#0F172A", lw=1.0)
    ax.set_yscale("symlog", linthresh=25.0)
    ax.set_ylim(-95, 220)

    for i, (v1, v2) in enumerate(zip(q1, q2)):
        if v1 >= 0:
            ax.text(i - w/2, v1 + 8.0, f"{v1:+.1f}e", ha="center", va="bottom", fontsize=7.2, fontweight="bold", color="#0369A1")
        else:
            ax.text(i - w/2, v1 - 2.2, f"{v1:+.1f}e", ha="center", va="top", fontsize=7.2, fontweight="bold", color="#0369A1")
        if v2 >= 0:
            ax.text(i + w/2, v2 + 6.0, f"{v2:+.1f}e", ha="center", va="bottom", fontsize=7.2, fontweight="bold", color="#991B1B")
        else:
            ax.text(i + w/2, v2 - 2.8, f"{v2:+.1f}e", ha="center", va="top", fontsize=7.2, fontweight="bold", color="#991B1B")

    ax.annotate("MTX-Glu5 (-6)\nSpeckle Magnet!\n(+36.8 mV)", xy=(0 - w/2, 114.7), xytext=(1.55, 88),
                ha="center", fontsize=7.6, fontweight="bold", color="#0F766E",
                arrowprops=dict(arrowstyle="->", color="#0F766E", lw=1.3))
    ax.annotate("Steroid-Resistant\nAsthma (-15.6e!)", xy=(3 + w/2, -45.0), xytext=(3.0, -78),
                ha="center", fontsize=7.3, fontweight="bold", color="#991B1B",
                arrowprops=dict(arrowstyle="->", color="#991B1B", lw=1.0))
    ax.annotate("FcεRI/TCR Activation\n(-35.3e Switch!)", xy=(5 + w/2, -49.0), xytext=(4.85, -78),
                ha="center", fontsize=7.3, fontweight="bold", color="#991B1B",
                arrowprops=dict(arrowstyle="->", color="#991B1B", lw=1.0))

    ax.set_xticks(x)
    ax.set_xticklabels([p[3] for p in pairs], fontsize=8.1, fontweight="bold")
    ax.set_ylabel("Net IDR Charge Q_net (e) [Symlog Scale]", fontsize=9.2, fontweight="bold")
    ax.set_title("A. 150e Airway & Autoimmune Electrostatic Mirror (+114.7e to -35.3e)\nCationic SRRM2 Speckle Hub vs Polyanionic NPM1/LAT/NR3C1/MAVS", fontsize=9.5, fontweight="bold", pad=8)
    ax.legend(loc="upper right", fontsize=7.6, frameon=True, facecolor="white")
    ax.grid(True, axis="y", alpha=0.5)

    # --- Panel B: Cross-Species Preclinical Traps (Mouse/Rat MAVS Opposite Polarity & LAT Hyper-Anionic!) ---
    ax = axes[1]
    sp_order = ["Human", "Rhesus", "Dog", "Mouse", "Rat", "Chicken", "Zebrafish"]
    genes_sp = [
        ("MAVS",  "#DC2626", "MAVS (Human -10e vs Mouse +1.2e FLIP!)"),
        ("LAT",   "#EA580C", "LAT (Mouse -31e / Dog -38e; 5.5x His Loss)"),
        ("NR3C1", "#0284C7", "NR3C1/GR (-12 to -19e Conserved)"),
        ("NPM1",  "#7C3AED", "NPM1 (-15 to -17e, 0% His Conserved)"),
        ("LCP2",  "#0F766E", "LCP2/SLP-76 (-7 to -13e Conserved)"),
    ]
    x2 = np.arange(len(sp_order))
    w2 = 0.16
    for gi, (g, col, lbl) in enumerate(genes_sp):
        sub = df_sp[df_sp["Gene"] == g].set_index("Species")
        vals = [float(sub.loc[s, "Q_net"]) if s in sub.index else 0.0 for s in sp_order]
        ax.bar(x2 + (gi - 2.0) * w2, vals, width=w2, color=col, alpha=0.88, label=lbl)
    ax.axhline(0, color="#0F172A", lw=1.0)
    ax.annotate("RODENT MAVS\nPOLARITY FLIP!\n(+1.2e / +0.2e)", xy=(3 - 2*w2, 1.4), xytext=(4.75, 11.5),
                ha="center", fontsize=7.6, fontweight="bold", color="#991B1B",
                arrowprops=dict(arrowstyle="->", color="#991B1B", lw=1.3))
    ax.annotate("Dog (-37.9e) & Mouse (-31.3e)\nLAT Hyper-Acidic (5.5x His Loss!)", xy=(2 - w2, -37.9), xytext=(4.35, -39.5),
                ha="center", fontsize=7.4, fontweight="bold", color="#C2410C",
                arrowprops=dict(arrowstyle="->", color="#C2410C", lw=1.2))
    ax.set_xticks(x2)
    ax.set_xticklabels(sp_order, fontsize=8.8, fontweight="bold")
    ax.set_ylim(-44, 21)
    ax.set_ylabel("Basal pH 7.4 IDR Net Charge Q_net (e)", fontsize=9.2, fontweight="bold")
    ax.set_title("B. 450-Myr Airway & Autoimmune Preclinical Translation Traps\nMouse/Rat Mavs Invert Charge Polarity (+11.2e); Rodent Lat Loses 5.5x His", fontsize=9.4, fontweight="bold", pad=8)
    ax.legend(loc="upper left", ncol=1, fontsize=6.9, frameon=True, facecolor="white", framealpha=0.94)
    ax.grid(True, axis="y", alpha=0.5)

    plt.tight_layout()
    out_png = FIG_DIR / "fig02_airway_autoimmune_idr_and_species.png"
    fig.savefig(out_png, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Rendered {out_png}")


def render_fig03_calvados2_slabs() -> None:
    sum_csv = RES_DIR / "calvados2_wave6_summary.csv"
    if not sum_csv.exists():
        return
    df = pd.read_csv(sum_csv)
    if df.empty:
        return

    fig, axes = plt.subplots(1, 3, figsize=(19.8, 6.2), dpi=300)

    # Panel A: Coacervation & Condensate Density Profiles
    ax = axes[0]
    curves_a = [
        ("A1_SRRM2_NPM1_Human_WT_pH74",  "SRRM2+NPM1 WT Coacervate", "#0F766E", "-"),
        ("A1_SRRM2_CLK11pST_NPM1_pH74",  "SRRM2(11pST)+NPM1",        "#10B981", "--"),
        ("A1_NPM1_Human_WT_Solo",        "NPM1 Solo WT",             "#7C3AED", "-."),
        ("A2_LAT_LCP2_Human_WT_pH74",    "LAT+LCP2 Immune Synapse",  "#EA580C", "-"),
        ("A3_NR3C1_GR_Human_WT_pH74",    "NR3C1/GR AF-1 WT",         "#2563EB", "-"),
        ("A3_NR3C1_GR_SteroidRes_8pS",   "NR3C1/GR Steroid-Res 8pS", "#DC2626", ":"),
    ]
    for tag, lbl, col, ls in curves_a:
        pf = SLAB_DIR / f"{tag}_profiles.json"
        if pf.exists():
            p = json.loads(pf.read_text())
            ax.plot(np.array(p["z_nm"]) - 40.0, p["rho_mg_mL"], color=col, ls=ls, lw=2.0, label=lbl)
    ax.set_title("A. CALVADOS-2 Airway & Autoimmune Phase Profiles\nSRRM2+NPM1 Coacervate, LAT+LCP2, & NR3C1/GR", fontsize=9.5, fontweight="bold", pad=8)
    ax.set_xlabel("Distance from Slab Center z (nm)", fontsize=9.0, fontweight="bold")
    ax.set_ylabel("Protein Density rho(z) [mg/mL]", fontsize=9.0, fontweight="bold")
    ax.legend(loc="upper right", fontsize=6.9, frameon=True, facecolor="white")
    ax.grid(True, alpha=0.5)

    # Panel B: Explicit Spatial Donnan Potential psi(z) (SRRM2+NPM1 Cationic vs LAT/NPM1/GR Anionic & Mouse MAVS Flip!)
    ax = axes[1]
    curves_b = [
        ("A1_SRRM2_NPM1_Human_WT_pH74",  "SRRM2+NPM1 WT (+psi!)",     "#0F766E", "-"),
        ("A1_SRRM2_CLK11pST_NPM1_pH74",  "SRRM2(11pST)+NPM1",         "#10B981", "--"),
        ("A3_MAVS_Mouse_WT_pH74",        "Mouse Mavs WT (+psi FLIP!)", "#EA580C", "-."),
        ("A3_MAVS_Human_WT_pH74",        "Human MAVS WT (-psi)",      "#2563EB", "-"),
        ("A2_LAT_FcERI_TCR_6pY_Solo",    "LAT FcεRI/TCR 6pY (-psi)",  "#DC2626", "-"),
        ("A1_NPM1_CK2_CDK_7pST_Solo",    "NPM1 CK2/CDK 7pST (-psi)",  "#7C3AED", "--"),
    ]
    for tag, lbl, col, ls in curves_b:
        pf = SLAB_DIR / f"{tag}_profiles.json"
        if pf.exists():
            p = json.loads(pf.read_text())
            ax.plot(np.array(p["z_nm"]) - 40.0, p["psi_mV"], color=col, ls=ls, lw=1.9, label=lbl)
    ax.axhline(0, color="#0F172A", lw=1.0)
    ax.set_title("B. Explicit Spatial Donnan Potential psi(z)\nCationic SRRM2 Speckle vs Anionic LAT/NPM1 & Mouse Mavs Flip", fontsize=9.5, fontweight="bold", pad=8)
    ax.set_xlabel("Distance from Slab Center z (nm)", fontsize=9.0, fontweight="bold")
    ax.set_ylabel("Local Donnan Potential psi(z) [mV]", fontsize=9.0, fontweight="bold")
    ax.legend(loc="upper left", fontsize=6.9, frameon=True, facecolor="white", framealpha=0.94)
    ax.grid(True, alpha=0.5)

    # Panel C: Explicit Clean Labels for All 18 Wave 6 Slabs
    ax = axes[2]
    clean_labels = {
        "A1_SRRM2_NPM1_Human_WT_pH74":  "SRRM2+NPM1 WT (pH 7.4)",
        "A1_SRRM2_NPM1_Acidosis_pH64":  "SRRM2+NPM1 Acidosis (6.4)",
        "A1_SRRM2_CLK11pST_NPM1_pH74":  "SRRM2(11pST)+NPM1",
        "A1_SRRM2_R682C_SAS_NPM1":      "SRRM2 R682C (1.5% SAS)+NPM1",
        "A1_NPM1_Human_WT_Solo":        "NPM1 Solo WT (Paper 2)",
        "A1_NPM1_CK2_CDK_7pST_Solo":    "NPM1 Solo CK2/CDK 7pST",
        "A2_LAT_Human_WT_Solo":         "LAT Solo WT (Mast/TCR)",
        "A2_LAT_FcERI_TCR_6pY_Solo":    "LAT Solo FcεRI/TCR 6pY",
        "A2_LAT_LCP2_Human_WT_pH74":    "LAT+LCP2 WT Synapse",
        "A2_LAT_6pY_LCP2_Activated":    "LAT(6pY)+LCP2 Activated",
        "A2_LAT_LCP2_S410C_NFE":        "LAT+LCP2 S410C (1.9% NFE)",
        "A2_LAT_LCP2_Mouse_WT":         "Mouse Lat+Lcp2 WT",
        "A3_NR3C1_GR_Human_WT_pH74":    "NR3C1/GR AF-1 WT",
        "A3_NR3C1_GR_SteroidRes_8pS":   "NR3C1/GR Steroid-Res 8pS",
        "A3_NR3C1_GR_N363S_NFE":        "NR3C1/GR N363S (3.3% NFE)",
        "A3_MAVS_Human_WT_pH74":        "MAVS Human WT",
        "A3_MAVS_S409F_AFR_pH74":       "MAVS S409F (37.5% AFR!)",
        "A3_MAVS_Mouse_WT_pH74":        "Mouse Mavs WT (+1.2e Flip!)",
    }
    order_tags = [t for t in clean_labels if t in set(df["job_tag"])]
    df_s = df.set_index("job_tag").loc[order_tags].reset_index()
    y = np.arange(len(df_s))
    cols = ["#0F766E" if "A1" in s else ("#EA580C" if "A2" in s else "#2563EB") for s in df_s["suite"]]
    ax.barh(y, df_s["c_dense_mg_mL"], color=cols, alpha=0.88, height=0.68)
    for i, r in df_s.iterrows():
        ax.text(r["c_dense_mg_mL"] + 4.0, i, f"{r['psi_Donnan_core_mV']:+.1f} mV", va="center", fontsize=6.7, fontweight="bold", color="#1E293B")
    ax.set_yticks(y)
    ax.set_yticklabels([clean_labels[t] for t in df_s["job_tag"]], fontsize=7.3, fontweight="bold")
    ax.invert_yaxis()
    ax.set_xlim(0, max(260.0, float(df_s["c_dense_mg_mL"].max()) * 1.28))
    ax.set_xlabel("Dense Core Concentration c_dense (mg/mL) [label = psi_core]", fontsize=8.8, fontweight="bold")
    ax.set_title(f"C. CALVADOS-2 Airway/Autoimmune Slabs ({len(df_s)} Slabs)\nTeal=A1 SRRM2/NPM1 | Orange=A2 LAT/LCP2 | Blue=A3 GR/MAVS", fontsize=9.3, fontweight="bold", pad=8)
    ax.grid(True, axis="x", alpha=0.5)

    plt.tight_layout()
    out_png = FIG_DIR / "fig03_calvados2_wave6_airway_slabs.png"
    fig.savefig(out_png, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Rendered {out_png}")


def main() -> None:
    render_fig00_wave6_2d_grid()
    render_fig01_lombardo_and_wave6_pkpd()
    render_fig02_idr_mirror_and_species()
    render_fig03_calvados2_slabs()


if __name__ == "__main__":
    main()
