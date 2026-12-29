#!/usr/bin/env python3
"""Generate 6 publication-grade 350-DPI multi-panel figures (PNG + PDF) for Sim_P17 (CPU-only)."""
import os
os.environ["CUDA_VISIBLE_DEVICES"] = ""

import json
import math
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.patches import Patch
from matplotlib.lines import Line2D

OUT_ROOT = Path(r"Z:\Matt\Sim_P17_LARP1_MATOs_Analysis_Results")
TABLES_DIR = OUT_ROOT / "tables"
FIGS_DIR = OUT_ROOT / "figures"
FIGS_DIR.mkdir(parents=True, exist_ok=True)

# Publication styling (Nature / Cell inspired)
plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.0,
    "axes.titlesize": 10.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.5,
    "axes.labelweight": "bold",
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "legend.fontsize": 8.0,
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

# Colorblind-safe Okabe-Ito / NPG palette
C_NAVY   = "#1B365D"
C_BLUE   = "#0072B2"
C_TEAL   = "#009E73"
C_ORANGE = "#E69F00"
C_VERM   = "#D55E00"
C_PURPLE = "#CC79A7"
C_SKY    = "#56B4E9"
C_RED    = "#C0392B"
C_GRAY   = "#6C757D"
C_DARK   = "#2C3E50"

# Load pre-computed tables & caches
df_p17a = pd.read_csv(TABLES_DIR / "Table1_P17A_CG_Master_All20.csv")
df_conv = pd.read_csv(TABLES_DIR / "Table2_P17A_Bidirectional_Convergence_Audit.csv")
df_omm  = pd.read_csv(TABLES_DIR / "Table3_P17A_2DOMM_Wetting_Reintegration.csv")
df_drug = pd.read_csv(TABLES_DIR / "Table4_P17A_Drug_Partitioning_DeltaG.csv")
df_5v4r = pd.read_csv(TABLES_DIR / "Table5_P17B_5V4R_LARP1_DM15_MD_Audit.csv")
df_4bej = pd.read_csv(TABLES_DIR / "Table6_P17B_4BEJ_DRP1_PBC_Corrected_MD.csv")
df_stat = pd.read_csv(TABLES_DIR / "Table7_Statistical_Hypothesis_Audit.csv")

p17a_cache = json.loads((TABLES_DIR / "p17a_profiles_cache.json").read_text(encoding="utf-8"))
p17b_cache = json.loads((TABLES_DIR / "p17b_traj_cache.json").read_text(encoding="utf-8"))

def save_fig(fig, stem: str):
    fig.savefig(FIGS_DIR / f"{stem}.png", dpi=350, bbox_inches="tight", facecolor="white")
    fig.savefig(FIGS_DIR / f"{stem}.pdf", bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"  Saved {stem}.png (350 DPI) + .pdf")

def panel_label(ax, lbl: str, x: float = -0.13, y: float = 1.07):
    ax.text(x, y, lbl, transform=ax.transAxes, fontsize=12, fontweight="bold", va="top", ha="left", color="#111111")

# ==============================================================================
# FIGURE 1: Suite P17A MATO Switch & Bidirectional Convergence
# ==============================================================================
def make_fig1():
    fig = plt.figure(figsize=(13.5, 10.2))
    gs = gridspec.GridSpec(2, 2, hspace=0.34, wspace=0.28)

    # Panel A: Equilibrated z-density profiles (Slab runs for clean centered comparison)
    axA = fig.add_subplot(gs[0, 0])
    panel_label(axA, "A")
    conds_A = [
        ("P17A_03_LARP1_5TOPmRNA_MATO_slab", "LARP1_NIDR", "WT MATO (+5'TOP mRNA, 150 mM)", C_BLUE, "-", 2.2),
        ("P17A_01_LARP1_NIDR_Apo_slab", "LARP1_NIDR", "LARP1 N-IDR Apo (no RNA)", C_GRAY, "--", 1.8),
        ("P17A_05_LARP1_mTOR_6pS_5TOPmRNA_slab", "LARP1_mTOR_6pS", "mTORC1 6pS (+mRNA, Q=-6.0)", C_VERM, "-", 1.9),
        ("P17A_07_KillSwitch_LARP1_RG2Q_mRNA_slab", "LARP1_RG2Q", "RG->Q Kill-Switch (+mRNA, Q=-7.3)", C_ORANGE, "-.", 1.9),
        ("P17A_18_LARP1_MATO_HighSalt300mM_disp", "LARP1_NIDR", "High-Salt 300 mM (disp, ld=0.55 nm)", C_PURPLE, ":", 2.0),
    ]
    for jid, sp, lbl, col, ls, lw in conds_A:
        d = p17a_cache[jid]
        zc = np.asarray(d["zc_nm"]) - 0.5 * d["lz_nm"]
        mp = np.asarray(d["species_mean"][sp])
        sem = np.asarray(d["species_sem"][sp])
        axA.plot(zc, mp, label=lbl, color=col, linestyle=ls, linewidth=lw)
        axA.fill_between(zc, mp - sem, mp + sem, color=col, alpha=0.14)
    # Also overlay 5'TOP mRNA in WT MATO scaled note
    d_m = p17a_cache["P17A_03_LARP1_5TOPmRNA_MATO_slab"]
    zc_m = np.asarray(d_m["zc_nm"]) - 0.5 * d_m["lz_nm"]
    mrna_p = np.asarray(d_m["species_mean"]["5TOP_mRNA"])
    axA.plot(zc_m, mrna_p, label="5'TOP mRNA in WT MATO (r=+0.92)", color=C_TEAL, linestyle="-", linewidth=1.6)
    axA.axvspan(-6.08, 6.08, color="#E8F4F8", alpha=0.45, zorder=0, label="Dense core window (42-58%)")
    axA.set_xlabel("Distance from Slab Center, z - Lz/2 (nm)")
    axA.set_ylabel("Equilibrated Concentration (mg/mL)")
    axA.set_title("Equilibrated Density Profiles: RNA Switch & Dissolution")
    axA.set_xlim(-38, 38)
    axA.set_ylim(0, 62)
    axA.legend(loc="upper right", fontsize=7.2, ncol=1)

    # Panel B: Bidirectional Convergence Parity Plot (Slab vs Dispersed)
    axB = fig.add_subplot(gs[0, 1])
    panel_label(axB, "B")
    xx = np.linspace(0.5, 4.0, 100)
    axB.plot(xx, xx, "k--", lw=1.0, alpha=0.7, label="Identity (Slab = Dispersed)")
    axB.fill_between(xx, xx * 0.85, xx * 1.15, color=C_TEAL, alpha=0.12, label="±15% Convergence Band")

    # Plot bulk pairs (1-4, 9) and OMM corona pairs (5-8)
    pair_styles = {
        "1_LARP1_NIDR_Apo_150mM": ("Apo (150 mM)", C_GRAY, "o", (-10, 22)),
        "2_LARP1_5TOPmRNA_MATO_150mM": ("WT MATO (150 mM)", C_BLUE, "o", (-68, 12)),
        "3_LARP1_mTOR_6pS_mRNA_150mM": ("mTOR 6pS", C_VERM, "o", (16, -24)),
        "4_KillSwitch_RG2Q_mRNA_150mM": ("RG->Q", C_ORANGE, "o", (14, 14)),
        "9_LARP1_MATO_HighSalt_300mM": ("300 mM Salt\n(Hysteresis)", C_PURPLE, "D", (-28, -34)),
        "5_2DOMM_AKAP1_MATO": ("OMM AKAP1", C_SKY, "s", (-48, 18)),
        "6_2DOMM_AKAP1_MATO_DRP1_pS637": ("OMM AKAP1+DRP1", C_TEAL, "s", (16, -22)),
        "7_2DOMM_MFF_WT_DRP1_WT_MATO": ("OMM MFF_WT", C_DARK, "s", (14, -18)),
        "8_2DOMM_MFF_AMPK_DRP1_pS616_MATO": ("OMM MFF_AMPK", C_RED, "s", (-62, 24)),
    }
    for _, row in df_conv.iterrows():
        pn = row["pair_name"]
        lbl, col, mk, ofs = pair_styles[pn]
        axB.errorbar(row["slab_val"], row["disp_val"], xerr=row["slab_SEM"], yerr=row["disp_SEM"],
                     fmt=mk, color=col, ecolor=col, elinewidth=1.1, capsize=2.5, markersize=7.2,
                     markeredgecolor="white", markeredgewidth=0.6, zorder=4)
        axB.annotate(lbl, (row["slab_val"], row["disp_val"]), xytext=ofs, textcoords="offset points",
                     fontsize=7.3, fontweight="bold", color=col,
                     arrowprops=dict(arrowstyle="-", color=col, lw=0.6, alpha=0.6))
    axB.set_xlabel("Slab-Initialized Partition / Corona Enrichment")
    axB.set_ylabel("Dispersed-Initialized Partition / Corona Enrichment")
    axB.set_title("Bidirectional Convergence Audit (9 Matched Pairs)")
    axB.set_xlim(0.55, 3.85)
    axB.set_ylim(0.55, 4.35)
    leg_elems = [
        Line2D([0], [0], color="k", ls="--", lw=1.0, label="Identity (Slab = Disp)"),
        Patch(facecolor=C_TEAL, alpha=0.2, label="±15% Converged Band"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor=C_BLUE, ms=7, label="Bulk Kp (150 mM)"),
        Line2D([0], [0], marker="D", color="w", markerfacecolor=C_PURPLE, ms=7, label="300 mM High-Salt (Dissolving)"),
        Line2D([0], [0], marker="s", color="w", markerfacecolor=C_TEAL, ms=7, label="2D-OMM Corona E (5-20 nm)"),
    ]
    axB.legend(handles=leg_elems, loc="upper left", fontsize=7.3)

    # Panel C: Bulk Switch Bar Chart (Kp and c_dil_raw side-by-side)
    axC = fig.add_subplot(gs[1, 0])
    panel_label(axC, "C")
    groups = [
        ("Apo\n(No RNA)", ["P17A_01_LARP1_NIDR_Apo_slab", "P17A_02_LARP1_NIDR_Apo_disp"], C_GRAY),
        ("WT MATO\n(+5'TOP mRNA)", ["P17A_03_LARP1_5TOPmRNA_MATO_slab", "P17A_04_LARP1_5TOPmRNA_MATO_disp"], C_BLUE),
        ("mTORC1\n6pS", ["P17A_05_LARP1_mTOR_6pS_5TOPmRNA_slab", "P17A_06_LARP1_mTOR_6pS_5TOPmRNA_disp"], C_VERM),
        ("RG->Q\nKill-Switch", ["P17A_07_KillSwitch_LARP1_RG2Q_mRNA_slab", "P17A_08_KillSwitch_LARP1_RG2Q_mRNA_disp"], C_ORANGE),
        ("300 mM\nHigh-Salt", ["P17A_17_LARP1_MATO_HighSalt300mM_slab", "P17A_18_LARP1_MATO_HighSalt300mM_disp"], C_PURPLE),
    ]
    m_idx = df_p17a.set_index("job_id")
    x = np.arange(len(groups))
    w = 0.36
    kp_means, cdil_means = [], []
    kp_pts, cdil_pts = [], []
    for _, jids, _ in groups:
        kps = [float(m_idx.loc[j, "Kp_focal_center"]) for j in jids]
        cds = [float(m_idx.loc[j, "c_dil_raw_focal_mg_mL"]) for j in jids]
        kp_means.append(np.mean(kps)); kp_pts.append(kps)
        cdil_means.append(np.mean(cds)); cdil_pts.append(cds)

    axC2 = axC.twinx()
    axC2.spines["right"].set_visible(True)
    axC2.spines["right"].set_color(C_TEAL)

    bars1 = axC.bar(x - w/2, kp_means, width=w, color=[g[2] for g in groups], alpha=0.88, edgecolor="black", lw=0.7, label="Partition Coefficient Kp")
    bars2 = axC2.bar(x + w/2, cdil_means, width=w, color=C_TEAL, alpha=0.35, edgecolor=C_TEAL, lw=1.1, hatch="//", label="Dilute Phase c_dil (mg/mL)")

    for i in range(len(groups)):
        # Plot slab (circle) and dispersed (triangle) individual points
        axC.scatter([x[i] - w/2 - 0.04], [kp_pts[i][0]], color="white", edgecolor="black", s=34, zorder=5, marker="o", lw=1.0)
        axC.scatter([x[i] - w/2 + 0.04], [kp_pts[i][1]], color="black", edgecolor="white", s=38, zorder=5, marker="^", lw=0.7)
        axC2.scatter([x[i] + w/2 - 0.04], [cdil_pts[i][0]], color="white", edgecolor=C_TEAL, s=30, zorder=5, marker="o", lw=1.0)
        axC2.scatter([x[i] + w/2 + 0.04], [cdil_pts[i][1]], color=C_TEAL, edgecolor="white", s=34, zorder=5, marker="^", lw=0.7)

    # Significance brackets on Kp
    def sig_bracket(ax, x1, x2, y, h, txt):
        ax.plot([x1, x1, x2, x2], [y, y+h, y+h, y], lw=0.9, c="#222222")
        ax.text(0.5*(x1+x2), y+h+0.04, txt, ha="center", va="bottom", fontsize=7.5, fontweight="bold")

    sig_bracket(axC, 0-w/2, 1-w/2, 3.45, 0.12, "p=0.009 (g=+5.99)")
    sig_bracket(axC, 1-w/2, 2-w/2, 3.92, 0.12, "p=0.017 (g=-6.97)")
    sig_bracket(axC, 1-w/2, 3-w/2, 4.38, 0.12, "p=0.019 (g=-5.99)")

    axC.set_xticks(x)
    axC.set_xticklabels([g[0] for g in groups], fontsize=8.3)
    axC.set_ylabel("Condensate Partition Coefficient, Kp")
    axC2.set_ylabel("Dilute-Phase Concentration, c_dil (mg/mL)", color=C_TEAL)
    axC2.tick_params(axis="y", colors=C_TEAL)
    axC.set_ylim(0, 5.05)
    axC2.set_ylim(0, 42)
    axC.set_title("RNA-Nucleated MATO Switch, c_sat Drop & Dissolution")
    legC = [
        Patch(facecolor=C_BLUE, edgecolor="black", label="Kp (bars = mean of slab+disp)"),
        Patch(facecolor=C_TEAL, alpha=0.35, edgecolor=C_TEAL, hatch="//", label="c_dil / c_sat proxy (right axis)"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor="white", markeredgecolor="black", ms=6, label="Slab run"),
        Line2D([0], [0], marker="^", color="w", markerfacecolor="black", ms=6, label="Dispersed run"),
    ]
    axC.legend(handles=legC, loc="upper right", fontsize=7.1)

    # Panel D: Time-resolved Kp(t) Trajectories (Stationarity & 300 mM Dissolution Dynamics)
    axD = fig.add_subplot(gs[1, 1])
    panel_label(axD, "D")
    ts_specs = [
        ("P17A_03_LARP1_5TOPmRNA_MATO_slab", "WT MATO 150 mM (slab)", C_BLUE, "-", 2.0),
        ("P17A_04_LARP1_5TOPmRNA_MATO_disp", "WT MATO 150 mM (disp -> nucleates!)", C_SKY, "--", 2.0),
        ("P17A_17_LARP1_MATO_HighSalt300mM_slab", "300 mM High-Salt (slab -> dissolves!)", C_PURPLE, "-", 2.0),
        ("P17A_18_LARP1_MATO_HighSalt300mM_disp", "300 mM High-Salt (disp)", C_PURPLE, ":", 1.8),
        ("P17A_05_LARP1_mTOR_6pS_5TOPmRNA_slab", "mTOR 6pS (slab -> dissolves)", C_VERM, "-", 1.6),
        ("P17A_06_LARP1_mTOR_6pS_5TOPmRNA_disp", "mTOR 6pS (disp)", C_VERM, ":", 1.5),
    ]
    # Smooth with 3-frame rolling average for visual clarity while preserving exact dynamics
    for jid, lbl, col, ls, lw in ts_specs:
        d = p17a_cache[jid]
        t = np.asarray(d["kp_ts_ns"])
        y = pd.Series(d["kp_ts"]).rolling(3, center=True, min_periods=1).mean().to_numpy()
        axD.plot(t, y, label=lbl, color=col, linestyle=ls, linewidth=lw)
    axD.axvspan(15.0, 30.0, color="#F4F6F7", alpha=0.8, zorder=0)
    axD.axvline(15.0, color="#555555", linestyle="--", lw=0.9)
    axD.text(22.5, 5.85, "Equilibrated Window (15-30 ns)", ha="center", va="top", fontsize=7.8, fontweight="bold", color="#444444")
    axD.annotate("300 mM slab dissolves\n(3.88 -> 1.78, -74%)", xy=(26.5, 1.85), xytext=(17.0, 4.95),
                 fontsize=7.3, fontweight="bold", color=C_PURPLE,
                 bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor=C_PURPLE, alpha=0.92, lw=0.8),
                 arrowprops=dict(arrowstyle="->", color=C_PURPLE, lw=1.0))
    axD.set_xlabel("Simulation Time (ns)")
    axD.set_ylabel("Instantaneous Partition Coefficient, Kp(t)")
    axD.set_title("Time-Resolved Equilibration & High-Salt Dissolution Kinetics")
    axD.set_xlim(0, 30)
    axD.set_ylim(0.55, 6.1)
    axD.legend(loc="upper left", fontsize=6.9, ncol=1, framealpha=0.95)

    fig.suptitle("Suite P17A: LARP1–5'TOP mRNA MATO Phase Switch, mTORC1 Phospho-Dissolution & Convergence Audit",
                 fontsize=12.5, fontweight="bold", y=0.995)
    save_fig(fig, "Fig1_P17A_MATO_Switch_and_Bidirectional_Convergence")


# ==============================================================================
# FIGURE 2: Suite P17A 2D-OMM Contact-Site Wetting Atlas (Re-integrated)
# ==============================================================================
def make_fig2():
    fig = plt.figure(figsize=(14.0, 10.4))
    gs = gridspec.GridSpec(2, 2, hspace=0.35, wspace=0.28)

    # Panel A: 2x2 sub-grid of the 4 OMM contact-site z-profiles (slab+disp averaged!)
    gsA = gridspec.GridSpecFromSubplotSpec(2, 2, subplot_spec=gs[0, :], hspace=0.36, wspace=0.18)
    omm_panels = [
        ("AKAP1 + MATO (P17A_09/10)", "P17A_09_2DOMM_AKAP1_LARP1_MATO_slab", "P17A_10_2DOMM_AKAP1_LARP1_MATO_disp", "AKAP1_OMM", None),
        ("AKAP1 + MATO + DRP1 pS637 (P17A_11/12)", "P17A_11_2DOMM_AKAP1_MATO_DRP1_pS637_slab", "P17A_12_2DOMM_AKAP1_MATO_DRP1_pS637_disp", "AKAP1_OMM", "DRP1_VD_pS637"),
        ("MFF WT + DRP1 WT + MATO (P17A_13/14)", "P17A_13_2DOMM_MFF_WT_DRP1_WT_MATO_slab", "P17A_14_2DOMM_MFF_WT_DRP1_WT_MATO_disp", "MFF_WT_OMM", "DRP1_VD_WT"),
        ("MFF AMPK-2pS + DRP1 pS616 + MATO (P17A_15/16)", "P17A_15_2DOMM_MFF_AMPK_DRP1_pS616_MATO_slab", "P17A_16_2DOMM_MFF_AMPK_DRP1_pS616_MATO_disp", "MFF_AMPK_2pS", "DRP1_VD_pS616"),
    ]
    for idx, (title, j_s, j_d, omm_k, drp_k) in enumerate(omm_panels):
        ax = fig.add_subplot(gsA[idx // 2, idx % 2])
        if idx == 0:
            panel_label(ax, "A", x=-0.10, y=1.18)
        ds, dd = p17a_cache[j_s], p17a_cache[j_d]
        zc = np.asarray(ds["zc_nm"]) - 0.5 * ds["lz_nm"]
        # Shade OMM brush core (|z|<=5nm), corona (5<|z|<=20nm), bulk (|z|>=24nm)
        ax.axvspan(-5, 5, color="#FADBD8", alpha=0.50, zorder=0)
        ax.axvspan(-20, -5, color="#D6EAF8", alpha=0.40, zorder=0)
        ax.axvspan(5, 20, color="#D6EAF8", alpha=0.40, zorder=0)
        ax.axvline(0, color="#922B21", ls="--", lw=1.0, zorder=1)

        # Twin axis for tethered OMM brush (which hits 120-160 mg/mL)
        ax_r = ax.twinx()
        ax_r.spines["right"].set_visible(True)
        ax_r.spines["right"].set_color("#AAAAAA")
        p_omm = 0.5 * (np.asarray(ds["species_mean"][omm_k]) + np.asarray(dd["species_mean"][omm_k]))
        ax_r.fill_between(zc, 0, p_omm, color="#B2BABB", alpha=0.35, label="OMM Anchor Brush (right)")
        ax_r.plot(zc, p_omm, color="#7F8C8D", lw=1.0, ls=":")
        ax_r.set_ylim(0, 175)
        ax_r.tick_params(axis="y", labelsize=7.5, colors="#7F8C8D")
        if idx % 2 == 1:
            ax_r.set_ylabel("OMM Brush (mg/mL)", fontsize=8.0, color="#7F8C8D")

        # Cytosolic species (average of slab & disp)
        p_larp = 0.5 * (np.asarray(ds["species_mean"]["LARP1_NIDR"]) + np.asarray(dd["species_mean"]["LARP1_NIDR"]))
        p_mrna = 0.5 * (np.asarray(ds["species_mean"]["5TOP_mRNA"]) + np.asarray(dd["species_mean"]["5TOP_mRNA"]))
        ax.plot(zc, p_larp, color=C_BLUE, lw=2.0, label="LARP1 N-IDR")
        ax.plot(zc, p_mrna, color=C_TEAL, lw=1.7, label="5'TOP mRNA")
        if drp_k:
            p_drp = 0.5 * (np.asarray(ds["species_mean"][drp_k]) + np.asarray(dd["species_mean"][drp_k]))
            ax.plot(zc, p_drp, color=C_VERM, lw=1.9, ls="-.", label=drp_k.replace("_", " "))
        ax.set_xlim(-38, 38)
        ax.set_ylim(0, 52)
        ax.set_title(title, fontsize=9.2)
        if idx // 2 == 1:
            ax.set_xlabel("Distance from OMM Tether Plane, z - z_wall (nm)", fontsize=8.5)
        if idx % 2 == 0:
            ax.set_ylabel("Cytosolic Conc. (mg/mL)", fontsize=8.5)
        if idx == 0:
            ax.text(0, 48, "Brush\n(±5nm)", ha="center", va="top", fontsize=6.8, color="#922B21", fontweight="bold")
            ax.text(12.5, 48, "Corona\n(5-20nm)", ha="center", va="top", fontsize=6.8, color=C_BLUE, fontweight="bold")
            ax.text(31, 48, "Bulk", ha="center", va="top", fontsize=6.8, color="#555555", fontweight="bold")
        ax.legend(loc="upper left", fontsize=6.9, framealpha=0.85)

    # Panel B: Corona Enrichment Ratio (5-20 nm vs Bulk) across the 4 OMM architectures
    axB = fig.add_subplot(gs[1, 0])
    panel_label(axB, "B")
    cond_order = [
        ("AKAP1\n+MATO", ["P17A_09_2DOMM_AKAP1_LARP1_MATO_slab", "P17A_10_2DOMM_AKAP1_LARP1_MATO_disp"]),
        ("AKAP1+MATO\n+DRP1 pS637", ["P17A_11_2DOMM_AKAP1_MATO_DRP1_pS637_slab", "P17A_12_2DOMM_AKAP1_MATO_DRP1_pS637_disp"]),
        ("MFF WT+MATO\n+DRP1 WT", ["P17A_13_2DOMM_MFF_WT_DRP1_WT_MATO_slab", "P17A_14_2DOMM_MFF_WT_DRP1_WT_MATO_disp"]),
        ("MFF AMPK-2pS\n+DRP1 pS616", ["P17A_15_2DOMM_MFF_AMPK_DRP1_pS616_MATO_slab", "P17A_16_2DOMM_MFF_AMPK_DRP1_pS616_MATO_disp"]),
    ]
    x = np.arange(len(cond_order))
    w = 0.25
    sp_groups = [
        ("LARP1_NIDR", "LARP1 N-IDR", C_BLUE, -w),
        ("5TOP_mRNA", "5'TOP mRNA", C_TEAL, 0.0),
        ("DRP1_VD", "DRP1 VD (isoform)", C_VERM, +w),
    ]
    axB.axhline(1.0, color="black", ls="--", lw=1.0, alpha=0.75, zorder=1)
    for sp_prefix, lbl, col, dx in sp_groups:
        vals_mean, vals_s, vals_d = [], [], []
        for _, (js, jd) in cond_order:
            rs = df_omm[(df_omm["job_id"] == js) & (df_omm["species"].str.startswith(sp_prefix))]
            rd = df_omm[(df_omm["job_id"] == jd) & (df_omm["species"].str.startswith(sp_prefix))]
            if len(rs) and len(rd):
                vs, vd = float(rs.iloc[0]["E_corona_5_20nm"]), float(rd.iloc[0]["E_corona_5_20nm"])
                vals_mean.append(0.5 * (vs + vd))
                vals_s.append(vs); vals_d.append(vd)
            else:
                vals_mean.append(np.nan); vals_s.append(np.nan); vals_d.append(np.nan)
        axB.bar(x + dx, [0 if np.isnan(v) else v for v in vals_mean], width=w * 0.92,
                color=col, alpha=0.82, edgecolor="black", lw=0.65, label=lbl, zorder=2)
        for i in range(len(cond_order)):
            if not np.isnan(vals_s[i]):
                axB.scatter([x[i] + dx - 0.03], [vals_s[i]], color="white", edgecolor="black", s=26, marker="o", zorder=4, lw=0.9)
                axB.scatter([x[i] + dx + 0.03], [vals_d[i]], color="black", edgecolor="white", s=30, marker="^", zorder=4, lw=0.6)

    axB.annotate("Reciprocal Sorting:\nDRP1 pS637 enriched (1.25x)\nMATO displaced (0.48x)",
                 xy=(1 + w, 1.38), xytext=(0.12, 1.82), fontsize=7.1, fontweight="bold", color=C_VERM,
                 bbox=dict(boxstyle="round,pad=0.22", facecolor="white", edgecolor=C_VERM, alpha=0.9, lw=0.7),
                 arrowprops=dict(arrowstyle="->", color=C_VERM, lw=0.9))
    axB.annotate("AMPK-2pS flips wetting:\nLARP1 enriched (1.34x)\nDRP1 pS616 displaced (0.58x)",
                 xy=(3 - w, 1.52), xytext=(1.78, 1.82), fontsize=7.1, fontweight="bold", color=C_BLUE,
                 bbox=dict(boxstyle="round,pad=0.22", facecolor="white", edgecolor=C_BLUE, alpha=0.9, lw=0.7),
                 arrowprops=dict(arrowstyle="->", color=C_BLUE, lw=0.9))
    axB.set_xticks(x)
    axB.set_xticklabels([c[0] for c in cond_order], fontsize=8.2)
    axB.set_ylabel("OMM Corona Enrichment Ratio (5-20 nm / Bulk)")
    axB.set_ylim(0, 2.38)
    axB.set_title("Re-Integrated OMM Corona Wetting (Slab o / Disp ^)")
    axB.legend(loc="upper center", bbox_to_anchor=(0.5, 1.00), ncol=3, fontsize=7.2, framealpha=0.94)

    # Panel C: Gibbs Surface Excess (ug/m^2) + LARP1-mRNA & DRP1-LARP1 Colocalization
    axC = fig.add_subplot(gs[1, 1])
    panel_label(axC, "C")
    # Build matrix of Gamma_corona (ug/m^2) and r_coloc annotations
    mat_g = np.full((4, 3), np.nan)
    mat_txt = [["" for _ in range(3)] for _ in range(4)]
    row_lbls = ["AKAP1 + MATO", "AKAP1 + DRP1_pS637", "MFF_WT + DRP1_WT", "MFF_AMPK + DRP1_pS616"]
    col_lbls = ["LARP1 N-IDR\nGamma_cor (ug/m2)", "5'TOP mRNA\nGamma_cor (ug/m2)", "DRP1 VD\nGamma_cor (ug/m2)"]
    for ri, (_, (js, jd)) in enumerate(cond_order):
        for ci, (sp_prefix, _, _, _) in enumerate(sp_groups):
            rs = df_omm[(df_omm["job_id"] == js) & (df_omm["species"].str.startswith(sp_prefix))]
            rd = df_omm[(df_omm["job_id"] == jd) & (df_omm["species"].str.startswith(sp_prefix))]
            if len(rs) and len(rd):
                gm = 0.5 * (float(rs.iloc[0]["Gamma_corona_ug_m2"]) + float(rd.iloc[0]["Gamma_corona_ug_m2"]))
                em = 0.5 * (float(rs.iloc[0]["E_corona_5_20nm"]) + float(rd.iloc[0]["E_corona_5_20nm"]))
                mat_g[ri, ci] = gm
                mat_txt[ri][ci] = f"{gm:+.0f}\n(E={em:.2f}x)"
            else:
                mat_txt[ri][ci] = "N/A"
    # Mask NaN cleanly
    cmap = plt.cm.RdBu.copy()
    cmap.set_bad("#EEEEEE")
    im = axC.imshow(mat_g, cmap=cmap, vmin=-500, vmax=500, aspect="auto")
    for ri in range(4):
        for ci in range(3):
            val = mat_g[ri, ci]
            txt_c = "white" if (not np.isnan(val) and abs(val) > 270) else "#111111"
            axC.text(ci, ri, mat_txt[ri][ci], ha="center", va="center", fontsize=8.3, fontweight="bold", color=txt_c)
    axC.set_xticks(range(3))
    axC.set_xticklabels(col_lbls, fontsize=8.2)
    axC.set_yticks(range(4))
    axC.set_yticklabels(row_lbls, fontsize=8.3)
    axC.set_title("Corona Gibbs Surface Excess (ug/m2) & Enrichment Matrix")
    cbar = fig.colorbar(im, ax=axC, fraction=0.046, pad=0.04)
    cbar.set_label("Gamma_corona (ug/m2)", fontsize=8.3)

    fig.suptitle("Suite P17A (P17A_09–16): Exact 2D-OMM Contact-Site Wetting Atlas Re-Integrated from Raw z-Profiles",
                 fontsize=12.5, fontweight="bold", y=0.995)
    save_fig(fig, "Fig2_P17A_2DOMM_ContactSite_Wetting_Atlas")


# ==============================================================================
# FIGURE 3: Drug Partitioning (Rapamycin vs Metformin) & Electrostatic Audit
# ==============================================================================
def make_fig3():
    fig = plt.figure(figsize=(16.0, 5.2))
    gs = gridspec.GridSpec(1, 3, wspace=0.52)

    # Panel A: Dual z-profiles (Rapamycin & Metformin alongside intact MATO)
    axA = fig.add_subplot(gs[0, 0])
    panel_label(axA, "A", x=-0.16, y=1.10)
    d_rap = p17a_cache["P17A_19_DrugPart_Rapamycin_Q0_in_MATO"]
    d_met = p17a_cache["P17A_20_DrugPart_Metformin_Cat1_in_MATO"]
    zc = np.asarray(d_rap["zc_nm"]) - 0.5 * d_rap["lz_nm"]

    axA.plot(zc, d_rap["species_mean"]["LARP1_NIDR"], color=C_BLUE, lw=2.1, label="LARP1 (in Rap run)")
    axA.plot(zc, d_rap["species_mean"]["5TOP_mRNA"], color=C_TEAL, lw=1.7, ls="--", label="5'TOP mRNA (r=+0.77)")
    axA.set_xlabel("Distance from Box Center, z - Lz/2 (nm)")
    axA.set_ylabel("MATO Protein / RNA Conc. (mg/mL)", color=C_BLUE)
    axA.set_xlim(-38, 38)
    axA.set_ylim(0, 58)

    axA2 = axA.twinx()
    axA2.spines["right"].set_visible(True)
    axA2.spines["right"].set_color(C_VERM)
    rap_raw = np.asarray(d_rap["species_mean"]["Rapamycin_Q0"]) / np.mean(d_rap["species_mean"]["Rapamycin_Q0"])
    met_raw = np.asarray(d_met["species_mean"]["Metformin_Cat1"]) / np.mean(d_met["species_mean"]["Metformin_Cat1"])
    rap_sm = (np.roll(rap_raw, -1) + rap_raw + np.roll(rap_raw, 1)) / 3.0
    met_sm = (np.roll(met_raw, -1) + met_raw + np.roll(met_raw, 1)) / 3.0
    axA2.plot(zc, rap_raw, color=C_VERM, lw=0.7, alpha=0.25)
    axA2.plot(zc, met_raw, color=C_ORANGE, lw=0.7, alpha=0.25)
    axA2.plot(zc, rap_sm, color=C_VERM, lw=2.0, label="Rapamycin Q=0 (c/c_avg)")
    axA2.plot(zc, met_sm, color=C_ORANGE, lw=2.0, ls="-.", label="Metformin Q=+1 (c/c_avg)")
    axA2.axhline(1.0, color="#666666", ls=":", lw=0.9)
    axA2.set_ylabel("Normalized Drug Density, c(z) / c_mean", color=C_VERM)
    axA2.set_ylim(0.55, 1.65)
    axA.set_title("Flat Small-Molecule Profiles in Intact MATO")
    l1, lb1 = axA.get_legend_handles_labels()
    l2, lb2 = axA2.get_legend_handles_labels()
    axA.legend(l1 + l2, lb1 + lb2, loc="upper right", fontsize=6.9)

    # Panel B: Multi-Definition Sensitivity Audit of DeltaG = -RT ln(Kp)
    axB = fig.add_subplot(gs[0, 1])
    panel_label(axB, "B", x=-0.26, y=1.10)
    defs = [
        ("Peak_centered_pm6nm_vs_ge22nm", "Peak ±6 nm"),
        ("Peak_centered_pm8nm_vs_ge22nm", "Peak ±8 nm"),
        ("Peak_centered_pm10nm_vs_ge24nm", "Peak ±10 nm"),
        ("MATO_dense_top20pct_vs_bot30pct", "Top20% / Bot30%"),
        ("Runner_fixed_42_58pct_vs_outer36pct", "Runner Fixed"),
        ("PerFrame_PeakCentered_pm8nm_vs_ge22nm", "Per-Frame Peak"),
    ]
    y = np.arange(len(defs))
    axB.axvline(0.0, color="black", ls="--", lw=1.0)
    axB.axvspan(-0.05, 0.05, color="#F2F4F4", zorder=0, label="Thermal noise (±0.05 kcal/mol)")
    for i, (dk, dlbl) in enumerate(defs):
        r_rap = df_drug[(df_drug["drug_species"] == "Rapamycin_Q0") & (df_drug["definition"] == dk)].iloc[0]
        r_met = df_drug[(df_drug["drug_species"] == "Metformin_Cat1") & (df_drug["definition"] == dk)].iloc[0]
        axB.errorbar(r_rap["DeltaG_kcal_mol"], i + 0.14, xerr=r_rap["DeltaG_SEM_kcal_mol"],
                     fmt="o", color=C_VERM, capsize=3, ms=6.2, label="Rapamycin (Q=0)" if i == 0 else "")
        axB.errorbar(r_met["DeltaG_kcal_mol"], i - 0.14, xerr=r_met["DeltaG_SEM_kcal_mol"],
                     fmt="s", color=C_ORANGE, capsize=3, ms=6.2, label="Metformin (Q=+1)" if i == 0 else "")
    axB.set_yticks(y)
    axB.set_yticklabels([d[1] for d in defs], fontsize=8.2)
    axB.set_xlabel("Transfer Free Energy, DeltaG = -RT ln(Kp) (kcal/mol)")
    axB.set_xlim(-0.14, 0.14)
    axB.set_ylim(-0.6, 5.7)
    axB.set_title("Multi-Definition DeltaG Audit (All p > 0.40 vs 0)")
    axB.legend(loc="lower right", fontsize=7.2)

    # Panel C: Critical Audit Catch (Live-CSV r_coloc Bug vs True Drug Coloc)
    axC = fig.add_subplot(gs[0, 2])
    panel_label(axC, "C", x=-0.16, y=1.10)
    cats = ["Live CSV\nr_coloc\n(sp0 vs sp1!)", "True\nr(Drug,\nLARP1)", "True\nr(Drug,\n5'TOP mRNA)"]
    rap_r = [0.7741, 0.0521, -0.0531]
    met_r = [0.6642, -0.0069, -0.0953]
    xc = np.arange(len(cats))
    wc = 0.34
    axC.axhline(0, color="black", lw=0.8)
    b1 = axC.bar(xc - wc/2, rap_r, width=wc, color=C_VERM, alpha=0.88, edgecolor="black", lw=0.7, label="Rapamycin (P17A_19)")
    b2 = axC.bar(xc + wc/2, met_r, width=wc, color=C_ORANGE, alpha=0.88, edgecolor="black", lw=0.7, label="Metformin (P17A_20)")
    for bars in (b1, b2):
        for bar in bars:
            h = bar.get_height()
            va = "bottom" if h >= 0 else "top"
            dy = 0.025 if h >= 0 else -0.025
            axC.text(bar.get_x() + bar.get_width()/2, h + dy, f"{h:+.2f}", ha="center", va=va, fontsize=7.4, fontweight="bold")
    axC.annotate("AUDIT CATCH:\nLive CSV paired\nLARP1 vs mRNA,\nNOT Drug!", xy=(0.05, 0.77), xytext=(0.90, 0.56),
                 fontsize=7.4, fontweight="bold", color=C_RED,
                 bbox=dict(boxstyle="round,pad=0.3", facecolor="#FDEDEC", edgecolor=C_RED, lw=0.8),
                 arrowprops=dict(arrowstyle="->", color=C_RED, lw=1.0))
    axC.set_xticks(xc)
    axC.set_xticklabels(cats, fontsize=8.0)
    axC.set_ylabel("Spatial Pearson Correlation (r)")
    axC.set_ylim(-0.24, 1.04)
    axC.set_title("Audit Catch: Live CSV Metric vs True Drug r")
    axC.legend(loc="upper right", fontsize=7.3)

    fig.suptitle("Suite P17A (P17A_19–20): Small-Molecule MATO Partitioning Free Energy & Raw-Profile Audit",
                 fontsize=12.0, fontweight="bold", y=1.03)
    save_fig(fig, "Fig3_P17A_Drug_Partitioning_and_Electrostatics")


# ==============================================================================
# FIGURE 4: Suite P17B — 5V4R LARP1 DM15 Cap-Binding Pocket Dynamics (n=3 vs n=3)
# ==============================================================================
def make_fig4():
    fig = plt.figure(figsize=(13.6, 10.0))
    gs = gridspec.GridSpec(2, 2, hspace=0.34, wspace=0.28)

    d5 = p17b_cache["5V4R"]
    wt_ids = sorted([k for k, v in d5.items() if v["variant"] == "WT"])
    mut_ids = sorted([k for k, v in d5.items() if v["variant"] != "WT"])
    res = np.asarray(d5[wt_ids[0]]["ca_res"])
    t_ns = np.asarray(d5[wt_ids[0]]["t_ns"])

    # Panel A: Per-residue RMSF across DM15 (mean ± SD)
    axA = fig.add_subplot(gs[0, 0])
    panel_label(axA, "A")
    wt_rmsf = np.array([d5[k]["rmsf_A"] for k in wt_ids])
    mut_rmsf = np.array([d5[k]["rmsf_A"] for k in mut_ids])
    axA.axvspan(840, 930, color="#EBF5FB", alpha=0.6, zorder=0, label="Cap-Binding Module (840-930)")
    axA.plot(res, wt_rmsf.mean(axis=0), color=C_BLUE, lw=2.0, label="WT (n=3 mean ± SD)")
    axA.fill_between(res, wt_rmsf.mean(0) - wt_rmsf.std(0, ddof=1), wt_rmsf.mean(0) + wt_rmsf.std(0, ddof=1), color=C_BLUE, alpha=0.20)
    axA.plot(res, mut_rmsf.mean(axis=0), color=C_VERM, lw=2.0, label="Y883A/R847E (n=3 mean ± SD)")
    axA.fill_between(res, mut_rmsf.mean(0) - mut_rmsf.std(0, ddof=1), mut_rmsf.mean(0) + mut_rmsf.std(0, ddof=1), color=C_VERM, alpha=0.20)
    # Mark key cap-pocket residues
    for r_pk, lbl_pk, x_txt, y_off in [(847, "R847E", 847, 1.55), (883, "Y883A", 883, 1.55), (922, "Y922", 914, 1.72)]:
        axA.axvline(r_pk, color="#444444", ls=":", lw=0.9)
        axA.text(x_txt, y_off, lbl_pk, ha="center", va="bottom", fontsize=7.5, fontweight="bold", color="#222222")
    axA.set_xlabel("LARP1 DM15 Residue Number (5V4R Chain A)")
    axA.set_ylabel("Equilibrated C-alpha RMSF (Å)")
    axA.set_title("Per-Residue Backbone Flexibility Across LARP1 DM15")
    axA.set_xlim(794, 945)
    axA.set_ylim(0.25, 2.05)
    axA.legend(loc="upper left", fontsize=7.5)

    # Panel B: Time-resolved Latch 1 (847-883) distance across all 6 trajectories
    axB = fig.add_subplot(gs[0, 1])
    panel_label(axB, "B")
    axB.axvspan(7.5, 15.0, color="#F4F6F7", alpha=0.85, zorder=0)
    axB.axhline(7.201, color="black", ls="--", lw=1.1, label="5V4R Crystal (7.20 Å)")
    for i, k in enumerate(wt_ids):
        y = pd.Series(d5[k]["latch1_A"]).rolling(3, center=True, min_periods=1).mean()
        axB.plot(t_ns, y, color=C_BLUE, alpha=0.50, lw=1.2)
    for i, k in enumerate(mut_ids):
        y = pd.Series(d5[k]["latch1_A"]).rolling(3, center=True, min_periods=1).mean()
        axB.plot(t_ns, y, color=C_VERM, alpha=0.50, lw=1.2)
    wt_l1_mean = np.mean([d5[k]["latch1_A"] for k in wt_ids], axis=0)
    mut_l1_mean = np.mean([d5[k]["latch1_A"] for k in mut_ids], axis=0)
    axB.plot(t_ns, wt_l1_mean, color=C_BLUE, lw=2.5, label="WT mean (eq: 7.05 ± 0.48 Å)")
    axB.plot(t_ns, mut_l1_mean, color=C_VERM, lw=2.5, label="Y883A/R847E mean (eq: 6.38 ± 0.04 Å)")
    axB.axvline(7.5, color="#555555", ls=":", lw=1.0)
    axB.text(11.25, 8.75, "Equilibrated\n(7.5-15 ns)", ha="center", va="top", fontsize=7.6, color="#444444", fontweight="bold")
    axB.set_xlabel("Simulation Time (ns)")
    axB.set_ylabel("Latch 1 Distance, Cα(847) – Cα(883) (Å)")
    axB.set_title("Cap-Entry Gate Closure in Y883A/R847E Kill-Switch")
    axB.set_xlim(0, 15)
    axB.set_ylim(5.6, 8.95)
    axB.legend(loc="lower left", fontsize=7.6)

    # Panel C: Quantitative Summary Bars with Replicate Dots + Effect Sizes
    axC = fig.add_subplot(gs[1, 0])
    panel_label(axC, "C")
    wt_df = df_5v4r[df_5v4r["variant"] == "WT"]
    mut_df = df_5v4r[df_5v4r["variant"] == "Y883A_R847E"]
    metrics_C = [
        ("latch1_847_883_eq_A", "Latch 1\n847–883 (Å)", 7.201, "g=-1.57\npW=0.136\npMWU=0.10"),
        ("latch2_883_922_eq_A", "Latch 2\n883–922 (Å)", 8.791, "g=+0.38\npW=0.600"),
        ("rmsf_pocket8_A", "8-Res Pocket\nRMSF (Å)", None, "g=-1.50\npW=0.085"),
        ("rmsf_res922_A", "Tyr922 Loop\nRMSF (Å)", None, "g=-1.13\npW=0.163"),
    ]
    # Use split subplots inside gs[1,0]: left for distances (Å), right for RMSF (Å)
    gsC = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs[1, 0], wspace=0.35)
    axC.set_visible(False)
    axC_L = fig.add_subplot(gsC[0, 0])
    axC_R = fig.add_subplot(gsC[0, 1])
    panel_label(axC_L, "C", x=-0.26, y=1.08)

    for ax_sub, m_list, yl, title_sub in [
        (axC_L, metrics_C[:2], (5.0, 13.2), "Cap Gate Distances"),
        (axC_R, metrics_C[2:], (0.4, 1.62), "Pocket Flexibility"),
    ]:
        xs = np.arange(len(m_list))
        w = 0.34
        for i, (col_nm, lbl, cr_v, ann) in enumerate(m_list):
            wv = wt_df[col_nm].to_numpy()
            mv = mut_df[col_nm].to_numpy()
            ax_sub.bar(i - w/2, wv.mean(), yerr=wv.std(ddof=1), width=w, color=C_BLUE, alpha=0.80, edgecolor="black", lw=0.7, capsize=3, label="WT (n=3)" if i == 0 else "")
            ax_sub.bar(i + w/2, mv.mean(), yerr=mv.std(ddof=1), width=w, color=C_VERM, alpha=0.80, edgecolor="black", lw=0.7, capsize=3, label="Mutant (n=3)" if i == 0 else "")
            ax_sub.scatter(np.full(3, i - w/2) + np.linspace(-0.06, 0.06, 3), wv, color="white", edgecolor="black", s=24, zorder=5)
            ax_sub.scatter(np.full(3, i + w/2) + np.linspace(-0.06, 0.06, 3), mv, color="white", edgecolor="black", s=24, zorder=5)
            if cr_v is not None:
                ax_sub.plot([i - 0.38, i + 0.38], [cr_v, cr_v], color="black", ls="--", lw=1.0)
            ytop = max(wv.max(), mv.max()) + (0.45 if yl[1] > 5 else 0.08)
            ax_sub.text(i, ytop, ann, ha="center", va="bottom", fontsize=7.0, fontweight="bold", color="#222222")
        ax_sub.set_xticks(xs)
        ax_sub.set_xticklabels([m[1] for m in m_list], fontsize=7.9)
        ax_sub.set_ylim(*yl)
        ax_sub.set_ylabel("Å")
        ax_sub.set_title(title_sub, fontsize=9.3)
        ax_sub.legend(loc="lower right", fontsize=6.8)

    # Panel D: 2D Conformational Phase Space (Latch 1 vs Latch 2, all equilibrated frames)
    axD = fig.add_subplot(gs[1, 1])
    panel_label(axD, "D")
    eq_idx = slice(75, 151)
    wt_l1_all = np.concatenate([np.asarray(d5[k]["latch1_A"])[eq_idx] for k in wt_ids])
    wt_l2_all = np.concatenate([np.asarray(d5[k]["latch2_A"])[eq_idx] for k in wt_ids])
    mut_l1_all = np.concatenate([np.asarray(d5[k]["latch1_A"])[eq_idx] for k in mut_ids])
    mut_l2_all = np.concatenate([np.asarray(d5[k]["latch2_A"])[eq_idx] for k in mut_ids])

    axD.scatter(wt_l1_all, wt_l2_all, color=C_BLUE, alpha=0.35, s=18, edgecolor="none", label="WT eq. frames (n=228)")
    axD.scatter(mut_l1_all, mut_l2_all, color=C_VERM, alpha=0.40, s=18, edgecolor="none", label="Y883A/R847E eq. frames (n=228)")
    axD.scatter([7.201], [8.791], color="gold", edgecolor="black", marker="*", s=180, zorder=6, label="5V4R Crystal (7.20, 8.79 Å)")
    # Group centroids + SD crosshairs
    axD.errorbar(wt_df["latch1_847_883_eq_A"].mean(), wt_df["latch2_883_922_eq_A"].mean(),
                 xerr=wt_df["latch1_847_883_eq_A"].std(ddof=1), yerr=wt_df["latch2_883_922_eq_A"].std(ddof=1),
                 fmt="o", color=C_NAVY, ecolor=C_NAVY, capsize=4, ms=7.5, lw=1.8, zorder=7, label="WT rep mean ± SD")
    axD.errorbar(mut_df["latch1_847_883_eq_A"].mean(), mut_df["latch2_883_922_eq_A"].mean(),
                 xerr=mut_df["latch1_847_883_eq_A"].std(ddof=1), yerr=mut_df["latch2_883_922_eq_A"].std(ddof=1),
                 fmt="s", color="#900C3F", ecolor="#900C3F", capsize=4, ms=7.5, lw=1.8, zorder=7, label="Mutant rep mean ± SD")
    axD.annotate("10.6x tighter\nLatch 1 SD\n(0.045 vs 0.479 Å)", xy=(6.38, 10.76), xytext=(5.58, 12.15),
                 fontsize=7.6, fontweight="bold", color="#900C3F",
                 bbox=dict(boxstyle="round,pad=0.28", facecolor="#FDEDEC", edgecolor="#900C3F", lw=0.8),
                 arrowprops=dict(arrowstyle="->", color="#900C3F", lw=1.0))
    axD.set_xlabel("Latch 1 Distance, 847–883 (Å)")
    axD.set_ylabel("Latch 2 Distance, 883–922 (Å)")
    axD.set_title("Equilibrated Cap-Pocket Conformational Landscape")
    axD.set_xlim(5.45, 8.85)
    axD.set_ylim(7.2, 13.4)
    axD.legend(loc="lower right", fontsize=7.2)

    fig.suptitle("Suite P17B (P17B_01–06): 5V4R LARP1 DM15 Explicit-Water MD — Y883A/R847E Cap-Gate Collapse (n=3 vs n=3)",
                 fontsize=12.2, fontweight="bold", y=0.995)
    save_fig(fig, "Fig4_P17B_5V4R_LARP1_DM15_CapPocket_Dynamics")


# ==============================================================================
# FIGURE 5: Suite P17B — 4BEJ DRP1 PBC Re-Unwrapping & Pathogenic Double Dissociation
# ==============================================================================
def make_fig5():
    fig = plt.figure(figsize=(14.0, 10.4))
    gs = gridspec.GridSpec(2, 2, hspace=0.35, wspace=0.28)

    d4 = p17b_cache["4BEJ"]
    order_4 = [
        ("P17B_07_4BEJ_DRP1_WT_rep1", "WT r1", C_BLUE, "-"),
        ("P17B_08_4BEJ_DRP1_WT_rep2", "WT r2", C_SKY, "--"),
        ("P17B_09_4BEJ_DRP1_G362D_Enceph_rep1", "G362D r1", C_VERM, "-"),
        ("P17B_010_4BEJ_DRP1_G362D_Enceph_rep2", "G362D r2", C_RED, "--"),
        ("P17B_11_4BEJ_DRP1_A395D_Waterham_rep1", "A395D r1", C_TEAL, "-"),
        ("P17B_12_4BEJ_DRP1_A395D_Waterham_rep2", "A395D r2", C_ORANGE, "--"),
    ]
    df4_idx = df_4bej.set_index("job_id")

    # Panel A: Before vs After PBC Re-Unwrapping Audit (RMSD & Latch 2)
    axA = fig.add_subplot(gs[0, 0])
    panel_label(axA, "A")
    x = np.arange(len(order_4))
    w = 0.27
    raw_rmsd = [float(df4_idx.loc[j, "live_csv_corrupted_RMSD_A"]) for j, _, _, _ in order_4]
    corr_whole = [float(df4_idx.loc[j, "pbc_corr_whole_RMSD_eq_A"]) for j, _, _, _ in order_4]
    corr_stalk = [float(df4_idx.loc[j, "pbc_corr_stalk_core_RMSD_eq_A"]) for j, _, _, _ in order_4]

    axA.bar(x - w, raw_rmsd, width=w, color="#BDC3C7", edgecolor="#555555", hatch="///", lw=0.7, label="Live CSV Corrupted RMSD (PBC Artifact)")
    axA.bar(x, corr_whole, width=w, color=C_SKY, edgecolor="black", lw=0.7, label="PBC-Corrected Whole Construct (330-703)")
    axA.bar(x + w, corr_stalk, width=w, color=C_NAVY, edgecolor="black", lw=0.7, label="PBC-Corrected Stalk Core (330-507, 616-674)")
    for i in range(len(order_4)):
        axA.text(i - w, raw_rmsd[i] + 1.0, f"{raw_rmsd[i]:.1f}", ha="center", va="bottom", fontsize=7.0, color="#555555")
        axA.text(i + w + 0.05, corr_stalk[i] + 1.6, f"{corr_stalk[i]:.2f}", ha="center", va="bottom", fontsize=7.0, fontweight="bold", color=C_NAVY,
                 bbox=dict(boxstyle="round,pad=0.1", facecolor="white", edgecolor="none", alpha=0.85))
    axA.set_xticks(x)
    axA.set_xticklabels([o[1] for o in order_4], fontsize=8.3)
    axA.set_ylabel("Equilibrated C-alpha RMSD (Å)")
    axA.set_ylim(0, 66)
    axA.set_title("PBC Re-Unwrapping Audit: 5 TER Segments (0.000 Å MIC Err)")
    axA.legend(loc="upper right", fontsize=7.3)

    # Panel B: Time-Resolved PBC-Corrected Latch 2 (362–650) Across All 6 Runs
    axB = fig.add_subplot(gs[0, 1])
    panel_label(axB, "B")
    axB.axvspan(7.5, 15.0, color="#F4F6F7", alpha=0.85, zorder=0)
    axB.axhline(13.036, color="black", ls=":", lw=1.2, label="4BEJ Crystal (13.04 Å)")
    for jid, lbl, col, ls in order_4:
        t = np.asarray(d4[jid]["t_ns"])
        y = pd.Series(d4[jid]["latch2_362_650_A"]).rolling(3, center=True, min_periods=1).mean()
        axB.plot(t, y, label=f"{lbl} ({df4_idx.loc[jid, 'latch2_362_650_pbc_corr_eq_A']:.2f} Å)", color=col, ls=ls, lw=1.9)
    axB.axvline(7.5, color="#555555", ls="--", lw=0.9)
    axB.annotate("G362D Encephalopathy:\n+2.60 Å α1–α4 Splay!\n16.21 & 16.22 Å\n(pW=0.037, g=+9.77)",
                 xy=(11.5, 16.22), xytext=(2.2, 16.65), fontsize=7.5, fontweight="bold", color=C_RED,
                 bbox=dict(boxstyle="round,pad=0.3", facecolor="#FDEDEC", edgecolor=C_RED, lw=0.8),
                 arrowprops=dict(arrowstyle="->", color=C_RED, lw=1.0))
    axB.set_xlabel("Simulation Time (ns)")
    axB.set_ylabel("PBC-Corrected Latch 2, Cα(362)–Cα(650) (Å)")
    axB.set_title("Reproducible α1–α4 Stalk Expansion in G362D Encephalopathy")
    axB.set_xlim(0, 15)
    axB.set_ylim(11.6, 18.8)
    axB.legend(loc="lower right", fontsize=7.1, ncol=2)

    # Panel C: Domain-Resolved Kabsch RMSD across 4BEJ Structural Modules
    axC = fig.add_subplot(gs[1, 0])
    panel_label(axC, "C")
    dom_cols = [
        ("pbc_corr_stalk_core_RMSD_eq_A", "Intact\nStalk Core"),
        ("seg1_360_401_RMSD_eq_A", "Stalk α1\n(360–401)"),
        ("seg2_408_449_RMSD_eq_A", "Stalk α2\n(408–449)"),
        ("seg3_454_507_RMSD_eq_A", "Stalk α3\n(454–507)"),
        ("stalk_a4_616_674_RMSD_eq_A", "Stalk α4\n(616–674)"),
        ("bse_aC_675_703_RMSD_eq_A", "BSE αC\n(675–703)"),
    ]
    xd = np.arange(len(dom_cols))
    wd = 0.26
    for gi, (var_k, lbl_v, col_v, off) in enumerate([
        ("WT", "WT (n=2)", C_BLUE, -wd),
        ("G362D_Enceph", "G362D Enceph (n=2)", C_VERM, 0.0),
        ("A395D_Waterham", "A395D Waterham (n=2)", C_TEAL, +wd),
    ]):
        sub = df_4bej[df_4bej["variant"] == var_k]
        means = [sub[c].mean() for c, _ in dom_cols]
        axC.bar(xd + off, means, width=wd * 0.92, color=col_v, alpha=0.85, edgecolor="black", lw=0.65, label=lbl_v)
        for di, (c, _) in enumerate(dom_cols):
            pts = sub[c].to_numpy()
            axC.scatter([xd[di] + off - 0.03, xd[di] + off + 0.03], pts, color="white", edgecolor="black", s=22, zorder=5, lw=0.8)
    axC.annotate("Allosteric BSE αC\ndistortion in G362D\n(3.74 vs 2.20 Å)", xy=(5.0, 3.85), xytext=(2.85, 4.15),
                 fontsize=7.3, fontweight="bold", color=C_VERM,
                 arrowprops=dict(arrowstyle="->", color=C_VERM, lw=0.9))
    axC.set_xticks(xd)
    axC.set_xticklabels([d[1] for d in dom_cols], fontsize=8.0)
    axC.set_ylabel("Intra-Domain Kabsch RMSD vs Crystal (Å)")
    axC.set_ylim(0, 5.0)
    axC.set_title("Domain-Resolved Structural Stability (PBC-Corrected)")
    axC.legend(loc="upper left", fontsize=7.5)

    # Panel D: Orthogonal Double-Dissociation of Native Cross-Segment Contacts!
    axD = fig.add_subplot(gs[1, 1])
    panel_label(axD, "D")
    # Show both the 4-contact locus means AND the top signature individual contacts!
    contact_specs = [
        ("mean_xseg_362_contacts_A", "G362 4-Contact\nMean (Int-2)", 5.855, "G362D: +1.36 Å\npW=0.0041\ng=+9.61"),
        ("d_362_348_A", "362–I348\n(α1M–α1N)", 4.663, "+2.76 Å"),
        ("d_362_438_A", "362–E438\n(α1–α2 Repul.)", 6.884, "+0.76 Å"),
        ("mean_xseg_395_contacts_A", "A395 4-Contact\nMean (Int-3)", 7.402, "A395D: +0.53 Å\npW=0.0064\ng=+8.28"),
        ("d_395_412_A", "395–S412\n(α1C–α2)", 5.786, "+1.62 Å"),
        ("d_395_413_A", "395–F413\n(α1C–α2 Core)", 8.601, "+0.80 Å"),
    ]
    xc = np.arange(len(contact_specs))
    wc = 0.26
    axD.axvline(2.5, color="#888888", ls="--", lw=1.0)
    axD.text(1.0, 10.75, "G362 Locus (Interface-2)", ha="center", va="top", fontsize=8.1, fontweight="bold", color=C_VERM)
    axD.text(4.0, 10.75, "A395 Locus (Interface-3)", ha="center", va="top", fontsize=8.1, fontweight="bold", color=C_TEAL)

    for var_k, lbl_v, col_v, off in [
        ("WT", "WT", C_BLUE, -wc),
        ("G362D_Enceph", "G362D (Enceph.)", C_VERM, 0.0),
        ("A395D_Waterham", "A395D (Waterham)", C_TEAL, +wc),
    ]:
        sub = df_4bej[df_4bej["variant"] == var_k]
        means = [sub[c].mean() for c, _, _, _ in contact_specs]
        axD.bar(xc + off, means, width=wc * 0.92, color=col_v, alpha=0.86, edgecolor="black", lw=0.65, label=lbl_v)
        for ci, (c, _, cr_v, _) in enumerate(contact_specs):
            pts = sub[c].to_numpy()
            axD.scatter([xc[ci] + off - 0.025, xc[ci] + off + 0.025], pts, color="white", edgecolor="black", s=20, zorder=5, lw=0.8)
            if var_k == "WT":
                axD.plot([ci - 0.40, ci + 0.40], [cr_v, cr_v], color="black", ls=":", lw=1.0)

    axD.text(0.0, 8.25, "G362D:\n+1.36 Å\np=0.0041\ng=+9.61", ha="center", va="bottom", fontsize=6.9, fontweight="bold", color=C_VERM)
    axD.text(3.0, 8.00, "A395D:\n+0.53 Å\np=0.0064\ng=+8.28", ha="center", va="bottom", fontsize=6.9, fontweight="bold", color=C_TEAL)
    axD.set_xticks(xc)
    axD.set_xticklabels([c[1] for c in contact_specs], fontsize=7.6)
    axD.set_ylabel("Equilibrated Cα–Cα Contact Distance (Å)")
    axD.set_ylim(3.8, 11.7)
    axD.set_title("Pathogenic Double-Dissociation: G362D vs A395D Contacts")
    axD.legend(loc="upper center", bbox_to_anchor=(0.5, 1.00), fontsize=7.3, ncol=3, framealpha=0.94)

    fig.suptitle("Suite P17B (P17B_07–12): 4BEJ DRP1 Exact Per-Segment PBC Correction & Interface-2 / Interface-3 Double Dissociation",
                 fontsize=12.0, fontweight="bold", y=0.995)
    save_fig(fig, "Fig5_P17B_4BEJ_DRP1_PBC_Correction_and_Stalk_Allostery")


# ==============================================================================
# FIGURE 6: Integrated Effect-Size Forest Plot & 32/32 Campaign QC Audit
# ==============================================================================
def make_fig6():
    fig = plt.figure(figsize=(14.0, 6.2))
    gs = gridspec.GridSpec(1, 2, width_ratios=[1.35, 1.0], wspace=0.28)

    # Panel A: Hedges' g Effect-Size Forest Plot across Suite P17A & P17B
    axA = fig.add_subplot(gs[0, 0])
    panel_label(axA, "A")
    forest_items = [
        ("P17A: WT MATO vs Apo (Kp)", 5.989, "pW=0.0091", C_BLUE),
        ("P17A: WT MATO vs Apo (c_dil / c_sat)", -3.828, "pW=0.0296", C_BLUE),
        ("P17A: mTORC1 6pS vs MATO (Kp)", -6.974, "pW=0.0171", C_VERM),
        ("P17A: RG->Q Kill-Switch vs MATO (Kp)", -5.993, "pW=0.0189", C_ORANGE),
        ("P17A: 300 mM Salt vs MATO (Kp)", -1.078, "pW=0.296 (hyst.)", C_PURPLE),
        ("P17B 5V4R: Y883A/R847E Latch 1 (847–883)", -1.572, "pW=0.136 / MWU=0.10", C_NAVY),
        ("P17B 5V4R: Y883A/R847E 8-Res Pocket RMSF", -1.499, "pW=0.0852", C_NAVY),
        ("P17B 4BEJ: G362D Latch 2 (362–650)", 9.774, "pW=0.0369", C_RED),
        ("P17B 4BEJ: G362D Int-2 Native Contacts", 9.610, "pW=0.0041", C_RED),
        ("P17B 4BEJ: A395D Int-3 Native Contacts", 8.284, "pW=0.0064", C_TEAL),
        ("P17B 4BEJ: A395D Local RMSF (388–401)", 3.477, "pW=0.1023", C_TEAL),
    ]
    y = np.arange(len(forest_items))[::-1]
    axA.axvline(0, color="black", lw=1.0)
    axA.axvspan(-0.8, 0.8, color="#F2F3F4", zorder=0, label="|g| < 0.8 (Small/Mod)")
    for yi, (lbl, g, pt, col) in zip(y, forest_items):
        axA.barh(yi, g, height=0.62, color=col, alpha=0.86, edgecolor="black", lw=0.65)
        if g >= 0:
            axA.text(g + 0.25, yi, f"{g:+.2f} ({pt})", va="center", ha="left", fontsize=7.4, fontweight="bold", color=col)
        else:
            axA.text(g - 0.25, yi, f"{g:+.2f} ({pt})", va="center", ha="right", fontsize=7.4, fontweight="bold", color=col)
    axA.set_yticks(y)
    axA.set_yticklabels([f[0] for f in forest_items], fontsize=8.1)
    axA.set_xlabel("Bias-Corrected Effect Size (Hedges' g)")
    axA.set_xlim(-14.2, 16.8)
    axA.set_title("Sim_P17 Quantitative Effect-Size Atlas (Suites P17A & P17B)")
    axA.axhline(5.5, color="#888888", ls="--", lw=0.8)
    axA.text(16.2, 8.0, "Suite P17A\n(CG LLPS)", ha="right", va="center", fontsize=7.7, fontweight="bold", color="#444444",
             bbox=dict(boxstyle="round,pad=0.25", facecolor="#F8F9F9", edgecolor="#CCCCCC", lw=0.7))
    axA.text(16.2, 4.5, "Suite P17B\n(All-Atom MD)", ha="right", va="center", fontsize=7.7, fontweight="bold", color="#444444",
             bbox=dict(boxstyle="round,pad=0.25", facecolor="#F8F9F9", edgecolor="#CCCCCC", lw=0.7))

    # Panel B: 32/32 GPU Campaign Runtime & Audit Verification Summary
    axB = fig.add_subplot(gs[0, 1])
    panel_label(axB, "B")
    # Load live CSV for exact wall-clock runtimes across all 32 jobs
    live_csv = pd.read_csv(r"Z:\Matt\Sim_P17_LARP1_MATOs_and_OMM_ContactSites\LIVE_SIM_P17_LARP1_MATOS_SUMMARY.csv")
    cats_B = [
        ("P17A Bulk CG\n(12 jobs, 30 ns)", live_csv[live_csv["job_id"].str.startswith("P17A") & (live_csv["tether_2d_omm"] == False)]["elapsed_min"].to_numpy(), C_BLUE),
        ("P17A 2D-OMM CG\n(8 jobs, 30 ns)", live_csv[live_csv["job_id"].str.startswith("P17A") & (live_csv["tether_2d_omm"] == True)]["elapsed_min"].to_numpy(), C_TEAL),
        ("P17B 5V4R MD\n(6 jobs, ~54.5k at)", live_csv[live_csv["job_id"].str.contains("5V4R")]["elapsed_min"].to_numpy(), C_ORANGE),
        ("P17B 4BEJ MD\n(6 jobs, ~220k at)", live_csv[live_csv["job_id"].str.contains("4BEJ")]["elapsed_min"].to_numpy(), C_VERM),
    ]
    xb = np.arange(len(cats_B))
    means_b = [c[1].mean() for c in cats_B]
    sds_b = [c[1].std(ddof=1) for c in cats_B]
    axB.bar(xb, means_b, yerr=sds_b, width=0.55, color=[c[2] for c in cats_B], alpha=0.85, edgecolor="black", lw=0.7, capsize=4)
    for i, (_, arr, _) in enumerate(cats_B):
        jitter = np.linspace(-0.14, 0.14, len(arr))
        axB.scatter(i + jitter, arr, color="white", edgecolor="black", s=24, zorder=5, lw=0.8)
        axB.text(i, arr.max() + 28, f"{arr.mean():.1f}m\n(n={len(arr)})", ha="center", va="bottom", fontsize=7.5, fontweight="bold")
    axB.set_xticks(xb)
    axB.set_xticklabels([c[0] for c in cats_B], fontsize=7.9)
    axB.set_ylabel("GPU Wall-Clock Runtime per Job (min)")
    axB.set_ylim(0, 620)
    axB.set_title("32/32 Completed GPU Jobs: Throughput & QC Audit")
    # Add clean QC callout box
    tot_hrs = live_csv["elapsed_min"].sum() / 60.0
    qc_text = (
        f"Campaign Audit Status: 32/32 COMPLETED\n"
        f"Total GPU Compute: {tot_hrs:.1f} GPU-hours\n"
        f"Debye Calibration: EXACT (0.7785 / 0.5505 nm)\n"
        f"Audit Remediations Completed:\n"
        f"  1. 2D-OMM Wetting re-integrated (5-20 nm)\n"
        f"  2. Drug r_coloc bug caught (Kp ~ 1.00)\n"
        f"  3. 4BEJ 5-seg PBC unwrapped (0.000 Å err)"
    )
    axB.text(0.04, 0.96, qc_text, transform=axB.transAxes, va="top", ha="left", fontsize=7.3,
             family="monospace", bbox=dict(boxstyle="round,pad=0.4", facecolor="#F8F9F9", edgecolor="#34495E", lw=0.9))

    fig.suptitle("Sim_P17 Executive Synthesis: Multi-Scale Effect Sizes & 32/32 Campaign Verification",
                 fontsize=12.2, fontweight="bold", y=1.01)
    save_fig(fig, "Fig6_Sim_P17_Integrated_Mechanism_and_QC_Audit")

if __name__ == "__main__":
    print("Rendering 6 publication-grade 350-DPI figures (PNG + PDF)...")
    make_fig1()
    make_fig2()
    make_fig3()
    make_fig4()
    make_fig5()
    make_fig6()
    print("All 6 figures rendered successfully!")
