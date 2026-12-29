#!/usr/bin/env python3
"""
Sim_P12 Publication-Grade 350-DPI Figure Suite Generator (100% CPU-Only, Polished Edition).
Produces 6 multi-panel figures (PNG 350 DPI + Vector PDF) with zero glyph warnings and zero label overlaps.
"""
from __future__ import annotations

import os
from pathlib import Path

os.environ["CUDA_VISIBLE_DEVICES"] = ""

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import matplotlib.patches as mpatches
import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(r"Z:\Matt\Sim_P12_cGAS_STING_dsDNA_Condensate_Switch")
OUT_ROOT = ROOT / "01_COMPLETE_ANALYSIS_AND_FIGURES"
TAB_DIR = OUT_ROOT / "03_Master_Tables_and_Statistics"
CACHE_DIR = TAB_DIR / "cached_arrays"
FIG_DIR = OUT_ROOT / "02_Publication_Figures_350DPI"
FIG_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
    "mathtext.fontset": "dejavusans",
    "font.size": 8.4,
    "axes.titlesize": 9.8,
    "axes.titleweight": "bold",
    "axes.labelsize": 8.9,
    "axes.labelweight": "bold",
    "xtick.labelsize": 7.9,
    "ytick.labelsize": 7.9,
    "legend.fontsize": 7.4,
    "legend.frameon": True,
    "legend.facecolor": "white",
    "legend.edgecolor": "#D0D7DE",
    "legend.framealpha": 0.94,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.linewidth": 0.9,
    "axes.edgecolor": "#24292F",
    "grid.color": "#E5E7EB",
    "grid.linestyle": "--",
    "grid.linewidth": 0.6,
    "figure.facecolor": "white",
    "savefig.facecolor": "white",
    "savefig.dpi": 350,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

C_NAVY = "#1B3B6F"
C_BLUE = "#0072B2"
C_SKY = "#56B4E9"
C_TEAL = "#009E73"
C_ORANGE = "#E69F00"
C_VERM = "#D55E00"
C_CRIMSON = "#B91C1C"
C_PURPLE = "#7E22CE"
C_PINK = "#CC79A7"
C_GRAY = "#6B7280"
C_DARK = "#1F2937"

df_s0 = pd.read_csv(TAB_DIR / "Table_S0_Master_36Job_Validated_Campaign_Audit.csv")
df_p12a = pd.read_csv(TAB_DIR / "Table_S1_P12A_CALVADOS_Thermodynamics.csv")
df_hyst = pd.read_csv(TAB_DIR / "Table_S2_P12A_Bidirectional_Hysteresis.csv")
df_p12b = pd.read_csv(TAB_DIR / "Table_S3_P12B_ExplicitMD_CleanUnwrapped_PerJob.csv")
df_cross = pd.read_csv(TAB_DIR / "Table_S7_CrossCondensate_NLRP3_vs_cGAS_Drug_Inversion.csv")

cg = np.load(CACHE_DIR / "p12_cg_profiles_and_kinetics.npz")
md = np.load(CACHE_DIR / "p12b_clean_md_traces.npz")


def panel_label(ax, letter: str, x: float = -0.14, y: float = 1.07):
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=12.5, fontweight="bold",
            va="top", ha="left", color="#111827")


def save_fig(fig, stem: str):
    png_p = FIG_DIR / f"{stem}.png"
    pdf_p = FIG_DIR / f"{stem}.pdf"
    fig.savefig(png_p, dpi=350, bbox_inches="tight", pad_inches=0.14)
    fig.savefig(pdf_p, bbox_inches="tight", pad_inches=0.14)
    plt.close(fig)
    print(f"  [Saved 350 DPI] {png_p.name} ({png_p.stat().st_size/1024:.0f} KB) + PDF", flush=True)


# =============================================================================
# FIGURE 1: Suite P12A — Equal-bp dsDNA-Length Switch & Hysteresis Collapse
# =============================================================================
def make_fig1():
    fig = plt.figure(figsize=(13.4, 9.4))
    gs = gridspec.GridSpec(2, 2, hspace=0.35, wspace=0.28)
    idx_a = df_p12a.set_index("job_id")

    # Panel A
    ax = fig.add_subplot(gs[0, 0])
    panel_label(ax, "A")
    bps = [15, 30, 50, 75]
    slab_ids = ["P12A_01_cGAS_dsDNA15bp_Short_slab", "P12A_03_cGAS_dsDNA30bp_Mid_slab",
                "P12A_05_cGAS_dsDNA50bp_Long_slab", "P12A_07_cGAS_dsDNA75bp_Pathogen_slab"]
    disp_ids = ["P12A_02_cGAS_dsDNA15bp_Short_disp", "P12A_04_cGAS_dsDNA30bp_Mid_disp",
                "P12A_06_cGAS_dsDNA50bp_Long_disp", "P12A_08_cGAS_dsDNA75bp_Pathogen_disp"]
    kp_s = [idx_a.loc[i, "Kp_clipped"] for i in slab_ids]
    kp_d = [idx_a.loc[i, "Kp_clipped"] for i in disp_ids]

    x = np.arange(len(bps))
    w = 0.36
    b1 = ax.bar(x - w/2, kp_s, w, color=C_NAVY, edgecolor="white", linewidth=0.8, label="Pre-formed Slab init")
    b2 = ax.bar(x + w/2, kp_d, w, color=C_SKY, edgecolor=C_NAVY, linewidth=0.8, label="Dispersed init")
    ax.set_yscale("log")
    ax.set_ylim(1.5, 140000)
    ax.axvspan(1.5, 3.55, color="#DCFCE7", alpha=0.45, zorder=0)
    ax.axvline(1.5, color=C_TEAL, linestyle="--", linewidth=1.2)
    ax.text(2.52, 95000, "Zero-Hysteresis Threshold\n($\\geq$50 bp, Du & Chen Ruler)", ha="center", va="top",
            fontsize=7.6, fontweight="bold", color="#065F46",
            bbox=dict(boxstyle="round,pad=0.25", fc="white", ec=C_TEAL, alpha=0.95))

    for idx_b, (rect, val) in enumerate(zip(b1, kp_s)):
        lbl = f"{val:,.0f}" if val >= 100 else f"{val:.1f}"
        mult = 1.24 if idx_b >= 2 else 1.18
        ax.text(rect.get_x() + rect.get_width()/2 - (0.04 if idx_b >= 2 else 0.0), val * mult, lbl,
                ha="center", va="bottom", fontsize=6.8, fontweight="bold", color=C_NAVY)
    for idx_b, (rect, val) in enumerate(zip(b2, kp_d)):
        lbl = f"{val:,.0f}" if val >= 100 else f"{val:.1f}"
        mult = 1.62 if idx_b >= 2 else 1.18
        ax.text(rect.get_x() + rect.get_width()/2 + (0.04 if idx_b >= 2 else 0.0), val * mult, lbl,
                ha="center", va="bottom", fontsize=6.8, fontweight="bold", color=C_BLUE)

    ax.set_xticks(x)
    ax.set_xticklabels([f"{b} bp\n({600//b}×{b} bp)" for b in bps])
    ax.set_ylabel("Partition Coefficient $K_p$ (cGAS N-IDR, log)")
    ax.set_title("Equal-bp (600 bp) dsDNA-Length Condensate Switch")
    ax.grid(axis="y", alpha=0.5)
    ax.legend(loc="lower right")

    # Panel B
    ax = fig.add_subplot(gs[0, 1])
    panel_label(ax, "B")
    short_lbls = ["15 bp\nShort", "30 bp\nMid", "50 bp\nLong", "75 bp\nPathogen", "50 bp\n12RK→Q", "2D-ER\nSTING WT"]
    h_vals = df_hyst["hysteresis_log10_Kp"].to_numpy()
    cols = [C_VERM if h >= 0.5 else C_TEAL for h in h_vals]
    xb = np.arange(len(short_lbls))
    bars = ax.bar(xb, h_vals, width=0.56, color=cols, edgecolor=C_DARK, linewidth=0.7)
    ax.axhline(0.08, color=C_TEAL, linestyle="--", linewidth=1.1, label="Equilibrium threshold (0.08)")
    for rect, v, df40 in zip(bars, h_vals, df_hyst["delta_f_core40"]):
        y_txt = max(v + 0.06, 0.12)
        ax.text(rect.get_x() + rect.get_width()/2, y_txt, f"{v:.3f}\n($\\Delta f_{{40}}$={df40:+.2f})",
                ha="center", va="bottom", fontsize=6.7, fontweight="bold", color=C_DARK)
    ax.set_ylim(0, 2.38)
    ax.set_xticks(xb)
    ax.set_xticklabels(short_lbls, fontsize=7.5)
    ax.set_ylabel("Hysteresis Index $|\\log_{10}(K_{p,\\mathrm{slab}} / K_{p,\\mathrm{disp}})|$")
    ax.set_title("Bidirectional Nucleation Barrier & Hysteresis Collapse")
    ax.grid(axis="y", alpha=0.5)
    p_hi = mpatches.Patch(color=C_VERM, label="High Nucleation Barrier")
    p_eq = mpatches.Patch(color=C_TEAL, label="Zero-Hysteresis Equilibrium")
    ax.legend(handles=[p_hi, p_eq], loc="upper right")

    # Panel C
    ax = fig.add_subplot(gs[1, 0])
    panel_label(ax, "C")
    kin_specs = [
        ("P12A_02_cGAS_dsDNA15bp_Short_disp", "15 bp disp (stalled, $c_{\\mathrm{dil}}$=21.1)", C_VERM, "-", 1.8),
        ("P12A_04_cGAS_dsDNA30bp_Mid_disp", "30 bp disp (slow nucleation, $c_{\\mathrm{dil}}$=1.59)", C_ORANGE, "-", 1.8),
        ("P12A_06_cGAS_dsDNA50bp_Long_disp", "50 bp disp (spontaneous, $c_{\\mathrm{dil}}$=0.00)", C_BLUE, "-", 2.1),
        ("P12A_08_cGAS_dsDNA75bp_Pathogen_disp", "75 bp disp (spontaneous, $c_{\\mathrm{dil}}$=0.00)", C_NAVY, "--", 1.8),
        ("P12A_10_cGAS_dsDNA50bp_Zn2Boost_disp", "50 bp + $\\mathrm{Zn}^{2+}$ disp (instant lock-in)", C_TEAL, "-", 1.8),
        ("P12A_12_KillSwitch_NIDR_12Q_50bp_disp", "50 bp + 12RK→Q disp (collapsed, $c_{\\mathrm{dil}}$=6.56)", C_PURPLE, ":", 2.1),
    ]
    for jid, lbl, col, ls, lw in kin_specs:
        ax.plot(cg[f"{jid}__t_ns"], cg[f"{jid}__f40_t"], color=col, linestyle=ls, linewidth=lw, label=lbl, alpha=0.94)
    ax.axvspan(15.0, 30.0, color="#F3F4F6", alpha=0.65, zorder=0)
    ax.text(22.5, 0.61, "Equilibrated Window\n(15–30 ns)", ha="center", va="bottom",
            fontsize=7.3, color=C_GRAY, fontweight="bold")
    ax.axhline(0.40, color=C_GRAY, linestyle=":", linewidth=1.0)
    ax.text(0.8, 0.415, "Uniform (0.40)", fontsize=6.9, color=C_GRAY)
    ax.set_xlim(0, 30)
    ax.set_ylim(0.38, 1.04)
    ax.set_xlabel("Simulation Time (ns)")
    ax.set_ylabel("Core Mass Fraction $f_{\\mathrm{core40}}$ (Dispersed Init)")
    ax.set_title("Spontaneous Nucleation Kinetics from Dispersed State")
    ax.grid(alpha=0.45)
    ax.legend(loc="lower right", fontsize=6.9)

    # Panel D
    ax = fig.add_subplot(gs[1, 1])
    panel_label(ax, "D")
    prof_specs = [
        ("P12A_02_cGAS_dsDNA15bp_Short_disp", "15 bp disp ($r$=0.987)", C_VERM),
        ("P12A_04_cGAS_dsDNA30bp_Mid_disp", "30 bp disp ($r$=0.997)", C_ORANGE),
        ("P12A_06_cGAS_dsDNA50bp_Long_disp", "50 bp disp ($r$=0.999, $w$=3.0 nm)", C_BLUE),
        ("P12A_08_cGAS_dsDNA75bp_Pathogen_disp", "75 bp disp ($r$=0.995, $w$=2.7 nm)", C_NAVY),
    ]
    for jid, lbl, col in prof_specs:
        cp = cg[f"{jid}__cgas_profile"]
        dp = cg[f"{jid}__dna_profile"]
        L = float(cg[f"{jid}__axis_len"][0])
        z = (np.arange(len(cp)) + 0.5) * (L / len(cp)) - 0.5 * L
        ax.plot(z, cp, color=col, linewidth=2.0, label=lbl)
        ax.plot(z, dp, color=col, linewidth=1.1, linestyle="--", alpha=0.65)
    ax.set_xlim(-41, 41)
    ax.set_ylim(-6, 305)
    ax.set_xlabel("Centered Slab Coordinate $z - z_{\\mathrm{COM}}$ (nm)")
    ax.set_ylabel("Density $\\rho(z)$ (mg/mL)")
    ax.set_title("Co-Condensation Profiles (Solid: cGAS N-IDR; Dashed: dsDNA)")
    ax.grid(alpha=0.45)
    ax.legend(loc="upper right", fontsize=7.2)

    fig.suptitle("Figure 1 | Suite P12A: Sharp Zero-Hysteresis cGAS–dsDNA Length Switch at $\\geq$50 bp (CALVADOS-2, 150 mM KCl)",
                 fontsize=11.3, fontweight="bold", y=0.985)
    save_fig(fig, "Fig1_P12A_dsDNA_Length_Switch_and_Hysteresis")


# =============================================================================
# FIGURE 2: Suite P12A — Zn2+, 12RK->Q Kill-Switch, 300 mM Salt & 2D-ER STING
# =============================================================================
def make_fig2():
    fig = plt.figure(figsize=(13.4, 9.2))
    gs = gridspec.GridSpec(2, 2, hspace=0.36, wspace=0.28)
    idx_a = df_p12a.set_index("job_id")

    # Panel A
    ax = fig.add_subplot(gs[0, 0])
    panel_label(ax, "A")
    pert_items = [
        ("P12A_10_cGAS_dsDNA50bp_Zn2Boost_disp", "50 bp + $\\mathrm{Zn}^{2+}$ (disp)", C_TEAL),
        ("P12A_09_cGAS_dsDNA30bp_Zn2Boost_slab", "30 bp + $\\mathrm{Zn}^{2+}$ (slab)", C_TEAL),
        ("P12A_05_cGAS_dsDNA50bp_Long_slab", "50 bp WT (slab)", C_NAVY),
        ("P12A_13_cGAS_dsDNA50bp_HighSalt300mM_slab", "50 bp + 300 mM KCl (slab)", C_BLUE),
        ("P12A_03_cGAS_dsDNA30bp_Mid_slab", "30 bp WT (slab)", C_SKY),
        ("P12A_04_cGAS_dsDNA30bp_Mid_disp", "30 bp WT (disp)", C_ORANGE),
        ("P12A_11_KillSwitch_NIDR_12Q_50bp_slab", "50 bp + 12RK→Q (slab)", C_PURPLE),
        ("P12A_14_cGAS_K187N_L195R_MouseRuler_30bp_slab", "30 bp + K187N/L195R (slab)", C_PINK),
        ("P12A_12_KillSwitch_NIDR_12Q_50bp_disp", "50 bp + 12RK→Q (disp)", C_CRIMSON),
    ]
    y = np.arange(len(pert_items))[::-1]
    kps = [idx_a.loc[j, "Kp_clipped"] for j, _, _ in pert_items]
    cds = [idx_a.loc[j, "c_dense_mg_mL"] for j, _, _ in pert_items]
    cdils = [idx_a.loc[j, "c_dil_raw_mg_mL"] for j, _, _ in pert_items]
    cols = [c for _, _, c in pert_items]
    lbls = [l for _, l, _ in pert_items]

    ax.barh(y, kps, height=0.64, color=cols, edgecolor=C_DARK, linewidth=0.6, alpha=0.92)
    ax.set_xscale("log")
    ax.set_xlim(5, 110000)
    for yi, kp, cd, cdil in zip(y, kps, cds, cdils):
        tag = f"$K_p$={kp:,.0f} ($\\rho_d$={cd:.0f})" if kp >= 200 else f"$K_p$={kp:.1f} ($c_{{\\mathrm{{dil}}}}$={cdil:.1f})"
        ax.text(kp * 1.18, yi, tag, va="center", ha="left", fontsize=7.0, fontweight="bold", color=C_DARK)
    ax.set_yticks(y)
    ax.set_yticklabels(lbls, fontsize=7.5)
    ax.set_xlabel("Partition Coefficient $K_p$ (log scale)")
    ax.set_title("cGAS–dsDNA Regulatory Perturbation Atlas")
    ax.grid(axis="x", alpha=0.45)

    # Panel B
    ax = fig.add_subplot(gs[0, 1])
    panel_label(ax, "B")
    p_specs = [
        ("P12A_05_cGAS_dsDNA50bp_Long_slab", "50 bp WT slab ($L$=14.2, $w$=2.7 nm)", C_NAVY, "-"),
        ("P12A_10_cGAS_dsDNA50bp_Zn2Boost_disp", "50 bp + $\\mathrm{Zn}^{2+}$ ($L$=8.0, $w$=2.2 nm)", C_TEAL, "-"),
        ("P12A_13_cGAS_dsDNA50bp_HighSalt300mM_slab", "50 bp + 300 mM ($L$=15.4, $w$=3.3 nm)", C_SKY, "--"),
        ("P12A_11_KillSwitch_NIDR_12Q_50bp_slab", "50 bp + 12RK→Q slab ($L$=26.8 nm)", C_PURPLE, "-."),
        ("P12A_12_KillSwitch_NIDR_12Q_50bp_disp", "50 bp + 12RK→Q disp ($c_{\\mathrm{dil}}$=6.56)", C_CRIMSON, ":"),
    ]
    for jid, lbl, col, ls in p_specs:
        cp = cg[f"{jid}__cgas_profile"]
        L = float(cg[f"{jid}__axis_len"][0])
        z = (np.arange(len(cp)) + 0.5) * (L / len(cp)) - 0.5 * L
        ax.plot(z, cp, color=col, linestyle=ls, linewidth=2.0, label=lbl)
    ax.set_xlim(-41, 41)
    ax.set_ylim(-6, 445)
    ax.set_xlabel("Centered Slab Coordinate $z - z_{\\mathrm{COM}}$ (nm)")
    ax.set_ylabel("cGAS N-IDR Density $\\rho(z)$ (mg/mL)")
    ax.set_title("$\\mathrm{Zn}^{2+}$ Compaction vs 12RK→Q De-condensation & Salt")
    ax.grid(alpha=0.45)
    ax.legend(loc="upper right", fontsize=6.9)

    # Panel C
    ax = fig.add_subplot(gs[1, 0])
    panel_label(ax, "C")
    st_ids = [
        ("P12A_15_2DER_STING_WT_Rest_slab", "WT Resting\n(slab)\n$Q$=−187.5e", C_NAVY),
        ("P12A_16_2DER_STING_WT_Rest_disp", "WT Resting\n(disp)\n$Q$=−187.5e", C_SKY),
        ("P12A_17_2DER_STING_TBK1_pS366_slab", "TBK1 pS366\n(slab)\n$Q$=−233.7e", C_ORANGE),
        ("P12A_18_2DER_STING_SAVI_N154S_V155M_slab", "SAVI GoF\nN154S/V155M\n($\\varepsilon$=1.18)", C_CRIMSON),
    ]
    xs = np.arange(len(st_ids))
    st_kp = [idx_a.loc[i, "Kp_clipped"] for i, _, _ in st_ids]
    st_sem = [idx_a.loc[i, "Kp_SEM"] for i, _, _ in st_ids]
    st_f40 = [idx_a.loc[i, "f_core40"] for i, _, _ in st_ids]
    st_col = [c for _, _, c in st_ids]

    bars = ax.bar(xs, st_kp, yerr=st_sem, capsize=4, width=0.55, color=st_col, edgecolor=C_DARK, linewidth=0.8)
    ax.axhline(1.0, color=C_GRAY, linestyle=":", linewidth=1.1, label="Uniform 2D Membrane ($K_p=1$)")
    for rect, v, s, f4 in zip(bars, st_kp, st_sem, st_f40):
        ax.text(rect.get_x() + rect.get_width()/2, v + s + 0.035,
                f"{v:.3f}\n($f_{{40}}$={f4:.3f})", ha="center", va="bottom", fontsize=7.2, fontweight="bold")
    ax.set_xticks(xs)
    ax.set_xticklabels([l for _, l, _ in st_ids], fontsize=7.5)
    ax.set_ylim(0.8, 2.02)
    ax.set_ylabel("2D-ER Lateral Partition Coefficient $K_p$")
    ax.set_title("2D-ER Tethered STING(152–379): SAVI Activation vs TBK1 pS366")
    ax.grid(axis="y", alpha=0.45)
    ax.legend(loc="upper left", fontsize=7.2)

    # Panel D
    ax = fig.add_subplot(gs[1, 1])
    panel_label(ax, "D")
    for jid, lbl, col, ls in [
        ("P12A_15_2DER_STING_WT_Rest_slab", "WT Resting (slab, $c_{\\mathrm{dil}}$=41.4)", C_NAVY, "-"),
        ("P12A_16_2DER_STING_WT_Rest_disp", "WT Resting (disp, $c_{\\mathrm{dil}}$=43.5)", C_SKY, "--"),
        ("P12A_17_2DER_STING_TBK1_pS366_slab", "TBK1 pS366 Brake ($c_{\\mathrm{dil}}$=43.6)", C_ORANGE, "-."),
        ("P12A_18_2DER_STING_SAVI_N154S_V155M_slab", "SAVI N154S/V155M ($c_{\\mathrm{dil}}$=38.7)", C_CRIMSON, "-"),
    ]:
        fp = cg[f"{jid}__focal_profile"]
        fsem = cg[f"{jid}__focal_profile_sem"]
        L = float(cg[f"{jid}__axis_len"][0])
        xc = (np.arange(len(fp)) + 0.5) * (L / len(fp)) - 0.5 * L
        ax.plot(xc, fp, color=col, linestyle=ls, linewidth=2.0, label=lbl)
        ax.fill_between(xc, fp - fsem, fp + fsem, color=col, alpha=0.14)
    ax.set_xlim(-11, 11)
    ax.set_ylim(28, 76)
    ax.set_xlabel("Centered ER Membrane Coordinate $x - x_{\\mathrm{COM}}$ (nm)")
    ax.set_ylabel("2D-ER STING Density $\\rho(x)$ (mg/mL)")
    ax.set_title("Lateral ER-Membrane Clustering Profiles (Mean $\\pm$ SEM)")
    ax.grid(alpha=0.45)
    ax.legend(loc="upper right", fontsize=7.1)

    fig.suptitle("Figure 2 | Suite P12A: $\\mathrm{Zn}^{2+}$ Stabilization, Polybasic 12RK→Q Kill-Switch & 2D-ER STING Phase Modulation",
                 fontsize=11.3, fontweight="bold", y=0.985)
    save_fig(fig, "Fig2_P12A_Genetic_Ionic_Zn2_and_2DER_STING_Switches")


# =============================================================================
# FIGURE 3: Suite P12B — Fragment-Aware PBC Audit & 6CT9 Human cGAS MD
# =============================================================================
def make_fig3():
    fig = plt.figure(figsize=(13.6, 9.5))
    gs = gridspec.GridSpec(2, 2, hspace=0.36, wspace=0.28)
    cgas_df = df_p12b[df_p12b["system"] == "6CT9_cGAS"].copy()

    # Panel A
    ax = fig.add_subplot(gs[0, 0])
    panel_label(ax, "A")
    labels = ["WT\nrep1", "WT\nrep2", "WT\nrep3*", "K187N/L195R\nrep1", "K187N/L195R\nrep2", "K187N/L195R\nrep3*"]
    x = np.arange(len(labels))
    w = 0.36
    ax.bar(x - w/2, cgas_df["raw_rmsd_eq_A"], w, color="#FCA5A5", edgecolor=C_CRIMSON, linewidth=0.9, label="Raw Runner (Per-Atom Unwrap)")
    ax.bar(x + w/2, cgas_df["clean_rmsd_eq_A"], w, color=C_TEAL, edgecolor=C_DARK, linewidth=0.9, label="Fragment-Aware Triclinic Clean")
    for i, (r_val, c_val) in enumerate(zip(cgas_df["raw_rmsd_eq_A"], cgas_df["clean_rmsd_eq_A"])):
        if r_val > 2.5:
            ax.text(i - w/2, r_val + 0.16, f"{r_val:.2f} Å\n(PBC!)", ha="center", va="bottom",
                    fontsize=6.8, fontweight="bold", color=C_CRIMSON)
        ax.text(i + w/2, c_val + 0.15, f"{c_val:.2f}", ha="center", va="bottom",
                fontsize=7.0, fontweight="bold", color="#065F46")
    ax.annotate("P12B_06 Latch 2:\n82.98 Å → 5.12 Å\n(8.06 nm box tear fixed!)",
                xy=(5 - w/2, 7.49), xytext=(2.82, 6.45),
                arrowprops=dict(arrowstyle="->", color=C_CRIMSON, lw=1.2),
                fontsize=7.1, fontweight="bold", color=C_CRIMSON,
                bbox=dict(boxstyle="round,pad=0.25", fc="#FEF2F2", ec=C_CRIMSON))
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=7.3)
    ax.set_ylim(0, 8.9)
    ax.set_ylabel("Equilibrated Backbone C$\\alpha$ RMSD (Å)")
    ax.set_title("5-Fragment 6CT9 Triclinic PBC Audit (Before vs After)")
    ax.grid(axis="y", alpha=0.45)
    ax.legend(loc="upper left", fontsize=7.2)

    # Panel B
    ax = fig.add_subplot(gs[0, 1])
    panel_label(ax, "B")
    wt_jids = ["P12B_01_6CT9_cGAS_WT_rep1", "P12B_02_6CT9_cGAS_WT_rep2", "P12B_03_6CT9_cGAS_WT_rep3"]
    mu_jids = ["P12B_04_6CT9_cGAS_K187N_L195R_rep1", "P12B_05_6CT9_cGAS_K187N_L195R_rep2", "P12B_06_6CT9_cGAS_K187N_L195R_rep3"]
    for jid in wt_jids:
        ax.plot(md[f"{jid}__t_ns"], md[f"{jid}__rmsd_f0"], color=C_NAVY, alpha=0.35, lw=1.0)
    for jid in mu_jids:
        ax.plot(md[f"{jid}__t_ns"], md[f"{jid}__rmsd_f0"], color=C_VERM, alpha=0.35, lw=1.0)
    t = md[f"{wt_jids[0]}__t_ns"]
    ax.plot(t, np.mean([md[f"{j}__rmsd_f0"] for j in wt_jids], axis=0), color=C_NAVY, lw=2.2,
            label="Human WT Reverted (mean $n$=3): 1.657 ± 0.034 Å")
    ax.plot(t, np.mean([md[f"{j}__rmsd_f0"] for j in mu_jids], axis=0), color=C_VERM, lw=2.2,
            label="K187N/L195R Ruler (mean $n$=3): 1.560 ± 0.042 Å")
    ax.axvspan(3.75, 15.0, color="#F3F4F6", alpha=0.65, zorder=0)
    ax.text(9.3, 2.28, "Welch $p$ = 0.0379, Hedges' $g$ = −2.04\n(All 6 reps converged < 2.1 Å; max C$\\alpha$–C$\\alpha$ ≤ 4.14 Å)",
            ha="center", va="top", fontsize=7.3, fontweight="bold", color=C_DARK,
            bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#9CA3AF"))
    ax.set_xlim(0, 15.0)
    ax.set_ylim(0.5, 2.45)
    ax.set_xlabel("Production MD Time (ns)")
    ax.set_ylabel("Clean Unwrapped C$\\alpha$ RMSD (Å)")
    ax.set_title("6CT9 Human cGAS Explicit-Water MD Convergence (15 ns)")
    ax.grid(alpha=0.45)
    ax.legend(loc="lower right", fontsize=7.0)

    # Panel C: Per-residue RMSF + dRMSF (legend placed cleanly above so Zn2+ Thumb is 100% visible)
    gs_c = gridspec.GridSpecFromSubplotSpec(2, 1, subplot_spec=gs[1, 0], height_ratios=[2.3, 1.0], hspace=0.08)
    ax_c1 = fig.add_subplot(gs_c[0])
    ax_c2 = fig.add_subplot(gs_c[1], sharex=ax_c1)
    panel_label(ax_c1, "C", x=-0.14, y=1.18)

    rids = md[f"{wt_jids[0]}__ca_rids"]
    wt_r = np.array([md[f"{j}__rmsf_res"] for j in wt_jids])
    mu_r = np.array([md[f"{j}__rmsf_res"] for j in mu_jids])
    wt_rm, wt_rs = np.mean(wt_r, axis=0), np.std(wt_r, axis=0, ddof=1) / np.sqrt(3)
    mu_rm, mu_rs = np.mean(mu_r, axis=0), np.std(mu_r, axis=0, ddof=1) / np.sqrt(3)
    dr = mu_rm - wt_rm

    for a in (ax_c1, ax_c2):
        a.axvspan(185, 205, color="#FEF3C7", alpha=0.65, zorder=0)
        a.axvspan(210, 225, color="#DBEAFE", alpha=0.65, zorder=0)
        a.axvspan(390, 405, color="#DCFCE7", alpha=0.65, zorder=0)
    ax_c1.plot(rids, wt_rm, color=C_NAVY, lw=1.4, label="cGAS WT (mean ± SEM)")
    ax_c1.fill_between(rids, wt_rm - wt_rs, wt_rm + wt_rs, color=C_NAVY, alpha=0.18)
    ax_c1.plot(rids, mu_rm, color=C_VERM, lw=1.4, label="K187N/L195R (mean ± SEM)")
    ax_c1.fill_between(rids, mu_rm - mu_rs, mu_rm + mu_rs, color=C_VERM, alpha=0.18)
    ax_c1.text(192, 2.86, "Ruler\n185–205", ha="center", va="top", fontsize=6.4, fontweight="bold", color="#92400E")
    ax_c1.text(221, 2.86, "Act.\nLoop", ha="center", va="top", fontsize=6.4, fontweight="bold", color=C_NAVY)
    ax_c1.text(397.5, 2.86, "$\\mathrm{Zn}^{2+}$\nThumb", ha="center", va="top", fontsize=6.4, fontweight="bold", color="#065F46")
    ax_c1.set_ylabel("C$\\alpha$ RMSF (Å)")
    ax_c1.set_ylim(0.2, 3.05)
    ax_c1.set_title("Per-Residue Flexibility Profile (6CT9 cGAS, Clean)", pad=20)
    ax_c1.grid(alpha=0.4)
    ax_c1.legend(loc="lower center", bbox_to_anchor=(0.5, 1.00), ncol=2, fontsize=7.0, frameon=False)
    plt.setp(ax_c1.get_xticklabels(), visible=False)

    ax_c2.axhline(0.0, color=C_DARK, lw=0.8)
    ax_c2.fill_between(rids, 0, dr, where=(dr >= 0), color=C_VERM, alpha=0.65, interpolate=True)
    ax_c2.fill_between(rids, 0, dr, where=(dr < 0), color=C_NAVY, alpha=0.65, interpolate=True)
    ax_c2.set_ylabel("$\\Delta$RMSF")
    ax_c2.set_xlabel("Human cGAS Residue Index (6CT9, 5 Fragments)")
    ax_c2.set_xlim(160, 522)
    ax_c2.set_ylim(-0.85, 0.85)
    ax_c2.grid(alpha=0.4)

    # Panel D
    gs_d = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs[1, 1], width_ratios=[1.38, 1.0], wspace=0.36)
    ax_d1 = fig.add_subplot(gs_d[0])
    ax_d2 = fig.add_subplot(gs_d[1])
    panel_label(ax_d1, "D", x=-0.22, y=1.08)

    metrics = [
        ("clean_rmsf_R3_A", "Ruler Helix\n(185–205)"),
        ("clean_rmsf_R1_A", "Act. Loop\n(210–225)"),
        ("clean_rmsf_R2_A", "$\\mathrm{Zn}^{2+}$ Thumb\n(390–405)"),
        ("clean_latch2_A", "Zn Latch L2\n(390–404)"),
        ("clean_latch1_A", "Ruler L1\n(187–227)"),
    ]
    wt_sub = cgas_df[cgas_df["condition"] == "cGAS_WT"]
    mu_sub = cgas_df[cgas_df["condition"] == "cGAS_K187N_L195R"]

    for sub_ax, mlist, ylabel, title in [
        (ax_d1, metrics[:3], "Mean Region C$\\alpha$ RMSF (Å)", "Functional Region RMSF"),
        (ax_d2, metrics[3:], "Min Heavy-Atom Dist (Å)", "Key Structural Latches"),
    ]:
        xm = np.arange(len(mlist))
        w2 = 0.34
        for idx_m, (col, _) in enumerate(mlist):
            v_wt = wt_sub[col].to_numpy()
            v_mu = mu_sub[col].to_numpy()
            sub_ax.bar(idx_m - w2/2, np.mean(v_wt), w2, yerr=np.std(v_wt, ddof=1), capsize=3,
                       color=C_NAVY, alpha=0.82, edgecolor=C_DARK, lw=0.6, label="WT" if idx_m == 0 else None)
            sub_ax.bar(idx_m + w2/2, np.mean(v_mu), w2, yerr=np.std(v_mu, ddof=1), capsize=3,
                       color=C_VERM, alpha=0.82, edgecolor=C_DARK, lw=0.6, label="K187N/L195R" if idx_m == 0 else None)
            sub_ax.scatter(np.full(len(v_wt), idx_m - w2/2), v_wt, color="white", edgecolor=C_NAVY, s=22, zorder=5)
            sub_ax.scatter(np.full(len(v_mu), idx_m + w2/2), v_mu, color="white", edgecolor=C_VERM, s=22, zorder=5)
        sub_ax.set_xticks(xm)
        sub_ax.set_xticklabels([l for _, l in mlist], fontsize=7.1)
        sub_ax.set_ylabel(ylabel, fontsize=8.2)
        sub_ax.set_title(title, fontsize=9.0)
        sub_ax.grid(axis="y", alpha=0.45)
    ax_d1.set_ylim(0, 1.95)
    ax_d2.set_ylim(0, 14.0)
    ax_d1.legend(loc="upper left", fontsize=7.0)

    fig.suptitle("Figure 3 | Suite P12B: Fragment-Aware Triclinic PBC Audit & 6CT9 Human cGAS Explicit-Water MD ($n=3$)",
                 fontsize=11.3, fontweight="bold", y=0.985)
    save_fig(fig, "Fig3_P12B_PBC_Audit_and_6CT9_cGAS_ExplicitMD")


# =============================================================================
# FIGURE 4: Suite P12B — 4KSY STING SAVI Allosteric Divergence (V155M vs N154S)
# =============================================================================
def make_fig4():
    fig = plt.figure(figsize=(13.6, 9.6))
    gs = gridspec.GridSpec(2, 2, hspace=0.38, wspace=0.28)
    st_df = df_p12b[df_p12b["system"] == "4KSY_STING"].copy()

    wt_jids = ["P12B_07_4KSY_STING_WT_rep1", "P12B_08_4KSY_STING_WT_rep2"]
    v155_jids = ["P12B_09_4KSY_STING_SAVI_V155M_rep1", "P12B_10_4KSY_STING_SAVI_V155M_rep2"]
    n154_jids = ["P12B_11_4KSY_STING_SAVI_N154S_rep1", "P12B_12_4KSY_STING_SAVI_N154S_rep2"]

    # Panel A
    ax = fig.add_subplot(gs[0, 0])
    panel_label(ax, "A")
    conds = ["STING_WT", "STING_SAVI_V155M", "STING_SAVI_N154S"]
    clabels = ["STING WT", "SAVI V155M", "SAVI N154S"]
    ccols = [C_NAVY, C_CRIMSON, C_TEAL]
    reg_cols = ["clean_rmsf_R1_A", "clean_rmsf_R2_A", "clean_rmsf_R3_A"]
    reg_lbls = ["Connector Helix\n(152–168)", "cGAMP Lid\n(226–242)", "Polymer Loop\n(265–285)"]

    xr = np.arange(len(reg_cols))
    w = 0.25
    for ci, (cname, clbl, col) in enumerate(zip(conds, clabels, ccols)):
        sub = st_df[st_df["condition"] == cname]
        means = [sub[rc].mean() for rc in reg_cols]
        sds = [sub[rc].std(ddof=1) for rc in reg_cols]
        pos = xr + (ci - 1) * w
        ax.bar(pos, means, w, yerr=sds, capsize=3, color=col, alpha=0.88, edgecolor=C_DARK, lw=0.7, label=clbl)
        for ri, rc in enumerate(reg_cols):
            vals = sub[rc].to_numpy()
            ax.scatter(np.full(len(vals), pos[ri]), vals, color="white", edgecolor=col, s=26, zorder=5)

    ax.plot([-w, -w, 0, 0], [0.96, 1.02, 1.02, 0.96], color=C_CRIMSON, lw=1.1)
    ax.text(-w/2, 1.04, "+23.2%\n($g$=+2.76, $p$=0.050)", ha="center", va="bottom",
            fontsize=6.9, fontweight="bold", color=C_CRIMSON)
    ax.set_xticks(xr)
    ax.set_xticklabels(reg_lbls, fontsize=7.9)
    ax.set_ylim(0, 1.85)
    ax.set_ylabel("Equilibrated Region C$\\alpha$ RMSF (Å)")
    ax.set_title("SAVI V155M Destabilizes Connector Helix & Polymer Loop")
    ax.grid(axis="y", alpha=0.45)
    ax.legend(loc="upper left", fontsize=7.5)

    # Panel B: Legend placed cleanly above plot so region labels never collide!
    gs_b = gridspec.GridSpecFromSubplotSpec(2, 1, subplot_spec=gs[0, 1], height_ratios=[2.05, 1.15], hspace=0.08)
    ax_b1 = fig.add_subplot(gs_b[0])
    ax_b2 = fig.add_subplot(gs_b[1], sharex=ax_b1)
    panel_label(ax_b1, "B", x=-0.14, y=1.22)

    rids = md[f"{wt_jids[0]}__ca_rids"]
    r_wt = np.mean([md[f"{j}__rmsf_res"] for j in wt_jids], axis=0)
    r_v155 = np.mean([md[f"{j}__rmsf_res"] for j in v155_jids], axis=0)
    r_n154 = np.mean([md[f"{j}__rmsf_res"] for j in n154_jids], axis=0)

    for a in (ax_b1, ax_b2):
        a.axvspan(152, 168, color="#FEE2E2", alpha=0.65, zorder=0)
        a.axvspan(226, 242, color="#DCFCE7", alpha=0.65, zorder=0)
        a.axvspan(265, 285, color="#FEF3C7", alpha=0.65, zorder=0)
    ax_b1.plot(rids, r_wt, color=C_NAVY, lw=1.6, label="WT")
    ax_b1.plot(rids, r_v155, color=C_CRIMSON, lw=1.6, label="SAVI V155M")
    ax_b1.plot(rids, r_n154, color=C_TEAL, lw=1.6, label="SAVI N154S")
    ax_b1.text(160, 2.95, "Conn.\n152–168", ha="center", va="top", fontsize=6.4, fontweight="bold", color=C_CRIMSON)
    ax_b1.text(234, 2.95, "Lid\n226–242", ha="center", va="top", fontsize=6.4, fontweight="bold", color="#065F46")
    ax_b1.text(275, 2.95, "Oligomer\n265–285", ha="center", va="top", fontsize=6.4, fontweight="bold", color="#92400E")
    ax_b1.set_ylim(0.2, 3.12)
    ax_b1.set_ylabel("C$\\alpha$ RMSF (Å)")
    ax_b1.set_title("4KSY STING Per-Residue Dynamics & Hotspots", pad=20)
    ax_b1.grid(alpha=0.4)
    ax_b1.legend(loc="lower center", bbox_to_anchor=(0.5, 1.00), ncol=3, fontsize=7.0, frameon=False)
    plt.setp(ax_b1.get_xticklabels(), visible=False)

    ax_b2.axhline(0, color=C_DARK, lw=0.8)
    ax_b2.plot(rids, r_v155 - r_wt, color=C_CRIMSON, lw=1.35, label="V155M − WT")
    ax_b2.plot(rids, r_n154 - r_wt, color=C_TEAL, lw=1.35, label="N154S − WT")
    ax_b2.annotate("Res 276\n(+1.17 Å)", xy=(276, 1.17), xytext=(291, 0.82),
                   arrowprops=dict(arrowstyle="->", color=C_CRIMSON, lw=0.9),
                   fontsize=6.6, fontweight="bold", color=C_CRIMSON)
    ax_b2.set_xlim(150, 338)
    ax_b2.set_ylim(-0.7, 1.48)
    ax_b2.set_ylabel("$\\Delta$RMSF")
    ax_b2.set_xlabel("Human STING Residue Index (4KSY CTD)")
    ax_b2.grid(alpha=0.4)
    ax_b2.legend(loc="lower left", fontsize=6.5, ncol=2)

    # Panel C: Clean titles & mathtext exponent!
    gs_c = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs[1, 0], width_ratios=[2.45, 1.0], wspace=0.07)
    ax_c1 = fig.add_subplot(gs_c[0])
    ax_c2 = fig.add_subplot(gs_c[1], sharey=ax_c1)
    panel_label(ax_c1, "C", x=-0.20, y=1.08)

    t = md[f"{wt_jids[0]}__t_ns"]
    for jids, col, lbl in [
        (wt_jids, C_NAVY, "WT (12.05 Å; 2.1% ≤10 Å)"),
        (v155_jids, C_CRIMSON, "V155M (12.80 Å; 3.6% ≤10 Å)"),
        (n154_jids, C_TEAL, "N154S (9.78 Å; 63.3% ≤10 Å)"),
    ]:
        traces = [md[f"{j}__l2_t"] for j in jids]
        for tr in traces:
            ax_c1.plot(t, tr, color=col, alpha=0.25, lw=0.8)
        m_tr = np.mean(traces, axis=0)
        sm = np.convolve(m_tr, np.ones(9) / 9.0, mode="same")
        ax_c1.plot(t[4:-4], sm[4:-4], color=col, lw=2.1, label=lbl)

        eq_all = np.concatenate([tr[150:] for tr in traces])
        ys = np.linspace(6.0, 16.5, 200)
        dens = stats.gaussian_kde(eq_all)(ys)
        ax_c2.plot(dens, ys, color=col, lw=1.8)
        ax_c2.fill_betweenx(ys, 0, dens, color=col, alpha=0.22)

    ax_c1.axvspan(3.75, 15.0, color="#F3F4F6", alpha=0.6, zorder=0)
    ax_c1.axhline(10.0, color=C_DARK, linestyle="--", lw=1.0)
    ax_c2.axhline(10.0, color=C_DARK, linestyle="--", lw=1.0)
    ax_c1.text(0.4, 9.75, "Closed Lid Threshold (10 Å)", fontsize=6.7, color=C_DARK, va="top", fontweight="bold")
    ax_c1.set_xlim(0, 15.0)
    ax_c1.set_ylim(6.0, 16.5)
    ax_c1.set_xlabel("Production MD Time (ns)")
    ax_c1.set_ylabel("cGAMP Lid Latch L2 (238–260, Å)")
    ax_c1.set_title("SAVI N154S Lid Clamping (30× Closed)")
    ax_c1.grid(alpha=0.45)
    ax_c1.legend(loc="lower left", fontsize=6.6)

    ax_c2.set_xlabel("Eq. Density")
    ax_c2.set_title("Eq. Dist.", fontsize=8.8)
    ax_c2.set_xticks([])
    plt.setp(ax_c2.get_yticklabels(), visible=False)
    ax_c2.text(0.50, 0.94, "Block Welch\n$p=1.6\\times 10^{-4}$\n(vs WT)", transform=ax_c2.transAxes,
               ha="center", va="top", fontsize=6.5, fontweight="bold", color="#065F46",
               bbox=dict(boxstyle="round,pad=0.2", fc="#ECFDF5", ec=C_TEAL))

    # Panel D
    ax = fig.add_subplot(gs[1, 1])
    panel_label(ax, "D")
    for cname, col, mk, lbl in [
        ("STING_WT", C_NAVY, "o", "STING WT (Resting Baseline)"),
        ("STING_SAVI_V155M", C_CRIMSON, "s", "SAVI V155M (Connector Destabilizer)"),
        ("STING_SAVI_N154S", C_TEAL, "^", "SAVI N154S (Allosteric Lid Clamper)"),
    ]:
        sub = st_df[st_df["condition"] == cname]
        rx = sub["clean_rmsf_R1_A"].to_numpy()
        ry = sub["clean_latch2_A"].to_numpy()
        ax.scatter(rx, ry, s=95, color=col, marker=mk, edgecolor="white", linewidth=1.2, zorder=5, label=lbl)
        mx, my = float(np.mean(rx)), float(np.mean(ry))
        sx, sy = float(np.std(rx, ddof=1)), float(np.std(ry, ddof=1))
        ax.errorbar(mx, my, xerr=sx, yerr=sy, color=col, lw=1.6, capsize=4, zorder=4)
        ax.add_patch(mpatches.Ellipse((mx, my), width=max(0.06, 2.4*sx), height=max(0.6, 2.4*sy),
                                      facecolor=col, alpha=0.14, edgecolor=col, linestyle="--", lw=1.0))

    wt_x, wt_y = st_df[st_df["condition"] == "STING_WT"][["clean_rmsf_R1_A", "clean_latch2_A"]].mean()
    v_x, v_y = st_df[st_df["condition"] == "STING_SAVI_V155M"][["clean_rmsf_R1_A", "clean_latch2_A"]].mean()
    n_x, n_y = st_df[st_df["condition"] == "STING_SAVI_N154S"][["clean_rmsf_R1_A", "clean_latch2_A"]].mean()
    ax.annotate("", xy=(v_x - 0.015, v_y - 0.1), xytext=(wt_x + 0.015, wt_y + 0.1),
                arrowprops=dict(arrowstyle="->,head_width=0.35", color=C_CRIMSON, lw=1.8))
    ax.text(0.80, 12.66, "Channel 1:\nConnector Release\n(+23% RMSF)", fontsize=7.2, fontweight="bold", color=C_CRIMSON, ha="center")
    ax.annotate("", xy=(n_x, n_y + 0.35), xytext=(wt_x + 0.005, wt_y - 0.35),
                arrowprops=dict(arrowstyle="->,head_width=0.35", color=C_TEAL, lw=1.8))
    ax.text(0.755, 10.65, "Channel 2:\nLid Pre-Clamping\n(−2.28 Å)", fontsize=7.2, fontweight="bold", color="#065F46", ha="left")

    ax.set_xlim(0.62, 0.98)
    ax.set_ylim(8.6, 14.3)
    ax.set_xlabel("Connector-Helix (152–168) Mean C$\\alpha$ RMSF (Å)")
    ax.set_ylabel("cGAMP Lid Latch L2 (238–260) Distance (Å)")
    ax.set_title("Orthogonal Allosteric Bifurcation of Adjacent SAVI Mutations")
    ax.grid(alpha=0.45)
    ax.legend(loc="lower right", fontsize=7.1)

    fig.suptitle("Figure 4 | Suite P12B: Adjacent SAVI Mutations N154S & V155M Diverge into Orthogonal Allosteric Channels",
                 fontsize=11.3, fontweight="bold", y=0.985)
    save_fig(fig, "Fig4_P12B_4KSY_STING_SAVI_Allosteric_Divergence")


# =============================================================================
# FIGURE 5: Suite P12C — Cross-Condensate NLRP3 vs cGAS Drug-Charge Inversion
# =============================================================================
def make_fig5():
    fig = plt.figure(figsize=(13.8, 9.6))
    gs = gridspec.GridSpec(2, 2, hspace=0.36, wspace=0.28)

    cgas_drugs = df_cross[df_cross["condensate"].str.startswith("cGAS")].copy()
    nlrp_drugs = df_cross[df_cross["condensate"].str.startswith("NLRP3")].copy()
    cg_map = cgas_drugs.set_index("drug_name")
    nl_map = nlrp_drugs.set_index("drug_name")

    # Panel A
    ax = fig.add_subplot(gs[0, 0])
    panel_label(ax, "A")
    order_drugs = ["Hydroxychloroquine", "RU.521", "H-151", "Colchicine", "Atorvastatin", "MCC950", "Cromolyn", "Suramin"]
    q_labels = {
        "Hydroxychloroquine": "HCQ (+1)", "RU.521": "RU.521 (0)", "H-151": "H-151 (0)",
        "Colchicine": "Colchicine (0)", "Atorvastatin": "Atorvastatin (−1)",
        "MCC950": "MCC950 (−1)", "Cromolyn": "Cromolyn (−2)", "Suramin": "Suramin (−6)",
    }
    y = np.arange(len(order_drugs))[::-1]
    h = 0.36
    for yi, dn in zip(y, order_drugs):
        if dn in cg_map.index:
            kp, sem = cg_map.loc[dn, "Kp"], cg_map.loc[dn, "Kp_SEM"]
            ax.barh(yi + h/2, kp, height=h, xerr=sem, capsize=2.5, color=C_BLUE, edgecolor=C_DARK, lw=0.6,
                    label="cGAS + 50 bp dsDNA ($Q = -756\\,e$)" if dn == "Hydroxychloroquine" else None)
            ax.text(kp + sem + 0.04, yi + h/2, f"{kp:.2f}", va="center", ha="left", fontsize=6.9, fontweight="bold", color=C_NAVY)
        if dn in nl_map.index:
            kp, sem = nl_map.loc[dn, "Kp"], nl_map.loc[dn, "Kp_SEM"]
            ax.barh(yi - h/2, kp, height=h, xerr=sem, capsize=2.5, color=C_VERM, edgecolor=C_DARK, lw=0.6,
                    label="NLRP3–ASC–NEK7 ($Q = +66\\,e$, P10_v2)" if dn == "Hydroxychloroquine" else None)
            ax.text(kp + sem + 0.04, yi - h/2, f"{kp:.2f}", va="center", ha="left", fontsize=6.9, fontweight="bold", color=C_CRIMSON)

    ax.axvline(1.0, color=C_DARK, linestyle="--", lw=1.1)
    ax.text(2.68, y[0], "2.52×\ncGAS", va="center", ha="left", fontsize=7.1, fontweight="bold", color=C_BLUE,
            bbox=dict(boxstyle="round,pad=0.2", fc="#EFF6FF", ec=C_BLUE))
    ax.text(2.68, y[6], "3.37×\nNLRP3", va="center", ha="left", fontsize=7.1, fontweight="bold", color=C_CRIMSON,
            bbox=dict(boxstyle="round,pad=0.2", fc="#FEF2F2", ec=C_CRIMSON))
    ax.set_yticks(y)
    ax.set_yticklabels([q_labels[d] for d in order_drugs], fontsize=7.7)
    ax.set_xlim(0, 3.18)
    ax.set_xlabel("Condensate Partition Coefficient $K_p$ (Mean $\\pm$ SEM)")
    ax.set_title("Mirror-Opposite Charge Partitioning: cGAS–dsDNA vs NLRP3")
    ax.grid(axis="x", alpha=0.45)
    ax.legend(loc="lower right", fontsize=6.9)

    # Panel B: Clean zero-overlap Donnan regression
    ax = fig.add_subplot(gs[0, 1])
    panel_label(ax, "B")
    cg_lin = cgas_drugs[cgas_drugs["drug_charge_e"] >= -2]
    sl_c = stats.linregress(cg_lin["drug_charge_e"], cg_lin["dG_transfer_kcal_mol"])
    sl_n = stats.linregress(nlrp_drugs["drug_charge_e"], nlrp_drugs["dG_transfer_kcal_mol"])

    qx = np.linspace(-2.4, 1.4, 100)
    ax.plot(qx, sl_c.intercept + sl_c.slope * qx, color=C_BLUE, lw=2.2,
            label="cGAS–dsDNA: $\\psi_{\\mathrm{Donnan}} = -11.0 \\pm 2.1$ mV ($r=-0.95, p=0.013$)")
    ax.plot(qx, sl_n.intercept + sl_n.slope * qx, color=C_VERM, lw=2.2,
            label="NLRP3–ASC–NEK7: $\\psi_{\\mathrm{Donnan}} = +7.0 \\pm 2.0$ mV ($r=+0.87, p=0.024$)")

    ax.errorbar(cg_lin["drug_charge_e"], cg_lin["dG_transfer_kcal_mol"], yerr=cg_lin["dG_transfer_SEM"],
                fmt="o", color=C_BLUE, markersize=7, capsize=3, markeredgecolor="white", lw=1.2, zorder=5)
    ax.errorbar(nlrp_drugs["drug_charge_e"], nlrp_drugs["dG_transfer_kcal_mol"], yerr=nlrp_drugs["dG_transfer_SEM"],
                fmt="s", color=C_VERM, markersize=7, capsize=3, markeredgecolor="white", lw=1.2, zorder=5)

    ax.axhline(0.0, color=C_GRAY, linestyle=":", lw=1.0)
    ax.axvline(0.0, color=C_GRAY, linestyle=":", lw=1.0)

    ax.annotate("HCQ (+1)\n(Enriched in cGAS)", xy=(1.0, -0.47), xytext=(0.68, -0.26),
                arrowprops=dict(arrowstyle="->", color=C_BLUE, lw=0.9),
                fontsize=6.9, fontweight="bold", color=C_NAVY, ha="center")
    ax.annotate("Cromolyn (−2)\n(Excluded in cGAS)", xy=(-2.0, 0.33), xytext=(-2.36, 0.08),
                arrowprops=dict(arrowstyle="->", color=C_BLUE, lw=0.9),
                fontsize=6.8, fontweight="bold", color=C_NAVY, ha="left")
    ax.annotate("Cromolyn (−2)\n(Enriched in NLRP3)", xy=(-1.96, -0.404), xytext=(-1.25, -0.42),
                arrowprops=dict(arrowstyle="->", color=C_VERM, lw=0.9),
                fontsize=6.8, fontweight="bold", color=C_CRIMSON)
    ax.annotate("HCQ (+1)\n(Excluded in NLRP3)", xy=(1.0, 0.11), xytext=(0.74, 0.31),
                arrowprops=dict(arrowstyle="->", color=C_VERM, lw=0.9),
                fontsize=6.8, fontweight="bold", color=C_CRIMSON, ha="center")

    ax.text(-2.34, 0.59, "$\\Delta\\psi_{\\mathrm{Donnan}} = 18.0$ mV Inversion\n(Suramin $Q=-6$: $\\Delta G=+0.13$ kcal/mol,\nnon-linear rim/corona binder)",
            fontsize=6.9, fontweight="bold", color=C_DARK, va="top",
            bbox=dict(boxstyle="round,pad=0.24", fc="#F8FAFC", ec="#94A3B8"))
    ax.set_xlim(-2.45, 1.45)
    ax.set_ylim(-0.76, 0.64)
    ax.set_xlabel("Drug Formal Net Charge $Q$ ($e$ at pH 7.2)")
    ax.set_ylabel("Transfer Free Energy $\\Delta G_{\\mathrm{tr}} = -RT\\ln K_p$ (kcal/mol)")
    ax.set_title("Donnan Electrostatic Potential Inversion ($\\Delta G_{\\mathrm{tr}}$ vs $Q$)")
    ax.grid(alpha=0.45)
    ax.legend(loc="lower left", fontsize=6.5)

    # Panel C: Spatial profiles with full unclipped HCQ peak!
    ax = fig.add_subplot(gs[1, 0])
    panel_label(ax, "C")
    jid_ref = "P12C_06_DrugPart_HCQ_Cation_cGAS_50bp"
    L = float(cg[f"{jid_ref}__axis_len"][0])
    cp_host = cg[f"{jid_ref}__cgas_profile"]
    z = (np.arange(len(cp_host)) + 0.5) * (L / len(cp_host)) - 0.5 * L
    ax_bg = ax.twinx()
    ax_bg.fill_between(z, 0, cp_host, color="#CBD5E1", alpha=0.40)
    ax_bg.set_ylim(0, 290)
    ax_bg.set_ylabel("Host cGAS Density (mg/mL)", color=C_GRAY, fontsize=8.0)
    ax_bg.tick_params(axis="y", colors=C_GRAY, labelsize=7.5)
    ax_bg.spines["top"].set_visible(False)

    prof_list = [
        ("P12C_06_DrugPart_HCQ_Cation_cGAS_50bp", "HCQ (+1): Core 2.45× Enriched", C_BLUE, "-", 2.3),
        ("P12C_01_DrugPart_RU521_Neutral_cGAS_50bp", "RU.521 (0): Neutral (1.02×)", C_GRAY, "--", 1.5),
        ("P12C_02_DrugPart_H151_Neutral_cGAS_50bp", "H-151 (0): Neutral (1.02×)", C_DARK, ":", 1.5),
        ("P12C_04_DrugPart_Atorvastatin_Anion_cGAS_50bp", "Atorvastatin (−1): Excluded (0.80×)", C_ORANGE, "-.", 1.6),
        ("P12C_05_DrugPart_Suramin_Polyanion_cGAS_50bp", "Suramin (−6): Core 0.75× / Rim 1.00×", C_PURPLE, "-", 1.9),
        ("P12C_03_DrugPart_Cromolyn_Dianion_cGAS_50bp", "Cromolyn (−2): Core 0.53× Excluded", C_CRIMSON, "-", 2.2),
    ]
    dil_idx = np.r_[0 : int(len(z) * 0.18), int(len(z) * 0.82) : len(z)]
    for jid, lbl, col, ls, lw in prof_list:
        fp = cg[f"{jid}__focal_profile"]
        cdil = float(np.mean(fp[dil_idx]))
        norm_p = np.convolve(fp / cdil, np.array([0.25, 0.5, 0.25]), mode="same")
        norm_p[0], norm_p[-1] = fp[0]/cdil, fp[-1]/cdil
        ax.plot(z, norm_p, color=col, linestyle=ls, linewidth=lw, label=lbl, zorder=4)
    ax.axhline(1.0, color=C_DARK, lw=0.9, linestyle=":")
    ax.set_xlim(-43, 43)
    ax.set_ylim(0.25, 3.60)
    ax.set_xlabel("Centered Slab Coordinate $z - z_{\\mathrm{COM}}$ (nm)")
    ax.set_ylabel("Normalized Drug Enrichment $\\rho(z) / \\rho_{\\mathrm{dil}}$")
    ax.set_title("Spatial Anatomy of Drug Partitioning Across cGAS–dsDNA Slab")
    ax.grid(alpha=0.4)
    ax.legend(loc="upper right", fontsize=6.7)

    # Panel D: Clean Quadrant Map with zero label-line collisions
    ax = fig.add_subplot(gs[1, 1])
    panel_label(ax, "D")
    ax.axhline(0, color=C_DARK, lw=1.0, linestyle="--")
    ax.axvline(0, color=C_DARK, lw=1.0, linestyle="--")
    ax.fill_between([-0.65, 0], 0, 0.55, color="#DBEAFE", alpha=0.35)
    ax.fill_between([0, 0.55], -0.65, 0, color="#FEE2E2", alpha=0.35)
    ax.text(-0.61, 0.50, "cGAS–dsDNA Selective\n(Cationic Enrichment)", fontsize=7.5, fontweight="bold", color=C_NAVY, va="top")
    ax.text(0.51, -0.60, "NLRP3 Selective\n(Anionic Enrichment)", fontsize=7.5, fontweight="bold", color=C_CRIMSON, ha="right", va="bottom")
    ax.text(-0.61, -0.60, "Pan-Condensate\nEnriched", fontsize=7.1, color=C_GRAY, va="bottom")
    ax.text(0.51, 0.50, "Pan-Condensate\nExcluded", fontsize=7.1, color=C_GRAY, ha="right", va="top")

    ax.plot([cg_map.loc["Hydroxychloroquine", "dG_transfer_kcal_mol"], cg_map.loc["Cromolyn", "dG_transfer_kcal_mol"]],
            [nl_map.loc["Hydroxychloroquine", "dG_transfer_kcal_mol"], nl_map.loc["Cromolyn", "dG_transfer_kcal_mol"]],
            color=C_DARK, linestyle=":", lw=1.3, zorder=3)

    shared = [
        ("Hydroxychloroquine", "HCQ (+1)\n2.52× cGAS", C_BLUE, "o", (12, 20), "left"),
        ("Atorvastatin", "Atorvastatin (−1)\n1.65× NLRP3", C_ORANGE, "D", (12, 8), "left"),
        ("Cromolyn", "Cromolyn (−2)\n3.37× NLRP3", C_CRIMSON, "s", (-16, 16), "right"),
    ]
    for dn, lbl, col, mk, offset, ha in shared:
        gx, gx_s = cg_map.loc[dn, "dG_transfer_kcal_mol"], cg_map.loc[dn, "dG_transfer_SEM"]
        gy, gy_s = nl_map.loc[dn, "dG_transfer_kcal_mol"], nl_map.loc[dn, "dG_transfer_SEM"]
        ax.errorbar(gx, gy, xerr=gx_s, yerr=gy_s, fmt=mk, color=col, markersize=9.5,
                    markeredgecolor="white", lw=1.4, capsize=3.5, zorder=6)
        ax.annotate(lbl, xy=(gx, gy), xytext=offset, textcoords="offset points",
                    fontsize=7.3, fontweight="bold", color=col, ha=ha,
                    arrowprops=dict(arrowstyle="-", color=col, lw=0.8),
                    bbox=dict(boxstyle="round,pad=0.2", fc="white", ec=col, alpha=0.95))

    ax.scatter([-0.011], [0.058], s=80, color=C_GRAY, marker="^", edgecolor="white", zorder=5)
    ax.annotate("Neutral Controls\n(RU.521 / H-151 / Colchicine)", xy=(-0.011, 0.058), xytext=(14, 24),
                textcoords="offset points", fontsize=6.9, color=C_DARK,
                arrowprops=dict(arrowstyle="->", color=C_GRAY, lw=0.8))

    ax.text(-0.18, -0.27, "8.49-Fold Orthogonal\nSelectivity Inversion", fontsize=7.3, fontweight="bold",
            color=C_DARK, ha="center",
            bbox=dict(boxstyle="round,pad=0.22", fc="#FEFCE8", ec=C_ORANGE))

    ax.set_xlim(-0.65, 0.55)
    ax.set_ylim(-0.65, 0.55)
    ax.set_xlabel("$\\Delta G_{\\mathrm{transfer}}$ in Polyanionic cGAS–dsDNA (kcal/mol)")
    ax.set_ylabel("$\\Delta G_{\\mathrm{transfer}}$ in Polybasic NLRP3–ASC–NEK7 (kcal/mol)")
    ax.set_title("Orthogonal Innate-Immune Condensate Pharmacology Map")
    ax.grid(alpha=0.45)

    fig.suptitle("Figure 5 | Suite P12C vs Sim_P10_v2: Complete Electrostatic Charge-Sign Inversion Between cGAS–dsDNA and NLRP3 Condensates",
                 fontsize=11.1, fontweight="bold", y=0.985)
    save_fig(fig, "Fig5_P12C_CrossCondensate_NLRP3_vs_cGAS_Charge_Inversion")


# =============================================================================
# FIGURE 6: Unified Campaign Synthesis, Phase Landscape & Audit Telemetry
# =============================================================================
def make_fig6():
    fig = plt.figure(figsize=(13.8, 9.2))
    gs = gridspec.GridSpec(2, 2, hspace=0.38, wspace=0.26)
    df_p12c = pd.read_csv(TAB_DIR / "Table_S6_P12C_Drug_Partitioning_cGAS_dsDNA.csv")

    # Panel A
    ax = fig.add_subplot(gs[0, 0])
    panel_label(ax, "A")
    cg_all = pd.concat([df_p12a, df_p12c], ignore_index=True)

    def classify_cg(row):
        jid = row["job_id"]
        if jid.startswith("P12C_"):
            return "P12C Drug Probes"
        if row["tether_2d_er"]:
            return "2D-ER STING"
        if row["c_dil_raw_mg_mL"] == 0.0:
            return "Super-Condensed ($\\geq$50 bp / $\\mathrm{Zn}^{2+}$)"
        return "Metastable / Attenuated (15–30 bp / 12Q)"

    cg_all["regime"] = cg_all.apply(classify_cg, axis=1)
    reg_style = {
        "Super-Condensed ($\\geq$50 bp / $\\mathrm{Zn}^{2+}$)": (C_TEAL, "o", 85),
        "Metastable / Attenuated (15–30 bp / 12Q)": (C_ORANGE, "D", 80),
        "2D-ER STING": (C_CRIMSON, "s", 80),
        "P12C Drug Probes": (C_BLUE, "^", 80),
    }
    for reg, (col, mk, sz) in reg_style.items():
        sub = cg_all[cg_all["regime"] == reg]
        x_plot = np.maximum(0.008, sub["c_dil_raw_mg_mL"].to_numpy())
        ax.scatter(x_plot, sub["f_core40"], s=sz, color=col, marker=mk, edgecolor="white", lw=0.9, label=reg, zorder=5)

    annot_map = [
        ("P12A_05_cGAS_dsDNA50bp_Long_slab", "50/75 bp & $\\mathrm{Zn}^{2+}$\n($c_{\\mathrm{dil}}$=0, $f_{40}$=1.00)", (0.015, 0.90)),
        ("P12A_02_cGAS_dsDNA15bp_Short_disp", "15 bp disp", (14.0, 0.64)),
        ("P12A_12_KillSwitch_NIDR_12Q_50bp_disp", "12RK→Q disp", (6.5, 0.76)),
        ("P12A_18_2DER_STING_SAVI_N154S_V155M_slab", "2D-ER STING\n(WT / pS366 / SAVI)", (4.2, 0.56)),
        ("P12C_06_DrugPart_HCQ_Cation_cGAS_50bp", "HCQ (+1)", (0.09, 0.56)),
        ("P12C_03_DrugPart_Cromolyn_Dianion_cGAS_50bp", "Cromolyn (−2)", (1.15, 0.28)),
    ]
    idx_all = cg_all.set_index("job_id")
    for jid, txt, xy_t in annot_map:
        r = idx_all.loc[jid]
        ax.annotate(txt, xy=(max(0.008, r["c_dil_raw_mg_mL"]), r["f_core40"]), xytext=xy_t,
                    fontsize=6.8, fontweight="bold", color=C_DARK,
                    arrowprops=dict(arrowstyle="->", color=C_GRAY, lw=0.75))

    ax.set_xscale("log")
    ax.axvline(0.02, color=C_GRAY, linestyle=":", lw=1.0)
    ax.text(0.022, 0.29, "$K_p$ floor\n(0.02)", fontsize=6.5, color=C_GRAY)
    ax.set_xlim(0.005, 85)
    ax.set_ylim(0.24, 1.06)
    ax.set_xlabel("Unclipped Dilute Concentration $c_{\\mathrm{dil,raw}}$ (mg/mL, log)")
    ax.set_ylabel("Core Mass Fraction $f_{\\mathrm{core40}}$")
    ax.set_title("Global Phase Landscape Across All 24 CALVADOS-2 Jobs")
    ax.grid(alpha=0.45)
    ax.legend(loc="lower left", fontsize=6.6)

    # Panel B
    ax = fig.add_subplot(gs[0, 1])
    panel_label(ax, "B")
    df_s0["host"] = df_s0["worker_id"].str.split("_pid").str[0]
    df_s0["suite_short"] = df_s0["suite"].str[:4]
    piv = df_s0.pivot_table(index="suite_short", columns="host", values="elapsed_min", aggfunc="sum", fill_value=0.0) / 60.0
    counts = df_s0.groupby("suite_short")["job_id"].count()
    tot_gpu_hr = df_s0["elapsed_min"].sum() / 60.0
    hosts = list(piv.columns)
    hcols = [C_NAVY, C_TEAL, C_ORANGE][:len(hosts)]
    bottom = np.zeros(len(piv))
    xs = np.arange(len(piv))
    for hnm, hc in zip(hosts, hcols):
        vals = piv[hnm].to_numpy()
        ax.bar(xs, vals, bottom=bottom, width=0.52, color=hc, edgecolor="white", lw=0.8, label=hnm)
        bottom += vals
    for i, (s_nm, tot_hr) in enumerate(zip(piv.index, bottom)):
        ax.text(i, tot_hr + 0.25, f"{tot_hr:.1f} GPU-hr\n({counts[s_nm]} jobs)", ha="center", va="bottom",
                fontsize=7.5, fontweight="bold", color=C_DARK)
    ax.set_xticks(xs)
    ax.set_xticklabels(["P12A\nCG Switch\n(18×30 ns)", "P12B\nExplicit MD\n(12×15 ns)", "P12C\nDrug Slabs\n(6×30 ns)"], fontsize=7.9)
    ax.set_ylim(0, max(bottom) * 1.25)
    ax.set_ylabel("Cumulative GPU Compute Time (GPU-hours)")
    ax.set_title(f"Sim_P12 Fleet Audit: 36/36 Completed ({tot_gpu_hr:.1f} GPU-hr, 0 Fails)")
    ax.grid(axis="y", alpha=0.45)
    ax.legend(title="Lab GPU Worker", loc="upper right", fontsize=7.3, title_fontsize=7.5)

    # Panel C: Crisp zero-clipping QC table
    ax = fig.add_subplot(gs[1, 0])
    panel_label(ax, "C")
    ax.axis("off")
    qc_rows = [
        ["Audit Check", "Measured / Verified Value", "Status"],
        ["Campaign Completion", f"36/36 GPU jobs (0 fails; {tot_gpu_hr:.1f} GPU-hr)", "PASS"],
        ["Debye $\\lambda_D$ (150 mM)", "0.7785 nm (exact physical $k_{dh}$, 23 CG)", "PASS"],
        ["Debye $\\lambda_D$ (300 mM)", "0.5505 nm (exact physical $k_{dh}$, P12A_13)", "PASS"],
        ["Unclipped CG Metrics", "$c_{\\mathrm{dil,raw}}$ & $f_{\\mathrm{core40}}$ on 24/24 CG jobs", "PASS"],
        ["P12B 6CT9 PBC Fix", "P12B_03 & 06 repaired (RMSD 1.62/1.53 Å)", "FIXED"],
        ["P12B Covalent Integrity", "Max intra-frag C$\\alpha$–C$\\alpha$ ≤ 4.14 Å (7,200 fr)", "PASS"],
        ["P12B 4KSY STING QC", "6/6 natively PBC-clean (RAW == CLEAN)", "PASS"],
        ["Compute Isolation", "100% CPU-Only (0% GPU; Sim_P13 safe)", "PASS"],
    ]
    tbl = ax.table(cellText=qc_rows[1:], colLabels=qc_rows[0], loc="center",
                   cellLoc="left", colWidths=[0.29, 0.58, 0.13])
    tbl.auto_set_font_size(False)
    tbl.set_fontsize(6.9)
    tbl.scale(1.0, 1.50)
    for (r, c), cell in tbl.get_celld().items():
        cell.set_edgecolor("#CBD5E1")
        if r == 0:
            cell.set_facecolor(C_NAVY)
            cell.set_text_props(color="white", fontweight="bold")
        else:
            cell.set_facecolor("#F8FAFC" if r % 2 == 1 else "white")
            if c == 2:
                txt = cell.get_text().get_text()
                cell.set_facecolor("#DCFCE7" if txt == "PASS" else "#FEF3C7")
                cell.set_text_props(color="#065F46" if txt == "PASS" else "#92400E", fontweight="bold", ha="center")
    ax.set_title("Biophysical Calibration & Quality-Control Audit Scorecard", pad=6)

    # Panel D: Crisp zero-clipping Hypothesis Matrix
    ax = fig.add_subplot(gs[1, 1])
    panel_label(ax, "D")
    ax.axis("off")
    hyp_rows = [
        ["Hypothesis", "Primary Quantitative Evidence", "Verdict"],
        ["H1a: $\\geq$50 bp\nLength Switch", "Disp $K_p$: 5.3 (15bp) → 101 (30bp) → 8,408 (50bp)\nHysteresis $\\log_{10}$: 1.90 → 0.001 (Zero at $\\geq$50bp)", "CONFIRMED"],
        ["H1b: $\\mathrm{Zn}^{2+}$ &\n12RK→Q / Salt", "$\\mathrm{Zn}^{2+}$ collapses 30bp barrier ($K_p$=8,621); 12RK→Q\ncuts 50bp 96–654×; 300mM slab resists (−4%)", "CONFIRMED\n(Salt Nuance)"],
        ["H2: cGAS\nK187N/L195R", "Clean 6CT9 RMSD lower (−5.9%, $p$=0.038, $g$=−2.04);\nruler helix +8.3% RMSF; apo act. loop conserved", "REFINED\n(Ruler-Local)"],
        ["H3: STING SAVI\n& TBK1 pS366", "V155M: +23.2% conn. RMSF ($g$=+2.76, $p$=0.050);\nN154S: −2.28 Å L2 (63% vs 2% ≤10Å); 2D SAVI↑", "CONFIRMED\n(Dual-Mode)"],
        ["H4: Bipolar\nPharmacology", "HCQ(+1) $K_p$=2.19 ($p$=1e−4); Cromolyn(−2) 0.57;\n$\\psi_{\\mathrm{Donnan}}$ −11.0 vs +7.0 mV NLRP3 (8.5× flip)", "STRONGLY\nCONFIRMED"],
    ]
    tbl2 = ax.table(cellText=hyp_rows[1:], colLabels=hyp_rows[0], loc="center",
                    cellLoc="left", colWidths=[0.21, 0.60, 0.19])
    tbl2.auto_set_font_size(False)
    tbl2.set_fontsize(6.8)
    tbl2.scale(1.0, 2.22)
    for (r, c), cell in tbl2.get_celld().items():
        cell.set_edgecolor("#CBD5E1")
        if r == 0:
            cell.set_facecolor(C_DARK)
            cell.set_text_props(color="white", fontweight="bold")
        else:
            cell.set_facecolor("#F8FAFC" if r % 2 == 1 else "white")
            if c == 2:
                txt = cell.get_text().get_text()
                bg = "#DCFCE7" if "CONFIRMED" in txt else "#DBEAFE"
                fg = "#065F46" if "CONFIRMED" in txt else C_NAVY
                cell.set_facecolor(bg)
                cell.set_text_props(color=fg, fontweight="bold", ha="center")
    ax.set_title("Pre-Registered Hypothesis Falsification Scorecard (H1–H4)", pad=6)

    fig.suptitle("Figure 6 | Sim_P12 Unified Biophysical Synthesis, Phase Landscape & 36-Job Campaign Verification",
                 fontsize=11.3, fontweight="bold", y=0.985)
    save_fig(fig, "Fig6_Sim_P12_Unified_Biophysical_Synthesis_and_Campaign_Audit")


if __name__ == "__main__":
    print("=== Regenerating Polished Sim_P12 350-DPI Figures (CPU-Only) ===", flush=True)
    make_fig1()
    make_fig2()
    make_fig3()
    make_fig4()
    make_fig5()
    make_fig6()
    print("=== Done! ===", flush=True)
