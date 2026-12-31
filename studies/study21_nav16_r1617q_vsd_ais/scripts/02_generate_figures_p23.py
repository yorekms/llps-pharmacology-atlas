#!/usr/bin/env python3
"""
02_generate_figures_p23.py
Generates 6 Publication-Grade 350-DPI Multi-Panel Figures (PNG + PDF) for Sim_P23:
Human Nav1.6 (SCN8A 8FHD) DIV S4 Epilepsy p.R1617Q & Bioelectric AIS Condensate-Gating Coupling Atlas.

Strictly CPU-only: CUDA_VISIBLE_DEVICES="" enforced before imports.
"""
from __future__ import annotations

import os
os.environ["CUDA_VISIBLE_DEVICES"] = ""

import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

OUT_ROOT = Path(r"Z:\Matt\Sim_P23_Nav16_R1617Q_Analysis_Results")
TBL_DIR = OUT_ROOT / "tables"
FIG_DIR = OUT_ROOT / "figures"
CACHE_NPZ = OUT_ROOT / "cache" / "p23_analysis_cache.npz"

# Use DejaVu Sans first so 100% of Greek, math, and Unicode glyphs render natively with zero missing boxes
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial"],
    "mathtext.fontset": "dejavusans",
    "font.size": 9.3,
    "axes.titlesize": 10.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.5,
    "axes.labelweight": "bold",
    "xtick.labelsize": 8.4,
    "ytick.labelsize": 8.4,
    "legend.fontsize": 7.9,
    "axes.linewidth": 1.05,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "savefig.dpi": 350,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

# Okabe-Ito colorblind-safe palette
C_NAVY = "#1B365D"
C_BLUE = "#0072B2"
C_SKY = "#56B4E9"
C_TEAL = "#009E73"
C_VERM = "#D55E00"
C_ORANGE = "#E69F00"
C_PURPLE = "#CC79A7"
C_SLATE = "#5A6577"
C_RED = "#C0392B"


def save_fig(fig: plt.Figure, stem: str) -> None:
    png_p = FIG_DIR / f"{stem}.png"
    pdf_p = FIG_DIR / f"{stem}.pdf"
    fig.savefig(png_p, dpi=350, bbox_inches="tight", facecolor="white")
    fig.savefig(pdf_p, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"  [Saved] {png_p.name} + .pdf")


def panel_tag(ax: plt.Axes, letter: str, x: float = -0.10, y: float = 1.08) -> None:
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=13.2, fontweight="bold", color=C_NAVY, va="top", ha="left")


def main() -> None:
    df_rep = pd.read_csv(TBL_DIR / "Table2_P23B_AllAtom_8FHD_VSD_PerReplicate_Audit.csv")
    df_grp = pd.read_csv(TBL_DIR / "Table3_P23B_2x3_Genotype_x_Condensate_Group_Stats.csv")
    df_p23a = pd.read_csv(TBL_DIR / "Table5_P23A_AIS_Membrane_Wetting_and_Donnan_Audit.csv")
    df_p23c = pd.read_csv(TBL_DIR / "Table6_P23C_AIS_Epilepsy_Drug_Partitioning_DeltaG.csv")

    cache = np.load(CACHE_NPZ, allow_pickle=True)
    p23b_cache: dict = cache["p23b_cache"][0]
    cg_cache: dict = cache["cg_cache"][0]

    cond_order = ["bare", "anionic", "cationic"]
    cond_labels = ["Bare VSD\n(0e Ctrl)", "Anionic Battery\n(−40e Condensate)", "Cationic Battery\n(+40e Condensate)"]

    # =========================================================================
    # FIGURE 1: HEADLINE 2x3 GENOTYPE x CONDENSATE DIV S4 GATING DISCOVERY
    # =========================================================================
    fig, axes = plt.subplots(2, 2, figsize=(14.2, 10.2))
    fig.subplots_adjust(hspace=0.38, wspace=0.28, top=0.90)
    fig.suptitle(
        "Sim_P23 Headline Discovery: Human Nav1.6 (8FHD) DIV S4 Couples Strongly to Anionic\n"
        "Condensate Batteries (+3.40 Å Cζ / +4.02 Å Cα Stroke), Broken & Inverted by Epilepsy p.R1617Q",
        fontsize=12.6, fontweight="bold", color=C_NAVY, y=0.975,
    )

    # Panel A: 2x3 Grouped Bar + Replicate Dots
    ax = axes[0, 0]
    panel_tag(ax, "A")
    x = np.arange(3)
    w = 0.34
    for geno, col, off in [("WT", C_BLUE, -w / 2), ("R1617Q", C_VERM, +w / 2)]:
        means, sems, r1s, r2s = [], [], [], []
        for c in cond_order:
            row = df_grp[(df_grp["genotype"] == geno) & (df_grp["condensate_type"] == c)].iloc[0]
            means.append(row["s4_cz5_vs_f1561_A_mean"])
            sems.append(row["s4_cz5_vs_f1561_A_sem"])
            r1s.append(row["s4_cz5_vs_f1561_A_rep1"])
            r2s.append(row["s4_cz5_vs_f1561_A_rep2"])
        ax.bar(x + off, means, width=w, color=col, alpha=0.84, edgecolor="#1E293B", linewidth=1.0,
               label=f"Nav1.6 {geno} (5-locus Cζ/Cδ)")
        ax.errorbar(x + off, means, yerr=sems, fmt="none", ecolor="#111827", elinewidth=1.3, capsize=4, zorder=5)
        ax.scatter(x + off - 0.055, r1s, color="white", edgecolor="#111827", s=32, zorder=6, linewidth=1.05)
        ax.scatter(x + off + 0.055, r2s, color="#FDE68A", edgecolor="#111827", s=32, zorder=6, linewidth=1.05)
        for xi, mv, sv, r1v, r2v in zip(x + off, means, sems, r1s, r2s):
            low_pt = min(mv - sv, r1v, r2v)
            ax.text(xi, low_pt - 0.32, f"{mv:.2f} Å", ha="center", va="top",
                    fontsize=7.8, fontweight="bold", color="#111827")

    ax.axhline(0.0, color=C_SLATE, linestyle="--", linewidth=0.9)
    ax.set_xticks(x)
    ax.set_xticklabels(cond_labels)
    ax.set_ylabel("DIV S4 vs. F1561 Plug Δz (Å)\n[Negative = Extracellular / UP; + = Inward]")
    ax.set_ylim(-11.6, 3.15)
    ax.set_title("2×3 Factorial DIV S4 Displacement vs. F1561 Plug")
    ax.annotate("", xy=(0 - w/2, 0.35), xytext=(1 - w/2, 0.35), arrowprops=dict(arrowstyle="<->", color=C_BLUE, lw=1.5))
    ax.text(0.5 - w/2, 0.52, "WT +3.40 Å inward* (p=0.047*; Cα +4.02 Å p=0.031*)",
            ha="center", va="bottom", fontsize=7.3, color=C_BLUE, fontweight="bold")
    ax.text(1.18, 2.95, "2×2 Genotype × Condensate Interaction:\nΔΔz = +4.63 Å (p = 0.0056**; Cα +5.02 Å p = 0.0036**)",
            ha="center", va="top", fontsize=7.5, fontweight="bold", color=C_NAVY,
            bbox=dict(boxstyle="round,pad=0.28", facecolor="#FEF3C7", edgecolor=C_ORANGE, lw=1.0))
    ax.legend(loc="lower left", frameon=True, facecolor="white", framealpha=0.94)

    # Panel B: Full 0-25 ns Time-Resolved Trajectories
    ax = axes[0, 1]
    panel_tag(ax, "B")
    cond_styles = [
        ("WT", "bare", C_SLATE, "-", "WT Bare (−7.99 Å)"),
        ("WT", "anionic", C_BLUE, "-", "WT + Anionic −40e (−4.59 Å)"),
        ("WT", "cationic", C_TEAL, "--", "WT + Cationic +40e (−7.71 Å)"),
        ("R1617Q", "bare", C_ORANGE, "-", "R1617Q Bare (−5.74 Å)"),
        ("R1617Q", "anionic", C_VERM, "-", "R1617Q + Anionic −40e (−6.97 Å)"),
        ("R1617Q", "cationic", C_PURPLE, "--", "R1617Q + Cationic +40e (−7.51 Å)"),
    ]
    ax.axvspan(12.5, 25.0, color="#F1F5F9", alpha=0.85, zorder=0, label="Equilibrated Window (12.5–25 ns)")
    for geno, cond, col, ls, lbl in cond_styles:
        jids = df_rep[(df_rep["genotype"] == geno) & (df_rep["condensate_type"] == cond)]["job_id"].tolist()
        t_ns = p23b_cache[jids[0]]["t_ns"]
        arrs = np.vstack([p23b_cache[j]["ts_cz5"] for j in jids])
        mean_ts = np.mean(arrs, axis=0)
        ker = np.ones(5) / 5.0
        sm = np.convolve(mean_ts, ker, mode="same")
        sm[:2], sm[-2:] = mean_ts[:2], mean_ts[-2:]
        ax.plot(t_ns, sm, color=col, linestyle=ls, linewidth=1.85, label=lbl)
        if cond in ("bare", "anionic"):
            ax.fill_between(t_ns, np.min(arrs, axis=0), np.max(arrs, axis=0), color=col, alpha=0.11)
    ax.set_xlabel("Explicit-Water All-Atom PME Simulation Time (ns)")
    ax.set_ylabel("DIV S4 vs. F1561 Plug Δz (Å)")
    ax.set_xlim(0, 25.0)
    ax.set_ylim(-10.5, -2.0)
    ax.set_title("25 ns All-Atom Trajectory Convergence (12 × ~45.5k Atoms)")
    ax.legend(loc="upper right", ncol=2, fontsize=7.1, frameon=True, facecolor="white", framealpha=0.94)

    # Panel C: Per-Arginine (1617..1629) Backbone C-alpha Register Ladder Relative to F1561 Plug
    ax = axes[1, 0]
    panel_tag(ax, "C")
    res_labels = ["1617\n(R1 / Q1)", "R1620\n(R2)", "R1623\n(R3)", "R1626\n(R4 — Plug!)", "R1629\n(R5)"]
    rx = np.arange(5)
    ca_cols = ["R1617_ca_vs_f1561_A", "R1620_ca_vs_f1561_A", "R1623_ca_vs_f1561_A", "R1626_ca_vs_f1561_A", "R1629_ca_vs_f1561_A"]
    plot_specs = [
        ("WT", "bare", C_SLATE, "o", "-", "WT Bare (R4 above F1561: −0.59 Å)"),
        ("WT", "anionic", C_BLUE, "s", "-", "WT + Anionic −40e (R4 pulled below: +3.85 Å!)"),
        ("WT", "cationic", C_TEAL, "^", "--", "WT + Cationic +40e (R4 near plug: +0.44 Å)"),
        ("R1617Q", "bare", C_ORANGE, "D", "-", "R1617Q Bare (R4 already below: +1.49 Å)"),
        ("R1617Q", "anionic", C_VERM, "v", "-", "R1617Q + Anionic −40e (+0.82 Å)"),
    ]
    ax.axhspan(-1.2, 1.2, color="#FEF3C7", alpha=0.6, zorder=0)
    ax.axhline(0.0, color="#B45309", linestyle="--", linewidth=1.3, label="F1561 Hydrophobic Plug (z = 0 Å)")
    for geno, cond, col, mk, ls, lbl in plot_specs:
        row = df_grp[(df_grp["genotype"] == geno) & (df_grp["condensate_type"] == cond)].iloc[0]
        ys = [row[f"{c}_mean"] for c in ca_cols]
        es = [row[f"{c}_sem"] for c in ca_cols]
        ax.errorbar(rx, ys, yerr=es, color=col, marker=mk, linestyle=ls, linewidth=1.8, markersize=6.0, capsize=3, label=lbl)
    ax.set_xticks(rx)
    ax.set_xticklabels(res_labels)
    ax.set_ylabel("Residue Cα z − F1561 Cα z (Å)\n[< 0 Extracellular | > 0 Intracellular]")
    ax.set_ylim(-18.5, 11.8)
    ax.set_title("Single-Residue DIV S4 Register: R1626 (R4) Crosses F1561")
    ax.annotate("WT Anionic pulls R4\n+4.43 Å across F1561!", xy=(3, 3.95), xytext=(1.75, 8.0),
                arrowprops=dict(arrowstyle="->", color=C_BLUE, lw=1.35),
                fontsize=7.8, fontweight="bold", color=C_BLUE)
    ax.legend(loc="lower right", fontsize=7.0, frameon=True, facecolor="white", framealpha=0.94)

    # Panel D: Effective Gating Charge Deployed Extracellular of F1561 Plug
    ax = axes[1, 1]
    panel_tag(ax, "D")
    for geno, col, off in [("WT", C_BLUE, -w / 2), ("R1617Q", C_VERM, +w / 2)]:
        means = [df_grp[(df_grp["genotype"] == geno) & (df_grp["condensate_type"] == c)].iloc[0]["q_gating_ext_of_f1561_e_mean"] for c in cond_order]
        sems = [df_grp[(df_grp["genotype"] == geno) & (df_grp["condensate_type"] == c)].iloc[0]["q_gating_ext_of_f1561_e_sem"] for c in cond_order]
        r1s = [df_grp[(df_grp["genotype"] == geno) & (df_grp["condensate_type"] == c)].iloc[0]["q_gating_ext_of_f1561_e_rep1"] for c in cond_order]
        r2s = [df_grp[(df_grp["genotype"] == geno) & (df_grp["condensate_type"] == c)].iloc[0]["q_gating_ext_of_f1561_e_rep2"] for c in cond_order]
        ax.bar(x + off, means, width=w, color=col, alpha=0.84, edgecolor="#1E293B", label=f"Nav1.6 {geno}")
        ax.errorbar(x + off, means, yerr=sems, fmt="none", ecolor="#111827", elinewidth=1.3, capsize=4)
        ax.scatter(x + off - 0.055, r1s, color="white", edgecolor="#111827", s=32, zorder=6)
        ax.scatter(x + off + 0.055, r2s, color="#FDE68A", edgecolor="#111827", s=32, zorder=6)
        for xi, mv, sv, r1v, r2v in zip(x + off, means, sems, r1s, r2s):
            hi_pt = max(mv + sv, r1v, r2v)
            ax.text(xi, hi_pt + 0.09, f"{mv:.2f} e", ha="center", va="bottom", fontsize=7.9, fontweight="bold")
    ax.set_xticks(x)
    ax.set_xticklabels(cond_labels)
    ax.set_ylabel("Effective Gating Charge Above F1561 (e)")
    ax.set_ylim(0, 5.25)
    ax.set_title("Extracellular Gating Charge Deployment Across F1561")
    ax.text(1.0, 5.05, r"Genotype Main Effect: $F(1,6) = 238.3,\ p = 5.0\times 10^{-6}$*** (WT 3.97e vs R1617Q 2.85e)" "\n"
                      "WT Anionic transfers −0.36e inward (pooled p = 0.016*); R1617Q locked at 2.88e",
            ha="center", va="top", fontsize=7.5, fontweight="bold", color=C_NAVY,
            bbox=dict(boxstyle="round,pad=0.28", facecolor="#EFF6FF", edgecolor=C_BLUE, lw=1.0))
    ax.legend(loc="lower right", frameon=True, facecolor="white")

    save_fig(fig, "Fig1_P23B_Human_Nav16_DIV_S4_R1617Q_2x3_Factorial_Gating_Discovery")

    # =========================================================================
    # FIGURE 2: PME ELECTROSTATICS, NERNST-DONNAN & E-FIELD DECOMPOSITION
    # =========================================================================
    fig, axes = plt.subplots(2, 2, figsize=(14.2, 10.2))
    fig.subplots_adjust(hspace=0.38, wspace=0.28, top=0.90)
    fig.suptitle(
        "Suite P23B PME Electrostatics Audit: ~80 mV Bipolar Nernst–Donnan Battery Is Invariant\n"
        "Between WT & R1617Q (p = 0.80) and Drives a +348 to +509 mV/nm Transmembrane Core Electric Field",
        fontsize=12.4, fontweight="bold", color=C_NAVY, y=0.975,
    )

    # Panel A: Spatial K+ and Cl- Molar Profiles
    ax = axes[0, 0]
    panel_tag(ax, "A")
    z_std = p23b_cache[df_rep["job_id"].iloc[0]]["z_std_nm"]
    ax.axvspan(-1.8, 1.8, color="#F1F5F9", alpha=0.9, label="POPC Hydrophobic Core")
    ax.axvspan(2.6, 4.6, color="#FEF3C7", alpha=0.55, label="Condensate Zone (+2.6..+4.6 nm)")
    for cond, col, lbl in [("bare", C_SLATE, "Bare (0e)"), ("anionic", C_VERM, "Anionic (−40e)"), ("cationic", C_BLUE, "Cationic (+40e)")]:
        jids = df_rep[df_rep["condensate_type"] == cond]["job_id"].tolist()
        km = np.mean([p23b_cache[j]["K_M_z"] for j in jids], axis=0)
        clm = np.mean([p23b_cache[j]["Cl_M_z"] for j in jids], axis=0)
        ax.plot(z_std, km, color=col, linestyle="-", linewidth=1.9, label=rf"$\mathrm{{K^+}}$ {lbl}")
        ax.plot(z_std, clm, color=col, linestyle=":", linewidth=1.8, label=rf"$\mathrm{{Cl^-}}$ {lbl}")
    ax.set_xlabel("Transmembrane Coordinate z (nm) [− = Ext | + = Intra]")
    ax.set_ylabel("Local Ion Concentration (M)")
    ax.set_xlim(-5.8, 5.8)
    ax.set_ylim(0, 0.94)
    ax.set_title(r"Counterion Focusing: 0.65 M $\mathbf{K^+}$ (−40e) vs. 0.66 M $\mathbf{Cl^-}$ (+40e)")
    ax.legend(loc="upper left", ncol=2, fontsize=7.0, frameon=True, facecolor="white", framealpha=0.94)

    # Panel B: Nernst-Donnan Potential across WT vs R1617Q
    ax = axes[0, 1]
    panel_tag(ax, "B")
    for geno, col, off in [("WT", C_BLUE, -w / 2), ("R1617Q", C_VERM, +w / 2)]:
        means = [df_grp[(df_grp["genotype"] == geno) & (df_grp["condensate_type"] == c)].iloc[0]["psi_NernstDonnan_KCl_mV_mean"] for c in cond_order]
        sems = [df_grp[(df_grp["genotype"] == geno) & (df_grp["condensate_type"] == c)].iloc[0]["psi_NernstDonnan_KCl_mV_sem"] for c in cond_order]
        r1s = [df_grp[(df_grp["genotype"] == geno) & (df_grp["condensate_type"] == c)].iloc[0]["psi_NernstDonnan_KCl_mV_rep1"] for c in cond_order]
        r2s = [df_grp[(df_grp["genotype"] == geno) & (df_grp["condensate_type"] == c)].iloc[0]["psi_NernstDonnan_KCl_mV_rep2"] for c in cond_order]
        ax.bar(x + off, means, width=w, color=col, alpha=0.84, edgecolor="#1E293B", label=f"Nav1.6 {geno}")
        ax.errorbar(x + off, means, yerr=sems, fmt="none", ecolor="#111827", elinewidth=1.3, capsize=4)
        ax.scatter(x + off - 0.055, r1s, color="white", edgecolor="#111827", s=32, zorder=6)
        ax.scatter(x + off + 0.055, r2s, color="#FDE68A", edgecolor="#111827", s=32, zorder=6)
        for xi, mv, sv, r1v, r2v in zip(x + off, means, sems, r1s, r2s):
            if mv >= 0:
                hi_pt = max(mv + sv, r1v, r2v)
                ax.text(xi, hi_pt + 2.2, f"{mv:+.1f} mV", ha="center", va="bottom", fontsize=7.8, fontweight="bold")
            else:
                lo_pt = min(mv - sv, r1v, r2v)
                ax.text(xi, lo_pt - 2.4, f"{mv:+.1f} mV", ha="center", va="top", fontsize=7.8, fontweight="bold")
    ax.axhline(0.0, color="#111827", linewidth=0.9)
    ax.set_xticks(x)
    ax.set_xticklabels(cond_labels)
    ax.set_ylabel("Nernst–Donnan Potential ψ_K/Cl (mV)")
    ax.set_ylim(-60, 76)
    ax.set_title("~80 mV Bipolar Donnan Battery Is Identical in WT & R1617Q")
    ax.text(1.0, 72.5, r"Condensate Main Effect: $F(2,6) = 215.5,\ p = 3.0\times 10^{-6}$*** (81.8 mV WT swing)" "\n"
                       "Genotype × Condensate Null: p = 0.46 (Anionic WT −37.1 vs R1617Q −39.0 mV, p = 0.80)",
            ha="center", va="top", fontsize=7.3, fontweight="bold", color=C_NAVY,
            bbox=dict(boxstyle="round,pad=0.26", facecolor="#ECFDF5", edgecolor=C_TEAL, lw=1.0))
    ax.legend(loc="lower right", frameon=True, facecolor="white")

    # Panel C: Periodic FFT-Poisson Component Decomposition
    ax = axes[1, 0]
    panel_tag(ax, "C")
    an_jids = df_rep[(df_rep["genotype"] == "WT") & (df_rep["condensate_type"] == "anionic")]["job_id"].tolist()
    p_lip = np.mean([p23b_cache[j]["phi_lip_pbc_z"] for j in an_jids], axis=0) / 1000.0
    p_wat = np.mean([p23b_cache[j]["phi_wat_pbc_z"] for j in an_jids], axis=0) / 1000.0
    p_ip = np.mean([p23b_cache[j]["phi_ionpep_pbc_z"] for j in an_jids], axis=0) / 1000.0
    p_tot = np.mean([p23b_cache[j]["phi_tot_pbc_z"] for j in an_jids], axis=0) / 1000.0
    ax.axvspan(-1.2, 1.2, color="#F1F5F9", alpha=0.9)
    ax.axvspan(2.6, 4.6, color="#FEF3C7", alpha=0.55)
    ax.plot(z_std, p_lip, color=C_ORANGE, lw=1.8, label="POPC Lipid Dipole φ_lipid")
    ax.plot(z_std, p_wat, color=C_SKY, lw=1.8, label="TIP3P-FB Water Dipole φ_water")
    ax.plot(z_std, p_ip, color=C_VERM, lw=1.9, linestyle="--", label="Ions + −40e Condensate φ_ion+pep")
    ax.plot(z_std, p_tot, color=C_NAVY, lw=2.3, label="Net Periodic FFT-Poisson φ_total")
    ax.axhline(0.0, color=C_SLATE, lw=0.8, ls=":")
    ax.set_xlabel("Transmembrane Coordinate z (nm)")
    ax.set_ylabel("Electrostatic Potential Component φ(z) [Volts]")
    ax.set_xlim(-5.8, 5.8)
    ax.set_ylim(-3.6, 3.8)
    ax.set_title("Periodic FFT-Poisson Dielectric Screening Cascade (WT −40e)")
    ax.legend(loc="lower left", fontsize=7.4, frameon=True, facecolor="white", framealpha=0.94)

    # Panel D: Transmembrane Ion+Peptide Electric Field Across Hydrophobic Core
    ax = axes[1, 1]
    panel_tag(ax, "D")
    for geno, col, off in [("WT", C_BLUE, -w / 2), ("R1617Q", C_VERM, +w / 2)]:
        means = [df_grp[(df_grp["genotype"] == geno) & (df_grp["condensate_type"] == c)].iloc[0]["Ez_IonPlusPeptide_core_mV_nm_mean"] for c in cond_order]
        sems = [df_grp[(df_grp["genotype"] == geno) & (df_grp["condensate_type"] == c)].iloc[0]["Ez_IonPlusPeptide_core_mV_nm_sem"] for c in cond_order]
        r1s = [df_grp[(df_grp["genotype"] == geno) & (df_grp["condensate_type"] == c)].iloc[0]["Ez_IonPlusPeptide_core_mV_nm_rep1"] for c in cond_order]
        r2s = [df_grp[(df_grp["genotype"] == geno) & (df_grp["condensate_type"] == c)].iloc[0]["Ez_IonPlusPeptide_core_mV_nm_rep2"] for c in cond_order]
        ax.bar(x + off, means, width=w, color=col, alpha=0.84, edgecolor="#1E293B", label=f"Nav1.6 {geno}")
        ax.errorbar(x + off, means, yerr=sems, fmt="none", ecolor="#111827", elinewidth=1.3, capsize=4)
        ax.scatter(x + off - 0.055, r1s, color="white", edgecolor="#111827", s=32, zorder=6)
        ax.scatter(x + off + 0.055, r2s, color="#FDE68A", edgecolor="#111827", s=32, zorder=6)
        for xi, mv, sv, r1v, r2v in zip(x + off, means, sems, r1s, r2s):
            hi_pt = max(mv + sv, r1v, r2v)
            ax.text(xi, hi_pt + 13, f"+{mv:.0f}", ha="center", va="bottom", fontsize=7.9, fontweight="bold")
    ax.set_xticks(x)
    ax.set_xticklabels(cond_labels)
    ax.set_ylabel("Core Ion+Condensate Field E_z (mV/nm)\n[|z| ≤ 1.2 nm; + = Inward Pull on +S4]")
    ax.set_ylim(0, 710)
    ax.set_title("Anionic Condensates Amplify Inward Core Electric Field 2×")
    ax.text(0.02, 0.96, "Condensate Field Main Effect:\nF(2,6) = 19.19, p = 0.0025** (η²_p = 0.865)\n"
                        "Anionic −40e boosts E_z +170 mV/nm (WT)\n& +201 mV/nm (R1617Q, p = 0.0011**)",
            transform=ax.transAxes, ha="left", va="top", fontsize=7.3, fontweight="bold", color=C_NAVY,
            bbox=dict(boxstyle="round,pad=0.28", facecolor="#FEF3C7", edgecolor=C_ORANGE, lw=1.0))
    ax.legend(loc="upper right", frameon=True, facecolor="white")

    save_fig(fig, "Fig2_P23B_PME_Poisson_Electrostatics_Donnan_and_EField_Decomposition")

    # =========================================================================
    # FIGURE 3: 3D VSD ALLOSTERY, COORDINATE AUDIT & Sim_P22 (4G7V) COMPARISON
    # =========================================================================
    fig, axes = plt.subplots(2, 2, figsize=(14.2, 10.2))
    fig.subplots_adjust(hspace=0.38, wspace=0.28, top=0.90)
    fig.suptitle(
        "Atomistic VSD Mechanics & Cross-Campaign Synthesis: Coordinate-Invariant DIV S4 Stroke\n"
        "and 4.8× Gating Amplification in Human Nav1.6 DIV (8FHD) vs. Ci-VSP (4G7V, Sim_P22)",
        fontsize=12.4, fontweight="bold", color=C_NAVY, y=0.975,
    )

    # Panel A: Per-Residue Backbone RMSF (1515..1645)
    ax = axes[0, 0]
    panel_tag(ax, "A")
    res_nums = np.arange(1515, 1646)
    for geno, cond, col, ls, lbl in [
        ("WT", "bare", C_SLATE, "-", "WT Bare"),
        ("WT", "anionic", C_BLUE, "-", "WT + Anionic −40e"),
        ("R1617Q", "bare", C_ORANGE, "--", "R1617Q Bare"),
        ("R1617Q", "anionic", C_VERM, "-", "R1617Q + Anionic −40e"),
    ]:
        jids = df_rep[(df_rep["genotype"] == geno) & (df_rep["condensate_type"] == cond)]["job_id"].tolist()
        rm = np.mean([p23b_cache[j]["rmsf_A"] for j in jids], axis=0)
        ax.plot(res_nums, rm, color=col, linestyle=ls, lw=1.65, label=lbl)
    for s_lo, s_hi, s_lbl, scol in [
        (1518, 1542, "S1", "#E2E8F0"), (1550, 1575, "S2 (F1561)", "#DBEAFE"),
        (1583, 1605, "S3", "#E2E8F0"), (1614, 1634, "DIV S4", "#FEE2E2"),
    ]:
        ax.axvspan(s_lo, s_hi, color=scol, alpha=0.55, zorder=0)
        ax.text(0.5 * (s_lo + s_hi), 3.45, s_lbl, ha="center", va="bottom", fontsize=7.8, fontweight="bold", color=C_NAVY)
    ax.axvline(1561, color=C_BLUE, ls=":", lw=1.1)
    ax.axvline(1617, color=C_VERM, ls=":", lw=1.1)
    ax.set_xlabel("Human Nav1.6 (SCN8A 8FHD) DIV Residue Number")
    ax.set_ylabel("S1–S3 Aligned Cα RMSF (Å)")
    ax.set_xlim(1515, 1645)
    ax.set_ylim(0.4, 4.95)
    ax.set_title("Per-Residue DIV VSD Flexibility (S1–S3 Core RMSD 1.4–2.1 Å)")
    ax.legend(loc="upper left", ncol=2, fontsize=7.4, frameon=True, facecolor="white", framealpha=0.95)

    # Panel B: Coordinate-Definition Sensitivity Audit (4 Orthogonal Definitions!)
    ax = axes[0, 1]
    panel_tag(ax, "B")
    defs = [
        ("5-Locus Cζ/Cδ\n(Runner Metric)", "s4_cz5_vs_f1561_A"),
        ("Conserved R2–R5 Cζ\n(Identical Guanidinia)", "s4_r2r5_cz_vs_f1561_A"),
        ("Pure Backbone Cα\n(1617–1629 Cα)", "s4_ca5_vs_f1561_A"),
        ("3D S1–S3 Aligned\nBundle Axis Δz", "s4_s13aligned_dz_vs_f1561_A"),
    ]
    dx = np.arange(len(defs))
    bw = 0.25
    wt_stroke, rq_base, int_dd = [], [], []
    for _, col_m in defs:
        wb = df_grp[(df_grp["genotype"] == "WT") & (df_grp["condensate_type"] == "bare")].iloc[0][f"{col_m}_mean"]
        wa = df_grp[(df_grp["genotype"] == "WT") & (df_grp["condensate_type"] == "anionic")].iloc[0][f"{col_m}_mean"]
        rb = df_grp[(df_grp["genotype"] == "R1617Q") & (df_grp["condensate_type"] == "bare")].iloc[0][f"{col_m}_mean"]
        ra = df_grp[(df_grp["genotype"] == "R1617Q") & (df_grp["condensate_type"] == "anionic")].iloc[0][f"{col_m}_mean"]
        wt_stroke.append(wa - wb)
        rq_base.append(rb - wb)
        int_dd.append((wa - wb) - (ra - rb))
    ax.bar(dx - bw, wt_stroke, width=bw, color=C_BLUE, edgecolor="#1E293B", label="WT Anionic Stroke (Anionic − Bare)")
    ax.bar(dx, rq_base, width=bw, color=C_ORANGE, edgecolor="#1E293B", label="R1617Q Baseline Retraction (Bare − WT Bare)")
    ax.bar(dx + bw, int_dd, width=bw, color=C_VERM, edgecolor="#1E293B", label="2×2 Genotype × Condensate Interaction ΔΔz")
    for i in range(len(defs)):
        ax.text(dx[i] - bw, wt_stroke[i] + 0.12, f"+{wt_stroke[i]:.2f}", ha="center", fontsize=7.4, fontweight="bold", color=C_BLUE)
        ax.text(dx[i], rq_base[i] + 0.12, f"+{rq_base[i]:.2f}", ha="center", fontsize=7.4, fontweight="bold", color="#B45309")
        ax.text(dx[i] + bw, int_dd[i] + 0.12, f"+{int_dd[i]:.2f}", ha="center", fontsize=7.4, fontweight="bold", color=C_VERM)
    ax.set_xticks(dx)
    ax.set_xticklabels([d[0] for d in defs], fontsize=7.9)
    ax.set_ylabel("Vertical Gating Shift Magnitude (Å)")
    ax.set_ylim(0, 6.6)
    ax.set_title("Methodological Rigor: 93%+ True Backbone Helix Translation")
    ax.legend(loc="upper right", fontsize=7.4, frameon=True, facecolor="white", framealpha=0.95)

    # Panel C: Intra-VSD 3D Countercharge C-alpha Distance Remodeling
    ax = axes[1, 0]
    panel_tag(ax, "C")
    pair_cols = [
        ("1617–E1551\n(Ext S2 Salt Br.)", "d_1617_E1551_ca_A"),
        ("R1620–E1551\n(R2–Ext S2)", "d_1620_E1551_ca_A"),
        ("R1623–F1561\n(R3–Plug)", "d_1623_F1561_ca_A"),
        ("R1626–E1564\n(R4–Mid S2)", "d_1626_E1564_ca_A"),
        ("R1629–D1586\n(R5–Intra S3)", "d_1629_D1586_ca_A"),
    ]
    px = np.arange(len(pair_cols))
    pw = 0.20
    for idx_s, (geno, cond, col, lbl) in enumerate([
        ("WT", "bare", C_SLATE, "WT Bare"),
        ("WT", "anionic", C_BLUE, "WT Anionic −40e"),
        ("R1617Q", "bare", C_ORANGE, "R1617Q Bare"),
        ("R1617Q", "anionic", C_VERM, "R1617Q Anionic −40e"),
    ]):
        row = df_grp[(df_grp["genotype"] == geno) & (df_grp["condensate_type"] == cond)].iloc[0]
        vals = [row[f"{c}_mean"] for _, c in pair_cols]
        errs = [row[f"{c}_sem"] for _, c in pair_cols]
        ax.bar(px + (idx_s - 1.5) * pw, vals, width=pw, color=col, alpha=0.86, edgecolor="#1E293B", label=lbl)
        ax.errorbar(px + (idx_s - 1.5) * pw, vals, yerr=errs, fmt="none", ecolor="#111827", elinewidth=1.0, capsize=2.5)
    ax.set_xticks(px)
    ax.set_xticklabels([p[0] for p in pair_cols], fontsize=7.9)
    ax.set_ylabel("Equilibrated 3D Cα–Cα Distance (Å)")
    ax.set_ylim(0, 23.0)
    ax.set_title("3D VSD Countercharge Network: R1617Q Unpins E1551 (+2.6 Å)")
    ax.legend(loc="upper right", ncol=2, fontsize=7.4, frameon=True, facecolor="white")

    # Panel D: Cross-Campaign Comparison: Sim_P22 (Ci-VSP 4G7V) vs Sim_P23 (Human Nav1.6 DIV 8FHD)
    ax = axes[1, 1]
    panel_tag(ax, "D")
    cmp_items = [
        ("Ci-VSP 4G7V\nAnionic −40e\n(Sim_P22, n=3)", 0.706, 1.02, C_SLATE),
        ("Ci-VSP 4G7V\nNeutral Q=0\n(Sim_P22, n=3)", 0.104, 1.21, "#94A3B8"),
        ("Human Nav1.6 WT\nAnionic −40e\n(Sim_P23 Cζ)", 3.399, 0.76, C_BLUE),
        ("Human Nav1.6 WT\nAnionic −40e\n(Sim_P23 Cα)", 4.018, 0.72, C_TEAL),
        ("Nav1.6 p.R1617Q\nAnionic −40e\n(Inverted!)", -1.233, 0.39, C_VERM),
    ]
    cx = np.arange(len(cmp_items))
    c_vals = [it[1] for it in cmp_items]
    c_errs = [it[2] for it in cmp_items]
    c_cols = [it[3] for it in cmp_items]
    ax.bar(cx, c_vals, width=0.55, color=c_cols, alpha=0.88, edgecolor="#1E293B")
    ax.errorbar(cx, c_vals, yerr=c_errs, fmt="none", ecolor="#111827", elinewidth=1.2, capsize=4)
    ax.axhline(0.0, color="#111827", lw=1.0)
    for xi, v, er in zip(cx, c_vals, c_errs):
        if v >= 0:
            ax.text(xi, v + er + 0.16, f"{v:+.2f} Å", ha="center", va="bottom", fontsize=8.0, fontweight="bold")
        else:
            ax.text(xi, v - er - 0.18, f"{v:+.2f} Å", ha="center", va="top", fontsize=8.0, fontweight="bold")
    ax.set_xticks(cx)
    ax.set_xticklabels([it[0] for it in cmp_items], fontsize=7.6)
    ax.set_ylabel("Anionic Battery S4 Stroke vs. Bare (Å)")
    ax.set_ylim(-2.6, 6.35)
    ax.set_title("4.8× Gating Amplification in Human Nav1.6 DIV vs. Ci-VSP")
    ax.text(2.0, 6.12, "5-Arg subthreshold fast-inactivation DIV S4 (Nav1.6) is 4.8× more sensitive\nto anionic Donnan batteries than high-threshold 4-Arg Ci-VSP!",
            ha="center", va="top", fontsize=7.5, fontweight="bold", color=C_NAVY,
            bbox=dict(boxstyle="round,pad=0.25", facecolor="#EFF6FF", edgecolor=C_BLUE, lw=1.0))

    save_fig(fig, "Fig3_P23B_3D_VSD_Allostery_PerResidue_RMSF_and_SimP22_Comparison")

    # =========================================================================
    # FIGURE 4: SUITE P23A AIS 2D-PM WETTING, PKA/CK2 & PIP2 TRIAD SWITCHES
    # =========================================================================
    fig, axes = plt.subplots(2, 2, figsize=(15.2, 10.4))
    fig.subplots_adjust(hspace=0.42, wspace=0.48, top=0.90)
    fig.suptitle(
        r"Suite P23A (12 × 30 ns Exact-$\lambda_D$ 2D-PM AIS CG): PKA 21× FGF14 Tuning, CK2 −15.1 mV" "\n"
        r"Ankyrin-G Anionic Battery Generation & 2,410× $\mathrm{PIP_2}$-Rich Nav1.6–AnkG–AKAP5 AIS Triad",
        fontsize=12.4, fontweight="bold", color=C_NAVY, y=0.975,
    )

    # Panel A: Nav1.6 + FGF14 PKA 4pS Switch + Nav1.6 II-III + AnkG CK2 Profiles
    ax = axes[0, 0]
    panel_tag(ax, "A")
    z_cg = cg_cache["P23A_07_Nav16_WT_FGF14_150mM_StdPM"]["z_nm"]
    ax.axvspan(3.0, 18.0, color="#EFF6FF", alpha=0.85, label="AIS Membrane-Proximal Zone (3–18 nm)")
    for jid, sp, col, ls, lbl in [
        ("P23A_07_Nav16_WT_FGF14_150mM_StdPM", "FGF14", C_BLUE, "-", "FGF14 w/ Nav1.6 WT (Kp = 446.5×, +6.66 mV)"),
        ("P23A_08_Nav16_4pS_FGF14_150mM_StdPM", "FGF14", C_SKY, "--", "FGF14 w/ Nav1.6 PKA-4pS (Kp = 21.3×, 20.9× drop!)"),
        ("P23A_05_Nav16_II_III_WT_AnkG_150mM", "AnkG_IDR", C_ORANGE, "-", "AnkG w/ II–III Loop WT (Kp = 10.8×, −11.47 mV)"),
        ("P23A_06_Nav16_II_III_CK2_pS_AnkG_150mM", "AnkG_IDR", C_VERM, "-", "AnkG w/ II–III CK2-4pS (Kp = 6.39×, −15.13 mV!)"),
    ]:
        prof = cg_cache[jid]["species_eq"][sp]
        ax.plot(z_cg, prof, color=col, linestyle=ls, lw=2.0, label=lbl)
    ax.set_xlabel("Distance z From AIS Inner Leaflet (nm)")
    ax.set_ylabel("Equilibrated Protein Density c(z) [mg/mL]")
    ax.set_xlim(0, 68)
    ax.set_title("PKA Tunes FGF14 21× While CK2 Deepens AnkG AIS Wetting")
    ax.legend(loc="upper right", fontsize=7.2, frameon=True, facecolor="white", framealpha=0.95)

    # Panel B: AIS Triad (Nav1.6_4pS + AnkG + AKAP5) & Salt/PIP2 Log10(Kp) Ladder
    ax = axes[0, 1]
    panel_tag(ax, "B", x=-0.14)
    sel_jobs = [
        ("P23A_01_Nav16_WT_AnkG_AIS_150mM_StdPM", "WT+AnkG\n150mM Slab", C_SLATE),
        ("P23A_02_Nav16_WT_AnkG_AIS_150mM_disp", "WT+AnkG\n150mM Disp", "#94A3B8"),
        ("P23A_03_Nav16_4pS_AnkG_AIS_150mM_StdPM", "4pS+AnkG\n150mM", C_SKY),
        ("P23A_04_Nav16_WT_AnkG_AIS_100mM_PIP2RichPM", "WT+AnkG\n100mM PIP2", C_TEAL),
        ("P23A_09_Nav16_AnkG_AKAP5_Triad_150mM", "AIS Triad\n150mM StdPM", C_ORANGE),
        ("P23A_10_Nav16_AnkG_AKAP5_Triad_60mM", "AIS Triad\n60mM Low-Salt", C_VERM),
        ("P23A_11_Nav16_AnkG_AKAP5_PIP2Rich_100mM", "AIS Triad\n100mM PIP2!", C_BLUE),
        ("P23A_12_Nav16_AnkG_HighSalt300mM_Falsifier", "300mM Salt\nFalsifier", C_RED),
    ]
    bx = np.arange(len(sel_jobs))
    kps = [float(df_p23a[df_p23a["job_id"] == j[0]]["Kp_wet_3_18_reg0p02"].iloc[0]) for j in sel_jobs]
    fwets = [float(df_p23a[df_p23a["job_id"] == j[0]]["f_wet_0_20nm"].iloc[0]) for j in sel_jobs]
    log_kps = [math.log10(max(0.1, k)) for k in kps]
    ax.bar(bx, log_kps, width=0.58, color=[j[2] for j in sel_jobs], alpha=0.88, edgecolor="#1E293B")
    ax.axhline(0.0, color="#111827", lw=1.0, ls="--")
    for xi, lk, kv, fw in zip(bx, log_kps, kps, fwets):
        lbl_k = f"{kv:,.0f}×" if kv >= 100 else f"{kv:.2f}×"
        ax.text(xi, lk + 0.11 if lk >= 0 else lk - 0.13, f"{lbl_k}\n({fw*100:.0f}%)",
                ha="center", va="bottom" if lk >= 0 else "top", fontsize=7.0, fontweight="bold")
    ax.set_xticks(bx)
    ax.set_xticklabels([j[1] for j in sel_jobs], fontsize=7.2, rotation=22, ha="right")
    ax.set_ylabel(r"$\log_{10}(\mathrm{Kp}_{\mathrm{focal}})$ at AIS Membrane" "\n[Labels: Kp & % Mass in 0–20 nm]")
    ax.set_ylim(-0.80, 4.05)
    ax.set_title(r"$\mathrm{PIP_2}$ (−0.4 e/nm²) Ignites 2,410× AIS Triad; 300 mM Salt Abolishes")

    # Panel C: AIS Triad Spatial Density Profiles
    ax = axes[1, 0]
    panel_tag(ax, "C")
    ax.axvspan(3.0, 18.0, color="#FEF3C7", alpha=0.5)
    for jid, col, ls, lbl in [
        ("P23A_09_Nav16_AnkG_AKAP5_Triad_150mM", C_ORANGE, "--", "AKAP5 in AIS Triad @ 150 mM StdPM (Kp = 1.90×)"),
        ("P23A_10_Nav16_AnkG_AKAP5_Triad_60mM", C_VERM, "-.", "AKAP5 in AIS Triad @ 60 mM (Kp = 3.14×, +6.16 mV)"),
        ("P23A_11_Nav16_AnkG_AKAP5_PIP2Rich_100mM", C_BLUE, "-", r"AKAP5 in AIS Triad @ 100 mM $\mathrm{PIP_2}$-Rich (Kp = 2,410×!)"),
        ("P23A_12_Nav16_AnkG_HighSalt300mM_Falsifier", C_SLATE, ":", "AnkG @ 300 mM High-Salt Falsifier (Kp = 0.99×)"),
    ]:
        sp = "AKAP5" if "AKAP5" in jid else "AnkG_IDR"
        ax.plot(z_cg, cg_cache[jid]["species_eq"][sp], color=col, linestyle=ls, lw=2.0, label=lbl)
    ax.set_xlabel("Distance z From AIS Inner Leaflet (nm)")
    ax.set_ylabel("Focal Scaffold Density c(z) [mg/mL]")
    ax.set_xlim(0, 68)
    ax.set_title(r"Cooperative AIS Triad Recruitment Onto $\mathrm{PIP_2}$-Rich Membrane")
    ax.legend(loc="upper right", fontsize=7.2, frameon=True, facecolor="white", framealpha=0.95)

    # Panel D: AIS Membrane-Proximal Donnan Voltage Ladder
    ax = axes[1, 1]
    panel_tag(ax, "D", x=-0.34)
    df_a_sorted = df_p23a.sort_values("donnan_Vm_3_12nm_mV")
    short_names = {
        "P23A_06_Nav16_II_III_CK2_pS_AnkG_150mM": "II–III CK2-4pS + AnkG (150 mM)",
        "P23A_05_Nav16_II_III_WT_AnkG_150mM": "II–III Loop WT + AnkG (150 mM)",
        "P23A_12_Nav16_AnkG_HighSalt300mM_Falsifier": "4pS + AnkG (300 mM Falsifier)",
        "P23A_03_Nav16_4pS_AnkG_AIS_150mM_StdPM": "C-Term PKA-4pS + AnkG (150 mM)",
        "P23A_09_Nav16_AnkG_AKAP5_Triad_150mM": "AIS Triad (150 mM StdPM)",
        "P23A_01_Nav16_WT_AnkG_AIS_150mM_StdPM": "C-Term WT + AnkG (150 mM Slab)",
        "P23A_02_Nav16_WT_AnkG_AIS_150mM_disp": "C-Term WT + AnkG (150 mM Disp)",
        "P23A_11_Nav16_AnkG_AKAP5_PIP2Rich_100mM": "AIS Triad (100 mM PIP2-Rich)",
        "P23A_08_Nav16_4pS_FGF14_150mM_StdPM": "C-Term PKA-4pS + FGF14 (150 mM)",
        "P23A_10_Nav16_AnkG_AKAP5_Triad_60mM": "AIS Triad (60 mM Low-Salt)",
        "P23A_07_Nav16_WT_FGF14_150mM_StdPM": "C-Term WT + FGF14 (150 mM)",
        "P23A_04_Nav16_WT_AnkG_AIS_100mM_PIP2RichPM": "C-Term WT + AnkG (100 mM PIP2)",
    }
    ay = np.arange(len(df_a_sorted))
    vms = df_a_sorted["donnan_Vm_3_12nm_mV"].to_numpy()
    vsems = df_a_sorted["sem_donnan_Vm_3_12nm_mV"].to_numpy()
    bcols = [C_VERM if v < -1.0 else (C_SLATE if abs(v) <= 1.0 else C_TEAL) for v in vms]
    ax.barh(ay, vms, height=0.66, color=bcols, alpha=0.86, edgecolor="#1E293B")
    ax.errorbar(vms, ay, xerr=vsems, fmt="none", ecolor="#111827", elinewidth=1.1, capsize=2.5)
    ax.axvline(0.0, color="#111827", lw=1.0)
    for yi, vv, vs in zip(ay, vms, vsems):
        off_x = vv + vs + 0.35 if vv >= 0 else vv - vs - 0.35
        ax.text(off_x, yi, f"{vv:+.2f} mV", va="center", ha="left" if vv >= 0 else "right", fontsize=7.3, fontweight="bold")
    ax.set_yticks(ay)
    ax.set_yticklabels([short_names[j] for j in df_a_sorted["job_id"]], fontsize=7.6)
    ax.set_xlabel("AIS Membrane-Proximal Donnan Potential V_D (mV)")
    ax.set_xlim(-20.2, 12.0)
    ax.set_title("22.9 mV AIS Microdomain Dipole (−15.1 mV CK2-AnkG to +7.7 mV)")

    save_fig(fig, "Fig4_P23A_AIS_2DPM_Condensate_Wetting_Kinase_and_PIP2_Switches")

    # =========================================================================
    # FIGURE 5: SUITE P23C PRECISION Nav1.6 EPILEPSY DRUG PARTITIONING AT AIS
    # =========================================================================
    fig, axes = plt.subplots(1, 3, figsize=(15.0, 5.2))
    fig.subplots_adjust(wspace=0.30, top=0.81, bottom=0.22)
    fig.suptitle(
        r"Suite P23C (6 × 30 ns AIS Drug Partitioning): Neutral Persistent-$\mathrm{Na^+}$ Blockers Traverse" "\n"
        "Nav1.6_4pS + AnkG AIS Condensates Barrier-Free (|ΔG| ≤ 0.23 kJ/mol) vs. Cationic Lidocaine (+1e) Enrichment",
        fontsize=12.1, fontweight="bold", color=C_NAVY, y=0.97,
    )

    drug_pretty = {
        "Cenobamate_0e": "Cenobamate\n(Q = 0)",
        "Phenytoin_0e": "Phenytoin\n(Q = 0)",
        "GS967_0e": "GS967\n(I_NaP, Q = 0)",
        "Prax562_Relutrigine_0e": "Relutrigine\n(Prax-562, Q = 0)",
        "NBI921352_0e": "NBI-921352\n(Nav1.6, Q = 0)",
        "Lidocaine_plus1e": "Lidocaine\n(Q = +1e Ctrl)",
    }

    # Panel A: Kp_wet [3-18 nm] and Kp_prox [3-9 nm]
    ax = axes[0]
    panel_tag(ax, "A")
    dx6 = np.arange(len(df_p23c))
    w6 = 0.35
    kp_w = df_p23c["Kp_wet_3_18_reg0p02"].to_numpy()
    kp_ws = df_p23c["sem_Kp_reg"].to_numpy()
    kp_p = df_p23c["Kp_prox_3_9_reg0p02"].to_numpy()
    dcols = [C_VERM if "plus1e" in s else C_BLUE for s in df_p23c["focal_species"]]
    ax.bar(dx6 - w6/2, kp_w, width=w6, color=dcols, alpha=0.86, edgecolor="#1E293B", label="AIS Wetting Zone (3–18 nm)")
    ax.errorbar(dx6 - w6/2, kp_w, yerr=kp_ws, fmt="none", ecolor="#111827", elinewidth=1.1, capsize=3)
    ax.bar(dx6 + w6/2, kp_p, width=w6, color=C_TEAL, alpha=0.72, edgecolor="#1E293B", label="Direct PM Brush (3–9 nm)")
    ax.axhline(1.0, color="#111827", ls="--", lw=1.0)
    for xi, kw_v, kw_s in zip(dx6, kp_w, kp_ws):
        ax.text(xi - w6/2, kw_v + kw_s + 0.03, f"{kw_v:.3f}", ha="center", va="bottom", fontsize=7.2, fontweight="bold", rotation=90)
    ax.set_xticks(dx6)
    ax.set_xticklabels([drug_pretty[s] for s in df_p23c["focal_species"]], fontsize=7.5, rotation=28, ha="right")
    ax.set_ylabel("AIS Partition Coefficient Kp")
    ax.set_ylim(0.55, 1.56)
    ax.set_title("AIS Membrane-Proximal Kp")
    ax.legend(loc="upper left", fontsize=7.4, frameon=True, facecolor="white")

    # Panel B: Free Energy DeltaG = -RT ln(Kp) in kJ/mol
    ax = axes[1]
    panel_tag(ax, "B")
    dgs = df_p23c["DeltaG_wet_kJ_mol"].to_numpy()
    dg_sems = df_p23c["sem_DeltaG_kJ_mol"].to_numpy()
    ax.axhspan(-0.5, 0.5, color="#ECFDF5", alpha=0.8, label="Thermal Neutral Band (|ΔG| < 0.2 RT)")
    ax.bar(dx6, dgs, width=0.50, color=dcols, alpha=0.86, edgecolor="#1E293B")
    ax.errorbar(dx6, dgs, yerr=dg_sems, fmt="none", ecolor="#111827", elinewidth=1.2, capsize=3.5)
    ax.axhline(0.0, color="#111827", lw=1.0)
    for xi, gv, gs in zip(dx6, dgs, dg_sems):
        if gv >= 0:
            ax.text(xi, gv + gs + 0.035, f"{gv:+.2f}", ha="center", va="bottom", fontsize=7.6, fontweight="bold")
        else:
            ax.text(xi, gv - gs - 0.045, f"{gv:+.2f}", ha="center", va="top", fontsize=7.6, fontweight="bold")
    ax.set_xticks(dx6)
    ax.set_xticklabels([drug_pretty[s] for s in df_p23c["focal_species"]], fontsize=7.5, rotation=28, ha="right")
    ax.set_ylabel("AIS Transfer Free Energy ΔG (kJ/mol)\n[ΔG = −RT ln Kp at 310.15 K]")
    ax.set_ylim(-0.85, 0.85)
    ax.set_title("Zero-Sink Transfer Free Energy (< 0.12 RT)")
    ax.legend(loc="upper left", fontsize=7.4, frameon=True, facecolor="white")

    # Panel C: Normalized Spatial Drug Enrichment Profile c(z)/c_bulk Across AIS Brush
    ax = axes[2]
    panel_tag(ax, "C")
    ax.axvspan(3.0, 18.0, color="#EFF6FF", alpha=0.85, label="Nav1.6_4pS + AnkG Brush")
    palette_c = [C_BLUE, C_SLATE, C_TEAL, C_PURPLE, C_ORANGE, C_VERM]
    for idx_d, (_, r_c) in enumerate(df_p23c.iterrows()):
        jid = r_c["job_id"]
        sp = r_c["focal_species"]
        prof = cg_cache[jid]["species_eq"][sp]
        c_bulk = float(np.mean(prof[45:68]))
        norm_p = prof / max(1e-4, c_bulk)
        ker = np.ones(3) / 3.0
        sm_p = np.convolve(norm_p, ker, mode="same")
        sm_p[:2], sm_p[-2:] = norm_p[:2], norm_p[-2:]
        lw_d = 2.2 if "Lidocaine" in sp or "Relutrigine" in sp or "GS967" in sp else 1.45
        ax.plot(z_cg[3:66], sm_p[3:66], color=palette_c[idx_d], lw=lw_d,
                label=sp.replace("_0e", "").replace("_plus1e", " (+1e)").replace("Prax562_", ""))
    ax.axhline(1.0, color="#111827", ls="--", lw=1.0)
    ax.set_xlabel("Distance z From AIS Membrane (nm)")
    ax.set_ylabel("Normalized Drug Enrichment c(z) / c_bulk")
    ax.set_xlim(3, 65)
    ax.set_ylim(0.65, 1.48)
    ax.set_title("Spatial AIS Penetration Profiles")
    ax.legend(loc="upper right", ncol=2, fontsize=7.2, frameon=True, facecolor="white")

    save_fig(fig, "Fig5_P23C_Precision_Epilepsy_AED_AIS_Partitioning_and_Thermodynamics")

    # =========================================================================
    # FIGURE 6: TRANSLATIONAL LAYER 4-5 R1617Q PATCH-CLAMP BRIDGE & QC ATLAS
    # =========================================================================
    fig, axes = plt.subplots(2, 2, figsize=(15.4, 10.4))
    fig.subplots_adjust(hspace=0.42, wspace=0.52, top=0.90)
    fig.suptitle(
        "Translational Bridge to Layer 4–5 Cortical R1617Q Patch-Clamp Electrophysiology\n"
        "& Campaign-Wide 30-Job Multiscale Quality-Control Synthesis (840 ns, 40.86 GPU-Hours)",
        fontsize=12.4, fontweight="bold", color=C_NAVY, y=0.975,
    )

    # Panel A: Boltzmann Steady-State Fast-Inactivation h_inf(V) & Persistent Window Current I_NaP Model
    ax = axes[0, 0]
    panel_tag(ax, "A")
    V_mV = np.linspace(-105, 10, 400)
    m_inf = 1.0 / (1.0 + np.exp(-(V_mV - (-38.0)) / 6.0))
    h_wt = 1.0 / (1.0 + np.exp((V_mV - (-64.0)) / 6.2))
    h_wt_anionic = 1.0 / (1.0 + np.exp((V_mV - (-56.5)) / 6.5))
    h_r1617q = 0.025 + 0.975 / (1.0 + np.exp((V_mV - (-54.5)) / 7.8))

    ax.plot(V_mV, m_inf, color=C_SLATE, ls=":", lw=1.8, label=r"Nav1.6 Activation $m_\infty(V)$")
    ax.plot(V_mV, h_wt, color=C_BLUE, lw=2.1, label=r"WT DIV S4 Fast Inactivation $h_\infty$ ($z_{\mathrm{eff}} = 3.97e$)")
    ax.plot(V_mV, h_wt_anionic, color=C_TEAL, ls="--", lw=1.8, label="WT + Anionic AIS Battery (+3.40 Å S4 brake)")
    ax.plot(V_mV, h_r1617q, color=C_VERM, lw=2.2, label=r"Epilepsy p.R1617Q (+2.26 Å retracted, $z_{\mathrm{eff}} = 2.85e$)")
    ax.fill_between(V_mV, m_inf * h_wt * 4.0, m_inf * h_r1617q * 4.0, color=C_VERM, alpha=0.22,
                    label=r"4× Amplified R1617Q Window / Ramp $I_{\mathrm{NaP}}$")
    ax.axvline(-53.19, color="#111827", ls="-.", lw=1.1)
    ax.axvline(-50.90, color=C_RED, ls="--", lw=1.3)
    ax.text(-49.5, 0.72, "L4–5 R1617Q\nRMP −53.2 mV\nThresh −50.9 mV", fontsize=7.5, fontweight="bold", color=C_RED)
    ax.set_xlabel("Membrane Potential V_m (mV)")
    ax.set_ylabel("Gating Probability / Scaled Window I_NaP")
    ax.set_xlim(-100, 0)
    ax.set_ylim(0, 1.06)
    ax.set_title("Biophysical Mechanism: DIV S4 Retraction Expands Ramp I_NaP")
    ax.legend(loc="lower left", fontsize=6.9, frameon=True, facecolor="white", framealpha=0.94)

    # Panel B: Layer 4-5 R1617Q Mutant Mouse Cortical Ramp Electrophysiology Benchmarks
    ax = axes[0, 1]
    panel_tag(ax, "B", x=-0.08)
    ax.axis("off")
    ax.set_title("Layer 4–5 R1617Q Mouse Ramp Patch-Clamp Bridge (cell1)", pad=10)
    tbl_data = [
        ["Cortical L4–5 Metric", "Measured R1617Q", "Sim_P23 DIV S4 Mechanism"],
        ["Resting Potential", "−53.19 mV", "Inside expanded R1617Q I_NaP window"],
        ["Ramp Threshold", "−50.90 mV (Δ 2.3 mV)", "+2.26 Å S4 retraction delays inactivation"],
        ["Ramp Spike Burst", "70 Spikes", "−1.12e charge loss sustains firing"],
        ["Up / Downstroke", "+956 / −756 V/s", "Intact DI–III + fast recovery (0.10 ms)"],
        ["Mean / First ISI", "10.7 ms / 17.8 ms", "Broken CK2-AnkG braking (+4.63 Å flip)"],
        ["I_NaP AED Rescue", "Relutrigine / Ceno.", "Q=0 crosses AIS (Kp 0.92–1.03, 0 sink)"],
    ]
    tbl = ax.table(cellText=tbl_data[1:], colLabels=tbl_data[0], loc="center", cellLoc="left",
                   colWidths=[0.27, 0.27, 0.46], bbox=[-0.06, 0.03, 1.08, 0.91])
    tbl.auto_set_font_size(False)
    tbl.set_fontsize(7.6)
    for (r_i, c_i), cell in tbl.get_celld().items():
        cell.set_edgecolor("#CBD5E1")
        cell.PAD = 0.03
        if r_i == 0:
            cell.set_facecolor(C_NAVY)
            cell.get_text().set_color("white")
            cell.get_text().set_fontweight("bold")
        else:
            cell.set_facecolor("#F8FAFC" if r_i % 2 == 1 else "white")
            if c_i == 1:
                cell.get_text().set_fontweight("bold")
                cell.get_text().set_color(C_VERM if r_i < 6 else C_TEAL)

    # Panel C: Multi-Node GPU Compute & Early-vs-Late Trajectory Stationarity QC
    ax = axes[1, 0]
    panel_tag(ax, "C", x=-0.13)
    e_vals = df_rep["early_5_12p5ns_s4_cz5_vs_f1561_A"].to_numpy()
    l_vals = df_rep["s4_cz5_vs_f1561_A"].to_numpy()
    for _, r_q in df_rep.iterrows():
        col_q = C_BLUE if r_q["genotype"] == "WT" else C_VERM
        mk_q = {"bare": "o", "anionic": "s", "cationic": "^"}[r_q["condensate_type"]]
        ax.scatter(r_q["early_5_12p5ns_s4_cz5_vs_f1561_A"], r_q["s4_cz5_vs_f1561_A"],
                   color=col_q, marker=mk_q, s=62, edgecolor="#111827", zorder=5)
    lims = [-10.0, -3.0]
    ax.plot(lims, lims, color=C_SLATE, ls="--", lw=1.2, label="1:1 Stationarity Parity")
    r_stat = float(np.corrcoef(e_vals, l_vals)[0, 1])
    ax.set_xlim(lims)
    ax.set_ylim(lims)
    ax.set_xlabel("Early Window (5.0–12.5 ns) S4 vs. F1561 Δz (Å)")
    ax.set_ylabel("Equilibrated (12.5–25 ns) S4 − F1561 Δz (Å)")
    ax.set_title(f"All-Atom Stationarity & PBC Audit (r = {r_stat:.3f}, 0 Wrap Jumps)")
    handles_q = [
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor=C_BLUE, markeredgecolor="#111827", markersize=7, label="WT (o Bare, s −40e, ^ +40e)"),
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor=C_VERM, markeredgecolor="#111827", markersize=7, label="R1617Q (o Bare, s −40e, ^ +40e)"),
        plt.Line2D([0], [0], color=C_SLATE, ls="--", lw=1.2, label="Max Cα–Cα = 4.12 Å (0 PBC Tears)"),
    ]
    ax.legend(handles=handles_q, loc="upper left", fontsize=7.4, frameon=True, facecolor="white")

    # Panel D: Master Standardized Effect-Size Scorecard Across All 3 Suites
    ax = axes[1, 1]
    panel_tag(ax, "D", x=-0.38)
    score_items = [
        ("P23B: Extracellular Charge Drop (R1617Q)", -12.42, "p = 5.0e-6***"),
        ("P23B: R1617Q Bare DIV S4 Retraction", +9.23, "p = 0.0038**"),
        ("P23B: 2×2 Backbone Cα Interaction Flip", +8.66, "p = 0.0036**"),
        ("P23B: 2×2 5-Locus Cζ/Cδ Interaction Flip", +7.67, "p = 0.0056**"),
        ("P23B: Bipolar Donnan Battery (81.8 mV)", +6.85, "p = 3.0e-6***"),
        ("P23B: WT Anionic S4 Cα Stroke (+4.02 Å)", +3.17, "p = 0.0310*"),
        ("P23A: PIP2-Rich AIS Triad Surge (2,410×)", +11.50, "ΔG = −20.1 kJ/mol"),
        ("P23A: PKA 4pS 20.9× FGF14 Release", -6.40, "ΔΔG = +7.8 kJ/mol"),
        ("P23C: Neutral Relutrigine AIS Immunity", 0.15, "Zero Sink Loss"),
    ]
    sy = np.arange(len(score_items))[::-1]
    svals = [np.clip(it[1], -13.0, 13.0) for it in score_items]
    scols = [C_TEAL if abs(v) < 0.5 else (C_BLUE if v > 0 else C_VERM) for v in svals]
    ax.barh(sy, svals, height=0.64, color=scols, alpha=0.86, edgecolor="#1E293B")
    ax.axvline(0.0, color="#111827", lw=1.0)
    for yi, sv, (_, _, p_txt) in zip(sy, svals, score_items):
        ax.text(sv + 0.40 if sv >= 0 else sv - 0.40, yi, f"{p_txt}",
                va="center", ha="left" if sv >= 0 else "right", fontsize=7.3, fontweight="bold")
    ax.set_yticks(sy)
    ax.set_yticklabels([it[0] for it in score_items], fontsize=7.6)
    ax.set_xlabel("Standardized Effect Magnitude (Hedges' g / Contrast t)")
    ax.set_xlim(-22.0, 21.5)
    ax.set_title("Sim_P23 Unified Multiscale Scorecard (30/30 Jobs)")

    save_fig(fig, "Fig6_Translational_R1617Q_Layer45_Electrophysiology_Bridge_and_Master_Synthesis")


if __name__ == "__main__":
    main()
