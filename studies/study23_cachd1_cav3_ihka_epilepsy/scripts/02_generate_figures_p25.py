#!/usr/bin/env python3
r"""
Sim_P25 Publication-Grade 350-DPI Figure Suite Generator (100% CPU-Only)
========================================================================
Generates 6 multi-panel PNG (350 DPI) + vector PDF plates in:
  Z:\Matt\Sim_P25_CACHD1_CaV3_Analysis\figures\
"""
from __future__ import annotations

import os
os.environ["CUDA_VISIBLE_DEVICES"] = ""

import csv
import textwrap
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np

OUT_ROOT = Path(r"Z:\Matt\Sim_P25_CACHD1_CaV3_Analysis")
TBL_DIR = OUT_ROOT / "tables"
FIG_DIR = OUT_ROOT / "figures"
CACHE = np.load(OUT_ROOT / "cache" / "p25_analysis_cache.npz")

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.5,
    "axes.titlesize": 10.8,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.6,
    "axes.labelweight": "bold",
    "axes.edgecolor": "#334155",
    "axes.linewidth": 0.9,
    "xtick.labelsize": 8.6,
    "ytick.labelsize": 8.6,
    "legend.fontsize": 8.1,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "savefig.facecolor": "white",
})

NAVY = "#0F172A"
BLUE = "#0284C7"
TEAL = "#0D9488"
GREEN = "#059669"
RED = "#DC2626"
AMBER = "#D97706"
PURPLE = "#7C3AED"
SLATE = "#475569"
ROSE = "#E11D48"


def read_csv_dict(name: str) -> list[dict[str, str]]:
    with (TBL_DIR / name).open("r", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def style_ax(ax):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(True, linestyle="--", alpha=0.22, color="#94A3B8")


def save_plate(fig, stem: str):
    png = FIG_DIR / f"{stem}.png"
    pdf = FIG_DIR / f"{stem}.pdf"
    fig.savefig(png, dpi=350, bbox_inches="tight", pad_inches=0.18)
    fig.savefig(pdf, bbox_inches="tight", pad_inches=0.18)
    plt.close(fig)
    print(f"  Saved {stem}.png ({png.stat().st_size/1e6:.2f} MB) + .pdf")


T1 = read_csv_dict("Table1_Master_36_Jobs_Verified_Audit.csv")
T2 = read_csv_dict("Table2_P25A_CG_PhaseSeparation_and_Convergence_Audit.csv")
T3 = read_csv_dict("Table3_P25B_AllAtom_PerReplicate_Voronoi_Audit.csv")
T4 = read_csv_dict("Table4_P25B_AllAtom_Statistical_Tests_9AYG_and_9EQ6.csv")
T5 = read_csv_dict("Table5_P25B_PerResidue_9AYG_and_9EQ6_Profiles.csv")
T6 = read_csv_dict("Table6_P25C_TType_AED_Partitioning_and_Integrity_Audit.csv")

T2_BY = {r["job_id"]: r for r in T2}
T3_BY = {r["job_id"]: r for r in T3}


# =============================================================================
# FIG 1: SUITE P25A — CaV3.2 vs CaV3.1 I-II GATING-BRAKE LLPS & SWITCHES
# =============================================================================
def make_fig1():
    fig, axs = plt.subplots(2, 2, figsize=(15.8, 10.6))
    fig.subplots_adjust(hspace=0.36, wspace=0.26, top=0.89, bottom=0.07, left=0.06, right=0.97)
    fig.suptitle(
        "Suite P25A — Isoform-Specific T-Type Gating-Brake Phase Separation (Exact-λ_D = 0.7785 nm @ 150 mM / 310.15 K)\n"
        "CaV3.2 I–II Strongly Condenses De Novo (~160× > CaV3.1), Regulated by CaMKII 6pS & CAE Mutants (C456S, R788C)",
        fontsize=12.4, fontweight="bold", color=NAVY, y=0.975
    )

    # Panel A: Equilibrium density profiles
    ax = axs[0, 0]
    style_ax(ax)
    curves = [
        ("P25A_01_CaV32_I_II_WT_slab", "CaV3.2 WT slab (Kp=1231, f40=0.944, Vd=+6.1 mV)", BLUE, "-", 2.3),
        ("P25A_02_CaV32_I_II_WT_disp", "CaV3.2 WT disp (Kp=354, f40=0.893, Vd=+5.9 mV)", "#38BDF8", "--", 2.0),
        ("P25A_03_CaV32_I_II_6pS_CaMKII_slab", "CaV3.2 6pS slab (Kp=51.9, c_dil=3.43, Vd=+2.0 mV)", AMBER, "-", 2.0),
        ("P25A_05_CaV32_CAE_C456S_slab", "CaV3.2 C456S slab (Kp=16.8, c_dil=7.83*)", RED, "-.", 1.8),
        ("P25A_06_CaV32_CAE_R788C_slab", "CaV3.2 R788C slab (Kp=31.5, c_dil=5.03*)", ROSE, ":", 1.8),
        ("P25A_12_CaV31_I_II_WT_slab", "CaV3.1 WT slab (Kp=7.67, c_dil=14.76, Vd=+1.0 mV)", PURPLE, "-", 2.2),
    ]
    ax.axvspan(-7.4, 7.4, color="#E0F2FE", alpha=0.45, label="Core Window (|z| <= 7.4 nm)")
    for jid, lbl, col, ls, lw in curves:
        ax.plot(CACHE[f"{jid}__z_nm"], CACHE[f"{jid}__foc_eq"], color=col, ls=ls, lw=lw, label=lbl)
    ax.set_xlabel("Slab Coordinate Relative to Condensate Center z (nm)")
    ax.set_ylabel("Equilibrated Mass Concentration (mg/mL)")
    ax.set_title("A   Equilibrated Density Profiles: CaV3.2 vs CaV3.1 I–II Linker", loc="left")
    ax.set_xlim(-46, 46)
    ax.set_ylim(0, 225)
    ax.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=7.5)

    # Panel B: Log-scale c_dil_raw + f_core40 comparison
    ax = axs[0, 1]
    style_ax(ax)
    order = [
        ("P25A_01_CaV32_I_II_WT_slab", "CaV3.2\nWT slab", BLUE),
        ("P25A_02_CaV32_I_II_WT_disp", "CaV3.2\nWT disp", "#38BDF8"),
        ("P25A_03_CaV32_I_II_6pS_CaMKII_slab", "CaV3.2\n6pS slab", AMBER),
        ("P25A_04_CaV32_I_II_6pS_CaMKII_disp", "CaV3.2\n6pS disp", "#F59E0B"),
        ("P25A_06_CaV32_CAE_R788C_slab", "CaV3.2\nR788C*", ROSE),
        ("P25A_05_CaV32_CAE_C456S_slab", "CaV3.2\nC456S*", RED),
        ("P25A_12_CaV31_I_II_WT_slab", "CaV3.1\nWT slab", PURPLE),
        ("P25A_13_CaV31_I_II_WT_disp", "CaV3.1\nWT disp", "#A78BFA"),
        ("P25A_14_CaV31_I_II_6pS_slab", "CaV3.1\n6pS slab", "#6D28D9"),
    ]
    xs = np.arange(len(order))
    cdils = [float(T2_BY[j]["c_dil_raw_focal_mg_mL"]) for j, _, _ in order]
    c_sems = [float(T2_BY[j]["c_dil_raw_focal_SEM"]) for j, _, _ in order]
    f40s = [float(T2_BY[j]["f_core40_focal"]) for j, _, _ in order]
    cols = [c for _, _, c in order]
    bars = ax.bar(xs, cdils, width=0.62, color=cols, alpha=0.88, edgecolor=NAVY, lw=0.7)
    # safe lower err for log scale
    lo_err = [min(s, v * 0.65) for v, s in zip(cdils, c_sems)]
    ax.errorbar(xs, cdils, yerr=[lo_err, c_sems], fmt="none", ecolor=NAVY, elinewidth=1.1, capsize=3)
    ax.set_yscale("log")
    ax.set_ylim(0.04, 65)
    for i, (v, f4) in enumerate(zip(cdils, f40s)):
        ax.text(i, v * 1.45 if v < 1 else v + c_sems[i] * 1.25 + 1.2, f"{v:.2f}\n(f={f4:.2f})",
                ha="center", va="bottom", fontsize=7.2, fontweight="bold", color=NAVY)
    ax.set_xticks(xs)
    ax.set_xticklabels([lbl for _, lbl, _ in order], fontsize=7.7)
    ax.set_ylabel("Unclipped Dilute Concentration c_dil (mg/mL, log)")
    ax.set_title("B   Solubilization Hierarchy: 111× Isoform Gap & 26× CaMKII Release", loc="left")
    ax.text(0.02, 0.96, "*n=1 CAE runs shed ~50 mg/mL satellite oligomers in Q4 (flagged for n=3 check)",
            transform=ax.transAxes, fontsize=7.5, style="italic", color=SLATE, va="top",
            bbox=dict(boxstyle="round,pad=0.25", fc="#FFF7ED", ec="#FDBA74", lw=0.8))

    # Panel C: Slab vs Disp kinetic convergence traces f_core40(t)
    ax = axs[1, 0]
    style_ax(ax)
    t_ns = np.linspace(0.3, 30.0, 100)
    ax.axvspan(15.0, 30.0, color="#F1F5F9", alpha=0.85, label="Equilibrated Analysis Window (15–30 ns)")
    pairs = [
        ("P25A_01_CaV32_I_II_WT_slab", "CaV3.2 WT slab", BLUE, "-"),
        ("P25A_02_CaV32_I_II_WT_disp", "CaV3.2 WT disp (de novo nucleated)", BLUE, "--"),
        ("P25A_03_CaV32_I_II_6pS_CaMKII_slab", "CaV3.2 6pS slab", AMBER, "-"),
        ("P25A_04_CaV32_I_II_6pS_CaMKII_disp", "CaV3.2 6pS disp (converged Kp 52 vs 61)", AMBER, "--"),
        ("P25A_12_CaV31_I_II_WT_slab", "CaV3.1 WT slab", PURPLE, "-"),
        ("P25A_13_CaV31_I_II_WT_disp", "CaV3.1 WT disp", PURPLE, "--"),
    ]
    for jid, lbl, col, ls in pairs:
        y = CACHE[f"{jid}__f40_t"]
        t_cur = np.linspace(0.3, 30.0, len(y))
        ax.plot(t_cur, y, color=col, ls=ls, lw=1.9, label=lbl, alpha=0.92)
    ax.set_xlabel("CALVADOS-2 CG Simulation Time (ns)")
    ax.set_ylabel("Core Mass Fraction f_core40 (|z| <= 18.4 nm)")
    ax.set_title("C   Slab vs. Dispersed Convergence Audit (0–30 ns)", loc="left")
    ax.set_xlim(0, 30)
    ax.set_ylim(0.55, 1.03)
    ax.legend(loc="lower left", frameon=True, framealpha=0.93, fontsize=7.6, ncol=1)

    # Panel D: Sequence Electrostatics & Stickiness Mechanism Map
    ax = axs[1, 1]
    style_ax(ax)
    # Unique protein constructs from Table 2
    pts = [
        ("CaV3.2 I–II WT\n(Kp=1231, +6.1 mV)", +15.91, 0.4659, +6.11, 230, (-4, -26)),
        ("CaV3.2 I–II 6pS\n(Kp=52, +2.0 mV)", +4.20, 0.4617, +1.99, 170, (-8, 12)),
        ("CaV3.1 I–II WT\n(Kp=7.7, +1.0 mV)", +4.25, 0.4381, +0.96, 130, (12, -20)),
        ("CaV3.1 I–II 6pS\n(Kp=9.6, -2.5 mV)", -7.47, 0.4335, -2.53, 130, (-2, 16)),
        ("CACHD1 C-tail\n(Anionic Client)", -8.98, 0.4105, -2.0, 160, (4, -26)),
        ("CaV3.2 II–III\n(Repels CACHD1)", -6.43, 0.4203, -3.34, 110, (14, -24)),
        ("CaV3.1 C-tail\n(Repels CACHD1)", -5.31, 0.4323, -2.19, 105, (14, 2)),
        ("AKAP5\n(Like-Charge Repel)", +8.22, 0.3620, +4.87, 115, (-12, 10)),
    ]
    xs_p = [p[1] for p in pts]
    ys_p = [p[2] for p in pts]
    cs_p = [p[3] for p in pts]
    ss_p = [p[4] for p in pts]
    sc = ax.scatter(xs_p, ys_p, c=cs_p, s=ss_p, cmap="coolwarm", vmin=-5, vmax=7,
                    edgecolors=NAVY, linewidths=1.2, zorder=4)
    cb = plt.colorbar(sc, ax=ax, pad=0.02, shrink=0.88)
    cb.set_label("Core Donnan Potential V_m (mV)", fontsize=8.5, fontweight="bold")
    ax.axvline(0, color=SLATE, ls="--", lw=1.0, alpha=0.6)
    for lbl, x0, y0, _, _, (dx, dy) in pts:
        ax.annotate(lbl, (x0, y0), xytext=(dx, dy), textcoords="offset points",
                    fontsize=7.3, fontweight="bold", color=NAVY,
                    ha="center" if abs(dx) < 5 else ("left" if dx > 0 else "right"),
                    arrowprops=dict(arrowstyle="-", color=SLATE, lw=0.7, alpha=0.7))
    # Coacervation arrow between CaV3.2 WT and CACHD1 C-tail
    ax.annotate("", xy=(-8.4, 0.412), xytext=(15.0, 0.464),
                arrowprops=dict(arrowstyle="<->", color=TEAL, lw=1.8, ls="--"))
    ax.text(8.8, 0.412, "Opposite-Charge\nCoacervation (+15.9e ↔ −9.0e)", fontsize=7.6,
            fontweight="bold", color=TEAL, ha="center",
            bbox=dict(boxstyle="round,pad=0.22", fc="#F0FDFA", ec=TEAL, lw=0.9))
    ax.set_xlabel("Sequence Net Charge Q at pH 7.4 (e)")
    ax.set_ylabel("Mean CALVADOS-2 Stickiness Parameter λ")
    ax.set_title("D   Sequence Charge–Stickiness Map Explaining Isoform & Partner Rules", loc="left")
    ax.set_xlim(-12.5, 19.5)
    ax.set_ylim(0.348, 0.486)

    save_plate(fig, "Fig1_P25A_CaV32_vs_CaV31_GatingBrake_LLPS_and_Switches")


# =============================================================================
# FIG 2: SUITE P25A — CACHD1 ISOFORM SELECTIVITY & SALT/DONNAN SWEEP
# =============================================================================
def make_fig2():
    fig, axs = plt.subplots(2, 2, figsize=(15.8, 10.6))
    fig.subplots_adjust(hspace=0.36, wspace=0.26, top=0.89, bottom=0.07, left=0.06, right=0.97)
    fig.suptitle(
        "Suite P25A — CACHD1 C-Tail Selectively Co-Condenses With CaV3.2 I–II (47× > CaV3.1)\n"
        "Charge-Complementary Complex Coacervation Abolished by CaMKII 6pS (−3.6 mV Flip) & 300 mM Salt Kill-Switch",
        fontsize=12.4, fontweight="bold", color=NAVY, y=0.975
    )

    # Panel A: CACHD1 spatial profiles across partner scaffolds
    ax = axs[0, 0]
    style_ax(ax)
    ax.axvspan(-7.4, 7.4, color="#ECFDF5", alpha=0.55, label="Scaffold Core Window")
    curves = [
        ("P25A_17_CaV32_CACHD1_60mM_Hypotonic_slab", "CaV3.2 + CACHD1 60 mM (f40=0.932, Vd=+8.98 mV)", TEAL, "-", 2.3),
        ("P25A_07_CaV32_WT_plus_CACHD1_Ctail_slab", "CaV3.2 WT + CACHD1 150 mM (Kp=132.8, r=+0.975)", BLUE, "-", 2.3),
        ("P25A_08_CaV32_WT_plus_CACHD1_Ctail_disp", "CaV3.2 WT + CACHD1 disp (r=+0.948, Vd=+2.64 mV)", "#38BDF8", "--", 1.8),
        ("P25A_09_CaV32_6pS_plus_CACHD1_Ctail_slab", "CaV3.2 6pS + CACHD1 (Kp=11.3 [−12×], Vd=−0.97 mV)", AMBER, "-", 2.0),
        ("P25A_15_CaV31_WT_plus_CACHD1_Ctail_slab", "CaV3.1 WT + CACHD1 (Kp=2.82 [−47×], Vd=−0.93 mV)", PURPLE, "-.", 2.0),
        ("P25A_18_CaV32_CACHD1_300mM_HighSalt_slab", "CaV3.2 + CACHD1 300 mM (Kp=3.31 [−40×], Vd=+0.21)", RED, ":", 2.1),
    ]
    for jid, lbl, col, ls, lw in curves:
        ax.plot(CACHE[f"{jid}__z_nm"], CACHE[f"{jid}__foc_eq"], color=col, ls=ls, lw=lw, label=lbl)
    ax.set_xlabel("Slab Coordinate Relative to Scaffold Center z (nm)")
    ax.set_ylabel("CACHD1 C-Tail Concentration (mg/mL)")
    ax.set_title("A   CACHD1 C-Tail Recruitment Profiles Across Scaffolds & Ionic Strength", loc="left")
    ax.set_xlim(-46, 46)
    ax.set_ylim(0, 102)
    ax.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=7.4)

    # Panel B: Selectivity bar chart (log Kp + f40 + r_coloc)
    ax = axs[0, 1]
    style_ax(ax)
    sel = [
        ("P25A_07_CaV32_WT_plus_CACHD1_Ctail_slab", "CaV3.2 I–II\n+CACHD1\n(150 mM)", BLUE),
        ("P25A_17_CaV32_CACHD1_60mM_Hypotonic_slab", "CaV3.2 I–II\n+CACHD1\n(60 mM)", TEAL),
        ("P25A_09_CaV32_6pS_plus_CACHD1_Ctail_slab", "CaV3.2 6pS\n+CACHD1\n(−12×)", AMBER),
        ("P25A_08_CaV32_WT_plus_CACHD1_Ctail_disp", "CaV3.2 WT\n+CACHD1\n(disp)", "#38BDF8"),
        ("P25A_10_CaV32_II_III_plus_CACHD1_slab", "CaV3.2 II–III\n+CACHD1\n(−39×)", SLATE),
        ("P25A_18_CaV32_CACHD1_300mM_HighSalt_slab", "CaV3.2 WT\n+CACHD1\n(300 mM)", RED),
        ("P25A_15_CaV31_WT_plus_CACHD1_Ctail_slab", "CaV3.1 I–II\n+CACHD1\n(−47×)", PURPLE),
        ("P25A_11_CaV32_plus_AKAP5_slab", "CaV3.2 WT\n+AKAP5\n(−72×)", "#EC4899"),
        ("P25A_16_CaV31_Ctail_plus_CACHD1_slab", "CaV3.1 CT\n+CACHD1\n(−91×)", "#64748B"),
    ]
    xs = np.arange(len(sel))
    kps = [float(T2_BY[j]["Kp_raw_unclipped"]) for j, _, _ in sel]
    rcols = [float(T2_BY[j]["r_coloc_scaf_focal"]) for j, _, _ in sel]
    f40s = [float(T2_BY[j]["f_core40_focal"]) for j, _, _ in sel]
    ax.bar(xs, kps, width=0.62, color=[c for _, _, c in sel], alpha=0.90, edgecolor=NAVY, lw=0.7)
    ax.set_yscale("log")
    ax.set_ylim(0.8, 420)
    ax.axhline(1.0, color=SLATE, ls="--", lw=1.0)
    for i, (kp, rc, f4) in enumerate(zip(kps, rcols, f40s)):
        ax.text(i, kp * 1.15, f"{kp:.1f}\nr={rc:.2f}", ha="center", va="bottom",
                fontsize=7.3, fontweight="bold", color=NAVY)
    ax.set_xticks(xs)
    ax.set_xticklabels([l for _, l, _ in sel], fontsize=7.4)
    ax.set_ylabel("Unclipped Partner Partition Coefficient Kp (log)")
    ax.set_title("B   47× CaV3.2 vs CaV3.1 Selectivity & Negative-Control Partners", loc="left")

    # Panel C: Exact-Debye Salt/Osmotic Kill-Switch (60 -> 150 -> 300 mM)
    ax = axs[1, 0]
    style_ax(ax)
    salt_ids = [
        "P25A_17_CaV32_CACHD1_60mM_Hypotonic_slab",
        "P25A_07_CaV32_WT_plus_CACHD1_Ctail_slab",
        "P25A_18_CaV32_CACHD1_300mM_HighSalt_slab",
    ]
    salts = [60, 150, 300]
    lds = [float(T2_BY[j]["debye_length_nm"]) for j in salt_ids]
    vds = [float(T2_BY[j]["donnan_Vm_core_mV"]) for j in salt_ids]
    vd_sems = [float(T2_BY[j]["donnan_Vm_SEM_mV"]) for j in salt_ids]
    f40_s = [float(T2_BY[j]["f_core40_focal"]) for j in salt_ids]
    f40_sems = [float(T2_BY[j]["f_core40_focal_SEM"]) for j in salt_ids]
    r_s = [float(T2_BY[j]["r_coloc_scaf_focal"]) for j in salt_ids]

    l1 = ax.errorbar(salts, vds, yerr=vd_sems, marker="o", ms=8, lw=2.4, color=BLUE, capsize=4,
                     label="Core Donnan Potential V_m (mV)")
    ax.set_xlabel("Monovalent Ionic Strength [KCl] (mM)  |  Exact Debye Screening λ_D")
    ax.set_ylabel("Core Donnan Potential V_m (mV)", color=BLUE)
    ax.tick_params(axis="y", labelcolor=BLUE)
    ax.set_xticks(salts)
    ax.set_xticklabels([f"{s} mM\n(λ_D={ld:.3f} nm)" for s, ld in zip(salts, lds)], fontsize=8.4)
    ax.set_xlim(35, 330)
    ax.set_ylim(-0.8, 12.0)
    vd_offsets = [(24, 5), (18, 10), (-16, 12)]
    for (s, v), (dx, dy) in zip(zip(salts, vds), vd_offsets):
        ax.annotate(f"+{v:.2f} mV", (s, v), xytext=(dx, dy), textcoords="offset points",
                    ha="center", fontsize=8.2, fontweight="bold", color=BLUE,
                    bbox=dict(boxstyle="round,pad=0.14", fc="white", ec="#BAE6FD", alpha=0.90))

    ax2 = ax.twinx()
    ax2.spines["top"].set_visible(False)
    l2 = ax2.errorbar(salts, f40_s, yerr=f40_sems, marker="s", ms=7.5, lw=2.2, ls="--", color=RED, capsize=4,
                      label="CACHD1 Core Fraction f_core40")
    l3 = ax2.plot(salts, r_s, marker="^", ms=7.5, lw=1.9, ls=":", color=TEAL, label="Spatial Colocalization r(CaV3.2, CACHD1)")
    ax2.set_ylabel("Core Fraction f_core40  /  Spatial Colocalization r", color=RED)
    ax2.tick_params(axis="y", labelcolor=RED)
    ax2.set_ylim(0.45, 1.07)
    for s, f4, rc in zip(salts, f40_s, r_s):
        ax2.annotate(f"f40={f4:.3f}\nr={rc:.3f}", (s, min(f4, rc)), xytext=(0, -30), textcoords="offset points",
                     ha="center", fontsize=7.5, fontweight="bold", color=NAVY,
                     bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="#CBD5E1", alpha=0.90))
    lines = [l1, l2, l3[0]]
    ax.legend(lines, [l.get_label() for l in lines], loc="upper right", frameon=True, framealpha=0.93, fontsize=7.8)
    ax.set_title("C   Salt / Osmotic Kill-Switch Proves Electrostatic Coacervation", loc="left")

    # Panel D: Complete 18-Run Electrostatic-Thermodynamic Landscape (Vd vs DeltaG)
    ax = axs[1, 1]
    style_ax(ax)
    ax.axvline(0, color=SLATE, ls="--", lw=1.0, alpha=0.65)
    ax.axhline(0, color=SLATE, ls=":", lw=0.9, alpha=0.5)
    ax.axvspan(0, 10.5, color="#EFF6FF", alpha=0.45)
    ax.axvspan(-4.5, 0, color="#FEF2F2", alpha=0.45)
    ax.text(5.2, 1.35, "Cationic Core Basin\n(Recruits Anionic CACHD1)", ha="center", va="center", fontsize=7.9, fontweight="bold", color=BLUE)
    ax.text(-2.2, 1.35, "Anionic / Phospho-Flipped\n(Weak / Repulsive)", ha="center", va="center", fontsize=7.9, fontweight="bold", color=RED)

    label_map = {
        "P25A_01_CaV32_I_II_WT_slab": ("CaV3.2 WT slab", (8, -6)),
        "P25A_02_CaV32_I_II_WT_disp": ("CaV3.2 WT disp", (-10, 4)),
        "P25A_03_CaV32_I_II_6pS_CaMKII_slab": ("CaV3.2 6pS", (-10, -14)),
        "P25A_05_CaV32_CAE_C456S_slab": ("C456S", (-4, 10)),
        "P25A_06_CaV32_CAE_R788C_slab": ("R788C", (8, -10)),
        "P25A_07_CaV32_WT_plus_CACHD1_Ctail_slab": ("CaV3.2+CACHD1\n(150mM)", (10, -10)),
        "P25A_09_CaV32_6pS_plus_CACHD1_Ctail_slab": ("6pS+CACHD1\n(Vd flip!)", (-8, -16)),
        "P25A_10_CaV32_II_III_plus_CACHD1_slab": ("II–III+CACHD1", (8, -12)),
        "P25A_11_CaV32_plus_AKAP5_slab": ("+AKAP5", (8, -6)),
        "P25A_12_CaV31_I_II_WT_slab": ("CaV3.1 WT", (10, -10)),
        "P25A_14_CaV31_I_II_6pS_slab": ("CaV3.1 6pS", (-6, 12)),
        "P25A_15_CaV31_WT_plus_CACHD1_Ctail_slab": ("CaV3.1+CACHD1", (-10, 12)),
        "P25A_17_CaV32_CACHD1_60mM_Hypotonic_slab": ("60mM Hypo", (-10, -15)),
        "P25A_18_CaV32_CACHD1_300mM_HighSalt_slab": ("300mM Salt", (10, 10)),
    }
    for r in T2:
        jid = r["job_id"]
        vd = float(r["donnan_Vm_core_mV"])
        dg = float(r["deltaG_raw_kJ_mol"])
        is_c1 = r["focal_species"] == "CACHD1_CT"
        col = TEAL if is_c1 else (PURPLE if "CaV31" in jid else BLUE)
        mk = "D" if is_c1 else "o"
        ax.scatter(vd, dg, s=75, color=col, marker=mk, edgecolors=NAVY, lw=0.9, zorder=4)
        if jid in label_map:
            txt, (dx, dy) = label_map[jid]
            ax.annotate(txt, (vd, dg), xytext=(dx, dy), textcoords="offset points",
                        fontsize=7.3, fontweight="bold", color=NAVY,
                        ha="left" if dx >= 0 else "right",
                        arrowprops=dict(arrowstyle="-", color=SLATE, lw=0.6, alpha=0.65))
    # Phospho-flip arrow P25A_07 -> P25A_09
    r7, r9 = T2_BY["P25A_07_CaV32_WT_plus_CACHD1_Ctail_slab"], T2_BY["P25A_09_CaV32_6pS_plus_CACHD1_Ctail_slab"]
    ax.annotate("", xy=(float(r9["donnan_Vm_core_mV"]), float(r9["deltaG_raw_kJ_mol"])),
                xytext=(float(r7["donnan_Vm_core_mV"]), float(r7["deltaG_raw_kJ_mol"])),
                arrowprops=dict(arrowstyle="->", color=AMBER, lw=2.0))
    ax.set_xlabel("Core Donnan Potential V_m (mV)")
    ax.set_ylabel("Transfer Free Energy ΔG = −RT ln(Kp) (kJ/mol)")
    ax.set_title("D   18-Run P25A Electrostatic–Thermodynamic Phase Landscape", loc="left")
    ax.set_xlim(-4.4, 10.2)
    ax.set_ylim(-20.2, 2.8)

    save_plate(fig, "Fig2_P25A_CACHD1_Isoform_Selectivity_and_Salt_Donnan_Sweep")


# =============================================================================
# FIG 3: SUITE P25B — 9AYG CaV3.2 DIII M1549V GoF RIGIDIFICATION (n=3)
# =============================================================================
def make_fig3():
    fig, axs = plt.subplots(2, 2, figsize=(15.8, 10.6))
    fig.subplots_adjust(hspace=0.36, wspace=0.25, top=0.89, bottom=0.07, left=0.06, right=0.97)
    fig.suptitle(
        "Suite P25B — 9AYG Human CaV3.2 DIII (1388–1564) Explicit-Water MD (15 ns, Uniform n = 3)\n"
        "Gain-of-Function M1549V Hydrophobically Locks DIII Near Cryo-EM (−3.91 Å RMSD, p = 0.0048**, g = −3.71; S6 Gate p_Welch = 0.033*)",
        fontsize=12.0, fontweight="bold", color=NAVY, y=0.975
    )

    wt_ids = [f"P25B_0{i}_9AYG_CaV32_DIII_WT_rep{i-6}" for i in (7, 8, 9)]
    mv_ids = [f"P25B_{i}_9AYG_CaV32_DIII_M1549V_GoF_rep{i-9}" for i in (10, 11, 12)]
    t_ns = CACHE[f"{wt_ids[0]}__t_ns"]

    # Panel A: RMSD(t) trajectories
    ax = axs[0, 0]
    style_ax(ax)
    ax.axvspan(7.5, 15.0, color="#F1F5F9", alpha=0.85, label="Equilibrated Window (7.5–15.0 ns)")
    wt_r = np.array([CACHE[f"{j}__rmsd_full_vor_t"] for j in wt_ids])
    mv_r = np.array([CACHE[f"{j}__rmsd_full_vor_t"] for j in mv_ids])
    for i in range(3):
        ax.plot(t_ns, wt_r[i], color=BLUE, lw=1.0, alpha=0.40)
        ax.plot(t_ns, mv_r[i], color=RED, lw=1.0, alpha=0.40)
    ax.plot(t_ns, wt_r.mean(0), color=BLUE, lw=2.5, label="9AYG DIII WT (n=3): 9.21 ± 0.68 Å")
    ax.fill_between(t_ns, wt_r.mean(0) - wt_r.std(0, ddof=1)/np.sqrt(3),
                    wt_r.mean(0) + wt_r.std(0, ddof=1)/np.sqrt(3), color=BLUE, alpha=0.18)
    ax.plot(t_ns, mv_r.mean(0), color=RED, lw=2.5, label="9AYG DIII M1549V GoF (n=3): 5.30 ± 0.12 Å")
    ax.fill_between(t_ns, mv_r.mean(0) - mv_r.std(0, ddof=1)/np.sqrt(3),
                    mv_r.mean(0) + mv_r.std(0, ddof=1)/np.sqrt(3), color=RED, alpha=0.18)
    ax.annotate("−3.91 Å (−42.5%) Rigidification\nZero Replicate Overlap\np_stud=0.0048**, p_Welch=0.0258*\nHedges' g = −3.71",
                xy=(11.5, 5.4), xytext=(6.2, 1.3), fontsize=8.1, fontweight="bold", color=RED,
                bbox=dict(boxstyle="round,pad=0.3", fc="#FEF2F2", ec=RED, lw=1.0),
                arrowprops=dict(arrowstyle="->", color=RED, lw=1.4))
    ax.set_xlabel("Explicit-Water MD Time (ns, Amber14 / TIP3P-FB / 150 mM KCl)")
    ax.set_ylabel("Backbone Cα RMSD vs. Cryo-EM (Å)")
    ax.set_title("A   Global Backbone RMSD Trajectories (All 3 Replicates + Mean ± SEM)", loc="left")
    ax.set_xlim(0, 15)
    ax.set_ylim(0, 13.5)
    ax.legend(loc="upper left", frameon=True, framealpha=0.93, fontsize=8.0)

    # Panel B: Per-residue cryo-EM deviation profile across DIII (1388-1564)
    ax = axs[0, 1]
    style_ax(ax)
    res = CACHE["9AYG_resA"]
    dwt = CACHE["9AYG_dev_WT"]
    dmv = CACHE["9AYG_dev_M1549V"]
    motifs = [
        (1388, 1415, "#FEF3C7", "S4/S4–S5"),
        (1416, 1445, "#E0F2FE", "DIII-S5"),
        (1446, 1510, "#F3E8FF", "P-Loop/Turret"),
        (1511, 1535, "#DCFCE7", "SF-P2"),
        (1536, 1564, "#FEE2E2", "DIII-S6 Gate"),
    ]
    for lo, hi, fc, lbl in motifs:
        ax.axvspan(lo, hi, color=fc, alpha=0.55)
        ax.text(0.5*(lo+hi), 22.8, lbl, ha="center", va="top", fontsize=7.6, fontweight="bold", color=SLATE)
    ax.axvline(1549, color=RED, ls="--", lw=1.6, zorder=5)
    ax.text(1548, 16.5, "M1549V\nGate Locus", ha="right", fontsize=7.8, fontweight="bold", color=RED,
            bbox=dict(boxstyle="round,pad=0.2", fc="white", ec=RED, lw=0.8))
    ax.plot(res, dwt.mean(0), color=BLUE, lw=2.2, label="WT (n=3) Mean ± SEM")
    ax.fill_between(res, dwt.mean(0) - dwt.std(0, ddof=1)/np.sqrt(3),
                    dwt.mean(0) + dwt.std(0, ddof=1)/np.sqrt(3), color=BLUE, alpha=0.20)
    ax.plot(res, dmv.mean(0), color=RED, lw=2.2, label="M1549V GoF (n=3) Mean ± SEM")
    ax.fill_between(res, dmv.mean(0) - dmv.std(0, ddof=1)/np.sqrt(3),
                    dmv.mean(0) + dmv.std(0, ddof=1)/np.sqrt(3), color=RED, alpha=0.20)
    ax.set_xlabel("Human CaV3.2 DIII Residue Number (9AYG Chain A)")
    ax.set_ylabel("Equilibrated Per-Residue Deviation from Cryo-EM (Å)")
    ax.set_title("B   Per-Residue Rigidification Across S4–S5, S5, P-Loop & DIII-S6 Gate", loc="left")
    ax.set_xlim(1386, 1566)
    ax.set_ylim(0, 24.5)
    ax.legend(loc="upper center", bbox_to_anchor=(0.52, 0.88), frameon=True, framealpha=0.92, fontsize=8.0)

    # Panel C: Domain-level bar + individual replicate dots
    ax = axs[1, 0]
    style_ax(ax)
    doms = [
        ("Global\nRMSD", "voronoi_full_rmsd_eq_A", "p=0.0048**\n(W: 0.026*)"),
        ("S4/S4–S5\n1388–1415", "DIII_S4_S45_dev_A", "p=0.0395*\n(−5.03 Å)"),
        ("DIII-S5\n1416–1445", "DIII_S5_dev_A", "p=0.0355*\n(−2.17 Å)"),
        ("P-Loop\n1446–1510", "DIII_Ploop_dev_A", "p=0.0558\n(−3.82 Å)"),
        ("SF-P2\n1511–1535", "DIII_SF_P2_dev_A", "p=0.118\n(−3.01 Å)"),
        ("DIII-S6 Gate\n1536–1564", "DIII_S6_Gate_dev_A", "p=0.0155*\n(W: 0.033*)"),
    ]
    xs = np.arange(len(doms))
    w = 0.34
    for i, (lbl, col_key, ptxt) in enumerate(doms):
        wv = np.array([float(T3_BY[j][col_key]) for j in wt_ids])
        mv = np.array([float(T3_BY[j][col_key]) for j in mv_ids])
        ax.bar(i - w/2, wv.mean(), width=w, yerr=wv.std(ddof=1)/np.sqrt(3), color=BLUE, alpha=0.82,
               edgecolor=NAVY, lw=0.7, capsize=3, label="WT (n=3)" if i == 0 else "")
        ax.bar(i + w/2, mv.mean(), width=w, yerr=mv.std(ddof=1)/np.sqrt(3), color=RED, alpha=0.85,
               edgecolor=NAVY, lw=0.7, capsize=3, label="M1549V GoF (n=3)" if i == 0 else "")
        ax.scatter(np.full(3, i - w/2) + np.array([-0.05, 0, 0.05]), wv, color=NAVY, s=22, zorder=5)
        ax.scatter(np.full(3, i + w/2) + np.array([-0.05, 0, 0.05]), mv, color=NAVY, s=22, zorder=5)
        ymax = max(wv.max(), mv.max()) + 0.8
        ax.text(i, ymax, ptxt, ha="center", va="bottom", fontsize=7.5,
                fontweight="bold", color=RED if "*" in ptxt else SLATE)
    ax.set_xticks(xs)
    ax.set_xticklabels([d[0] for d in doms], fontsize=8.1)
    ax.set_ylabel("Equilibrated Backbone Deviation vs. Cryo-EM (Å)")
    ax.set_title("C   Motif-Resolved Replicate Audit (n = 3 Dots + Mean ± SEM)", loc="left")
    ax.set_ylim(0, 21.8)
    ax.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=8.2)

    # Panel D: Radius of Gyration Rg(t) showing M1549V locks cryo-EM compactness
    ax = axs[1, 1]
    style_ax(ax)
    wt_rg = np.array([CACHE[f"{j}__rg_A_t"] for j in wt_ids])
    mv_rg = np.array([CACHE[f"{j}__rg_A_t"] for j in mv_ids])
    rg0 = float(wt_rg[0, 0])
    ax.axhline(rg0, color=NAVY, ls="--", lw=1.4, label=f"9AYG Apo Cryo-EM Reference Rg0 = {rg0:.2f} Å")
    ax.axvspan(7.5, 15.0, color="#F1F5F9", alpha=0.85)
    for i in range(3):
        ax.plot(t_ns, wt_rg[i], color=BLUE, lw=0.9, alpha=0.35)
        ax.plot(t_ns, mv_rg[i], color=RED, lw=0.9, alpha=0.35)
    ax.plot(t_ns, wt_rg.mean(0), color=BLUE, lw=2.4, label=f"WT (n=3) Rg_eq = {wt_rg[:,75:].mean():.2f} ± 1.31 Å (Swelling)")
    ax.fill_between(t_ns, wt_rg.mean(0) - wt_rg.std(0, ddof=1)/np.sqrt(3),
                    wt_rg.mean(0) + wt_rg.std(0, ddof=1)/np.sqrt(3), color=BLUE, alpha=0.16)
    ax.plot(t_ns, mv_rg.mean(0), color=RED, lw=2.4, label=f"M1549V (n=3) Rg_eq = {mv_rg[:,75:].mean():.2f} ± 0.63 Å (Locked)")
    ax.fill_between(t_ns, mv_rg.mean(0) - mv_rg.std(0, ddof=1)/np.sqrt(3),
                    mv_rg.mean(0) + mv_rg.std(0, ddof=1)/np.sqrt(3), color=RED, alpha=0.16)
    # Mechanistic summary box
    s6_wt = np.mean([float(T3_BY[j]["hinge_or_S6_angle_eq_deg"]) for j in wt_ids])
    s6_mv = np.mean([float(T3_BY[j]["hinge_or_S6_angle_eq_deg"]) for j in mv_ids])
    box_txt = (
        "All-Atom M1549V GoF Mechanism:\n"
        "• β-Branched Val1549 locks DIII-S6/S5/P-loop packing\n"
        f"  at exact Cryo-EM Rg ({mv_rg[:,75:].mean():.2f} vs {rg0:.2f} Å).\n"
        f"• DIII-S6 bend @ 1549: WT {s6_wt:.1f}° vs M1549V {s6_mv:.1f}°.\n"
        "• Explains slowed inactivation & hyperpolarized GoF Ca²⁺."
    )
    ax.text(0.03, 0.05, box_txt, transform=ax.transAxes, fontsize=7.8, color=NAVY, va="bottom",
            bbox=dict(boxstyle="round,pad=0.32", fc="#FFFBEB", ec=AMBER, lw=1.0))
    ax.set_xlabel("Explicit-Water MD Time (ns)")
    ax.set_ylabel("Domain III Radius of Gyration Rg (Å)")
    ax.set_title("D   Hydrophobic Core Packing: M1549V Locks Cryo-EM Compactness", loc="left")
    ax.set_xlim(0, 15)
    ax.set_ylim(19.5, 29.0)
    ax.legend(loc="upper left", frameon=True, framealpha=0.92, fontsize=7.9)

    save_plate(fig, "Fig3_P25B_9AYG_CaV32_DIII_M1549V_GoF_Rigidification")


# =============================================================================
# FIG 4: SUITE P25B — 9EQ6 CACHD1-FZD5 VORONOI AUDIT & RIGID DOCKING DYNAMICS
# =============================================================================
def make_fig4():
    fig, axs = plt.subplots(2, 2, figsize=(15.8, 10.6))
    fig.subplots_adjust(hspace=0.36, wspace=0.25, top=0.89, bottom=0.07, left=0.06, right=0.97)
    fig.suptitle(
        "Suite P25B — 9EQ6 Human CACHD1–FZD5 ECD Critical PBC Audit & Dynamics (15 ns, Uniform n = 3)\n"
        "27-Image Voronoi Unwrapping Resolves Dodecahedral Wrapping Jumps in rep1/rep3 — Proving Rigid Lock-and-Key Docking",
        fontsize=12.0, fontweight="bold", color=NAVY, y=0.975
    )

    b_ids = [f"P25B_0{i}_9EQ6_CACHD1_FZD5_Bound_rep{i}" for i in (1, 2, 3)]
    a_ids = [f"P25B_0{i}_9EQ6_CACHD1_Apo_rep{i-3}" for i in (4, 5, 6)]
    t_ns = CACHE[f"{b_ids[0]}__t_ns"]

    # Panel A: Before vs After Voronoi PBC Audit (Latch 2 A:890-B:90)
    ax = axs[0, 0]
    style_ax(ax)
    ax.plot(t_ns, CACHE[f"{b_ids[0]}__l2_nai_t"], color=RED, ls="--", lw=1.6, alpha=0.80,
            label="Runner Naive Fractional Round — rep1 (Fake 83.6 Å Jump!)")
    ax.plot(t_ns, CACHE[f"{b_ids[2]}__l2_nai_t"], color=AMBER, ls=":", lw=1.6, alpha=0.85,
            label="Runner Naive Fractional Round — rep3 (Fake 45.0 Å Jump!)")
    for idx, (jid, col, lbl) in enumerate(zip(b_ids, [TEAL, BLUE, PURPLE],
                                              ["Voronoi Corrected — rep1 (20.2 Å)", "Voronoi Corrected — rep2 (18.4 Å)", "Voronoi Corrected — rep3 (19.3 Å)"])):
        ax.plot(t_ns, CACHE[f"{jid}__l2_vor_t"], color=col, lw=2.2, label=lbl)
    ax.annotate("Rhombic-Dodecahedron Voronoi Bug:\nNaive round(d_com @ inv_B) teleports\nChain A by 1 lattice vector (~71–101 Å)\neven though A–B stays bound!",
                xy=(9.2, 82.0), xytext=(1.2, 48.0), fontsize=7.9, fontweight="bold", color=RED,
                bbox=dict(boxstyle="round,pad=0.3", fc="#FEF2F2", ec=RED, lw=0.95),
                arrowprops=dict(arrowstyle="->", color=RED, lw=1.3))
    ax.set_xlabel("Explicit-Water MD Time (ns)")
    ax.set_ylabel("Interface Latch 2 Distance A:890 – B:90 (Å)")
    ax.set_title("A   Before vs. After 27-Image Voronoi Audit (Resolves P25B_01/03)", loc="left")
    ax.set_xlim(0, 15)
    ax.set_ylim(10, 108)
    ax.legend(loc="upper left", frameon=True, framealpha=0.93, fontsize=7.3)

    # Panel B: Minimum-image A-B COM separation & contact counts (all 3 reps bound!)
    ax = axs[0, 1]
    style_ax(ax)
    ax.axvspan(7.5, 15.0, color="#F1F5F9", alpha=0.85)
    cols3 = [TEAL, BLUE, PURPLE]
    for i, (jid, col) in enumerate(zip(b_ids, cols3)):
        ax.plot(t_ns, CACHE[f"{jid}__ab_com_vor_t"], color=col, lw=2.1,
                label=f"rep{i+1} A–B COM Dist (eq={T3_BY[jid]['AB_COM_dist_voronoi_eq_A']} Å)")
    ax.set_xlabel("Explicit-Water MD Time (ns)")
    ax.set_ylabel("True Min-Image CACHD1–FZD5 COM Dist (Å)", color=BLUE)
    ax.tick_params(axis="y", labelcolor=BLUE)
    ax.set_ylim(30, 44)
    ax.set_xlim(0, 15)

    ax2 = ax.twinx()
    ax2.spines["top"].set_visible(False)
    for i, (jid, col) in enumerate(zip(b_ids, cols3)):
        ax2.plot(t_ns, CACHE[f"{jid}__ab_contacts_t"], color=col, lw=1.5, ls="--", alpha=0.75,
                 label=f"rep{i+1} Contacts <=8 Å (eq={T3_BY[jid]['AB_contacts_le8A_eq']})")
    ax2.set_ylabel("Persistent A–B Cα Contacts <= 8.0 Å (dashed)", color=SLATE)
    ax2.set_ylim(0, 58)
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, loc="lower left", ncol=2, frameon=True, framealpha=0.92, fontsize=6.9)
    ax.set_title("B   Zero Complex Dissociation Across All 3 Replicates (31.4 ± 5.4 Contacts)", loc="left")

    # Panel C: Per-residue Chain-A RMSF (FZD5-Bound vs Apo) + 16 FZD5 contact markers
    ax = axs[1, 0]
    style_ax(ax)
    resA = CACHE["9EQ6_resA"]
    occ = CACHE["9EQ6_iface_occ"]
    rb = CACHE["9EQ6_rmsf_Bound"]
    ra = CACHE["9EQ6_rmsf_Apo"]
    ax.axvspan(870, 910, color="#E0F2FE", alpha=0.55, label="Region 1 Coiled (870–910)")
    ax.axvspan(945, 985, color="#FEF3C7", alpha=0.65, label="Region 2 FZD5 Helix (945–985)")
    ax.plot(resA, ra.mean(0), color=SLATE, lw=2.0, label="9EQ6 CACHD1 Apo (n=3)")
    ax.fill_between(resA, ra.mean(0) - ra.std(0, ddof=1)/np.sqrt(3),
                    ra.mean(0) + ra.std(0, ddof=1)/np.sqrt(3), color=SLATE, alpha=0.18)
    ax.plot(resA, rb.mean(0), color=TEAL, lw=2.0, label="9EQ6 CACHD1 + FZD5 Bound (n=3)")
    ax.fill_between(resA, rb.mean(0) - rb.std(0, ddof=1)/np.sqrt(3),
                    rb.mean(0) + rb.std(0, ddof=1)/np.sqrt(3), color=TEAL, alpha=0.20)
    iface_res = resA[occ >= 0.50]
    ax.scatter(iface_res, np.full(len(iface_res), 4.45), marker="v", s=34, color=AMBER, edgecolors=NAVY, lw=0.5,
               zorder=5, label=f"Persistent FZD5 Contacts >=50% (n={len(iface_res)})")
    ax.set_xlabel("Human CACHD1 ECD Residue Number (9EQ6 Chain A: 750–1080)")
    ax.set_ylabel("Chain-A Aligned Per-Residue RMSF (Å)")
    ax.set_title("C   Per-Residue CACHD1 ECD Dynamics: Pre-Organized Binding Surface", loc="left")
    ax.set_xlim(748, 1082)
    ax.set_ylim(0, 4.95)
    ax.legend(loc="upper left", frameon=True, framealpha=0.92, fontsize=7.4, ncol=2)

    # Panel D: Lock-and-Key Summary Comparison (Apo vs Bound, n=3)
    ax = axs[1, 1]
    style_ax(ax)
    metrics_9eq6 = [
        ("ChA RMSD\n(Å)", [float(T3_BY[j]["voronoi_chainA_rmsd_eq_A"]) for j in a_ids],
         [float(T3_BY[j]["voronoi_chainA_rmsd_eq_A"]) for j in b_ids], "p=0.87 NS"),
        ("16-Res Iface\nRMSF (Å)", ra[:, occ >= 0.50].mean(1), rb[:, occ >= 0.50].mean(1), "p=0.48 NS"),
        ("Region 1\nRMSF (Å)", [float(T3_BY[j]["chainA_rmsf_region1_A"]) for j in a_ids],
         [float(T3_BY[j]["chainA_rmsf_region1_A"]) for j in b_ids], "p=0.78 NS"),
        ("Region 2\nRMSF (Å)", [float(T3_BY[j]["chainA_rmsf_region2_A"]) for j in a_ids],
         [float(T3_BY[j]["chainA_rmsf_region2_A"]) for j in b_ids], "p=0.41 NS"),
        ("Global ChA\nRMSF (Å)", [float(T3_BY[j]["chainA_rmsf_global_A"]) for j in a_ids],
         [float(T3_BY[j]["chainA_rmsf_global_A"]) for j in b_ids], "p=0.59 NS"),
        ("Latch 1 / 5\n(A:883-960)", [float(T3_BY[j]["latch1_voronoi_eq_A"])/5.0 for j in a_ids],
         [float(T3_BY[j]["latch1_voronoi_eq_A"])/5.0 for j in b_ids], "p=0.77 NS"),
    ]
    xs = np.arange(len(metrics_9eq6))
    w = 0.34
    for i, (lbl, av, bv, ptxt) in enumerate(metrics_9eq6):
        av, bv = np.asarray(av), np.asarray(bv)
        ax.bar(i - w/2, av.mean(), width=w, yerr=av.std(ddof=1)/np.sqrt(3), color=SLATE, alpha=0.75,
               edgecolor=NAVY, lw=0.7, capsize=3, label="9EQ6 Apo (n=3)" if i == 0 else "")
        ax.bar(i + w/2, bv.mean(), width=w, yerr=bv.std(ddof=1)/np.sqrt(3), color=TEAL, alpha=0.85,
               edgecolor=NAVY, lw=0.7, capsize=3, label="9EQ6 + FZD5 Bound (n=3)" if i == 0 else "")
        ax.scatter(np.full(3, i - w/2) + np.array([-0.05, 0, 0.05]), av, color=NAVY, s=20, zorder=5)
        ax.scatter(np.full(3, i + w/2) + np.array([-0.05, 0, 0.05]), bv, color=NAVY, s=20, zorder=5)
        ax.text(i, max(av.max(), bv.max()) + 0.22, ptxt, ha="center", va="bottom",
                fontsize=7.6, fontweight="bold", color=SLATE)
    hinge_a = np.mean([float(T3_BY[j]["hinge_or_S6_angle_eq_deg"]) for j in a_ids])
    hinge_b = np.mean([float(T3_BY[j]["hinge_or_S6_angle_eq_deg"]) for j in b_ids])
    ax.text(0.51, 0.96,
            f"Inter-Lobe Hinge: Apo = {hinge_a:.1f}° vs Bound = {hinge_b:.1f}° (p = 0.50 NS)\n"
            "Rigid lock-and-key Wnt/FZD5 dock — isoform selectivity lives in C-tail (P25A)!",
            transform=ax.transAxes, ha="center", va="top", fontsize=7.4, fontweight="bold", color=NAVY,
            bbox=dict(boxstyle="round,pad=0.25", fc="#F0FDFA", ec=TEAL, lw=0.95))
    ax.set_xticks(xs)
    ax.set_xticklabels([m[0] for m in metrics_9eq6], fontsize=8.0)
    ax.set_ylabel("Equilibrated Structural Metric (Å, Latch 1 ÷ 5)")
    ax.set_title("D   Voronoi-Corrected Apo vs. FZD5-Bound Statistical Audit (n = 3)", loc="left")
    ax.set_ylim(0, 6.1)
    ax.legend(loc="upper right", bbox_to_anchor=(0.99, 0.81), frameon=True, framealpha=0.92, fontsize=8.0)

    save_plate(fig, "Fig4_P25B_9EQ6_CACHD1_FZD5_Voronoi_Audit_and_Dynamics")


# =============================================================================
# FIG 5: SUITE P25C — 6 T-TYPE AED PARTITIONING & CONDENSATE INTEGRITY AUDIT
# =============================================================================
def make_fig5():
    fig, axs = plt.subplots(2, 2, figsize=(15.8, 10.6))
    fig.subplots_adjust(hspace=0.36, wspace=0.26, top=0.89, bottom=0.07, left=0.06, right=0.97)
    fig.suptitle(
        "Suite P25C — Clinical T-Type AED Partitioning in CaV3.2 + CACHD1 Condensates (6 × 30 ns Exact-λ_D CG)\n"
        "Zero Lysosomal Sink Across All 6 AEDs; Valproate (−1e) & TTA-P2 Access Core Freely vs. Mild Steric Depletion of Bulky Z944",
        fontsize=12.0, fontweight="bold", color=NAVY, y=0.975
    )

    cols6 = [BLUE, PURPLE, RED, TEAL, AMBER, GREEN]
    # Panel A: Normalized drug profiles c(z)/c_dil
    ax = axs[0, 0]
    style_ax(ax)
    ax.axvspan(-7.4, 7.4, color="#E2E8F0", alpha=0.55, label="CaV3.2–CACHD1 Core Window")
    ax.axhline(1.0, color=SLATE, ls="--", lw=1.0)
    for r, col in zip(T6, cols6):
        jid = r["job_id"]
        z = CACHE[f"{jid}__z_nm"]
        prof = CACHE[f"{jid}__foc_eq"]
        cd = float(r["c_dil_raw_drug_mg_mL"])
        ax.plot(z, prof / max(1e-9, cd), color=col, lw=1.85,
                label=f"{r['drug_name']} (Kp={float(r['Kp_drug_center']):.2f}, f40={float(r['f_core40_drug']):.3f})")
    ax.set_xlabel("Slab Coordinate Relative to Condensate Center z (nm)")
    ax.set_ylabel("Normalized Drug Concentration c(z) / c_dil")
    ax.set_title("A   Spatial Penetration Profiles of 6 Clinical T-Type & Focal AEDs", loc="left")
    ax.set_xlim(-46, 46)
    ax.set_ylim(0.55, 1.38)
    ax.legend(loc="upper right", frameon=True, framealpha=0.93, fontsize=7.5, ncol=2)

    # Panel B: Kp_drug_center +/- SEM + Disambiguated r(CaV32, CACHD1) vs r(CaV32, Drug)
    ax = axs[0, 1]
    style_ax(ax)
    xs = np.arange(len(T6))
    kps = [float(r["Kp_drug_center"]) for r in T6]
    k_sems = [float(r["Kp_drug_center_SEM"]) for r in T6]
    p_vs1 = [float(r["p_Kp_center_vs_1"]) for r in T6]
    r_prot = [float(r["r_CaV32_CACHD1_integrity_runner_r_coloc"]) for r in T6]
    r_drug = [float(r["r_CaV32_Drug_true"]) for r in T6]
    lbls = [f"{r['drug_name'].replace(' (Ulixacaltamide)', '')}\n(Q={float(r['net_charge_pH74']):+.0f})" for r in T6]

    ax.axhline(1.0, color=SLATE, ls="--", lw=1.1, label="Ideal Uniform Access (Kp = 1.0)")
    ax.bar(xs, kps, width=0.56, yerr=k_sems, color=cols6, alpha=0.85, edgecolor=NAVY, lw=0.75, capsize=3.5,
           label="Drug Kp_center ± 5-Block SEM")
    for i, (kv, ks, pv) in enumerate(zip(kps, k_sems, p_vs1)):
        star = "***" if pv < 0.001 else ("*" if pv < 0.05 else "")
        ax.text(i, kv - 0.14, f"{kv:.2f}{star}", ha="center", va="center",
                fontsize=8.1, fontweight="bold", color="white",
                bbox=dict(boxstyle="round,pad=0.14", fc=NAVY, ec="none", alpha=0.68))
    ax.set_xticks(xs)
    ax.set_xticklabels(lbls, fontsize=7.9)
    ax.set_ylabel("Drug Partition Coefficient Kp (Core / Dilute)", color=NAVY)
    ax.set_ylim(0.0, 1.38)

    ax2 = ax.twinx()
    ax2.spines["top"].set_visible(False)
    l_p = ax2.plot(xs, r_prot, marker="s", ms=6.5, lw=2.0, color=NAVY, label="Protein Integrity r(CaV3.2, CACHD1)")
    l_d = ax2.plot(xs, r_drug, marker="D", ms=6.0, lw=1.8, ls="--", color=ROSE, label="True Drug Corr r(CaV3.2, Drug)")
    ax2.set_ylabel("Spatial Pearson r (Scaffold Integrity vs. Drug)", color=ROSE)
    ax2.set_ylim(-0.75, 1.15)
    ax2.axhline(0, color=ROSE, ls=":", lw=0.8, alpha=0.5)
    h1, lb1 = ax.get_legend_handles_labels()
    h2, lb2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, lb1 + lb2, loc="lower left", frameon=True, framealpha=0.93, fontsize=7.2, ncol=2)
    ax.set_title("B   Drug Partitioning vs. Disambiguated Scaffold Integrity Audit", loc="left")

    # Panel C: Scaffold Strengthening vs Drug Transfer Free Energy (MW / Steric + Anionic Effect)
    ax = axs[1, 0]
    style_ax(ax)
    dgs = [float(r["deltaG_center_kJ_mol"]) for r in T6]
    sc_f40 = [float(r["CaV32_f_core40_in_drug"]) for r in T6]
    mws = [float(r["mw_da"]) for r in T6]
    ax.axvspan(-0.05, 0.26, color="#ECFDF5", alpha=0.65, label="Near-Zero Access Barrier (< 0.10 RT)")
    for r, dg, sf, mw, col in zip(T6, dgs, sc_f40, mws, cols6):
        ax.scatter(dg, sf, s=mw * 0.65, color=col, edgecolors=NAVY, lw=1.2, alpha=0.90, zorder=4)
    offsets = {
        "Ethosuximide": (10, -26),
        "Zonisamide": (12, -10),
        "Z944 (Ulixacaltamide)": (-14, -30),
        "TTA-P2": (6, 16),
        "Cenobamate": (12, 4),
        "Valproate (-1e)": (12, -4),
    }
    for r, dg, sf, col in zip(T6, dgs, sc_f40, cols6):
        nm = r["drug_name"]
        dx, dy = offsets[nm]
        ax.annotate(f"{nm}\n(ΔG={dg:+.2f}, f40_CaV={sf:.2f})", (dg, sf), xytext=(dx, dy),
                    textcoords="offset points", fontsize=7.5, fontweight="bold", color=NAVY,
                    ha="center" if dx == 0 else ("left" if dx > 0 else "right"),
                    bbox=dict(boxstyle="round,pad=0.2", fc="white", ec=col, lw=0.9),
                    arrowprops=dict(arrowstyle="-", color=col, lw=0.9))
    ax.set_xlabel("Drug Core Transfer Free Energy ΔG_center = −RT ln(Kp) (kJ/mol)")
    ax.set_ylabel("CaV3.2 I–II Core Retention f_core40 in Presence of Drug")
    ax.set_title("C   Anionic Counterion Stabilization (Valproate) vs. Steric Crowding (Z944)", loc="left")
    ax.set_xlim(0.04, 0.84)
    ax.set_ylim(0.58, 0.98)
    ax.legend(loc="lower right", frameon=True, framealpha=0.92, fontsize=7.8)

    # Panel D: Actionable T-Type IHKA & Stargazer Pharmacology Decision Cards
    ax = axs[1, 1]
    ax.axis("off")
    ax.set_title("D   Actionable T-Type Epilepsy Pharmacology & Slice Decision Matrix", loc="left", pad=8)
    cards = [
        ("1. Highest Intracellular Brake Access + Counterion Stabilization",
         "• Valproate (−1e, Kp=0.93, f40=0.398, 0.003× lyso): Anionic charge counteracts crowding in +2.1 mV CaV3.2–CACHD1 core while stabilizing CaV3.2 (0.922) & CACHD1 (0.834).\n"
         "• TTA-P2 (0e, Kp=0.951, peak 0.979, ΔG=+0.13 kJ/mol): Cleanest neutral selective T-type probe.",
         TEAL, "#F0FDFA", 0.67, 0.30),
        ("2. Transmembrane Pore-Targeting Blockers (CACHD1-Independent)",
         "• Z944 / Ulixacaltamide (0e, MW 386.5, Kp=0.761, p=0.0009***): Mild steric depletion (−24%) in the ~200 mg/mL brake core does NOT impair potency — Z944 binds the TM DIII-S6 vestibule directly.\n"
         "• Ethosuximide (Kp=0.845*) & Zonisamide (0.913): Zero lysosomal sink (1×); clean slice kinetics.",
         BLUE, "#EFF6FF", 0.34, 0.30),
        ("3. Critical Safety Contrast vs. Basic Lysosomotropic CNS Drugs",
         "• All 6 AEDs lack basic amines (Q = 0 or −1e) → 0× pH 4.8 lysosomal trapping (vs. 400× SSRIs / 353,000× Chloroquine).\n"
         "• Cenobamate (0e) preserves peak CaV3.2–CACHD1 integrity (r=+0.946) — ideal IHKA comparator.",
         AMBER, "#FFFBEB", 0.01, 0.30),
    ]
    for head, body, ec, fc, y0, h in cards:
        box = mpatches.FancyBboxPatch((0.01, y0), 0.98, h, boxstyle="round,pad=0.016,rounding_size=0.025",
                                      fc=fc, ec=ec, lw=1.4, transform=ax.transAxes)
        ax.add_patch(box)
        ax.text(0.035, y0 + h - 0.032, head, transform=ax.transAxes, fontsize=8.6, fontweight="bold", color=ec, va="top")
        wrapped = "\n".join(textwrap.fill(line, width=84) for line in body.split("\n"))
        ax.text(0.035, y0 + h - 0.082, wrapped, transform=ax.transAxes, fontsize=7.3, color=NAVY, va="top", linespacing=1.22)

    save_plate(fig, "Fig5_P25C_TType_AED_Partitioning_and_Condensate_Integrity")


# =============================================================================
# FIG 6: MASTER SYNTHESIS — FOREST PLOT, 5R01NS120702 BRIDGE & 36-JOB QC
# =============================================================================
def make_fig6():
    fig = plt.figure(figsize=(15.8, 10.8))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.18, 0.88], hspace=0.36, wspace=0.26,
                          top=0.89, bottom=0.08, left=0.07, right=0.97)
    fig.suptitle(
        "Sim_P25 Master Synthesis — Multiscale Effect-Size Forest Plot, 5R01NS120702-05 Bridge & 36/36 GPU QC\n"
        "Connecting CACHD1 × CaV3.2/CaV3.1 Biophysical Mechanisms Directly to IHKA Survival & Stargazer Absence Epilepsy",
        fontsize=12.2, fontweight="bold", color=NAVY, y=0.975
    )

    # Panel A: Forest plot of Hedges' g +/- 95% CI across 9AYG vs 9EQ6
    ax = fig.add_subplot(gs[0, 0])
    style_ax(ax)
    pick = [
        ("9AYG CaV3.2 DIII", "Global Backbone RMSD vs Cryo-EM (A)", "9AYG M1549V Global RMSD**"),
        ("9AYG CaV3.2 DIII", "DIII-S6 Gate (1536-1564) Crystal-Dev (A)", "9AYG M1549V DIII-S6 Gate*"),
        ("9AYG CaV3.2 DIII", "DIII-S5 Helix (1416-1445) Crystal-Dev (A)", "9AYG M1549V DIII-S5 Helix*"),
        ("9AYG CaV3.2 DIII", "DIII S4/S4-S5 Linker (1388-1415) Crystal-Dev (A)", "9AYG M1549V S4/S4–S5 Linker*"),
        ("9AYG CaV3.2 DIII", "P-Loop / Turret (1446-1510) Crystal-Dev (A)", "9AYG M1549V P-Loop / Turret"),
        ("9AYG CaV3.2 DIII", "Selectivity Filter P2 (1511-1535) Crystal-Dev (A)", "9AYG M1549V SF-P2 Helix"),
        ("9EQ6 CACHD1 ECD", "16 Persistent FZD5-Interface Residues RMSF (A)", "9EQ6 FZD5 16-Res Interface RMSF"),
        ("9EQ6 CACHD1 ECD", "Region 2 (945-985 FZD5 Helix) Chain-A RMSF (A)", "9EQ6 FZD5 Helix (945–985) RMSF"),
        ("9EQ6 CACHD1 ECD", "Voronoi Chain-A CACHD1 Backbone RMSD (A)", "9EQ6 Voronoi Chain-A RMSD (Null)"),
    ]
    t4_map = {(r["system"], r["observable"]): r for r in T4}
    ys = np.arange(len(pick))[::-1]
    ax.axvline(0, color=NAVY, ls="--", lw=1.1)
    for y, (sy, ob, lbl) in zip(ys, pick):
        r = t4_map[(sy, ob)]
        g = float(r["hedges_g"])
        glo = float(r["hedges_g_ci95_lo"])
        ghi = float(r["hedges_g_ci95_hi"])
        ps = float(r["p_student"])
        col = RED if (sy.startswith("9AYG") and ps < 0.05) else (AMBER if sy.startswith("9AYG") else TEAL)
        ax.errorbar(g, y, xerr=[[g - glo], [ghi - g]], fmt="o", ms=7.2, color=col, ecolor=col, lw=1.8, capsize=3.5)
        star = "**" if ps < 0.01 else ("*" if ps < 0.05 else "")
        ax.text(ghi + 0.16, y, f"g={g:+.2f} (p={ps:.4f}{star})", va="center", ha="left",
                fontsize=7.6, fontweight="bold", color=col)
    ax.set_yticks(ys)
    ax.set_yticklabels([p[2] for p in pick], fontsize=8.0, fontweight="bold")
    ax.set_xlabel("Standardized Effect Size (Hedges' g ± 95% CI, n = 3 vs. 3)")
    ax.set_title("A   All-Atom Hypothesis Forest Plot (9AYG GoF vs. 9EQ6 Lock-and-Key)", loc="left")
    ax.set_xlim(-6.8, 4.9)

    # Panel B: End-to-end 5R01NS120702-05 translational chain
    ax = fig.add_subplot(gs[0, 1])
    ax.axis("off")
    ax.set_title("B   Mechanistic Chain Linking Sim_P25 to 5R01NS120702-05 Empirical Data", loc="left", pad=8)
    steps = [
        ("1. NIH 5R01NS120702-05 EMPIRICAL PHENOTYPES (Patel Lab RPPR)",
         "• IHKA TLE Pilot (21d): Cachd1 KO = 100% survival (6/6) vs C57BL/6J = 50% (3/6, log-rank p=0.0549).\n"
         "• Stargazer Absence (14d EEG): Cachd1 KO;Stargazer cuts absence −30.8% (7.57 vs 10.94%, Welch p=0.020, g=1.50).\n"
         "• Current-Clamp: KO strains shift spike kinetics, APD50, rheobase & high-drive firing.",
         NAVY, "#F1F5F9", 0.75, 0.23),
        ("2. MESOSCALE ISOFORM COACERVATION (Suite P25A, 18 × 30 ns)",
         "• CaV3.2 I–II (+15.9e) forms a +6.1 mV hub (~160× > CaV3.1) recruiting anionic CACHD1 C-tail (−9.0e) 47× selectively (r=+0.975).\n"
         "• CaMKII 6pS flips core Donnan (+2.66 → −0.97 mV, −12× Kp); 300 mM salt dissolves coacervate (−40× Kp).",
         BLUE, "#EFF6FF", 0.50, 0.22),
        ("3. ALL-ATOM STRUCTURAL SPLIT (Suite P25B, 12 × 15 ns, Voronoi-Audited)",
         "• 9EQ6 CACHD1 ECD is a rigid lock-and-key FZD5 dock (31.4 contacts, chA RMSD 3.49 vs 3.57 Å, p=0.87 NS).\n"
         "• 9AYG CaV3.2 M1549V GoF locks DIII-S6/S5/P-loop at Cryo-EM Rg (−3.91 Å RMSD, p=0.0048**, g=−3.71).",
         RED, "#FEF2F2", 0.25, 0.22),
        ("4. T-TYPE AED ACCESS & WET-LAB FALSIFICATION (Suite P25C)",
         "• Zero lysosomal sink (0×) across all 6 AEDs; Valproate (−1e) & TTA-P2 freely enter +2 mV core; Z944 targets TM pore.\n"
         "• Test: CACHD1 ΔC-tail vs full KO in IHKA/Stargazer; FRAP of CaV3.2 vs CaV3.1 I–II ± CaMKII & 300 mM KCl.",
         TEAL, "#F0FDFA", 0.01, 0.21),
    ]
    for hd, bd, ec, fc, y0, h in steps:
        box = mpatches.FancyBboxPatch((0.01, y0), 0.98, h, boxstyle="round,pad=0.014,rounding_size=0.025",
                                      fc=fc, ec=ec, lw=1.35, transform=ax.transAxes)
        ax.add_patch(box)
        ax.text(0.03, y0 + h - 0.022, hd, transform=ax.transAxes, fontsize=8.1, fontweight="bold", color=ec, va="top")
        wrapped = "\n".join(textwrap.fill(line, width=88) for line in bd.split("\n"))
        ax.text(0.03, y0 + h - 0.062, wrapped, transform=ax.transAxes, fontsize=7.0, color=NAVY, va="top", linespacing=1.18)

    # Panel C: Complete 36-job GPU execution profile & QC scorecard
    ax = fig.add_subplot(gs[1, :])
    style_ax(ax)
    xs = np.arange(len(T1))
    mins = [float(r["elapsed_min"]) for r in T1]
    scols = [BLUE if r["suite"].startswith("P25A") else (RED if r["suite"].startswith("P25B") else TEAL) for r in T1]
    short_ids = [r["job_id"][:7] for r in T1]
    ax.bar(xs, mins, width=0.72, color=scols, alpha=0.88, edgecolor=NAVY, lw=0.6)
    ax.set_xticks(xs)
    ax.set_xticklabels(short_ids, rotation=52, ha="right", fontsize=7.4)
    ax.set_ylabel("GPU Wall Time (min)")
    ax.set_title("C   Complete 36-Job GPU Execution Profile & Structural / Numerical QC Scorecard", loc="left")
    ax.set_xlim(-0.8, len(T1) - 0.2)
    ax.set_ylim(0, 218)

    # Worker breakdown
    w_counts = {}
    for r in T1:
        wk = r["worker_id"].split("_pid")[0]
        w_counts.setdefault(wk, [0, 0.0])
        w_counts[wk][0] += 1
        w_counts[wk][1] += float(r["elapsed_min"]) / 60.0
    w_str = " | ".join(f"{k}: {v[0]} jobs ({v[1]:.2f} h)" for k, v in sorted(w_counts.items()))
    qc_txt = (
        f"MASTER INTEGRITY AUDIT: 36 / 36 COMPLETED (0 Errors) · 720 ns Exact-λ_D CG + 180 ns Explicit-Water MD = 900.0 ns Total · {sum(mins)/60.0:.2f} GPU-hr\n"
        f"3-GPU Fleet Balance: {w_str}\n"
        "Zero Covalent Bond Tears (All 12 MD max intra-segment Cα–Cα = 4.07–4.13 Å) · 2/2 Dodecahedral Voronoi Wraps (P25B_01/03) Fully Resolved · 100% CPU Post-Audit"
    )
    ax.text(0.015, 0.94, qc_txt, transform=ax.transAxes, fontsize=7.8, fontweight="bold", color=NAVY, va="top",
            bbox=dict(boxstyle="round,pad=0.32", fc="#F8FAFC", ec=NAVY, lw=1.0))
    handles = [
        mpatches.Patch(color=BLUE, label="Suite P25A (18×30 ns Sorting CG)"),
        mpatches.Patch(color=RED, label="Suite P25B (12×15 ns Explicit MD, n=3)"),
        mpatches.Patch(color=TEAL, label="Suite P25C (6×30 ns T-Type AED CG)"),
    ]
    ax.legend(handles=handles, loc="upper right", frameon=True, framealpha=0.93, fontsize=8.0)

    save_plate(fig, "Fig6_Master_IHKA_Stargazer_Synthesis_and_36_Job_QC")


if __name__ == "__main__":
    print("=== GENERATING SIM_P25 350-DPI FIGURE SUITE (CPU-ONLY) ===")
    make_fig1()
    make_fig2()
    make_fig3()
    make_fig4()
    make_fig5()
    make_fig6()
    print("=== ALL 6 FIGURES COMPLETE ===")
