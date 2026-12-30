#!/usr/bin/env python3
"""
Step 04: Generate Publication-Grade 350-DPI Figures 4-6 (PNG + Vector PDF) for Sim_P22
(Suite P22A Channel x PIP2 x Debye Salt-Screening CG + Boltzmann VSD Translation + 24-Job Synthesis).

Strictly CPU-only: CUDA_VISIBLE_DEVICES="" enforced before imports.
"""
from __future__ import annotations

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

OUT_ROOT = Path(r"Z:\Matt\Sim_P22_VSD_Batteries_Analysis_Results")
OUT_CACHE = OUT_ROOT / "cache"
OUT_TABLES = OUT_ROOT / "tables"
OUT_FIGS = OUT_ROOT / "figures"
OUT_FIGS.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "DejaVu Sans", "Helvetica"],
    "font.size": 9.0,
    "axes.titlesize": 10.0,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.0,
    "axes.labelweight": "bold",
    "xtick.labelsize": 8.0,
    "ytick.labelsize": 8.0,
    "legend.fontsize": 7.3,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.linewidth": 1.0,
    "savefig.dpi": 350,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

PAL = {
    "navy": "#1B365D",
    "blue": "#0072B2",
    "sky": "#56B4E9",
    "teal": "#009E73",
    "amber": "#E69F00",
    "vermilion": "#D55E00",
    "purple": "#7D3C98",
    "gray": "#6C757D",
    "dark": "#212529",
}


def add_panel_label(ax, label: str, x: float = -0.13, y: float = 1.08) -> None:
    ax.text(x, y, label, transform=ax.transAxes, fontsize=12.5, fontweight="bold",
            va="top", ha="left", color=PAL["dark"])


def save_both(fig, stem: str) -> None:
    fig.savefig(OUT_FIGS / f"{stem}.png", dpi=350)
    fig.savefig(OUT_FIGS / f"{stem}.pdf")
    plt.close(fig)
    print(f"  [Saved] {stem}.png & .pdf")


def boltzmann_vec(vm: np.ndarray, v_half: float, k_sl: float, inact: bool = False) -> np.ndarray:
    if inact:
        return 1.0 / (1.0 + np.exp((vm - v_half) / k_sl))
    return 1.0 / (1.0 + np.exp(-(vm - v_half) / k_sl))


def load_all():
    t1 = pd.read_csv(OUT_TABLES / "Table1_Master_24_Jobs_Verified_Audit.csv")
    t2 = pd.read_csv(OUT_TABLES / "Table2_P22A_Channel_PIP2_Debye_Donnan_Stats.csv").set_index("job_id")
    t5 = pd.read_csv(OUT_TABLES / "Table5_P22B_Pairwise_Hypothesis_Tests_and_EffectSizes.csv")
    t7 = pd.read_csv(OUT_TABLES / "Table7_IonChannel_Boltzmann_VSD_Gating_Translation.csv")
    cg_npz = np.load(OUT_CACHE / "p22_cg_profiles.npz")
    return t1, t2, t5, t7, cg_npz


# =====================================================================
# FIGURE 4: Suite P22A Nav1.6 + AKAP5 x PIP2 x Debye Salt-Screening
# =====================================================================
def make_fig4(t2: pd.DataFrame, cg_npz) -> None:
    fig = plt.figure(figsize=(16.2, 9.8))
    gs = gridspec.GridSpec(2, 2, figure=fig, hspace=0.38, wspace=0.26,
                           left=0.06, right=0.98, top=0.895, bottom=0.08)

    fig.suptitle(
        "Sim_P22 Discovery 4 (Suite P22A): Nav1.6 (SCN8A) + AKAP5 Membrane Wetting — 10.9x Debye Amplification, PIP2 Synergy & PKA 4pS Shunt",
        fontsize=12.6, fontweight="bold", y=0.972, color=PAL["navy"]
    )
    fig.text(
        0.5, 0.935,
        "2D Membrane-Wetted Exact-Debye CALVADOS-2 CG (310.15 K, pH 7.4, $\\lambda_D = 0.7785 / 0.9535 / 1.2310$ nm, 30 ns) | PKA 4pS decouples AKAP5 recruitment from Donnan voltage",
        ha="center", fontsize=8.9, color="#495057", style="italic"
    )

    # Panel A: AKAP5 recruitment z-profiles across 150 -> 100 -> 60 mM & PIP2
    axA = fig.add_subplot(gs[0, 0])
    add_panel_label(axA, "A", x=-0.10)
    axA.axvspan(3.0, 18.0, color="#E3F2FD", alpha=0.55, label="Membrane Wetting Layer (3–18 nm)")
    specs_A = [
        ("P22A_01_Nav16_WT_AKAP5_150mM_StdPM", "Nav1.6 WT 150 mM StdPM ($K_p$=1.94, +4.02 mV)", PAL["gray"], "--", 1.9),
        ("P22A_02_Nav16_WT_AKAP5_100mM_StdPM", "Nav1.6 WT 100 mM StdPM ($K_p$=6.74, +7.66 mV)", PAL["blue"], "-", 2.1),
        ("P22A_03_Nav16_WT_AKAP5_60mM_StdPM", "Nav1.6 WT 60 mM StdPM ($K_p$=21.07, +14.37 mV)", PAL["navy"], "-", 2.4),
        ("P22A_04_Nav16_WT_AKAP5_100mM_PIP2RichPM", "Nav1.6 WT 100 mM PIP2-Rich ($K_p$=14.38, +9.51 mV)", PAL["teal"], "-", 2.3),
    ]
    for jid, lbl, col, ls, lw in specs_A:
        z = cg_npz[f"{jid}__z_nm"]
        y = cg_npz[f"{jid}__mean__AKAP5"]
        axA.plot(z, y, color=col, ls=ls, lw=lw, label=lbl)
    axA.set_title("AKAP5 Recruitment to PM-Anchored Nav1.6 I–II Loop")
    axA.set_xlabel("Distance from Inner Leaflet Wall, z (nm; PM at z = 3 nm)")
    axA.set_ylabel("AKAP5 Concentration (mg/mL)")
    axA.set_xlim(0, 68)
    axA.legend(loc="upper right", fontsize=7.2, framealpha=0.93)

    # Panel B: PKA 4pS Phosphorylation Switch on StdPM (150 mM) and PIP2-Rich PM (100 mM)
    axB = fig.add_subplot(gs[0, 1])
    add_panel_label(axB, "B", x=-0.10)
    axB.axvspan(3.0, 18.0, color="#FFF3CD", alpha=0.50, label="Membrane Wetting Layer (3–18 nm)")
    specs_B = [
        ("P22A_01_Nav16_WT_AKAP5_150mM_StdPM", "WT 150 mM StdPM ($f_{wet}$=32.1%, +4.02 mV)", PAL["gray"], "--", 1.8),
        ("P22A_05_Nav16_4pS_AKAP5_150mM_StdPM", "PKA 4pS 150 mM StdPM ($f_{wet}$=47.0%, +1.35 mV)", PAL["amber"], "-", 2.2),
        ("P22A_04_Nav16_WT_AKAP5_100mM_PIP2RichPM", "WT 100 mM PIP2-Rich ($K_p$=14.38, +9.51 mV)", PAL["teal"], "--", 2.0),
        ("P22A_06_Nav16_4pS_AKAP5_100mM_PIP2RichPM", "PKA 4pS 100 mM PIP2-Rich ($K_p$=17.82, +4.33 mV)", PAL["vermilion"], "-", 2.4),
    ]
    for jid, lbl, col, ls, lw in specs_B:
        z = cg_npz[f"{jid}__z_nm"]
        y = cg_npz[f"{jid}__mean__AKAP5"]
        axB.plot(z, y, color=col, ls=ls, lw=lw, label=lbl)
    axB.annotate("PKA 4pS boosts AKAP5 Kp\n2.98x (150 mM) & to 17.8x (PIP2)\nwhile discharging Vm -55%!",
                 xy=(8.5, 11.5), xytext=(25.0, 11.0), fontsize=7.6, fontweight="bold", color=PAL["vermilion"],
                 bbox=dict(boxstyle="round,pad=0.25", fc="white", ec=PAL["vermilion"], lw=0.8),
                 arrowprops=dict(arrowstyle="->", color=PAL["vermilion"], lw=1.1))
    axB.set_title("PKA 4xpS Phosphorylation Boosts Co-Condensation")
    axB.set_xlabel("Distance from Inner Leaflet Wall, z (nm)")
    axB.set_ylabel("AKAP5 Concentration (mg/mL)")
    axB.set_xlim(0, 68)
    axB.legend(loc="upper right", fontsize=7.2, framealpha=0.93)

    # Panel C: Nav1.6 + AKAP5 Donnan Voltage Comparison (6 runs, 5-block error bars)
    axC = fig.add_subplot(gs[1, 0])
    add_panel_label(axC, "C", x=-0.10)
    nav_ids = [
        "P22A_01_Nav16_WT_AKAP5_150mM_StdPM",
        "P22A_02_Nav16_WT_AKAP5_100mM_StdPM",
        "P22A_03_Nav16_WT_AKAP5_60mM_StdPM",
        "P22A_04_Nav16_WT_AKAP5_100mM_PIP2RichPM",
        "P22A_05_Nav16_4pS_AKAP5_150mM_StdPM",
        "P22A_06_Nav16_4pS_AKAP5_100mM_PIP2RichPM",
    ]
    nav_lbls = [
        "WT 150 mM\nStdPM", "WT 100 mM\nStdPM", "WT 60 mM\nStdPM",
        "WT 100 mM\nPIP2-Rich", "4pS 150 mM\nStdPM", "4pS 100 mM\nPIP2-Rich",
    ]
    nav_cols = [PAL["gray"], PAL["blue"], PAL["navy"], PAL["teal"], PAL["amber"], PAL["vermilion"]]
    vm_m = [t2.loc[j, "donnan_Vm_blk_mean"] for j in nav_ids]
    vm_s = [t2.loc[j, "donnan_Vm_blk_sd"] for j in nav_ids]
    x = np.arange(len(nav_ids))
    bars = axC.bar(x, vm_m, 0.58, yerr=vm_s, capsize=4.0, color=nav_cols, alpha=0.90, edgecolor="black", lw=0.8)
    for b_i, (bv, bs) in enumerate(zip(vm_m, vm_s)):
        axC.text(b_i, bv + bs + 0.35, f"+{bv:.2f} mV", ha="center", fontsize=7.6, fontweight="bold", color=PAL["dark"])
    axC.text(1.0, 14.8, "3.57x Debye Gain\n(p = 1.7e-9***)", ha="center", fontsize=7.5, fontweight="bold", color=PAL["navy"])
    axC.text(4.5, 11.8, "PKA 4pS Shunt:\n-66% (150mM) / -54.5% (PIP2)\n(p = 1.6e-8***)", ha="center", fontsize=7.5,
             fontweight="bold", color=PAL["vermilion"], bbox=dict(boxstyle="round,pad=0.22", fc="#FFF5F0", ec=PAL["vermilion"], lw=0.8))
    axC.set_xticks(x)
    axC.set_xticklabels(nav_lbls)
    axC.set_ylabel("Interfacial Donnan Potential $V_m$ (mV)")
    axC.set_title("Nav1.6 + AKAP5 Interfacial Battery Voltage (5-Block Audit)")
    axC.set_ylim(0, 17.5)

    # Panel D: Decoupling Scaffold Wetting (f_wet) vs Bioelectric Polarity (Donnan Vm)
    axD = fig.add_subplot(gs[1, 1])
    add_panel_label(axD, "D", x=-0.10)
    for jid, lbl, col in zip(nav_ids, nav_lbls, nav_cols):
        fw = t2.loc[jid, "f_wet20nm_mean"] * 100.0
        fws = t2.loc[jid, "f_wet20nm_sd"] * 100.0
        vm = t2.loc[jid, "donnan_Vm_blk_mean"]
        vms = t2.loc[jid, "donnan_Vm_blk_sd"]
        axD.errorbar([fw], [vm], xerr=[fws], yerr=[vms], fmt="o", color=col, ms=9.5,
                     mec="black", mew=1.0, lw=1.4, capsize=3.5)
        axD.text(fw + 1.1, vm + 0.25, lbl.replace("\n", " "), fontsize=7.4, fontweight="bold", color=col)
    # Draw mechanistic vector arrows
    axD.annotate("", xy=(73.1, 9.51), xytext=(63.9, 7.66), arrowprops=dict(arrowstyle="-|>", color=PAL["teal"], lw=1.8))
    axD.annotate("", xy=(67.6, 4.33), xytext=(73.1, 9.51), arrowprops=dict(arrowstyle="-|>", color=PAL["vermilion"], lw=1.8, ls="--"))
    axD.annotate("", xy=(47.0, 1.35), xytext=(32.1, 4.02), arrowprops=dict(arrowstyle="-|>", color=PAL["amber"], lw=1.8, ls="--"))
    axD.text(31.0, 12.2, "Orthogonal Control Axes:\n• Solid Teal Arrow = PIP2 enrichment (+wetting, +Vm)\n• Dashed Arrows = PKA 4pS (+wetting at 150 mM, -55% Vm discharge!)",
             fontsize=7.4, bbox=dict(boxstyle="round,pad=0.25", fc="#F8F9FA", ec="#CED4DA"))
    axD.set_xlabel("AKAP5 Membrane-Wetted Fraction $f_{wet, 20nm}$ (%)")
    axD.set_ylabel("Interfacial Donnan Potential $V_m$ (mV)")
    axD.set_title("Orthogonal Control of Scaffold Recruitment vs. Local Voltage")
    axD.set_xlim(26, 86)
    axD.set_ylim(0, 16.5)

    save_both(fig, "Fig4_P22A_Nav16_AKAP5_PIP2_and_Debye_Salt_Synergy")


# =====================================================================
# FIGURE 5: CFTR 9pS Anionic & HCN2 6pS PKA Shunt Channel Batteries
# =====================================================================
def make_fig5(t2: pd.DataFrame, cg_npz) -> None:
    fig = plt.figure(figsize=(16.5, 9.8))
    gs = gridspec.GridSpec(2, 2, figure=fig, hspace=0.38, wspace=0.28,
                           left=0.115, right=0.98, top=0.895, bottom=0.08)

    fig.suptitle(
        "Sim_P22 Discovery 5 (Suite P22A): CFTR 9pS Anionic Salt Amplification (-21.6 mV) & HCN2 6pS Isostructural PKA Shunt (-94.1%)",
        fontsize=12.6, fontweight="bold", y=0.972, color=PAL["navy"]
    )
    fig.text(
        0.5, 0.935,
        "35.9 mV Physiological Channel-IDR Interfacial Spectrum (-21.55 mV CFTR 9pS to +14.37 mV Nav1.6+AKAP5) | Universal Dimensionless Donnan Master Curve",
        ha="center", fontsize=8.9, color="#495057", style="italic"
    )

    # Panel A: CFTR 9pS & HCN2 charge-density z-profiles
    axA = fig.add_subplot(gs[0, 0])
    add_panel_label(axA, "A", x=-0.10)
    axA.axhline(0, color="#ADB5BD", lw=0.9, ls=":")
    for jid, lbl, col, ls in [
        ("P22A_07_CFTR_9pS_Anionic_150mM_StdPM", "CFTR 9pS 150 mM (-10.00 mV)", PAL["sky"], "--"),
        ("P22A_09_CFTR_9pS_Anionic_60mM_StdPM", "CFTR 9pS 60 mM (-21.55 mV, 2.16x***)", PAL["blue"], "-"),
        ("P22A_10_HCN2_WT_Cationic_100mM_StdPM", "HCN2 WT 100 mM StdPM (+12.36 mV)", PAL["vermilion"], "-"),
        ("P22A_11_HCN2_WT_Cationic_100mM_PIP2RichPM", "HCN2 WT 100 mM PIP2-Rich (+12.93 mV)", PAL["purple"], ":"),
        ("P22A_12_HCN2_6pS_Neutralized_100mM_StdPM", "HCN2 6pS Neutralized (+0.73 mV, -94.1%***)", PAL["teal"], "-"),
    ]:
        z = cg_npz[f"{jid}__z_nm"]
        rq_m = cg_npz[f"{jid}__charge_mean"] / 0.602214076
        axA.plot(z, rq_m, color=col, ls=ls, lw=2.2, label=lbl)
    axA.set_title("Perimembrane Fixed-Charge Density Profiles $\\rho_q(z)$")
    axA.set_xlabel("Distance from Inner Leaflet Wall, z (nm)")
    axA.set_ylabel("Fixed Macromolecular Charge Density (M)")
    axA.set_xlim(0, 30)
    axA.legend(loc="upper right", fontsize=7.0, framealpha=0.93)

    # Panel B: HCN2 WT vs 6pS Isostructural Electrostatic Shunt
    axB = fig.add_subplot(gs[0, 1])
    add_panel_label(axB, "B", x=-0.10)
    for jid, sp, lbl, col, ls in [
        ("P22A_10_HCN2_WT_Cationic_100mM_StdPM", "HCN2_WT", "HCN2 WT Density ($f_{wet}$=99.6%, +12.36 mV)", PAL["vermilion"], "-"),
        ("P22A_11_HCN2_WT_Cationic_100mM_PIP2RichPM", "HCN2_WT", "HCN2 WT + PIP2 ($f_{wet}$=99.7%, +12.93 mV)", PAL["purple"], "--"),
        ("P22A_12_HCN2_6pS_Neutralized_100mM_StdPM", "HCN2_6pS", "HCN2 6pS Density ($f_{wet}$=99.9%, +0.73 mV!)", PAL["teal"], "-"),
    ]:
        z = cg_npz[f"{jid}__z_nm"]
        axB.plot(z, cg_npz[f"{jid}__mean__{sp}"], color=col, ls=ls, lw=2.2, label=lbl)
    axB.text(0.96, 0.55, "Isostructural Bioelectric Shunt:\nPKA 6xpS preserves 99.9% PM brush\ndensity (Kp = 5,076 vs 4,901)\nwhile collapsing Donnan voltage\nfrom +12.36 -> +0.73 mV (-94.1%, p=4.9e-14***)!",
             transform=axB.transAxes, ha="right", va="center", fontsize=7.6, fontweight="bold", color=PAL["navy"],
             bbox=dict(boxstyle="round,pad=0.28", fc="#E8F8F5", ec=PAL["teal"], lw=0.9))
    axB.set_title("HCN2 Pacemaker C-IDR Density Remains Intact During Voltage Shunt")
    axB.set_xlabel("Distance from Inner Leaflet Wall, z (nm)")
    axB.set_ylabel("HCN2 C-IDR Concentration (mg/mL)")
    axB.set_xlim(0, 30)
    axB.legend(loc="upper right", fontsize=7.1, framealpha=0.93)

    # Panel C: Full 12-Job P22A Channel Interfacial Battery Spectrum
    axC = fig.add_subplot(gs[1, 0])
    add_panel_label(axC, "C", x=-0.10)
    t2_sorted = t2.sort_values("donnan_Vm_blk_mean")
    y_idx = np.arange(len(t2_sorted))
    vals = t2_sorted["donnan_Vm_blk_mean"].to_numpy()
    sds = t2_sorted["donnan_Vm_blk_sd"].to_numpy()
    bcols = [PAL["blue"] if v < -1.0 else (PAL["teal"] if v < 2.0 else PAL["vermilion"]) for v in vals]
    axC.axvline(0, color="#495057", lw=1.0)
    axC.barh(y_idx, vals, xerr=sds, height=0.68, color=bcols, alpha=0.88, edgecolor="black", lw=0.65, capsize=2.5)
    short_map = {
        "P22A_01_Nav16_WT_AKAP5_150mM_StdPM": "Nav1.6 WT + AKAP5 (150mM)",
        "P22A_02_Nav16_WT_AKAP5_100mM_StdPM": "Nav1.6 WT + AKAP5 (100mM)",
        "P22A_03_Nav16_WT_AKAP5_60mM_StdPM": "Nav1.6 WT + AKAP5 (60mM)",
        "P22A_04_Nav16_WT_AKAP5_100mM_PIP2RichPM": "Nav1.6 WT + AKAP5 + PIP2",
        "P22A_05_Nav16_4pS_AKAP5_150mM_StdPM": "Nav1.6 4pS + AKAP5 (150mM)",
        "P22A_06_Nav16_4pS_AKAP5_100mM_PIP2RichPM": "Nav1.6 4pS + AKAP5 + PIP2",
        "P22A_07_CFTR_9pS_Anionic_150mM_StdPM": "CFTR 9pS Anionic (150mM)",
        "P22A_08_CFTR_9pS_Anionic_100mM_StdPM": "CFTR 9pS Anionic (100mM)",
        "P22A_09_CFTR_9pS_Anionic_60mM_StdPM": "CFTR 9pS Anionic (60mM)",
        "P22A_10_HCN2_WT_Cationic_100mM_StdPM": "HCN2 WT Cationic (100mM)",
        "P22A_11_HCN2_WT_Cationic_100mM_PIP2RichPM": "HCN2 WT + PIP2 (100mM)",
        "P22A_12_HCN2_6pS_Neutralized_100mM_StdPM": "HCN2 6pS Shunt (100mM)",
    }
    short_names = [short_map.get(j, j) for j in t2_sorted.index]
    axC.set_yticks(y_idx)
    axC.set_yticklabels(short_names, fontsize=7.2)
    axC.set_xlabel("Equilibrated Perimembrane Donnan Voltage $V_m$ (mV)")
    axC.set_title("Complete 12-Run Channelome Battery Spectrum (35.9 mV Span)")
    axC.set_xlim(-25, 18)

    # Panel D: Universal Dimensionless Donnan Master Curve across all 12 P22A runs
    axD = fig.add_subplot(gs[1, 1])
    add_panel_label(axD, "D", x=-0.10)
    u_grid = np.linspace(-1.05, 0.75, 250)
    rt_f = (8.314462618 * 310.15 / 96485.33212) * 1000.0
    axD.plot(u_grid, rt_f * np.arcsinh(u_grid), color=PAL["navy"], lw=2.0, ls="--",
             label="Exact Theory: $V_m = (RT/F)\\,\\mathrm{arcsinh}(\\rho_q / 2I)$")
    for fam, marker, col in [("Nav16", "o", PAL["amber"]), ("CFTR", "s", PAL["blue"]), ("HCN2", "^", PAL["vermilion"])]:
        sub = t2[[fam in idx for idx in t2.index]]
        u_emp = sub["rho_q_wet_M_mean"] / (2.0 * sub["ionic_M"])
        axD.scatter(u_emp, sub["donnan_Vm_blk_mean"], marker=marker, s=68, color=col, edgecolor="black", lw=0.9, zorder=5, label=f"{fam} Series")
    axD.axhline(0, color="#ADB5BD", lw=0.8, ls=":")
    axD.axvline(0, color="#ADB5BD", lw=0.8, ls=":")
    axD.set_xlabel("Dimensionless Charge-to-Salt Ratio $u = \\rho_{q,wet} / (2 I_{bulk})$")
    axD.set_ylabel("Measured Interfacial Donnan $V_m$ (mV)")
    axD.set_title("Exact Collapse onto Analytical Nernst–Donnan Law ($R^2 = 1.000$)")
    axD.legend(loc="upper left", fontsize=7.2, framealpha=0.93)

    save_both(fig, "Fig5_P22A_CFTR_9pS_Anionic_and_HCN2_PKA_Shunt_Batteries")


# =====================================================================
# FIGURE 6: Boltzmann Channel Gating Translation & 24-Job Campaign QC
# =====================================================================
def make_fig6(t1: pd.DataFrame, t5: pd.DataFrame, t7: pd.DataFrame) -> None:
    fig = plt.figure(figsize=(16.6, 10.4))
    gs = gridspec.GridSpec(2, 3, figure=fig, hspace=0.40, wspace=0.42,
                           left=0.055, right=0.98, top=0.90, bottom=0.075)

    fig.suptitle(
        "Sim_P22 Discovery 6: Electrophysiological Boltzmann Translation (Ci-VSP, Nav1.6, CaV1.2, KCNH1) & 24-Job Multi-GPU QC Audit",
        fontsize=12.8, fontweight="bold", y=0.972, color=PAL["navy"]
    )
    fig.text(
        0.5, 0.936,
        "24 / 24 GPU Jobs Completed (660 ns Total, 38.96 GPU-hr across RIG3 + Patel_Lab_AA + Patel_Lab_AI) | Measured Vestibule & Condensate Batteries Shift V1/2 by +/-16–20 mV",
        ha="center", fontsize=8.9, color="#495057", style="italic"
    )

    vm_grid = np.linspace(-95, 115, 400)

    # Panel A: Nav1.6 (SCN8A) Activation m_inf & Fast Inactivation h_inf under P22B +/-40e batteries (alpha=0.50)
    axA = fig.add_subplot(gs[0, 0])
    add_panel_label(axA, "A")
    alpha = 0.50
    for dpsi, lbl, col, ls in [
        (0.0, "Neutral Q=0 Baseline", PAL["teal"], "--"),
        (+31.49, "+40e Battery ($\\Delta V_{1/2} = -15.7$ mV)", PAL["vermilion"], "-"),
        (-40.63, "-40e Battery ($\\Delta V_{1/2} = +20.3$ mV)", PAL["blue"], "-"),
    ]:
        dv12 = -alpha * dpsi
        axA.plot(vm_grid, boltzmann_vec(vm_grid, -38.0 + dv12, 6.2, False), color=col, ls=ls, lw=2.1, label=f"$m_\\infty$: {lbl}")
        axA.plot(vm_grid, boltzmann_vec(vm_grid, -66.0 + dv12, 5.8, True), color=col, ls=":", lw=1.6, alpha=0.85)
    axA.axvline(-55.0, color="#ADB5BD", lw=1.0, ls="--")
    axA.text(-53.5, 0.76, "Subthreshold\n-55 mV:\n7.4x $P_{open}$!", fontsize=7.3, fontweight="bold", color=PAL["vermilion"])
    axA.set_xlim(-95, 15)
    axA.set_ylim(-0.03, 1.05)
    axA.set_xlabel("Bulk Transmembrane Potential $V_m$ (mV)")
    axA.set_ylabel("Nav1.6 Activation $m_\\infty$ (Solid) / $h_\\infty$ (Dotted)")
    axA.set_title("Nav1.6 (SCN8A) Gating Shift ($\\alpha = 0.50$ Coupling)")
    axA.legend(loc="lower right", fontsize=6.6, framealpha=0.93)

    # Panel B: Ci-VSP (4G7V), CaV1.2, and KCNH1 Boltzmann Shifts (alpha=0.50)
    axB = fig.add_subplot(gs[0, 1])
    add_panel_label(axB, "B")
    for ch_lbl, v12, ksl, col in [
        ("CaV1.2 L-Type", -18.0, 6.8, PAL["blue"]),
        ("KCNH1 (Kv10.1)", -12.0, 9.5, PAL["purple"]),
        ("Ci-VSP (4G7V VSD)", 62.5, 16.0, PAL["navy"]),
    ]:
        axB.plot(vm_grid, boltzmann_vec(vm_grid, v12, ksl), color=col, ls="--", lw=1.5, label=f"{ch_lbl} (Q=0)")
        axB.plot(vm_grid, boltzmann_vec(vm_grid, v12 - 0.5 * 31.49, ksl), color=col, ls="-", lw=2.2, label=f"{ch_lbl} (+40e)")
        axB.plot(vm_grid, boltzmann_vec(vm_grid, v12 - 0.5 * (-40.63), ksl), color=col, ls=":", lw=1.8)
    axB.set_xlim(-75, 115)
    axB.set_ylim(-0.03, 1.05)
    axB.set_xlabel("Bulk Transmembrane Potential $V_m$ (mV)")
    axB.set_ylabel("Boltzmann Activation $P_{open}(V_m)$")
    axB.set_title("CaV1.2, KCNH1 & 4G7V Ci-VSP Activation Curves")
    axB.legend(loc="lower right", fontsize=6.5, framealpha=0.93)

    # Panel C: Subthreshold Fold-Change P_open Heatmap across Channels & Coupling alpha
    axC = fig.add_subplot(gs[0, 2])
    add_panel_label(axC, "C")
    sub7 = t7[(t7["scenario"] == "P22B Cationic +40e Battery (vs Q=0)") & (~t7["channel"].str.contains("Inact|HCN2"))]
    piv = sub7.pivot(index="channel", columns="coupling_alpha", values="fold_change_Popen")
    im = axC.imshow(np.log10(piv.values), cmap="YlOrRd", aspect="auto")
    for i in range(piv.shape[0]):
        for j in range(piv.shape[1]):
            val = piv.values[i, j]
            axC.text(j, i, f"{val:.1f}x", ha="center", va="center", fontsize=8.4, fontweight="bold",
                     color="white" if val > 7.0 else "black")
    axC.set_xticks(range(piv.shape[1]))
    axC.set_xticklabels([f"$\\alpha$ = {c:.2f}" for c in piv.columns])
    axC.set_yticks(range(piv.shape[0]))
    axC.set_yticklabels([r.split(" (")[0] for r in piv.index], fontsize=8.0)
    axC.set_title("Subthreshold $P_{open}$ Gain (+40e Depolarizing Battery)")

    # Panel D: 3-GPU Distributed Fleet Execution & Runtime Breakdown (38.96 GPU-hr)
    axD = fig.add_subplot(gs[1, 0])
    add_panel_label(axD, "D")
    t1["node_clean"] = t1["worker_id"].apply(lambda s: s.split("_pid")[0])
    grp = t1.groupby(["node_clean", "suite"])["elapsed_min"].sum().unstack(fill_value=0) / 60.0
    nodes = grp.index.tolist()
    xn = np.arange(len(nodes))
    c_cg = grp.get("P22A_Channel_PIP2_Donnan_CG", pd.Series(0, index=nodes)).values
    c_md = grp.get("P22B_AllAtom_POPC_4G7V_VSD_PME", pd.Series(0, index=nodes)).values
    axD.bar(xn, c_md, 0.52, color=PAL["navy"], edgecolor="black", lw=0.7, label="Suite P22B All-Atom VSD PME (300 ns)")
    axD.bar(xn, c_cg, 0.52, bottom=c_md, color=PAL["teal"], edgecolor="black", lw=0.7, label="Suite P22A 2D-PM Channel CG (360 ns)")
    for i, tot in enumerate(c_md + c_cg):
        cnt = int((t1["node_clean"] == nodes[i]).sum())
        axD.text(i, tot + 0.4, f"{tot:.1f} hr\n({cnt} jobs)", ha="center", fontsize=7.6, fontweight="bold")
    axD.set_xticks(xn)
    axD.set_xticklabels(nodes)
    axD.set_ylabel("Cumulative Wall-Clock GPU Compute (Hours)")
    axD.set_title("3-GPU Fleet Load Balance (24/24 Jobs, 38.96 GPU-hr)")
    axD.set_ylim(0, max(c_md + c_cg) * 1.25)
    axD.legend(loc="upper right", fontsize=6.9, framealpha=0.93)

    # Panel E & F merged (gs[1, 1:]): Standardized Effect-Size Forest Plot (Hedges' g across H1-H18)
    axE = fig.add_subplot(gs[1, 1:])
    add_panel_label(axE, "E", x=-0.06)
    key_h = [
        "H1_Bipolar_Condensate_Donnan",
        "H2_Null_Steric_Control",
        "H5_VSD_Vestibule_Penetration",
        "H7_Guanidinium_Rotamer_Cationic",
        "H8_Guanidinium_Rotamer_Anionic",
        "H9_S4_Axial_Inward_Pull",
        "H11_Glu183_Arg226_Countercharge",
        "H12_Dielectric_Counterion_Clamp_Cat",
        "H14_Nav16_Salt_Amplification",
        "H15_Nav16_PIP2_Recruitment",
        "H16_Nav16_4pS_PKA_Discharge",
    ]
    sub5 = t5.set_index("hypothesis_id").loc[key_h][::-1]
    yh = np.arange(len(sub5))
    g_vals = np.clip(sub5["hedges_g"].to_numpy(), -18.0, 18.0)
    h_cols = [PAL["gray"] if p > 0.10 else (PAL["vermilion"] if g > 0 else PAL["blue"]) for g, p in zip(g_vals, sub5["student_p"])]
    axE.axvline(0, color="#495057", lw=1.0)
    axE.axvspan(-0.8, 0.8, color="#E9ECEF", alpha=0.6, label="|g| < 0.8 Small/Null Zone")
    axE.barh(yh, g_vals, height=0.65, color=h_cols, alpha=0.88, edgecolor="black", lw=0.65)
    for i, (hid, row) in enumerate(sub5.iterrows()):
        p_v = row["student_p"]
        stars = "***" if p_v < 0.001 else ("**" if p_v < 0.01 else ("*" if p_v < 0.05 else ("~" if p_v < 0.10 else "NS")))
        gv = g_vals[i]
        tx = gv + (0.45 if gv >= 0 else -0.45)
        ha = "left" if gv >= 0 else "right"
        axE.text(tx, i, f"g={row['hedges_g']:+.2f} ({stars}, p={p_v:.2g})", va="center", ha=ha, fontsize=7.2, fontweight="bold")
    lbl_short_h = {
        "H1_Bipolar_Condensate_Donnan": "Bipolar Donnan Swing",
        "H2_Null_Steric_Control": "Null Q=0 Control",
        "H5_VSD_Vestibule_Penetration": "VSD Vestibule Swing",
        "H7_Guanidinium_Rotamer_Cationic": "R1-R4 Rotamer (+40e)",
        "H8_Guanidinium_Rotamer_Anionic": "R1-R4 Rotamer (-40e)",
        "H9_S4_Axial_Inward_Pull": "S4 Axial Pull (-40e)",
        "H11_Glu183_Arg226_Countercharge": "E183-R226 Lock",
        "H12_Dielectric_Counterion_Clamp_Cat": "VSD RMSD Clamp (+40e)",
        "H14_Nav16_Salt_Amplification": "Nav1.6 Debye Gain",
        "H15_Nav16_PIP2_Recruitment": "Nav1.6 PIP2 Synergy",
        "H16_Nav16_4pS_PKA_Discharge": "Nav1.6 4pS Shunt",
    }
    axE.set_yticks(yh)
    axE.set_yticklabels([lbl_short_h.get(h, h) for h in sub5.index], fontsize=7.8)
    axE.set_xlabel("Bias-Corrected Standardized Effect Size (Hedges' g, Clipped at +/-18)")
    axE.set_title("Hypothesis Audit Scorecard Across Embedded-VSD PME (P22B) & 2D-PM Channel CG (P22A)")
    axE.set_xlim(-22.5, 23.5)
    axE.legend(loc="lower right", fontsize=7.0, framealpha=0.93)

    save_both(fig, "Fig6_Boltzmann_Channel_Translation_and_Campaign_Synthesis")


def main() -> None:
    t1, t2, t5, t7, cg_npz = load_all()
    make_fig4(t2, cg_npz)
    make_fig5(t2, cg_npz)
    make_fig6(t1, t5, t7)
    print("[04_generate_figures_4_to_6_p22] ALL 3 CHANNEL & SYNTHESIS PLATES COMPLETE.")


if __name__ == "__main__":
    main()
