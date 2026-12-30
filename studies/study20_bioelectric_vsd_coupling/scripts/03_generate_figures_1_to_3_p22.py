#!/usr/bin/env python3
"""
Step 03: Generate Publication-Grade 350-DPI Figures 1-3 (PNG + Vector PDF) for Sim_P22
(Suite P22B: All-Atom Explicit POPC Bilayer + Embedded 4G7V S1-S4 VSD PME Coupling, 12 x 25 ns = 300 ns).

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
    "legend.fontsize": 7.4,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.linewidth": 1.0,
    "savefig.dpi": 350,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

PAL = {
    "navy": "#1B365D",
    "bare": "#6C757D",
    "neutral": "#009E73",
    "anionic": "#0072B2",
    "cationic": "#D55E00",
    "sky": "#56B4E9",
    "amber": "#E69F00",
    "purple": "#7D3C98",
    "dark": "#212529",
}

COND_ORDER = ["bare", "neutral", "anionic", "cationic"]
COND_SHORT = {
    "bare": "Bare VSD",
    "neutral": "Neutral Q=0",
    "anionic": "Anionic -40e",
    "cationic": "Cationic +40e",
}


def add_panel_label(ax, label: str, x: float = -0.13, y: float = 1.08) -> None:
    ax.text(x, y, label, transform=ax.transAxes, fontsize=12.5, fontweight="bold",
            va="top", ha="left", color=PAL["dark"])


def save_both(fig, stem: str) -> None:
    fig.savefig(OUT_FIGS / f"{stem}.png", dpi=350)
    fig.savefig(OUT_FIGS / f"{stem}.pdf")
    plt.close(fig)
    print(f"  [Saved] {stem}.png & .pdf")


def load_data():
    t3 = pd.read_csv(OUT_TABLES / "Table3_P22B_AllAtom_VSD_PerReplicate_Audit.csv")
    t4 = pd.read_csv(OUT_TABLES / "Table4_P22B_Condition_Summary_and_ANOVA_Stats.csv").set_index("metric")
    t6 = pd.read_csv(OUT_TABLES / "Table6_P22B_S4_Arginine_Ladder_and_Countercharge_Matrix.csv")
    md_npz = np.load(OUT_CACHE / "p22_md_trajs.npz")
    return t3, t4, t6, md_npz


# =====================================================================
# FIGURE 1: All-Atom Embedded 4G7V VSD Donnan Battery & PME Decomposition
# =====================================================================
def make_fig1(t3: pd.DataFrame, t4: pd.DataFrame, md_npz) -> None:
    fig = plt.figure(figsize=(16.4, 10.5))
    gs = gridspec.GridSpec(2, 3, figure=fig, hspace=0.38, wspace=0.30,
                           left=0.055, right=0.98, top=0.90, bottom=0.075)

    fig.suptitle(
        "Sim_P22 Discovery 1: Embedded 4G7V S1–S4 VSD All-Atom PME Donnan Batteries — 72.4 mV Bipolar Swing & Vestibule Penetration",
        fontsize=13.0, fontweight="bold", y=0.972, color=PAL["navy"]
    )
    fig.text(
        0.5, 0.936,
        "Explicit-Water Amber14/TIP3P-FB POPC Bilayer + Unrestrained 136-aa Ci-VSP VSD (12 x 25 ns = 300 ns, 100 mM KCl, Uniform n = 3) | Zero Q=0 Steric Artifact (p = 0.245)",
        ha="center", fontsize=8.9, color="#495057", style="italic"
    )

    z_nm = md_npz["z_common_nm"]

    # Panel A: K+ and Cl- molar profiles across POPC + embedded VSD
    axA = fig.add_subplot(gs[0, 0])
    add_panel_label(axA, "A")
    axA.axvspan(-2.0, 2.0, color="#E9ECEF", alpha=0.65, label="POPC Bilayer + VSD TM")
    axA.axvspan(2.6, 4.6, color="#FFF3CD", alpha=0.50, label="Condensate Zone (+2.6..4.6 nm)")
    for c, ls_cl in [("bare", ":"), ("neutral", "--"), ("anionic", "-"), ("cationic", "-")]:
        jids = t3[t3["condensate_type"] == c]["job_id"].tolist()
        rk_m = np.mean([md_npz[f"{j}__rk_M"] for j in jids], axis=0)
        rcl_m = np.mean([md_npz[f"{j}__rcl_M"] for j in jids], axis=0)
        if c in ("anionic", "cationic", "neutral"):
            axA.plot(z_nm, rk_m, color=PAL[c], lw=2.1 if c != "neutral" else 1.5, ls="-",
                     label=f"{COND_SHORT[c]} [K+]")
            axA.plot(z_nm, rcl_m, color=PAL[c], lw=1.7 if c != "neutral" else 1.3, ls="--",
                     alpha=0.82, label=f"{COND_SHORT[c]} [Cl-]")
    axA.annotate("Anionic -40e:\n[K+] = 0.62 M (3.4x)", xy=(3.55, 0.63), xytext=(0.1, 0.66),
                 fontsize=7.4, fontweight="bold", color=PAL["anionic"],
                 arrowprops=dict(arrowstyle="->", color=PAL["anionic"], lw=1.0))
    axA.annotate("Cationic +40e:\n[Cl-] = 0.65 M (4.8x)", xy=(3.55, 0.67), xytext=(-5.2, 0.64),
                 fontsize=7.4, fontweight="bold", color=PAL["cationic"],
                 arrowprops=dict(arrowstyle="->", color=PAL["cationic"], lw=1.0))
    axA.set_title("Equilibrated K+ (Solid) & Cl- (Dashed) Profiles")
    axA.set_xlabel("Membrane Normal z (nm; +Z Intracellular)")
    axA.set_ylabel("Local Ion Concentration (M)")
    axA.set_xlim(-5.4, 5.4)
    axA.set_ylim(0, 0.82)
    axA.legend(loc="upper left", fontsize=6.5, ncol=2, framealpha=0.92)

    # Panel B: Spatially resolved local Nernst-Donnan potential V_ND(z)
    axB = fig.add_subplot(gs[0, 1])
    add_panel_label(axB, "B")
    axB.axvspan(-2.0, 2.0, color="#E9ECEF", alpha=0.55)
    axB.axvspan(1.4, 2.8, color="#D1ECF1", alpha=0.45, label="VSD Vestibule (+1.4..2.8 nm)")
    axB.axvspan(2.6, 4.6, color="#FFF3CD", alpha=0.40, label="Condensate (+2.6..4.6 nm)")
    axB.axhline(0, color="#ADB5BD", lw=0.9, ls=":")
    for c in COND_ORDER:
        jids = t3[t3["condensate_type"] == c]["job_id"].tolist()
        arr = np.array([md_npz[f"{j}__v_nd_mV"] for j in jids])
        m = np.mean(arr, axis=0)
        sd = np.std(arr, axis=0, ddof=1)
        # Mask low-ion hydrophobic core (-1.2..+1.0 nm) where water/ions are excluded
        m_plot = m.copy()
        sd_plot = sd.copy()
        core_gap = (z_nm > -1.25) & (z_nm < 1.05)
        m_plot[core_gap] = np.nan
        sd_plot[core_gap] = np.nan
        axB.plot(z_nm, m_plot, color=PAL[c], lw=2.2, label=f"{COND_SHORT[c]} ({t4.loc['V_Donnan_cond_mV', f'{c}_mean']:+.1f} mV)")
        axB.fill_between(z_nm, m_plot - sd_plot, m_plot + sd_plot, color=PAL[c], alpha=0.17)
    axB.annotate("72.4 mV Bipolar Swing\n(p = 2.1e-5***)", xy=(3.6, 41.7), xytext=(0.4, 48.0),
                 fontsize=7.6, fontweight="bold", color=PAL["navy"],
                 bbox=dict(boxstyle="round,pad=0.22", fc="white", ec=PAL["navy"], lw=0.8),
                 arrowprops=dict(arrowstyle="->", color=PAL["navy"], lw=1.0))
    axB.set_title("Local Nernst–Donnan Potential Profile $V_{ND}(z)$")
    axB.set_xlabel("Membrane Normal z (nm; R3/R4 at +0.5..+1.3 nm)")
    axB.set_ylabel("Electrochemical Potential (mV)")
    axB.set_xlim(-5.4, 5.4)
    axB.set_ylim(-52, 62)
    axB.legend(loc="lower left", fontsize=6.8, framealpha=0.93)

    # Panel C: Condensate & VSD Vestibule Donnan Vm (n=3 bars + replicate scatter)
    axC = fig.add_subplot(gs[0, 2])
    add_panel_label(axC, "C")
    x = np.arange(len(COND_ORDER))
    w = 0.35
    axC.axhline(0, color="#6C757D", lw=0.9)
    c_means = [t4.loc["V_Donnan_cond_mV", f"{c}_mean"] for c in COND_ORDER]
    c_sds = [t4.loc["V_Donnan_cond_mV", f"{c}_sd"] for c in COND_ORDER]
    v_means = [t4.loc["V_Donnan_vestibule_mV", f"{c}_mean"] for c in COND_ORDER]
    v_sds = [t4.loc["V_Donnan_vestibule_mV", f"{c}_sd"] for c in COND_ORDER]
    cols = [PAL[c] for c in COND_ORDER]
    axC.bar(x - w / 2, c_means, w, yerr=c_sds, capsize=3.5, color=cols, alpha=0.88, edgecolor="black", lw=0.7, label="Condensate Zone (+2.6..4.6 nm)")
    axC.bar(x + w / 2, v_means, w, yerr=v_sds, capsize=3.5, color=cols, alpha=0.45, hatch="//", edgecolor="black", lw=0.7, label="VSD Vestibule (+1.4..2.8 nm)")
    rng = np.random.default_rng(22)
    for idx, c in enumerate(COND_ORDER):
        sub = t3[t3["condensate_type"] == c]
        axC.scatter(np.full(len(sub), idx - w / 2) + rng.uniform(-0.05, 0.05, len(sub)), sub["V_Donnan_cond_mV"],
                    color="white", edgecolor="black", s=26, zorder=5, lw=0.9)
        axC.scatter(np.full(len(sub), idx + w / 2) + rng.uniform(-0.05, 0.05, len(sub)), sub["V_Donnan_vestibule_mV"],
                    color="#F8F9FA", edgecolor="black", s=24, zorder=5, lw=0.8, marker="^")
    axC.text(0.5, 16.5, "NS (p=0.245)\nZero Q=0 artifact", ha="center", fontsize=7.2, color=PAL["neutral"], fontweight="bold")
    axC.text(2.5, 50.0, "Condensate: 72.4 mV***\nVestibule: 70.2 mV**", ha="center", fontsize=7.4, fontweight="bold",
             color=PAL["navy"], bbox=dict(boxstyle="round,pad=0.2", fc="#F8F9FA", ec=PAL["navy"], lw=0.8))
    axC.set_xticks(x)
    axC.set_xticklabels([COND_SHORT[c] for c in COND_ORDER], rotation=12)
    axC.set_ylabel("Nernst–Donnan Potential (mV)")
    axC.set_title("Uniform n = 3 Condensate & VSD Vestibule Voltage")
    axC.set_ylim(-55, 62)
    axC.legend(loc="lower left", fontsize=6.9, framealpha=0.93)

    # Panel D: 0-25 ns Donnan charging kinetics across all 12 trajectories
    axD = fig.add_subplot(gs[1, 0])
    add_panel_label(axD, "D")
    t_ns = np.linspace(0.1, 25.0, 250)
    axD.axvspan(12.5, 25.0, color="#E9ECEF", alpha=0.55, label="Equilibrated Window (12.5–25 ns)")
    axD.axhline(0, color="#ADB5BD", lw=0.8, ls=":")
    for c in COND_ORDER:
        jids = t3[t3["condensate_type"] == c]["job_id"].tolist()
        curves = np.array([np.convolve(md_npz[f"{j}__v_donnan_t"], np.ones(5)/5.0, mode="same") for j in jids])
        m = np.mean(curves, axis=0)
        sd = np.std(curves, axis=0, ddof=1)
        axD.plot(t_ns, m, color=PAL[c], lw=2.1, label=f"{COND_SHORT[c]} (n=3)")
        axD.fill_between(t_ns, m - sd, m + sd, color=PAL[c], alpha=0.18)
    axD.set_title("25 ns Counterion Double-Layer Equilibration Kinetics")
    axD.set_xlabel("All-Atom Explicit-Membrane PME Time (ns)")
    axD.set_ylabel("Condensate Donnan $V_m(t)$ (mV)")
    axD.set_xlim(0, 25.0)
    axD.set_ylim(-56, 66)
    axD.legend(loc="lower right", fontsize=7.0, ncol=2, framealpha=0.92)

    # Panel E: K+ vs Cl- Nernst parity & excluded-volume cancellation
    axE = fig.add_subplot(gs[1, 1])
    add_panel_label(axE, "E")
    axE.plot([-50, 60], [-50, 60], color="#6C757D", ls="--", lw=1.1, label="Exact $V_{K^+} = V_{Cl^-}$ Line")
    for c in COND_ORDER:
        sub = t3[t3["condensate_type"] == c]
        axE.scatter(sub["V_Donnan_K_mV"], sub["V_Donnan_Cl_mV"], color=PAL[c], edgecolor="black",
                    s=62, lw=0.9, label=f"{COND_SHORT[c]} ($\\gamma_{{excl}}$={sub['gamma_excluded_vol'].mean():.2f})")
    r_par = np.corrcoef(t3["V_Donnan_K_mV"], t3["V_Donnan_Cl_mV"])[0, 1]
    axE.text(0.05, 0.88, f"12-Trajectory Parity:\n$r = {r_par:.4f}$ ($R^2 = {r_par**2:.3f}$)\nExcluded-volume offset\ncancels in $V_{{sym}}$!",
             transform=axE.transAxes, fontsize=7.5, va="top",
             bbox=dict(boxstyle="round,pad=0.25", fc="#F8F9FA", ec="#CED4DA"))
    axE.set_title("Cation vs. Anion Nernst–Donnan Parity (12 MD Runs)")
    axE.set_xlabel("$V_{Donnan, K^+} = -(RT/F)\\ln([K^+]_{in}/[K^+]_{ext})$ (mV)")
    axE.set_ylabel("$V_{Donnan, Cl^-} = +(RT/F)\\ln([Cl^-]_{in}/[Cl^-]_{ext})$ (mV)")
    axE.set_xlim(-48, 58)
    axE.set_ylim(-48, 58)
    axE.legend(loc="lower right", fontsize=6.8, framealpha=0.93)

    # Panel F: Periodic FFT-Poisson Solute+Ion vs Water-Dipole Cancellation
    axF = fig.add_subplot(gs[1, 2])
    add_panel_label(axF, "F")
    sol_v = [t4.loc["phi_FFT_solute_ion_cond_mV", f"{c}_mean"] / 1000.0 for c in COND_ORDER]
    sol_sd = [t4.loc["phi_FFT_solute_ion_cond_mV", f"{c}_sd"] / 1000.0 for c in COND_ORDER]
    wat_v = [t4.loc["phi_FFT_water_cond_mV", f"{c}_mean"] / 1000.0 for c in COND_ORDER]
    wat_sd = [t4.loc["phi_FFT_water_cond_mV", f"{c}_sd"] / 1000.0 for c in COND_ORDER]
    axF.axhline(0, color="#6C757D", lw=0.9)
    axF.bar(x - w / 2, sol_v, w, yerr=sol_sd, capsize=3.5, color=cols, alpha=0.90, edgecolor="black", lw=0.7,
            label="Solute + Mobile Ions $\\phi_{sol+ion}$ (V)")
    axF.bar(x + w / 2, wat_v, w, yerr=wat_sd, capsize=3.5, color="#56B4E9", alpha=0.55, hatch="..", edgecolor="black", lw=0.7,
            label="Opposing Water Dipole $\\phi_{H_2O}$ (V)")
    axF.text(2.45, 2.35, "4.38 V Solute+Ion Swing\n(p = 4.5e-6***, g = 22.1)\n~98.3% H2O-screened!",
             ha="center", fontsize=7.3, fontweight="bold", color=PAL["navy"],
             bbox=dict(boxstyle="round,pad=0.22", fc="white", ec=PAL["navy"], lw=0.8))
    axF.set_xticks(x)
    axF.set_xticklabels([COND_SHORT[c] for c in COND_ORDER], rotation=12)
    axF.set_ylabel("FFT-Poisson Electrostatic Potential (Volts)")
    axF.set_title("Periodic FFT-Poisson Two-Stage Screening Cascade")
    axF.set_ylim(-3.2, 3.2)
    axF.legend(loc="lower left", fontsize=6.9, framealpha=0.93)

    save_both(fig, "Fig1_P22B_AllAtom_Embedded_4G7V_VSD_Donnan_Battery")


# =====================================================================
# FIGURE 2: Direct 4G7V S4 Gating-Charge, Rotamer & Countercharge Coupling
# =====================================================================
def make_fig2(t3: pd.DataFrame, t4: pd.DataFrame, t6: pd.DataFrame, md_npz) -> None:
    fig = plt.figure(figsize=(16.4, 10.6))
    gs = gridspec.GridSpec(2, 3, figure=fig, hspace=0.40, wspace=0.31,
                           left=0.055, right=0.98, top=0.90, bottom=0.075)

    fig.suptitle(
        "Sim_P22 Discovery 2: Direct Nanosecond 4G7V S4 Gating-Charge Response — Guanidinium Rotamer Torque, Salt Bridges & Counterion Clamp",
        fontsize=12.8, fontweight="bold", y=0.972, color=PAL["navy"]
    )
    fig.text(
        0.5, 0.936,
        "Unrestrained 136-Residue Ci-VSP S1–S4 VSD (R223/R226/R229/R232 + Phe161 Gasket, Zero PBC Jumps max CA–CA = 4.10 A) | Uniform n = 3 Replicates per State",
        ha="center", fontsize=8.9, color="#495057", style="italic"
    )

    # Panel A: S4 Arginine Gating-Charge Ladder (CZ & CA z-coordinates across bilayer)
    axA = fig.add_subplot(gs[0, 0])
    add_panel_label(axA, "A")
    elems = ["R1 (Arg223)", "R2 (Arg226)", "F161 Gasket", "R3 (Arg229)", "R4 (Arg232)"]
    axA.axhspan(-3.0, 5.0, color="#FFF3CD", alpha=0.45, label="Phe161 Hydrophobic Gasket Zone")
    axA.axhline(0, color="#ADB5BD", lw=0.9, ls=":")
    offsets = {"bare": -0.24, "neutral": -0.08, "anionic": +0.08, "cationic": +0.24}
    for c in COND_ORDER:
        sub = t6[t6["condensate_type"] == c].set_index("gating_element").loc[elems]
        xp = np.arange(len(elems)) + offsets[c]
        axA.errorbar(xp, sub["CZ_z_mean_A"], yerr=sub["CZ_z_sd_A"], fmt="o", color=PAL[c],
                     ms=6.0, lw=1.4, capsize=2.8, label=f"{COND_SHORT[c]} CZ")
        axA.scatter(xp, sub["CA_z_mean_A"], marker="s", s=22, facecolors="none", edgecolors=PAL[c], lw=1.1)
    axA.set_xticks(np.arange(len(elems)))
    axA.set_xticklabels(["R1\n(R223)", "R2\n(R226)", "Plug\n(F161)", "R3\n(R229)", "R4\n(R232)"])
    axA.set_ylabel("Bilayer Normal Position z (A; +Z Intra)")
    axA.set_title("S4 Gating-Charge Ladder (Filled=CZ, Open=CA)")
    axA.set_ylim(-14.5, 16.5)
    axA.legend(loc="upper left", fontsize=6.7, framealpha=0.93)

    # Panel B: Mean Guanidinium Sidechain Projection (z_CZ - z_CA) across R223-R232
    axB = fig.add_subplot(gs[0, 1])
    add_panel_label(axB, "B")
    x = np.arange(len(COND_ORDER))
    means = [t4.loc["dz_guan_mean_A", f"{c}_mean"] for c in COND_ORDER]
    sds = [t4.loc["dz_guan_mean_A", f"{c}_sd"] for c in COND_ORDER]
    cols = [PAL[c] for c in COND_ORDER]
    axB.axhline(0, color="#6C757D", lw=0.9)
    axB.bar(x, means, 0.56, yerr=sds, capsize=4.0, color=cols, alpha=0.88, edgecolor="black", lw=0.8)
    rng = np.random.default_rng(42)
    for idx, c in enumerate(COND_ORDER):
        vals = t3[t3["condensate_type"] == c]["dz_guan_mean_A"]
        axB.scatter(np.full(len(vals), idx) + rng.uniform(-0.08, 0.08, len(vals)), vals,
                    color="white", edgecolor="black", s=34, zorder=5, lw=1.0)
    # Significance brackets vs Neutral Q=0
    axB.plot([1, 1, 3, 3], [0.75, 1.05, 1.05, 0.75], color=PAL["cationic"], lw=1.2)
    axB.text(2.0, 1.12, "-2.19 A Swivel (p = 0.0154*, g = -2.65)", ha="center", fontsize=7.5, fontweight="bold", color=PAL["cationic"])
    axB.plot([1, 1, 2, 2], [0.35, 0.55, 0.55, 0.35], color=PAL["anionic"], lw=1.1)
    axB.text(1.5, 0.60, "-1.70 A (p = 0.0219*)", ha="center", fontsize=7.2, fontweight="bold", color=PAL["anionic"])
    axB.set_xticks(x)
    axB.set_xticklabels([COND_SHORT[c] for c in COND_ORDER], rotation=10)
    axB.set_ylabel("Mean Guanidinium Vector $z_{CZ} - z_{CA}$ (A)")
    axB.set_title("Fast Nanosecond S4 Guanidinium Rotamer Torque")
    axB.set_ylim(-3.3, 1.65)

    # Panel C: Per-Arginine Guanidinium Sidechain Shift vs Neutral Q=0
    axC = fig.add_subplot(gs[0, 2])
    add_panel_label(axC, "C")
    r_cols = ["dz_guan_R223_A", "dz_guan_R226_A", "dz_guan_R229_A", "dz_guan_R232_A"]
    r_lbls = ["R1 (Arg223)\nExtracellular", "R2 (Arg226)\nGasket-Above", "R3 (Arg229)\nVestibule", "R4 (Arg232)\nIntracellular"]
    xr = np.arange(4)
    w = 0.25
    axC.axhline(0, color="#6C757D", lw=0.9)
    for k_i, c in enumerate(["bare", "anionic", "cationic"]):
        d_vals = [t4.loc[rc, f"{c}_mean"] - t4.loc[rc, "neutral_mean"] for rc in r_cols]
        d_sems = [math.hypot(t4.loc[rc, f"{c}_sem"], t4.loc[rc, "neutral_sem"]) for rc in r_cols]
        axC.bar(xr + (k_i - 1) * w, d_vals, w, yerr=d_sems, capsize=3.0, color=PAL[c], alpha=0.88,
                edgecolor="black", lw=0.7, label=f"{COND_SHORT[c]} vs Q=0")
    axC.text(2.5, -4.15, "Cytoplasmic R3/R4 swivel\n-2.7 to -3.2 A away from +40e!", ha="center",
             fontsize=7.3, fontweight="bold", color=PAL["cationic"],
             bbox=dict(boxstyle="round,pad=0.2", fc="#FFF5F0", ec=PAL["cationic"], lw=0.8))
    axC.set_xticks(xr)
    axC.set_xticklabels(r_lbls, fontsize=7.6)
    axC.set_ylabel("$\\Delta(z_{CZ} - z_{CA})$ vs. Neutral Q=0 (A)")
    axC.set_title("Per-Arginine Sidechain Reorientation Profile")
    axC.set_ylim(-4.6, 1.2)
    axC.legend(loc="upper right", fontsize=6.9, framealpha=0.93)

    # Panel D: S4 Axial Shift (S1-S3 Scaffold Frame) vs S4 Helix Tilt Angle
    axD = fig.add_subplot(gs[1, 0])
    add_panel_label(axD, "D")
    axD.axhline(0, color="#ADB5BD", lw=0.8, ls=":")
    for c in COND_ORDER:
        sub = t3[t3["condensate_type"] == c]
        axD.scatter(sub["S4_tilt_deg"], sub["dS4_aln_S123_A"], color=PAL[c], edgecolor="black",
                    s=58, lw=0.9, alpha=0.85, label=f"{COND_SHORT[c]} reps")
        mx, sx = sub["S4_tilt_deg"].mean(), sub["S4_tilt_deg"].std(ddof=1)
        my, sy = sub["dS4_aln_S123_A"].mean(), sub["dS4_aln_S123_A"].std(ddof=1)
        axD.errorbar([mx], [my], xerr=[sx], yerr=[sy], fmt="D", color=PAL[c], ms=8.5,
                     mec="black", mew=1.1, lw=1.6, capsize=3.5, zorder=6)
    axD.annotate("Anionic -40e pulls S4\n+4.02 A inward vs Q=0\n(3/3 sep, g = +1.71)",
                 xy=(12.05, 0.30), xytext=(15.5, 1.45), fontsize=7.3, fontweight="bold", color=PAL["anionic"],
                 bbox=dict(boxstyle="round,pad=0.2", fc="white", ec=PAL["anionic"], lw=0.8),
                 arrowprops=dict(arrowstyle="->", color=PAL["anionic"], lw=1.0))
    axD.annotate("Cationic +40e straightens\nS4 upright (8.0 deg,\n-10.4 deg vs Q=0, 3/3 sep)",
                 xy=(8.02, -0.75), xytext=(4.5, -5.3), fontsize=7.3, fontweight="bold", color=PAL["cationic"],
                 bbox=dict(boxstyle="round,pad=0.2", fc="white", ec=PAL["cationic"], lw=0.8),
                 arrowprops=dict(arrowstyle="->", color=PAL["cationic"], lw=1.0))
    axD.set_xlabel("S4 Helix Tilt Angle $\\theta_{S4}$ from Bilayer Normal (deg)")
    axD.set_ylabel("Scaffold-Aligned S4 Shift $\\Delta z_{S4|S1-S3}$ (A)")
    axD.set_title("2D Gating Mechanics: S4 Axial Pull vs. Upright Alignment")
    axD.set_xlim(3.5, 30.0)
    axD.set_ylim(-6.6, 3.2)
    axD.legend(loc="lower right", fontsize=6.7, framealpha=0.93)

    # Panel E: S1-S3 Countercharge Salt-Bridge Distances (D129, D164, E183, D186)
    axE = fig.add_subplot(gs[1, 1])
    add_panel_label(axE, "E")
    sb_cols = ["dist_D129_R223_A", "dist_D164_R229_A", "dist_E183_R226_A", "dist_D186_R229_A", "dist_D186_R232_A"]
    sb_lbls = ["D129–R223\n(S1-R1)", "D164–R229\n(S2-R3)", "E183–R226*\n(S3-R2)", "D186–R229\n(S3-R3)", "D186–R232\n(S3-R4)"]
    xs = np.arange(len(sb_cols))
    w_sb = 0.20
    for k_i, c in enumerate(COND_ORDER):
        m_sb = [t4.loc[sc, f"{c}_mean"] for sc in sb_cols]
        s_sb = [t4.loc[sc, f"{c}_sd"] for sc in sb_cols]
        axE.bar(xs + (k_i - 1.5) * w_sb, m_sb, w_sb, yerr=s_sb, capsize=2.5, color=PAL[c],
                alpha=0.88, edgecolor="black", lw=0.65, label=COND_SHORT[c])
    axE.annotate("E183–R226 tightens\n-1.80 A (p = 0.0388*)", xy=(2.1, 13.25), xytext=(1.1, 16.8),
                 fontsize=7.3, fontweight="bold", color=PAL["anionic"],
                 arrowprops=dict(arrowstyle="->", color=PAL["anionic"], lw=1.0))
    axE.set_xticks(xs)
    axE.set_xticklabels(sb_lbls, fontsize=7.5)
    axE.set_ylabel("Equilibrated $C_\\alpha - C_\\alpha$ Distance (A)")
    axE.set_title("S1–S3 Acidic Countercharge – S4 Arginine Network")
    axE.set_ylim(0, 18.8)
    axE.legend(loc="upper right", fontsize=6.7, ncol=2, framealpha=0.93)

    # Panel F: Counterion Double-Layer Structural Clamp (RMSD time series & per-condition bar)
    axF = fig.add_subplot(gs[1, 2])
    add_panel_label(axF, "F")
    t_ns = np.linspace(0.1, 25.0, 250)
    axF.axvspan(12.5, 25.0, color="#E9ECEF", alpha=0.55)
    for c in COND_ORDER:
        jids = t3[t3["condensate_type"] == c]["job_id"].tolist()
        curves = np.array([md_npz[f"{j}__rmsd_all_t"] for j in jids])
        m = np.mean(curves, axis=0)
        sd = np.std(curves, axis=0, ddof=1)
        eq_val = t4.loc["RMSD_VSD_all_A", f"{c}_mean"]
        axF.plot(t_ns, m, color=PAL[c], lw=2.1, label=f"{COND_SHORT[c]} ({eq_val:.2f} A)")
        axF.fill_between(t_ns, m - sd, m + sd, color=PAL[c], alpha=0.16)
    axF.text(0.97, 0.94, "Charged Battery Double-Layer Clamp:\n• Cationic +40e: -46.5% RMSD (p=3.1e-4***)\n• Anionic -40e: -36.1% RMSD (p=0.048*)",
             transform=axF.transAxes, ha="right", va="top", fontsize=7.2, fontweight="bold", color=PAL["navy"],
             bbox=dict(boxstyle="round,pad=0.23", fc="white", ec=PAL["navy"], lw=0.8))
    axF.set_xlabel("All-Atom Explicit-Membrane PME Time (ns)")
    axF.set_ylabel("S1–S4 VSD Backbone $C_\\alpha$ RMSD (A)")
    axF.set_title("Electrostatic Counterion Clamp Stabilizes VSD Bundle")
    axF.set_xlim(0, 25.0)
    axF.set_ylim(0, 9.2)
    axF.legend(loc="lower right", fontsize=6.9, framealpha=0.93)

    save_both(fig, "Fig2_P22B_Direct_4G7V_S4_Gating_Charge_and_Rotamer_Coupling")


# =====================================================================
# FIGURE 3: Atomic Cross-Sections, Electrostatic Gating Work & Contact Map
# =====================================================================
def make_fig3(t3: pd.DataFrame, t4: pd.DataFrame, t6: pd.DataFrame, md_npz) -> None:
    fig = plt.figure(figsize=(16.6, 10.5))
    gs = gridspec.GridSpec(2, 3, figure=fig, hspace=0.38, wspace=0.30,
                           left=0.055, right=0.955, top=0.90, bottom=0.075)

    fig.suptitle(
        "Sim_P22 Discovery 3: Atomic Membrane Cross-Sections of Embedded 4G7V VSD, Per-Arginine Electrostatic Work & RMSF/Contact Audit",
        fontsize=12.8, fontweight="bold", y=0.972, color=PAL["navy"]
    )
    fig.text(
        0.5, 0.936,
        "Equilibrated 12.5–25.0 ns Kabsch-Aligned 4G7V S1–S4 Architecture | Intracellular Wetting Condensate Ring (+26 to +46 A) Couples Selective k_B T Bias onto R3/R4",
        ha="center", fontsize=8.9, color="#495057", style="italic"
    )

    res_nums = md_npz["res_nums"]
    rnum_to_idx = {int(rn): i for i, rn in enumerate(res_nums)}
    s123_idx = [i for i, rn in enumerate(res_nums) if rn < 212]
    s4_idx = [i for i, rn in enumerate(res_nums) if rn >= 212]

    # Panels A, B, C: X-Z Membrane Cross-Sections for Neutral Q=0, Anionic -40e, Cationic +40e
    panel_specs = [
        (gs[0, 0], "A", "neutral", "P22B_04_POPC_4G7V_NeutralQ0_VSD_100mM_rep1",
         "Neutral Q=0 + 4G7V VSD (+10.2 mV)", "#E2F3EE"),
        (gs[0, 1], "B", "anionic", "P22B_07_POPC_4G7V_AnionicNeg40e_VSD_100mM_rep1",
         "Anionic -40e Battery + VSD (-30.7 mV)", "#E3F2FD"),
        (gs[0, 2], "C", "cationic", "P22B_10_POPC_4G7V_CationicPos40e_VSD_100mM_rep1",
         "Cationic +40e Battery + VSD (+41.7 mV)", "#FBE9E7"),
    ]
    for sub_gs, plbl, ctype, rep_jid, ptitle, cond_fc in panel_specs:
        ax = fig.add_subplot(sub_gs)
        add_panel_label(ax, plbl)
        # Draw POPC bilayer leaflets (-20 to +20 A) and intracellular condensate (+26 to +46 A)
        ax.axhspan(-19.5, 19.5, color="#F1F3F5", alpha=0.85, zorder=0)
        ax.axhline(-19.5, color="#ADB5BD", lw=1.2, ls="--")
        ax.axhline(19.5, color="#ADB5BD", lw=1.2, ls="--")
        ax.axhspan(26.0, 44.0, color=cond_fc, alpha=0.85, zorder=0)
        ax.text(-21.5, 35.0, f"{COND_SHORT[ctype]} Condensate\n(4x 12-mer Ring, z=+26..44 A)",
                fontsize=7.1, fontweight="bold", color=PAL[ctype], va="center")
        ax.text(21.5, -24.5, "Extracellular (-Z)", fontsize=6.9, color="#6C757D", ha="right")
        ax.text(21.5, 22.0, "Intracellular Vestibule (+Z)", fontsize=6.9, color="#495057", ha="right", fontweight="bold")

        # Mean equilibrated aligned CA coordinates (in Angstroms, centered on VSD XY=0, Z=0)
        jids = t3[t3["condensate_type"] == ctype]["job_id"].tolist()
        ca_eq = np.mean([np.mean(md_npz[f"{j}__ca_aln_nm"][125:], axis=0) for j in jids], axis=0) * 10.0
        ca_eq[:, 0] -= np.mean(ca_eq[:, 0])
        ca_eq[:, 2] -= np.mean(ca_eq[:, 2])

        ax.plot(ca_eq[s123_idx, 0], ca_eq[s123_idx, 2], "-o", color="#868E96", lw=1.8, ms=3.0, alpha=0.78, label="S1–S3 Scaffold")
        ax.plot(ca_eq[s4_idx, 0], ca_eq[s4_idx, 2], "-o", color=PAL[ctype], lw=2.8, ms=4.0, label="S4 Voltage Sensor")

        # Plot Phe161 gasket & Glu183 countercharge
        f161_p = ca_eq[rnum_to_idx[161]]
        e183_p = ca_eq[rnum_to_idx[183]]
        ax.scatter([f161_p[0]], [f161_p[2]], marker="*", s=135, color="#E69F00", edgecolor="black", zorder=7, label="Phe161 Gasket")
        ax.scatter([e183_p[0]], [e183_p[2]], marker="v", s=65, color="#7D3C98", edgecolor="black", zorder=7, label="Glu183 (S3)")

        # Plot R223, R226, R229, R232 + guanidinium CZ vector arrows
        sub6 = t6[t6["condensate_type"] == ctype].set_index("residue_num")
        for rnum, rshort in [(223, "R1"), (226, "R2"), (229, "R3"), (232, "R4")]:
            p_ca = ca_eq[rnum_to_idx[rnum]]
            dz_g = float(sub6.loc[rnum, "dz_guanidinium_mean_A"])
            ax.scatter([p_ca[0]], [p_ca[2]], s=54, color=PAL[ctype], edgecolor="black", zorder=8)
            ax.annotate("", xy=(p_ca[0] + 2.0, p_ca[2] + dz_g), xytext=(p_ca[0], p_ca[2]),
                        arrowprops=dict(arrowstyle="-|>", color="#C0392B" if ctype == "cationic" else PAL["navy"], lw=1.35))
            ax.text(9.8, p_ca[2], f"{rshort} ({dz_g:+.1f}A)", fontsize=6.8, fontweight="bold", color=PAL["dark"],
                    va="center", bbox=dict(boxstyle="round,pad=0.14", fc="white", ec=PAL[ctype], alpha=0.90, lw=0.6))

        ax.set_title(ptitle, fontsize=9.6)
        ax.set_xlabel("Transverse Membrane Coordinate X (A)")
        ax.set_ylabel("Membrane Normal Z (A)")
        ax.set_xlim(-23, 23)
        ax.set_ylim(-28, 46)
        if plbl == "A":
            ax.legend(loc="lower left", fontsize=6.4, framealpha=0.92)

    # Panel D: Local Electrostatic Energy q*Phi(z_CZ) in k_B T on R1-R4
    axD = fig.add_subplot(gs[1, 0])
    add_panel_label(axD, "D")
    r_elems = ["R1 (Arg223)", "R2 (Arg226)", "R3 (Arg229)", "R4 (Arg232)"]
    xr = np.arange(4)
    w = 0.20
    axD.axhline(0, color="#6C757D", lw=0.9)
    for k_i, c in enumerate(COND_ORDER):
        sub = t6[t6["condensate_type"] == c].set_index("gating_element").loc[r_elems]
        axD.bar(xr + (k_i - 1.5) * w, sub["electrostatic_energy_qPhi_kT"], w,
                yerr=sub["electrostatic_energy_sd_kT"], capsize=2.3, color=PAL[c],
                alpha=0.88, edgecolor="black", lw=0.65, label=COND_SHORT[c])
    axD.text(1.35, 1.48, "Focused across Phe161 gasket:\nR3 & R4 feel -1.2 to +1.2 k_B T each\n(~3.9 k_B T combined R1–R4 swing!)",
             ha="center", fontsize=7.2, fontweight="bold", color=PAL["navy"],
             bbox=dict(boxstyle="round,pad=0.2", fc="#F8F9FA", ec=PAL["navy"], lw=0.8))
    axD.set_xticks(xr)
    axD.set_xticklabels(["R1 (R223)\nExtra", "R2 (R226)\nGasket", "R3 (R229)\nVestibule", "R4 (R232)\nIntra"])
    axD.set_ylabel("Electrostatic Potential Energy $e\\Phi_{ND}(z_{CZ})$ ($k_B T$)")
    axD.set_title("Per-Arginine Donnan Electrostatic Work Profile")
    axD.set_ylim(-1.75, 2.05)
    axD.legend(loc="upper left", fontsize=6.8, framealpha=0.93)

    # Panel E: Per-Residue Backbone RMSF across 136 residues of 4G7V Chain S (101-236)
    axE = fig.add_subplot(gs[1, 1])
    add_panel_label(axE, "E")
    for s_lo, s_hi, slbl in [(112, 136, "S1"), (148, 174, "S2"), (180, 205, "S3"), (215, 235, "S4")]:
        axE.axvspan(s_lo, s_hi, color="#E9ECEF", alpha=0.65)
        axE.text(0.5 * (s_lo + s_hi), 5.65, slbl, ha="center", fontsize=8.0, fontweight="bold", color=PAL["navy"])
    for c in COND_ORDER:
        jids = t3[t3["condensate_type"] == c]["job_id"].tolist()
        rmsf_m = np.mean([md_npz[f"{j}__rmsf_A"] for j in jids], axis=0)
        axE.plot(res_nums, rmsf_m, color=PAL[c], lw=1.9, label=COND_SHORT[c])
    axE.set_xlabel("4G7V Ci-VSP VSD Residue Number (101–236)")
    axE.set_ylabel("Equilibrated $C_\\alpha$ RMSF (A)")
    axE.set_title("Per-Residue VSD Flexibility & TM Helix Integrity")
    axE.set_xlim(101, 236)
    axE.set_ylim(0, 6.2)
    axE.legend(loc="upper left", fontsize=6.8, ncol=2, framealpha=0.93)

    # Panel F: 136x136 Contact Distance-Difference Matrix (Anionic -40e minus Neutral Q=0)
    axF = fig.add_subplot(gs[1, 2])
    add_panel_label(axF, "F")
    def mean_dist_mat(ctype: str) -> np.ndarray:
        jids = t3[t3["condensate_type"] == ctype]["job_id"].tolist()
        mats = []
        for j in jids:
            ca_eq = md_npz[f"{j}__ca_aln_nm"][125:] * 10.0
            # Mean pairwise CA distance over equilibrated window (sample every 5 frames for speed)
            sub_ca = ca_eq[::5]
            dmat = np.mean(np.linalg.norm(sub_ca[:, :, None, :] - sub_ca[:, None, :, :], axis=3), axis=0)
            mats.append(dmat)
        return np.mean(mats, axis=0)

    d_diff = mean_dist_mat("anionic") - mean_dist_mat("neutral")
    im = axF.imshow(d_diff, cmap="RdBu_r", vmin=-4.0, vmax=4.0, origin="lower",
                    extent=[101, 236, 101, 236], aspect="auto")
    cb = fig.colorbar(im, ax=axF, fraction=0.046, pad=0.03)
    cb.set_label("$\\Delta D_{ij}$ (Anionic -40e minus Q=0, A)", fontsize=7.8)
    for bnd in (136, 174, 205, 215):
        axF.axhline(bnd, color="black", lw=0.45, ls=":", alpha=0.5)
        axF.axvline(bnd, color="black", lw=0.45, ls=":", alpha=0.5)
    axF.set_title("Pairwise $C_\\alpha$ Distance Shift ($\\Delta D_{ij}$: -40e vs. Q=0)")
    axF.set_xlabel("4G7V VSD Residue i")
    axF.set_ylabel("4G7V VSD Residue j")

    save_both(fig, "Fig3_P22B_3D_Structural_CrossSection_and_Electrostatic_Work")


def main() -> None:
    t3, t4, t6, md_npz = load_data()
    make_fig1(t3, t4, md_npz)
    make_fig2(t3, t4, t6, md_npz)
    make_fig3(t3, t4, t6, md_npz)
    print("[03_generate_figures_1_to_3_p22] ALL 3 ALL-ATOM VSD PLATES COMPLETE.")


if __name__ == "__main__":
    main()
