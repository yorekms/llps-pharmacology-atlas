#!/usr/bin/env python3
"""
Sim_P16 Bioelectric "Condensate Batteries" at Excitable Ion-Channel Membranes
Publication-Grade 350-DPI Figure Generator (6 Multi-Panel Figures, PNG + PDF).
100% CPU-ONLY (Matplotlib Agg backend).
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

OUT_ROOT = Path(r"Z:\Matt\Sim_P16_Bioelectric_Condensate_Batteries_Membranes\01_COMPLETE_ANALYSIS_AND_FIGURES")
TABLES_DIR = OUT_ROOT / "tables"
FIGS_DIR = OUT_ROOT / "figures"
FIGS_DIR.mkdir(parents=True, exist_ok=True)

bundle = json.loads((TABLES_DIR / "P16_Master_Analysis_Results.json").read_text(encoding="utf-8"))
df_b = pd.read_csv(TABLES_DIR / "Table1_P16B_AllAtom_PerJob_Metrics.csv")
df_b_cond = pd.read_csv(TABLES_DIR / "Table2_P16B_Condition_Summary_Stats.csv")
df_a = pd.read_csv(TABLES_DIR / "Table3_P16A_CG_Wetting_Bioelectric_Summary.csv")
df_gate = pd.read_csv(TABLES_DIR / "Table5_IonChannel_Boltzmann_Gating_Projections.csv")

# Global Nature/Science Matplotlib styling
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
    "font.size": 10,
    "axes.titlesize": 11.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 10.5,
    "axes.labelweight": "bold",
    "xtick.labelsize": 9.3,
    "ytick.labelsize": 9.3,
    "legend.fontsize": 8.6,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.linewidth": 1.1,
    "xtick.major.width": 1.0,
    "ytick.major.width": 1.0,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "savefig.dpi": 350,
    "pdf.fonttype": 42,
})

COND_ORDER = [
    "Bare POPC (150 mM)",
    "Neutral Q=0 (150 mM)",
    "Anionic -40e (150 mM)",
    "Anionic -40e (60 mM)",
    "Cationic +40e (150 mM)",
    "Cationic +40e (60 mM)",
]
COND_SHORT = [
    "Bare POPC\n150 mM",
    "Neutral Q=0\n150 mM",
    "Anionic -40e\n150 mM",
    "Anionic -40e\n60 mM",
    "Cationic +40e\n150 mM",
    "Cationic +40e\n60 mM",
]
COND_COLORS = {
    "Bare POPC (150 mM)": "#475569",
    "Neutral Q=0 (150 mM)": "#94A3B8",
    "Anionic -40e (150 mM)": "#2563EB",
    "Anionic -40e (60 mM)": "#1E3A8A",
    "Cationic +40e (150 mM)": "#EA580C",
    "Cationic +40e (60 mM)": "#B91C1C",
}


def panel_tag(ax, label: str, x: float = -0.11, y: float = 1.08) -> None:
    ax.text(x, y, label, transform=ax.transAxes, fontsize=14, fontweight="bold",
            va="top", ha="left", color="#0F172A")


def save_fig(fig: plt.Figure, stem: str) -> None:
    fig.savefig(FIGS_DIR / f"{stem}.png", dpi=350, bbox_inches="tight", facecolor="white")
    fig.savefig(FIGS_DIR / f"{stem}.pdf", bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"  [SAVED] {stem}.png & .pdf")


def get_cond_profile(cond_label: str, key: str) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    profs = [v for v in bundle["p16b_profiles"].values() if v["condition"] == cond_label]
    z = np.array(profs[0]["z_nm"], dtype=float)
    arr = np.array([p[key] for p in profs], dtype=float)
    return z, np.mean(arr, axis=0), np.std(arr, axis=0, ddof=1) / math.sqrt(len(arr))


# =============================================================================
# FIGURE 1: All-Atom P16B K+/Cl- Donnan Battery Polarization & Mirror Symmetry
# =============================================================================
def make_fig1() -> None:
    fig = plt.figure(figsize=(16.5, 11.2))
    gs = gridspec.GridSpec(2, 2, figure=fig, hspace=0.34, wspace=0.25)

    # --- Panel A: Spatial [K+](z) & [Cl-](z) across POPC bilayer ---
    axA = fig.add_subplot(gs[0, 0])
    # Shaded membrane & condensate regions
    axA.axvspan(-2.1, 2.1, color="#FEF3C7", alpha=0.55, zorder=0, label="POPC bilayer (|z|<2.1 nm)")
    axA.axvspan(2.2, 4.4, color="#E0E7FF", alpha=0.42, zorder=0, label="Intracellular condensate zone")
    axA.axvline(0.0, color="#B45309", ls=":", lw=1.0, alpha=0.7)

    # Plot Anionic 60mM K+ & Cl-, Cationic 60mM Cl- & K+, and Bare Ctrl K+/Cl-
    z, k_an60, k_an60_s = get_cond_profile("Anionic -40e (60 mM)", "K_M")
    _, cl_an60, cl_an60_s = get_cond_profile("Anionic -40e (60 mM)", "Cl_M")
    _, k_cat60, k_cat60_s = get_cond_profile("Cationic +40e (60 mM)", "K_M")
    _, cl_cat60, cl_cat60_s = get_cond_profile("Cationic +40e (60 mM)", "Cl_M")
    _, k_bare, _ = get_cond_profile("Bare POPC (150 mM)", "K_M")
    _, cl_bare, _ = get_cond_profile("Bare POPC (150 mM)", "Cl_M")

    axA.plot(z, k_an60, color="#1E3A8A", lw=2.4, label=r"Anionic -40e (60 mM): [K$^+$]")
    axA.fill_between(z, np.maximum(0, k_an60 - k_an60_s), k_an60 + k_an60_s, color="#1E3A8A", alpha=0.16)
    axA.plot(z, cl_an60, color="#3B82F6", lw=1.8, ls="--", label=r"Anionic -40e (60 mM): [Cl$^-$]")

    axA.plot(z, cl_cat60, color="#B91C1C", lw=2.4, label=r"Cationic +40e (60 mM): [Cl$^-$]")
    axA.fill_between(z, np.maximum(0, cl_cat60 - cl_cat60_s), cl_cat60 + cl_cat60_s, color="#B91C1C", alpha=0.16)
    axA.plot(z, k_cat60, color="#F97316", lw=1.8, ls="--", label=r"Cationic +40e (60 mM): [K$^+$]")

    axA.plot(z, 0.5 * (k_bare + cl_bare), color="#475569", lw=1.6, ls=":", label=r"Bare POPC (150 mM): K$^+$/Cl$^-$")

    axA.text(0.0, 0.89, "POPC\nBilayer", ha="center", va="top", fontsize=8.8, fontweight="bold", color="#92400E")
    axA.text(3.3, 0.89, "Wetting\nCondensate", ha="center", va="top", fontsize=8.8, fontweight="bold", color="#3730A3")
    axA.text(-3.8, 0.89, "Extracellular\nBulk", ha="center", va="top", fontsize=8.5, color="#475569")
    axA.set_xlim(-5.2, 5.2)
    axA.set_ylim(-0.02, 0.93)
    axA.set_xlabel("z coordinate relative to POPC midplane (nm)")
    axA.set_ylabel("Equilibrated Ion Concentration (M)")
    axA.set_title("All-Atom Explicit KCl Donnan Partitioning Across Bilayer")
    axA.grid(alpha=0.22)
    axA.legend(loc="upper left", fontsize=7.6, frameon=True, framealpha=0.92, ncol=1)
    panel_tag(axA, "A")

    # --- Panel B: Intracellular [K+] vs [Cl-] grouped bars + individual replicates ---
    axB = fig.add_subplot(gs[0, 1])
    x = np.arange(len(COND_ORDER))
    w = 0.36
    k_means = [df_b_cond.loc[df_b_cond["condition"] == c, "K_intra_M_mean"].iloc[0] for c in COND_ORDER]
    k_sems = [df_b_cond.loc[df_b_cond["condition"] == c, "K_intra_M_repSEM"].iloc[0] for c in COND_ORDER]
    cl_means = [df_b_cond.loc[df_b_cond["condition"] == c, "Cl_intra_M_mean"].iloc[0] for c in COND_ORDER]
    cl_sems = [df_b_cond.loc[df_b_cond["condition"] == c, "Cl_intra_M_repSEM"].iloc[0] for c in COND_ORDER]

    axB.bar(x - w / 2, k_means, width=w, color="#2563EB", edgecolor="#0F172A", lw=0.8, yerr=k_sems, capsize=3.5, label=r"[K$^+$]$_{\mathrm{intra}}$ (M)", zorder=3)
    axB.bar(x + w / 2, cl_means, width=w, color="#DC2626", edgecolor="#0F172A", lw=0.8, yerr=cl_sems, capsize=3.5, label=r"[Cl$^-$]$_{\mathrm{intra}}$ (M)", zorder=3)

    # Overlay replicate points & K+/Cl- selectivity annotations
    ratios_txt = ["1.0x", "0.9x", "8.3x\nK+/Cl-", "26.2x\nK+/Cl-", "13.8x\nCl-/K+", "37.3x\nCl-/K+"]
    for i, c in enumerate(COND_ORDER):
        sub = df_b[df_b["condition"] == c]
        axB.scatter(np.full(len(sub), x[i] - w / 2) + np.array([-0.04, 0.04]), sub["K_intra_M"], color="white", edgecolor="#1E3A8A", s=26, zorder=5, lw=1.1)
        axB.scatter(np.full(len(sub), x[i] + w / 2) + np.array([-0.04, 0.04]), sub["Cl_intra_M"], color="white", edgecolor="#991B1B", s=26, zorder=5, lw=1.1)
        ymax = max(k_means[i] + k_sems[i], cl_means[i] + cl_sems[i], float(sub["K_intra_M"].max()), float(sub["Cl_intra_M"].max()))
        col_txt = "#1E3A8A" if "Anionic" in c else ("#B91C1C" if "Cationic" in c else "#475569")
        axB.text(x[i], ymax + 0.032, ratios_txt[i], ha="center", va="bottom", fontsize=8.0, fontweight="bold", color=col_txt)

    axB.set_xticks(x)
    axB.set_xticklabels(COND_SHORT, fontsize=8.5)
    axB.set_ylim(0, 0.84)
    axB.set_ylabel("Intracellular Leaflet Concentration (M)")
    axB.set_title("Symmetric Counterion Accumulation & Co-Ion Exclusion")
    axB.grid(axis="y", alpha=0.22)
    axB.legend(loc="upper left", frameon=True, framealpha=0.92)
    panel_tag(axB, "B")

    # --- Panel C: Exact Nernst-Donnan Potential (dV_sym, dV_K, dV_Cl) ---
    axC = fig.add_subplot(gs[1, 0])
    # Shaded physiological S4 gating sensitivity zones
    axC.axhspan(-45, -25, color="#DBEAFE", alpha=0.55, zorder=0)
    axC.axhspan(25, 45, color="#FEE2E2", alpha=0.55, zorder=0)
    axC.axhline(0.0, color="#0F172A", lw=1.0, zorder=2)

    dv_means = [df_b_cond.loc[df_b_cond["condition"] == c, "dV_Donnan_sym_mV_mean"].iloc[0] for c in COND_ORDER]
    dv_sems = [df_b_cond.loc[df_b_cond["condition"] == c, "dV_Donnan_sym_mV_repSEM"].iloc[0] for c in COND_ORDER]
    bar_cols = [COND_COLORS[c] for c in COND_ORDER]

    axC.bar(x, dv_means, width=0.56, color=bar_cols, edgecolor="#0F172A", lw=0.9, yerr=dv_sems, capsize=4, zorder=3, alpha=0.92)
    for i, c in enumerate(COND_ORDER):
        sub = df_b[df_b["condition"] == c]
        axC.scatter(np.full(len(sub), x[i]) + np.array([-0.10, 0.10]), sub["dV_Donnan_sym_mV"],
                    color="white", edgecolor="#0F172A", s=34, zorder=5, lw=1.2)
        axC.scatter(np.full(len(sub), x[i]) - 0.18, sub["dV_Donnan_K_mV"], marker="^", color="#1D4ED8", s=22, alpha=0.7, zorder=4)
        axC.scatter(np.full(len(sub), x[i]) + 0.18, sub["dV_Donnan_Cl_mV"], marker="v", color="#DC2626", s=22, alpha=0.7, zorder=4)
        y_off = (dv_means[i] + dv_sems[i] + 3.2) if dv_means[i] >= 0 else (dv_means[i] - dv_sems[i] - 5.0)
        va = "bottom" if dv_means[i] >= 0 else "top"
        axC.text(x[i], y_off, f"{dv_means[i]:+.1f} mV", ha="center", va=va, fontsize=8.4, fontweight="bold", color=bar_cols[i])

    axC.text(0.02, 35, "Physiological S4 Gating Band", ha="left", va="center", fontsize=7.8, color="#991B1B", style="italic")
    axC.text(5.48, -35, "Physiological\nS4 Gating Band", ha="right", va="center", fontsize=7.8, color="#1E3A8A", style="italic")
    axC.text(0.02, 0.96, f"One-Way ANOVA (n=2x6 reps): F = 51.4, p = 7.6e-5\n2-ns Blocks (n=10x6): F = 223.8, p = 8.4e-35",
             transform=axC.transAxes, fontsize=8.0, va="top", ha="left",
             bbox=dict(boxstyle="round,pad=0.3", fc="#F8FAFC", ec="#CBD5E1", lw=0.8))

    handles_c = [
        Line2D([0], [0], marker="o", color="w", markerfacecolor="white", markeredgecolor="#0F172A", markersize=6, label=r"Replicate $\Delta V_{\mathrm{sym}}$"),
        Line2D([0], [0], marker="^", color="w", markerfacecolor="#1D4ED8", markersize=6, label=r"$\Delta V_K$ (K$^+$ Nernst)"),
        Line2D([0], [0], marker="v", color="w", markerfacecolor="#DC2626", markersize=6, label=r"$\Delta V_{Cl}$ (Cl$^-$ Nernst)"),
    ]
    axC.legend(handles=handles_c, loc="lower left", fontsize=7.8, frameon=True, framealpha=0.92)
    axC.set_xticks(x)
    axC.set_xticklabels(COND_SHORT, fontsize=8.5)
    axC.set_ylim(-68, 70)
    axC.set_ylabel(r"Thermodynamic Nernst-Donnan $\Delta V_{\mathrm{Donnan}}$ (mV)")
    axC.set_title("Equilibrated All-Atom Donnan Battery Voltage (Zero Steric Artifact)")
    axC.grid(axis="y", alpha=0.22)
    panel_tag(axC, "C")

    # --- Panel D: Bipolar Symmetry & Salt-Amplification Ladder ---
    axD = fig.add_subplot(gs[1, 1])
    y_pos = np.array([2, 1, 0])
    an_vals = [0.05, 28.43, 42.62]
    an_sems = [2.48, 3.75, 4.09]
    cat_vals = [0.14, 30.64, 43.20]
    cat_sems = [0.58, 7.92, 5.17]

    axD.barh(y_pos, [-v for v in an_vals], height=0.45, color=["#94A3B8", "#2563EB", "#1E3A8A"],
             edgecolor="#0F172A", lw=0.9, xerr=an_sems, capsize=4, label="Anionic (-40e) / Neutral Q=0")
    axD.barh(y_pos, cat_vals, height=0.45, color=["#475569", "#EA580C", "#B91C1C"],
             edgecolor="#0F172A", lw=0.9, xerr=cat_sems, capsize=4, label="Cationic (+40e) / Bare POPC")
    axD.axvline(0.0, color="#0F172A", lw=1.2)

    # Annotate total bipolar swings and symmetry ratios
    axD.annotate("", xy=(30.64, 1.32), xytext=(-28.43, 1.32),
                 arrowprops=dict(arrowstyle="<->", color="#0F172A", lw=1.4))
    axD.text(1.1, 1.37, "59.1 mV Bipolar Swing (Symmetry = 0.93, p = 0.047*)",
             ha="center", va="bottom", fontsize=8.5, fontweight="bold", color="#0F172A")

    axD.annotate("", xy=(43.20, 0.32), xytext=(-42.62, 0.32),
                 arrowprops=dict(arrowstyle="<->", color="#0F172A", lw=1.4))
    axD.text(0.3, 0.37, "85.8 mV Bipolar Swing (Symmetry = 0.99, p = 0.007**)",
             ha="center", va="bottom", fontsize=8.5, fontweight="bold", color="#0F172A")

    axD.text(0.0, 2.30, "Controls: Neutral (-0.05 mV) vs Bare (+0.14 mV) | p = 0.95 (n.s.)",
             ha="center", va="bottom", fontsize=8.3, color="#475569", fontweight="bold")

    axD.set_yticks(y_pos)
    axD.set_yticklabels(["Controls\n(Q=0 vs Bare)", "Physiological Salt\n(150 mM KCl)", "Low-Salt Amplified\n(60 mM KCl)"], fontsize=9.2, fontweight="bold")
    axD.set_xlim(-60, 62)
    axD.set_ylim(-0.55, 2.65)
    axD.set_xlabel(r"Intracellular Surface Potential Shift $\Delta V_{\mathrm{Donnan}}^{\mathrm{sym}}$ (mV)")
    axD.set_title("Exact Mirror Polarity Inversion & Low-Salt Amplification")
    axD.grid(axis="x", alpha=0.22)
    axD.legend(loc="lower right", fontsize=8.0, frameon=True, framealpha=0.92)
    panel_tag(axD, "D")

    fig.suptitle("Figure 1. All-Atom Explicit-Water PME POPC Condensate Batteries Drive Symmetric K+/Cl- Donnan Polarization",
                 fontsize=13.5, fontweight="bold", y=0.975, color="#0F172A")
    save_fig(fig, "Fig1_P16B_AllAtom_Donnan_Battery_Polarization")


# =============================================================================
# FIGURE 2: PME Poisson Electrostatics Decomposition & Dielectric Cancellation
# =============================================================================
def make_fig2() -> None:
    fig = plt.figure(figsize=(16.5, 11.2))
    gs = gridspec.GridSpec(2, 2, figure=fig, hspace=0.35, wspace=0.26)

    # --- Panel A: Periodic-FFT phi_total(z) across POPC bilayer ---
    axA = fig.add_subplot(gs[0, 0])
    axA.axvspan(-2.1, 2.1, color="#FEF3C7", alpha=0.45, zorder=0)
    axA.axvspan(2.2, 4.4, color="#E0E7FF", alpha=0.35, zorder=0)
    for c in COND_ORDER:
        z, m, s = get_cond_profile(c, "phi_tot_fft_mV")
        ls = "--" if "150 mM" in c and ("Anionic" in c or "Cationic" in c) else ("-." if "Neutral" in c else "-")
        lw = 2.2 if ("60 mM" in c or "Bare" in c) else 1.5
        axA.plot(z, m, color=COND_COLORS[c], lw=lw, ls=ls, label=c)
        if "60 mM" in c or "Bare" in c:
            axA.fill_between(z, m - s, m + s, color=COND_COLORS[c], alpha=0.12)
    axA.axhline(0.0, color="#64748B", lw=0.8, ls=":")
    axA.text(0.0, 1595, "POPC Hydrocarbon Core\nDipole Barrier (~1,280 mV)", ha="center", va="top", fontsize=8.3, fontweight="bold", color="#92400E")
    axA.set_xlim(-5.2, 5.2)
    axA.set_ylim(-180, 1650)
    axA.set_xlabel("z coordinate relative to POPC midplane (nm)")
    axA.set_ylabel(r"Periodic-FFT Poisson Potential $\phi_{\mathrm{total}}(z)$ (mV)")
    axA.set_title("Full All-Atom Electrostatic Potential Profile Across POPC Bilayer")
    axA.legend(loc="upper left", fontsize=7.6, frameon=True, framealpha=0.92)
    axA.grid(alpha=0.22)
    panel_tag(axA, "A")

    # --- Panel B: Electroneutral Subsystem FFT Decomposition (Solute+Ions vs Water vs Lipid) ---
    axB = fig.add_subplot(gs[0, 1])
    x = np.arange(len(COND_ORDER))
    w = 0.25
    sol_m = [df_b_cond.loc[df_b_cond["condition"] == c, "phi_solute_ions_FFT_intra_mV_mean"].iloc[0] / 1000.0 for c in COND_ORDER]
    sol_s = [df_b_cond.loc[df_b_cond["condition"] == c, "phi_solute_ions_FFT_intra_mV_repSEM"].iloc[0] / 1000.0 for c in COND_ORDER]
    wat_m = [df_b_cond.loc[df_b_cond["condition"] == c, "phi_water_FFT_intra_mV_mean"].iloc[0] / 1000.0 for c in COND_ORDER]
    wat_s = [df_b_cond.loc[df_b_cond["condition"] == c, "phi_water_FFT_intra_mV_repSEM"].iloc[0] / 1000.0 for c in COND_ORDER]
    lip_m = [df_b_cond.loc[df_b_cond["condition"] == c, "phi_lipid_FFT_intra_mV_mean"].iloc[0] / 1000.0 for c in COND_ORDER]
    lip_s = [df_b_cond.loc[df_b_cond["condition"] == c, "phi_lipid_FFT_intra_mV_repSEM"].iloc[0] / 1000.0 for c in COND_ORDER]

    axB.axhline(0.0, color="#0F172A", lw=1.0)
    axB.bar(x - w, sol_m, width=w, color="#7C3AED", edgecolor="#0F172A", lw=0.7, yerr=sol_s, capsize=3, label=r"$\phi_{\mathrm{peptide+ions}}$ (electroneutral solute)")
    axB.bar(x, wat_m, width=w, color="#0EA5E9", edgecolor="#0F172A", lw=0.7, yerr=wat_s, capsize=3, label=r"$\phi_{\mathrm{water}}$ (TIP3P-FB dipole screening)")
    axB.bar(x + w, lip_m, width=w, color="#D97706", edgecolor="#0F172A", lw=0.7, yerr=lip_s, capsize=3, label=r"$\phi_{\mathrm{lipid}}$ (POPC headgroup dipole)")

    axB.text(0.02, 0.97, "Dielectric Cancellation Cascade:\n• Bare peptide (~±36 V) -> ~94% counterion-screened\n• Residual solute+ions (±1.5 to ±2.7 V) -> ~95% water-screened\n• Water response (60 mM): +2.20 V vs -2.51 V (p = 6.1e-13)",
             transform=axB.transAxes, fontsize=7.8, va="top", ha="left",
             bbox=dict(boxstyle="round,pad=0.3", fc="#F8FAFC", ec="#CBD5E1", lw=0.8))

    axB.set_xticks(x)
    axB.set_xticklabels(COND_SHORT, fontsize=8.3)
    axB.set_ylim(-3.4, 3.6)
    axB.set_ylabel("Component Electrostatic Potential (V)")
    axB.set_title("Exact Electroneutral Subsystem Poisson Decomposition (Intra Layer)")
    axB.legend(loc="lower left", fontsize=7.8, frameon=True, framealpha=0.92)
    axB.grid(axis="y", alpha=0.22)
    panel_tag(axB, "B")

    # --- Panel C: Direct PME Raw dVm & Bilayer Core Dipole Shift ---
    axC = fig.add_subplot(gs[1, 0])
    axC2 = axC.twinx()
    dv_dir_m = [df_b_cond.loc[df_b_cond["condition"] == c, "dV_PME_direct_mV_mean"].iloc[0] for c in COND_ORDER]
    dv_dir_s = [df_b_cond.loc[df_b_cond["condition"] == c, "dV_PME_direct_mV_repSEM"].iloc[0] for c in COND_ORDER]
    core_m = [df_b_cond.loc[df_b_cond["condition"] == c, "phi_core_direct_mV_mean"].iloc[0] for c in COND_ORDER]
    core_s = [df_b_cond.loc[df_b_cond["condition"] == c, "phi_core_direct_mV_repSEM"].iloc[0] for c in COND_ORDER]

    axC.axhline(0.0, color="#64748B", lw=0.9, ls="--")
    bars = axC.bar(x - 0.16, dv_dir_m, width=0.38, color=[COND_COLORS[c] for c in COND_ORDER], alpha=0.82,
                   edgecolor="#0F172A", lw=0.8, yerr=dv_dir_s, capsize=3.5, label=r"Raw PME $\Delta V_m$ (left axis)")
    axC2.errorbar(x + 0.18, core_m, yerr=core_s, fmt="D-", color="#0F172A", markerfacecolor="#F59E0B",
                  markersize=7, lw=1.7, capsize=3.5, label=r"Bilayer Core $\phi_{\mathrm{core}}$ (right axis)")

    axC2.annotate("-92 mV core dip\n(1189 mV)", xy=(3.18, 1189.4), xytext=(1.25, 1142),
                  fontsize=8.0, fontweight="bold", color="#1E3A8A",
                  arrowprops=dict(arrowstyle="->", color="#1E3A8A", lw=1.1))
    axC2.annotate("+61 mV core lift\n(1342 mV)", xy=(5.18, 1342.3), xytext=(3.85, 1372),
                  fontsize=8.0, fontweight="bold", color="#B91C1C",
                  arrowprops=dict(arrowstyle="->", color="#B91C1C", lw=1.1))

    axC.set_xticks(x)
    axC.set_xticklabels(COND_SHORT, fontsize=8.3)
    axC.set_ylim(-265, 255)
    axC2.set_ylim(1110, 1410)
    axC.set_ylabel(r"Raw Direct PME $\Delta V_m$ (mV)", color="#0F172A")
    axC2.set_ylabel(r"POPC Bilayer Core Potential $\phi_{\mathrm{core}}$ (mV)", color="#B45309")
    axC2.spines["right"].set_visible(True)
    axC2.spines["right"].set_color("#B45309")
    axC.set_title("Raw Direct PME Swing (60 mM: -176 to +165 mV) & Core Dipole Shift")
    axC.grid(axis="y", alpha=0.22)
    h1, l1 = axC.get_legend_handles_labels()
    h2, l2 = axC2.get_legend_handles_labels()
    axC.legend(h1 + h2, l1 + l2, loc="upper left", fontsize=7.9, frameon=True, framealpha=0.92)
    panel_tag(axC, "C")

    # --- Panel D: Method Precision (Block-Bootstrap SEM) & Slab Sensitivity ---
    axD = fig.add_subplot(gs[1, 1])
    sem_dir = [df_b[df_b["condition"] == c]["dV_PME_direct_blkSEM"].mean() for c in COND_ORDER]
    sem_fft = [df_b[df_b["condition"] == c]["dV_PME_FFT_blkSEM"].mean() for c in COND_ORDER]
    sem_nd = [df_b[df_b["condition"] == c]["dV_Donnan_sym_blkSEM"].mean() for c in COND_ORDER]

    w3 = 0.26
    axD.bar(x - w3, sem_dir, width=w3, color="#94A3B8", edgecolor="#0F172A", lw=0.7, label="Direct Double-Poisson (raw PME)")
    axD.bar(x, sem_fft, width=w3, color="#38BDF8", edgecolor="#0F172A", lw=0.7, label="Periodic-FFT Poisson")
    axD.bar(x + w3, sem_nd, width=w3, color="#059669", edgecolor="#0F172A", lw=0.7, label=r"Thermodynamic Nernst-Donnan $\Delta V_{\mathrm{sym}}$")

    axD.set_yscale("log")
    axD.set_ylim(0.2, 2600)
    axD.set_xticks(x)
    axD.set_xticklabels(COND_SHORT, fontsize=8.3)
    axD.set_ylabel("Within-Run 2-ns Block SEM (mV, log scale)")
    axD.set_title("50x–150x Precision Gain of Nernst-Donnan Over Raw Poisson")
    axD.grid(axis="y", which="both", alpha=0.22)
    axD.legend(loc="upper right", fontsize=7.6, frameon=True, framealpha=0.95)

    # Inset text summarizing slab-boundary invariance
    max_slab_drift = float(np.max(np.abs(df_b["dV_Donnan_slab25_42_mV"] - df_b["dV_Donnan_sym_mV"])))
    axD.text(0.02, 0.96, f"Slab Sensitivity ([2.2,4.4] vs [2.5,4.2] nm):\nMax drift (12 jobs) = {max_slab_drift:.2f} mV\nMean SEM: Dir=146 | FFT=37 | ND=1.7 mV",
             transform=axD.transAxes, fontsize=7.4, va="top", ha="left",
             bbox=dict(boxstyle="round,pad=0.28", fc="#ECFDF5", ec="#10B981", lw=0.8))
    panel_tag(axD, "D")

    fig.suptitle("Figure 2. All-Atom PME Poisson Electrostatics Decomposition, Dielectric Screening & Variance Analysis",
                 fontsize=13.5, fontweight="bold", y=0.975, color="#0F172A")
    save_fig(fig, "Fig2_P16B_Poisson_Electrostatics_Decomposition")


# =============================================================================
# FIGURE 3: Donnan Equilibrium Kinetics, Equation of State & Ideal Product
# =============================================================================
def make_fig3() -> None:
    fig = plt.figure(figsize=(16.0, 10.8))
    gs = gridspec.GridSpec(2, 2, figure=fig, hspace=0.35, wspace=0.26)

    # --- Panel A: 20-ns Equilibration Time Course of [K+]_intra & [Cl-]_intra ---
    axA = fig.add_subplot(gs[0, 0])
    axA.axvspan(10.0, 20.0, color="#F1F5F9", alpha=0.85, zorder=0)
    axA.axvline(10.0, color="#475569", ls="--", lw=1.2)
    t = np.array(next(iter(bundle["p16b_profiles"].values()))["time_ns"])

    def avg_ts(cond_lbl: str, key: str) -> tuple[np.ndarray, np.ndarray]:
        arr = np.array([v[key] for v in bundle["p16b_profiles"].values() if v["condition"] == cond_lbl])
        # Smooth with 5-frame (0.5 ns) rolling mean for clean visual while preserving true trend
        kern = np.ones(5) / 5.0
        sm = np.array([np.convolve(row, kern, mode="same") for row in arr])
        return np.mean(sm, axis=0), np.std(sm, axis=0, ddof=1) / math.sqrt(len(sm))

    for cond_lbl, key, lbl, col, ls in [
        ("Anionic -40e (150 mM)", "K_intra_t_M", r"Anionic 150 mM: [K$^+$]", "#2563EB", "-"),
        ("Anionic -40e (60 mM)", "K_intra_t_M", r"Anionic 60 mM: [K$^+$]", "#1E3A8A", "-"),
        ("Cationic +40e (150 mM)", "Cl_intra_t_M", r"Cationic 150 mM: [Cl$^-$]", "#EA580C", "-"),
        ("Cationic +40e (60 mM)", "Cl_intra_t_M", r"Cationic 60 mM: [Cl$^-$]", "#B91C1C", "-"),
        ("Bare POPC (150 mM)", "K_intra_t_M", r"Bare POPC: [K$^+$]", "#475569", ":"),
        ("Anionic -40e (60 mM)", "Cl_intra_t_M", r"Anionic 60 mM: [Cl$^-$] (excluded)", "#60A5FA", "--"),
        ("Cationic +40e (60 mM)", "K_intra_t_M", r"Cationic 60 mM: [K$^+$] (excluded)", "#FB923C", "--"),
    ]:
        m, s = avg_ts(cond_lbl, key)
        axA.plot(t[2:-2], m[2:-2], color=col, lw=2.0 if ls == "-" else 1.5, ls=ls, label=lbl)
        if ls == "-":
            axA.fill_between(t[2:-2], m[2:-2] - s[2:-2], m[2:-2] + s[2:-2], color=col, alpha=0.12)

    axA.text(15.0, 0.74, "Equilibrated Production\nWindow (10–20 ns)", ha="center", va="top", fontsize=8.5, fontweight="bold", color="#334155")
    axA.set_xlim(0.3, 19.8)
    axA.set_ylim(-0.02, 0.78)
    axA.set_xlabel("Simulation Time (ns)")
    axA.set_ylabel("Intracellular Leaflet Ion Concentration (M)")
    axA.set_title("Rapid (<2 ns) Donnan Battery Charging & 20-ns Stability")
    axA.legend(loc="center left", bbox_to_anchor=(0.01, 0.45), fontsize=7.4, frameon=True, framealpha=0.92)
    axA.grid(alpha=0.22)
    panel_tag(axA, "A")

    # --- Panel B: Exact Analytical Donnan Equation-of-State Fit (12 Jobs) ---
    axB = fig.add_subplot(gs[0, 1])
    x_th = df_b["dV_Donnan_theory_ext_mV"].to_numpy()
    y_md = df_b["dV_Donnan_sym_mV"].to_numpy()
    y_err = df_b["dV_Donnan_sym_blkSEM"].to_numpy()
    reg = bundle["donnan_theory_regression"]

    xx = np.linspace(-58, 58, 200)
    axB.plot(xx, xx, color="#94A3B8", ls="--", lw=1.4, label="Ideal Donnan (y = x)")
    axB.plot(xx, reg["slope"] * xx + reg["intercept_mV"], color="#0F172A", lw=2.1,
             label=f"Linear Fit: slope = {reg['slope']:.3f} ± {reg['stderr_slope']:.3f}\n$R^2$ = {reg['r_squared']:.4f}, p = {reg['p_value']:.1e}")

    for c in COND_ORDER:
        sub = df_b[df_b["condition"] == c]
        axB.errorbar(sub["dV_Donnan_theory_ext_mV"], sub["dV_Donnan_sym_mV"], yerr=sub["dV_Donnan_sym_blkSEM"],
                     fmt="o", color=COND_COLORS[c], markeredgecolor="#0F172A", markersize=8.5, capsize=3.5, lw=1.2, label=c, zorder=5)

    axB.axhline(0, color="#CBD5E1", lw=0.8)
    axB.axvline(0, color="#CBD5E1", lw=0.8)
    axB.set_xlim(-58, 58)
    axB.set_ylim(-58, 58)
    axB.set_xlabel(r"Analytical Donnan Theory: $(RT/F)\,\mathrm{asinh}(\rho_{\mathrm{pep}}/2C_{\mathrm{ext}})$ (mV)")
    axB.set_ylabel(r"All-Atom MD Measured $\Delta V_{\mathrm{Donnan}}^{\mathrm{sym}}$ (mV)")
    axB.set_title("Exact Thermodynamic Donnan Equation-of-State Validation")
    axB.legend(loc="upper left", fontsize=7.4, frameon=True, framealpha=0.92)
    axB.grid(alpha=0.22)
    panel_tag(axB, "B")

    # --- Panel C: Ideal Donnan Product Phase Plane: ln(D_K) vs ln(D_Cl) ---
    axC = fig.add_subplot(gs[1, 0])
    uu = np.linspace(-2.6, 2.6, 100)
    axC.plot(uu, -uu, color="#0F172A", ls="--", lw=1.6, label=r"Ideal Donnan Law: $D_K \cdot D_{Cl} = 1$")
    axC.fill_between(uu, -uu - 0.5, -uu + 0.5, color="#E2E8F0", alpha=0.45, label=r"Steric/activity band ($\gamma_{\mathrm{excl}} \in [0.78, 1.28]$)")
    axC.axhline(0, color="#94A3B8", lw=0.8)
    axC.axvline(0, color="#94A3B8", lw=0.8)

    for c in COND_ORDER:
        sub = df_b[df_b["condition"] == c]
        axC.scatter(np.log(sub["Donnan_K"]), np.log(sub["Donnan_Cl"]), color=COND_COLORS[c],
                    edgecolor="#0F172A", s=95, lw=1.1, label=c, zorder=5)

    axC.text(0.82, -1.98, "Anionic Battery\n($K^+$ enriched, $Cl^-$ expelled)", ha="center", va="center", fontsize=8.3, fontweight="bold", color="#1E3A8A")
    axC.text(-1.55, 2.02, "Cationic Battery\n($Cl^-$ enriched, $K^+$ expelled)", ha="center", va="center", fontsize=8.3, fontweight="bold", color="#B91C1C")
    axC.set_xlim(-2.6, 2.3)
    axC.set_ylim(-2.4, 2.45)
    axC.set_xlabel(r"$\ln([K^+]_{\mathrm{intra}} / [K^+]_{\mathrm{ext}}) = \ln(D_K)$")
    axC.set_ylabel(r"$\ln([Cl^-]_{\mathrm{intra}} / [Cl^-]_{\mathrm{ext}}) = \ln(D_{Cl})$")
    axC.set_title("Symmetric Donnan Anti-Correlation Across All 12 All-Atom Jobs")
    axC.legend(loc="upper right", fontsize=7.3, frameon=True, framealpha=0.92)
    axC.grid(alpha=0.22)
    panel_tag(axC, "C")

    # --- Panel D: Local Counterion Neutralization Efficiency & Charge Balance ---
    axD = fig.add_subplot(gs[1, 1])
    charged_conds = COND_ORDER[2:]
    charged_short = COND_SHORT[2:]
    xc = np.arange(len(charged_conds))
    pep_abs = [abs(df_b_cond.loc[df_b_cond["condition"] == c, "rho_pep_intra_M_mean"].iloc[0]) for c in charged_conds]
    ion_abs = [abs(df_b_cond.loc[df_b_cond["condition"] == c, "rho_ion_intra_M_mean"].iloc[0]) for c in charged_conds]
    neut_pct = [100.0 * df_b_cond.loc[df_b_cond["condition"] == c, "counterion_neut_frac_mean"].iloc[0] for c in charged_conds]

    w = 0.34
    axD.bar(xc - w / 2, pep_abs, width=w, color="#6366F1", edgecolor="#0F172A", lw=0.8, label=r"Fixed Peptide Charge $|\rho_{\mathrm{pep}}|$ (M)")
    axD.bar(xc + w / 2, ion_abs, width=w, color="#10B981", edgecolor="#0F172A", lw=0.8, label=r"Mobile Counterion Charge $|\rho_{\mathrm{ions}}|$ (M)")
    for i, pct in enumerate(neut_pct):
        axD.text(xc[i], max(pep_abs[i], ion_abs[i]) + 0.03, f"{pct:.1f}%\nscreened", ha="center", va="bottom",
                 fontsize=8.6, fontweight="bold", color="#065F46")

    axD.set_xticks(xc)
    axD.set_xticklabels(charged_short, fontsize=8.8)
    axD.set_ylim(0, 0.85)
    axD.set_ylabel("Intracellular Charge Density Magnitude (M)")
    axD.set_title("Local Counterion Neutralization Efficiency Inside Condensate Layer")
    axD.legend(loc="lower right", fontsize=8.3, frameon=True, framealpha=0.92)
    axD.grid(axis="y", alpha=0.22)
    panel_tag(axD, "D")

    fig.suptitle("Figure 3. All-Atom Donnan Charging Kinetics, Equation-of-State Validation & Counterion Condensation",
                 fontsize=13.5, fontweight="bold", y=0.975, color="#0F172A")
    save_fig(fig, "Fig3_P16B_Donnan_Equilibrium_Theory_and_Kinetics")


# =============================================================================
# FIGURE 4: Suite P16A PKA & CaMKII Phosphorylation Charge-Flip Wetting Switches
# =============================================================================
def make_fig4() -> None:
    fig = plt.figure(figsize=(16.5, 11.2))
    gs = gridspec.GridSpec(2, 2, figure=fig, hspace=0.36, wspace=0.25)

    # --- Panel A: Sequence Electrostatic Diblock & Phospho-Switch Map ---
    axA = fig.add_subplot(gs[0, 0])
    def smooth_q(nm: str, win: int = 21) -> tuple[np.ndarray, np.ndarray]:
        q = np.array(bundle["p16a_seq_info"][nm]["per_res_q"], dtype=float)
        x_norm = np.linspace(0, 1, len(q))
        kern = np.ones(win) / win
        return x_norm, np.convolve(q, kern, mode="same")

    for nm, col, ls, lbl in [
        ("AKAP5_Anionic", "#475569", "-", "AKAP5 (PM-anchored: N=+12.1e, C=-11.7e)"),
        ("CaV12_WT", "#3B82F6", "--", "CaV1.2 WT (N=+0.5e, total=-3.5e)"),
        ("CaV12_6pS", "#1E3A8A", "-", "CaV1.2 6pS PKA (N=-11.3e, total=-15.2e)"),
        ("Stargazin_WT", "#EA580C", "--", "Stargazin WT (N=+9.2e, total=+10.0e)"),
        ("Stargazin_9pS", "#059669", "-", "Stargazin 9pS CaMKII (N=-8.4e, total=-7.6e)"),
    ]:
        xn, qs = smooth_q(nm, win=23)
        axA.plot(xn * 100, qs, color=col, ls=ls, lw=2.1 if ls == "-" else 1.7, label=lbl)

    axA.axhline(0.0, color="#0F172A", lw=0.9)
    axA.axvspan(0, 45, color="#FEF3C7", alpha=0.35, zorder=0)
    axA.text(22.5, 0.43, "PM-Proximal N-Terminal Zone", ha="center", va="top", fontsize=8.3, fontweight="bold", color="#92400E")
    axA.set_xlim(0, 100)
    axA.set_ylim(-0.46, 0.46)
    axA.set_xlabel("Normalized Sequence Position (N-terminus 0% -> C-terminus 100%)")
    axA.set_ylabel("Local Mean Charge per Residue (e, 23-aa window)")
    axA.set_title("Electrostatic Diblock & Phospho-Switch Architecture (pH 7.4)")
    axA.legend(loc="lower right", fontsize=7.4, frameon=True, framealpha=0.94)
    axA.grid(alpha=0.22)
    panel_tag(axA, "A", x=-0.12, y=1.09)

    # --- Panel B: PKA Battery Polarity Flip (AKAP5 + CaV1.2_WT vs CaV1.2_6pS) ---
    axB = fig.add_subplot(gs[0, 1])
    pka_jobs = [
        ("P16A_05_AKAP5_CaV12_AnionicBattery_150mM_slab", "Basal WT (150 mM): +1.95 mV", "#EA580C", "--"),
        ("P16A_06_AKAP5_CaV12_AnionicBattery_60mM_slab", "Basal WT (60 mM): +2.86 mV", "#B91C1C", "-"),
        ("P16A_07_AKAP5_CaV12_6pS_PKABurst_150mM_slab", "PKA 6pS (150 mM): -2.57 mV", "#2563EB", "--"),
        ("P16A_08_AKAP5_CaV12_6pS_PKABurst_60mM_slab", "PKA 6pS (60 mM): -8.05 mV", "#1E3A8A", "-"),
    ]
    axB.axvspan(3.0, 12.0, color="#E0E7FF", alpha=0.45, zorder=0, label="Donnan sensing zone (3–12 nm)")
    axB.axhline(0.0, color="#0F172A", lw=1.0)
    for jid, lbl, col, ls in pka_jobs:
        pr = bundle["p16a_profiles"][jid]
        z = np.array(pr["z_nm"])
        q = np.array(pr["charge_M"]) * 1000.0  # mM
        qs = np.array(pr["charge_M_sem"]) * 1000.0
        axB.plot(z, q, color=col, ls=ls, lw=2.2, label=lbl)
        axB.fill_between(z, q - qs, q + qs, color=col, alpha=0.14)

    axB.set_xlim(0, 28)
    axB.set_ylim(-92, 92)
    axB.set_xlabel("Distance z from Anionic Plasma Membrane (nm)")
    axB.set_ylabel(r"Net Fixed Charge Density $\rho_q(z)$ (mM)")
    axB.set_title("PKA Phosphorylation of CaV1.2 Flips Membrane Battery Polarity")
    axB.legend(loc="upper right", fontsize=7.6, frameon=True, framealpha=0.92)
    axB.grid(alpha=0.22)

    # Inset bar chart of Donnan Vd flip
    axBi = axB.inset_axes([0.56, 0.13, 0.41, 0.34])
    vals_b = [1.95, -2.57, 2.86, -8.05]
    sems_b = [df_a.loc[df_a["job_id"] == j[0], "donnan_Vm_blkSEM"].iloc[0] for j in pka_jobs]
    cols_b = ["#EA580C", "#2563EB", "#B91C1C", "#1E3A8A"]
    xb = np.array([0, 1, 2.4, 3.4])
    axBi.axhline(0, color="#0F172A", lw=0.8)
    axBi.bar(xb, [vals_b[0], vals_b[2], vals_b[1], vals_b[3]] if False else vals_b, width=0.72, color=cols_b, edgecolor="#0F172A", lw=0.6, yerr=sems_b, capsize=2.5)
    axBi.set_xticks([0.5, 2.9])
    axBi.set_xticklabels(["150 mM\n(-4.5 mV***)", "60 mM\n(-10.9 mV***)"], fontsize=7.2, fontweight="bold")
    axBi.set_ylabel("Vd (mV)", fontsize=7.5)
    axBi.set_ylim(-10.5, 5.2)
    axBi.tick_params(labelsize=7)
    axBi.set_facecolor("#F8FAFC")
    panel_tag(axB, "B")

    # --- Panel C: Stargazin 9pS CaMKII Charge-Flip Recruitment of SYN1 ---
    axC = fig.add_subplot(gs[1, 0])
    stg_jobs = [
        ("P16A_09_Stargazin_WT_SYN1_CationicPM_150mM_slab", "Stargazin WT (150 mM slab): Kp=0.80", "#EA580C", "-"),
        ("P16A_10_Stargazin_WT_SYN1_CationicPM_150mM_disp", "Stargazin WT (150 mM disp): Kp=0.65", "#F97316", "--"),
        ("P16A_11_Stargazin_9pS_ChargeFlip_SYN1_150mM_slab", "Stargazin 9pS (150 mM): Kp=2.95", "#059669", "-"),
        ("P16A_12_Stargazin_9pS_ChargeFlip_SYN1_60mM_slab", "Stargazin 9pS (60 mM): Kp=12.09", "#064E3B", "-"),
    ]
    axC.axvspan(3.0, 18.0, color="#DCFCE7", alpha=0.45, zorder=0, label="Wetting zone (3–18 nm)")
    for jid, lbl, col, ls in stg_jobs:
        pr = bundle["p16a_profiles"][jid]
        z = np.array(pr["z_nm"])
        c_syn = np.array(pr["species_mg_mL"]["SYN1_Cationic"])
        axC.plot(z, c_syn, color=col, ls=ls, lw=2.3 if ls == "-" else 1.7, label=lbl)

    axC.annotate("15x SYN1 Recruitment\n(f_wet = 0.663 @ 60 mM)", xy=(8.2, 138), xytext=(22, 102),
                 fontsize=8.4, fontweight="bold", color="#064E3B",
                 arrowprops=dict(arrowstyle="->", color="#064E3B", lw=1.3))
    axC.annotate("WT Stargazin (+10e)\nRepels SYN1 (+22e)", xy=(10.0, 21), xytext=(28, 56),
                 fontsize=8.3, fontweight="bold", color="#C2410C",
                 arrowprops=dict(arrowstyle="->", color="#C2410C", lw=1.2))
    axC.set_xlim(0, 68)
    axC.set_ylim(0, 178)
    axC.set_xlabel("Distance z from Plasma Membrane (nm)")
    axC.set_ylabel("SYN1 Condensate Concentration (mg/mL)")
    axC.set_title("CaMKII 9x pS Flips Stargazin from Repulsive to 4–15x SYN1 Recruiter")
    axC.legend(loc="upper right", fontsize=7.6, frameon=True, framealpha=0.92)
    axC.grid(alpha=0.22)
    panel_tag(axC, "C")

    # --- Panel D: Stargazin Switch Dual-Axis (Kp & Vd Charge Inversion) ---
    axD = fig.add_subplot(gs[1, 1])
    axD2 = axD.twinx()
    stg_ids = [j[0] for j in stg_jobs]
    stg_lbls = ["WT\n150 mM\n(slab)", "WT\n150 mM\n(disp)", "9pS\n150 mM\n(slab)", "9pS\n60 mM\n(slab)"]
    xs = np.arange(4)
    kps = [df_a.loc[df_a["job_id"] == j, "Kp_focal"].iloc[0] for j in stg_ids]
    kp_s = [df_a.loc[df_a["job_id"] == j, "Kp_blkSEM"].iloc[0] for j in stg_ids]
    vds = [df_a.loc[df_a["job_id"] == j, "donnan_Vm_est_mV"].iloc[0] for j in stg_ids]
    vd_s = [df_a.loc[df_a["job_id"] == j, "donnan_Vm_blkSEM"].iloc[0] for j in stg_ids]
    fws = [df_a.loc[df_a["job_id"] == j, "f_wet20nm_focal"].iloc[0] for j in stg_ids]

    axD.bar(xs - 0.16, kps, width=0.36, color=["#F97316", "#FB923C", "#10B981", "#047857"],
            edgecolor="#0F172A", lw=0.8, yerr=kp_s, capsize=3.5, label=r"SYN1 Partition Coefficient $K_p$ (left)")
    for i, (kp, fw) in enumerate(zip(kps, fws)):
        axD.text(xs[i] - 0.16, kp + kp_s[i] + 0.35, f"Kp={kp:.2f}\nf={fw:.2f}", ha="center", va="bottom", fontsize=7.6, fontweight="bold", color="#0F172A")

    axD2.axhline(0.0, color="#64748B", ls=":", lw=1.0)
    axD2.errorbar(xs + 0.18, vds, yerr=vd_s, fmt="s-", color="#7C3AED", markerfacecolor="#A78BFA",
                  markersize=7.5, lw=2.0, capsize=3.5, label=r"Interfacial Donnan $V_d$ (right)")
    axD2.annotate("Charge-Flip Switch\n(-10.1 mV, p=5e-12)", xy=(2.18, -1.49), xytext=(0.85, 3.0),
                  fontsize=7.8, fontweight="bold", color="#6D28D9", ha="center",
                  arrowprops=dict(arrowstyle="->", color="#6D28D9", lw=1.2))
    axD2.annotate("Polyelectrolyte\nOvercharging\nby +22e SYN1", xy=(3.18, 3.66), xytext=(1.95, 6.2),
                  fontsize=7.6, fontweight="bold", color="#6D28D9",
                  arrowprops=dict(arrowstyle="->", color="#6D28D9", lw=1.1))

    axD.set_xticks(xs)
    axD.set_xticklabels(stg_lbls, fontsize=8.6)
    axD.set_ylim(0, 22.8)
    axD2.set_ylim(-6.0, 11.8)
    axD.set_ylabel(r"SYN1 Wetting Partition Coefficient $K_p$", color="#065F46")
    axD2.set_ylabel(r"Interfacial Donnan Potential $V_d$ (mV)", color="#6D28D9")
    axD2.spines["right"].set_visible(True)
    axD2.spines["right"].set_color("#6D28D9")
    axD.set_title("CaMKII 9pS Wetting Switch & Low-Salt Charge Inversion")
    axD.grid(axis="y", alpha=0.22)
    h1, l1 = axD.get_legend_handles_labels()
    h2, l2 = axD2.get_legend_handles_labels()
    axD.legend(h1 + h2, l1 + l2, loc="upper left", fontsize=7.7, frameon=True, framealpha=0.92)
    panel_tag(axD, "D")

    fig.suptitle("Figure 4. Kinase-Gated Bioelectric Switches in Suite P16A: PKA (AKAP5/CaV1.2) & CaMKII (Stargazin/SYN1)",
                 fontsize=13.5, fontweight="bold", y=0.975, color="#0F172A")
    save_fig(fig, "Fig4_P16A_PKA_CaMKII_ChargeFlip_Wetting_Switches")


# =============================================================================
# FIGURE 5: Suite P16A Exact Debye-Length Titration, Convergence & Phase Map
# =============================================================================
def make_fig5() -> None:
    fig = plt.figure(figsize=(16.0, 10.8))
    gs = gridspec.GridSpec(2, 2, figure=fig, hspace=0.35, wspace=0.26)

    # --- Panel A: Bipolar AKAP5 + SYN1 Exact Debye-Length Salt Titration ---
    axA = fig.add_subplot(gs[0, 0])
    axA2 = axA.twinx()
    tit_ids = [
        "P16A_16_Bipolar_AKAP5_vs_SYN1_300mM_slab",
        "P16A_13_Bipolar_AKAP5_vs_SYN1_150mM_slab",
        "P16A_14_Bipolar_AKAP5_vs_SYN1_150mM_disp",
        "P16A_15_Bipolar_AKAP5_vs_SYN1_60mM_slab",
    ]
    sub_t = df_a[df_a["job_id"].isin(tit_ids)].sort_values("debye_length_nm")
    lds = sub_t["debye_length_nm"].to_numpy()
    kps = sub_t["Kp_focal"].to_numpy()
    kp_s = sub_t["Kp_blkSEM"].to_numpy()
    vds = sub_t["donnan_Vm_est_mV"].to_numpy()
    vd_s = sub_t["donnan_Vm_blkSEM"].to_numpy()
    fws = sub_t["f_wet20nm_focal"].to_numpy()

    # Aggregate 150mM slab/disp for smooth trendline while plotting all 4 points
    axA.errorbar(lds, kps, yerr=kp_s, fmt="o-", color="#2563EB", markersize=8, lw=2.0, capsize=4, label=r"SYN1 $K_p$ (left axis)")
    axA2.errorbar(lds, vds, yerr=vd_s, fmt="s--", color="#DC2626", markersize=7.5, lw=2.0, capsize=4, label=r"Donnan $V_d$ (right axis)")

    for ld_v, kp_v, vd_v, fw_v, ion_v, geom in zip(lds, kps, vds, fws, sub_t["ionic_M"], sub_t["init_geometry"]):
        if geom == "dispersed":
            continue
        axA.text(ld_v, kp_v + 0.20, f"{int(ion_v*1000)} mM\nKp={kp_v:.2f} | f={fw_v:.2f}", ha="center", va="bottom", fontsize=7.8, fontweight="bold", color="#1E3A8A")
        axA2.text(ld_v + (0.01 if ion_v > 0.1 else -0.02), vd_v - 0.65, f"+{vd_v:.2f} mV", ha="center", va="top", fontsize=7.9, fontweight="bold", color="#B91C1C")

    axA.set_xlim(0.42, 1.38)
    axA.set_ylim(0, 3.15)
    axA2.set_ylim(0, 11.2)
    axA.set_xlabel(r"Exact CALVADOS-2 Debye Screening Length $\lambda_D$ (nm)")
    axA.set_ylabel(r"SYN1 Wetting Partition Coefficient $K_p$", color="#1E3A8A")
    axA2.set_ylabel(r"Interfacial Donnan Potential $V_d$ (mV)", color="#B91C1C")
    axA2.spines["right"].set_visible(True)
    axA2.spines["right"].set_color("#B91C1C")
    axA.set_title("Monotonic Debye-Length Salt Titration (300 -> 150 -> 60 mM)")
    axA.grid(alpha=0.22)
    h1, l1 = axA.get_legend_handles_labels()
    h2, l2 = axA2.get_legend_handles_labels()
    axA.legend(h1 + h2, l1 + l2, loc="upper left", fontsize=8.0, frameon=True, framealpha=0.92)
    panel_tag(axA, "A")

    # --- Panel B: Standalone SYN1 Controls (Anionic PM vs Neutral PM, 150 vs 60 mM) ---
    axB = fig.add_subplot(gs[0, 1])
    syn_jobs = [
        ("P16A_01_SYN1_Cationic_on_AnionicPM_150mM_slab", "Anionic PM\n150 mM (slab)", "#2563EB"),
        ("P16A_02_SYN1_Cationic_on_AnionicPM_150mM_disp", "Anionic PM\n150 mM (disp)", "#60A5FA"),
        ("P16A_04_SYN1_Cationic_on_NeutralPM_150mM_slab", "Neutral PM\n150 mM (slab)", "#64748B"),
        ("P16A_03_SYN1_Cationic_on_AnionicPM_60mM_slab", "Anionic PM\n60 mM (slab)", "#1E3A8A"),
    ]
    xb = np.arange(4)
    vds_s = [df_a.loc[df_a["job_id"] == j[0], "donnan_Vm_est_mV"].iloc[0] for j in syn_jobs]
    vd_se = [df_a.loc[df_a["job_id"] == j[0], "donnan_Vm_blkSEM"].iloc[0] for j in syn_jobs]
    kps_s = [df_a.loc[df_a["job_id"] == j[0], "Kp_focal"].iloc[0] for j in syn_jobs]
    fws_s = [df_a.loc[df_a["job_id"] == j[0], "f_wet20nm_focal"].iloc[0] for j in syn_jobs]

    axB.bar(xb, vds_s, width=0.52, color=[j[2] for j in syn_jobs], edgecolor="#0F172A", lw=0.8, yerr=vd_se, capsize=4)
    for i, (vd, se, kp, fw) in enumerate(zip(vds_s, vd_se, kps_s, fws_s)):
        axB.text(xb[i], vd + se + 0.25, f"+{vd:.2f} mV\nKp={kp:.2f} | f={fw:.2f}", ha="center", va="bottom", fontsize=7.9, fontweight="bold", color="#0F172A")

    axB.set_xticks(xb)
    axB.set_xticklabels([j[1] for j in syn_jobs], fontsize=8.5)
    axB.set_ylim(0, 10.6)
    axB.set_ylabel(r"Interfacial Donnan Potential $V_d$ (mV)")
    axB.set_title("Standalone SYN1 (+22.3e): PM Charge & Low-Salt Amplification")
    axB.grid(axis="y", alpha=0.22)
    panel_tag(axB, "B")

    # --- Panel C: Path-Independent Thermodynamic Convergence (Slab vs Dispersed) ---
    axC = fig.add_subplot(gs[1, 0])
    pairs = [
        ("SYN1 / Anionic PM", "P16A_01_SYN1_Cationic_on_AnionicPM_150mM_slab", "P16A_02_SYN1_Cationic_on_AnionicPM_150mM_disp", "#2563EB"),
        ("Stargazin_WT + SYN1", "P16A_09_Stargazin_WT_SYN1_CationicPM_150mM_slab", "P16A_10_Stargazin_WT_SYN1_CationicPM_150mM_disp", "#EA580C"),
        ("Bipolar AKAP5 + SYN1", "P16A_13_Bipolar_AKAP5_vs_SYN1_150mM_slab", "P16A_14_Bipolar_AKAP5_vs_SYN1_150mM_disp", "#059669"),
    ]
    axC.axvspan(15.0, 30.0, color="#F1F5F9", alpha=0.85, zorder=0)
    axC.axvline(15.0, color="#475569", ls="--", lw=1.1)
    for lbl, j_slab, j_disp, col in pairs:
        ts = np.array(bundle["p16a_profiles"][j_slab]["time_ns"])
        vs = np.array(bundle["p16a_profiles"][j_slab]["vd_t_mV"])
        vd = np.array(bundle["p16a_profiles"][j_disp]["vd_t_mV"])
        axC.plot(ts, vs, color=col, lw=2.0, ls="-", label=f"{lbl} (slab)")
        axC.plot(ts, vd, color=col, lw=1.8, ls="--", label=f"{lbl} (dispersed)")

    axC.text(22.5, 10.6, "Equilibrated Window\n(15–30 ns)\nSlab ≈ Dispersed", ha="center", va="top", fontsize=8.3, fontweight="bold", color="#334155")
    axC.set_xlim(0.3, 30.0)
    axC.set_ylim(0, 11.4)
    axC.set_xlabel("CG Simulation Time (ns)")
    axC.set_ylabel(r"Instantaneous Interfacial $V_d(t)$ (mV)")
    axC.set_title("Path-Independent Convergence Across All 3 Slab vs Dispersed Pairs")
    axC.legend(loc="center left", bbox_to_anchor=(0.01, 0.56), fontsize=7.6, frameon=True, framealpha=0.92)
    axC.grid(alpha=0.22)
    panel_tag(axC, "C")

    # --- Panel D: Master Suite P16A Bioelectric Phase Map (All 16 Jobs) ---
    axD = fig.add_subplot(gs[1, 1])
    mod_styles = {
        "M1_SYN1_Standalone": ("SYN1 Standalone", "#2563EB", "o"),
        "M2_AKAP5_CaV12_PKA_Switch": ("AKAP5/CaV1.2 PKA Switch", "#7C3AED", "D"),
        "M3_Stargazin_SYN1_CaMKII_Switch": ("Stargazin/SYN1 CaMKII Switch", "#059669", "s"),
        "M4_Bipolar_AKAP5_SYN1_SaltTitration": ("Bipolar AKAP5/SYN1 Titration", "#EA580C", "^"),
    }
    axD.axvline(0.0, color="#0F172A", lw=1.0, ls="--")
    axD.axvspan(-10.5, 0.0, color="#DBEAFE", alpha=0.35, zorder=0)
    axD.axvspan(0.0, 11.0, color="#FEE2E2", alpha=0.35, zorder=0)

    for mod, (mlbl, col, mk) in mod_styles.items():
        sub = df_a[df_a["module"] == mod]
        sizes = 70 + 140 * (sub["debye_length_nm"] - 0.5)
        axD.scatter(sub["donnan_Vm_est_mV"], sub["f_wet20nm_focal"], s=sizes, color=col, marker=mk,
                    edgecolor="#0F172A", lw=0.9, label=mlbl, zorder=5, alpha=0.92)

    # Key callout annotations with clean non-overlapping offsets
    callouts = [
        ("P16A_08_AKAP5_CaV12_6pS_PKABurst_60mM_slab", "PKA 6pS\n(60 mM)", (-0.3, -0.14)),
        ("P16A_07_AKAP5_CaV12_6pS_PKABurst_150mM_slab", "PKA 6pS\n(150 mM)", (-0.8, -0.14)),
        ("P16A_06_AKAP5_CaV12_AnionicBattery_60mM_slab", "Basal WT\n(60 mM)", (2.2, -0.11)),
        ("P16A_11_Stargazin_9pS_ChargeFlip_SYN1_150mM_slab", "Stargazin 9pS\n(150 mM)", (-2.8, 0.04)),
        ("P16A_12_Stargazin_9pS_ChargeFlip_SYN1_60mM_slab", "Stargazin 9pS\n(60 mM, Kp=12.1)", (1.6, 0.06)),
        ("P16A_09_Stargazin_WT_SYN1_CationicPM_150mM_slab", "Stargazin WT\n(repulsive)", (-1.6, 0.13)),
        ("P16A_15_Bipolar_AKAP5_vs_SYN1_60mM_slab", "Bipolar\n60 mM", (-1.5, 0.11)),
        ("P16A_16_Bipolar_AKAP5_vs_SYN1_300mM_slab", "300 mM", (-0.8, -0.09)),
    ]
    for jid, txt, (dx, dy) in callouts:
        r = df_a[df_a["job_id"] == jid].iloc[0]
        axD.annotate(txt, xy=(r["donnan_Vm_est_mV"], r["f_wet20nm_focal"]),
                     xytext=(r["donnan_Vm_est_mV"] + dx, r["f_wet20nm_focal"] + dy),
                     fontsize=7.3, fontweight="bold", color="#1E293B", ha="center",
                     arrowprops=dict(arrowstyle="-", color="#64748B", lw=0.75))

    axD.text(-9.5, 0.05, "Anionic Battery\nRegime (Vd < 0)", fontsize=8.0, fontweight="bold", color="#1E3A8A")
    axD.text(5.2, 0.05, "Cationic Battery\nRegime (Vd > 0)", fontsize=8.0, fontweight="bold", color="#991B1B")
    axD.set_xlim(-10.2, 10.6)
    axD.set_ylim(0.0, 1.08)
    axD.set_xlabel(r"Equilibrated Interfacial Donnan Potential $V_d$ (mV)")
    axD.set_ylabel(r"Membrane-Wetted Fraction $f_{\mathrm{wet}}$ (z < 20 nm)")
    axD.set_title(r"Master Suite P16A Bioelectric Phase Map (All 16 CG Jobs; Size $\propto \lambda_D$)")
    axD.legend(loc="center left", bbox_to_anchor=(0.01, 0.34), fontsize=7.4, frameon=True, framealpha=0.92)
    axD.grid(alpha=0.22)
    panel_tag(axD, "D")

    fig.suptitle("Figure 5. Suite P16A Debye-Length Scaling, Path-Independent Convergence & Bioelectric Phase Map",
                 fontsize=13.5, fontweight="bold", y=0.975, color="#0F172A")
    save_fig(fig, "Fig5_P16A_Debye_SaltTitration_and_Convergence")


# =============================================================================
# FIGURE 6: Biophysical Translation onto Nav1.6, CaV1.2 & KCNH1 S4 Gating
# =============================================================================
def boltz(vm: np.ndarray, vh: float, k: float, inact: bool = False) -> np.ndarray:
    if inact:
        return 1.0 / (1.0 + np.exp((vm - vh) / k))
    return 1.0 / (1.0 + np.exp(-(vm - vh) / k))


def make_fig6() -> None:
    fig = plt.figure(figsize=(16.5, 11.2))
    gs = gridspec.GridSpec(2, 2, figure=fig, hspace=0.35, wspace=0.26)
    vm = np.linspace(-110, 60, 400)

    dv_an150 = -28.43
    dv_an60 = -42.62
    dv_cat150 = +30.64
    dv_cat60 = +43.20

    # --- Panel A: Nav1.6 Activation m_inf & Inactivation h_inf (alpha = 0.50 + envelope [0.25, 1.0]) ---
    axA = fig.add_subplot(gs[0, 0])
    vh_m, k_m = -30.0, 5.5
    vh_h, k_h = -62.0, 6.5

    # Bare control
    m_bare = boltz(vm, vh_m, k_m)
    h_bare = boltz(vm, vh_h, k_h, inact=True)
    axA.plot(vm, m_bare, color="#334155", lw=2.3, label=r"Bare / Neutral Q=0 ($V_{1/2}=-30$ mV)")
    axA.plot(vm, h_bare, color="#334155", lw=1.7, ls=":", label=r"Bare $h_\infty$ inactivation ($V_{1/2,h}=-62$ mV)")
    axA.fill_between(vm, 0, np.minimum(m_bare, h_bare), color="#94A3B8", alpha=0.22)

    # Anionic 60 mM (shifts RIGHT: V_half^app = V_0 - alpha*dV_in > V_0)
    m_an50 = boltz(vm, vh_m - 0.5 * dv_an60, k_m)
    m_an25 = boltz(vm, vh_m - 0.25 * dv_an60, k_m)
    m_an100 = boltz(vm, vh_m - 1.0 * dv_an60, k_m)
    h_an50 = boltz(vm, vh_h - 0.5 * dv_an60, k_h, inact=True)
    axA.plot(vm, m_an50, color="#1E3A8A", lw=2.4, label=r"Anionic -40e 60 mM ($\alpha=0.5$: $\Delta V_{1/2}=+21.3$ mV)")
    axA.fill_between(vm, m_an100, m_an25, color="#2563EB", alpha=0.14)
    axA.plot(vm, h_an50, color="#1E3A8A", lw=1.6, ls=":")

    # Cationic 60 mM (shifts LEFT: V_half^app = V_0 - alpha*dV_in < V_0)
    m_cat50 = boltz(vm, vh_m - 0.5 * dv_cat60, k_m)
    m_cat25 = boltz(vm, vh_m - 0.25 * dv_cat60, k_m)
    m_cat100 = boltz(vm, vh_m - 1.0 * dv_cat60, k_m)
    h_cat50 = boltz(vm, vh_h - 0.5 * dv_cat60, k_h, inact=True)
    axA.plot(vm, m_cat50, color="#B91C1C", lw=2.4, label=r"Cationic +40e 60 mM ($\alpha=0.5$: $\Delta V_{1/2}=-21.6$ mV)")
    axA.fill_between(vm, m_cat25, m_cat100, color="#DC2626", alpha=0.14)
    axA.plot(vm, h_cat50, color="#B91C1C", lw=1.6, ls=":")

    axA.axvline(-40.0, color="#64748B", ls="--", lw=1.0)
    axA.text(-39.0, 0.94, "Subthreshold\n(-40 mV):\nCationic 6.4x P_open\nAnionic 0.024x", fontsize=7.6, va="top", ha="left",
             bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#CBD5E1", alpha=0.92))
    axA.set_xlim(-100, 25)
    axA.set_ylim(-0.02, 1.06)
    axA.set_xlabel(r"Bulk Transmembrane Potential $V_m$ (mV)")
    axA.set_ylabel(r"Nav1.6 Gating Probability ($m_\infty$ solid, $h_\infty$ dotted)")
    axA.set_title(r"Nav1.6 (SCN8A, $z_{\mathrm{app}}=4.9e$): Threshold & Availability Shift")
    axA.legend(loc="lower right", fontsize=7.3, frameon=True, framealpha=0.92)
    axA.grid(alpha=0.22)
    panel_tag(axA, "A")

    # --- Panel B: CaV1.2 L-Type Channel (P16B Batteries + P16A PKA 6pS Switch) ---
    axB = fig.add_subplot(gs[0, 1])
    vh_c, k_c = -12.0, 6.2
    axB.plot(vm, boltz(vm, vh_c, k_c), color="#334155", lw=2.3, label=r"Bare / Neutral ($V_{1/2}=-12.0$ mV)")
    axB.plot(vm, boltz(vm, vh_c - 0.5 * (-10.91), k_c), color="#7C3AED", lw=2.1, ls="-.", label=r"P16A PKA CaV1.2_6pS 60 mM ($\alpha=0.5$: $+5.5$ mV)")
    axB.plot(vm, boltz(vm, vh_c - 0.5 * dv_an150, k_c), color="#2563EB", lw=2.0, ls="--", label=r"P16B Anionic 150 mM ($\alpha=0.5$: $+14.2$ mV)")
    axB.plot(vm, boltz(vm, vh_c - 0.5 * dv_an60, k_c), color="#1E3A8A", lw=2.4, label=r"P16B Anionic 60 mM ($\alpha=0.5$: $+21.3$ mV)")
    axB.fill_between(vm, boltz(vm, vh_c - 1.0 * dv_an60, k_c), boltz(vm, vh_c - 0.25 * dv_an60, k_c), color="#2563EB", alpha=0.12)
    axB.plot(vm, boltz(vm, vh_c - 0.5 * dv_cat150, k_c), color="#EA580C", lw=2.0, ls="--", label=r"P16B Cationic 150 mM ($\alpha=0.5$: $-15.3$ mV)")
    axB.plot(vm, boltz(vm, vh_c - 0.5 * dv_cat60, k_c), color="#B91C1C", lw=2.4, label=r"P16B Cationic 60 mM ($\alpha=0.5$: $-21.6$ mV)")
    axB.fill_between(vm, boltz(vm, vh_c - 0.25 * dv_cat60, k_c), boltz(vm, vh_c - 1.0 * dv_cat60, k_c), color="#DC2626", alpha=0.12)

    axB.axvline(-25.0, color="#64748B", ls="--", lw=1.0)
    axB.text(-23.5, 0.94, "At -25 mV (α=0.5):\nCationic 60 mM: 7.3x P_open\nAnionic 60 mM: 0.036x\nPKA 6pS: 0.44x",
             fontsize=7.6, va="top", ha="left", bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#CBD5E1", alpha=0.92))
    axB.set_xlim(-70, 45)
    axB.set_ylim(-0.02, 1.06)
    axB.set_xlabel(r"Bulk Transmembrane Potential $V_m$ (mV)")
    axB.set_ylabel(r"CaV1.2 Activation Open Probability $P_{\mathrm{open}}$")
    axB.set_title(r"CaV1.2 (CACNA1C, $z_{\mathrm{app}}=4.3e$): AKAP5/PKA & Battery Modulation")
    axB.legend(loc="lower right", fontsize=7.2, frameon=True, framealpha=0.92)
    axB.grid(alpha=0.22)
    panel_tag(axB, "B")

    # --- Panel C: KCNH1 (Eag1) Delayed Rectifier K+ Channel ---
    axC = fig.add_subplot(gs[1, 0])
    vh_k, k_k = +5.0, 12.0
    axC.plot(vm, boltz(vm, vh_k, k_k), color="#334155", lw=2.3, label=r"Bare / Neutral ($V_{1/2}=+5.0$ mV)")
    axC.plot(vm, boltz(vm, vh_k - 0.5 * dv_an150, k_k), color="#2563EB", lw=2.0, ls="--", label=r"Anionic 150 mM ($\alpha=0.5$: $+14.2$ mV)")
    axC.plot(vm, boltz(vm, vh_k - 0.5 * dv_an60, k_k), color="#1E3A8A", lw=2.4, label=r"Anionic 60 mM ($\alpha=0.5$: $+21.3$ mV)")
    axC.fill_between(vm, boltz(vm, vh_k - 1.0 * dv_an60, k_k), boltz(vm, vh_k - 0.25 * dv_an60, k_k), color="#2563EB", alpha=0.12)
    axC.plot(vm, boltz(vm, vh_k - 0.5 * dv_cat150, k_k), color="#EA580C", lw=2.0, ls="--", label=r"Cationic 150 mM ($\alpha=0.5$: $-15.3$ mV)")
    axC.plot(vm, boltz(vm, vh_k - 0.5 * dv_cat60, k_k), color="#B91C1C", lw=2.4, label=r"Cationic 60 mM ($\alpha=0.5$: $-21.6$ mV)")
    axC.fill_between(vm, boltz(vm, vh_k - 0.25 * dv_cat60, k_k), boltz(vm, vh_k - 1.0 * dv_cat60, k_k), color="#DC2626", alpha=0.12)

    axC.axvline(-20.0, color="#64748B", ls="--", lw=1.0)
    axC.text(-18.5, 0.94, "At -20 mV (α=0.5):\nCationic 60 mM: 3.9x K+ brake\nAnionic 60 mM: 0.19x\n(Shaded: α ∈ [0.25, 1.0])",
             fontsize=7.6, va="top", ha="left", bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#CBD5E1", alpha=0.92))
    axC.set_xlim(-75, 65)
    axC.set_ylim(-0.02, 1.06)
    axC.set_xlabel(r"Bulk Transmembrane Potential $V_m$ (mV)")
    axC.set_ylabel(r"KCNH1 Activation Open Probability $P_{\mathrm{open}}$")
    axC.set_title(r"KCNH1 (Eag1, $z_{\mathrm{app}}=2.2e$): Repolarization Brake Modulation")
    axC.legend(loc="lower right", fontsize=7.3, frameon=True, framealpha=0.92)
    axC.grid(alpha=0.22)
    panel_tag(axC, "C")

    # --- Panel D: Coupling-Efficiency Dose-Response Heatmap (CaV1.2 @ -25 mV) ---
    axD = fig.add_subplot(gs[1, 1])
    dv_grid = np.linspace(-50, 50, 201)
    alpha_grid = np.linspace(0.10, 1.00, 181)
    DV, AL = np.meshgrid(dv_grid, alpha_grid)
    p0 = float(boltz(np.array([-25.0]), -12.0, 6.2)[0])
    vh_shift = -12.0 - AL * DV
    p_shift = 1.0 / (1.0 + np.exp(-(-25.0 - vh_shift) / 6.2))
    log10_fold = np.log10(np.maximum(1e-4, p_shift / p0))

    im = axD.contourf(DV, AL, log10_fold, levels=np.linspace(-2.5, 1.0, 29), cmap="RdBu_r", extend="both")
    cs = axD.contour(DV, AL, log10_fold, levels=[-2.0, -1.0, -0.5, 0.0, 0.5, 0.85], colors="#0F172A", linewidths=0.9, linestyles="--")
    axD.clabel(cs, fmt=lambda v: f"{10**v:.2g}x", fontsize=7.8, inline=True)
    cbar = fig.colorbar(im, ax=axD, pad=0.02)
    cbar.set_label(r"$\log_{10}(P_{\mathrm{open}}^{\mathrm{cond}} / P_{\mathrm{open}}^{\mathrm{bare}})$ at $-25$ mV", fontsize=9.2)

    # Overlay P16B & P16A operating potentials at alpha = 0.5
    pts = [
        (dv_an60, 0.50, "An60", "#1E3A8A"),
        (dv_an150, 0.50, "An150", "#2563EB"),
        (-10.91, 0.50, "PKA", "#7C3AED"),
        (0.05, 0.50, "Ctrl", "#475569"),
        (dv_cat150, 0.50, "Cat150", "#EA580C"),
        (dv_cat60, 0.50, "Cat60", "#B91C1C"),
    ]
    for xv, yv, lbl, col in pts:
        axD.scatter([xv], [yv], color=col, edgecolor="white", s=90, lw=1.4, zorder=6)
        axD.text(xv, yv + 0.055, lbl, ha="center", va="bottom", fontsize=7.7, fontweight="bold",
                 color="#0F172A", bbox=dict(boxstyle="round,pad=0.14", fc="white", ec=col, alpha=0.88, lw=0.8))

    axD.axvline(0, color="#0F172A", lw=0.8, ls=":")
    axD.set_xlabel(r"Condensate Inner-Leaflet Donnan Potential $\Delta\psi_{\mathrm{in}}$ (mV)")
    axD.set_ylabel(r"Electrostatic S4 Coupling Efficiency $\alpha_{\mathrm{coup}}$")
    axD.set_title("CaV1.2 Gating Gain vs S4 Coupling (-25 mV)")
    panel_tag(axD, "D", x=-0.16, y=1.08)

    fig.suptitle("Figure 6. Biophysical Translation of Condensate Batteries onto Excitable Ion-Channel S4 Voltage Sensors",
                 fontsize=13.5, fontweight="bold", y=0.975, color="#0F172A")
    save_fig(fig, "Fig6_IonChannel_S4_Boltzmann_Gating_Translation")


if __name__ == "__main__":
    print("Generating 6 publication-grade 350-DPI figures (CPU-only)...")
    make_fig1()
    make_fig2()
    make_fig3()
    make_fig4()
    make_fig5()
    make_fig6()
    print("All 6 figures generated cleanly in:", FIGS_DIR)
