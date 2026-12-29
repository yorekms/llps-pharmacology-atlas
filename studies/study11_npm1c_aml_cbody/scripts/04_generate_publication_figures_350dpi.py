#!/usr/bin/env python3
"""
Generate 6 Publication-Grade 350-DPI Multi-Panel Figures (PNG + Vector PDF)
for Sim_P14: Human NPM1c+ (W288fs) AML Nuclear C-Body & Oncology Drug-Sponge Redesign Atlas.
Polished layout pass — zero label collisions, crisp Nature/Cell typography.

STRICTLY CPU-ONLY (Matplotlib, NumPy, SciPy, Pandas). Zero GPU calls.
"""
from __future__ import annotations

import json
from pathlib import Path

import matplotlib as mpl
import matplotlib.gridspec as gridspec
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

mpl.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
    "font.size": 9.5,
    "axes.titlesize": 10.6,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.8,
    "axes.labelweight": "bold",
    "xtick.labelsize": 8.6,
    "ytick.labelsize": 8.6,
    "legend.fontsize": 8.0,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.linewidth": 1.1,
    "xtick.major.width": 1.0,
    "ytick.major.width": 1.0,
    "figure.dpi": 150,
    "savefig.dpi": 350,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

CAMPAIGN_ROOT = Path(r"Z:\Matt\Sim_P14_NPM1c_AML_CBody_and_Oncology_DrugSponge")
OUT_ROOT = CAMPAIGN_ROOT / "01_COMPLETE_ANALYSIS_AND_FIGURES"
OUT_FIGS = OUT_ROOT / "02_Publication_Figures_350DPI"
OUT_TABLES = OUT_ROOT / "03_Master_Tables_and_Statistics"
OUT_CACHE = OUT_TABLES / "cache"
OUT_FIGS.mkdir(parents=True, exist_ok=True)

FDA_60_CSV = Path(r"C:\Users\patel\.gemini\antigravity\scratch\contact-site-idr-llps\results\atlas_60_fda_drugs_condensate_reassessment.csv")

C_NAVY = "#1B365D"
C_TEAL = "#0D9488"
C_PURPLE = "#6D28D9"
C_CRIMSON = "#DC2626"
C_AMBER = "#D97706"
C_BLUE = "#2563EB"
C_SLATE = "#475569"
C_PINK = "#DB2777"
C_GREEN = "#15803D"


def add_panel_label(ax: plt.Axes, label: str, x: float = -0.14, y: float = 1.11) -> None:
    ax.text(
        x, y, label, transform=ax.transAxes,
        fontsize=14.5, fontweight="bold", va="top", ha="left", color="#0F172A"
    )


def save_fig(fig: plt.Figure, stem: str) -> None:
    png_path = OUT_FIGS / f"{stem}.png"
    pdf_path = OUT_FIGS / f"{stem}.pdf"
    fig.savefig(png_path, dpi=350, bbox_inches="tight", facecolor="white", pad_inches=0.18)
    fig.savefig(pdf_path, bbox_inches="tight", facecolor="white", pad_inches=0.18)
    plt.close(fig)
    print(f"  [SAVED 350 DPI] {png_path.name} ({png_path.stat().st_size // 1024} KB)")


def sliding_charge(seq: str, win: int = 11) -> np.ndarray:
    q = np.array([1.0 if a in ("K", "R") else (-1.0 if a in ("D", "E") else 0.0) for a in seq])
    return np.convolve(q, np.ones(win) / win, mode="same")


# =============================================================================
# FIGURE 1: NPM1c+ (W288fs) AML C-Body Ignition & AcidicNull Inversion
# =============================================================================
def build_fig1() -> None:
    manifest = json.loads((CAMPAIGN_ROOT / "p14_manifest.json").read_text(encoding="utf-8"))
    profiles = json.loads((OUT_CACHE / "p14_cg_profiles.json").read_text(encoding="utf-8"))
    df_conv = pd.read_csv(OUT_TABLES / "Table2_P14A_Slab_vs_Dispersed_Convergence.csv")

    seqs = {}
    for j in manifest["jobs"]:
        if "calvados" in j["engine"]:
            for c in j["params"]["components"]:
                seqs[c["name"]] = c["sequence"]

    fig = plt.figure(figsize=(16.0, 11.4))
    gs = gridspec.GridSpec(2, 2, figure=fig, hspace=0.36, wspace=0.28, height_ratios=[1.0, 1.05])

    # Panel A
    axA = fig.add_subplot(gs[0, 0])
    add_panel_label(axA, "A", x=-0.14, y=1.10)
    for nm, col, ls, lbl in [
        ("NPM1c_W288fs", C_PURPLE, "-", "NPM1c W288fs (Q_pent = -97.5, unfolded tail)"),
        ("NPM1_WT", C_TEAL, "--", "NPM1 WT (Q_pent = -87.5, folded 3HB shield)"),
        ("NPM1c_AcidNull", C_CRIMSON, "-", "Kill-Switch #1: AcidicNull (Q_pent = +87.4)"),
        ("KMT2A_IDR", C_BLUE, "-", "KMT2A IDR Co-Scaffold (Q = +39.1)"),
    ]:
        y = sliding_charge(seqs[nm], win=13)
        axA.plot(np.arange(1, len(y) + 1), y, color=col, ls=ls, lw=2.0, label=lbl, alpha=0.92)
    axA.axhline(0, color="#94A3B8", lw=0.9, ls=":")
    axA.axvspan(1, 70, color="#EDE9FE", alpha=0.38, zorder=0)
    axA.axvspan(128, 179, color="#FEF3C7", alpha=0.38, zorder=0)
    axA.text(35, -0.90, "Acidic Tracts A2/A3\n(Neutralized in AcidicNull)", ha="center", va="bottom", fontsize=7.6, color=C_PURPLE, fontweight="bold")
    axA.text(153, -0.90, "C-Term 3HB /\nW288fs Tail", ha="center", va="bottom", fontsize=7.6, color="#92400E", fontweight="bold")
    axA.set_xlabel("Residue Index (Simulated IDR + C-Terminal Construct)")
    axA.set_ylabel("Local Net Charge / Residue\n(13-aa Sliding Window)")
    axA.set_title("Electrostatic Architecture of NPM1c+ C-Body & Kill-Switches", pad=8)
    axA.set_ylim(-0.96, 0.74)
    axA.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.92, fontsize=7.5)

    # Panel B
    gs_b = gridspec.GridSpecFromSubplotSpec(2, 2, subplot_spec=gs[0, 1], hspace=0.40, wspace=0.22)
    panel_b_specs = [
        ("P14A_05_NPM1_WT_KMT2A_slab", "NPM1_WT", "WT + KMT2A (Folded 3HB)", "Kp = 3.62 | r = +0.943", C_TEAL),
        ("P14A_07_NPM1c_W288fs_KMT2A_CBody_slab", "NPM1c_W288fs", "NPM1c W288fs + KMT2A (Ignition!)", "Kp = 3,947 | r = +0.987", C_PURPLE),
        ("P14A_13_KillSwitch_AcidicNull_KMT2A_slab", "NPM1c_AcidNull", "Kill-Switch #1: AcidicNull (EVICTION!)", "Kp = 0.93 | r = -0.564 (disp -0.950)", C_CRIMSON),
        ("P14A_15_KillSwitch_NES4A_KMT2A_slab", "NPM1c_NES4A", "Kill-Switch #2: NES4A (Retained)", "Kp = 2,069 | r = +0.965", C_AMBER),
    ]
    for idx, (jid, scaf_nm, title, badge, col_scaf) in enumerate(panel_b_specs):
        ax = fig.add_subplot(gs_b[idx // 2, idx % 2])
        if idx == 0:
            add_panel_label(ax, "B", x=-0.26, y=1.26)
        d = profiles[jid]
        z = np.asarray(d["z_centers"])
        p_scaf, s_scaf = np.asarray(d["mean_profiles"][scaf_nm]), np.asarray(d["sem_profiles"][scaf_nm])
        p_kmt, s_kmt = np.asarray(d["mean_profiles"]["KMT2A_IDR"]), np.asarray(d["sem_profiles"]["KMT2A_IDR"])
        ax.fill_between(z, p_scaf - s_scaf, p_scaf + s_scaf, color=col_scaf, alpha=0.22)
        ax.plot(z, p_scaf, color=col_scaf, lw=2.0, label="NPM1 scaffold")
        ax.fill_between(z, p_kmt - s_kmt, p_kmt + s_kmt, color=C_BLUE, alpha=0.22)
        ax.plot(z, p_kmt, color=C_BLUE, lw=2.0, label="KMT2A IDR")
        ax.set_title(title, fontsize=8.6, pad=4, color="#0F172A")
        ax.text(0.5, 0.90, badge, transform=ax.transAxes, ha="center", va="top", fontsize=7.2, fontweight="bold",
                bbox=dict(boxstyle="round,pad=0.20", facecolor="white", edgecolor=col_scaf, alpha=0.94))
        ax.set_xlim(-46, 46)
        ax.set_ylim(0, max(175, float(np.max(p_scaf)) * 1.24))
        if idx >= 2:
            ax.set_xlabel("Axial Coordinate z (nm)", fontsize=8.4)
        if idx % 2 == 0:
            ax.set_ylabel("Density (mg/mL)", fontsize=8.4)
        if idx == 1:
            ax.legend(loc="lower right", fontsize=6.9, frameon=True)

    # Panel C
    axC = fig.add_subplot(gs[1, 0])
    add_panel_label(axC, "C", x=-0.14, y=1.10)
    short_labels = ["WT\nAlone", "W288fs\nAlone", "WT +\nKMT2A", "W288fs +\nKMT2A", "3C:\nNUP98", "3C:\nMenin", "KS1:\nAcidNull", "KS2:\nNES4A", "300 mM\nSalt"]
    x = np.arange(len(df_conv))
    w = 0.36
    kp_sl = np.log10(np.maximum(0.05, df_conv["Kp_slab"].to_numpy()))
    kp_dp = np.log10(np.maximum(0.05, df_conv["Kp_disp"].to_numpy()))

    bars1 = axC.bar(x - w / 2, kp_sl, width=w, color=C_PURPLE, edgecolor="#1E1B4B", lw=0.8, label="Slab Init (Coexistence)")
    bars2 = axC.bar(x + w / 2, kp_dp, width=w, color="#94A3B8", edgecolor="#334155", lw=0.8, label="Dispersed Init (de novo)")
    bars1[6].set_facecolor(C_CRIMSON); bars2[6].set_facecolor("#FCA5A5")
    bars1[7].set_facecolor(C_AMBER); bars1[8].set_facecolor(C_TEAL)

    for i, val in enumerate(df_conv["Kp_slab"]):
        y_pos = kp_sl[i] + 0.08 if kp_sl[i] >= 0 else kp_sl[i] - 0.12
        txt = f"{val:,.0f}" if val >= 50 else f"{val:.2f}"
        axC.text(x[i] - w / 2, y_pos, txt, ha="center", va="bottom" if kp_sl[i] >= 0 else "top", fontsize=7.4, fontweight="bold", color="#0F172A")

    axC.axhline(0, color="#334155", lw=1.0, ls="--", label="Kp = 1.0 (Uniform)")
    axC.plot([2 - w / 2, 2 - w / 2, 3 - w / 2, 3 - w / 2], [3.90, 4.06, 4.06, 3.90], color="#0F172A", lw=1.1)
    axC.text(2.5 - w / 2, 4.09, "1,091x  p=1.6e-5\n(g=14.2)", ha="center", va="bottom", fontsize=7.3, fontweight="bold", color=C_PURPLE)
    axC.plot([3 - w / 2, 3 - w / 2, 6 - w / 2, 6 - w / 2], [4.54, 4.70, 4.70, 4.54], color=C_CRIMSON, lw=1.1)
    axC.text(4.5 - w / 2, 4.74, "AcidicNull Eviction: 4,235x Collapse (p=1.6e-5, f_core40 p=6.8e-9)", ha="center", va="bottom", fontsize=7.3, fontweight="bold", color=C_CRIMSON)

    axC.set_xticks(x); axC.set_xticklabels(short_labels, fontsize=7.9)
    axC.set_ylabel("Partition Coefficient  log10(Kp, focal)")
    axC.set_title("Suite P14A Partitioning Across All 9 Conditions (Slab vs Dispersed)", pad=8)
    axC.set_ylim(-0.80, 5.88)
    axC.legend(loc="upper center", ncol=3, frameon=True, facecolor="white", fontsize=7.3)

    # Panel D
    axD = fig.add_subplot(gs[1, 1])
    add_panel_label(axD, "D", x=-0.14, y=1.10)
    kmt_rows = [
        ("WT + KMT2A", 0.6238, 0.9432, 0.4570, 0.8631, C_TEAL, (0.58, 0.72)),
        ("NPM1c W288fs + KMT2A", 0.9681, 0.9868, 0.5933, 0.9065, C_PURPLE, (0.81, 1.13)),
        ("KS1: AcidicNull", 0.4219, -0.5636, 0.3051, -0.9500, C_CRIMSON, (0.48, -0.56)),
        ("KS2: NES4A", 0.9163, 0.9651, 0.7916, 0.9733, C_AMBER, (0.78, 0.62)),
        ("High-Salt 300 mM", 0.4470, 0.4738, 0.6058, 0.8819, C_SLATE, (0.49, 0.42)),
    ]
    axD.axvspan(0.40, 1.05, ymin=0.50, ymax=1.0, color="#F3E8FF", alpha=0.45, zorder=0)
    axD.axvspan(0.20, 0.50, ymin=0.0, ymax=0.46, color="#FEE2E2", alpha=0.45, zorder=0)
    axD.axhline(0.0, color="#64748B", ls="--", lw=1.0)
    axD.axvline(0.40, color="#64748B", ls="--", lw=1.0)
    axD.text(1.01, 0.14, "Electrostatic Co-Condensation\n(C-Body Ignition Basin)", ha="right", va="bottom", fontsize=7.9, color=C_PURPLE, fontweight="bold")
    axD.text(0.22, -0.22, "Repulsive Eviction\n(Inversion Basin)", ha="left", va="top", fontsize=7.9, color=C_CRIMSON, fontweight="bold")

    for lbl, f_sl, r_sl, f_dp, r_dp, col, txt_xy in kmt_rows:
        axD.plot([f_sl, f_dp], [r_sl, r_dp], color=col, lw=1.2, ls=":", alpha=0.75)
        axD.scatter([f_sl], [r_sl], s=115, color=col, edgecolor="black", lw=1.0, marker="o", zorder=5)
        axD.scatter([f_dp], [r_dp], s=85, color=col, edgecolor="black", lw=1.0, marker="s", alpha=0.75, zorder=5)
        axD.annotate(f"{lbl} (slab)", xy=(f_sl, r_sl), xytext=txt_xy,
                     arrowprops=dict(arrowstyle="-", color=col, lw=0.9, alpha=0.8),
                     fontsize=7.5, fontweight="bold", color=col, ha="center" if "W288fs" in lbl or "NES4A" in lbl else "left")
        if "AcidicNull" in lbl:
            axD.annotate("AcidicNull (disp: r = -0.950)", (f_dp, r_dp), xytext=(10, 0), textcoords="offset points", fontsize=7.5, fontweight="bold", color=col, va="center")

    axD.annotate("", xy=(0.43, -0.50), xytext=(0.94, 0.93),
                 arrowprops=dict(arrowstyle="->,head_width=0.4,head_length=0.5", color=C_CRIMSON, lw=2.1, ls="--", connectionstyle="arc3,rad=0.26"))
    axD.text(0.75, -0.18, "AcidicNull Kill-Switch\nΔr = -1.55 (slab) / -1.94 (disp)", fontsize=7.7, fontweight="bold", color=C_CRIMSON, ha="center",
             bbox=dict(boxstyle="round,pad=0.24", facecolor="white", edgecolor=C_CRIMSON, alpha=0.94))

    h_sl = plt.Line2D([], [], marker="o", color="w", markerfacecolor="#334155", markeredgecolor="black", markersize=8, label="Slab Init")
    h_dp = plt.Line2D([], [], marker="s", color="w", markerfacecolor="#334155", markeredgecolor="black", markersize=7, label="Dispersed Init")
    axD.legend(handles=[h_sl, h_dp], loc="lower right", frameon=True, facecolor="white")
    axD.set_xlim(0.20, 1.04); axD.set_ylim(-1.08, 1.24)
    axD.set_xlabel("Central-40% Mass Fraction  f_core40 (KMT2A)")
    axD.set_ylabel("Spatial Colocalization  r_coloc (NPM1, KMT2A)")
    axD.set_title("Phase-Space Inversion: Acidic-IDR Engine Controls KMT2A Recruitment", pad=8)

    fig.suptitle("Figure 1 | NPM1c+ (W288fs) Unfolding Unlocks Massive KMT2A Co-Condensation Reversible by Acidic-Tract Neutralization",
                 fontsize=13.0, fontweight="bold", y=0.995, color="#0F172A")
    save_fig(fig, "Fig1_NPM1c_W288fs_CBody_Ignition_and_AcidicNull_Inversion")


# =============================================================================
# FIGURE 2: 3-Component Client Sorting & Equilibration
# =============================================================================
def build_fig2() -> None:
    profiles = json.loads((OUT_CACHE / "p14_cg_profiles.json").read_text(encoding="utf-8"))
    df_t1 = pd.read_csv(OUT_TABLES / "Table1_Master_CG_Condensate_and_DrugSponge_Summary.csv")

    fig = plt.figure(figsize=(16.0, 10.6))
    gs = gridspec.GridSpec(2, 2, figure=fig, hspace=0.38, wspace=0.28)

    # Panel A
    axA = fig.add_subplot(gs[0, 0])
    add_panel_label(axA, "A", x=-0.14, y=1.10)
    d9 = profiles["P14A_09_NPM1c_KMT2A_NUP98FG_3Comp_slab"]
    z9 = np.asarray(d9["z_centers"])
    for sp, col, lbl in [
        ("NPM1c_W288fs", C_PURPLE, "NPM1c W288fs (Q=-97.5, shell peak 117 mg/mL)"),
        ("KMT2A_IDR", C_BLUE, "KMT2A IDR (Q=+39.1, r=+0.932 w/ NPM1c)"),
        ("NUP98_FG", C_GREEN, "NUP98-FG (Q=+4.1, <λ>=0.477, core peak 61 mg/mL)"),
    ]:
        m, s = np.asarray(d9["mean_profiles"][sp]), np.asarray(d9["sem_profiles"][sp])
        axA.fill_between(z9, m - s, m + s, color=col, alpha=0.20)
        axA.plot(z9, m, color=col, lw=2.2, label=lbl)
    axA.axvspan(-8, 8, color="#DCFCE7", alpha=0.45, zorder=0)
    axA.annotate("Hydrophobic FG\nInner Core (Kp=3.26)", xy=(0.6, 62), xytext=(-1, 122), ha="center",
                 arrowprops=dict(arrowstyle="->", color=C_GREEN, lw=1.4), fontsize=7.8, fontweight="bold", color=C_GREEN,
                 bbox=dict(boxstyle="round,pad=0.20", facecolor="#F0FDF4", edgecolor=C_GREEN, alpha=0.92))
    axA.annotate("Electrostatic\nNPM1c+/KMT2A\nShells", xy=(15.5, 114), xytext=(33, 118), ha="center",
                 arrowprops=dict(arrowstyle="->", color=C_PURPLE, lw=1.4), fontsize=7.8, fontweight="bold", color=C_PURPLE)
    axA.text(0.02, 0.96, "Multiphase Immiscibility:\nr(NUP98-FG, NPM1c) = -0.360", transform=axA.transAxes, va="top",
             fontsize=7.6, fontweight="bold", bbox=dict(boxstyle="round,pad=0.22", facecolor="white", edgecolor=C_GREEN))
    axA.set_xlim(-46, 46); axA.set_ylim(0, 158)
    axA.set_xlabel("Axial Coordinate z (nm)")
    axA.set_ylabel("Equilibrium Mass Density (mg/mL)")
    axA.set_title("3-Component C-Body + NUP98-FG: Core-Shell Compartmentalization", pad=8)
    axA.legend(loc="upper right", bbox_to_anchor=(1.0, 0.62), fontsize=7.1, frameon=True, facecolor="white", framealpha=0.92)

    # Panel B
    axB = fig.add_subplot(gs[0, 1])
    add_panel_label(axB, "B", x=-0.14, y=1.10)
    d11 = profiles["P14A_11_NPM1c_KMT2A_Menin_Client_slab"]
    z11 = np.asarray(d11["z_centers"])
    for sp, col, lbl in [
        ("NPM1c_W288fs", C_PURPLE, "NPM1c W288fs (Core peak 96 mg/mL)"),
        ("KMT2A_IDR", C_BLUE, "KMT2A IDR (Core peak 85 mg/mL, r=+0.919)"),
        ("Menin_IDR", C_AMBER, "Menin IDR (Excluded: Kp=0.34, f40=0.301)"),
    ]:
        m, s = np.asarray(d11["mean_profiles"][sp]), np.asarray(d11["sem_profiles"][sp])
        axB.fill_between(z11, m - s, m + s, color=col, alpha=0.20)
        axB.plot(z11, m, color=col, lw=2.2, label=lbl)
    axB.annotate("Menin IDR Excluded from Core\n(r = -0.314; Needs Folded MLL1\nPocket Tethering -> Suite P14B!)",
                 xy=(0, 6.0), xytext=(-43, 80),
                 arrowprops=dict(arrowstyle="->", color=C_AMBER, lw=1.5), fontsize=7.8, fontweight="bold", color="#92400E",
                 bbox=dict(boxstyle="round,pad=0.24", facecolor="#FFFBEB", edgecolor=C_AMBER))
    axB.set_xlim(-46, 46); axB.set_ylim(0, 134)
    axB.set_xlabel("Axial Coordinate z (nm)")
    axB.set_ylabel("Equilibrium Mass Density (mg/mL)")
    axB.set_title("3-Component C-Body + Menin-IDR: Core Exclusion Without MLL1 Bridge", pad=8)
    axB.legend(loc="upper right", fontsize=7.5, frameon=True, facecolor="white")

    # Panel C
    axC = fig.add_subplot(gs[1, 0])
    add_panel_label(axC, "C", x=-0.14, y=1.10)
    steps_m = np.linspace(0.03, 3.0, 100)
    kin_specs = [
        ("P14A_07_NPM1c_W288fs_KMT2A_CBody_slab", "KMT2A_IDR", C_PURPLE, "-", "W288fs + KMT2A (slab)"),
        ("P14A_15_KillSwitch_NES4A_KMT2A_slab", "KMT2A_IDR", C_AMBER, "-", "KS2: NES4A (slab)"),
        ("P14A_16_KillSwitch_NES4A_KMT2A_disp", "KMT2A_IDR", C_AMBER, "--", "KS2: NES4A (disp)"),
        ("P14A_05_NPM1_WT_KMT2A_slab", "KMT2A_IDR", C_TEAL, "-", "WT + KMT2A (slab)"),
        ("P14A_17_NPM1c_KMT2A_HighSalt300mM_slab", "KMT2A_IDR", C_SLATE, "-.", "300 mM Salt (slab)"),
        ("P14A_13_KillSwitch_AcidicNull_KMT2A_slab", "KMT2A_IDR", C_CRIMSON, "-", "KS1: AcidicNull (slab)"),
        ("P14A_14_KillSwitch_AcidicNull_KMT2A_disp", "KMT2A_IDR", C_CRIMSON, "--", "KS1: AcidicNull (disp)"),
    ]
    for jid, sp, col, ls, lbl in kin_specs:
        axC.plot(steps_m, np.asarray(profiles[jid]["time_fcore40"][sp]), color=col, ls=ls, lw=1.9, label=lbl, alpha=0.92)
    axC.axvspan(1.5, 3.0, color="#F1F5F9", alpha=0.82, zorder=0)
    axC.axvline(1.5, color="#64748B", ls=":", lw=1.1)
    axC.axhline(0.40, color="#94A3B8", ls="--", lw=1.0)
    axC.text(2.25, 0.72, "Equilibrium Window\n(Frames 50-99, 5 Blocks)", ha="center", va="center", fontsize=7.6, color="#334155", fontweight="bold",
             bbox=dict(boxstyle="round,pad=0.22", facecolor="white", edgecolor="#94A3B8", alpha=0.92))
    axC.text(0.06, 0.415, "Uniform = 0.40", fontsize=7.4, color="#64748B", style="italic")
    axC.set_xlim(0, 3.02); axC.set_ylim(0.06, 1.05)
    axC.set_xlabel("CALVADOS-2 Simulation Progress (Million Steps, dt = 10 fs)")
    axC.set_ylabel("Central-40% Fraction  f_core40 (KMT2A)")
    axC.set_title("Equilibration Kinetics & Slab/Dispersed Convergence Trajectories", pad=8)
    axC.legend(loc="lower left", ncol=2, fontsize=7.1, frameon=True, facecolor="white", framealpha=0.94)

    # Panel D
    axD = fig.add_subplot(gs[1, 1])
    add_panel_label(axD, "D", x=-0.18, y=1.10)
    p14a = df_t1[df_t1["suite"].str.startswith("P14A")].copy()
    p14a_slab = p14a[p14a["init_geometry"] == "slab"].reset_index(drop=True)
    p14a_disp = p14a[p14a["init_geometry"] == "dispersed"].reset_index(drop=True)
    labels_d = ["WT Alone", "W288fs Alone", "WT + KMT2A", "W288fs + KMT2A", "3C: NUP98-FG", "3C: Menin-IDR", "KS1: AcidicNull", "KS2: NES4A", "300 mM Salt"]
    y_pos = np.arange(len(labels_d))
    h = 0.36
    dg_sl = p14a_slab["dG_focal_kcal_mol"].to_numpy()
    dg_dp = p14a_disp["dG_focal_kcal_mol"].to_numpy()
    cols_sl = [C_TEAL, C_PURPLE, C_TEAL, C_PURPLE, C_GREEN, C_AMBER, C_CRIMSON, C_AMBER, C_SLATE]

    axD.barh(y_pos - h / 2, dg_sl, height=h, color=cols_sl, edgecolor="#0F172A", lw=0.7, label="Slab Init")
    axD.barh(y_pos + h / 2, dg_dp, height=h, color=cols_sl, alpha=0.40, edgecolor="#475569", lw=0.7, hatch="//", label="Dispersed Init")
    axD.axvline(0.0, color="#0F172A", lw=1.0)
    for i, v in enumerate(dg_sl):
        ha = "right" if v < 0 else "left"
        dx = -0.10 if v < 0 else 0.10
        axD.text(v + dx, y_pos[i] - h / 2, f"{v:+.2f}", va="center", ha=ha, fontsize=7.6, fontweight="bold")
    axD.set_yticks(y_pos); axD.set_yticklabels(labels_d, fontsize=8.3); axD.invert_yaxis()
    axD.set_xlim(-6.2, 1.55)
    axD.set_xlabel("Transfer Free Energy  ΔG = -RT ln(Kp)  (kcal/mol at 310.15 K)")
    axD.set_title("Transfer Free Energy & Debye Audit (λD = 0.7785 / 0.5505 nm)", pad=8)
    axD.legend(loc="lower left", frameon=True, facecolor="white")

    fig.suptitle("Figure 2 | Multiphase Client Sorting (NUP98-FG vs Menin-IDR), Equilibration Kinetics, and Transfer Thermodynamics",
                 fontsize=13.0, fontweight="bold", y=0.995, color="#0F172A")
    save_fig(fig, "Fig2_Multiphase_Client_Sorting_NUP98FG_Menin_and_Convergence")


# =============================================================================
# FIGURE 3: Suite P14B — 2VXD NPM1 3HB
# =============================================================================
def build_fig3() -> None:
    cache = json.loads((OUT_CACHE / "p14b_2vxd_cache.json").read_text(encoding="utf-8"))
    df_md = pd.read_csv(OUT_TABLES / "Table6_P14B_ExplicitWater_MD_AllReplicates.csv")
    df_rmsf = pd.read_csv(OUT_TABLES / "TableS3_2VXD_PerResidue_RMSF.csv")
    vxd_md = df_md[df_md["system"] == "2VXD_NPM1_3HB"]

    fig = plt.figure(figsize=(16.0, 10.8))
    gs = gridspec.GridSpec(2, 2, figure=fig, hspace=0.38, wspace=0.26)

    # Panel A
    axA = fig.add_subplot(gs[0, 0])
    add_panel_label(axA, "A", x=-0.14, y=1.10)
    wt_cols, mut_cols = ["#0D9488", "#0284C7", "#1D4ED8"], ["#DC2626", "#EA580C", "#B91C1C"]
    wt_i = mut_i = 0
    for jid, d in sorted(cache["jobs"].items()):
        t, l2 = np.asarray(d["time_ns"]), np.asarray(d["l2_t"])
        if d["condition"] == "WT":
            wt_i += 1
            axA.plot(t, l2, color=wt_cols[wt_i - 1], lw=1.35, alpha=0.80, label=f"WT rep{wt_i} ({np.mean(l2[75:]):.2f} Å)")
        else:
            mut_i += 1
            axA.plot(t, l2, color=mut_cols[mut_i - 1], lw=1.35, alpha=0.80, label=f"Mut rep{mut_i} ({np.mean(l2[75:]):.2f} Å)")
    axA.axvspan(7.5, 15.0, color="#F1F5F9", alpha=0.75, zorder=0)
    axA.axvline(7.5, color="#64748B", ls=":", lw=1.0)
    axA.axhline(13.543, xmin=0.5, xmax=1.0, color=C_TEAL, lw=2.3, ls="--", zorder=5)
    axA.axhline(12.702, xmin=0.5, xmax=1.0, color=C_CRIMSON, lw=2.3, ls="--", zorder=5)
    axA.text(14.7, 15.32, "WT eq mean = 13.54 Å", ha="right", va="top", fontsize=7.8, fontweight="bold", color=C_TEAL,
             bbox=dict(boxstyle="round,pad=0.20", facecolor="white", edgecolor=C_TEAL, alpha=0.95))
    axA.text(14.7, 11.45, "W288C/W290A = 12.70 Å (Δ = -0.84 Å, g = -2.07, block p = 6.5e-4)", ha="right", va="bottom", fontsize=7.5, fontweight="bold", color=C_CRIMSON,
             bbox=dict(boxstyle="round,pad=0.22", facecolor="#FEF2F2", edgecolor=C_CRIMSON, alpha=0.96))
    axA.set_xlim(0, 15.0); axA.set_ylim(11.3, 15.55)
    axA.set_xlabel("Explicit-Water Simulation Time (ns, Amber14/TIP3P-FB/150 mM KCl)")
    axA.set_ylabel("Latch L2 Distance  P22(CA) - W50/A50(CA)  (Å)")
    axA.set_title("2VXD NPM1 3HB: Consistent Latch L2 Collapse Across All 3 Replicates", pad=8)
    axA.legend(loc="upper left", ncol=2, fontsize=7.1, frameon=True, facecolor="white", framealpha=0.94)

    # Panel B
    axB = fig.add_subplot(gs[0, 1])
    add_panel_label(axB, "B", x=-0.14, y=1.10)
    metrics = [
        ("latch2_eq_A", "Latch L2\n(P22-W50)", "p_blk=6.5e-4\ng=-2.07"),
        ("latch1_eq_A", "Latch L1\n(Q12-W48)", "p_blk=0.019\ng=-0.98"),
        ("d_H1_H3_eq_A", "H1-H3\nCOM Dist", "Δ=-0.44 Å\ng=-1.38"),
        ("d_H2_H3_eq_A", "H2-H3\nCOM Dist", "p_rep=0.0048**\ng=-3.71"),
        ("rg_core_eq_A", "Trp-Core\nRg", "p_stud=0.027*\ng=-2.23"),
    ]
    x = np.arange(len(metrics)); w = 0.34
    wt_df, mut_df = vxd_md[vxd_md["condition"] == "WT"], vxd_md[vxd_md["condition"] == "W288C_W290A"]
    wt_m, wt_s = [wt_df[m[0]].mean() for m in metrics], [wt_df[m[0]].std(ddof=1) for m in metrics]
    mu_m, mu_s = [mut_df[m[0]].mean() for m in metrics], [mut_df[m[0]].std(ddof=1) for m in metrics]

    axB.bar(x - w / 2, wt_m, width=w, yerr=wt_s, capsize=4, color=C_TEAL, alpha=0.84, edgecolor="#0F172A", lw=0.8, label="WT (n=3)")
    axB.bar(x + w / 2, mu_m, width=w, yerr=mu_s, capsize=4, color=C_CRIMSON, alpha=0.84, edgecolor="#0F172A", lw=0.8, label="W288C/W290A (n=3)")
    for i, (col_nm, _, ptxt) in enumerate(metrics):
        axB.scatter(np.full(3, x[i] - w / 2) + np.linspace(-0.05, 0.05, 3), wt_df[col_nm], s=32, color="white", edgecolor="#0F172A", zorder=6)
        axB.scatter(np.full(3, x[i] + w / 2) + np.linspace(-0.05, 0.05, 3), mut_df[col_nm], s=32, color="#FEF2F2", edgecolor="#7F1D1D", zorder=6)
        axB.text(x[i], max(wt_m[i] + wt_s[i], mu_m[i] + mu_s[i]) + 0.35, ptxt, ha="center", va="bottom", fontsize=7.4, fontweight="bold", color="#0F172A")
    axB.set_xticks(x); axB.set_xticklabels([m[1] for m in metrics], fontsize=8.3)
    axB.set_ylim(6.0, 15.8)
    axB.set_ylabel("Equilibrium Distance / Radius (Å)")
    axB.set_title("Twin-Tryptophan Cavity Collapse Pulls Helix H3 Inward Toward H2/H1", pad=8)
    axB.legend(loc="upper right", frameon=True, facecolor="white")

    # Panel C
    gs_c = gridspec.GridSpecFromSubplotSpec(2, 1, subplot_spec=gs[1, 0], height_ratios=[2.2, 1.0], hspace=0.08)
    axC1 = fig.add_subplot(gs_c[0])
    axC2 = fig.add_subplot(gs_c[1], sharex=axC1)
    add_panel_label(axC1, "C", x=-0.14, y=1.18)

    res_h = df_rmsf["res_human_NPM1"].to_numpy()
    for lo, hi, lbl, bg in [(242, 257, "H1", "#E0F2FE"), (264, 277, "H2", "#DCFCE7"), (280, 294, "H3 (W288/W290)", "#FEF3C7")]:
        axC1.axvspan(lo, hi, color=bg, alpha=0.55, zorder=0)
        axC2.axvspan(lo, hi, color=bg, alpha=0.55, zorder=0)
        axC1.text(0.5 * (lo + hi), 2.58, lbl, ha="center", va="top", fontsize=7.8, fontweight="bold", color="#334155")

    axC1.fill_between(res_h, df_rmsf["WT_mean_RMSF_A"] - df_rmsf["WT_SEM_RMSF_A"], df_rmsf["WT_mean_RMSF_A"] + df_rmsf["WT_SEM_RMSF_A"], color=C_TEAL, alpha=0.22)
    axC1.plot(res_h, df_rmsf["WT_mean_RMSF_A"], color=C_TEAL, lw=2.0, label="WT (mean ± SEM, n=3)")
    axC1.fill_between(res_h, df_rmsf["W288C_W290A_mean_RMSF_A"] - df_rmsf["W288C_W290A_SEM_RMSF_A"], df_rmsf["W288C_W290A_mean_RMSF_A"] + df_rmsf["W288C_W290A_SEM_RMSF_A"], color=C_CRIMSON, alpha=0.22)
    axC1.plot(res_h, df_rmsf["W288C_W290A_mean_RMSF_A"], color=C_CRIMSON, lw=2.0, label="W288C/W290A (mean ± SEM, n=3)")
    for wres in (288, 290):
        axC1.axvline(wres, color=C_CRIMSON, ls="--", lw=1.0, alpha=0.7)
        axC2.axvline(wres, color=C_CRIMSON, ls="--", lw=1.0, alpha=0.7)
    axC1.set_ylabel("CA RMSF (Å)"); axC1.set_ylim(0.3, 2.78)
    axC1.set_title("Per-Residue Backbone Flexibility Across 2VXD 3HB (Human 241-294)", pad=8)
    axC1.legend(loc="upper left", fontsize=7.6, frameon=True, facecolor="white")
    plt.setp(axC1.get_xticklabels(), visible=False)

    delta_r = df_rmsf["delta_RMSF_mut_minus_WT_A"].to_numpy()
    axC2.bar(res_h, delta_r, width=0.75, color=np.where(delta_r >= 0, C_CRIMSON, C_TEAL), alpha=0.85)
    axC2.axhline(0, color="#0F172A", lw=0.8)
    axC2.set_ylabel("ΔRMSF (Å)"); axC2.set_xlabel("Human NPM1 Residue Number (2VXD res + 240)"); axC2.set_xlim(240, 295)

    # Panel D
    axD = fig.add_subplot(gs[1, 1])
    add_panel_label(axD, "D", x=-0.14, y=1.10)
    wt_l2 = np.concatenate([np.asarray(d["l2_t"])[75:] for d in cache["jobs"].values() if d["condition"] == "WT"])
    wt_h23 = np.concatenate([np.asarray(d["d_h2h3_t"])[75:] for d in cache["jobs"].values() if d["condition"] == "WT"])
    mut_l2 = np.concatenate([np.asarray(d["l2_t"])[75:] for d in cache["jobs"].values() if d["condition"] != "WT"])
    mut_h23 = np.concatenate([np.asarray(d["d_h2h3_t"])[75:] for d in cache["jobs"].values() if d["condition"] != "WT"])

    axD.scatter(wt_l2, wt_h23, s=22, color=C_TEAL, alpha=0.42, edgecolors="none", label="WT Equilibrium Frames (n=228)")
    axD.scatter(mut_l2, mut_h23, s=22, color=C_CRIMSON, alpha=0.42, edgecolors="none", label="W288C/W290A Frames (n=228)")
    axD.scatter(wt_df["latch2_eq_A"], wt_df["d_H2_H3_eq_A"], s=145, marker="*", color=C_TEAL, edgecolor="black", lw=0.9, zorder=7, label="WT Replicate Means (n=3)")
    axD.scatter(mut_df["latch2_eq_A"], mut_df["d_H2_H3_eq_A"], s=145, marker="*", color=C_CRIMSON, edgecolor="black", lw=0.9, zorder=7, label="Mutant Replicate Means (n=3)")

    mx_w, my_w = wt_df["latch2_eq_A"].mean(), wt_df["d_H2_H3_eq_A"].mean()
    mx_m, my_m = mut_df["latch2_eq_A"].mean(), mut_df["d_H2_H3_eq_A"].mean()
    axD.annotate("", xy=(mx_m, my_m), xytext=(mx_w, my_w), arrowprops=dict(arrowstyle="->,head_width=0.4,head_length=0.5", color="#0F172A", lw=2.3), zorder=8)
    axD.annotate("Indole-Core Loss &\nCavity Collapse Shift", xy=(0.5 * (mx_w + mx_m), 0.5 * (my_w + my_m)), xytext=(13.65, 11.22), ha="center",
                 arrowprops=dict(arrowstyle="->", color="#0F172A", lw=1.3), fontsize=7.9, fontweight="bold",
                 bbox=dict(boxstyle="round,pad=0.24", facecolor="white", edgecolor="#0F172A", alpha=0.94))
    axD.set_xlabel("Latch L2 Distance  P22 - W50/A50  (Å)")
    axD.set_ylabel("Inter-Helix H2 - H3 COM Distance  (Å)")
    axD.set_title("2D Conformational Basin Shift: Native 3HB -> Cavity-Collapsed State", pad=8)
    axD.legend(loc="lower right", fontsize=7.5, frameon=True, facecolor="white")

    fig.suptitle("Figure 3 | Explicit-Water MD of 2VXD NPM1 3HB: W288C/W290A Indole-Core Disruption Triggers Reproducible H3 Collapse",
                 fontsize=12.8, fontweight="bold", y=0.995, color="#0F172A")
    save_fig(fig, "Fig3_2VXD_NPM1_3HB_W288C_W290A_HydrophobicCore_Collapse")


# =============================================================================
# FIGURE 4: Suite P14B — 4GQ6 Menin-MLL1
# =============================================================================
def build_fig4() -> None:
    cache = json.loads((OUT_CACHE / "p14b_4gq6_cache.json").read_text(encoding="utf-8"))
    df_md = pd.read_csv(OUT_TABLES / "Table6_P14B_ExplicitWater_MD_AllReplicates.csv")
    df_rmsf = pd.read_csv(OUT_TABLES / "TableS4_4GQ6_Pocket_and_MLL1_PerResidue_RMSF.csv")
    m_md = df_md[df_md["system"] == "4GQ6_Menin_MLL1"]

    fig = plt.figure(figsize=(16.0, 10.8))
    gs = gridspec.GridSpec(2, 2, figure=fig, hspace=0.38, wspace=0.28)
    cond_styles = {"WT": (C_TEAL, "WT"), "M327I": (C_CRIMSON, "M327I (4GQ6 M322I)"), "G331R": (C_PURPLE, "G331R (4GQ6 G326R)")}

    # Panel A
    axA = fig.add_subplot(gs[0, 0])
    add_panel_label(axA, "A", x=-0.14, y=1.10)
    for cond, (col, clbl) in cond_styles.items():
        reps = [d for d in cache["jobs"].values() if d["condition"] == cond]
        t = np.asarray(reps[0]["time_ns"])
        arr = np.asarray([r["l2_t"] for r in reps])
        for r in reps:
            axA.plot(t, r["l2_t"], color=col, lw=1.0, alpha=0.38)
        axA.plot(t, arr.mean(axis=0), color=col, lw=2.4, label=f"{clbl} (eq mean = {arr[:, 75:].mean():.2f} Å)")
    axA.axvspan(7.5, 15.0, color="#F1F5F9", alpha=0.75, zorder=0)
    axA.axvline(7.5, color="#64748B", ls=":", lw=1.0)
    axA.annotate("M327I Tightens Pocket Latch L2\n(-0.56 Å vs WT, block p = 1.7e-5)",
                 xy=(11.5, 13.85), xytext=(1.4, 12.90),
                 arrowprops=dict(arrowstyle="->", color=C_CRIMSON, lw=1.6), fontsize=7.9, fontweight="bold", color=C_CRIMSON,
                 bbox=dict(boxstyle="round,pad=0.24", facecolor="#FEF2F2", edgecolor=C_CRIMSON))
    axA.set_xlim(0, 15.0); axA.set_ylim(12.6, 15.7)
    axA.set_xlabel("Explicit-Water MD Time (ns, ~113,000 atoms, 150 mM KCl)")
    axA.set_ylabel("Pocket Latch L2  A:G326(G331) - B:A11  (Å)")
    axA.set_title("4GQ6 Menin-MLL1: M327I Constricts Revumenib Pocket Latch L2", pad=8)
    axA.legend(loc="upper right", fontsize=7.6, frameon=True, facecolor="white")

    # Panel B
    gs_b = gridspec.GridSpecFromSubplotSpec(2, 2, subplot_spec=gs[0, 1], hspace=0.45, wspace=0.34)
    b_specs = [
        ("pocket_width_322_326_A", "Loop Width A322-A326 (Å)", (5.82, 6.28), "M327I p=0.014*\nG331R p=0.044*"),
        ("latch1_eq_A", "MLL1 Latch L1 A322-B9 (Å)", (14.4, 15.8), "G331R Preserves\nMLL1 Engagement"),
        ("rmsf_region1_A", "Pocket RMSF 315-345 (Å)", (0.42, 0.78), "M327I +15.1%\nPocket Plasticity"),
        ("interface_contacts_8A", "Menin-MLL1 Contacts ≤8Å", (39, 54.5), "G331R Δ=-6.2\n(g=-2.39)"),
    ]
    cond_order, cond_cols = ["WT", "M327I", "G331R"], [C_TEAL, C_CRIMSON, C_PURPLE]
    for idx, (col_nm, ylabel, ylim, badge) in enumerate(b_specs):
        ax = fig.add_subplot(gs_b[idx // 2, idx % 2])
        if idx == 0:
            add_panel_label(ax, "B", x=-0.30, y=1.28)
        means = [m_md[m_md["condition"] == c][col_nm].mean() for c in cond_order]
        ax.bar([0, 1, 2], means, width=0.55, color=cond_cols, alpha=0.82, edgecolor="#0F172A", lw=0.8)
        for ci, c in enumerate(cond_order):
            vals = m_md[m_md["condition"] == c][col_nm].to_numpy()
            ax.scatter([ci - 0.08, ci + 0.08], vals, s=36, color="white", edgecolor="#0F172A", lw=1.0, zorder=6)
        ax.set_xticks([0, 1, 2]); ax.set_xticklabels(cond_order, fontsize=8.0, fontweight="bold")
        ax.set_ylim(*ylim); ax.set_title(ylabel, fontsize=8.5, pad=4)
        ax.text(0.5, 0.94, badge, transform=ax.transAxes, ha="center", va="top", fontsize=7.0, fontweight="bold",
                bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor="#CBD5E1", alpha=0.92))

    # Panel C
    axC = fig.add_subplot(gs[1, 0])
    add_panel_label(axC, "C", x=-0.15, y=1.10)
    subA = df_rmsf[df_rmsf["chain"] == "A"]
    xA = subA["res_canonical"].to_numpy()
    axC.axvspan(320, 350, color="#FEF2F2", alpha=0.55, zorder=0)
    axC.plot(xA, subA["delta_M327I_minus_WT_A"], color=C_CRIMSON, lw=2.0, label="M327I - WT (Elevated Revumenib-Pocket Plasticity)")
    axC.plot(xA, subA["delta_G331R_minus_WT_A"], color=C_PURPLE, lw=1.9, ls="--", label="G331R - WT (Localized Steric Wall Remodeling)")
    axC.axhline(0, color="#0F172A", lw=0.9, ls=":")
    axC.axvline(327, color=C_CRIMSON, lw=1.1, ls=":")
    axC.axvline(331, color=C_PURPLE, lw=1.1, ls=":")
    axC.text(326.5, 0.28, "M327I", ha="right", va="top", fontsize=7.8, fontweight="bold", color=C_CRIMSON, rotation=90)
    axC.text(332.0, 0.28, "G331R", ha="left", va="top", fontsize=7.8, fontweight="bold", color=C_PURPLE, rotation=90)
    axC.set_xlim(280, 350); axC.set_ylim(-0.16, 0.31)
    axC.set_xlabel("Canonical Human Menin Residue Number (4GQ6 Chain A + 5)")
    axC.set_ylabel("Differential CA Flexibility  ΔRMSF  (Å)")
    axC.set_title("Per-Residue ΔRMSF Across the Menin-MLL1 / Revumenib Pocket", pad=8)
    axC.legend(loc="upper left", fontsize=7.6, frameon=True, facecolor="white")

    # Panel D
    axD = fig.add_subplot(gs[1, 1])
    add_panel_label(axD, "D", x=-0.16, y=1.10)
    for cond, (col, clbl) in cond_styles.items():
        reps = [d for d in cache["jobs"].values() if d["condition"] == cond]
        l2_all = np.concatenate([np.asarray(r["l2_t"])[75:] for r in reps])
        w_all = np.concatenate([np.asarray(r["d_322_326_t"])[75:] for r in reps])
        axD.scatter(l2_all, w_all, s=22, color=col, alpha=0.40, edgecolors="none", label=f"{clbl} eq frames")
        axD.scatter([np.mean(np.asarray(r["l2_t"])[75:]) for r in reps], [np.mean(np.asarray(r["d_322_326_t"])[75:]) for r in reps],
                    s=155, marker="*", color=col, edgecolor="black", lw=0.9, zorder=7)
    axD.annotate("M327I Basin:\nTightened L2 & Constricted\nM327-G331 Loop", xy=(13.85, 5.978), xytext=(13.05, 5.75),
                 arrowprops=dict(arrowstyle="->", color=C_CRIMSON, lw=1.5), fontsize=7.6, fontweight="bold", color=C_CRIMSON,
                 bbox=dict(boxstyle="round,pad=0.22", facecolor="#FEF2F2", edgecolor=C_CRIMSON))
    axD.annotate("G331R Basin:\nPreserves L2/L1 MLL1\nEngagement; Arg331 Clashes\nRevumenib Sub-Pocket", xy=(14.26, 6.031), xytext=(14.32, 5.75),
                 arrowprops=dict(arrowstyle="->", color=C_PURPLE, lw=1.5), fontsize=7.5, fontweight="bold", color=C_PURPLE,
                 bbox=dict(boxstyle="round,pad=0.22", facecolor="#F5F3FF", edgecolor=C_PURPLE))
    axD.set_xlim(12.95, 15.25); axD.set_ylim(5.68, 6.46)
    axD.set_xlabel("Pocket Latch L2 Distance  A:G326(G331) - B:A11  (Å)")
    axD.set_ylabel("Loop Width  A:M322(M327) - A:G326  (Å)")
    axD.set_title("Divergent Clinical Revumenib-Resistance Basins (M327I vs G331R)", pad=8)
    axD.legend(loc="upper left", fontsize=7.5, frameon=True, facecolor="white")

    fig.suptitle("Figure 4 | Explicit-Water MD of 4GQ6 Menin-MLL1: M327I Tightens & Remodels the Revumenib Pocket While G331R Preserves MLL1 Binding",
                 fontsize=12.4, fontweight="bold", y=0.995, color="#0F172A")
    save_fig(fig, "Fig4_4GQ6_Menin_MLL1_Revumenib_Resistance_Dynamics")


# =============================================================================
# FIGURE 5: Suite P14C — Oncology Drug-Sponge & IMAT_MOD1 Escape
# =============================================================================
def build_fig5() -> None:
    profiles = json.loads((OUT_CACHE / "p14_cg_profiles.json").read_text(encoding="utf-8"))
    blocks = json.loads((OUT_CACHE / "p14_cg_blocks.json").read_text(encoding="utf-8"))
    df_d = pd.read_csv(OUT_TABLES / "Table4_P14C_Oncology_DrugSponge_and_IMAT_MOD1_Escape.csv")

    fig = plt.figure(figsize=(16.2, 11.0))
    gs = gridspec.GridSpec(2, 2, figure=fig, hspace=0.38, wspace=0.28)

    # Panel A
    gs_a = gridspec.GridSpecFromSubplotSpec(2, 2, subplot_spec=gs[0, 0], hspace=0.40, wspace=0.26)
    p5_specs = [
        ("P14C_02_DrugPart_Imatinib_Cat2_in_NPM1c", "Imatinib_Cat2", "Imatinib (+2): TRAPPED", "r=+0.851 | f40=0.522 | Kp_scaf=2.03", C_CRIMSON),
        ("P14C_03_DrugPart_IMAT_MOD1_Neutral_in_NPM1c", "IMAT_MOD1_Neutral", "IMAT_MOD1 (0): ESCAPED!", "r=-0.452 | f40=0.366 | Kp_scaf=0.84", C_TEAL),
        ("P14C_01_DrugPart_Venetoclax_Cat1_in_NPM1c", "Venetoclax_Cat1", "Venetoclax (+1): #1 Box Kp", "r=+0.620 | f40=0.457 | Kp=1.42", C_PURPLE),
        ("P14C_05_DrugPart_Revumenib_Cat1_in_NPM1c", "Revumenib_Cat1", "Revumenib (+1): Enriched", "r=+0.428 | f40=0.437 | Kp=1.22", C_BLUE),
    ]
    for idx, (jid, dsp, title, badge, dcol) in enumerate(p5_specs):
        ax = fig.add_subplot(gs_a[idx // 2, idx % 2])
        if idx == 0:
            add_panel_label(ax, "A", x=-0.28, y=1.24)
        d = profiles[jid]
        z = np.asarray(d["z_centers"])
        scaf = np.asarray(d["mean_profiles"]["NPM1c_W288fs"])
        drg, drg_s = np.asarray(d["mean_profiles"][dsp]), np.asarray(d["sem_profiles"][dsp])
        ax2 = ax.twinx()
        ax2.fill_between(z, 0, scaf, color="#CBD5E1", alpha=0.45, zorder=0)
        ax2.set_ylim(0, 215); ax2.set_yticks([])
        ax2.spines["right"].set_visible(False); ax2.spines["top"].set_visible(False)
        ax.fill_between(z, drg - drg_s, drg + drg_s, color=dcol, alpha=0.25, zorder=3)
        ax.plot(z, drg, color=dcol, lw=2.1, zorder=4)
        ax.set_title(title, fontsize=8.5, pad=4, color=dcol if "ESCAPED" in title or "TRAPPED" in title else "#0F172A")
        ax.text(0.5, 0.91, badge, transform=ax.transAxes, ha="center", va="top", fontsize=6.8, fontweight="bold",
                bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor=dcol, alpha=0.94))
        ax.set_xlim(-46, 46); ax.set_ylim(0, max(4.7, float(np.max(drg)) * 1.34))
        if idx >= 2:
            ax.set_xlabel("Axial z (nm)", fontsize=8.3)
        if idx % 2 == 0:
            ax.set_ylabel("Drug (mg/mL)", fontsize=8.3)

    # Panel B
    axB = fig.add_subplot(gs[0, 1])
    add_panel_label(axB, "B", x=-0.14, y=1.10)
    order = ["Venetoclax_Cat1", "Imatinib_Cat2", "Revumenib_Cat1", "Cromolyn_Dianion", "Doxorubicin_Cat1", "IMAT_MOD1_Neutral"]
    short = ["Venetoclax\n(+1)", "Imatinib\n(+2)", "Revumenib\n(+1)", "Cromolyn\n(-2)", "Doxorubicin\n(+1)", "IMAT_MOD1\n(0, Design)"]
    sub = df_d.set_index("drug").loc[order].reset_index()
    x = np.arange(len(order)); w = 0.34
    c_bars = [C_PURPLE, C_CRIMSON, C_BLUE, C_AMBER, C_PINK, C_TEAL]

    axB.bar(x - w / 2, sub["Kp"], width=w, yerr=sub["Kp_SEM"], capsize=3.5, color=c_bars, alpha=0.88, edgecolor="#0F172A", lw=0.8, label="Box-Center Kp (±SEM)")
    axB.bar(x + w / 2, sub["Kp_scaf_masked"], width=w, yerr=sub["Kp_scaf_masked_SEM"], capsize=3.5, color=c_bars, alpha=0.45, hatch="//", edgecolor="#0F172A", lw=0.8, label="Scaffold-Masked Kp_scaf (±SEM)")
    axB.axhline(1.0, color="#0F172A", ls="--", lw=1.1, label="Kp = 1.0 (Uniform)")

    for i, r in sub.iterrows():
        axB.text(x[i] - w / 2, r["Kp"] + r["Kp_SEM"] + 0.05, f"{r['Kp']:.2f}", ha="center", va="bottom", fontsize=7.3, fontweight="bold")
        axB.text(x[i] + w / 2, r["Kp_scaf_masked"] + r["Kp_scaf_masked_SEM"] + 0.05, f"{r['Kp_scaf_masked']:.2f}", ha="center", va="bottom", fontsize=7.3, color="#334155")

    axB.plot([1 + w / 2, 1 + w / 2, 5 + w / 2, 5 + w / 2], [2.42, 2.54, 2.54, 2.42], color=C_CRIMSON, lw=1.3)
    axB.text(3.0 + w / 2, 2.58, "IMAT_MOD1 Escape: 2.41x Kp_scaf Drop (p=0.0037, g=3.15)\nf_core40: 0.522 -> 0.366 (p=0.0018)",
             ha="center", va="bottom", fontsize=7.4, fontweight="bold", color=C_CRIMSON)

    axB.set_xticks(x); axB.set_xticklabels(short, fontsize=8.2)
    axB.set_ylim(0, 3.35)
    axB.set_ylabel("Partition Coefficient  Kp  (Dense / Dilute)")
    axB.set_title("Oncology Drug Partitioning in NPM1c+/KMT2A C-Bodies (Suite P14C)", pad=8)
    axB.legend(loc="upper center", ncol=3, fontsize=7.1, frameon=True, facecolor="white", framealpha=0.95)

    # Panel C
    axC = fig.add_subplot(gs[1, 0])
    add_panel_label(axC, "C", x=-0.16, y=1.10)
    q_dict = {"Venetoclax_Cat1": "+1", "Imatinib_Cat2": "+2", "IMAT_MOD1_Neutral": "0", "Doxorubicin_Cat1": "+1", "Revumenib_Cat1": "+1", "Cromolyn_Dianion": "-2"}
    mw_dict = {"Venetoclax_Cat1": 868, "Imatinib_Cat2": 494, "IMAT_MOD1_Neutral": 495, "Doxorubicin_Cat1": 544, "Revumenib_Cat1": 631, "Cromolyn_Dianion": 468}
    col_dict = {"Venetoclax_Cat1": C_PURPLE, "Imatinib_Cat2": C_CRIMSON, "IMAT_MOD1_Neutral": C_TEAL, "Doxorubicin_Cat1": C_PINK, "Revumenib_Cat1": C_BLUE, "Cromolyn_Dianion": C_AMBER}

    axC.axvspan(0.0, 1.05, ymin=0.0, ymax=0.68, color="#FEF2F2", alpha=0.45, zorder=0)
    axC.axvspan(-0.70, 0.0, ymin=0.68, ymax=1.0, color="#CCFBF1", alpha=0.45, zorder=0)
    axC.axhline(0.0, color="#64748B", ls="--", lw=1.0)
    axC.axvline(0.0, color="#64748B", ls="--", lw=1.0)

    label_pos = {
        "IMAT_MOD1_Neutral": (-0.28, 0.14),
        "Doxorubicin_Cat1": (0.28, 0.08),
        "Cromolyn_Dianion": (0.64, -0.01),
        "Revumenib_Cat1": (0.48, -0.25),
        "Venetoclax_Cat1": (0.83, -0.14),
        "Imatinib_Cat2": (0.58, -0.45),
    }
    for _, r in df_d.iterrows():
        nm = r["drug"]
        rx, ry = r["r_drug_vs_NPM1c"], r["dG_scaf_kcal_mol"]
        axC.scatter(rx, ry, s=mw_dict[nm] * 0.30, color=col_dict[nm], edgecolor="black", lw=1.1, zorder=5)
        lbl_clean = nm.replace("_Cat1", "").replace("_Cat2", "").replace("_Neutral", "").replace("_Dianion", "")
        tx, ty = label_pos[nm]
        axC.annotate(f"{lbl_clean} ({q_dict[nm]})\nf40={r['f_core40']:.3f}", xy=(rx, ry), xytext=(tx, ty),
                     arrowprops=dict(arrowstyle="-", color=col_dict[nm], lw=0.9, alpha=0.8),
                     fontsize=7.6, fontweight="bold", color=col_dict[nm], ha="center")

    r_im = df_d.loc[df_d["drug"] == "Imatinib_Cat2"].iloc[0]
    r_m1 = df_d.loc[df_d["drug"] == "IMAT_MOD1_Neutral"].iloc[0]
    axC.annotate("", xy=(r_m1["r_drug_vs_NPM1c"] + 0.05, r_m1["dG_scaf_kcal_mol"] - 0.02),
                 xytext=(r_im["r_drug_vs_NPM1c"] - 0.05, r_im["dG_scaf_kcal_mol"] + 0.02),
                 arrowprops=dict(arrowstyle="->,head_width=0.45,head_length=0.55", color="#0F172A", lw=2.3, ls="--"))
    axC.annotate("Morpholine Bioisostere\nRedesign (Q: +2 -> 0)\nΔr = -1.30 | ΔΔG = +0.54 kcal/mol\n(p = 1.7e-4)",
                 xy=(0.14, -0.14), xytext=(-0.34, -0.35), ha="center", va="center",
                 arrowprops=dict(arrowstyle="->", color="#0F172A", lw=1.4),
                 fontsize=7.5, fontweight="bold", color="#0F172A",
                 bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor="#0F172A", alpha=0.95))

    axC.text(0.98, -0.54, "SPONGE-TRAPPED (ΔG < 0, r > 0)", ha="right", va="bottom", fontsize=7.8, fontweight="bold", color=C_CRIMSON)
    axC.text(-0.66, 0.24, "SPONGE-ESCAPED\n(ΔG > 0, r < 0)", ha="left", va="top", fontsize=7.8, fontweight="bold", color=C_TEAL)
    axC.set_xlim(-0.70, 1.02); axC.set_ylim(-0.56, 0.26)
    axC.set_xlabel("Spatial Correlation with NPM1c+ Scaffold  r(Drug, NPM1c)")
    axC.set_ylabel("Transfer Free Energy  ΔG_scaf  (kcal/mol)")
    axC.set_title("Thermodynamic & Spatial Inversion: Imatinib (+2) -> IMAT_MOD1 (0)", pad=8)

    # Panel D
    axD = fig.add_subplot(gs[1, 1])
    add_panel_label(axD, "D", x=-0.16, y=1.10)
    y_pos = np.arange(len(order))
    f40_m, f40_s = sub["f_core40"].to_numpy(), sub["f_core40_SEM"].to_numpy()
    axD.barh(y_pos, f40_m, xerr=f40_s, height=0.54, capsize=4, color=c_bars, alpha=0.84, edgecolor="#0F172A", lw=0.8)
    for i, nm in enumerate(order):
        jid = sub.loc[i, "job_id"]
        bvals = blocks[jid][nm]["f_core40"]
        axD.scatter(bvals, np.full(len(bvals), y_pos[i]) + np.linspace(-0.14, 0.14, len(bvals)), s=24, color="white", edgecolor="#0F172A", lw=0.8, zorder=6)
        x_txt = max(max(bvals), f40_m[i] + f40_s[i]) + 0.015
        axD.text(x_txt, y_pos[i], f"{f40_m[i]:.3f}  (KMT2A Kp={sub.loc[i, 'Kp_KMT2A_coscaffold']:,.0f})", va="center", ha="left", fontsize=7.5, fontweight="bold")
    axD.axvline(0.400, color="#0F172A", ls="--", lw=1.2)
    axD.text(0.404, 5.55, "Uniform = 0.400", ha="left", va="bottom", fontsize=7.7, fontweight="bold", color="#334155")
    axD.set_yticks(y_pos); axD.set_yticklabels([s.replace("\n", " ") for s in short], fontsize=8.3); axD.invert_yaxis()
    axD.set_xlim(0.28, 0.78)
    axD.set_xlabel("Central-40% Drug Fraction  f_core40  (5 Independent Blocks)")
    axD.set_title("Central-40% Drug Trapping & Co-Scaffold Integrity Audit", pad=8)

    fig.suptitle("Figure 5 | Oncology Drug-Sponge Partitioning in NPM1c+/KMT2A C-Bodies & Rational Morpholine Bioisostere Escape (IMAT_MOD1)",
                 fontsize=12.5, fontweight="bold", y=0.995, color="#0F172A")
    save_fig(fig, "Fig5_P14C_Oncology_DrugSponge_and_IMAT_MOD1_Escape")


# =============================================================================
# FIGURE 6: Cross-Atlas Drug-Charge Grammar & Clinical Translation
# =============================================================================
def build_fig6() -> None:
    df_cross = pd.read_csv(OUT_TABLES / "Table5_CrossAtlas_DrugCharge_Partitioning_P10_P12_P13_P14.csv")
    df_fda = pd.read_csv(FDA_60_CSV) if FDA_60_CSV.exists() else None

    fig = plt.figure(figsize=(16.2, 10.8))
    gs = gridspec.GridSpec(2, 2, figure=fig, hspace=0.38, wspace=0.28)

    # Panel A
    axA = fig.add_subplot(gs[0, 0])
    add_panel_label(axA, "A", x=-0.14, y=1.10)
    atlas_styles = [
        ("Sim_P10_v2: NLRP3 Inflammasome", C_AMBER, "s", "Sim_P10: Polybasic NLRP3 (+) [Anion-Selective]"),
        ("Sim_P12: cGAS + dsDNA", C_BLUE, "^", "Sim_P12: Polyanionic cGAS+dsDNA (-) [Cation-Selective]"),
        ("Sim_P14: NPM1c+ + KMT2A AML C-Body", C_PURPLE, "o", "Sim_P14: Polyampholyte NPM1c+/KMT2A"),
    ]
    for aname, col, mk, lbl in atlas_styles:
        sub = df_cross[(df_cross["atlas"] == aname) & (df_cross["drug_charge_Q"] >= -2.5)].sort_values("drug_charge_Q")
        q_grp = sub.groupby("drug_charge_Q")["Kp"].mean().reset_index()
        axA.plot(q_grp["drug_charge_Q"], q_grp["Kp"], color=col, lw=2.2, alpha=0.82)
        axA.errorbar(sub["drug_charge_Q"] + (0.06 if "P14" in aname else (-0.06 if "P10" in aname else 0.0)),
                     sub["Kp"], yerr=sub["Kp_SEM"], fmt=mk, color=col, markersize=7.5, markeredgecolor="black", lw=1.0, capsize=3, label=lbl, zorder=5)

    axA.annotate("HCQ (+1)\ncGAS Kp=2.19", xy=(1.02, 2.187), xytext=(1.32, 2.14),
                 arrowprops=dict(arrowstyle="->", color=C_BLUE, lw=1.2), fontsize=7.6, fontweight="bold", color=C_BLUE)
    axA.annotate("Cromolyn (-2)\nNLRP3 Kp=1.93", xy=(-2.06, 1.926), xytext=(-1.60, 2.02),
                 arrowprops=dict(arrowstyle="->", color=C_AMBER, lw=1.2), fontsize=7.6, fontweight="bold", color="#B45309")
    axA.annotate("Cromolyn (-2)\ncGAS Kp=0.57", xy=(-2.0, 0.571), xytext=(-1.40, 0.44),
                 arrowprops=dict(arrowstyle="->", color=C_BLUE, lw=1.2), fontsize=7.6, fontweight="bold", color=C_BLUE)
    axA.annotate("IMAT_MOD1 (0)\nKp=0.90 (Escaped!)", xy=(0.06, 0.900), xytext=(0.15, 0.46),
                 arrowprops=dict(arrowstyle="->", color=C_TEAL, lw=1.3), fontsize=7.6, fontweight="bold", color=C_TEAL)
    axA.annotate("Venetoclax (+1)\nNPM1c Kp=1.42", xy=(1.06, 1.418), xytext=(1.32, 1.58),
                 arrowprops=dict(arrowstyle="->", color=C_PURPLE, lw=1.2), fontsize=7.6, fontweight="bold", color=C_PURPLE)
    axA.annotate("Imatinib (+2)\nKp_scaf=2.03\n(box Kp=1.17)", xy=(2.06, 1.169), xytext=(1.55, 0.65), ha="center",
                 arrowprops=dict(arrowstyle="->", color=C_CRIMSON, lw=1.2), fontsize=7.4, fontweight="bold", color=C_CRIMSON)

    axA.axhline(1.0, color="#64748B", ls="--", lw=1.0)
    axA.axvline(0.0, color="#CBD5E1", ls=":", lw=1.0)
    axA.set_xlim(-2.45, 2.50); axA.set_ylim(0.34, 2.75)
    axA.set_xticks([-2, -1, 0, 1, 2])
    axA.set_xticklabels(["-2\n(Dianion)", "-1\n(Anion)", "0\n(Neutral)", "+1\n(Cation)", "+2\n(Dication)"])
    axA.set_xlabel("Small-Molecule Formal Charge at pH 7.4  (Q)")
    axA.set_ylabel("Condensate Partition Coefficient  (Kp)")
    axA.set_title("Cross-Condensate Donnan Selectivity Grammar (P10 / P12 / P14)", pad=8)
    axA.legend(loc="upper center", fontsize=7.2, frameon=True, facecolor="white", framealpha=0.95)

    # Panel B
    axB = fig.add_subplot(gs[0, 1])
    add_panel_label(axB, "B", x=-0.14, y=1.10)
    crom_data = [
        ("Sim_P10:\nNLRP3 (+)", 1.926, 0.267, C_AMBER),
        ("Sim_P14:\nNPM1c+/KMT2A\n(Polyampholyte)", 1.174, 0.140, C_PURPLE),
        ("Sim_P13:\nTau+RNA\n(Mixed)", 1.004, 0.085, C_SLATE),
        ("Sim_P12:\ncGAS+dsDNA (-)", 0.571, 0.079, C_BLUE),
    ]
    neut_data = [
        ("Colchicine (0)", 0.910, 0.170),
        ("IMAT_MOD1 (0)", 0.900, 0.078),
        ("EGCG (0)", 0.907, 0.049),
        ("H151/RU521 (0)", 1.018, 0.090),
    ]
    x = np.arange(4); w = 0.36
    axB.bar(x - w / 2, [c[1] for c in crom_data], width=w, yerr=[c[2] for c in crom_data], capsize=4,
            color=[c[3] for c in crom_data], edgecolor="#0F172A", lw=0.8, label="Cromolyn Dianion (Q = -2)")
    axB.bar(x + w / 2, [n[1] for n in neut_data], width=w, yerr=[n[2] for n in neut_data], capsize=4,
            color="#94A3B8", alpha=0.75, hatch="//", edgecolor="#0F172A", lw=0.8, label="Matched Neutral Control (Q = 0)")
    axB.axhline(1.0, color="#0F172A", ls="--", lw=1.0)
    for i in range(4):
        axB.text(x[i] - w / 2, crom_data[i][1] + crom_data[i][2] + 0.05, f"{crom_data[i][1]:.2f}", ha="center", va="bottom", fontsize=8.0, fontweight="bold", color=crom_data[i][3])
        axB.text(x[i] + w / 2, neut_data[i][1] + neut_data[i][2] + 0.05, f"{neut_data[i][1]:.2f}", ha="center", va="bottom", fontsize=7.8, color="#334155")
    axB.annotate("3.37x Charge-Polarity Flip\n(1.93 -> 0.57)!\nNPM1c+ = 1.17 via KMT2A (+39)",
                 xy=(3 - w / 2, 0.72), xytext=(1.55, 1.72),
                 arrowprops=dict(arrowstyle="->", color=C_CRIMSON, lw=1.6, connectionstyle="arc3,rad=-0.18"),
                 fontsize=7.7, fontweight="bold", color=C_CRIMSON,
                 bbox=dict(boxstyle="round,pad=0.24", facecolor="#FEF2F2", edgecolor=C_CRIMSON))
    axB.set_xticks(x); axB.set_xticklabels([c[0] for c in crom_data], fontsize=8.2)
    axB.set_ylim(0, 2.48)
    axB.set_ylabel("Partition Coefficient  (Kp)")
    axB.set_title("Cromolyn (-2) Polarity Sensor vs Neutral Controls Across 4 Atlases", pad=8)
    axB.legend(loc="upper right", fontsize=7.7, frameon=True, facecolor="white")

    # Panel C
    axC = fig.add_subplot(gs[1, 0])
    add_panel_label(axC, "C", x=-0.14, y=1.10)
    if df_fda is not None:
        q_vals = df_fda["Q_pH74"].to_numpy()
        c_map = np.where(q_vals > 0, C_CRIMSON, np.where(q_vals < 0, C_BLUE, C_TEAL))
        axC.scatter(df_fda["log10_Kp_ArgRich"], df_fda["log10_Kp_AcidicRNA"], c=c_map, s=42, alpha=0.55, edgecolors="#334155", lw=0.5)
        spot = ["Venetoclax", "Imatinib", "Doxorubicin", "Cromolyn", "Tamoxifen", "Zatolmilast*", "Roflumilast", "Hydroxychloroquine"]
        offs = {
            "Imatinib": (8, -4), "Venetoclax": (-66, 4), "Doxorubicin": (8, -10),
            "Cromolyn": (-56, 10), "Zatolmilast": (-68, -12), "Tamoxifen": (7, -2),
            "Roflumilast": (7, -2), "Hydroxychloroquine": (8, -4)
        }
        for _, r in df_fda[df_fda["Drug"].isin(spot)].iterrows():
            nm = r["Drug"].replace("*", "")
            is_p14 = nm in ("Venetoclax", "Imatinib", "Doxorubicin", "Cromolyn")
            axC.scatter([r["log10_Kp_ArgRich"]], [r["log10_Kp_AcidicRNA"]],
                        s=135 if is_p14 else 82, marker="*" if is_p14 else "D",
                        color=C_PURPLE if is_p14 else C_SLATE, edgecolor="black", lw=0.9, zorder=7)
            ox, oy = offs.get(nm, (6, 4))
            axC.annotate(nm, (r["log10_Kp_ArgRich"], r["log10_Kp_AcidicRNA"]), xytext=(ox, oy), textcoords="offset points",
                         fontsize=7.7, fontweight="bold" if is_p14 else "normal", color=C_PURPLE if is_p14 else "#334155")
        axC.scatter([1.12], [1.12], s=145, marker="*", color=C_TEAL, edgecolor="black", lw=0.9, zorder=8)
        axC.annotate("IMAT_MOD1 (Q=0)\n~13x Acidic Escape", xy=(1.12, 1.12), xytext=(1.35, 1.50),
                     arrowprops=dict(arrowstyle="->", color=C_TEAL, lw=1.4), fontsize=7.7, fontweight="bold", color=C_TEAL)
        axC.annotate("", xy=(1.08, 1.16), xytext=(0.08, 2.20),
                     arrowprops=dict(arrowstyle="->,head_width=0.35,head_length=0.45", color=C_TEAL, lw=2.0, ls="--"))
    axC.plot([-0.7, 2.6], [-0.7, 2.6], color="#94A3B8", ls=":", lw=1.0)
    axC.set_xlim(-0.7, 2.65); axC.set_ylim(-0.85, 2.55)
    axC.set_xlabel("Predicted Arg-Rich Condensate  log10(Kp, Arg-Rich)")
    axC.set_ylabel("Predicted Acidic/RNA  log10(Kp, Acidic)")
    axC.set_title("60 FDA Drugs Atlas: Sim_P14 Validates Acidic-Sponge Axis", pad=8)
    handles_c = [
        plt.Line2D([], [], marker="o", color="w", markerfacecolor=C_CRIMSON, markersize=7, label="Cationic Drugs (Q > 0)"),
        plt.Line2D([], [], marker="o", color="w", markerfacecolor=C_BLUE, markersize=7, label="Anionic Drugs (Q < 0)"),
        plt.Line2D([], [], marker="o", color="w", markerfacecolor=C_TEAL, markersize=7, label="Neutral Drugs (Q = 0)"),
        plt.Line2D([], [], marker="*", color="w", markerfacecolor=C_PURPLE, markeredgecolor="black", markersize=11, label="Sim_P14 Simulated Probes"),
    ]
    axC.legend(handles=handles_c, loc="lower right", fontsize=7.2, frameon=True, facecolor="white")

    # Panel D
    axD = fig.add_subplot(gs[1, 1])
    add_panel_label(axD, "D", x=-0.06, y=1.10)
    axD.axis("off")
    axD.set_xlim(0, 10.6); axD.set_ylim(0, 10.2)

    boxes = [
        (0.2, 7.75, 10.2, 2.05, "#FEF3C7", "#D97706", "1. Atomistic Trigger (2VXD Explicit MD, n=3)",
         "W288C/W290A deletes Trp indole core -> Latch L2 collapses (-0.84 Å, g=-2.07)\n& H2-H3 caves inward (-0.33 Å, p=0.0048) -> unfolds C-terminal 3HB shield."),
        (0.2, 5.20, 10.2, 2.05, "#F3E8FF", "#6D28D9", "2. Mesoscale C-Body Ignition (Suite P14A CG, 18 Jobs)",
         "Exposed NPM1c+ (-97.5/pentamer) co-condenses KMT2A (+39.1): Kp=3,947 (r=+0.987).\nAcidicNull EVICTS KMT2A (Kp=0.93, r=-0.950); NES4A retains it (Kp=2,069)."),
        (0.2, 2.65, 10.2, 2.05, "#CCFBF1", "#0D9488", "3. Oncology Drug-Sponge & Redesign (Suite P14C, 6 Jobs)",
         "Venetoclax (+1, Kp=1.42), Revumenib (+1, Kp=1.22), Imatinib (+2, Kp_scaf=2.03, r=+0.85)\nenrich in C-bodies. Neutral IMAT_MOD1 (Q=0) ESCAPES (Kp_scaf=0.84, r=-0.45, p=0.0037)!"),
        (0.2, 0.10, 10.2, 2.05, "#FEE2E2", "#DC2626", "4. Clinical Revumenib Resistance (4GQ6 Explicit MD, n=2)",
         "M327I constricts pocket loop (-0.17 Å, p=0.014) & Latch L2 (-0.56 Å, p=1.7e-5) (+15% RMSF);\nG331R projects Arg331 wall while preserving MLL1 engagement (L1=15.25 Å)."),
    ]
    for bx, by, bw, bh, fc, ec, title, body in boxes:
        rect = mpatches.FancyBboxPatch((bx, by), bw, bh, boxstyle="round,pad=0.14", facecolor=fc, edgecolor=ec, lw=1.6)
        axD.add_patch(rect)
        axD.text(bx + 0.24, by + bh - 0.26, title, fontsize=8.6, fontweight="bold", color="#0F172A", va="top")
        axD.text(bx + 0.24, by + bh - 0.80, body, fontsize=7.4, color="#1E293B", va="top", linespacing=1.35)
    for ay in [7.70, 5.15, 2.60]:
        axD.annotate("", xy=(5.3, ay - 0.40), xytext=(5.3, ay),
                     arrowprops=dict(arrowstyle="->,head_width=0.35,head_length=0.35", color="#334155", lw=1.8))
    axD.set_title("Multi-Scale Mechanistic Synthesis: Trp288fs Unfolding to Drug Escape", pad=8)

    fig.suptitle("Figure 6 | Cross-Condensate Drug-Charge Selectivity Atlas (NLRP3 / cGAS / Tau / NPM1c+) & Translational Blueprint",
                 fontsize=12.5, fontweight="bold", y=0.995, color="#0F172A")
    save_fig(fig, "Fig6_CrossAtlas_DrugCharge_Grammar_NLRP3_cGAS_NPM1c_and_Clinical_Translation")


def main() -> None:
    print("[Sim_P14 Figures] Regenerating polished 350-DPI figures (CPU-only)...")
    build_fig1(); build_fig2(); build_fig3(); build_fig4(); build_fig5(); build_fig6()
    print("[Sim_P14 Figures] ALL 6 POLISHED FIGURES COMPLETE!")


if __name__ == "__main__":
    main()
