#!/usr/bin/env python3
"""
Generate Publication-Grade 350-DPI Figures 1-3 (PNG + Vector PDF) for Sim_P21.
Strictly CPU-only: CUDA_VISIBLE_DEVICES="" enforced before imports.
"""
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

OUT_ROOT = Path(r"Z:\Matt\Sim_P21_FUS_G3BP1_Analysis_Results")
OUT_CACHE = OUT_ROOT / "cache"
OUT_TABLES = OUT_ROOT / "tables"
OUT_FIGS = OUT_ROOT / "figures"
OUT_FIGS.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "DejaVu Sans", "Helvetica"],
    "font.size": 9.2,
    "axes.titlesize": 10.2,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.2,
    "axes.labelweight": "bold",
    "xtick.labelsize": 8.2,
    "ytick.labelsize": 8.2,
    "legend.fontsize": 7.6,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.linewidth": 1.0,
    "xtick.major.width": 0.9,
    "ytick.major.width": 0.9,
    "savefig.dpi": 350,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

PAL = {
    "navy": "#1B365D",
    "blue": "#0072B2",
    "sky": "#56B4E9",
    "teal": "#009E73",
    "orange": "#E69F00",
    "vermilion": "#D55E00",
    "red": "#C0392B",
    "purple": "#7D3C98",
    "magenta": "#CC79A7",
    "gray": "#6C757D",
    "lightgray": "#DEE2E6",
    "dark": "#212529",
}


def add_panel_label(ax, label, x=-0.13, y=1.07):
    ax.text(x, y, label, transform=ax.transAxes, fontsize=13, fontweight="bold",
            va="top", ha="left", color=PAL["dark"])


def smooth_periodic(y, k=3):
    if k <= 1:
        return y
    pad = k // 2
    yp = np.concatenate([y[-pad:], y, y[:pad]])
    return np.convolve(yp, np.ones(k) / k, mode="valid")


def load_all():
    ext = np.load(OUT_CACHE / "p21_extracted_cache.npz", allow_pickle=True)
    deep = np.load(OUT_CACHE / "p21_deep_cache.npz", allow_pickle=True)
    prof = np.load(OUT_CACHE / "p21_cg_profiles.npz")
    cg_by_id = {r["job_id"]: r for r in json.loads(str(ext["cg_json"]))}
    t2 = pd.read_csv(OUT_TABLES / "Table2_FUS_ALS_Mutations_RtoK_and_KapB2_RNA_Rescue_Stats.csv")
    t3 = pd.read_csv(OUT_TABLES / "Table3_G3BP1_StressGranule_RNA_Phospho_Lipoamide_and_Ionic_Stats.csv")
    t4 = pd.read_csv(OUT_TABLES / "Table4_P21C_Drug_Partitioning_Core_vs_Interface_Donnan_DeltaG.csv")
    return cg_by_id, deep, prof, t2, t3, t4


# =====================================================================
# FIGURE 1: FUS ALS Type 6, 4000x R->K Cation-pi Grammar & KapB2 Rescue
# =====================================================================
def make_fig1(cg_by_id, deep, prof, t2):
    fig = plt.figure(figsize=(16.2, 10.4))
    gs = gridspec.GridSpec(2, 3, figure=fig, hspace=0.40, wspace=0.31,
                           left=0.055, right=0.98, top=0.905, bottom=0.075)

    fig.suptitle(
        "Sim_P21 Discovery 1: FUS 4,023x Tyr–Arg Cation-pi Grammar, Juvenile ALS6 P525L Core Loosening & KapB2 Acidic Rescue",
        fontsize=13.2, fontweight="bold", y=0.972, color=PAL["navy"]
    )
    fig.text(
        0.5, 0.938,
        "CALVADOS-2 Exact-Debye CG (310.15 K, pH 7.4, 150 mM, $\\lambda_D = 0.7785$ nm, 30 ns) | 25x R->K collapses phase separation; KapB2 H8 loop eliminates P525L leakage & neutralizes +9.8 mV Donnan potential",
        ha="center", fontsize=9.0, color="#495057", style="italic"
    )

    # Panel A: FUS WT, R521C, P525L, R->K z-profiles
    axA = fig.add_subplot(gs[0, 0])
    add_panel_label(axA, "A")
    axA.axvspan(-7.36, 7.36, color="#E9ECEF", alpha=0.65, zorder=0, label="Core window (|z|<=7.4 nm)")
    for jid, sp, lbl, col, ls, lw in [
        ("P21A_01_FUS_WT_slab", "FUS_WT", "FUS WT ($c_{dense}$=288.5, $c_{dil}$=0.00)", PAL["navy"], "-", 2.3),
        ("P21A_03_FUS_ALS_R521C_slab", "FUS_R521C", "FUS R521C ($c_{dense}$=288.7, $c_{dil}$=0.00)", PAL["blue"], "--", 2.0),
        ("P21A_05_FUS_ALS_P525L_slab", "FUS_P525L", "FUS P525L ($c_{dense}$=266.0*, $c_{dil}$=1.58)", PAL["orange"], "-", 2.2),
        ("P21A_07_FUS_RGG_RtoK_KillSwitch_slab", "FUS_RK", "25x R->K Kill-Switch ($K_p$=3.59, $c_{dil}$=28.8)", PAL["vermilion"], "-", 2.4),
    ]:
        z = prof[f"{jid}__z_nm"]
        y = smooth_periodic(prof[f"{jid}__aligned_mean__{sp}"], 3)
        axA.plot(z, y, color=col, ls=ls, lw=lw, label=lbl)
    axA.annotate("25x R->K melts slab\n(-64% core, 28.8 mg/mL dil)", xy=(18, 52), xytext=(7, 132),
                 fontsize=7.5, fontweight="bold", color=PAL["vermilion"],
                 bbox=dict(boxstyle="round,pad=0.22", fc="white", ec=PAL["vermilion"], lw=0.8),
                 arrowprops=dict(arrowstyle="->", color=PAL["vermilion"], lw=1.1))
    axA.set_title("FUS ALS6 Mutants & 25x R->K Density Profiles")
    axA.set_xlabel("COM-centered slab axis, $z$ (nm)")
    axA.set_ylabel("FUS Concentration (mg/mL)")
    axA.set_xlim(-46, 46)
    axA.set_ylim(0, 395)
    axA.legend(loc="upper right", fontsize=6.9, frameon=True, framealpha=0.93)

    # Panel B: KapB2 Acidic Rescue vs Poly-U RNA30 Compaction
    axB = fig.add_subplot(gs[0, 1])
    add_panel_label(axB, "B")
    axB.axvspan(-7.36, 7.36, color="#E9ECEF", alpha=0.65, zorder=0)
    z05 = prof["P21A_05_FUS_ALS_P525L_slab__z_nm"]
    axB.plot(z05, smooth_periodic(prof["P21A_05_FUS_ALS_P525L_slab__aligned_mean__FUS_P525L"], 3),
             color=PAL["orange"], lw=1.9, ls="--", label="FUS P525L alone ($c_{dil}$=1.58)")
    z09 = prof["P21A_09_FUS_P525L_plus_KapB2_AcidicRescue_slab__z_nm"]
    axB.plot(z09, smooth_periodic(prof["P21A_09_FUS_P525L_plus_KapB2_AcidicRescue_slab__aligned_mean__FUS_P525L"], 3),
             color=PAL["teal"], lw=2.3, ls="-", label="FUS P525L + KapB2 ($c_{dil}$=0.00, r=0.988)")
    axB.plot(z09, smooth_periodic(prof["P21A_09_FUS_P525L_plus_KapB2_AcidicRescue_slab__aligned_mean__KapB2_Loop"], 3),
             color=PAL["teal"], lw=1.6, ls=":", label="KapB2 Acidic H8 Loop ($c_{dense}$=58.5)")
    z10 = prof["P21A_10_FUS_WT_plus_RNA30_slab__z_nm"]
    axB.plot(z10, smooth_periodic(prof["P21A_10_FUS_WT_plus_RNA30_slab__aligned_mean__FUS_WT"], 3),
             color=PAL["purple"], lw=2.2, ls="-", label="FUS WT + RNA30 ($c_{dense}$=325.8**, FWHM 11.5nm)")
    axB.plot(z10, smooth_periodic(prof["P21A_10_FUS_WT_plus_RNA30_slab__aligned_mean__RNA30"], 3),
             color=PAL["magenta"], lw=1.6, ls=":", label="Poly-U RNA30 ($c_{dense}$=53.4, r=0.936)")
    axB.annotate("RNA30 hyper-compacts\n(+12.9% density, p=0.0051)", xy=(-2, 326), xytext=(-44, 300),
                 fontsize=7.3, fontweight="bold", color=PAL["purple"],
                 bbox=dict(boxstyle="round,pad=0.2", fc="white", ec=PAL["purple"], lw=0.7),
                 arrowprops=dict(arrowstyle="->", color=PAL["purple"], lw=1.0))
    axB.set_title("KapB2 Chaperone Buffering vs. RNA30 Compaction")
    axB.set_xlabel("COM-centered slab axis, $z$ (nm)")
    axB.set_ylabel("Mass Concentration (mg/mL)")
    axB.set_xlim(-46, 46)
    axB.set_ylim(0, 395)
    axB.legend(loc="upper right", fontsize=6.7, frameon=True, framealpha=0.93)

    # Panel C: Log10(Kp) across FUS slab & disp conditions
    axC = fig.add_subplot(gs[0, 2])
    add_panel_label(axC, "C")
    c_order = [
        ("P21A_01_FUS_WT_slab", "WT\n(slab)", PAL["navy"]),
        ("P21A_03_FUS_ALS_R521C_slab", "R521C\n(slab)", PAL["blue"]),
        ("P21A_05_FUS_ALS_P525L_slab", "P525L\n(slab)", PAL["orange"]),
        ("P21A_06_FUS_ALS_P525L_disp", "P525L\n(disp)", "#D97706"),
        ("P21A_07_FUS_RGG_RtoK_KillSwitch_slab", "25x R->K\n(kill)", PAL["vermilion"]),
        ("P21A_08_FUS_WT_plus_KapB2_AcidicRescue_slab", "WT +\nKapB2", PAL["teal"]),
        ("P21A_09_FUS_P525L_plus_KapB2_AcidicRescue_slab", "P525L +\nKapB2", "#0D9488"),
        ("P21A_10_FUS_WT_plus_RNA30_slab", "WT +\nRNA30", PAL["purple"]),
    ]
    t2_idx = t2.set_index("job_id")
    xs = np.arange(len(c_order))
    log_kps = [math.log10(t2_idx.loc[j, "Kp_FUS"]) for j, _, _ in c_order]
    cols_c = [c for _, _, c in c_order]
    bars = axC.bar(xs, log_kps, color=cols_c, edgecolor="black", lw=0.7, width=0.66, alpha=0.92)
    for xi, (j, _, _), v in zip(xs, c_order, log_kps):
        kp_val = t2_idx.loc[j, "Kp_FUS"]
        txt = f"{kp_val:,.0f}" if kp_val >= 100 else f"{kp_val:.1f}"
        axC.text(xi, v + 0.08, txt, ha="center", va="bottom", fontsize=7.2, fontweight="bold")
    axC.annotate("4,023x collapse\n(same +13.2e net Q!)", xy=(3.88, 0.85), xytext=(2.00, 2.98),
                 fontsize=7.5, fontweight="bold", color=PAL["vermilion"],
                 bbox=dict(boxstyle="round,pad=0.22", fc="white", ec=PAL["vermilion"], lw=0.8),
                 arrowprops=dict(arrowstyle="->", color=PAL["vermilion"], lw=1.2))
    axC.annotate("82.7x P525L\nrescue!", xy=(6, 4.14), xytext=(4.65, 3.45),
                 fontsize=7.4, fontweight="bold", color=PAL["teal"],
                 bbox=dict(boxstyle="round,pad=0.2", fc="white", ec=PAL["teal"], lw=0.8),
                 arrowprops=dict(arrowstyle="->", color=PAL["teal"], lw=1.1))
    axC.set_xticks(xs)
    axC.set_xticklabels([l for _, l, _ in c_order], fontsize=7.5)
    axC.set_ylabel("$\\log_{10}(K_{p,\\mathrm{FUS}})$")
    axC.set_title("FUS Partition Coefficient ($K_p$ Span: 3.6 to 16,289)")
    axC.set_ylim(0, 4.75)

    # Panel D: Core Donnan Potential Vm Neutralization & Polarity Inversion
    axD = fig.add_subplot(gs[1, 0])
    add_panel_label(axD, "D")
    vms = [t2_idx.loc[j, "donnan_Vm_core_mV"] for j, _, _ in c_order]
    axD.axhline(0.0, color="black", lw=0.9, ls="--")
    axD.bar(xs, vms, color=cols_c, edgecolor="black", lw=0.7, width=0.66, alpha=0.92)
    for xi, vm in zip(xs, vms):
        off = 0.35 if vm >= 0 else -0.75
        axD.text(xi, vm + off, f"{vm:+.2f}", ha="center", va="bottom" if vm >= 0 else "top",
                 fontsize=7.3, fontweight="bold")
    axD.annotate("$\\Delta V_m = -10.27$ mV\nKapB2 charge neutralization", xy=(5.18, -0.55), xytext=(1.85, -3.7),
                 fontsize=7.6, fontweight="bold", color=PAL["teal"],
                 bbox=dict(boxstyle="round,pad=0.22", fc="white", ec=PAL["teal"], lw=0.8),
                 arrowprops=dict(arrowstyle="->", color=PAL["teal"], lw=1.1))
    axD.set_xticks(xs)
    axD.set_xticklabels([l for _, l, _ in c_order], fontsize=7.5)
    axD.set_ylabel("Core Donnan Potential, $V_m$ (mV)")
    axD.set_title("Polycationic FUS Donnan Potential & KapB2 Inversion")
    axD.set_ylim(-4.6, 11.8)

    # Panel E: Dilute-phase leakage time-course c_dil(t) (0-30 ns)
    axE = fig.add_subplot(gs[1, 1])
    add_panel_label(axE, "E")
    axE.axvspan(15.0, 30.0, color="#E9ECEF", alpha=0.55, zorder=0, label="Equilibrated window (15-30 ns)")
    for jid, lbl, col, ls in [
        ("P21A_07_FUS_RGG_RtoK_KillSwitch_slab", "25x R->K Kill-Switch (28.8 mg/mL)", PAL["vermilion"], "-"),
        ("P21A_05_FUS_ALS_P525L_slab", "FUS P525L Slab (1.58 mg/mL leakage)", PAL["orange"], "-"),
        ("P21A_06_FUS_ALS_P525L_disp", "FUS P525L Disp (3.37 mg/mL)", "#D97706", "--"),
        ("P21A_09_FUS_P525L_plus_KapB2_AcidicRescue_slab", "FUS P525L + KapB2 (0.00 mg/mL rescued)", PAL["teal"], "-"),
        ("P21A_01_FUS_WT_slab", "FUS WT Slab (0.00 mg/mL)", PAL["navy"], ":"),
    ]:
        t = deep[f"{jid}__t_ns"]
        cd = deep[f"{jid}__cdil_foc_ts"]
        axE.plot(t, cd, color=col, ls=ls, lw=1.9, label=lbl)
    axE.set_xlabel("Simulation Time (ns)")
    axE.set_ylabel("Dilute-Phase FUS, $c_{\\mathrm{dil}}$ (mg/mL)")
    axE.set_title("Kinetics of R->K Melting & P525L Shedding vs. Rescue")
    axE.set_xlim(0, 30.2)
    axE.set_ylim(-1.2, 52)
    axE.legend(loc="upper left", fontsize=6.9, frameon=True, framealpha=0.93)

    # Panel F: Dense-core FUS concentration (mg/mL) with 5-block SEM & significance
    axF = fig.add_subplot(gs[1, 2])
    add_panel_label(axF, "F")
    cd_means, cd_sems = [], []
    for j, _, _ in c_order:
        sp = t2_idx.loc[j, "fus_species"]
        b_cd = cg_by_id[j]["sp_metrics"][sp]["block_cdenses"]
        cd_means.append(float(np.mean(b_cd)))
        cd_sems.append(float(np.std(b_cd, ddof=1) / math.sqrt(len(b_cd))))
    axF.bar(xs, cd_means, yerr=cd_sems, capsize=3, color=cols_c, edgecolor="black", lw=0.7, width=0.66, alpha=0.92)
    sig_map = {
        2: "-7.8%*",
        3: "-10.5%*",
        4: "-64.2%***",
        6: "+4.7%*\n(vs P525L)",
        7: "+12.9%**",
    }
    for idx_s, stxt in sig_map.items():
        axF.text(idx_s, cd_means[idx_s] + cd_sems[idx_s] + 6, stxt, ha="center", va="bottom",
                 fontsize=7.1, fontweight="bold", color=PAL["dark"])
    axF.set_xticks(xs)
    axF.set_xticklabels([l for _, l, _ in c_order], fontsize=7.5)
    axF.set_ylabel("Dense-Core FUS, $c_{\\mathrm{dense}}$ (mg/mL)")
    axF.set_title("Dense-Phase Packing Remodeling (5-Block Mean +/- SEM)")
    axF.set_ylim(0, 385)

    for ext_s in ("png", "pdf"):
        fig.savefig(OUT_FIGS / f"Fig1_FUS_ALS_RtoK_Grammar_and_KapB2_Rescue.{ext_s}")
    plt.close(fig)
    print("Generated Fig1_FUS_ALS_RtoK_Grammar_and_KapB2_Rescue.(png/pdf)")


# =====================================================================
# FIGURE 2: G3BP1 Stress-Granule Re-Entrant RNA, Phospho, Ionic & Lipoamide
# =====================================================================
def make_fig2(cg_by_id, deep, prof, t3):
    fig = plt.figure(figsize=(16.2, 10.4))
    gs = gridspec.GridSpec(2, 3, figure=fig, hspace=0.40, wspace=0.31,
                           left=0.055, right=0.98, top=0.905, bottom=0.075)

    fig.suptitle(
        "Sim_P21 Discovery 2: G3BP1 Re-Entrant RNA Swelling, pS149/pS232 Phospho-Autoinhibition, Hypotonic Expansion & Lipoamide Dissolution",
        fontsize=12.8, fontweight="bold", y=0.972, color=PAL["navy"]
    )
    fig.text(
        0.5, 0.938,
        "Polyanionic G3BP1 (-18.4e) + RNA30 (-30e/chain) | Box-length-invariant physical window (|z|<=18.4 nm) & Lz=105.7 nm controls confirm Lipoamide (-24.2%, p=0.0145) matches pS149 dissolution",
        ha="center", fontsize=8.9, color="#495057", style="italic"
    )

    # Panel A: Apo vs +RNA30 vs pS149 vs 2pS z-profiles
    axA = fig.add_subplot(gs[0, 0])
    add_panel_label(axA, "A")
    axA.axvspan(-18.4, 18.4, color="#E9ECEF", alpha=0.55, zorder=0, label="Physical core (|z|<=18.4 nm)")
    for jid, sp, lbl, col, ls in [
        ("P21A_11_G3BP1_Apo_WT_slab", "G3BP1", "Apo G3BP1 WT ($K_p$=25.3, $c_{dil}$=6.4)", PAL["navy"], "-"),
        ("P21A_13_G3BP1_WT_plus_RNA30_slab", "G3BP1", "G3BP1 + RNA30 ($K_p$=2.58, $c_{dil}$=29.2)", PAL["blue"], "-"),
        ("P21A_15_G3BP1_pS149_plus_RNA30_slab", "G3BP1_pS149", "pS149 + RNA30 ($K_p$=1.34***, $c_{dil}$=37.6)", PAL["vermilion"], "-"),
        ("P21A_16_G3BP1_pS149_pS232_plus_RNA30_slab", "G3BP1_2pS", "pS149/pS232 + RNA30 ($c_{dil}$=43.3, r=0.826)", PAL["purple"], "--"),
    ]:
        z = prof[f"{jid}__z_nm"]
        y = smooth_periodic(prof[f"{jid}__aligned_mean__{sp}"], 3)
        axA.plot(z, y, color=col, ls=ls, lw=2.2, label=lbl)
    axA.set_title("Re-Entrant RNA Swelling & CK2 Phospho-Dissolution")
    axA.set_xlabel("COM-centered slab axis, $z$ (nm)")
    axA.set_ylabel("G3BP1 Concentration (mg/mL)")
    axA.set_xlim(-46, 46)
    axA.set_ylim(0, 195)
    axA.legend(loc="upper right", fontsize=6.8, frameon=True, framealpha=0.93)

    # Panel B: Ionic (60 mM Hypotonic) & Lipoamide (180 mol) vs Lz-matched Cromolyn control
    axB = fig.add_subplot(gs[0, 1])
    add_panel_label(axB, "B")
    axB.axvspan(-18.4, 18.4, color="#E9ECEF", alpha=0.55, zorder=0)
    for jid, lbl, col, ls in [
        ("P21A_13_G3BP1_WT_plus_RNA30_slab", "WT + RNA30 (150 mM, Lz=92 nm)", PAL["blue"], ":"),
        ("P21C_05_G3BP1_RNA_Cromolyn_minus2e", "+Cromolyn 60 (Lz=105.7 Control, $f_{40}$=0.654)", PAL["gray"], "--"),
        ("P21A_17_G3BP1_RNA30_plus_Lipoamide_slab", "+Lipoamide 180 (Lz=105.7, $f_{18.4}$=0.469*)", PAL["teal"], "-"),
        ("P21A_18_G3BP1_RNA30_60mM_Hypotonic_slab", "60 mM Hypotonic ($\\lambda_D$=1.23 nm, $V_m$=-14.7 mV)", PAL["orange"], "-"),
    ]:
        z = prof[f"{jid}__z_nm"]
        y = smooth_periodic(prof[f"{jid}__aligned_mean__G3BP1"], 3)
        axB.plot(z, y, color=col, ls=ls, lw=2.2, label=lbl)
    axB.annotate("60 mM Donnan repulsion\nmelts core (-55.6%)", xy=(0, 36), xytext=(-43, 118),
                 fontsize=7.4, fontweight="bold", color=PAL["orange"],
                 bbox=dict(boxstyle="round,pad=0.2", fc="white", ec=PAL["orange"], lw=0.8),
                 arrowprops=dict(arrowstyle="->", color=PAL["orange"], lw=1.1))
    axB.set_title("Hypotonic Debye Swelling & Lipoamide Dissolution")
    axB.set_xlabel("COM-centered slab axis, $z$ (nm)")
    axB.set_ylabel("G3BP1 Concentration (mg/mL)")
    axB.set_xlim(-52, 52)
    axB.set_ylim(0, 205)
    axB.legend(loc="upper right", fontsize=6.8, frameon=True, framealpha=0.93)

    # Panel C: Box-length-invariant fixed |z|<=18.4 nm physical core mass fraction
    axC = fig.add_subplot(gs[0, 2])
    add_panel_label(axC, "C")
    g_order = [
        ("P21A_11_G3BP1_Apo_WT_slab", "Apo\nWT", PAL["navy"], "G3BP1"),
        ("P21A_13_G3BP1_WT_plus_RNA30_slab", "WT +\nRNA30", PAL["blue"], "G3BP1"),
        ("P21C_05_G3BP1_RNA_Cromolyn_minus2e", "+Crom60\n(Lz106)", PAL["gray"], "G3BP1"),
        ("P21C_06_G3BP1_RNA_HCQ_plus1e", "+HCQ60\n(Lz106)", PAL["sky"], "G3BP1"),
        ("P21A_16_G3BP1_pS149_pS232_plus_RNA30_slab", "2pS +\nRNA30", PAL["purple"], "G3BP1_2pS"),
        ("P21A_18_G3BP1_RNA30_60mM_Hypotonic_slab", "60 mM\n+RNA30", PAL["orange"], "G3BP1"),
        ("P21A_15_G3BP1_pS149_plus_RNA30_slab", "pS149\n+RNA30", PAL["vermilion"], "G3BP1_pS149"),
        ("P21A_17_G3BP1_RNA30_plus_Lipoamide_slab", "+Lip180\n(Lz106)", PAL["teal"], "G3BP1"),
    ]
    xg = np.arange(len(g_order))
    f18_m, f18_s = [], []
    for j, _, _, sp in g_order:
        bf = cg_by_id[j]["sp_metrics"][sp]["block_f_fixed18"]
        f18_m.append(float(np.mean(bf)))
        f18_s.append(float(np.std(bf, ddof=1) / math.sqrt(len(bf))))
    axC.bar(xg, f18_m, yerr=f18_s, capsize=3, color=[c for _, _, c, _ in g_order],
            edgecolor="black", lw=0.7, width=0.66, alpha=0.92)
    axC.axhline(f18_m[1], color=PAL["blue"], ls="--", lw=1.0, alpha=0.75, label="WT+RNA30 ref (0.619)")
    p_tags = {0: "***", 3: "*", 4: "***", 5: "*", 6: "***", 7: "*\n(p=.014)"}
    for idx_p, ptxt in p_tags.items():
        axC.text(idx_p, f18_m[idx_p] + f18_s[idx_p] + 0.015, f"{f18_m[idx_p]:.2f}{ptxt}",
                 ha="center", va="bottom", fontsize=7.0, fontweight="bold")
    axC.text(1, f18_m[1] + f18_s[1] + 0.015, f"{f18_m[1]:.2f}\n(ref)", ha="center", va="bottom", fontsize=7.0, fontweight="bold")
    axC.text(2, f18_m[2] + f18_s[2] + 0.015, f"{f18_m[2]:.2f}", ha="center", va="bottom", fontsize=7.0)
    axC.set_xticks(xg)
    axC.set_xticklabels([l for _, l, _, _ in g_order], fontsize=7.4)
    axC.set_ylabel("G3BP1 Mass Fraction in $|z| \\leq 18.4$ nm")
    axC.set_title("Box-Invariant Core Retention ($|z| \\leq 18.4$ nm)")
    axC.set_ylim(0, 1.02)
    axC.legend(loc="upper right", fontsize=7.2)

    # Panel D: Dilute concentration c_dil across Lz=92 nm & Lz=105.7 nm cohorts
    axD = fig.add_subplot(gs[1, 0])
    add_panel_label(axD, "D")
    cd_m, cd_s = [], []
    for j, _, _, sp in g_order:
        bc = cg_by_id[j]["sp_metrics"][sp]["block_cdils"]
        cd_m.append(float(np.mean(bc)))
        cd_s.append(float(np.std(bc, ddof=1) / math.sqrt(len(bc))))
    axD.bar(xg, cd_m, yerr=cd_s, capsize=3, color=[c for _, _, c, _ in g_order],
            edgecolor="black", lw=0.7, width=0.66, alpha=0.92)
    for xi, mv, sv in zip(xg, cd_m, cd_s):
        axD.text(xi, mv + sv + 0.8, f"{mv:.1f}", ha="center", va="bottom", fontsize=7.2, fontweight="bold")
    axD.annotate("+74.4% soluble G3BP1\nvs Lz=105.7 control!", xy=(7, 26.5), xytext=(4.3, 47.0),
                 fontsize=7.3, fontweight="bold", color=PAL["teal"],
                 bbox=dict(boxstyle="round,pad=0.2", fc="white", ec=PAL["teal"], lw=0.8),
                 arrowprops=dict(arrowstyle="->", color=PAL["teal"], lw=1.1))
    axD.set_xticks(xg)
    axD.set_xticklabels([l for _, l, _, _ in g_order], fontsize=7.4)
    axD.set_ylabel("Soluble Dilute G3BP1, $c_{\\mathrm{dil}}$ (mg/mL)")
    axD.set_title("Soluble G3BP1 Release ($L_z=92$ & $105.7$ nm Cohorts)")
    axD.set_ylim(0, 56)

    # Panel E: Progressive Lipoamide dissolution trajectory c_dil(t) (0-30 ns)
    axE = fig.add_subplot(gs[1, 1])
    add_panel_label(axE, "E")
    axE.axvspan(15.0, 30.0, color="#E9ECEF", alpha=0.55, zorder=0)
    for jid, lbl, col, ls in [
        ("P21A_17_G3BP1_RNA30_plus_Lipoamide_slab", "+Lipoamide 180 (progressive melt -> 44.9 mg/mL)", PAL["teal"], "-"),
        ("P21A_15_G3BP1_pS149_plus_RNA30_slab", "pS149 + RNA30 (37.6 mg/mL)", PAL["vermilion"], "-"),
        ("P21A_13_G3BP1_WT_plus_RNA30_slab", "WT + RNA30 (29.2 mg/mL, Lz=92)", PAL["blue"], "--"),
        ("P21A_11_G3BP1_Apo_WT_slab", "Apo G3BP1 WT (6.4 mg/mL)", PAL["navy"], ":"),
    ]:
        axE.plot(deep[f"{jid}__t_ns"], deep[f"{jid}__cdil_foc_ts"], color=col, ls=ls, lw=2.0, label=lbl)
    # Also plot G3BP1 c_dil(t) for P21C_05 Cromolyn control from raw npz
    npz05 = np.load(Path(r"Z:\Matt\Sim_P21_FUS_ALS_and_G3BP1_StressGranule_Rescue\results\P21C_05_G3BP1_RNA_Cromolyn_minus2e\species_z_profiles.npz"))
    dil_idx = np.r_[0:14, 65:80]
    cd05_ts = np.mean(npz05["G3BP1"][:, dil_idx], axis=1)
    axE.plot(deep["P21A_17_G3BP1_RNA30_plus_Lipoamide_slab__t_ns"], cd05_ts, color=PAL["gray"], ls="--", lw=1.8,
             label="+Cromolyn 60 Lz=105.7 Ctrl (steady 11.9 mg/mL)")
    axE.set_xlabel("Simulation Time (ns)")
    axE.set_ylabel("Dilute-Phase G3BP1, $c_{\\mathrm{dil}}(t)$ (mg/mL)")
    axE.set_title("Lipoamide Progressively Dissolves G3BP1–RNA Slabs")
    axE.set_xlim(0, 30.2)
    axE.set_ylim(0, 58)
    axE.legend(loc="upper left", fontsize=6.7, frameon=True, framealpha=0.93)

    # Panel F: Polyanionic Donnan Vm vs Heterotypic G3BP1-RNA30 Colocalization r
    axF = fig.add_subplot(gs[1, 2])
    add_panel_label(axF, "F")
    pts_F = [
        ("P21A_13_G3BP1_WT_plus_RNA30_slab", "WT+RNA (150mM)", PAL["blue"], "o", (-82, 8)),
        ("P21A_15_G3BP1_pS149_plus_RNA30_slab", "pS149+RNA", PAL["vermilion"], "s", (-50, -15)),
        ("P21A_16_G3BP1_pS149_pS232_plus_RNA30_slab", "pS149/pS232+RNA\n(weakened RNP r=0.826)", PAL["purple"], "D", (8, 2)),
        ("P21A_17_G3BP1_RNA30_plus_Lipoamide_slab", "+Lipoamide 180", PAL["teal"], "^", (8, 4)),
        ("P21A_18_G3BP1_RNA30_60mM_Hypotonic_slab", "60 mM Hypotonic\n(Vm=-14.71 mV!)", PAL["orange"], "P", (8, -14)),
        ("P21C_05_G3BP1_RNA_Cromolyn_minus2e", "+Cromolyn 60", PAL["gray"], "v", (-64, 5)),
        ("P21C_06_G3BP1_RNA_HCQ_plus1e", "+HCQ 60", PAL["sky"], "o", (-48, -13)),
    ]
    t3_idx = t3.set_index("job_id")
    for j, lbl, col, mk, xyoff in pts_F:
        vm = t3_idx.loc[j, "donnan_Vm_core_mV"]
        rc = t3_idx.loc[j, "r_coloc_G3BP1_RNA30"]
        f18 = t3_idx.loc[j, "f_fixed18p4nm_G3BP1"]
        axF.scatter(vm, rc, s=260 * f18, color=col, marker=mk, edgecolor="black", lw=0.9, zorder=4)
        axF.annotate(lbl, (vm, rc), xytext=xyoff, textcoords="offset points", fontsize=7.2, fontweight="bold", color=col)
    axF.set_xlabel("Core Donnan Potential, $V_m$ (mV)")
    axF.set_ylabel("G3BP1–RNA30 Spatial Correlation, $r_{\\mathrm{coloc}}$")
    axF.set_title("Electrostatic-RNP Coupling Map (Size $\\propto f_{|z|\\leq 18.4}$)")
    axF.set_xlim(-15.8, -5.2)
    axF.set_ylim(0.80, 0.975)

    for ext_s in ("png", "pdf"):
        fig.savefig(OUT_FIGS / f"Fig2_G3BP1_StressGranule_RNA_Phospho_Ionic_and_Lipoamide.{ext_s}")
    plt.close(fig)
    print("Generated Fig2_G3BP1_StressGranule_RNA_Phospho_Ionic_and_Lipoamide.(png/pdf)")


# =====================================================================
# FIGURE 3: Opposite-Sign Donnan Drug Partitioning & Sticker Threshold
# =====================================================================
def make_fig3(cg_by_id, deep, prof, t4):
    fig = plt.figure(figsize=(16.2, 10.4))
    gs = gridspec.GridSpec(2, 3, figure=fig, hspace=0.40, wspace=0.31,
                           left=0.055, right=0.98, top=0.905, bottom=0.075)

    fig.suptitle(
        "Sim_P21 Discovery 3: Opposite-Sign Donnan Electrostatic Filtering & Hydrophobic Sticker Threshold in Drug Partitioning",
        fontsize=13.0, fontweight="bold", y=0.972, color=PAL["navy"]
    )
    fig.text(
        0.5, 0.938,
        "Polycationic FUS (+9.5 mV) repels +2e Mitoxantrone into interfacial coronas (iface/core=1.22); Polyanionic G3BP1+RNA (-7.6 mV) repels -2e Cromolyn & attracts +1e HCQ",
        ha="center", fontsize=9.0, color="#495057", style="italic"
    )

    # Panel A: Normalized drug profiles in FUS_WT (+9.5 mV)
    axA = fig.add_subplot(gs[0, 0])
    add_panel_label(axA, "A")
    axA.axvspan(-7.36, 7.36, color="#E9ECEF", alpha=0.6, zorder=0, label="FUS dense core (+9.5 mV)")
    axA.axhline(1.0, color="black", ls="--", lw=0.9)
    for jid, dn, lbl, col, ls in [
        ("P21C_04_FUS_WT_EGCG_0e", "EGCG", "EGCG (0e, $\\lambda$=0.84): Core Penetrator ($K_p$=1.04)", PAL["teal"], "-"),
        ("P21C_03_FUS_WT_Lipoamide_0e", "Lipoamide", "Lipoamide (0e, $\\lambda$=0.74): Core+Iface ($K_p$=1.03)", PAL["blue"], "-"),
        ("P21C_01_FUS_WT_Cisplatin_0e", "Cisplatin", "Cisplatin (0e, $\\lambda$=0.72): Crowding-Depleted ($K_p$=0.83)", PAL["orange"], "--"),
        ("P21C_02_FUS_WT_Mitoxantrone_plus2e", "Mitoxantrone", "Mitoxantrone (+2e, $\\lambda$=0.80): Donnan-Excluded ($K_p$=0.79)", PAL["vermilion"], "-"),
    ]:
        z = prof[f"{jid}__z_nm"]
        p = smooth_periodic(prof[f"{jid}__aligned_mean__{dn}"], 5)
        dil = float(np.mean(p[np.r_[0:14, 65:80]]))
        axA.plot(z, p / dil, color=col, ls=ls, lw=2.1, label=lbl)
    axA.annotate("Mitoxantrone +2e\ninterfacial corona\n(iface/core = 1.22)", xy=(-14, 1.03), xytext=(-44, 1.18),
                 fontsize=7.3, fontweight="bold", color=PAL["vermilion"],
                 bbox=dict(boxstyle="round,pad=0.2", fc="white", ec=PAL["vermilion"], lw=0.8),
                 arrowprops=dict(arrowstyle="->", color=PAL["vermilion"], lw=1.1))
    axA.set_title("Drug Enrichment Profiles in Polycationic FUS (+9.5 mV)")
    axA.set_xlabel("COM-centered slab axis, $z$ (nm)")
    axA.set_ylabel("Normalized Drug Concentration, $c(z)/c_{\\mathrm{dil}}$")
    axA.set_xlim(-46, 46)
    axA.set_ylim(0.68, 1.32)
    axA.legend(loc="lower right", fontsize=6.6, frameon=True, framealpha=0.94)

    # Panel B: Normalized drug profiles in G3BP1 + RNA30 (-7.6 mV)
    axB = fig.add_subplot(gs[0, 1])
    add_panel_label(axB, "B")
    axB.axvspan(-9.2, 9.2, color="#E9ECEF", alpha=0.6, zorder=0, label="G3BP1+RNA core (-7.6 mV)")
    axB.axhline(1.0, color="black", ls="--", lw=0.9)
    for jid, dn, lbl, col, ls in [
        ("P21C_06_G3BP1_RNA_HCQ_plus1e", "HCQ", "HCQ (+1e, $\\lambda$=0.64): Donnan-Rescued ($K_{p,if}$=1.08)", PAL["blue"], "-"),
        ("P21A_17_G3BP1_RNA30_plus_Lipoamide_slab", "Lipoamide", "Lipoamide 180 (0e, $\\lambda$=0.74): Penetrator ($K_p$=1.04)", PAL["teal"], "-"),
        ("P21C_05_G3BP1_RNA_Cromolyn_minus2e", "Cromolyn", "Cromolyn (-2e, $\\lambda$=0.62): Donnan-Excluded ($K_p$=0.87)", PAL["purple"], "-"),
    ]:
        z = prof[f"{jid}__z_nm"]
        p = smooth_periodic(prof[f"{jid}__aligned_mean__{dn}"], 5)
        dil = float(np.mean(p[np.r_[0:14, 65:80]]))
        axB.plot(z, p / dil, color=col, ls=ls, lw=2.2, label=lbl)
    axB.annotate("-2e Cromolyn repelled\nby -7.08 mV RNP core\n(r = -0.664)", xy=(0, 0.85), xytext=(-47, 0.72),
                 fontsize=7.3, fontweight="bold", color=PAL["purple"],
                 bbox=dict(boxstyle="round,pad=0.2", fc="white", ec=PAL["purple"], lw=0.8),
                 arrowprops=dict(arrowstyle="->", color=PAL["purple"], lw=1.1))
    axB.set_title("Drug Enrichment in Polyanionic G3BP1+RNA (-7.6 mV)")
    axB.set_xlabel("COM-centered slab axis, $z$ (nm)")
    axB.set_ylabel("Normalized Drug Concentration, $c(z)/c_{\\mathrm{dil}}$")
    axB.set_xlim(-52, 52)
    axB.set_ylim(0.68, 1.32)
    axB.legend(loc="upper right", fontsize=6.8, frameon=True, framealpha=0.94)

    # Panel C: Paired Kp_core vs Kp_iface across all 7 drug runs
    axC = fig.add_subplot(gs[0, 2])
    add_panel_label(axC, "C")
    d_lbls = ["Cisplatin\n(0e, FUS)", "Mitox.\n(+2e, FUS)", "Lipoam.60\n(0e, FUS)", "EGCG\n(0e, FUS)",
              "Cromolyn\n(-2e, SG)", "HCQ\n(+1e, SG)", "Lipoam.180\n(0e, SG)"]
    xd = np.arange(len(t4))
    w = 0.36
    axC.axhline(1.0, color="black", ls="--", lw=0.9)
    axC.bar(xd - w/2, t4["Kp_core_COM_aligned"], yerr=t4["Kp_core_aligned_SEM"], capsize=2.5,
            width=w, color=PAL["navy"], edgecolor="black", lw=0.6, label="$K_{p,\\mathrm{core}}$ (COM-aligned)")
    axC.bar(xd + w/2, t4["Kp_iface_COM_aligned"], yerr=t4["Kp_iface_aligned_SEM"], capsize=2.5,
            width=w, color=PAL["sky"], edgecolor="black", lw=0.6, label="$K_{p,\\mathrm{iface}}$ (Interface)")
    for xi, r_ic in zip(xd, t4["iface_to_core_ratio"]):
        ymax = max(
            t4.loc[xi, "Kp_core_COM_aligned"] + t4.loc[xi, "Kp_core_aligned_SEM"],
            t4.loc[xi, "Kp_iface_COM_aligned"] + t4.loc[xi, "Kp_iface_aligned_SEM"],
        )
        axC.text(xi, ymax + 0.025, f"{r_ic:.2f}x", ha="center", va="bottom", fontsize=7.0, fontweight="bold",
                 color=PAL["vermilion"] if r_ic >= 1.10 else PAL["dark"])
    axC.set_xticks(xd)
    axC.set_xticklabels(d_lbls, fontsize=7.2)
    axC.set_ylabel("Partition Coefficient, $K_p$")
    axC.set_title("Core vs. Interface Partitioning (Label = Iface/Core)")
    axC.set_ylim(0.5, 1.30)
    axC.legend(loc="lower right", fontsize=7.2)

    # Panel D: Free-energy decomposition dG_total = dG_Donnan + dG_non_elec (kJ/mol)
    axD = fig.add_subplot(gs[1, 0])
    add_panel_label(axD, "D")
    axD.axhline(0.0, color="black", lw=0.9)
    axD.bar(xd - 0.25, t4["dG_core_kJ_mol"], width=0.25, color=PAL["navy"], edgecolor="black", lw=0.6, label="$\\Delta G_{\\mathrm{core,total}}$")
    axD.bar(xd, t4["dG_Donnan_elec_kJ_mol"], width=0.25, color=PAL["vermilion"], edgecolor="black", lw=0.6, label="$\\Delta G_{\\mathrm{Donnan,elec}} = zFV_m$")
    axD.bar(xd + 0.25, t4["dG_non_elec_sticker_crowding_kJ_mol"], width=0.25, color=PAL["teal"], edgecolor="black", lw=0.6, label="$\\Delta G_{\\mathrm{sticker+crowding}}$")
    axD.set_xticks(xd)
    axD.set_xticklabels(d_lbls, fontsize=7.2)
    axD.set_ylabel("Transfer Free Energy, $\\Delta G$ (kJ/mol)")
    axD.set_title("Thermodynamic Decomposition of Core Partitioning")
    axD.set_ylim(-1.7, 2.2)
    axD.legend(loc="upper right", fontsize=7.0, frameon=True)

    # Panel E: Sticker lambda vs observed Kp_core showing neutral ladder & Donnan offsets
    axE = fig.add_subplot(gs[1, 1])
    add_panel_label(axE, "E")
    axE.axhline(1.0, color="black", ls="--", lw=0.9)
    # Neutral FUS line
    fus_neut = t4[(t4["host_condensate"] == "FUS_WT Condensate") & (t4["drug_charge_e"] == 0.0)].sort_values("drug_lambda")
    axE.plot(fus_neut["drug_lambda"], fus_neut["Kp_core_raw"], color=PAL["navy"], ls="-.", lw=1.6, label="Neutral ladder in 290 mg/mL FUS")
    c_map_e = {0.0: PAL["teal"], 2.0: PAL["vermilion"], -2.0: PAL["purple"], 1.0: PAL["blue"]}
    m_map_e = {"FUS_WT Condensate": "o", "G3BP1+RNA30 Condensate": "s", "G3BP1+RNA30 Condensate (High Load)": "^"}
    offsets_e = [
        (7, -11), (-42, -16), (8, -13), (-38, -15), (7, -8), (7, 5), (-72, 9)
    ]
    for idx_r, row in t4.iterrows():
        q = row["drug_charge_e"]
        axE.scatter(row["drug_lambda"], row["Kp_core_raw"], s=115, color=c_map_e[q],
                    marker=m_map_e[row["host_condensate"]], edgecolor="black", lw=0.9, zorder=5)
        tag_nm = "Lipoam.60 (FUS)" if row["job_id"].startswith("P21C_03") else ("Lipoam.180 (SG)" if row["job_id"].startswith("P21A_17") else f"{row['drug_name']} ({q:+.0f}e)")
        axE.annotate(tag_nm, (row["drug_lambda"], row["Kp_core_raw"]),
                     xytext=offsets_e[idx_r], textcoords="offset points", fontsize=7.2, fontweight="bold", color=c_map_e[q])
    axE.annotate("Donnan +2e penalty\n(-24% vs neutral curve)", xy=(0.80, 0.787), xytext=(0.745, 0.87),
                 fontsize=7.2, color=PAL["vermilion"], fontweight="bold",
                 arrowprops=dict(arrowstyle="->", color=PAL["vermilion"], lw=1.1))
    axE.set_xlabel("Drug Hydrophobicity Parameter, $\\lambda_{\\mathrm{CALVADOS2}}$")
    axE.set_ylabel("Equilibrium Core Partitioning, $K_{p,\\mathrm{core}}$")
    axE.set_title("Sticker $\\lambda$-Threshold vs. Donnan Charge Filtering")
    axE.set_xlim(0.59, 0.87)
    axE.set_ylim(0.73, 1.12)
    axE.legend(loc="upper left", fontsize=7.1)

    # Panel F: True r(drug, scaffold) vs Live-CSV 3-component r(sp0, sp1) audit
    axF = fig.add_subplot(gs[1, 2])
    add_panel_label(axF, "F")
    axF.axhline(0.0, color="black", lw=0.9)
    axF.bar(xd - w/2, t4["r_drug_scaffold_true"], width=w, color=PAL["teal"], edgecolor="black", lw=0.6,
            label="True $r(\\mathrm{drug}, \\mathrm{scaffold})$")
    axF.bar(xd + w/2, t4["r_coloc_live_csv_sp0_sp1"], width=w, color=PAL["lightgray"], edgecolor="black", lw=0.6,
            label="Live CSV `r_coloc` ($\\mathrm{sp}_0$ vs $\\mathrm{sp}_1$)")
    axF.annotate("3-component jobs:\nLive CSV logged\nG3BP1–RNA30 r!", xy=(4.18, 0.92), xytext=(1.7, 0.68),
                 fontsize=7.3, fontweight="bold", color=PAL["purple"],
                 bbox=dict(boxstyle="round,pad=0.2", fc="white", ec=PAL["purple"], lw=0.8),
                 arrowprops=dict(arrowstyle="->", color=PAL["purple"], lw=1.1))
    axF.set_xticks(xd)
    axF.set_xticklabels(d_lbls, fontsize=7.2)
    axF.set_ylabel("Spatial Profile Pearson Correlation, $r$")
    axF.set_title("Audit of True Drug–Protein vs. Host RNP Correlation")
    axF.set_ylim(-0.82, 1.12)
    axF.legend(loc="lower left", fontsize=7.1)

    for ext_s in ("png", "pdf"):
        fig.savefig(OUT_FIGS / f"Fig3_P21C_Opposite_Donnan_Drug_Partitioning_and_Thermodynamics.{ext_s}")
    plt.close(fig)
    print("Generated Fig3_P21C_Opposite_Donnan_Drug_Partitioning_and_Thermodynamics.(png/pdf)")


def main():
    cg_by_id, deep, prof, t2, t3, t4 = load_all()
    make_fig1(cg_by_id, deep, prof, t2)
    make_fig2(cg_by_id, deep, prof, t3)
    make_fig3(cg_by_id, deep, prof, t4)


if __name__ == "__main__":
    main()
