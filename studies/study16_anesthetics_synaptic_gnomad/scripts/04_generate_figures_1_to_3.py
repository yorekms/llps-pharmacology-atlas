#!/usr/bin/env python3
"""
Generate Publication-Grade 350-DPI Figures 1-3 (PNG + PDF) for Sim_P20.
Strictly CPU-only.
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
from matplotlib.patches import Patch
from matplotlib.lines import Line2D

OUT_ROOT = Path(r"Z:\Matt\Sim_P20_Anesthetics_Analysis_Results")
OUT_CACHE = OUT_ROOT / "cache"
OUT_TABLES = OUT_ROOT / "tables"
OUT_FIGS = OUT_ROOT / "figures"
OUT_FIGS.mkdir(parents=True, exist_ok=True)

# Global publication styling
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "DejaVu Sans", "Helvetica"],
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.5,
    "axes.labelweight": "bold",
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "legend.fontsize": 8.0,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.linewidth": 1.0,
    "xtick.major.width": 0.9,
    "ytick.major.width": 0.9,
    "savefig.dpi": 350,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

# Colorblind-safe Nature palette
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


def add_panel_label(ax, label, x=-0.12, y=1.06):
    ax.text(x, y, label, transform=ax.transAxes, fontsize=13, fontweight="bold",
            va="top", ha="left", color=PAL["dark"])


def load_caches():
    c1 = np.load(OUT_CACHE / "p20_extracted_cache.npz", allow_pickle=True)
    c2 = np.load(OUT_CACHE / "p20_deep_cache.npz", allow_pickle=True)
    prof = np.load(OUT_CACHE / "p20_cg_profiles.npz")
    cg_records = json.loads(str(c1["cg_json"]))
    cg_by_id = {r["job_id"]: r for r in cg_records}
    extra_cg = json.loads(str(c2["extra_cg_json"]))
    comp_rows = json.loads(str(c2["comp_json"]))
    return cg_by_id, extra_cg, comp_rows, prof, c2


def smooth_periodic(y, k=3):
    if k <= 1:
        return y
    pad = k // 2
    yp = np.concatenate([y[-pad:], y, y[:pad]])
    return np.convolve(yp, np.ones(k) / k, mode="valid")


# =====================================================================
# FIGURE 1: Opposite Excitatory vs Inhibitory Condensate Response
# =====================================================================
def make_fig1(cg_by_id, extra_cg, comp_rows, prof, c2):
    fig = plt.figure(figsize=(16.0, 10.2))
    gs = gridspec.GridSpec(2, 3, figure=fig, hspace=0.38, wspace=0.30,
                           left=0.055, right=0.98, top=0.915, bottom=0.07)

    fig.suptitle(
        "Sim_P20 Headline Discovery: General Anesthetics Drive Opposite Excitatory vs. Inhibitory Synaptic Condensate Remodeling",
        fontsize=13.5, fontweight="bold", y=0.975, color=PAL["navy"]
    )
    fig.text(
        0.5, 0.942,
        "Exact-Debye CALVADOS-2 CG (310.15 K, pH 7.4, 150 mM, $\\lambda_D = 0.7785$ nm, 30 ns) | Excitatory PSD-95/SynGAP1 melts & demixes; Inhibitory GPHN/GABRA1 co-localizes in Propofol",
        ha="center", fontsize=9.2, color="#495057", style="italic"
    )

    # --- Panel A: Excitatory PSD95 + SynGAP1 z-profiles (WT vs Propofol vs Sevoflurane) ---
    axA = fig.add_subplot(gs[0, 0])
    add_panel_label(axA, "A")
    # Shaded core window
    axA.axvspan(-7.4, 7.4, color="#E9ECEF", alpha=0.6, zorder=0, label="PSD-95 core window")

    jobs_A = [
        ("P20A_08_PSD95_SynGAP1_WT_slab", "WT", PAL["navy"], PAL["blue"], "-"),
        ("P20A_12_PSD95_SynGAP1_plus_Propofol_slab", "+Propofol (180)", PAL["vermilion"], PAL["vermilion"], "-"),
        ("P20A_13_PSD95_SynGAP1_plus_Sevoflurane_slab", "+Sevoflurane (180)", PAL["purple"], PAL["purple"], "--"),
    ]
    # Plot SynGAP1 solid thick, PSD95 thin dashed/dotted
    for jid, lbl, c_scaf, c_cl, ls in jobs_A:
        z = prof[f"{jid}__z_nm"]
        p_scaf = smooth_periodic(prof[f"{jid}__mean__PSD95"], 3)
        p_cl = smooth_periodic(prof[f"{jid}__mean__SynGAP1"], 3)
        if lbl == "WT":
            axA.plot(z, p_cl, color=PAL["blue"], lw=2.3, ls="-", label="WT SynGAP1 ($K_p$=2.06)")
            axA.plot(z, p_scaf, color=PAL["navy"], lw=1.5, ls=":", label="WT PSD-95 ($K_p$=3.34)")
        elif "Propofol" in lbl:
            axA.plot(z, p_cl, color=PAL["vermilion"], lw=2.3, ls="-", label="+Propofol SynGAP1 ($K_p$=0.54)")
            axA.plot(z, p_scaf, color=PAL["vermilion"], lw=1.4, ls=":", alpha=0.8, label="+Propofol PSD-95 ($K_p$=3.36)")
        else:
            axA.plot(z, p_cl, color=PAL["purple"], lw=2.1, ls="--", label="+Sevoflurane SynGAP1 ($K_p$=0.60)")
            axA.plot(z, p_scaf, color=PAL["purple"], lw=1.3, ls=":", alpha=0.75, label="+Sevoflurane PSD-95 ($K_p$=1.26)")

    axA.annotate("SynGAP1 expelled\n(+31 nm sub-droplet)", xy=(31, 66), xytext=(12, 84),
                 fontsize=7.6, fontweight="bold", color=PAL["vermilion"],
                 bbox=dict(boxstyle="round,pad=0.2", fc="white", alpha=0.88, ec=PAL["vermilion"], lw=0.7),
                 arrowprops=dict(arrowstyle="->", color=PAL["vermilion"], lw=1.2))
    axA.annotate("PSD-95 intact\n(Propofol)", xy=(-4, 54), xytext=(-46, 56),
                 fontsize=7.4, color=PAL["vermilion"], fontweight="bold",
                 bbox=dict(boxstyle="round,pad=0.2", fc="white", alpha=0.88, ec=PAL["vermilion"], lw=0.6),
                 arrowprops=dict(arrowstyle="->", color=PAL["vermilion"], lw=1.0, ls=":"))
    axA.set_title("Excitatory PSD-95 + SynGAP1 Density Profiles")
    axA.set_xlabel("Position along slab axis, $z$ (nm)")
    axA.set_ylabel("Mass Concentration (mg/mL)")
    axA.set_xlim(-50, 50)
    axA.set_ylim(0, 108)
    axA.legend(loc="upper left", fontsize=6.8, frameon=True, framealpha=0.94, ncol=1)

    # --- Panel B: Inhibitory GPHN + GABRA1 z-profiles (WT vs Propofol vs Etomidate) ---
    axB = fig.add_subplot(gs[0, 1])
    add_panel_label(axB, "B")
    axB.axvspan(-7.4, 7.4, color="#E9ECEF", alpha=0.6, zorder=0)

    for jid, lbl, col, ls in [
        ("P20A_14_GPHN_GABRA1_WT_slab", "WT", PAL["gray"], "-"),
        ("P20A_17_GPHN_GABRA1_plus_Propofol_slab", "+Propofol (180)", PAL["teal"], "-"),
        ("P20A_18_GPHN_GABRA1_plus_Etomidate_slab", "+Etomidate (180)", PAL["orange"], "--"),
    ]:
        z = prof[f"{jid}__z_nm"]
        p_gphn = smooth_periodic(prof[f"{jid}__mean__GPHN"], 3)
        p_gab = smooth_periodic(prof[f"{jid}__mean__GABRA1"], 3)
        if lbl == "WT":
            axB.plot(z, p_gab, color="#495057", lw=2.1, ls="-", label="WT GABRA1 ($K_p$=1.18, $r$=$-$0.10)")
            axB.plot(z, p_gphn, color="#495057", lw=1.4, ls=":", alpha=0.8, label="WT GPHN ($K_p$=1.64)")
        elif "Propofol" in lbl:
            axB.plot(z, p_gab, color=PAL["teal"], lw=2.4, ls="-", label="+Propofol GABRA1 ($K_p$=1.24, $r$=+0.32)")
            axB.plot(z, p_gphn, color=PAL["teal"], lw=1.5, ls=":", alpha=0.85, label="+Propofol GPHN ($K_p$=1.45)")
        else:
            axB.plot(z, p_gab, color=PAL["orange"], lw=2.0, ls="--", label="+Etomidate GABRA1 ($K_p$=1.01, $r$=$-$0.31)")
            axB.plot(z, p_gphn, color=PAL["orange"], lw=1.3, ls=":", alpha=0.8, label="+Etomidate GPHN ($K_p$=1.27)")

    axB.annotate("Enhanced GABRA1\nco-enrichment\nin Propofol", xy=(7, 25.5), xytext=(14, 39),
                 fontsize=7.6, fontweight="bold", color=PAL["teal"],
                 bbox=dict(boxstyle="round,pad=0.22", fc="white", alpha=0.90, ec=PAL["teal"], lw=0.7),
                 arrowprops=dict(arrowstyle="->", color=PAL["teal"], lw=1.2))
    axB.set_title("Inhibitory GPHN + GABRA1 Density Profiles")
    axB.set_xlabel("Position along slab axis, $z$ (nm)")
    axB.set_ylabel("Mass Concentration (mg/mL)")
    axB.set_xlim(-46, 46)
    axB.set_ylim(0, 58)
    axB.legend(loc="upper left", fontsize=7.0, frameon=True, framealpha=0.92)

    # --- Panel C: Direct E/I Symmetry-Breaking (Kp_client & ddG) ---
    axC = fig.add_subplot(gs[0, 2])
    add_panel_label(axC, "C")
    items_C = [
        ("Excit.\nWT", "P20A_08_PSD95_SynGAP1_WT_slab", "SynGAP1", PAL["blue"], ""),
        ("Excit.\n+Prop", "P20A_12_PSD95_SynGAP1_plus_Propofol_slab", "SynGAP1", PAL["vermilion"], "* p=0.014\n(-3.85x)"),
        ("Excit.\n+Sevo", "P20A_13_PSD95_SynGAP1_plus_Sevoflurane_slab", "SynGAP1", PAL["purple"], "* p=0.019\n(-3.44x)"),
        ("Inhib.\nWT", "P20A_14_GPHN_GABRA1_WT_slab", "GABRA1", PAL["gray"], ""),
        ("Inhib.\n+Prop", "P20A_17_GPHN_GABRA1_plus_Propofol_slab", "GABRA1", PAL["teal"], "+5.6%\n(n.s.)"),
        ("Inhib.\n+Etom", "P20A_18_GPHN_GABRA1_plus_Etomidate_slab", "GABRA1", PAL["orange"], "-14.2%\n(n.s.)"),
    ]
    x_pos = np.array([0, 1, 2, 3.4, 4.4, 5.4])
    kps = [cg_by_id[j]["species_detail"][sp]["Kp"] for _, j, sp, _, _ in items_C]
    sems = [cg_by_id[j]["species_detail"][sp]["Kp_SEM"] for _, j, sp, _, _ in items_C]
    cols = [c for _, _, _, c, _ in items_C]
    bars = axC.bar(x_pos, kps, yerr=sems, capsize=3.5, width=0.72, color=cols,
                   edgecolor=PAL["dark"], linewidth=0.8, error_kw={"lw": 1.1})
    axC.axhline(1.0, color="#6C757D", ls="--", lw=1.0, zorder=0)
    axC.axvline(2.7, color="#ADB5BD", ls=":", lw=1.1)
    for x, kp, sem, (_, _, _, col, note) in zip(x_pos, kps, sems, items_C):
        axC.text(x, kp + sem + 0.05, f"{kp:.2f}", ha="center", va="bottom", fontsize=8.0, fontweight="bold")
        if note:
            axC.text(x, kp + sem + 0.23, note, ha="center", va="bottom", fontsize=7.0,
                     color=col if "n.s." not in note else "#495057", fontweight="bold" if "*" in note else "normal")
    axC.text(1.0, 2.75, "EXCITATORY (SynGAP1)", ha="center", fontsize=8.2, fontweight="bold", color=PAL["navy"])
    axC.text(4.4, 2.75, "INHIBITORY (GABRA1)", ha="center", fontsize=8.2, fontweight="bold", color=PAL["teal"])
    axC.set_xticks(x_pos)
    axC.set_xticklabels([it[0] for it in items_C], fontsize=8.0)
    axC.set_ylabel("Client Partition Coefficient, $K_p$ (Core/Dilute)")
    axC.set_title("Opposite E/I Client Partitioning (180 mol Drug)")
    axC.set_ylim(0, 2.95)

    # --- Panel D: Co-localization r_prot_prot & COM Separation ---
    axD = fig.add_subplot(gs[1, 0])
    add_panel_label(axD, "D")
    r_vals = [cg_by_id[j]["r_prot_prot"] for _, j, _, _, _ in items_C]
    r_sems = [cg_by_id[j]["r_prot_prot_block_SEM"] for _, j, _, _, _ in items_C]
    seps = [extra_cg[j]["sep_eq_nm"] for _, j, _, _, _ in items_C]
    axD.bar(x_pos, r_vals, yerr=r_sems, capsize=3.5, width=0.72, color=cols,
            edgecolor=PAL["dark"], linewidth=0.8, error_kw={"lw": 1.1})
    axD.axhline(0.0, color=PAL["dark"], lw=0.9)
    axD.axvline(2.7, color="#ADB5BD", ls=":", lw=1.1)
    for x, rv, rs, sp_nm in zip(x_pos, r_vals, r_sems, seps):
        va = "bottom" if rv >= 0 else "top"
        y_off = rv + rs + 0.04 if rv >= 0 else rv - rs - 0.05
        axD.text(x, y_off, f"{rv:+.2f}\n({sp_nm:.0f}nm)", ha="center", va=va, fontsize=7.2, fontweight="bold")
    axD.annotate("Sign inversion!\n($\\Delta r = -1.00$)", xy=(1.0, -0.52), xytext=(0.15, -0.96),
                 fontsize=7.5, fontweight="bold", color=PAL["vermilion"],
                 bbox=dict(boxstyle="round,pad=0.2", fc="white", alpha=0.90, ec=PAL["vermilion"], lw=0.7),
                 arrowprops=dict(arrowstyle="->", color=PAL["vermilion"], lw=1.1))
    axD.annotate("Enhanced!\n($\\Delta r = +0.41$)", xy=(4.4, 0.56), xytext=(3.65, 0.86),
                 fontsize=7.5, fontweight="bold", color=PAL["teal"],
                 bbox=dict(boxstyle="round,pad=0.2", fc="white", alpha=0.90, ec=PAL["teal"], lw=0.7),
                 arrowprops=dict(arrowstyle="->", color=PAL["teal"], lw=1.1))
    axD.set_xticks(x_pos)
    axD.set_xticklabels([it[0] for it in items_C], fontsize=8.0)
    axD.set_ylabel("Scaffold–Client Colocalization, $r_{\\mathrm{coloc}}$")
    axD.set_title("Colocalization Inversion & COM Separation ($\\Delta z$)")
    axD.set_ylim(-1.12, 1.18)

    # --- Panel E: Excitatory Dose-Response & Pharmacophore Specificity (including Lz=99.3 nm controls!) ---
    axE = fig.add_subplot(gs[1, 1])
    add_panel_label(axE, "E")
    dose_items = [
        ("WT\n(0)", "P20A_08_PSD95_SynGAP1_WT_slab", PAL["blue"]),
        ("Prop\n(60)", "P20C_01_PSD95_SynGAP1_Propofol_0e", "#F1948A"),
        ("Prop\n(180)", "P20A_12_PSD95_SynGAP1_plus_Propofol_slab", PAL["vermilion"]),
        ("Iso\n(60)", "P20C_02_PSD95_SynGAP1_Isoflurane_0e", PAL["orange"]),
        ("Sevo\n(60)", "P20C_03_PSD95_SynGAP1_Sevoflurane_0e", "#BB8FCE"),
        ("Sevo\n(180)", "P20A_13_PSD95_SynGAP1_plus_Sevoflurane_slab", PAL["purple"]),
        ("Ket +1e\n(60)", "P20C_04_PSD95_SynGAP1_Ketamine_plus1e", PAL["teal"]),
    ]
    xd = np.arange(len(dose_items))
    w = 0.36
    kp_sc = [cg_by_id[j]["species_detail"]["PSD95"]["Kp"] for _, j, _ in dose_items]
    kp_sc_sem = [cg_by_id[j]["species_detail"]["PSD95"]["Kp_SEM"] for _, j, _ in dose_items]
    kp_sy = [cg_by_id[j]["species_detail"]["SynGAP1"]["Kp"] for _, j, _ in dose_items]
    kp_sy_sem = [cg_by_id[j]["species_detail"]["SynGAP1"]["Kp_SEM"] for _, j, _ in dose_items]

    axE.bar(xd - w/2, kp_sc, yerr=kp_sc_sem, width=w, capsize=2.5, color=PAL["navy"], alpha=0.82,
            edgecolor=PAL["dark"], lw=0.7, label="PSD-95 Scaffold $K_p$")
    axE.bar(xd + w/2, kp_sy, yerr=kp_sy_sem, width=w, capsize=2.5, color=[it[2] for it in dose_items],
            edgecolor=PAL["dark"], lw=0.7, label="SynGAP1 Client $K_p$ (at PSD-95)")
    axE.axhline(1.0, color="#6C757D", ls="--", lw=0.9)
    # Bracket noting Lz=99.3 nm matched controls
    axE.text(4.6, 4.92, "Matched $L_z$=99.3 nm (60–180 mol)\nSevo-60 & Ket-60 stay condensed!",
             ha="center", va="center", fontsize=7.0,
             bbox=dict(boxstyle="round,pad=0.25", fc="#F8F9FA", ec="#ADB5BD", lw=0.8))
    axE.set_xticks(xd)
    axE.set_xticklabels([it[0] for it in dose_items], fontsize=7.8)
    axE.set_ylabel("Partition Coefficient, $K_p$")
    axE.set_title("Excitatory Dose–Response: Scaffold vs. Client")
    axE.set_ylim(0, 5.45)
    axE.legend(loc="upper left", fontsize=7.1, frameon=True, framealpha=0.94)

    # --- Panel F: Time-Resolved Colocalization Kinetics (0-30 ns) ---
    axF = fig.add_subplot(gs[1, 2])
    add_panel_label(axF, "F")
    axF.axvspan(15.0, 30.0, color="#E9ECEF", alpha=0.55, zorder=0, label="Equilibrated window (15–30 ns)")
    axF.axhline(0.0, color=PAL["dark"], lw=0.8, ls=":")
    traces_F = [
        ("P20A_08_PSD95_SynGAP1_WT_slab", "Excit. WT", PAL["blue"], "-"),
        ("P20A_12_PSD95_SynGAP1_plus_Propofol_slab", "Excit. +Propofol (180)", PAL["vermilion"], "-"),
        ("P20A_13_PSD95_SynGAP1_plus_Sevoflurane_slab", "Excit. +Sevoflurane (180)", PAL["purple"], "--"),
        ("P20C_01_PSD95_SynGAP1_Propofol_0e", "Excit. +Propofol (60)", "#F1948A", "-."),
        ("P20A_14_GPHN_GABRA1_WT_slab", "Inhib. WT", PAL["gray"], ":"),
        ("P20A_17_GPHN_GABRA1_plus_Propofol_slab", "Inhib. +Propofol (180)", PAL["teal"], "-"),
    ]
    for jid, lbl, col, ls in traces_F:
        t = c2[f"{jid}__t_ns"]
        r_ts = c2[f"{jid}__r_ts"]
        # 5-point moving average for clean visual kinetics
        kern = np.ones(5) / 5.0
        r_sm = np.convolve(r_ts, kern, mode="same")
        r_sm[:2], r_sm[-2:] = r_ts[:2], r_ts[-2:]
        axF.plot(t, r_sm, color=col, ls=ls, lw=1.9, label=lbl)
    axF.set_title("Demixing vs. Co-Localization Kinetics (0–30 ns)")
    axF.set_xlabel("Simulation Time (ns)")
    axF.set_ylabel("Instantaneous $r_{\\mathrm{coloc}}(t)$ (5-frame MA)")
    axF.set_xlim(0, 30)
    axF.set_ylim(-0.75, 1.05)
    axF.legend(loc="lower left", fontsize=7.0, ncol=2, frameon=True, framealpha=0.92)

    for ext in ("png", "pdf"):
        fig.savefig(OUT_FIGS / f"Fig1_EI_Differential_Anesthetic_Melting.{ext}", dpi=350)
    plt.close(fig)
    print("Saved Fig1_EI_Differential_Anesthetic_Melting")


# =====================================================================
# FIGURE 2: gnomAD Ancestry Pharmacogenomics (AlphaMissense-Blind IDRs)
# =====================================================================
def make_fig2(cg_by_id, extra_cg, comp_rows, prof, c2):
    fig = plt.figure(figsize=(15.0, 9.8))
    gs = gridspec.GridSpec(2, 2, figure=fig, hspace=0.38, wspace=0.26,
                           left=0.06, right=0.975, top=0.905, bottom=0.08)

    fig.suptitle(
        "AlphaMissense-Blind gnomAD Ancestry IDR Variants Shift Synaptic Condensates & Modulate Propofol Sensitivity",
        fontsize=13.0, fontweight="bold", y=0.972, color=PAL["navy"]
    )
    fig.text(
        0.5, 0.936,
        "Population-enriched IDR missense variants across Excitatory (EAS, ASJ), Inhibitory (AMR), and Presynaptic (AFR, ASJ) condensates",
        ha="center", fontsize=9.2, color="#495057", style="italic"
    )

    # --- Panel A: Excitatory PSD95/SynGAP1 WT vs EAS vs ASJ ---
    axA = fig.add_subplot(gs[0, 0])
    add_panel_label(axA, "A", x=-0.10)
    axA.axvspan(-7.4, 7.4, color="#E9ECEF", alpha=0.6, zorder=0)
    for jid, scaf_sp, cl_sp, lbl, col, ls in [
        ("P20A_08_PSD95_SynGAP1_WT_slab", "PSD95", "SynGAP1", "WT (r=+0.88, Kp=2.06)", PAL["blue"], "-"),
        ("P20A_10_PSD95_SynGAP1_EAS_A1045G_I1115T_slab", "PSD95", "SynGAP1_EAS", "EAS SYNGAP1 A1045G/I1115T (2.7%, r=+0.43)", PAL["orange"], "-"),
        ("P20A_11_PSD95_ASJ_H267R_SynGAP1_slab", "PSD95_H267R", "SynGAP1", "ASJ DLG4 H267R/H270R (0.69%, r=+0.33)", PAL["vermilion"], "--"),
    ]:
        z = prof[f"{jid}__z_nm"]
        p_cl = smooth_periodic(prof[f"{jid}__mean__{cl_sp}"], 3)
        p_sc = smooth_periodic(prof[f"{jid}__mean__{scaf_sp}"], 3)
        axA.plot(z, p_cl, color=col, lw=2.3, ls=ls, label=f"{lbl} [SynGAP1]")
        axA.plot(z, p_sc, color=col, lw=1.3, ls=":", alpha=0.8)
    axA.text(-43, 80, "Solid/dashed = SynGAP1\nDotted = PSD-95 scaffold", fontsize=7.5,
             bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#ADB5BD", lw=0.7))
    axA.annotate("ASJ DLG4 H267R\n($\\Delta q$=+0.89e)\ncollapses PSD-95\n$K_p$: 3.34$\\rightarrow$1.49",
                 xy=(0, 35), xytext=(15, 55), fontsize=7.5, fontweight="bold", color=PAL["vermilion"],
                 bbox=dict(boxstyle="round,pad=0.22", fc="white", alpha=0.90, ec=PAL["vermilion"], lw=0.7),
                 arrowprops=dict(arrowstyle="->", color=PAL["vermilion"], lw=1.1))
    axA.set_title("Excitatory PSD: EAS SYNGAP1 & ASJ DLG4 Variants")
    axA.set_xlabel("Position along slab axis, $z$ (nm)")
    axA.set_ylabel("Mass Concentration (mg/mL)")
    axA.set_xlim(-46, 46)
    axA.set_ylim(0, 96)
    axA.legend(loc="upper right", fontsize=7.2, frameon=True, framealpha=0.92)

    # --- Panel B: Inhibitory GPHN/GABRA1 WT vs AMR N298S ---
    axB = fig.add_subplot(gs[0, 1])
    add_panel_label(axB, "B", x=-0.10)
    axB.axvspan(-7.4, 7.4, color="#E9ECEF", alpha=0.6, zorder=0)
    for jid, scaf_sp, lbl, col, ls in [
        ("P20A_14_GPHN_GABRA1_WT_slab", "GPHN", "WT GPHN/GABRA1 (Kp=1.18, r=$-$0.10)", PAL["teal"], "-"),
        ("P20A_16_GPHN_AMR_N298S_GABRA1_slab", "GPHN_N298S", "AMR GPHN N298S/N280S (1.10%, Kp=0.91, r=$-$0.29)", PAL["magenta"], "--"),
    ]:
        z = prof[f"{jid}__z_nm"]
        p_gab = smooth_periodic(prof[f"{jid}__mean__GABRA1"], 3)
        p_sc = smooth_periodic(prof[f"{jid}__mean__{scaf_sp}"], 3)
        axB.plot(z, p_gab, color=col, lw=2.3, ls=ls, label=f"{lbl} [GABRA1]")
        axB.plot(z, p_sc, color=col, lw=1.4, ls=":", alpha=0.85, label=f"{lbl.split(' ')[0]} {scaf_sp} scaffold")
    axB.annotate("GABRA1 depleted\nfrom GPHN core\n($K_p$: 1.18$\\rightarrow$0.91;\n$c_{\\mathrm{dil}}$: +12.9%)",
                 xy=(0, 19), xytext=(14, 34), fontsize=7.6, fontweight="bold", color=PAL["magenta"],
                 bbox=dict(boxstyle="round,pad=0.22", fc="white", alpha=0.92, ec=PAL["magenta"], lw=0.7),
                 arrowprops=dict(arrowstyle="->", color=PAL["magenta"], lw=1.1))
    axB.set_title("Inhibitory PSD: AMR GPHN p.N298S (= p.N280S)")
    axB.set_xlabel("Position along slab axis, $z$ (nm)")
    axB.set_ylabel("Mass Concentration (mg/mL)")
    axB.set_xlim(-46, 46)
    axB.set_ylim(0, 56)
    axB.legend(loc="upper left", fontsize=7.2, frameon=True, framealpha=0.92)

    # --- Panel C: Presynaptic SYN1 Gene x Drug Pharmacogenomic Interaction ---
    axC = fig.add_subplot(gs[1, 0])
    add_panel_label(axC, "C", x=-0.10)
    syn_jobs = [
        ("WT\nBasal", "P20A_01_SYN1_WT_slab", "SYN1", PAL["blue"]),
        ("WT\n+Prop", "P20A_05_SYN1_WT_plus_Propofol_slab", "SYN1", PAL["sky"]),
        ("WT\n+Iso", "P20A_07_SYN1_WT_plus_Isoflurane_slab", "SYN1", "#85C1E9"),
        ("AFR T567A\nBasal", "P20A_03_SYN1_AFR_T567A_slab", "SYN1_T567A", PAL["orange"]),
        ("AFR T567A\n+Prop", "P20A_06_SYN1_AFR_T567A_plus_Propofol_slab", "SYN1_T567A", PAL["vermilion"]),
        ("ASJ H433Y\nBasal", "P20A_04_SYN1_ASJ_H433Y_slab", "SYN1_H433Y", PAL["purple"]),
    ]
    xs = np.array([0, 1, 2, 3.3, 4.3, 5.6])
    cdils = [cg_by_id[j]["species_detail"][sp]["c_dil"] for _, j, sp, _ in syn_jobs]
    cdil_sems = [cg_by_id[j]["species_detail"][sp]["c_dil_SEM"] for _, j, sp, _ in syn_jobs]
    kps_s = [cg_by_id[j]["species_detail"][sp]["Kp"] for _, j, sp, _ in syn_jobs]
    cols_s = [c for _, _, _, c in syn_jobs]

    axC.bar(xs, cdils, yerr=cdil_sems, capsize=3.5, width=0.72, color=cols_s,
            edgecolor=PAL["dark"], lw=0.8)
    for x, cd, sem, kp in zip(xs, cdils, cdil_sems, kps_s):
        axC.text(x, cd + sem + 0.45, f"{cd:.1f}\n(Kp={kp:.2f})", ha="center", va="bottom",
                 fontsize=7.3, fontweight="bold")
    # Interaction bracket WT vs WT+Prop
    axC.plot([0, 0, 1, 1], [57.0, 58.2, 58.2, 57.0], color=PAL["navy"], lw=1.0)
    axC.text(0.5, 58.5, "$\\Delta c_{\\mathrm{dil}} = -1.30$ mg/mL\n(n.s., p=0.64)", ha="center", va="bottom",
             fontsize=7.2, color=PAL["navy"])
    # Interaction bracket AFR vs AFR+Prop
    axC.plot([3.3, 3.3, 4.3, 4.3], [57.0, 58.2, 58.2, 57.0], color=PAL["vermilion"], lw=1.4)
    axC.text(3.8, 58.5, "$\\Delta c_{\\mathrm{dil}} = -6.60$ mg/mL*\n(5.1x larger! p=0.029)", ha="center", va="bottom",
             fontsize=7.5, fontweight="bold", color=PAL["vermilion"])

    axC.set_xticks(xs)
    axC.set_xticklabels([it[0] for it in syn_jobs], fontsize=8.0)
    axC.set_ylabel("Dilute Saturation Concentration, $c_{\\mathrm{dil}}$ (mg/mL)")
    axC.set_title("Presynaptic SYN1 C-IDR: AFR T567A $\\times$ Propofol PGx Interaction")
    axC.set_ylim(35, 65.5)

    # --- Panel D: Master gnomAD Variant Impact Scorecard ---
    axD = fig.add_subplot(gs[1, 1])
    add_panel_label(axD, "D", x=-0.10)
    variants = [
        ("AFR SYN1 p.T567A\n(AF 4.74% AFR | Basal)", "P20A_01_SYN1_WT_slab", "P20A_03_SYN1_AFR_T567A_slab", "SYN1_T567A", PAL["orange"]),
        ("AFR SYN1 p.T567A\n(+Propofol vs Basal)", "P20A_03_SYN1_AFR_T567A_slab", "P20A_06_SYN1_AFR_T567A_plus_Propofol_slab", "SYN1_T567A", PAL["teal"]),
        ("ASJ SYN1 p.H433Y\n(AF 1.37% ASJ | Basal)", "P20A_01_SYN1_WT_slab", "P20A_04_SYN1_ASJ_H433Y_slab", "SYN1_H433Y", PAL["gray"]),
        ("EAS SYNGAP1 A1045G/I1115T\n(AF 2.70%/2.54% EAS)", "P20A_08_PSD95_SynGAP1_WT_slab", "P20A_10_PSD95_SynGAP1_EAS_A1045G_I1115T_slab", "SynGAP1_EAS", PAL["vermilion"]),
        ("ASJ DLG4 p.H267R (H270R)\n(AF 0.69% ASJ)", "P20A_08_PSD95_SynGAP1_WT_slab", "P20A_11_PSD95_ASJ_H267R_SynGAP1_slab", "SynGAP1", PAL["red"]),
        ("AMR GPHN p.N298S (N280S)\n(AF 1.10% AMR)", "P20A_14_GPHN_GABRA1_WT_slab", "P20A_16_GPHN_AMR_N298S_GABRA1_slab", "GABRA1", PAL["magenta"]),
    ]
    comp_map = {(c["ref_job"], c["test_job"]): c for c in comp_rows}
    yv = np.arange(len(variants))[::-1]
    ddgs = [comp_map[(r1, r2)]["ddG_kJ_mol"] for _, r1, r2, _, _ in variants]
    vcols = [c for _, _, _, _, c in variants]
    axD.barh(yv, ddgs, height=0.60, color=vcols, edgecolor=PAL["dark"], lw=0.8)
    axD.axvline(0.0, color=PAL["dark"], lw=1.0)
    for y, ddg, (_, r1, r2, _, _) in zip(yv, ddgs, variants):
        c = comp_map[(r1, r2)]
        dr = c["dr"]
        dr_txt = f" | $\\Delta r$={dr:+.2f}" if (dr is not None and not (isinstance(dr, float) and math.isnan(dr))) else ""
        p_txt = "*" if c["block_Welch_p_Kp"] < 0.05 else ""
        ha = "left" if ddg >= 0 else "right"
        x_off = ddg + 0.03 if ddg >= 0 else ddg - 0.03
        axD.text(x_off, y, f"{ddg:+.2f} kJ/mol{p_txt}{dr_txt}", va="center", ha=ha, fontsize=7.6, fontweight="bold")
    axD.set_yticks(yv)
    axD.set_yticklabels([v[0] for v in variants], fontsize=7.8)
    axD.set_xlabel("Condensate Transfer Free Energy Shift, $\\Delta\\Delta G$ (kJ/mol)\n($<0$: Stabilizing | $>0$: Destabilizing)")
    axD.set_title("gnomAD Ancestry Variant Thermodynamic Scorecard")
    axD.set_xlim(-0.82, 1.50)

    for ext in ("png", "pdf"):
        fig.savefig(OUT_FIGS / f"Fig2_gnomAD_Ancestry_Pharmacogenomics.{ext}", dpi=350)
    plt.close(fig)
    print("Saved Fig2_gnomAD_Ancestry_Pharmacogenomics")


# =====================================================================
# FIGURE 3: Suite P20C Interfacial vs Core Partitioning & Melting Paradox
# =====================================================================
def make_fig3(cg_by_id, extra_cg, comp_rows, prof, c2):
    t4 = pd.read_csv(OUT_TABLES / "Table4_Anesthetic_Partitioning_Core_vs_Interface_DeltaG.csv")
    t4c = t4[t4["suite"] == "P20C_Anesthetic_Partitioning"].copy()

    fig = plt.figure(figsize=(16.0, 10.0))
    gs = gridspec.GridSpec(2, 3, figure=fig, hspace=0.38, wspace=0.29,
                           left=0.055, right=0.98, top=0.91, bottom=0.075)

    fig.suptitle(
        "Suite P20C Anesthetic Partitioning: Interfacial Surfactant vs. Core Penetration Resolves High-Dose Melting Paradox",
        fontsize=13.2, fontweight="bold", y=0.975, color=PAL["navy"]
    )
    fig.text(
        0.5, 0.940,
        "Peak-centered profiles (60 tracer molecules, 30 ns) reveal core-excluded neutral surfactants (Sevoflurane/Isoflurane), interfacial Propofol, core-penetrating Ketamine (+1e), and Donnan-excluded Lidocaine (+1e)",
        ha="center", fontsize=8.8, color="#495057", style="italic"
    )

    def plot_drug_panel(ax, jobs_spec, title, panel_lbl):
        add_panel_label(ax, panel_lbl)
        # Shade core & interface zones
        ax.axvspan(-7.4, 7.4, color="#D6EAF8", alpha=0.45, zorder=0, label="Dense core")
        ax.axvspan(-22.0, -7.4, color="#FCF3CF", alpha=0.45, zorder=0, label="Interface shell")
        ax.axvspan(7.4, 22.0, color="#FCF3CF", alpha=0.45, zorder=0)
        ax.axhline(1.0, color="#6C757D", ls="--", lw=0.9)

        ax2 = ax.twinx()
        ax2.spines["top"].set_visible(False)
        ax2.spines["right"].set_color("#ADB5BD")
        ax2.tick_params(axis="y", colors="#6C757D", labelsize=7.8)

        for idx, (jid, drug_nm, col, ls) in enumerate(jobs_spec):
            z = prof[f"{jid}__z_nm"]
            sh = int(prof[f"{jid}__shift_prot"][0])
            tp = np.roll(prof[f"{jid}__tot_prot"], sh)
            dp = np.roll(prof[f"{jid}__mean__{drug_nm}"], sh)
            dil_idx = np.r_[0:14, 66:80]
            dp_norm = smooth_periodic(dp / np.mean(dp[dil_idx]), 5)
            if idx == 0:
                ax2.fill_between(z, 0, smooth_periodic(tp, 3), color="#CED4DA", alpha=0.28, zorder=0)
                ax2.set_ylabel("Total Protein (mg/mL)", fontsize=8.0, color="#6C757D")
                ax2.set_ylim(0, max(125, float(np.max(tp)) * 1.45))
            r_row = t4c[t4c["job_id"] == jid].iloc[0]
            ax.plot(z, dp_norm, color=col, lw=2.2, ls=ls,
                    label=f"{drug_nm} (core={r_row['Kp_core_peak_centered']:.2f}, if={r_row['Kp_interface_pk']:.2f})")

        ax.set_title(title)
        ax.set_xlabel("Distance from protein density peak, $z - z_{\\mathrm{peak}}$ (nm)")
        ax.set_ylabel("Normalized Drug Density, $c(z) / c_{\\mathrm{dil}}$")
        ax.set_xlim(-46, 46)
        ax.set_ylim(0.75, 1.36)
        ax.legend(loc="upper left", fontsize=7.0, frameon=True, framealpha=0.94)

    # Panel A: Neutral anesthetics in Excitatory PSD95/SynGAP1
    plot_drug_panel(
        fig.add_subplot(gs[0, 0]),
        [
            ("P20C_01_PSD95_SynGAP1_Propofol_0e", "Propofol", PAL["vermilion"], "-"),
            ("P20C_02_PSD95_SynGAP1_Isoflurane_0e", "Isoflurane", PAL["orange"], "--"),
            ("P20C_03_PSD95_SynGAP1_Sevoflurane_0e", "Sevoflurane", PAL["purple"], "-."),
        ],
        "Neutral Anesthetics in PSD-95/SynGAP1", "A"
    )

    # Panel B: Cationic Ketamine (+1e) in PSD95/SynGAP1
    axB = fig.add_subplot(gs[0, 1])
    plot_drug_panel(
        axB,
        [("P20C_04_PSD95_SynGAP1_Ketamine_plus1e", "Ketamine", PAL["teal"], "-")],
        "Cationic Ketamine (+1e) in PSD-95/SynGAP1", "B"
    )
    axB.annotate("Dense-core\npenetration (+8.2%)\n$\\Delta G_{\\mathrm{core}}=-0.20$ kJ/mol",
                 xy=(0, 1.09), xytext=(11, 1.23), fontsize=7.4, fontweight="bold", color=PAL["teal"],
                 bbox=dict(boxstyle="round,pad=0.22", fc="white", alpha=0.90, ec=PAL["teal"], lw=0.7),
                 arrowprops=dict(arrowstyle="->", color=PAL["teal"], lw=1.1))

    # Panel C: Etomidate in GPHN/GABRA1 & Lidocaine (+1e) in SYN1 (+5.03 mV Donnan!)
    axC = fig.add_subplot(gs[0, 2])
    plot_drug_panel(
        axC,
        [
            ("P20C_05_GPHN_GABRA1_Etomidate_0e", "Etomidate", PAL["blue"], "-"),
            ("P20C_06_SYN1_Lidocaine_plus1e", "Lidocaine", PAL["magenta"], "-"),
        ],
        "Etomidate (GPHN) & Lidocaine +1e (SYN1)", "C"
    )
    axC.annotate("Donnan-excluded ring!\n(SYN1 $V_m=+5.03$ mV;\ninterface +9.1%)",
                 xy=(14, 1.10), xytext=(10, 1.23), fontsize=7.3, fontweight="bold", color=PAL["magenta"],
                 bbox=dict(boxstyle="round,pad=0.22", fc="white", alpha=0.92, ec=PAL["magenta"], lw=0.7),
                 arrowprops=dict(arrowstyle="->", color=PAL["magenta"], lw=1.1))

    # --- Panel D: Core vs Interface DeltaG bar chart across all 6 P20C drugs ---
    axD = fig.add_subplot(gs[1, 0])
    add_panel_label(axD, "D")
    drugs_ord = ["Propofol", "Isoflurane", "Sevoflurane", "Ketamine", "Etomidate", "Lidocaine"]
    t4c_ord = t4c.set_index("anesthetic").loc[drugs_ord].reset_index()
    xd = np.arange(len(drugs_ord))
    w = 0.36
    dg_core = t4c_ord["dG_core_pk_kJ_mol"].values
    dg_iface = t4c_ord["dG_iface_pk_kJ_mol"].values
    # Propagate SEM to dG: sigma_dG = RT * sigma_Kp / Kp
    RT = 2.5787
    se_core = RT * t4c_ord["Kp_core_pk_SEM"].values / t4c_ord["Kp_core_peak_centered"].values
    se_iface = RT * t4c_ord["Kp_iface_pk_SEM"].values / t4c_ord["Kp_interface_pk"].values

    axD.bar(xd - w/2, dg_core, yerr=se_core, width=w, capsize=2.8, color=PAL["navy"], alpha=0.85,
            edgecolor=PAL["dark"], lw=0.7, label="Dense Core $\\Delta G_{\\mathrm{core}}$")
    axD.bar(xd + w/2, dg_iface, yerr=se_iface, width=w, capsize=2.8, color=PAL["orange"], alpha=0.90,
            edgecolor=PAL["dark"], lw=0.7, label="Interface Shell $\\Delta G_{\\mathrm{iface}}$")
    axD.axhline(0.0, color=PAL["dark"], lw=0.9)
    lbls_D = ["Prop\n(0e)", "Iso\n(0e)", "Sevo\n(0e)", "Ket\n(+1e)", "Etom\n(0e)", "Lido\n(+1e)"]
    axD.set_xticks(xd)
    axD.set_xticklabels(lbls_D, fontsize=8.0)
    axD.set_ylabel("Transfer Free Energy, $\\Delta G$ (kJ/mol)\n($<0$: Enriched | $>0$: Depleted)")
    axD.set_title("Peak-Centered Core vs. Interfacial $\\Delta G$")
    axD.set_ylim(-0.55, 0.92)
    axD.legend(loc="upper right", fontsize=7.5, frameon=True, framealpha=0.92)

    # --- Panel E: Interfacial-to-Core Ratio vs Stickiness lambda ---
    axE = fig.add_subplot(gs[1, 1])
    add_panel_label(axE, "E")
    axE.axhline(1.0, color="#6C757D", ls="--", lw=1.0)
    axE.fill_between([0.50, 0.92], 1.0, 1.28, color="#FEF9E7", alpha=0.55, zorder=0)
    axE.fill_between([0.50, 0.92], 0.86, 1.0, color="#E8F8F5", alpha=0.55, zorder=0)
    axE.text(0.51, 1.250, "Interfacial Surfactant / Core-Excluded Regime", fontsize=7.6, color="#9A7D0A", fontweight="bold")
    axE.text(0.91, 0.875, "Dense-Core Penetration Regime", ha="right", fontsize=7.6, color="#117864", fontweight="bold")

    offsets_E = {
        "Propofol": (-0.015, 0.015),
        "Isoflurane": (0.012, 0.010),
        "Sevoflurane": (0.012, -0.005),
        "Ketamine": (0.012, -0.005),
        "Etomidate": (0.012, -0.018),
        "Lidocaine": (0.012, 0.005),
    }
    for _, r in t4c_ord.iterrows():
        nm = r["anesthetic"]
        is_cat = r["charge_e"] > 0
        mk = "^" if is_cat else "o"
        col = PAL["teal"] if nm == "Ketamine" else (PAL["magenta"] if nm == "Lidocaine" else PAL["vermilion"])
        axE.scatter(r["lambda_bead"], r["iface_to_core_ratio_pk"], s=110, marker=mk,
                    color=col, edgecolor=PAL["dark"], lw=1.0, zorder=4)
        dx, dy = offsets_E[nm]
        axE.text(r["lambda_bead"] + dx, r["iface_to_core_ratio_pk"] + dy,
                 f"{nm}\n({r['iface_to_core_ratio_pk']:.2f}x)", fontsize=7.6, fontweight="bold", color=PAL["dark"])
    legend_E = [
        Line2D([0], [0], marker="o", color="w", markerfacecolor=PAL["vermilion"], markeredgecolor=PAL["dark"], markersize=8, label="Neutral (0e)"),
        Line2D([0], [0], marker="^", color="w", markerfacecolor=PAL["teal"], markeredgecolor=PAL["dark"], markersize=8, label="Cationic (+1e, anionic host)"),
        Line2D([0], [0], marker="^", color="w", markerfacecolor=PAL["magenta"], markeredgecolor=PAL["dark"], markersize=8, label="Cationic (+1e, +5mV SYN1)"),
    ]
    axE.legend(handles=legend_E, loc="lower left", fontsize=7.1, frameon=True, framealpha=0.92)
    axE.set_xlabel("Anesthetic Bead Stickiness Parameter, $\\lambda$ (CALVADOS-2)")
    axE.set_ylabel("Interfacial / Core Ratio ($c_{\\mathrm{iface}} / c_{\\mathrm{core}}$)")
    axE.set_title("Partitioning Regimes: Stickiness vs. Surface Preference")
    axE.set_xlim(0.50, 0.92)
    axE.set_ylim(0.86, 1.28)

    # --- Panel F: Resolving the Paradox — Hydrophobic Bead Load vs Excitatory Destabilization ---
    axF = fig.add_subplot(gs[1, 2])
    add_panel_label(axF, "F")
    # Plot Excitatory SynGAP1 ddG (kJ/mol) vs Total Neutral Hydrophobic Load = (n_drug * 2 * lambda) / n_protein_mols
    paradox_pts = [
        ("WT (0)", 0, 0.0, 0.0, 0.876, PAL["blue"]),
        ("Ket +1e (60)", 60, 0.66, 0.44, 0.543, PAL["teal"]),
        ("Sevo (60)", 60, 0.65, -1.00, 0.650, "#BB8FCE"),
        ("Iso (60)", 60, 0.68, 0.99, 0.260, PAL["orange"]),
        ("Prop (60)", 60, 0.86, 2.87, -0.396, "#F1948A"),
        ("Sevo (180)", 180, 0.65, 3.19, -0.342, PAL["purple"]),
        ("Prop (180)", 180, 0.86, 3.47, -0.122, PAL["vermilion"]),
    ]
    axF.axhline(0.0, color="#6C757D", ls="--", lw=0.9)
    axF.axhspan(2.2, 4.2, color="#FDEDEC", alpha=0.55, zorder=0)
    axF.text(0.2, 3.85, "Excitatory Demixing / Melting Regime ($r_{\\mathrm{coloc}} < 0$)", fontsize=7.6,
             color=PAL["red"], fontweight="bold")
    loads = [(n * 2.0 * lam) / 48.0 for _, n, lam, _, _, _ in paradox_pts]
    ddgs_f = [d for _, _, _, d, _, _ in paradox_pts]
    for (lbl, n, lam, ddg, rv, col), ld in zip(paradox_pts, loads):
        axF.scatter(ld, ddg, s=115, color=col, edgecolor=PAL["dark"], lw=1.0, zorder=4)
        oy = 0.20 if lbl not in ("Sevo (60)", "Prop (180)") else (-0.42 if "Sevo (60)" in lbl else -0.52)
        ox = -0.65 if "Prop (180)" in lbl else 0.14
        axF.text(ld + ox, ddg + oy, f"{lbl}\n(r={rv:+.2f})", fontsize=7.3, fontweight="bold", color=PAL["dark"])
    # Connect Propofol 0->60->180 and Sevoflurane 0->60->180
    axF.plot([loads[0], loads[4], loads[6]], [ddgs_f[0], ddgs_f[4], ddgs_f[6]], color=PAL["vermilion"], lw=1.4, ls="--", alpha=0.75)
    axF.plot([loads[0], loads[2], loads[5]], [ddgs_f[0], ddgs_f[2], ddgs_f[5]], color=PAL["purple"], lw=1.4, ls=":", alpha=0.75)
    axF.set_xlabel("Hydrophobic Cosolvent Load ($2 N_{\\mathrm{drug}} \\lambda / N_{\\mathrm{protein}}$)")
    axF.set_ylabel("SynGAP1 Destabilization, $\\Delta\\Delta G$ (kJ/mol)")
    axF.set_title("Paradox Resolved: Cosolvent Load Drives Demixing")
    axF.set_xlim(-0.3, 8.1)
    axF.set_ylim(-1.6, 4.2)

    for ext in ("png", "pdf"):
        fig.savefig(OUT_FIGS / f"Fig3_P20C_Anesthetic_Partitioning_Core_vs_Interface.{ext}", dpi=350)
    plt.close(fig)
    print("Saved Fig3_P20C_Anesthetic_Partitioning_Core_vs_Interface")


def main():
    cg_by_id, extra_cg, comp_rows, prof, c2 = load_caches()
    make_fig1(cg_by_id, extra_cg, comp_rows, prof, c2)
    make_fig2(cg_by_id, extra_cg, comp_rows, prof, c2)
    make_fig3(cg_by_id, extra_cg, comp_rows, prof, c2)


if __name__ == "__main__":
    main()
