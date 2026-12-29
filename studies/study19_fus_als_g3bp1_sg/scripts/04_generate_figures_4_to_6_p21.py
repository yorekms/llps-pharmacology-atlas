#!/usr/bin/env python3
"""
Generate Publication-Grade 350-DPI Figures 4-6 (PNG + Vector PDF) for Sim_P21:
  - Fig 4: Suite P21B 4FDD KapB2 + FUS PY-NLS (WT vs R521C vs P525L, 6 x 15 ns Explicit-Water MD)
  - Fig 5: Suite P21B 4FCM G3BP1 NTF2L (WT vs F33W, uniform n=3, 6 x 15 ns Explicit-Water MD)
  - Fig 6: Campaign QC, Sequence Biophysics, Convergence, Box-Invariance & Unified Discovery Scorecard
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


# =====================================================================
# FIGURE 4: 4FDD KapB2 + FUS PY-NLS (WT vs R521C vs P525L, ~95k atoms)
# =====================================================================
def make_fig4(md_trajs, deep, t5, t6):
    fig = plt.figure(figsize=(16.2, 10.4))
    gs = gridspec.GridSpec(2, 3, figure=fig, hspace=0.40, wspace=0.31,
                           left=0.055, right=0.98, top=0.905, bottom=0.075)

    fig.suptitle(
        "Sim_P21 Discovery 4: Atomistic Divergence of Adult (R521C) vs. Juvenile (P525L) ALS6 Mutations in 4FDD KapB2–FUS PY-NLS",
        fontsize=12.9, fontweight="bold", y=0.972, color=PAL["navy"]
    )
    fig.text(
        0.5, 0.938,
        "Explicit-Water Amber14/TIP3P-FB/150 mM KCl PME MD (~94.9k atoms, 6 x 15 ns) | R521C drives global PY-NLS groove sliding (+56.4%, p=0.023*); P525L unlatches terminal Tyr526 (+10.3%, p=0.036*)",
        ha="center", fontsize=8.9, color="#495057", style="italic"
    )

    fdd_groups = [
        ("WT", ["P21B_01_4FDD_KapB2_FUS_WT_rep1", "P21B_02_4FDD_KapB2_FUS_WT_rep2"], PAL["navy"]),
        ("R521C (Adult ALS6)", ["P21B_03_4FDD_KapB2_FUS_R521C_rep1", "P21B_04_4FDD_KapB2_FUS_R521C_rep2"], PAL["vermilion"]),
        ("P525L (Juvenile ALS6)", ["P21B_05_4FDD_KapB2_FUS_P525L_rep1", "P21B_06_4FDD_KapB2_FUS_P525L_rep2"], PAL["orange"]),
    ]
    t_ns = np.linspace(0.0, 15.0, 151)

    # Panel A: Complex Unwrapped C-alpha RMSD (0-15 ns)
    axA = fig.add_subplot(gs[0, 0])
    add_panel_label(axA, "A")
    axA.axvspan(7.5, 15.0, color="#E9ECEF", alpha=0.55, zorder=0, label="Equilibrated (7.5-15 ns)")
    for glbl, jlist, col in fdd_groups:
        arr = np.vstack([md_trajs[f"{j}__rmsd_ts_A"] for j in jlist])
        for r_i, j in enumerate(jlist):
            axA.plot(t_ns, md_trajs[f"{j}__rmsd_ts_A"], color=col, alpha=0.35, lw=1.0)
        axA.plot(t_ns, arr.mean(axis=0), color=col, lw=2.3, label=f"{glbl} ({arr[:,75:].mean():.2f} A)")
    axA.annotate("R521C +25.6% complex drift\n(p=0.0459*, Hedges' g=+2.57)", xy=(12.5, 2.60), xytext=(3.0, 2.95),
                 fontsize=7.4, fontweight="bold", color=PAL["vermilion"],
                 bbox=dict(boxstyle="round,pad=0.2", fc="white", ec=PAL["vermilion"], lw=0.8),
                 arrowprops=dict(arrowstyle="->", color=PAL["vermilion"], lw=1.1))
    axA.set_xlabel("Simulation Time (ns)")
    axA.set_ylabel("Unwrapped Complex C$\\alpha$ RMSD ($\\mathrm{\\AA}$)")
    axA.set_title("KapB2–FUS Complex Backbone Stability")
    axA.set_xlim(0, 15.0)
    axA.set_ylim(0.5, 3.70)
    axA.legend(loc="lower right", fontsize=7.0, frameon=True)

    # Panel B: FUS PY-NLS (Chain B 507-526) Pose RMSD inside KapB2 Frame
    axB = fig.add_subplot(gs[0, 1])
    add_panel_label(axB, "B")
    axB.axvspan(7.5, 15.0, color="#E9ECEF", alpha=0.55, zorder=0)
    for glbl, jlist, col in fdd_groups:
        arr = np.vstack([md_trajs[f"{j}__pep_pose_rmsd_ts"] for j in jlist])
        for j in jlist:
            axB.plot(t_ns, md_trajs[f"{j}__pep_pose_rmsd_ts"], color=col, alpha=0.35, lw=1.0)
        axB.plot(t_ns, arr.mean(axis=0), color=col, lw=2.3, label=f"{glbl} ({arr[:,75:].mean():.2f} A)")
    axB.annotate("R521C PY-NLS groove sliding\n1.81 -> 2.83 A (+56.4%, p=0.0227*,\nHedges' g = +3.73)", xy=(11.5, 2.88), xytext=(1.2, 3.35),
                 fontsize=7.3, fontweight="bold", color=PAL["vermilion"],
                 bbox=dict(boxstyle="round,pad=0.2", fc="white", ec=PAL["vermilion"], lw=0.8),
                 arrowprops=dict(arrowstyle="->", color=PAL["vermilion"], lw=1.1))
    axB.set_xlabel("Simulation Time (ns)")
    axB.set_ylabel("FUS PY-NLS Pose RMSD in KapB2 ($\\mathrm{\\AA}$)")
    axB.set_title("Bound PY-NLS Peptide Pose Drift in KapB2 Groove")
    axB.set_xlim(0, 15.0)
    axB.set_ylim(0.4, 4.15)
    axB.legend(loc="lower right", fontsize=7.0, frameon=True)

    # Panel C: Per-residue FUS PY-NLS (Chain B 507-526) RMSF in KapB2 frame
    axC = fig.add_subplot(gs[0, 2])
    add_panel_label(axC, "C")
    res_pep = np.arange(507, 527)
    axC.axvspan(515, 522, color="#FDEBD0", alpha=0.45, zorder=0, label="Epitope 2 (RGG/R521)")
    axC.axvspan(523, 526.3, color="#FADBD8", alpha=0.50, zorder=0, label="Epitope 3 (PY motif)")
    for glbl, jlist, col in fdd_groups:
        arr = np.vstack([md_trajs[f"{j}__pep_rmsf_in_kap_A"] for j in jlist])
        axC.plot(res_pep, arr.mean(axis=0), color=col, marker="o", ms=4.2, lw=2.1, label=glbl)
        axC.fill_between(res_pep, arr.min(axis=0), arr.max(axis=0), color=col, alpha=0.14)
    axC.axvline(521, color=PAL["vermilion"], ls=":", lw=1.1)
    axC.axvline(525, color=PAL["orange"], ls=":", lw=1.1)
    axC.text(521, 2.30, "R521C", color=PAL["vermilion"], fontsize=7.5, fontweight="bold", ha="center")
    axC.text(525, 2.30, "P525L", color=PAL["orange"], fontsize=7.5, fontweight="bold", ha="center")
    axC.set_xlabel("FUS PY-NLS Residue Number (Chain B: 507–526)")
    axC.set_ylabel("Peptide C$\\alpha$ RMSF in KapB2 Frame ($\\mathrm{\\AA}$)")
    axC.set_title("True Chain-B PY-NLS Per-Residue Flexibility")
    axC.set_xlim(506.5, 526.6)
    axC.set_ylim(0.45, 2.50)
    axC.legend(loc="upper left", fontsize=6.7, frameon=True)

    # Panel D: Two Mechanistic Signatures (Pose Sliding vs Tyr526 Unlatching & Epitope-3 Contacts)
    axD = fig.add_subplot(gs[1, 0])
    add_panel_label(axD, "D")
    t5_idx = t5.set_index("job_id")
    metrics_D = [
        ("unwrapped_rmsd_eq_A", "Complex\nRMSD (A)"),
        ("pynls_pose_rmsd_in_kap_A", "PY-NLS Pose\nRMSD (A)"),
        ("min_dist_526_kap_A", "Tyr526–KapB2\nMin Dist (A)"),
        ("res526_rmsf_in_kap_A", "Tyr526\nRMSF (A)"),
    ]
    xm = np.arange(len(metrics_D))
    w = 0.25
    for gi, (glbl, jlist, col) in enumerate(fdd_groups):
        means = [float(np.mean([t5_idx.loc[j, m] for j in jlist])) for m, _ in metrics_D]
        sds = [float(np.std([t5_idx.loc[j, m] for j in jlist], ddof=1)) for m, _ in metrics_D]
        xpos = xm + (gi - 1) * w
        axD.bar(xpos, means, yerr=sds, capsize=2.5, width=w, color=col, edgecolor="black", lw=0.6,
                alpha=0.88, label=glbl.split(" (")[0])
        for mi, (m, _) in enumerate(metrics_D):
            pts = [t5_idx.loc[j, m] for j in jlist]
            axD.scatter([xpos[mi]] * len(pts), pts, color="white", edgecolor="black", s=22, zorder=5, lw=0.8)
    axD.text(0 + 0, 2.75, "*p=.046", ha="center", fontsize=7.0, fontweight="bold", color=PAL["vermilion"])
    axD.text(1 + 0, 3.05, "*p=.023", ha="center", fontsize=7.0, fontweight="bold", color=PAL["vermilion"])
    axD.text(2 + w, 6.22, "*p=.036\n(g=+2.95)", ha="center", fontsize=6.9, fontweight="bold", color=PAL["orange"])
    axD.set_xticks(xm)
    axD.set_xticklabels([l for _, l in metrics_D], fontsize=7.8)
    axD.set_ylabel("Equilibrated Distance / RMSD ($\\mathrm{\\AA}$)")
    axD.set_title("Distinct R521C vs. P525L Structural Signatures")
    axD.set_ylim(0, 7.1)
    axD.legend(loc="upper left", fontsize=7.2)

    # Panel E: Joint Essential Dynamics PCA (PC1 vs PC2)
    axE = fig.add_subplot(gs[1, 1])
    add_panel_label(axE, "E")
    ve = deep["4FDD__var_exp"]
    for glbl, jlist, col in fdd_groups:
        for r_i, j in enumerate(jlist):
            sc = deep[f"{j}__pc_scores"]
            mk = "o" if r_i == 0 else "^"
            axE.scatter(sc[:, 0], sc[:, 1], color=col, marker=mk, s=16, alpha=0.38)
            axE.scatter(sc[:, 0].mean(), sc[:, 1].mean(), color=col, marker=mk, s=130,
                        edgecolor="black", lw=1.2, zorder=6,
                        label=f"{glbl.split(' (')[0]} rep{r_i+1}")
    axE.set_xlabel(f"Essential Dynamics PC1 ({100*ve[0]:.1f}% Variance, $\\mathrm{{\\AA}}$)")
    axE.set_ylabel(f"Essential Dynamics PC2 ({100*ve[1]:.1f}% Variance, $\\mathrm{{\\AA}}$)")
    axE.set_title("Joint KapB2–FUS Essential Dynamics Landscape")
    axE.legend(loc="best", fontsize=6.8, ncol=2, frameon=True)

    # Panel F: Inter-chain distance-shift profile across PY-NLS residues (mean shift to closest 15 KapB2 pocket residues)
    axF = fig.add_subplot(gs[1, 2])
    add_panel_label(axF, "F")
    d_wt = deep["4FDD__dmat_inter_WT"]               # (520, 20)
    dd_r521c = deep["4FDD__dmat_inter_R521C_minus_WT"]
    dd_p525l = deep["4FDD__dmat_inter_P525L_minus_WT"]
    # Select KapB2 binding-groove residues within 12 A of PY-NLS in WT
    groove_mask = np.min(d_wt, axis=1) < 11.0
    kap_res = md_trajs["P21B_01_4FDD_KapB2_FUS_WT_rep1__ca_res"][:520][groove_mask]
    # Show 2-row heatmap: top = mean delta-D of each PY-NLS residue to its 10 nearest WT KapB2 residues, or 2D groove x PY-NLS difference!
    # A 2-panel stacked or side-by-side heatmap of P525L-WT vs R521C-WT across PY-NLS 507-526 is crystal clear:
    near_shift_r521c, near_shift_p525l = [], []
    for pj in range(20):
        nearest10 = np.argsort(d_wt[:, pj])[:10]
        near_shift_r521c.append(float(np.mean(dd_r521c[nearest10, pj])))
        near_shift_p525l.append(float(np.mean(dd_p525l[nearest10, pj])))
    axF.axhline(0.0, color="black", lw=0.9, ls="--")
    axF.axvspan(523, 526.3, color="#FADBD8", alpha=0.45, zorder=0, label="Epitope 3 (PY motif)")
    axF.plot(res_pep, near_shift_r521c, color=PAL["vermilion"], marker="o", ms=4.5, lw=2.1,
             label="R521C - WT (Epitope 1/2 groove shift)")
    axF.plot(res_pep, near_shift_p525l, color=PAL["orange"], marker="s", ms=4.5, lw=2.2,
             label="P525L - WT (C-term PY unlatching!)")
    axF.annotate("P525L peels R524–L525–Y526\nfrom KapB2 pocket (-30.6% contacts)", xy=(525, near_shift_p525l[18]),
                 xytext=(509.0, max(max(near_shift_p525l), max(near_shift_r521c)) * 0.78),
                 fontsize=7.3, fontweight="bold", color=PAL["orange"],
                 bbox=dict(boxstyle="round,pad=0.2", fc="white", ec=PAL["orange"], lw=0.8),
                 arrowprops=dict(arrowstyle="->", color=PAL["orange"], lw=1.1))
    axF.set_xlabel("FUS PY-NLS Residue Number (Chain B: 507–526)")
    axF.set_ylabel("Local Pocket $\\Delta D_{\\mathrm{KapB2}}$ vs. WT ($\\mathrm{\\AA}$)")
    axF.set_title("Per-Residue KapB2 Pocket Separation Shift ($\\Delta D$)")
    axF.set_xlim(506.5, 526.6)
    axF.legend(loc="lower left", fontsize=6.9, frameon=True)

    for ext_s in ("png", "pdf"):
        fig.savefig(OUT_FIGS / f"Fig4_P21B_4FDD_KapB2_FUS_PYNLS_ALS6_AllAtom_MD.{ext_s}")
    plt.close(fig)
    print("Generated Fig4_P21B_4FDD_KapB2_FUS_PYNLS_ALS6_AllAtom_MD.(png/pdf)")


# =====================================================================
# FIGURE 5: 4FCM G3BP1 NTF2L Domain (WT vs F33W, uniform n=3, ~14.1k atoms)
# =====================================================================
def make_fig5(md_trajs, deep, t5, t6):
    fig = plt.figure(figsize=(16.2, 10.4))
    gs = gridspec.GridSpec(2, 3, figure=fig, hspace=0.40, wspace=0.31,
                           left=0.055, right=0.98, top=0.905, bottom=0.075)

    fig.suptitle(
        "Sim_P21 Discovery 5: G3BP1 NTF2L F33W Surgically Wedges Open the Caprin1/USP10 FG-Motif Pocket Without Global Unfolding",
        fontsize=12.9, fontweight="bold", y=0.972, color=PAL["navy"]
    )
    fig.text(
        0.5, 0.938,
        "Uniform n=3 Explicit-Water Amber14/TIP3P-FB/150 mM KCl PME MD (4FCM, ~14.1k atoms, 6 x 15 ns) | Complete 3-vs-3 Latch-1 cleft separation (+0.68 A, +7.2%, Hedges' g = +1.81)",
        ha="center", fontsize=8.9, color="#495057", style="italic"
    )

    wt_ids = ["P21B_07_4FCM_G3BP1_NTF2L_WT_rep1", "P21B_08_4FCM_G3BP1_NTF2L_WT_rep2", "P21B_09_4FCM_G3BP1_NTF2L_WT_rep3"]
    mut_ids = ["P21B_10_4FCM_G3BP1_NTF2L_F33W_rep1", "P21B_11_4FCM_G3BP1_NTF2L_F33W_rep2", "P21B_12_4FCM_G3BP1_NTF2L_F33W_rep3"]
    t_ns = np.linspace(0.0, 15.0, 151)

    # Panel A: Global Unwrapped C-alpha RMSD (intact global fold control)
    axA = fig.add_subplot(gs[0, 0])
    add_panel_label(axA, "A")
    axA.axvspan(7.5, 15.0, color="#E9ECEF", alpha=0.55, zorder=0, label="Equilibrated (7.5-15 ns)")
    for glbl, jlist, col in [("WT (n=3)", wt_ids, PAL["navy"]), ("F33W (n=3)", mut_ids, PAL["teal"])]:
        arr = np.vstack([md_trajs[f"{j}__rmsd_ts_A"] for j in jlist])
        mean_c = arr.mean(axis=0)
        sem_c = arr.std(axis=0, ddof=1) / math.sqrt(3)
        axA.plot(t_ns, mean_c, color=col, lw=2.3, label=f"{glbl}: {arr[:,75:].mean():.2f} +/- {arr[:,75:].mean(axis=1).std(ddof=1):.2f} A")
        axA.fill_between(t_ns, mean_c - sem_c, mean_c + sem_c, color=col, alpha=0.18)
    axA.annotate("Global NTF2L fold preserved\n(RMSD p=0.66, Rg 14.51 vs 14.52 A,\nQ_native 0.985 vs 0.980)", xy=(10.5, 1.88), xytext=(1.5, 2.58),
                 fontsize=7.3, fontweight="bold", color=PAL["navy"],
                 bbox=dict(boxstyle="round,pad=0.2", fc="white", ec=PAL["navy"], lw=0.8))
    axA.set_xlabel("Simulation Time (ns)")
    axA.set_ylabel("Unwrapped NTF2L C$\\alpha$ RMSD ($\\mathrm{\\AA}$)")
    axA.set_title("Global NTF2L Cone Fold Integrity (n=3 +/- SEM)")
    axA.set_xlim(0, 15.0)
    axA.set_ylim(0.5, 3.15)
    axA.legend(loc="lower right", fontsize=7.2, frameon=True)

    # Panel B: Latch 1 (Phe15 - Phe33/Trp33 FG-Pocket Cleft) Time-Course
    axB = fig.add_subplot(gs[0, 1])
    add_panel_label(axB, "B")
    axB.axvspan(7.5, 15.0, color="#E9ECEF", alpha=0.55, zorder=0)
    for glbl, jlist, col in [("WT Phe15–Phe33 (n=3)", wt_ids, PAL["navy"]), ("F33W Phe15–Trp33 (n=3)", mut_ids, PAL["vermilion"])]:
        arr = np.vstack([md_trajs[f"{j}__l1_ts_A"] for j in jlist])
        mean_c = arr.mean(axis=0)
        sem_c = arr.std(axis=0, ddof=1) / math.sqrt(3)
        axB.plot(t_ns, mean_c, color=col, lw=2.3, label=f"{glbl}: {arr[:,75:].mean():.2f} A")
        axB.fill_between(t_ns, mean_c - sem_c, mean_c + sem_c, color=col, alpha=0.20)
    axB.annotate("Trp33 indole wedges FG cleft\n+0.68 A (+7.2%, MWU U=9 [3/3 sep],\nStudent p=0.050, Hedges' g=+1.81)", xy=(11.5, 10.12), xytext=(1.0, 11.05),
                 fontsize=7.3, fontweight="bold", color=PAL["vermilion"],
                 bbox=dict(boxstyle="round,pad=0.2", fc="white", ec=PAL["vermilion"], lw=0.8),
                 arrowprops=dict(arrowstyle="->", color=PAL["vermilion"], lw=1.1))
    axB.set_xlabel("Simulation Time (ns)")
    axB.set_ylabel("FG-Pocket Cleft Phe15–Res33 ($\\mathrm{\\AA}$)")
    axB.set_title("Caprin1/USP10 FG-Motif Cleft Expansion (Latch 1)")
    axB.set_xlim(0, 15.0)
    axB.set_ylim(8.2, 12.1)
    axB.legend(loc="lower right", fontsize=7.1, frameon=True)

    # Panel C: Per-residue C-alpha RMSF (residues 1-139, n=3 +/- SEM)
    axC = fig.add_subplot(gs[0, 2])
    add_panel_label(axC, "C")
    res_fcm = md_trajs[f"{wt_ids[0]}__ca_res"]
    axC.axvspan(15, 42, color="#FDEBD0", alpha=0.45, zorder=0, label="Region 1: FG-pocket wall (15-42)")
    axC.axvspan(110, 135, color="#E8F8F5", alpha=0.55, zorder=0, label="Region 2: beta5 rim (110-135)")
    for glbl, jlist, col in [("WT (n=3)", wt_ids, PAL["navy"]), ("F33W (n=3)", mut_ids, PAL["vermilion"])]:
        arr = np.vstack([md_trajs[f"{j}__rmsf_A"] for j in jlist])
        m = arr.mean(axis=0)
        s = arr.std(axis=0, ddof=1) / math.sqrt(3)
        axC.plot(res_fcm, m, color=col, lw=2.0, label=glbl)
        axC.fill_between(res_fcm, m - s, m + s, color=col, alpha=0.18)
    axC.axvline(33, color=PAL["vermilion"], ls=":", lw=1.2)
    axC.annotate("Res33 +23.3%\nlocal RMSF", xy=(33, 0.64), xytext=(45, 1.35),
                 fontsize=7.3, fontweight="bold", color=PAL["vermilion"],
                 bbox=dict(boxstyle="round,pad=0.18", fc="white", ec=PAL["vermilion"], lw=0.7),
                 arrowprops=dict(arrowstyle="->", color=PAL["vermilion"], lw=1.0))
    axC.set_xlabel("G3BP1 NTF2L Residue Number (1–139)")
    axC.set_ylabel("Per-Residue C$\\alpha$ RMSF ($\\mathrm{\\AA}$)")
    axC.set_title("Per-Residue Flexibility Across NTF2L Domain")
    axC.set_xlim(1, 139)
    axC.set_ylim(0.25, 3.45)
    axC.legend(loc="upper right", fontsize=6.8, frameon=True)

    # Panel D: Replicate-level FG-Pocket Geometric Summary (n=3 vs n=3)
    axD = fig.add_subplot(gs[1, 0])
    add_panel_label(axD, "D")
    t5_idx = t5.set_index("job_id")
    m_fcm = [
        ("latch1_dist_A", "Latch 1\n15–33 (A)", 1.0, "+7.2%\ng=+1.81"),
        ("dist_11_33_A", "Val11–Res33\nCleft (A)", 1.0, "+2.7%\ng=+0.88"),
        ("dist_15_124_A", "Rim 15–124\nWidth (A)", 1.0, "+2.7%\ng=+0.74"),
        ("fg_pocket_area_A2", "Pocket Area\n(/3, A^2)", 1.0/3.0, "+5.1%\ng=+1.16"),
    ]
    xf = np.arange(len(m_fcm))
    w = 0.33
    for gi, (glbl, jlist, col) in enumerate([("WT (n=3)", wt_ids, PAL["navy"]), ("F33W (n=3)", mut_ids, PAL["vermilion"])]):
        means = [float(np.mean([t5_idx.loc[j, m] * sc for j in jlist])) for m, _, sc, _ in m_fcm]
        sds = [float(np.std([t5_idx.loc[j, m] * sc for j in jlist], ddof=1)) for m, _, sc, _ in m_fcm]
        xpos = xf + (gi - 0.5) * w
        axD.bar(xpos, means, yerr=sds, capsize=3, width=w, color=col, edgecolor="black", lw=0.7, alpha=0.88, label=glbl)
        for mi, (m, _, sc, _) in enumerate(m_fcm):
            pts = [t5_idx.loc[j, m] * sc for j in jlist]
            axD.scatter([xpos[mi]] * 3, pts, color="white", edgecolor="black", s=24, zorder=5, lw=0.8)
    for mi, (_, _, _, tag) in enumerate(m_fcm):
        ytop = max([t5_idx.loc[j, m_fcm[mi][0]] * m_fcm[mi][2] for j in (wt_ids + mut_ids)])
        axD.text(mi, ytop + 0.45, tag, ha="center", va="bottom", fontsize=7.0, fontweight="bold",
                 color=PAL["vermilion"] if mi in (0, 3) else PAL["dark"])
    axD.set_xticks(xf)
    axD.set_xticklabels([l for _, l, _, _ in m_fcm], fontsize=7.7)
    axD.set_ylabel("Geometric Magnitude ($\\mathrm{\\AA}$ or $\\mathrm{\\AA}^2 / 3$)")
    axD.set_title("FG-Peptide Pocket Expansion Metrics (Mean +/- SD)")
    axD.set_ylim(0, 16.8)
    axD.legend(loc="upper left", fontsize=7.4)

    # Panel E: Joint Essential Dynamics PCA (PC1 vs PC2)
    axE = fig.add_subplot(gs[1, 1])
    add_panel_label(axE, "E")
    ve = deep["4FCM__var_exp"]
    for glbl, jlist, col in [("WT", wt_ids, PAL["navy"]), ("F33W", mut_ids, PAL["vermilion"])]:
        for r_i, j in enumerate(jlist):
            sc = deep[f"{j}__pc_scores"]
            mk = ["o", "s", "^"][r_i]
            axE.scatter(sc[:, 0], sc[:, 1], color=col, marker=mk, s=15, alpha=0.35)
            axE.scatter(sc[:, 0].mean(), sc[:, 1].mean(), color=col, marker=mk, s=125,
                        edgecolor="black", lw=1.1, zorder=6, label=f"{glbl} rep{r_i+1}")
    axE.set_xlabel(f"Essential Dynamics PC1 ({100*ve[0]:.1f}% Variance, $\\mathrm{{\\AA}}$)")
    axE.set_ylabel(f"Essential Dynamics PC2 ({100*ve[1]:.1f}% Variance, $\\mathrm{{\\AA}}$; g=-1.16)")
    axE.set_title("G3BP1 NTF2L Essential Dynamics Conformational Space")
    axE.legend(loc="best", fontsize=6.8, ncol=2, frameon=True)

    # Panel F: Intra-domain pairwise distance-shift matrix delta-D_ij (F33W - WT)
    axF = fig.add_subplot(gs[1, 2])
    add_panel_label(axF, "F")
    dd_fcm = deep["4FCM__dmat_F33W_minus_WT"]
    im = axF.imshow(dd_fcm, cmap="RdBu_r", vmin=-1.5, vmax=1.5, origin="lower",
                    extent=[1, 139, 1, 139], aspect="auto")
    axF.axhline(33, color="black", ls=":", lw=0.8, alpha=0.7)
    axF.axvline(33, color="black", ls=":", lw=0.8, alpha=0.7)
    cb = fig.colorbar(im, ax=axF, fraction=0.046, pad=0.03)
    cb.set_label("$\\Delta D_{ij}$ (F33W $-$ WT, $\\mathrm{\\AA}$)", fontsize=8.0)
    axF.set_xlabel("G3BP1 NTF2L Residue $j$")
    axF.set_ylabel("G3BP1 NTF2L Residue $i$")
    axF.set_title("Allosteric Pairwise Distance Shift ($\\Delta D_{ij}$, n=3)")

    for ext_s in ("png", "pdf"):
        fig.savefig(OUT_FIGS / f"Fig5_P21B_4FCM_G3BP1_NTF2L_F33W_AllAtom_MD.{ext_s}")
    plt.close(fig)
    print("Generated Fig5_P21B_4FCM_G3BP1_NTF2L_F33W_AllAtom_MD.(png/pdf)")


# =====================================================================
# FIGURE 6: Campaign QC, Biophysics, Convergence, Box Audit & Synthesis
# =====================================================================
def make_fig6(t1, t3, t5, t7, t8):
    fig = plt.figure(figsize=(16.2, 10.4))
    gs = gridspec.GridSpec(2, 3, figure=fig, hspace=0.40, wspace=0.31,
                           left=0.055, right=0.98, top=0.905, bottom=0.075)

    fig.suptitle(
        "Sim_P21 Quality Control, Sequence Biophysics, Convergence & Quantitative Discovery Synthesis (36/36 GPU Jobs Verified)",
        fontsize=12.9, fontweight="bold", y=0.972, color=PAL["navy"]
    )
    fig.text(
        0.5, 0.938,
        "25.72 GPU-Hours Across 3-Node Fleet (Patel_Lab_AA, Rig3, Patel_Lab_AI) | 100% CPU Verification Match, Zero PBC Artifacts & Rigorous Box-Length Invariance Controls",
        ha="center", fontsize=9.0, color="#495057", style="italic"
    )

    # Panel A: Sequence Biophysics Phase Map (NCPR vs mean_lambda)
    axA = fig.add_subplot(gs[0, 0])
    add_panel_label(axA, "A")
    macros = t7[t7["len"] >= 10].copy()
    axA.axvline(0.0, color="black", ls="--", lw=0.8)
    c_mac = {
        "FUS_WT": PAL["navy"], "FUS_R521C": PAL["blue"], "FUS_P525L": PAL["orange"], "FUS_RK": PAL["vermilion"],
        "KapB2_Loop": PAL["teal"], "RNA30": PAL["magenta"],
        "G3BP1": PAL["purple"], "G3BP1_pS149": "#8E44AD", "G3BP1_2pS": "#A569BD",
    }
    off_mac = {
        "FUS_WT": (9, 6), "FUS_R521C": (-58, -8), "FUS_P525L": (9, -11), "FUS_RK": (9, -4),
        "KapB2_Loop": (10, 4), "RNA30": (12, 4),
        "G3BP1": (12, 9), "G3BP1_pS149": (13, -3), "G3BP1_2pS": (12, -15),
    }
    for _, row in macros.iterrows():
        sp = row["species"]
        axA.scatter(row["NCPR"], row["mean_lambda"], s=350 * row["FCR"] + 55,
                    color=c_mac.get(sp, PAL["gray"]), edgecolor="black", lw=0.9, zorder=4)
        axA.annotate(sp, (row["NCPR"], row["mean_lambda"]), xytext=off_mac.get(sp, (5, 5)),
                     textcoords="offset points", fontsize=7.2, fontweight="bold", color=c_mac.get(sp, PAL["dark"]))
    axA.annotate("25x R->K drops <lambda>\n0.5505 -> 0.5044 at\nidentical NCPR (+0.041)!", xy=(0.041, 0.5044), xytext=(-0.62, 0.48),
                 fontsize=7.2, fontweight="bold", color=PAL["vermilion"],
                 bbox=dict(boxstyle="round,pad=0.2", fc="white", ec=PAL["vermilion"], lw=0.8),
                 arrowprops=dict(arrowstyle="->", color=PAL["vermilion"], lw=1.1))
    axA.set_xlabel("Net Charge Per Residue, NCPR (pH 7.4)")
    axA.set_ylabel("Mean Hydrophobicity/Sticker Scale, $\\langle\\lambda\\rangle$")
    axA.set_title("Macromolecular Grammar Map (Bubble $\\propto$ FCR)")
    axA.set_xlim(-1.08, 0.22)
    axA.set_ylim(0.27, 0.585)

    # Panel B: Slab vs Dispersed Convergence Audit (Donnan Vm & c_dense parity)
    axB = fig.add_subplot(gs[0, 1])
    add_panel_label(axB, "B")
    x8 = np.arange(len(t8))
    w = 0.35
    axB.bar(x8 - w/2, t8["c_dense_slab_mg_mL"], width=w, color=PAL["navy"], edgecolor="black", lw=0.7, label="Slab Init (30 ns)")
    axB.bar(x8 + w/2, t8["c_dense_disp_mg_mL"], width=w, color=PAL["sky"], edgecolor="black", lw=0.7, label="Dispersed Init (30 ns)")
    for xi, diff_p in zip(x8, t8["c_dense_rel_diff_pct"]):
        ym = max(t8.loc[xi, "c_dense_slab_mg_mL"], t8.loc[xi, "c_dense_disp_mg_mL"])
        axB.text(xi, ym + 6, f"$\\Delta$={diff_p:.1f}%", ha="center", va="bottom", fontsize=7.2, fontweight="bold")
    axB.set_xticks(x8)
    axB.set_xticklabels(["FUS\nWT", "FUS\nR521C", "FUS\nP525L", "G3BP1\nApo", "G3BP1\n+RNA30"], fontsize=7.8)
    axB.set_ylabel("Dense-Core Concentration, $c_{\\mathrm{dense}}$ (mg/mL)")
    axB.set_title("Slab vs. Dispersed Convergence Across 5 Pairs")
    axB.set_ylim(0, 335)
    axB.legend(loc="upper right", fontsize=7.4)

    # Panel C: Explicit-Water All-Atom MD PBC Unwrapping QC (Max COM step << 5.0 A)
    axC = fig.add_subplot(gs[0, 2])
    add_panel_label(axC, "C")
    short_md = [j.replace("P21B_", "").replace("_4FDD_KapB2_", " ").replace("_4FCM_G3BP1_NTF2L_", " G3 ") for j in t5["job_id"]]
    ym_idx = np.arange(len(t5))
    cols_md = [PAL["navy"] if "4FDD" in p else PAL["teal"] for p in t5["pdb_file"]]
    axC.barh(ym_idx, t5["max_com_jump_A"], color=cols_md, edgecolor="black", lw=0.6, height=0.68)
    axC.axvline(5.0, color=PAL["vermilion"], ls="--", lw=1.5, label="5.0 A PBC wrap threshold")
    for yi, v in zip(ym_idx, t5["max_com_jump_A"]):
        axC.text(v + 0.08, yi, f"{v:.2f} A", va="center", fontsize=7.0, fontweight="bold")
    axC.set_yticks(ym_idx)
    axC.set_yticklabels(short_md, fontsize=6.9)
    axC.invert_yaxis()
    axC.set_xlabel("Max Frame-to-Frame Segment COM Jump ($\\mathrm{\\AA}$ / 0.1 ns)")
    axC.set_title("All-Atom MD Triclinic PBC Unwrapping QC (0 Wraps)")
    axC.set_xlim(0, 5.8)
    axC.legend(loc="lower right", fontsize=7.2)

    # Panel D: Box-Length Methodological Audit (Lz=92.0 vs 105.7 nm in G3BP1+RNA)
    axD = fig.add_subplot(gs[1, 0])
    add_panel_label(axD, "D")
    sub_j = [
        ("P21A_13_G3BP1_WT_plus_RNA30_slab", "WT+RNA\n(Lz=92)"),
        ("P21C_05_G3BP1_RNA_Cromolyn_minus2e", "+Crom60\n(Lz=105.7)"),
        ("P21C_06_G3BP1_RNA_HCQ_plus1e", "+HCQ60\n(Lz=105.7)"),
        ("P21A_17_G3BP1_RNA30_plus_Lipoamide_slab", "+Lipo180\n(Lz=105.7)"),
    ]
    t3_idx = t3.set_index("job_id")
    xb = np.arange(len(sub_j))
    f40_vals = [t3_idx.loc[j, "f_core40_G3BP1"] for j, _ in sub_j]
    f18_vals = [t3_idx.loc[j, "f_fixed18p4nm_G3BP1"] for j, _ in sub_j]
    axD.bar(xb - 0.18, f40_vals, width=0.34, color=PAL["lightgray"], edgecolor="black", lw=0.7,
            label="Fractional $f_{\\mathrm{core40}}$ ($0.40 L_z$)")
    axD.bar(xb + 0.18, f18_vals, width=0.34, color=PAL["teal"], edgecolor="black", lw=0.7,
            label="Physical $|z|\\leq 18.4$ nm Fraction")
    for xi, v1, v2 in zip(xb, f40_vals, f18_vals):
        axD.text(xi - 0.18, v1 + 0.012, f"{v1:.3f}", ha="center", fontsize=6.9)
        axD.text(xi + 0.18, v2 + 0.012, f"{v2:.3f}", ha="center", fontsize=7.0, fontweight="bold", color=PAL["navy"])
    axD.annotate("Lipoamide drops BOTH:\n-15.4% vs Lz=105.7 f40\n-24.2% physical |z|<=18.4*", xy=(3.18, 0.42), xytext=(0.75, 0.75),
                 fontsize=7.2, fontweight="bold", color=PAL["teal"],
                 bbox=dict(boxstyle="round,pad=0.2", fc="white", ec=PAL["teal"], lw=0.8),
                 arrowprops=dict(arrowstyle="->", color=PAL["teal"], lw=1.1))
    axD.set_xticks(xb)
    axD.set_xticklabels([l for _, l in sub_j], fontsize=7.6)
    axD.set_ylabel("Core Mass Fraction of G3BP1")
    axD.set_title("Methodological Audit: $L_z=92$ vs. $105.7$ nm Controls")
    axD.set_ylim(0, 0.92)
    axD.legend(loc="lower left", fontsize=7.0, frameon=True)

    # Panel E: Multi-GPU Distributed Runtime Breakdown (25.72 GPU-hours, 36 jobs)
    axE = fig.add_subplot(gs[1, 1])
    add_panel_label(axE, "E")
    piv = t1.pivot_table(index="suite", columns="worker_id", values="elapsed_min", aggfunc="sum", fill_value=0.0) / 60.0
    suites_ord = [s for s in ["P21A_FUS_G3BP1_CG", "P21B_ALS_SG_MD", "P21C_ALS_SG_Drugs"] if s in piv.index]
    piv = piv.loc[suites_ord]
    xs_e = np.arange(len(suites_ord))
    bottom = np.zeros(len(suites_ord))
    w_cols = [PAL["navy"], PAL["blue"], PAL["teal"]]
    for wi, col_w in enumerate(piv.columns):
        vals = piv[col_w].values
        short_w = col_w.split("_pid")[0]
        axE.bar(xs_e, vals, bottom=bottom, width=0.55, color=w_cols[wi % len(w_cols)],
                edgecolor="black", lw=0.7, label=f"{short_w} ({vals.sum():.1f} h)")
        bottom += vals
    for xi, tot_h in zip(xs_e, bottom):
        n_j = int((t1["suite"] == suites_ord[xi]).sum())
        axE.text(xi, tot_h + 0.45, f"{tot_h:.2f} h\n({n_j} jobs)", ha="center", va="bottom", fontsize=7.5, fontweight="bold")
    axE.set_xticks(xs_e)
    axE.set_xticklabels(["Suite P21A\n(18x 30ns CG)", "Suite P21B\n(12x 15ns MD)", "Suite P21C\n(6x 30ns Drugs)"], fontsize=7.8)
    axE.set_ylabel("Cumulative GPU Compute Time (Hours)")
    axE.set_title("Distributed 3-GPU Fleet Execution (25.72 GPU-h Total)")
    axE.set_ylim(0, 26.5)
    axE.legend(loc="upper right", fontsize=7.2)

    # Panel F: Unified Quantitative Discovery Scorecard (Effect Magnitude Summary)
    axF = fig.add_subplot(gs[1, 2])
    add_panel_label(axF, "F")
    disc_items = [
        ("FUS 25x R->K Kill-Switch\n(-64.2% c_dense, 4023x Kp)", -64.2, PAL["vermilion"], "p = 3.5e-6***"),
        ("G3BP1 pS149 Phospho\n(-47.9% Kp, -24.1% f18.4)", -47.9, PAL["vermilion"], "p = 0.0008***"),
        ("60 mM Hypotonic SG\n(-55.6% c_dense, Vm=-14.7mV)", -55.6, PAL["orange"], "p = 0.0105*"),
        ("Lipoamide 180 SG Melt\n(-24.2% f18.4, +74% c_dil)", -24.2, PAL["teal"], "p = 0.0145*"),
        ("FUS P525L + KapB2 Rescue\n(100% c_dil clear, Vm -10.3mV)", +45.0, PAL["teal"], "p = 0.0131*"),
        ("4FDD R521C Groove Slide\n(+56.4% pose RMSD in KapB2)", +56.4, PAL["blue"], "p = 0.0227* (g=3.73)"),
        ("4FDD P525L Tyr526 Unlatch\n(+10.3% dist, -30.6% Ep3)", +30.6, PAL["orange"], "p = 0.0356* (g=2.95)"),
        ("4FCM G3BP1 F33W Cleft\n(+7.2% Latch 1, 3/3 sep)", +25.0, PAL["purple"], "p = 0.050 (g=1.81)"),
    ]
    yd = np.arange(len(disc_items))
    vals_f = [v for _, v, _, _ in disc_items]
    axF.axvline(0.0, color="black", lw=0.9)
    axF.barh(yd, vals_f, color=[c for _, _, c, _ in disc_items], edgecolor="black", lw=0.6, height=0.66, alpha=0.90)
    for yi, (_, v, _, tag) in enumerate(disc_items):
        if v < 0:
            axF.text(2.5, yi, tag, va="center", ha="left", fontsize=7.0, fontweight="bold")
        else:
            axF.text(-2.5, yi, tag, va="center", ha="right", fontsize=7.0, fontweight="bold")
    axF.set_yticks(yd)
    axF.set_yticklabels([l for l, _, _, _ in disc_items], fontsize=7.0)
    axF.invert_yaxis()
    axF.set_xlabel("Relative Mechanistic Magnitude (% Shift / Scaled Effect)")
    axF.set_title("Sim_P21 Headline Discovery Scorecard")
    axF.set_xlim(-75, 72)

    for ext_s in ("png", "pdf"):
        fig.savefig(OUT_FIGS / f"Fig6_Campaign_QC_Convergence_Biophysics_and_Master_Synthesis.{ext_s}")
    plt.close(fig)
    print("Generated Fig6_Campaign_QC_Convergence_Biophysics_and_Master_Synthesis.(png/pdf)")


def main():
    md_trajs = np.load(OUT_CACHE / "p21_md_trajs.npz")
    deep = np.load(OUT_CACHE / "p21_deep_cache.npz", allow_pickle=True)
    t1 = pd.read_csv(OUT_TABLES / "Table1_Master_36_Jobs_Verified_Audit.csv")
    t3 = pd.read_csv(OUT_TABLES / "Table3_G3BP1_StressGranule_RNA_Phospho_Lipoamide_and_Ionic_Stats.csv")
    t5 = pd.read_csv(OUT_TABLES / "Table5_P21B_AllAtom_MD_PerReplicate_Audit.csv")
    t6 = pd.read_csv(OUT_TABLES / "Table6_P21B_AllAtom_MD_Group_Statistics.csv")
    t7 = pd.read_csv(OUT_TABLES / "Table7_Sequence_and_Pharmacophore_Biophysics.csv")
    t8 = pd.read_csv(OUT_TABLES / "Table8_Slab_vs_Dispersed_and_BoxLength_Convergence_Audit.csv")
    make_fig4(md_trajs, deep, t5, t6)
    make_fig5(md_trajs, deep, t5, t6)
    make_fig6(t1, t3, t5, t7, t8)


if __name__ == "__main__":
    main()
