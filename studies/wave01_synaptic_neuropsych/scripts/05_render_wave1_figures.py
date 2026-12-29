#!/usr/bin/env python3
"""Wave 1: Render Publication-Grade Figures (Modules 1A, 1B, 1C, and 1D CALVADOS-2)."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# Import RDKit publication styling helpers
sys.path.insert(0, "/home/yorekms/.gemini/config/plugins/chemistry/skills/rdkit_general/scripts")
from compat import PUBLICATION_PALETTE, apply_publication_spines, set_safe_plot_style

ROOT = Path("/home/yorekms/.gemini/antigravity/scratch/llps-pragmatic-simulations/wave01_synaptic_cad_condensates")
RES_DIR = ROOT / "results"
FIG_DIR = ROOT / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)


def render_fig01() -> None:
    set_safe_plot_style()
    df_lomb = pd.read_csv(ROOT / "data" / "reference" / "lombardo_human_vdss_condensate_audit.csv")
    df_cns = pd.read_csv(RES_DIR / "lombardo_cns_subset_audit.csv")
    traj = json.loads((RES_DIR / "module1C_trajectories.json").read_text())
    mod1b = json.loads((RES_DIR / "module1B_summary.json").read_text())

    fig, axes = plt.subplots(1, 3, figsize=(16.5, 5.2), layout="constrained")

    # Panel A: Lombardo Human Vd,ss validation (All 1,097 + CNS 37 + Imipramine MMP)
    ax = axes[0]
    valid = df_lomb.dropna(subset=["log10_Kp_Acid", "log10_VDss"])
    q_colors = np.where(valid["Q_pH74"] >= 1, "#D62728", np.where(valid["Q_pH74"] <= -1, "#1F77B4", "#7F7F7F"))
    ax.scatter(valid["log10_Kp_Acid"], valid["log10_VDss"], c=q_colors, alpha=0.18, s=14, edgecolors="none", label="_nolegend_")
    ax.scatter(df_cns["log10_Kp_Acid"], df_cns["log10_VDss"], c="#111827", s=34, zorder=4, label=f"CNS Drugs (n={len(df_cns)})")

    # Highlight Imipramine -> Imipramine N-oxide empirical matched pair with crisp non-overlapping callouts
    imip = df_cns[df_cns["Drug_ID"] == "Imipramine"].iloc[0]
    imox = df_cns[df_cns["Drug_ID"] == "Imipramine N-oxide"].iloc[0]
    ax.annotate(
        "", xy=(imox["log10_Kp_Acid"], imox["log10_VDss"]), xytext=(imip["log10_Kp_Acid"], imip["log10_VDss"]),
        arrowprops=dict(arrowstyle="->", color="#059669", lw=2.4), zorder=6
    )
    ax.annotate(
        "Imipramine (Q=+1)\n12.0 L/kg",
        xy=(imip["log10_Kp_Acid"], imip["log10_VDss"]), xytext=(1.50, 1.38),
        fontsize=7.5, fontweight="bold", color="#991B1B",
        arrowprops=dict(arrowstyle="-", color="#991B1B", lw=0.9),
    )
    ax.annotate(
        "Imipramine N-oxide\n(Q=0, 1.9 L/kg, 6.3x drop)",
        xy=(imox["log10_Kp_Acid"], imox["log10_VDss"]), xytext=(-1.95, 0.72),
        fontsize=7.5, fontweight="bold", color="#065F46",
        arrowprops=dict(arrowstyle="-", color="#065F46", lw=0.9),
    )

    callouts = {
        "Amiodarone": (1.62, 1.98),
        "Haloperidol": (-0.45, 1.55),
        "Paroxetine": (1.55, 0.92),
        "Propofol": (-1.25, 1.08),
        "Midazolam": (1.42, -0.45),
    }
    for lbl, (tx, ty) in callouts.items():
        sub = df_cns[df_cns["Drug_ID"] == lbl]
        if len(sub):
            r = sub.iloc[0]
            ax.annotate(
                lbl, xy=(r["log10_Kp_Acid"], r["log10_VDss"]), xytext=(tx, ty),
                fontsize=7.2, color="#1F2937",
                arrowprops=dict(arrowstyle="-", color="#9CA3AF", lw=0.7),
            )

    # Trend line
    xs = np.linspace(valid["log10_Kp_Acid"].min(), valid["log10_Kp_Acid"].max(), 50)
    cal = mod1b["vdss_calibration"]
    ax.plot(xs, cal["slope"] * xs + cal["intercept"], "--", color="#374151", lw=1.4)
    ax.set_xlabel("Predicted Acidic Condensate log10(Kp_Acid)")
    ax.set_ylabel("Empirical Human log10(Vd,ss [L/kg])")
    ax.set_title("A. Lombardo Human Vd,ss Validation (n=1,097)\nAll: rho=0.503 (p=1.6e-71) | CNS: rho=0.413 vs cLogP NS", fontsize=9.5, fontweight="bold")
    apply_publication_spines(ax)

    # Panel B: 56d dosing + 56d washout hysteresis (Fluoxetine & Haloperidol parent vs M5)
    ax = axes[1]
    t = np.array(traj["chronic"]["Fluoxetine"]["t_days"])
    ax.axvspan(0, 56, color="#EFF6FF", alpha=0.5, label="_nolegend_")
    ax.axvline(56, color="#6B7280", ls=":", lw=1.2)
    ax.plot(t, traj["chronic"]["Fluoxetine"]["occ_target"], color="#111827", ls="--", lw=1.8, label="Fluoxetine SERT Occupancy (Day 2.8)")
    ax.plot(t, traj["chronic"]["Fluoxetine"]["c_acid_norm"], color="#DC2626", lw=2.3, label="Fluoxetine Acidic Condensate (21.5 d lag)")
    ax.plot(t, traj["chronic"]["Fluoxetine_M5_CF3"]["c_acid_norm"], color="#059669", lw=2.2, label="Fluoxetine M5 (N-CH2CF3 Q=0, 7.5 d)")
    ax.plot(t, traj["chronic"]["Haloperidol"]["c_acid_norm"], color="#7C3AED", lw=1.9, alpha=0.85, label="Haloperidol Acidic Reservoir (14.3 d)")
    ax.plot(t, traj["chronic"]["Haloperidol_33diF_Pip"]["c_acid_norm"], color="#0284C7", lw=1.8, ls="-.", label="Haloperidol 3,3-diF-Pip (Q=0, 4.9 d)")
    ax.text(28, 1.04, "Daily Oral Dosing (Days 0-56)", ha="center", fontsize=8, color="#1E40AF", fontweight="bold")
    ax.text(84, 1.04, "Washout Hysteresis", ha="center", fontsize=8, color="#4B5563", fontweight="bold")
    ax.set_xlim(0, 112)
    ax.set_ylim(-0.02, 1.12)
    ax.set_xlabel("Time (days)")
    ax.set_ylabel("Normalized Occupancy / Condensate Load")
    ax.set_title("B. Synaptic Donnan Reservoir Lag & Washout\nReceptor Occupancy (Days) vs. Condensate Sink (Weeks)", fontsize=9.5, fontweight="bold")
    ax.legend(loc="lower right", fontsize=7.0, frameon=True, facecolor="white", framealpha=0.9)
    apply_publication_spines(ax)

    # Panel C: Acute IV Anesthetics (Propofol neutral vs Ketamine weakly basic)
    ax = axes[2]
    ta = np.array(traj["anesthetics"]["Propofol"]["t_min"])
    ax.plot(ta, traj["anesthetics"]["Propofol"]["c_syn1_uM"], color="#2563EB", lw=2.2, label="Propofol (Q=0) in Presynaptic SYN1")
    ax.plot(ta, traj["anesthetics"]["Propofol"]["c_acid_uM"], color="#2563EB", ls="--", lw=1.8, label="Propofol (Q=0) in Acidic SV Pool")
    ax.plot(ta, traj["anesthetics"]["Ketamine"]["c_syn1_uM"], color="#D97706", lw=2.2, label="Ketamine (pKa 7.5) in Presynaptic SYN1")
    ax.plot(ta, traj["anesthetics"]["Ketamine"]["c_acid_uM"], color="#DC2626", ls="--", lw=2.2, label="Ketamine in Acidic SV Pool (63 uM tail!)")
    ax.set_yscale("log")
    ax.set_xlim(0, 360)
    ax.set_ylim(0.05, 120)
    ax.set_xlabel("Time Post-IV Bolus (min)")
    ax.set_ylabel("Local Condensate Concentration (uM, log)")
    ax.set_title("C. Acute IV Anesthetic Synaptic Partitioning\nNeutral Propofol Hits SYN1; Cationic Ketamine Traps in Acidic SVs", fontsize=9.5, fontweight="bold")
    ax.legend(loc="lower right", fontsize=7.2, frameon=True, facecolor="white", framealpha=0.9)
    apply_publication_spines(ax)

    fig.savefig(FIG_DIR / "fig01_lombardo_cns_donnan_and_hysteresis.png", dpi=300, facecolor="white")
    plt.close(fig)
    print("Saved fig01_lombardo_cns_donnan_and_hysteresis.png")


def render_fig02() -> None:
    set_safe_plot_style()
    df_sp = pd.read_csv(RES_DIR / "synaptic_cross_species_idr_grammar.csv")
    df_var = pd.read_csv(RES_DIR / "synaptic_human_variants_idr_biophysics.csv")

    fig, axes = plt.subplots(1, 2, figsize=(15.0, 5.4), layout="constrained")

    # Panel A: Cross-species electrostatic & pH-gating divergence
    ax = axes[0]
    genes = ["SYN1", "SYNGAP1", "DLG4", "GPHN", "SHANK3"]
    species_order = ["Homo sapiens", "Mus musculus", "Rattus norvegicus", "Gallus gallus", "Xenopus tropicalis", "Danio rerio", "Drosophila melanogaster"]
    sp_colors = {
        "Homo sapiens": "#1D4ED8",
        "Mus musculus": "#059669",
        "Rattus norvegicus": "#10B981",
        "Gallus gallus": "#F59E0B",
        "Xenopus tropicalis": "#8B5CF6",
        "Danio rerio": "#06B6D4",
        "Drosophila melanogaster": "#DC2626",
    }
    x_pos = np.arange(len(genes))
    width = 0.11
    for si, sp in enumerate(species_order):
        xs_sp, ys_sp = [], []
        offset = (si - len(species_order) / 2.0 + 0.5) * width
        for gi, g in enumerate(genes):
            sub = df_sp[(df_sp["Gene"] == g) & (df_sp["Species"] == sp)]
            if len(sub):
                xs_sp.append(x_pos[gi] + offset)
                ys_sp.append(float(sub.iloc[0]["Q_net"]))
        if xs_sp:
            ax.bar(xs_sp, ys_sp, width=width, color=sp_colors[sp], label=sp.split()[0], alpha=0.92)

    ax.axhline(0, color="#111827", lw=1.0)
    ax.set_xticks(x_pos)
    ax.set_xticklabels(["SYN1\n(Presyn SV)", "SYNGAP1\n(Excit PSD)", "DLG4\n(Excit PSD)", "GPHN\n(Inhib PSD)", "SHANK3\n(Deep PSD)"])
    ax.set_ylabel("IDR Net Charge Q at pH 7.4 (e)")
    ax.set_title("A. Cross-Species Synaptic IDR Electrostatic Grammar\nVertebrate SYN1 (+16 to +22) vs Fly (-3.5) | Rat SYNGAP1 (+14 vs Human +8)", fontsize=9.5, fontweight="bold")
    ax.legend(ncol=4, fontsize=7.5, loc="upper right", frameon=True, facecolor="white")
    apply_publication_spines(ax)

    # Panel B: Human gnomAD & PTM/pH switches in synaptic scaffolds
    ax = axes[1]
    picks = [
        ("SYN1", "Human_WT_pH7.4", "SYN1 WT (pH 7.4)"),
        ("SYN1", "Human_WT_pH6.4_Acidosis", "SYN1 WT (pH 6.4 Acidosis)"),
        ("SYN1", "Human_Phospho_3pS_pH7.4", "SYN1 CaMKII (+3pS)"),
        ("SYN1", "SYN1_p.T567A_ImpairedS568_2pS", "SYN1 T567A (AFR 4.7%, -S568)"),
        ("SYN1", "SYN1_p.H433Y_pH7.4", "SYN1 H433Y (ASJ 1.4%, Tyr gain)"),
        ("SYNGAP1", "Human_WT_pH7.4", "SYNGAP1 WT (pH 7.4)"),
        ("SYNGAP1", "Human_WT_pH6.4_Acidosis", "SYNGAP1 Acidosis (+9.6e His!)"),
        ("SYNGAP1", "SYNGAP1_p.I1115T_GainPhosphoT1115", "SYNGAP1 I1115T (EAS 2.5%, +4pST)"),
        ("DLG4_iso", "DLG4_Isoform_WT_pH7.4", "DLG4 Isoform WT"),
        ("DLG4_iso", "DLG4_Isoform_p.H270R_pH7.4", "DLG4 H270R (ASJ 0.7%, +1e)"),
        ("GPHN", "Human_WT_pH7.4", "GPHN WT (pH 7.4)"),
        ("GPHN", "Human_Phospho_6pS_pH7.4", "GPHN Phospho (+6pS)"),
    ]
    labels, psi_vals, colors = [], [], []
    for g, cond, lbl in picks:
        sub = df_var[(df_var["Gene"] == g) & (df_var["Condition"] == cond)]
        if len(sub):
            labels.append(lbl)
            v = float(sub.iloc[0]["psi_Donnan_mV"])
            psi_vals.append(v)
            colors.append("#DC2626" if v > 0 else "#2563EB")
    y = np.arange(len(labels))
    ax.barh(y, psi_vals, color=colors, alpha=0.85, height=0.68)
    ax.axvline(0, color="#111827", lw=1.0)
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=8.0)
    ax.invert_yaxis()
    ax.set_xlabel("Internal Condensate Donnan Potential psi (mV, at 150 mg/mL)")
    ax.set_title("B. Electrostatic Polarity Flip Across Synaptic Niches & Variants\nRed (+psi): Repels Q=+1 CADs | Blue (-psi): Traps Q=+1 CADs", fontsize=9.5, fontweight="bold")
    apply_publication_spines(ax)

    fig.savefig(FIG_DIR / "fig02_cross_species_and_gnomad_synaptic_idrs.png", dpi=300, facecolor="white")
    plt.close(fig)
    print("Saved fig02_cross_species_and_gnomad_synaptic_idrs.png")


def render_fig03_calvados() -> None:
    sum_csv = RES_DIR / "calvados2_wave1_summary.csv"
    if not sum_csv.exists():
        print("calvados2_wave1_summary.csv not yet present; skipping fig03.")
        return
    df = pd.read_csv(sum_csv)
    if len(df) == 0:
        return

    set_safe_plot_style()
    fig, axes = plt.subplots(1, 3, figsize=(17.0, 5.4), layout="constrained")

    # Panel A: Slab Density Profiles for key SYN1 conditions
    ax = axes[0]
    slab_dir = RES_DIR / "calvados2_slabs"
    s1_plot = [
        ("S1_SYN1_Human_WT_pH74", "Human WT (pH 7.4)", "#1D4ED8", "-"),
        ("S1_SYN1_Human_WT_pH64_Acidosis", "Human WT (pH 6.4)", "#60A5FA", "--"),
        ("S1_SYN1_Human_CaMKII_3pS_pH74", "CaMKII +3pS", "#DC2626", "-"),
        ("S1_SYN1_Human_T567A_2pS_pH74", "AFR T567A (2pS)", "#D97706", "-."),
        ("S1_SYN1_Human_H433Y_ASJ_pH74", "ASJ H433Y", "#7C3AED", "-"),
        ("S1_SYN1_Mouse_WT_pH74", "Mouse WT", "#059669", ":"),
        ("S1_SYN1_Zebrafish_WT_pH74", "Zebrafish WT", "#0891B2", ":"),
    ]
    for tag, lbl, col, ls in s1_plot:
        pf = slab_dir / f"{tag}_profiles.json"
        if pf.exists():
            p = json.loads(pf.read_text())
            z = np.array(p["z_nm"]) - 0.5 * (p["z_nm"][0] + p["z_nm"][-1])
            ax.plot(z, p["rho_mg_mL"], color=col, ls=ls, lw=1.9, label=lbl)
    ax.set_xlim(-46, 46)
    ax.set_xlabel("Distance from Slab Center z (nm)")
    ax.set_ylabel("Protein Density rho(z) [mg/mL]")
    ax.set_title("A. CALVADOS-2 Presynaptic SYN1 Slab Profiles\nCaMKII Switch, AFR T567A, ASJ H433Y & Orthologs", fontsize=9.5, fontweight="bold")
    ax.legend(fontsize=7.2, frameon=True, facecolor="white")
    apply_publication_spines(ax)

    # Panel B: Spatially resolved Donnan Potential psi(z) contrasting Presynaptic vs Excitatory vs Inhibitory
    ax = axes[1]
    niche_plot = [
        ("S1_SYN1_Human_WT_pH74", "Presyn SYN1 WT (+psi)", "#DC2626", "-"),
        ("S1_SYN1_Human_CaMKII_3pS_pH74", "Presyn SYN1 CaMKII +3pS", "#F97316", "--"),
        ("S2_PSD_DLG4_SYNGAP1_Human_WT", "Excit PSD (DLG4+SYNGAP1)", "#7C3AED", "-"),
        ("S2_PSD_DLG4_SYNGAP1_I1115T_4pST", "Excit PSD I1115T +4pST", "#A855F7", "--"),
        ("S3_GPHN_Human_WT_pH74", "Inhib GPHN WT (-psi)", "#2563EB", "-"),
        ("S3_GPHN_Human_Phospho_6pS_pH74", "Inhib GPHN +6pS", "#0284C7", "--"),
    ]
    for tag, lbl, col, ls in niche_plot:
        pf = slab_dir / f"{tag}_profiles.json"
        if pf.exists():
            p = json.loads(pf.read_text())
            z = np.array(p["z_nm"]) - 0.5 * (p["z_nm"][0] + p["z_nm"][-1])
            ax.plot(z, p["psi_mV"], color=col, ls=ls, lw=2.0, label=lbl)
    ax.axhline(0, color="#111827", lw=0.9)
    ax.set_xlim(-46, 46)
    ax.set_xlabel("Distance from Slab Center z (nm)")
    ax.set_ylabel("Local Donnan Potential psi(z) [mV]")
    ax.set_title("B. Explicit Spatial Donnan Potential Across Synaptic Niches\nPresynaptic Cationic Exclusion vs. Postsynaptic Trapping", fontsize=9.5, fontweight="bold")
    ax.legend(fontsize=7.2, frameon=True, facecolor="white")
    apply_publication_spines(ax)

    # Panel C: Summary bar chart of Slab Order Parameter & Dense-Core Concentration across all completed jobs
    ax = axes[2]
    y = np.arange(len(df))
    cols = ["#DC2626" if "S1_" in t else ("#7C3AED" if "S2_" in t else "#2563EB") for t in df["job_tag"]]
    ax.barh(y, df["c_dense_mg_mL"], color=cols, alpha=0.85, height=0.7)
    ax.set_yticks(y)
    ax.set_yticklabels([t.replace("S1_", "").replace("S2_", "").replace("S3_", "") for t in df["job_tag"]], fontsize=7.2)
    ax.invert_yaxis()
    ax.set_xlabel("Dense Core Concentration c_dense (mg/mL)")
    ax.set_title(f"C. CALVADOS-2 Dense-Phase Stability ({len(df)} Slabs)\nRed=Presyn SYN1 | Purple=Excit PSD | Blue=Inhib GPHN", fontsize=9.5, fontweight="bold")
    apply_publication_spines(ax)

    fig.savefig(FIG_DIR / "fig03_calvados2_synaptic_slabs.png", dpi=300, facecolor="white")
    plt.close(fig)
    print(f"Saved fig03_calvados2_synaptic_slabs.png ({len(df)} jobs)")


if __name__ == "__main__":
    render_fig01()
    render_fig02()
    render_fig03_calvados()
