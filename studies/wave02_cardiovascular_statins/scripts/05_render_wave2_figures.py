#!/usr/bin/env python3
"""Wave 2: Render Publication-Grade Figures (Modules 2A, 2B, 2C, and 2D CALVADOS-2)."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, "/home/yorekms/.gemini/config/plugins/chemistry/skills/rdkit_general/scripts")
from compat import apply_publication_spines, set_safe_plot_style

ROOT = Path("/home/yorekms/.gemini/antigravity/scratch/llps-pragmatic-simulations/wave02_cv_arb_bb_statin")
RES_DIR = ROOT / "results"
FIG_DIR = ROOT / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)


def render_fig01() -> None:
    set_safe_plot_style()
    df_cv = pd.read_csv(RES_DIR / "lombardo_cv_statin_cohort_audit.csv")
    df_panel = pd.read_csv(RES_DIR / "cv_drug_partitioning_and_redesigns.csv")
    df_stat = pd.read_csv(RES_DIR / "statin_myopathy_vs_pleiotropy_index.csv")

    fig, axes = plt.subplots(1, 3, figsize=(17.2, 5.4), layout="constrained")

    # Panel A: Lombardo Human Vd,ss Validation on n=38 CV/Statin Cohort
    ax = axes[0]
    cls_style = {
        "ARB": ("#DC2626", "s", "ARBs (Q=-1/-2, low Vd,ss)"),
        "BetaBlocker": ("#2563EB", "o", "Beta-Blockers (Q=+1, high Vd,ss)"),
        "Statin": ("#059669", "^", "Statins (Q=-1)"),
        "Other_CV": ("#6B7280", "D", "Other CV (CCBs/ACEi/Amiod.)"),
    }
    for cls, (col, mk, lbl) in cls_style.items():
        sub = df_cv[df_cv["CV_Class"] == cls]
        ax.scatter(sub["log10_Kp_Acid"], sub["log10_VDss"], c=col, marker=mk, s=54, alpha=0.88, edgecolors="white", lw=0.6, label=lbl, zorder=4)

    callouts = {
        "Amiodarone": (0.82, 1.62),
        "Nebivolol": (0.05, 1.28),
        "Telmisartan": (1.16, 1.02),
        "Carvedilol": (1.18, 0.38),
        "Metoprolol": (-0.25, 0.78),
        "Atenolol": (-0.55, 0.22),
        "Valsartan": (-0.98, -0.58),
        "Candesartan": (-0.42, -0.98),
        "Pravastatin": (-0.98, -0.05),
    }
    for name, (tx, ty) in callouts.items():
        sub = df_cv[df_cv["Drug_ID"] == name]
        if len(sub):
            r = sub.iloc[0]
            ax.annotate(name, xy=(r["log10_Kp_Acid"], r["log10_VDss"]), xytext=(tx, ty),
                        fontsize=7.3, color="#111827", arrowprops=dict(arrowstyle="-", color="#9CA3AF", lw=0.7))
    ax.set_ylim(-1.12, 1.98)

    ax.set_xlabel("Predicted Acidic Condensate log10(Kp_Acid)")
    ax.set_ylabel("Empirical Human log10(Vd,ss [L/kg])")
    ax.set_title("A. Lombardo Human CV/Statin Validation (n=38)\nDonnan Kp_Acid: rho=0.713 (p=5.1e-7) | cLogP: rho=0.07 (NS)", fontsize=9.2, fontweight="bold")
    ax.legend(loc="lower right", fontsize=7.0, frameon=True, facecolor="white")
    apply_publication_spines(ax)

    # Panel B: Dual-Niche Cardiac Dyad Complementarity (PDE4D Hub vs AKAP5 Brush)
    ax = axes[1]
    ax.axhline(0, color="#9CA3AF", ls=":", lw=1.0)
    ax.axvline(0, color="#9CA3AF", ls=":", lw=1.0)
    p_style = {"ARB": ("#DC2626", "s"), "BetaBlocker": ("#2563EB", "o"), "Statin": ("#059669", "^")}
    for cls, (col, mk) in p_style.items():
        sub = df_panel[(df_panel["Class"] == cls) & (~df_panel["Role"].str.contains("Redesign"))]
        ax.scatter(sub["log10_Kp_AKAP5_Brush"], sub["log10_Kp_PDE4D_Hub"], c=col, marker=mk, s=60, alpha=0.9, edgecolors="white", lw=0.6, label=cls, zorder=4)
        sub_m = df_panel[(df_panel["Class"] == cls) & (df_panel["Role"].str.contains("Redesign"))]
        if len(sub_m):
            ax.scatter(sub_m["log10_Kp_AKAP5_Brush"], sub_m["log10_Kp_PDE4D_Hub"], facecolors="none", edgecolors=col, marker=mk, s=64, lw=1.5, zorder=5)

    # Arrow Losartan -> EXP3174
    idx = df_panel.set_index("Drug")
    los, exp = idx.loc["Losartan"], idx.loc["EXP3174_Losartan_Metab"]
    ax.annotate("", xy=(exp["log10_Kp_AKAP5_Brush"], exp["log10_Kp_PDE4D_Hub"]),
                xytext=(los["log10_Kp_AKAP5_Brush"], los["log10_Kp_PDE4D_Hub"]),
                arrowprops=dict(arrowstyle="->", color="#B91C1C", lw=2.0), zorder=6)
    # Arrow Atorvastatin -> Atorvastatin_M4_Polar
    at0, atp = idx.loc["Atorvastatin"], idx.loc["Atorvastatin_M4_Polar"]
    ax.annotate("", xy=(atp["log10_Kp_AKAP5_Brush"], atp["log10_Kp_PDE4D_Hub"]),
                xytext=(at0["log10_Kp_AKAP5_Brush"], at0["log10_Kp_PDE4D_Hub"]),
                arrowprops=dict(arrowstyle="->", color="#047857", lw=2.0), zorder=6)

    dyad_labels = {
        "Telmisartan": (0.98, 2.38),
        "Candesartan": (-0.28, 2.26),
        "Valsartan": (-0.52, 1.72),
        "EXP3174_Losartan_Metab": (-0.42, 1.94),
        "Losartan": (0.28, 1.48),
        "Atorvastatin": (0.62, 1.76),
        "Atorvastatin_M4_Polar": (-0.05, 0.92),
        "Pravastatin": (-0.62, 0.25),
        "Carvedilol": (0.92, 0.85),
        "Metoprolol": (0.35, -0.20),
        "Atenolol": (0.22, -0.50),
    }
    for nm, (tx, ty) in dyad_labels.items():
        if nm in idx.index:
            r = idx.loc[nm]
            short = nm.replace("_Losartan_Metab", "").replace("_M4_Polar", " M4-Polar")
            ax.annotate(short, xy=(r["log10_Kp_AKAP5_Brush"], r["log10_Kp_PDE4D_Hub"]), xytext=(tx, ty),
                        fontsize=7.1, color="#1F2937", arrowprops=dict(arrowstyle="-", color="#9CA3AF", lw=0.6))

    ax.set_xlabel("Polyanionic AKAP5 (AKAP79) Brush log10(Kp)")
    ax.set_ylabel("Cationic Arg-Rich PDE4D Hub log10(Kp)")
    ax.set_title("B. Complementary Cardiac Dyad Niches (GDMT Synergy)\nARBs Hit PDE4D (+psi); Beta-Blockers Hit AKAP5 (-psi); Carvedilol Bridges", fontsize=9.2, fontweight="bold")
    ax.legend(loc="lower left", fontsize=7.5, frameon=True, facecolor="white")
    apply_publication_spines(ax)

    # Panel C: Statin Muscle Condensate Sink vs Redesign Sparing
    ax = axes[2]
    order_st = [
        "Atorvastatin", "Atorvastatin_M4_Fsp3", "Atorvastatin_M4_Polar",
        "Fluvastatin", "Fluvastatin_M4_Fsp3",
        "Pitavastatin", "Pitavastatin_M4_Fsp3",
        "Rosuvastatin", "Pravastatin",
    ]
    st_sub = df_stat.set_index("Statin").loc[order_st].reset_index()
    y = np.arange(len(st_sub))
    cols = ["#059669" if "M4" in s else ("#DC2626" if s == "Atorvastatin" else ("#2563EB" if s in ("Rosuvastatin", "Pravastatin") else "#D97706")) for s in st_sub["Statin"]]
    ax.barh(y, st_sub["Kp_Muscle_Sink"], color=cols, alpha=0.88, height=0.66)
    for i, val in enumerate(st_sub["Kp_Muscle_Sink"]):
        ax.text(val + 0.8, i, f"{val:.1f}x", va="center", fontsize=7.6, fontweight="bold", color="#111827")
    ax.set_yticks(y)
    ax.set_yticklabels([s.replace("_", " ") for s in st_sub["Statin"]], fontsize=8.0)
    ax.invert_yaxis()
    ax.set_xlim(0, 51)
    ax.set_xlabel("Predicted Skeletal-Muscle Arg-Rich Condensate Partitioning (Kp)")
    ax.set_title("C. Statin Skeletal-Muscle Condensate Sink\nAtorvastatin 61x > Pravastatin | M4 Fsp3/Polar Cuts Sink 2.2-5.6x", fontsize=9.2, fontweight="bold")
    apply_publication_spines(ax)

    fig.savefig(FIG_DIR / "fig01_lombardo_cv_mirror_and_statin_myopathy.png", dpi=300, facecolor="white")
    plt.close(fig)
    print("Saved fig01_lombardo_cv_mirror_and_statin_myopathy.png")


def render_fig02() -> None:
    set_safe_plot_style()
    df_sp = pd.read_csv(RES_DIR / "cv_cross_species_idr_grammar.csv")
    df_var = pd.read_csv(RES_DIR / "cv_human_variants_idr_biophysics.csv")

    fig, axes = plt.subplots(1, 2, figsize=(15.4, 5.4), layout="constrained")

    # Panel A: Cross-species Cardiac Dyad & HMGCR IDR Net Charge
    ax = axes[0]
    genes = ["AKAP5", "CACNA1C", "PDE4D", "RYR2", "HMGCR"]
    sp_order = [
        ("Homo sapiens", "Human", "#1D4ED8"),
        ("Sus scrofa (Pig)", "Pig", "#0891B2"),
        ("Canis lupus (Dog)", "Dog", "#0284C7"),
        ("Mus musculus (AKAP150)", "Mouse", "#DC2626"),
        ("Rattus norvegicus (AKAP150)", "Rat", "#F97316"),
        ("Danio rerio", "Zebrafish", "#059669"),
        ("Xenopus tropicalis", "Frog", "#7C3AED"),
    ]
    # Normalize species names cleanly for matching
    def norm_sp(s: str) -> str:
        if "Homo" in s: return "Human"
        if "Sus" in s: return "Pig"
        if "Canis" in s: return "Dog"
        if "Mus" in s: return "Mouse"
        if "Rattus" in s: return "Rat"
        if "Danio" in s: return "Zebrafish"
        if "Xenopus" in s: return "Frog"
        return s

    df_sp["SpShort"] = df_sp["Species"].apply(norm_sp)
    short_order = [("Human", "#1D4ED8"), ("Pig", "#0891B2"), ("Dog", "#0284C7"), ("Mouse", "#DC2626"), ("Rat", "#F97316"), ("Zebrafish", "#059669"), ("Frog", "#7C3AED")]
    x_pos = np.arange(len(genes))
    width = 0.115
    for si, (sp_lbl, col) in enumerate(short_order):
        xs, ys = [], []
        offset = (si - len(short_order) / 2.0 + 0.5) * width
        for gi, g in enumerate(genes):
            sub = df_sp[(df_sp["Gene"] == g) & (df_sp["SpShort"] == sp_lbl)]
            if len(sub):
                xs.append(x_pos[gi] + offset)
                ys.append(float(sub.iloc[0]["Q_net"]))
        if xs:
            ax.bar(xs, ys, width=width, color=col, label=sp_lbl, alpha=0.92)

    ax.axhline(0, color="#111827", lw=1.0)
    ax.annotate("Mouse/Rat AKAP150\n(-47e / -43e, +318 aa!)\nvs Human/Dog -12e",
                xy=(0.08, -46.0), xytext=(1.1, -43.0), fontsize=7.6, fontweight="bold", color="#991B1B",
                arrowprops=dict(arrowstyle="->", color="#991B1B", lw=1.2))
    ax.set_xticks(x_pos)
    ax.set_xticklabels(["AKAP5\n(Dyad Brush)", "CACNA1C\n(CaV1.2 C-tail)", "PDE4D\n(cAMP Hub)", "RYR2\n(SR Ca2+ Hub)", "HMGCR\n(Statin Linker)"])
    ax.set_ylabel("IDR Net Charge Q at pH 7.4 (e)")
    ax.set_title("A. Cross-Species Cardiac & HMGCR IDR Translation Gap\nDog/Pig Match Human AKAP79; Rodent AKAP150 Has 4x More Negative Charge", fontsize=9.3, fontweight="bold")
    ax.legend(ncol=4, fontsize=7.4, loc="upper right", frameon=True, facecolor="white")
    apply_publication_spines(ax)

    # Panel B: Human gnomAD Variants, Ischemic Acidosis & HF Phosphorylation
    ax = axes[1]
    picks = [
        ("PDE4D", "Human_WT_pH6.4_Ischemia", "PDE4D Ischemia pH 6.4 (+13.8e)"),
        ("PDE4D", "PDE4D_p.S20R_FIN", "PDE4D FIN p.S20R (1.2%)"),
        ("PDE4D", "Human_WT_pH7.4", "PDE4D Human WT (pH 7.4)"),
        ("CACNA1C", "CACNA1C_p.G1841R_AFR_pH64", "CaV1.2 AFR G1841R Ischemia (+9.4e)"),
        ("CACNA1C", "Human_WT_pH6.4_Ischemia", "CaV1.2 WT Ischemia pH 6.4 (+8.4e)"),
        ("CACNA1C", "Human_WT_pH7.4", "CaV1.2 WT Basal (pH 7.4)"),
        ("CACNA1C", "Human_Phospho_3pS_pH7.4", "CaV1.2 PKA S1981 (+3pS)"),
        ("RYR2", "Human_WT_pH7.4", "RyR2 Basal (10.5% Arom)"),
        ("RYR2", "Human_Phospho_6pS_pH7.4", "RyR2 HF Hyperphospho (+6pS, -10.9e)"),
        ("HMGCR", "Human_WT_pH7.4", "HMGCR Statin Linker WT (-6.1e)"),
        ("AKAP5", "AKAP5_p.E314K_AFR", "AKAP5 AFR E314K (2.7%, +2e flip)"),
        ("AKAP5", "Human_WT_pH7.4", "AKAP5 Human WT (-12.1e)"),
        ("AKAP5", "AKAP5_p.R188Q_AFR", "AKAP5 AFR R188Q (10.3%, -13.1e)"),
    ]
    labels, vals, cols = [], [], []
    for g, cond, lbl in picks:
        sub = df_var[(df_var["Gene"] == g) & (df_var["Condition"] == cond)]
        if len(sub):
            v = float(sub.iloc[0]["psi_Donnan_mV"])
            labels.append(lbl)
            vals.append(v)
            cols.append("#DC2626" if v > 0 else "#2563EB")
    y = np.arange(len(labels))
    ax.barh(y, vals, color=cols, alpha=0.86, height=0.68)
    ax.axvline(0, color="#111827", lw=1.0)
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=7.8)
    ax.invert_yaxis()
    ax.set_xlabel("Internal Condensate Donnan Potential psi (mV, at 150 mg/mL)")
    ax.set_title("B. Cardiac Dyad Polarity Under Ischemia, HF Phospho & gnomAD Variants\nRed (+psi): Enriches ARBs/Statins | Blue (-psi): Enriches Beta-Blockers", fontsize=9.3, fontweight="bold")
    apply_publication_spines(ax)

    fig.savefig(FIG_DIR / "fig02_cv_cross_species_and_gnomad_dyad.png", dpi=300, facecolor="white")
    plt.close(fig)
    print("Saved fig02_cv_cross_species_and_gnomad_dyad.png")


def render_fig03_calvados() -> None:
    sum_csv = RES_DIR / "calvados2_wave2_summary.csv"
    if not sum_csv.exists():
        print("calvados2_wave2_summary.csv not yet present; skipping fig03.")
        return
    df = pd.read_csv(sum_csv)
    if len(df) == 0:
        return

    set_safe_plot_style()
    fig, axes = plt.subplots(1, 3, figsize=(17.2, 5.5), layout="constrained")
    slab_dir = RES_DIR / "calvados2_slabs"

    # Panel A: Suite C1 AKAP5 + PDE4D Cardiac Dyad Slabs
    ax = axes[0]
    c1_plot = [
        ("C1_AKAP5_PDE4D_Human_WT", "Human WT (pH 7.4)", "#1D4ED8", "-"),
        ("C1_AKAP5_PDE4D_Ischemia_pH64", "Ischemia (pH 6.4)", "#DC2626", "-"),
        ("C1_AKAP5_R188Q_AFR_PDE4D", "AFR AKAP5 R188Q (10.3%)", "#D97706", "--"),
        ("C1_AKAP5_E314K_AFR_PDE4D", "AFR AKAP5 E314K (+2e)", "#7C3AED", "-."),
        ("C1_AKAP5_G291R_EAS_PDE4D", "EAS AKAP5 G291R", "#0891B2", ":"),
        ("C1_AKAP5_PDE4D_Mouse_WT", "Mouse AKAP150+PDE4D", "#059669", "--"),
    ]
    for tag, lbl, col, ls in c1_plot:
        pf = slab_dir / f"{tag}_profiles.json"
        if pf.exists():
            p = json.loads(pf.read_text())
            z = np.array(p["z_nm"]) - 0.5 * (p["z_nm"][0] + p["z_nm"][-1])
            ax.plot(z, p["rho_mg_mL"], color=col, ls=ls, lw=1.9, label=lbl)
    ax.set_xlim(-44, 44)
    ax.set_xlabel("Distance from Slab Center z (nm)")
    ax.set_ylabel("Protein Density rho(z) [mg/mL]")
    ax.set_title("A. CALVADOS-2 Cardiac Dyad (AKAP5 + PDE4D)\nIschemia, AFR R188Q/E314K, EAS G291R & Mouse AKAP150", fontsize=9.3, fontweight="bold")
    ax.legend(fontsize=7.0, frameon=True, facecolor="white")
    apply_publication_spines(ax)

    # Panel B: Spatial Donnan Potential Across Cardiac & HMGCR Niches
    ax = axes[1]
    niche_plot = [
        ("C1_PDE4D_Human_WT_Solo", "PDE4D Hub (+psi ARB Sink)", "#DC2626", "-"),
        ("C1_AKAP5_Human_WT_Solo", "AKAP5 Brush (-psi BB Sink)", "#2563EB", "-"),
        ("C1_AKAP5_PDE4D_Ischemia_pH64", "AKAP5+PDE4D Ischemia pH 6.4", "#F97316", "--"),
        ("C2_CACNA1C_Phospho_3pS", "CaV1.2 PKA S1981 (+3pS)", "#7C3AED", "-"),
        ("C3_RYR2_Human_HF_6pS", "RyR2 HF Hyperphospho (+6pS)", "#0284C7", "--"),
        ("C3_HMGCR_Human_WT", "HMGCR Statin Linker WT", "#059669", "-."),
    ]
    for tag, lbl, col, ls in niche_plot:
        pf = slab_dir / f"{tag}_profiles.json"
        if pf.exists():
            p = json.loads(pf.read_text())
            z = np.array(p["z_nm"]) - 0.5 * (p["z_nm"][0] + p["z_nm"][-1])
            ax.plot(z, p["psi_mV"], color=col, ls=ls, lw=2.0, label=lbl)
    ax.axhline(0, color="#111827", lw=0.9)
    ax.set_xlim(-44, 44)
    ax.set_xlabel("Distance from Slab Center z (nm)")
    ax.set_ylabel("Local Donnan Potential psi(z) [mV]")
    ax.set_title("B. Explicit Spatial Donnan Potential in Cardiac Dyad\nCationic PDE4D vs. Anionic AKAP5 / HF RyR2 / HMGCR", fontsize=9.3, fontweight="bold")
    ax.legend(fontsize=7.0, frameon=True, facecolor="white")
    apply_publication_spines(ax)

    # Panel C: Summary bar chart of Dense-Core Concentration across all completed Wave 2 slabs
    ax = axes[2]
    y = np.arange(len(df))
    cols = ["#DC2626" if "C1_" in t else ("#7C3AED" if "C2_" in t else "#059669") for t in df["job_tag"]]
    ax.barh(y, df["c_dense_mg_mL"], color=cols, alpha=0.86, height=0.7)
    ax.set_yticks(y)
    ax.set_yticklabels([t.replace("C1_", "").replace("C2_", "").replace("C3_", "") for t in df["job_tag"]], fontsize=7.0)
    ax.invert_yaxis()
    ax.set_xlabel("Dense Core Concentration c_dense (mg/mL)")
    ax.set_title(f"C. CALVADOS-2 Cardiac/HMGCR Stability ({len(df)} Slabs)\nRed=AKAP5/PDE4D | Purple=CaV1.2 | Green=RyR2/HMGCR", fontsize=9.3, fontweight="bold")
    apply_publication_spines(ax)

    fig.savefig(FIG_DIR / "fig03_calvados2_wave2_cardiac_slabs.png", dpi=300, facecolor="white")
    plt.close(fig)
    print(f"Saved fig03_calvados2_wave2_cardiac_slabs.png ({len(df)} jobs)")


if __name__ == "__main__":
    render_fig01()
    render_fig02()
    render_fig03_calvados()
