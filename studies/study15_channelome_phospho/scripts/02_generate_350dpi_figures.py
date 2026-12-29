#!/usr/bin/env python3
"""
Generate 6 Publication-Grade 350-DPI Multi-Panel Figures (PNG + PDF) for Sim_P19
Human Channelome Phospho-Condensate & Bioelectric Gating Atlas.
Strictly CPU-only (CUDA_VISIBLE_DEVICES="").
Also writes Table_S0 (Master 36-job table) and Table_S3b (Electro-Thermodynamic Regression Laws).
"""
from __future__ import annotations

import os
os.environ["CUDA_VISIBLE_DEVICES"] = ""

import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import matplotlib.patches as mpatches
import numpy as np
import pandas as pd
from scipy import stats

OUT_ROOT = Path(r"Z:\Matt\Sim_P19_Channelome_Analysis_Results")
TABLES_DIR = OUT_ROOT / "tables"
DATA_DIR = OUT_ROOT / "processed_data"
FIGS_DIR = OUT_ROOT / "figures"
SRC_SUMMARY = Path(r"Z:\Matt\Sim_P19_Channelome_PhosphoCondensate_Atlas\LIVE_SIM_P19_CHANNELOME_SUMMARY.csv")

# Publication styling
plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.5,
    "axes.labelweight": "bold",
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "legend.fontsize": 8.2,
    "legend.frameon": True,
    "legend.facecolor": "white",
    "legend.edgecolor": "#CBD5E1",
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.linewidth": 0.9,
    "axes.edgecolor": "#334155",
    "xtick.color": "#1E293B",
    "ytick.color": "#1E293B",
    "text.color": "#0F172A",
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "savefig.facecolor": "white",
    "savefig.dpi": 350,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

# Palette
C_CLASS_A = "#C83E4D"      # Crimson (Brush-Solubilizer)
C_CLASS_A_LT = "#F4A261"   # Warm Amber
C_CLASS_B = "#0F766E"      # Deep Teal (Condensation-Promoter)
C_CLASS_B_LT = "#2563EB"   # Royal Blue
C_KILL = "#64748B"         # Slate Gray (Kill-Switch)
C_WT = "#1D4ED8"           # Cobalt Blue (WT)
C_MUT = "#DC2626"          # Red-Crimson (Mutant / PKA)
C_PKA = "#D97706"          # Amber-Gold
C_EXCL = "#B91C1C"         # Drug Excluded
C_NEUT = "#475569"         # Drug Neutral
C_CAT = "#0D9488"          # Drug Cationic (+1e)


def panel_tag(ax, label: str, x: float = -0.12, y: float = 1.07) -> None:
    ax.text(x, y, label, transform=ax.transAxes, fontsize=13, fontweight="bold",
            va="top", ha="left", color="#0F172A")


def save_fig(fig, stem: str) -> None:
    png_path = FIGS_DIR / f"{stem}.png"
    pdf_path = FIGS_DIR / f"{stem}.pdf"
    fig.savefig(png_path, dpi=350, bbox_inches="tight", pad_inches=0.14)
    fig.savefig(pdf_path, bbox_inches="tight", pad_inches=0.14)
    plt.close(fig)
    print(f"Saved {stem}.png (350 DPI) & .pdf")


def build_extra_tables() -> None:
    # Table S0: Master 36-job campaign table enriched with verified key metrics
    live = pd.read_csv(SRC_SUMMARY)
    s1 = pd.read_csv(TABLES_DIR / "Table_S1_P19A_Channelome_CG_Master.csv")
    s4a = pd.read_csv(TABLES_DIR / "Table_S4a_P19B_MD_Replicates_Master.csv")
    s5 = pd.read_csv(TABLES_DIR / "Table_S5_P19C_Drug_Partitioning_Enriched.csv")
    diag = json.loads((DATA_DIR / "audit_diagnostics.json").read_text(encoding="utf-8"))

    # Merge verified bootstrap SE & dG into master 36-job overview
    cg_merge = pd.concat([
        s1[["job_id", "Kp_boot_SE_b5", "Kp_CI95_lo_b5", "Kp_CI95_hi_b5", "dG_kcal_mol", "dG_kcal_SE", "net_Q_e", "system_NCPR"]],
        s5.rename(columns={"Kp_boot_SE": "Kp_boot_SE_b5", "Kp_CI95_lo": "Kp_CI95_lo_b5", "Kp_CI95_hi": "Kp_CI95_hi_b5"})[
            ["job_id", "Kp_boot_SE_b5", "Kp_CI95_lo_b5", "Kp_CI95_hi_b5", "dG_kcal_mol", "dG_kcal_SE"]
        ],
    ], ignore_index=True)
    m = live.merge(cg_merge, on="job_id", how="left")
    m = m.merge(s4a[["job_id", "rmsd_core_eq_A", "rg_eq_A", "rmsf_all_mean_A", "max_caca_bond_A", "pbc_artifact_free"]], on="job_id", how="left")
    m.to_csv(TABLES_DIR / "Table_S0_Sim_P19_Master_Campaign_36Jobs.csv", index=False)

    # Table S3b: Electro-Thermodynamic Regression Laws
    corr = diag["donnan_and_switching_correlations"]
    rows = []
    for k, v in corr.items():
        rows.append({"law_id": k, **v})
    pd.DataFrame(rows).to_csv(TABLES_DIR / "Table_S3b_ElectroThermodynamic_Laws.csv", index=False)
    print("Saved Table_S0 and Table_S3b.")


# =============================================================================
# FIGURE 1: Binary Channelome Phospho-Switching Atlas (P19A Overview)
# =============================================================================
def make_fig1(s1: pd.DataFrame, s1b: pd.DataFrame, s3: pd.DataFrame, cg_npz: np.lib.npyio.NpzFile) -> None:
    fig = plt.figure(figsize=(15.2, 10.4))
    gs = gridspec.GridSpec(2, 2, hspace=0.40, wspace=0.38, height_ratios=[1.08, 1.0])

    # --- Panel A: Paired Kp across all 18 P19A states (+ SCN8A scaffold) ---
    axA = fig.add_subplot(gs[0, 0])
    panel_tag(axA, "A")

    order = [
        ("CFTR WT\n(slab)", "P19A_01_CFTR_Rdom_WT_slab", "CFTR_R", C_WT),
        ("CFTR WT\n(disp)", "P19A_02_CFTR_Rdom_WT_disp", "CFTR_R", "#60A5FA"),
        ("CFTR 9pS\n(slab)", "P19A_03_CFTR_Rdom_9pS_PKA_slab", "CFTR_R_9pS", C_CLASS_A),
        ("CFTR 9pS\n(disp)", "P19A_04_CFTR_Rdom_9pS_PKA_disp", "CFTR_R_9pS", "#F87171"),
        ("CFTR 9S->A\n(KillSw)", "P19A_05_CFTR_Rdom_9SA_KillSwitch_slab", "CFTR_R_9SA", C_KILL),
        ("SCN10A\nWT", "P19A_06_SCN10A_Nav18_WT_slab", "SCN10A", C_WT),
        ("SCN10A\n6pS", "P19A_07_SCN10A_Nav18_6pS_PKA_slab", "SCN10A_6pS", C_CLASS_A),
        ("KCNQ2\nWT", "P19A_08_KCNQ2_Kv72_WT_slab", "KCNQ2", C_WT),
        ("KCNQ2\n3pS", "P19A_09_KCNQ2_Kv72_3pS_PKA_slab", "KCNQ2_3pS", C_CLASS_A),
        ("HCN2 WT\n(slab)", "P19A_10_HCN2_CIDR_WT_slab", "HCN2", C_WT),
        ("HCN2 6pS\n(slab)", "P19A_12_HCN2_CIDR_6pS_PKA_slab", "HCN2_6pS", C_CLASS_B),
        ("HCN2 R->Q\n(KillSw)", "P19A_14_HCN2_CIDR_RtoQ_KillSwitch_slab", "HCN2_RQ", C_KILL),
        ("HCN4\nWT", "P19A_15_HCN4_CIDR_WT_slab", "HCN4", C_WT),
        ("HCN4\n2pS", "P19A_16_HCN4_CIDR_2pS_PKA_slab", "HCN4_2pS", C_CLASS_B),
        ("SCN8A*\nWT", "P19A_17_SCN8A_WT_plus_AKAP5_slab", "SCN8A", C_WT),
        ("SCN8A*\n4pS", "P19A_18_SCN8A_4pS_PKA_plus_AKAP5_slab", "SCN8A_4pS", C_CLASS_B),
        ("AKAP5\n(+WT)", "P19A_17_SCN8A_WT_plus_AKAP5_slab", "AKAP5", "#60A5FA"),
        ("AKAP5\n(+4pS)", "P19A_18_SCN8A_4pS_PKA_plus_AKAP5_slab", "AKAP5", "#14B8A6"),
    ]
    xs = np.arange(len(order))
    kps, err_lo, err_hi, cols, lbls = [], [], [], [], []
    for lb, jid, sp, col in order:
        r = s1b[(s1b["job_id"] == jid) & (s1b["species"] == sp)].iloc[0]
        kp = r["Kp_runner"]
        kps.append(kp)
        err_lo.append(max(0.0, kp - r["Kp_CI95_lo_b5"]))
        err_hi.append(max(0.0, r["Kp_CI95_hi_b5"] - kp))
        cols.append(col)
        lbls.append(lb)

    axA.bar(xs, kps, color=cols, width=0.72, edgecolor="#1E293B", linewidth=0.5, alpha=0.92, zorder=3)
    axA.errorbar(xs, kps, yerr=[err_lo, err_hi], fmt="none", ecolor="#0F172A", elinewidth=1.0, capsize=2.2, zorder=4)
    axA.axhline(1.0, color="#64748B", ls="--", lw=1.0, zorder=2)
    axA.axvline(8.5, color="#334155", ls=":", lw=1.2)
    axA.text(4.0, 13.45, "Class A: Brush-Solubilizers\n(PKA lowers $K_p$)", ha="center", va="top",
             fontsize=8.2, fontweight="bold", color=C_CLASS_A,
             bbox=dict(boxstyle="round,pad=0.25", fc="#FFF1F2", ec=C_CLASS_A, lw=0.7))
    axA.text(13.2, 13.45, "Class B: Promoters / Neutralizers\n(PKA stabilizes / boosts $K_p$)", ha="center", va="top",
             fontsize=8.2, fontweight="bold", color=C_CLASS_B,
             bbox=dict(boxstyle="round,pad=0.25", fc="#F0FDFA", ec=C_CLASS_B, lw=0.7))
    axA.set_xticks(xs)
    axA.set_xticklabels(lbls, rotation=58, ha="right", fontsize=7.1)
    axA.set_ylabel("Partition Coefficient $K_p$ (95% Boot CI)")
    axA.set_ylim(0, 14.1)
    axA.grid(axis="y", alpha=0.28, ls="--")
    axA.set_title("Channelome Phase-Separation Atlas (*SCN8A scaffold w/ AKAP5)")

    # --- Panel B: PKA Transfer Free Energy Shift ddG_PKA ---
    axB = fig.add_subplot(gs[0, 1])
    panel_tag(axB, "B")

    # Select 8 clean transitions (slab + disp for CFTR/HCN2 + AKAP5 client + SCN8A scaffold)
    sub_b = s3[s3["transition"] != "HCN2 C-IDR (disp)"].copy()
    sub_b = sub_b.sort_values("ddG_PKA_kcal", ascending=True).reset_index(drop=True)
    y_pos = np.arange(len(sub_b))
    b_cols = [C_CLASS_A if v > 0 else C_CLASS_B for v in sub_b["ddG_PKA_kcal"]]
    axB.barh(y_pos, sub_b["ddG_PKA_kcal"], xerr=1.96 * sub_b["ddG_SE_kcal"],
             color=b_cols, edgecolor="#1E293B", linewidth=0.6, alpha=0.9, height=0.66,
             error_kw=dict(ecolor="#0F172A", lw=1.0, capsize=2.5), zorder=3)
    axB.axvline(0.0, color="#0F172A", lw=1.1, zorder=4)
    for i, r in sub_b.iterrows():
        val = r["ddG_PKA_kcal"]
        p = r["p_ddG_bootZ"]
        sig = "***" if p < 0.001 else ("**" if p < 0.01 else ("*" if p < 0.05 else "ns"))
        off = 0.03 if val >= 0 else -0.03
        ha = "left" if val >= 0 else "right"
        x_txt = val + (1.96 * r["ddG_SE_kcal"] + 0.025 if val >= 0 else -(1.96 * r["ddG_SE_kcal"] + 0.025))
        axB.text(x_txt, i, f"{val:+.2f} ({sig})", va="center", ha=ha, fontsize=7.8, fontweight="bold",
                 color=C_CLASS_A if val > 0 else C_CLASS_B)
    short_b_map = {
        "CFTR R-dom (slab)": "CFTR R-dom (slab)",
        "CFTR R-dom (disp)": "CFTR R-dom (disp)",
        "SCN10A Nav1.8 I-II": "SCN10A Nav1.8",
        "KCNQ2 Kv7.2 C-tail": "KCNQ2 Kv7.2",
        "HCN2 C-IDR (slab)": "HCN2 C-IDR (slab)",
        "HCN4 C-IDR": "HCN4 C-IDR",
        "SCN8A Nav1.6 (scaffold w/ AKAP5)": "SCN8A (scaffold)",
        "AKAP5 (client w/ SCN8A)": "AKAP5 (client)",
    }
    axB.set_yticks(y_pos)
    axB.set_yticklabels([short_b_map.get(t, t) for t in sub_b["transition"]], fontsize=8.3)
    axB.set_xlabel(r"$\Delta\Delta G_{\mathrm{PKA}} = \Delta G_{\mathrm{PKA}} - \Delta G_{\mathrm{WT}}$ (kcal/mol, 95% CI)")
    axB.set_xlim(-1.02, 0.68)
    axB.grid(axis="x", alpha=0.28, ls="--")
    axB.set_title("Bimodal PKA Free-Energy Switch (Destabilize vs. Stabilize)")
    axB.text(-0.94, 7.25, "<- Promotes Condensation", fontsize=7.8, fontweight="bold", color=C_CLASS_B)
    axB.text(0.61, 0.2, "Dissolves Brush ->", fontsize=7.8, fontweight="bold", color=C_CLASS_A, ha="right")

    # --- Panel C: Donnan Potential Vm across all 18 P19A states ---
    axC = fig.add_subplot(gs[1, 0])
    panel_tag(axC, "C")

    short_names = [
        "CFTR WT (s)", "CFTR WT (d)", "CFTR 9pS (s)", "CFTR 9pS (d)", "CFTR 9S->A",
        "SCN10A WT", "SCN10A 6pS", "KCNQ2 WT", "KCNQ2 3pS",
        "HCN2 WT (s)", "HCN2 WT (d)", "HCN2 6pS (s)", "HCN2 6pS (d)", "HCN2 R->Q",
        "HCN4 WT", "HCN4 2pS", "SCN8A WT+AK5", "SCN8A 4pS+AK5"
    ]
    vms = s1["donnan_Vm_core_mV"].values
    vm_sems = s1["donnan_Vm_core_SEM"].values
    c_vm = [C_CLASS_B if v >= 0 else C_CLASS_A for v in vms]
    # Color kill switches gray
    c_vm[4] = C_KILL
    c_vm[13] = C_KILL
    x18 = np.arange(18)
    axC.bar(x18, vms, yerr=vm_sems, color=c_vm, edgecolor="#1E293B", linewidth=0.5, width=0.72,
            capsize=2.0, error_kw=dict(lw=0.9, ecolor="#0F172A"), zorder=3)
    axC.axhline(0.0, color="#0F172A", lw=1.0, zorder=4)
    axC.axvline(8.5, color="#334155", ls=":", lw=1.1)
    # Annotate CFTR polarity flip
    axC.annotate("CFTR polarity flip\n-5.9 mV", xy=(3.0, -4.90), xytext=(6.2, -5.95),
                 fontsize=7.8, fontweight="bold", color=C_CLASS_A, ha="center",
                 arrowprops=dict(arrowstyle="->", color=C_CLASS_A, lw=1.0))
    axC.annotate("HCN2 neutral.\n+4.0 -> +0.38 mV", xy=(11.5, 0.5), xytext=(11.5, 4.95),
                 fontsize=7.6, fontweight="bold", color=C_CLASS_B, ha="center",
                 arrowprops=dict(arrowstyle="->", color=C_CLASS_B, lw=1.0))
    axC.set_xticks(x18)
    axC.set_xticklabels(short_names, rotation=58, ha="right", fontsize=7.2)
    axC.set_ylabel("Core Donnan Potential $V_m$ (mV)")
    axC.set_ylim(-6.75, 5.95)
    axC.grid(axis="y", alpha=0.28, ls="--")
    axC.set_title("Electrostatic Donnan Potential Atlas (150 mM, $\\lambda_D=0.7785$ nm)")

    # --- Panel D: CFTR R-domain Density & Donnan z-profiles ---
    axD = fig.add_subplot(gs[1, 1])
    panel_tag(axD, "D")
    axD2 = axD.twinx()
    axD2.spines["right"].set_visible(True)
    axD2.spines["right"].set_color("#475569")

    for jid, sp, lbl, col, ls in [
        ("P19A_01_CFTR_Rdom_WT_slab", "CFTR_R", "CFTR WT ($K_p=3.23$, $V_m=+1.36$ mV)", C_WT, "-"),
        ("P19A_05_CFTR_Rdom_9SA_KillSwitch_slab", "CFTR_R_9SA", "CFTR 9S->A KillSw ($K_p=2.74$, $+1.27$ mV)", C_KILL, "--"),
        ("P19A_03_CFTR_Rdom_9pS_PKA_slab", "CFTR_R_9pS", "CFTR 9pS PKA ($K_p=1.86$, $-4.34$ mV)", C_CLASS_A, "-"),
    ]:
        z = cg_npz[f"{jid}__z_nm"]
        m = cg_npz[f"{jid}__sp__{sp}__mean"]
        se = cg_npz[f"{jid}__sp__{sp}__sem"]
        axD.plot(z, m, color=col, ls=ls, lw=2.0, label=lbl)
        axD.fill_between(z, m - se, m + se, color=col, alpha=0.14)

    # Overlay Donnan profiles on twin axis (dashed thin)
    z_wt = cg_npz["P19A_01_CFTR_Rdom_WT_slab__z_nm"]
    axD2.plot(z_wt, cg_npz["P19A_01_CFTR_Rdom_WT_slab__donnan"], color=C_WT, ls=":", lw=1.5, alpha=0.85)
    axD2.plot(z_wt, cg_npz["P19A_03_CFTR_Rdom_9pS_PKA_slab__donnan"], color=C_CLASS_A, ls=":", lw=1.5, alpha=0.85)
    axD2.axhline(0, color="#94A3B8", lw=0.7, ls="-.")
    axD.axvspan(-7.5, 7.5, color="#F1F5F9", alpha=0.6, zorder=0)
    axD.set_xlabel("Box Coordinate $z$ Relative to Slab Center (nm)")
    axD.set_ylabel("Protein Density (mg/mL)")
    axD2.set_ylabel("Local Donnan $V_m(z)$ (mV, dotted)", color="#475569")
    axD.set_xlim(-46, 46)
    axD.set_ylim(0, 125)
    axD2.set_ylim(-6.2, 6.2)
    axD.grid(alpha=0.25, ls="--")
    axD.legend(loc="upper right", fontsize=7.6)
    axD.set_title("CFTR R-Domain Brush Solubilization & Donnan Inversion")

    fig.suptitle("Sim_P19 Suite P19A: Binary Human Channelome PKA Phospho-Switching Atlas (18 x 30 ns Exact-$\\lambda_D$ CG)",
                 fontsize=12.5, fontweight="bold", y=0.995)
    save_fig(fig, "Fig1_Binary_Channelome_PhosphoSwitching_Atlas")


# =============================================================================
# FIGURE 2: Electro-Thermodynamic Scaling Laws & Bidirectional Convergence
# =============================================================================
def make_fig2(s1: pd.DataFrame, s2: pd.DataFrame, s3: pd.DataFrame, diag: dict) -> None:
    fig = plt.figure(figsize=(14.2, 10.0))
    gs = gridspec.GridSpec(2, 2, hspace=0.35, wspace=0.28)

    # --- Panel A: Core Vm vs System NCPR across all 18 P19A jobs ---
    axA = fig.add_subplot(gs[0, 0])
    panel_tag(axA, "A")

    x = s1["system_NCPR"].values
    y = s1["donnan_Vm_core_mV"].values
    reg = stats.linregress(x, y)
    xg = np.linspace(x.min() - 0.01, x.max() + 0.01, 100)
    yg = reg.slope * xg + reg.intercept
    # 95% confidence band
    n = len(x)
    s_err = np.sqrt(np.sum((y - (reg.slope * x + reg.intercept)) ** 2) / (n - 2))
    t_val = stats.t.ppf(0.975, n - 2)
    ci = t_val * s_err * np.sqrt(1.0 / n + (xg - x.mean()) ** 2 / np.sum((x - x.mean()) ** 2))

    axA.fill_between(xg, yg - ci, yg + ci, color="#CBD5E1", alpha=0.45, zorder=1)
    axA.plot(xg, yg, color="#0F172A", lw=1.6, ls="--", zorder=2, label=f"OLS: $V_m = {reg.slope:.1f}\\cdot\\mathrm{{NCPR}} + {reg.intercept:.2f}$")

    for i, r in s1.iterrows():
        jid = r["job_id"]
        if "KillSwitch" in jid:
            c, mk = C_KILL, "D"
        elif any(k in jid for k in ("CFTR", "SCN10A", "KCNQ2")):
            c, mk = C_CLASS_A, "o"
        else:
            c, mk = C_CLASS_B, "s"
        axA.scatter(r["system_NCPR"], r["donnan_Vm_core_mV"], c=c, marker=mk, s=55, edgecolors="#0F172A", lw=0.6, zorder=4)

    # Selected non-overlapping labels
    label_specs = [
        ("P19A_04_CFTR_Rdom_9pS_PKA_disp", "CFTR 9pS (d)", (0.012, -0.65)),
        ("P19A_03_CFTR_Rdom_9pS_PKA_slab", "CFTR 9pS (s)", (-0.014, 0.85)),
        ("P19A_07_SCN10A_Nav18_6pS_PKA_slab", "SCN10A 6pS", (0.014, -0.65)),
        ("P19A_09_KCNQ2_Kv72_3pS_PKA_slab", "KCNQ2 3pS", (0.012, -0.55)),
        ("P19A_11_HCN2_CIDR_WT_disp", "HCN2 WT (s/d)", (-0.036, 0.60)),
        ("P19A_17_SCN8A_WT_plus_AKAP5_slab", "SCN8A WT+AK5", (-0.038, 0.65)),
        ("P19A_18_SCN8A_4pS_PKA_plus_AKAP5_slab", "SCN8A 4pS+AK5", (0.008, 0.60)),
        ("P19A_14_HCN2_CIDR_RtoQ_KillSwitch_slab", "HCN2 R->Q", (0.010, -0.65)),
        ("P19A_01_CFTR_Rdom_WT_slab", "CFTR WT", (0.014, -0.55)),
    ]
    for jid, txt, (dx, dy) in label_specs:
        r = s1[s1["job_id"] == jid].iloc[0]
        axA.annotate(txt, (r["system_NCPR"], r["donnan_Vm_core_mV"]),
                     xytext=(r["system_NCPR"] + dx, r["donnan_Vm_core_mV"] + dy),
                     fontsize=7.3, color="#1E293B", arrowprops=dict(arrowstyle="-", color="#94A3B8", lw=0.6))

    axA.axhline(0, color="#94A3B8", lw=0.8, ls=":")
    axA.axvline(0, color="#94A3B8", lw=0.8, ls=":")
    stat_box = f"$n = 18$ CG states\nPearson $r = 0.983$ ($R^2 = 0.966$)\n$p = 3.6 \\times 10^{{-13}}$\nSpearman $\\rho = 0.975$"
    axA.text(0.03, 0.96, stat_box, transform=axA.transAxes, va="top", ha="left", fontsize=8.2,
             bbox=dict(boxstyle="round,pad=0.35", fc="#F8FAFC", ec="#94A3B8", lw=0.8))
    axA.set_xlabel("System Net Charge Per Residue (NCPR, $e$/res)")
    axA.set_ylabel("Core Donnan Potential $V_m$ (mV)")
    axA.set_title("Universal Channelome Donnan Electrostatic Law")
    axA.grid(alpha=0.25, ls="--")

    # --- Panel B: dVm vs dQ across all 8 PKA transitions ---
    axB = fig.add_subplot(gs[0, 1])
    panel_tag(axB, "B")

    pka8 = s3[s3["transition"] != "AKAP5 (client w/ SCN8A)"].copy()
    x2, y2 = pka8["dQ_e"].values, pka8["dVm_mV"].values
    reg2 = stats.linregress(x2, y2)
    xg2 = np.linspace(-19.0, -2.5, 100)
    yg2 = reg2.slope * xg2 + reg2.intercept
    axB.plot(xg2, yg2, color="#0F172A", lw=1.6, ls="--", zorder=2)

    for _, r in pka8.iterrows():
        is_a = "Class A" in r["class"]
        c = C_CLASS_A if is_a else C_CLASS_B
        mk = "o" if "disp" not in r["transition"] else "^"
        axB.scatter(r["dQ_e"], r["dVm_mV"], c=c, marker=mk, s=75, edgecolors="#0F172A", lw=0.7, zorder=4)

    ann_b = {
        "CFTR R-dom (slab)": ("CFTR 9pS (slab)", (0.6, 0.35)),
        "CFTR R-dom (disp)": ("CFTR 9pS (disp)", (0.6, -0.45)),
        "SCN10A Nav1.8 I-II": ("SCN10A 6pS", (-2.6, 0.45)),
        "KCNQ2 Kv7.2 C-tail": ("KCNQ2 3pS", (-2.2, 0.42)),
        "HCN2 C-IDR (slab)": ("HCN2 6pS (s/d)", (-2.8, -0.58)),
        "HCN4 C-IDR": ("HCN4 2pS", (-2.6, -0.45)),
        "SCN8A Nav1.6 (scaffold w/ AKAP5)": ("SCN8A 4pS", (-2.6, -0.48)),
    }
    for tr, (lbl, (dx, dy)) in ann_b.items():
        r = pka8[pka8["transition"] == tr].iloc[0]
        axB.annotate(lbl, (r["dQ_e"], r["dVm_mV"]), xytext=(r["dQ_e"] + dx, r["dVm_mV"] + dy),
                     fontsize=7.8, fontweight="bold", color=C_CLASS_A if "Class A" in r["class"] else C_CLASS_B,
                     arrowprops=dict(arrowstyle="-", color="#94A3B8", lw=0.6))

    stat_b = (f"All 8 transitions: $r = 0.953$ ($R^2 = 0.908$, $p = 2.6 \\times 10^{{-4}}$)\n"
              f"6 unique slabs: $r = 0.934$ ($R^2 = 0.872$, $p = 0.0065$)\n"
              f"Slope: ${reg2.slope:.3f}$ mV/$e$ (approx. $-0.67$ mV per pSer)")
    axB.text(0.03, 0.96, stat_b, transform=axB.transAxes, va="top", ha="left", fontsize=8.0,
             bbox=dict(boxstyle="round,pad=0.35", fc="#F8FAFC", ec="#94A3B8", lw=0.8))
    axB.set_xlabel("PKA Phosphorylation Charge Shift $\\Delta Q$ ($e$/chain)")
    axB.set_ylabel("Core Donnan Potential Shift $\\Delta V_m$ (mV)")
    axB.set_xlim(-19.2, -2.2)
    axB.set_ylim(-6.7, 0.3)
    axB.grid(alpha=0.25, ls="--")
    axB.set_title("Exact Phospho-Donnan Scaling ($\\Delta V_m$ vs. $\\Delta Q$)")

    # --- Panel C: Binary Switching Law: ddG_PKA vs Delta|Vm| ---
    axC = fig.add_subplot(gs[1, 0])
    panel_tag(axC, "C")

    pka6f = s3[s3["transition"].isin([
        "CFTR R-dom (slab)", "SCN10A Nav1.8 I-II", "KCNQ2 Kv7.2 C-tail",
        "HCN2 C-IDR (slab)", "HCN4 C-IDR", "AKAP5 (client w/ SCN8A)"
    ])].copy()
    x3, y3 = pka6f["d_abs_Vm_mV"].values, pka6f["ddG_PKA_kcal"].values
    reg3 = stats.linregress(x3, y3)
    xg3 = np.linspace(-4.2, 3.6, 100)
    axC.plot(xg3, reg3.slope * xg3 + reg3.intercept, color="#0F172A", lw=1.6, ls="--", zorder=2)

    # Quadrant shading
    axC.axvspan(0, 4.2, ymin=0.45, ymax=1.0, color="#FEE2E2", alpha=0.35, zorder=0)
    axC.axvspan(-4.2, 0, ymin=0.0, ymax=0.45, color="#CCFBF1", alpha=0.35, zorder=0)
    axC.axhline(0, color="#334155", lw=1.0)
    axC.axvline(0, color="#334155", lw=1.0)

    short_c = {
        "CFTR R-dom (slab)": ("CFTR 9pS", (-0.8, 0.05)),
        "SCN10A Nav1.8 I-II": ("SCN10A 6pS", (-0.9, 0.05)),
        "KCNQ2 Kv7.2 C-tail": ("KCNQ2 3pS", (0.2, -0.06)),
        "HCN2 C-IDR (slab)": ("HCN2 6pS", (0.2, 0.06)),
        "HCN4 C-IDR": ("HCN4 2pS", (-1.1, -0.07)),
        "AKAP5 (client w/ SCN8A)": ("AKAP5 (+SCN8A 4pS)", (0.2, -0.05)),
    }
    for _, r in pka6f.iterrows():
        is_a = "Class A" in r["class"]
        c = C_CLASS_A if is_a else C_CLASS_B
        axC.errorbar(r["d_abs_Vm_mV"], r["ddG_PKA_kcal"], yerr=r["ddG_SE_kcal"],
                     fmt="o", color=c, ecolor="#334155", markersize=8.5, markeredgecolor="#0F172A",
                     capsize=2.5, lw=1.0, zorder=4)
        lbl, (dx, dy) = short_c[r["transition"]]
        axC.annotate(lbl, (r["d_abs_Vm_mV"], r["ddG_PKA_kcal"]),
                     xytext=(r["d_abs_Vm_mV"] + dx, r["ddG_PKA_kcal"] + dy),
                     fontsize=7.8, fontweight="bold", color=c)

    # Also plot SCN8A scaffold point as hollow star for reference
    r_sc = s3[s3["transition"] == "SCN8A Nav1.6 (scaffold w/ AKAP5)"].iloc[0]
    axC.scatter(r_sc["d_abs_Vm_mV"], r_sc["ddG_PKA_kcal"], marker="*", s=140, color="#0F766E",
                edgecolors="#0F172A", lw=0.7, zorder=5)
    axC.annotate("SCN8A scaffold\n($\\Delta\\Delta G=-0.63$)", (r_sc["d_abs_Vm_mV"], r_sc["ddG_PKA_kcal"]),
                 xytext=(r_sc["d_abs_Vm_mV"] + 0.35, r_sc["ddG_PKA_kcal"] + 0.02),
                 fontsize=7.5, fontweight="bold", color="#0F766E")

    axC.text(0.03, 0.96, f"Binary Switching Law ($n=6$ focal):\nPearson $r = 0.876$ ($R^2 = 0.768$, $p = 0.022$)\n"
                         f"$\\Delta|V_m| > 0 \\Rightarrow$ Class A Dissolution\n$\\Delta|V_m| < 0 \\Rightarrow$ Class B Stabilization",
             transform=axC.transAxes, va="top", ha="left", fontsize=8.0,
             bbox=dict(boxstyle="round,pad=0.35", fc="white", ec="#94A3B8", lw=0.8))
    axC.set_xlabel("Change in Electrostatic Stress $\\Delta|V_m| = |V_{m,\\mathrm{PKA}}| - |V_{m,\\mathrm{WT}}|$ (mV)")
    axC.set_ylabel("Free-Energy Shift $\\Delta\\Delta G_{\\mathrm{PKA}}$ (kcal/mol)")
    axC.set_xlim(-4.1, 3.8)
    axC.set_ylim(-0.74, 0.46)
    axC.grid(alpha=0.25, ls="--")
    axC.set_title("Mechanism of Binary Switching: Electrostatic Stress Relief")

    # --- Panel D: Bidirectional Convergence Audit (Slab vs Dispersed) ---
    axD = fig.add_subplot(gs[1, 1])
    panel_tag(axD, "D")

    x_s = s2["dG_slab_kcal"].values
    y_d = s2["dG_disp_kcal"].values
    g_lo, g_hi = -0.86, -0.05
    g_line = np.linspace(g_lo, g_hi, 50)
    axD.fill_between(g_line, g_line - 0.15, g_line + 0.15, color="#E2E8F0", alpha=0.65, label="$\\pm 0.15$ kcal/mol band")
    axD.plot(g_line, g_line, color="#0F172A", ls="--", lw=1.2, label="Exact convergence ($y=x$)")

    pair_cols = [C_WT, C_CLASS_A, C_CLASS_B_LT, C_CLASS_B]
    offsets = [(0.04, -0.09), (-0.07, -0.14), (0.04, -0.07), (-0.17, 0.05)]
    for i, r in s2.iterrows():
        axD.scatter(r["dG_slab_kcal"], r["dG_disp_kcal"], s=95, color=pair_cols[i], edgecolors="#0F172A", lw=0.8, zorder=5)
        axD.annotate(f"{r['system']}\n($|\\Delta\\Delta G|={r['ddG_hysteresis_kcal']:.2f}$)",
                     (r["dG_slab_kcal"], r["dG_disp_kcal"]),
                     xytext=(r["dG_slab_kcal"] + offsets[i][0], r["dG_disp_kcal"] + offsets[i][1]),
                     fontsize=7.6, fontweight="bold", color=pair_cols[i],
                     arrowprops=dict(arrowstyle="-", color="#94A3B8", lw=0.6))

    axD.set_xlabel("Slab-Initialized $\\Delta G_{\\mathrm{tr}}$ (kcal/mol)")
    axD.set_ylabel("Dispersed-Initialized $\\Delta G_{\\mathrm{tr}}$ (kcal/mol)")
    axD.set_xlim(g_lo, g_hi)
    axD.set_ylim(g_lo, g_hi)
    axD.grid(alpha=0.25, ls="--")
    axD.legend(loc="lower right", fontsize=7.6)
    axD.set_title("Bidirectional Convergence Audit (Slab vs. Dispersed)")

    # Inset for Donnan Vm convergence
    ax_ins = axD.inset_axes([0.11, 0.62, 0.36, 0.33])
    ax_ins.plot([-5.5, 5.0], [-5.5, 5.0], color="#475569", ls="--", lw=0.9)
    ax_ins.scatter(s2["Vm_slab_mV"], s2["Vm_disp_mV"], c=pair_cols, s=42, edgecolors="#0F172A", lw=0.6, zorder=4)
    ax_ins.set_title("Donnan $V_m$ ($|\\Delta| \\leq 0.50$ mV)", fontsize=7.2, fontweight="bold", pad=2)
    ax_ins.set_xlabel("Slab (mV)", fontsize=6.8)
    ax_ins.set_ylabel("Disp (mV)", fontsize=6.8)
    ax_ins.tick_params(labelsize=6.5)
    ax_ins.grid(alpha=0.25, ls=":")

    fig.suptitle("Sim_P19 Thermodynamic Verification: Donnan Electrostatic Law, Binary Switching Mechanism & Convergence",
                 fontsize=12.2, fontweight="bold", y=0.995)
    save_fig(fig, "Fig2_ElectroThermodynamic_Laws_and_Convergence")


# =============================================================================
# FIGURE 3: SCN8A Nav1.6 + AKAP5 Headline Co-Condensation & Class B Deep Dive
# =============================================================================
def make_fig3(s1: pd.DataFrame, s1b: pd.DataFrame, cg_npz: np.lib.npyio.NpzFile) -> None:
    fig = plt.figure(figsize=(14.5, 9.8))
    gs = gridspec.GridSpec(2, 2, hspace=0.36, wspace=0.28)

    # --- Panel A: SCN8A + AKAP5 Density Profiles (WT vs 4pS PKA) ---
    axA = fig.add_subplot(gs[0, 0])
    panel_tag(axA, "A")

    z17 = cg_npz["P19A_17_SCN8A_WT_plus_AKAP5_slab__z_nm"]
    z18 = cg_npz["P19A_18_SCN8A_4pS_PKA_plus_AKAP5_slab__z_nm"]

    for jid, z, sp, lbl, col, ls, lw in [
        ("P19A_17_SCN8A_WT_plus_AKAP5_slab", z17, "SCN8A", "SCN8A WT ($K_p=3.70$, $c_{\\mathrm{dil}}=29.5$)", "#64748B", "--", 1.8),
        ("P19A_18_SCN8A_4pS_PKA_plus_AKAP5_slab", z18, "SCN8A_4pS", "SCN8A 4pS PKA ($K_p=10.23$, $c_{\\mathrm{dil}}=8.3$)", "#0F766E", "-", 2.3),
        ("P19A_17_SCN8A_WT_plus_AKAP5_slab", z17, "AKAP5", "AKAP5 w/ WT ($K_p=2.83$, $c_{\\mathrm{dil}}=12.6$)", "#93C5FD", "--", 1.8),
        ("P19A_18_SCN8A_4pS_PKA_plus_AKAP5_slab", z18, "AKAP5", "AKAP5 w/ 4pS ($K_p=4.49$, $c_{\\mathrm{dil}}=6.2$)", "#2563EB", "-", 2.3),
    ]:
        m = cg_npz[f"{jid}__sp__{sp}__mean"]
        se = cg_npz[f"{jid}__sp__{sp}__sem"]
        axA.plot(z, m, color=col, ls=ls, lw=lw, label=lbl)
        axA.fill_between(z, np.maximum(0, m - se), m + se, color=col, alpha=0.14)

    axA.axvspan(-7.5, 7.5, color="#F0FDFA", alpha=0.7, zorder=0)
    axA.set_xlabel("Box Coordinate $z$ Relative to Scaffold Center (nm)")
    axA.set_ylabel("Mass Concentration (mg/mL)")
    axA.set_xlim(-46, 46)
    axA.set_ylim(0, 140)
    axA.grid(alpha=0.25, ls="--")
    axA.legend(loc="upper right", fontsize=7.3)
    axA.set_title("SCN8A Nav1.6 + AKAP5 Co-Condensation Surge Under 4pS PKA")

    # --- Panel B: Co-localization r_coloc (non-overlapping 95% CI) & Donnan Vm(z) ---
    axB = fig.add_subplot(gs[0, 1])
    panel_tag(axB, "B")

    # Split Panel B into top (Donnan profile) and bottom (r_coloc comparison) via subgridspec
    axB.remove()
    gsB = gridspec.GridSpecFromSubplotSpec(2, 1, subplot_spec=gs[0, 1], height_ratios=[1.15, 0.85], hspace=0.68)
    axB1 = fig.add_subplot(gsB[0])
    axB2 = fig.add_subplot(gsB[1])
    panel_tag(axB1, "B", x=-0.12, y=1.18)

    axB1.plot(z17, cg_npz["P19A_17_SCN8A_WT_plus_AKAP5_slab__donnan"], color="#64748B", ls="--", lw=1.9,
              label="SCN8A WT + AKAP5 (core $V_m=+3.98$ mV)")
    axB1.plot(z18, cg_npz["P19A_18_SCN8A_4pS_PKA_plus_AKAP5_slab__donnan"], color=C_CLASS_B, ls="-", lw=2.2,
              label="SCN8A 4pS + AKAP5 (core $V_m=+1.27$ mV)")
    axB1.fill_between(z18, cg_npz["P19A_18_SCN8A_4pS_PKA_plus_AKAP5_slab__donnan"],
                      cg_npz["P19A_17_SCN8A_WT_plus_AKAP5_slab__donnan"], color="#99F6E4", alpha=0.35)
    axB1.axhline(0, color="#94A3B8", lw=0.8, ls=":")
    axB1.set_xlim(-46, 46)
    axB1.set_ylim(-0.3, 4.9)
    axB1.set_ylabel("Donnan $V_m(z)$ (mV)")
    axB1.set_xlabel("Box Coordinate $z$ (nm)")
    axB1.legend(loc="upper right", fontsize=7.4)
    axB1.grid(alpha=0.25, ls="--")
    axB1.set_title("Cationic Repulsion Neutralization ($\\Delta V_m = -2.71$ mV)")

    # Bottom subpanel: r_coloc bar with non-overlapping 95% CIs
    r17 = s1[s1["job_id"] == "P19A_17_SCN8A_WT_plus_AKAP5_slab"].iloc[0]
    r18 = s1[s1["job_id"] == "P19A_18_SCN8A_4pS_PKA_plus_AKAP5_slab"].iloc[0]
    vals = [r17["r_coloc"], r18["r_coloc"]]
    elo = [vals[0] - r17["r_coloc_CI95_lo"], vals[1] - r18["r_coloc_CI95_lo"]]
    ehi = [r17["r_coloc_CI95_hi"] - vals[0], r18["r_coloc_CI95_hi"] - vals[1]]
    axB2.barh([0, 1], vals, xerr=[elo, ehi], color=["#94A3B8", C_CLASS_B], height=0.55,
              edgecolor="#0F172A", lw=0.7, error_kw=dict(ecolor="#0F172A", lw=1.2, capsize=3.5))
    axB2.set_yticks([0, 1])
    axB2.set_yticklabels(["SCN8A WT + AKAP5", "SCN8A 4pS + AKAP5"], fontsize=8.3, fontweight="bold")
    axB2.set_xlabel("Spatial Co-Localization Pearson $r_{\\mathrm{coloc}}$ (95% Boot CI)")
    axB2.set_xlim(0, 1.18)
    axB2.grid(axis="x", alpha=0.25, ls="--")
    axB2.text(r17["r_coloc_CI95_hi"] + 0.02, 0, "+0.419 [0.258, 0.514]", va="center", fontsize=7.8, fontweight="bold", color="#475569")
    axB2.text(r18["r_coloc_CI95_hi"] + 0.02, 1, "+0.703 [0.541, 0.793] (+68%!)", va="center", fontsize=7.8, fontweight="bold", color=C_CLASS_B)
    axB2.set_title("Non-Overlapping 95% CIs Confirm Co-Localization Surge", fontsize=9.2)

    # --- Panel C: P19A_18 Time-Resolved Block-Excursion & Estimator Audit ---
    axC = fig.add_subplot(gs[1, 0])
    panel_tag(axC, "C")

    t_ns = (np.arange(100) + 1) * 0.3
    ak_core = cg_npz["P19A_18_SCN8A_4pS_PKA_plus_AKAP5_slab__sp__AKAP5__ts_core"]
    ak_dil = cg_npz["P19A_18_SCN8A_4pS_PKA_plus_AKAP5_slab__sp__AKAP5__ts_dil"]
    sc_core = cg_npz["P19A_18_SCN8A_4pS_PKA_plus_AKAP5_slab__sp__SCN8A_4pS__ts_core"]
    sc_dil = cg_npz["P19A_18_SCN8A_4pS_PKA_plus_AKAP5_slab__sp__SCN8A_4pS__ts_dil"]

    axC.plot(t_ns, sc_core, color=C_CLASS_B, lw=1.7, label="SCN8A_4pS core")
    axC.plot(t_ns, sc_dil, color=C_CLASS_B, lw=1.2, ls="--", alpha=0.8, label="SCN8A_4pS dilute")
    axC.plot(t_ns, ak_core, color="#2563EB", lw=1.9, label="AKAP5 core")
    axC.plot(t_ns, ak_dil, color="#DC2626", lw=1.9, label="AKAP5 dilute (N=16 chains)")
    axC.axvline(15.0, color="#0F172A", ls=":", lw=1.2)
    # Mark the 5 equilibrated blocks
    for bi in range(5):
        b0 = 15.0 + bi * 3.0
        axC.axvspan(b0, b0 + 3.0, color="#FEF2F2" if bi == 4 else ("#F0FDF4" if bi % 2 == 0 else "white"), alpha=0.55, zorder=0)
        axC.text(b0 + 1.5, 102, f"B{bi+1}", ha="center", va="bottom", fontsize=7.6, fontweight="bold",
                 color="#B91C1C" if bi == 4 else "#475569")

    axC.annotate("Block 5 transient\n1-2 AKAP5 release\n(drives 5-blk SEM=6.55)", xy=(28.5, 18.0), xytext=(15.5, 50.0),
                 fontsize=7.5, fontweight="bold", color="#B91C1C",
                 bbox=dict(boxstyle="round,pad=0.25", fc="#FFF1F2", ec="#DC2626", lw=0.7),
                 arrowprops=dict(arrowstyle="->", color="#DC2626", lw=1.1))
    est_txt = ("P19A_18 AKAP5 Robust Audit (15-30 ns): Ratio $K_p = 4.49$ (Boot SE $= 2.25$, 95% CI $[2.50, 10.97]$)\n"
               "Block Median $K_p = 13.92$ | 20%-Trimmed $K_p = 10.62$ | Exact $c_{\\mathrm{dil}} = 6.19$ mg/mL (WT: $12.65$, $-51\\%$)")
    axC.text(0.02, 0.97, est_txt, transform=axC.transAxes, va="top", ha="left", fontsize=7.1,
             bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#94A3B8", lw=0.7))
    axC.set_xlabel("Simulation Time (ns) — Equilibrated Window = 15–30 ns")
    axC.set_ylabel("Concentration (mg/mL)")
    axC.set_xlim(0, 30.5)
    axC.set_ylim(0, 132)
    axC.grid(alpha=0.25, ls="--")
    axC.legend(loc="center left", bbox_to_anchor=(0.01, 0.50), fontsize=7.1)
    axC.set_title("P19A_18 Finite-Copy Exchange Audit & Robust $K_p$ Estimators")

    # --- Panel D: HCN2 & HCN4 Class B Density Profiles + R->Q Kill-Switch ---
    axD = fig.add_subplot(gs[1, 1])
    panel_tag(axD, "D")

    for jid, sp, lbl, col, ls, lw in [
        ("P19A_10_HCN2_CIDR_WT_slab", "HCN2", "HCN2 WT ($K_p=1.50$, $V_m=+3.96$ mV)", "#64748B", "--", 1.7),
        ("P19A_12_HCN2_CIDR_6pS_PKA_slab", "HCN2_6pS", "HCN2 6pS PKA ($K_p=1.58$, $V_m=+0.37$ mV)", "#0F766E", "-", 2.1),
        ("P19A_14_HCN2_CIDR_RtoQ_KillSwitch_slab", "HCN2_RQ", "HCN2 R->Q KillSw ($K_p=1.21$, $-1.28$ mV)", "#DC2626", ":", 2.1),
        ("P19A_15_HCN4_CIDR_WT_slab", "HCN4", "HCN4 WT ($K_p=1.63$, $+1.33$ mV)", "#93C5FD", "--", 1.7),
        ("P19A_16_HCN4_CIDR_2pS_PKA_slab", "HCN4_2pS", "HCN4 2pS PKA ($K_p=1.76$, $+0.46$ mV)", "#2563EB", "-", 2.1),
    ]:
        z = cg_npz[f"{jid}__z_nm"]
        m = cg_npz[f"{jid}__sp__{sp}__mean"]
        axD.plot(z, m, color=col, ls=ls, lw=lw, label=lbl)

    axD.axvspan(-7.5, 7.5, color="#F8FAFC", alpha=0.7, zorder=0)
    axD.annotate("Arg->Gln ablates\n21 R stickers:\n$K_p \\to 1.21$ (flat)", xy=(0, 51), xytext=(15, 22),
                 fontsize=7.6, fontweight="bold", color="#B91C1C",
                 bbox=dict(boxstyle="round,pad=0.25", fc="#FFF1F2", ec="#DC2626", lw=0.7),
                 arrowprops=dict(arrowstyle="->", color="#DC2626", lw=1.0))
    axD.set_xlabel("Box Coordinate $z$ Relative to Slab Center (nm)")
    axD.set_ylabel("Protein Density (mg/mL)")
    axD.set_xlim(-46, 46)
    axD.set_ylim(10, 92)
    axD.grid(alpha=0.25, ls="--")
    axD.legend(loc="upper right", fontsize=7.3)
    axD.set_title("HCN2 & HCN4 Class B Profiles + Arginine Sticker Kill-Switch")

    fig.suptitle("Sim_P19 Headline Result: PKA Neutralization Drives SCN8A–AKAP5 Co-Condensation & HCN Sticker Control",
                 fontsize=12.2, fontweight="bold", y=0.995)
    save_fig(fig, "Fig3_SCN8A_AKAP5_CoCondensation_Headline")


# =============================================================================
# FIGURE 4: Suite P19B Part 1 — 2PZE CFTR NBD1 (WT vs G551D Explicit-Water MD)
# =============================================================================
def make_fig4(s4a: pd.DataFrame, s4b: pd.DataFrame, r2: pd.DataFrame, md_npz: np.lib.npyio.NpzFile) -> None:
    fig = plt.figure(figsize=(14.5, 10.0))
    gs = gridspec.GridSpec(2, 2, hspace=0.38, wspace=0.28)

    wt_jids = ["P19B_01_2PZE_CFTR_NBD1_WT_rep1", "P19B_02_2PZE_CFTR_NBD1_WT_rep2", "P19B_03_2PZE_CFTR_NBD1_WT_rep3"]
    mt_jids = ["P19B_04_2PZE_CFTR_NBD1_G551D_rep1", "P19B_05_2PZE_CFTR_NBD1_G551D_rep2", "P19B_06_2PZE_CFTR_NBD1_G551D_rep3"]
    t_ns = md_npz[f"{wt_jids[0]}__t_ns"]

    # --- Panel A: Time-resolved RMSD (All-CA + Core inset/traces) ---
    axA = fig.add_subplot(gs[0, 0])
    panel_tag(axA, "A")

    wt_rmsds = np.vstack([md_npz[f"{j}__rmsd_A"] for j in wt_jids])
    mt_rmsds = np.vstack([md_npz[f"{j}__rmsd_A"] for j in mt_jids])
    for i in range(3):
        axA.plot(t_ns, wt_rmsds[i], color=C_WT, alpha=0.35, lw=1.0)
        axA.plot(t_ns, mt_rmsds[i], color=C_MUT, alpha=0.35, lw=1.0)
    axA.plot(t_ns, wt_rmsds.mean(axis=0), color=C_WT, lw=2.3, label="WT Mean ($n=3$, eq $= 2.11 \\pm 0.27$ Å)")
    axA.plot(t_ns, mt_rmsds.mean(axis=0), color=C_MUT, lw=2.3, label="G551D Mean ($n=3$, eq $= 1.74 \\pm 0.21$ Å)")
    axA.axvline(7.5, color="#334155", ls="--", lw=1.1)
    axA.axvspan(7.5, 15.0, color="#F8FAFC", alpha=0.7, zorder=0)
    axA.text(11.25, 2.85, "Equilibrated Window\n(7.5–15.0 ns)\nCore RMSD: $1.60 \\to 1.29$ Å\nWelch $p=0.018$, $g=-2.54$",
             ha="center", va="top", fontsize=7.8, fontweight="bold", color="#0F172A",
             bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#94A3B8", lw=0.7))
    axA.set_xlabel("Simulation Time (ns)")
    axA.set_ylabel("Unwrapped C$\\alpha$ RMSD (Å)")
    axA.set_xlim(0, 15.1)
    axA.set_ylim(0.5, 3.0)
    axA.grid(alpha=0.25, ls="--")
    axA.legend(loc="lower right", fontsize=8.0)
    axA.set_title("2PZE CFTR NBD1 Backbone RMSD (15 ns Explicit Water)")

    # --- Panel B: Per-residue RMSF + Delta-RMSF Substrip ---
    axB_outer = gs[0, 1]
    gsB = gridspec.GridSpecFromSubplotSpec(2, 1, subplot_spec=axB_outer, height_ratios=[2.2, 1.0], hspace=0.08)
    axB1 = fig.add_subplot(gsB[0])
    axB2 = fig.add_subplot(gsB[1], sharex=axB1)
    panel_tag(axB1, "B", x=-0.12, y=1.12)

    res = r2["resnum"].values
    # Break plot lines cleanly across missing crystal-structure loop (RI gap: 405-435)
    def _break_gaps(xv, yv):
        xo, yo = [float(xv[0])], [float(yv[0])]
        for k in range(1, len(xv)):
            if xv[k] - xv[k - 1] > 1:
                xo.append(np.nan); yo.append(np.nan)
            xo.append(float(xv[k])); yo.append(float(yv[k]))
        return np.array(xo), np.array(yo)

    rx, wt_y = _break_gaps(res, r2["WT_mean_A"].values)
    _, wt_lo = _break_gaps(res, (r2["WT_mean_A"] - r2["WT_SEM_A"]).values)
    _, wt_hi = _break_gaps(res, (r2["WT_mean_A"] + r2["WT_SEM_A"]).values)
    _, mt_y = _break_gaps(res, r2["G551D_mean_A"].values)
    _, mt_lo = _break_gaps(res, (r2["G551D_mean_A"] - r2["G551D_SEM_A"]).values)
    _, mt_hi = _break_gaps(res, (r2["G551D_mean_A"] + r2["G551D_SEM_A"]).values)

    axB1.plot(rx, wt_y, color=C_WT, lw=1.7, label="WT ($n=3$, mean $\\pm$ SEM)")
    axB1.fill_between(rx, wt_lo, wt_hi, color=C_WT, alpha=0.18)
    axB1.plot(rx, mt_y, color=C_MUT, lw=1.7, label="G551D ($n=3$, mean $\\pm$ SEM)")
    axB1.fill_between(rx, mt_lo, mt_hi, color=C_MUT, alpha=0.18)
    axB1.axvspan(405, 435, color="#F1F5F9", alpha=0.7, zorder=0)
    axB1.text(420, 2.3, "RI loop\n(missing\nin 2PZE)", ha="center", va="center", fontsize=6.8, color="#64748B", style="italic")

    for ax_i in (axB1, axB2):
        ax_i.axvspan(500, 516, color="#DBEAFE", alpha=0.55, zorder=0)
        ax_i.axvspan(545, 560, color="#FEE2E2", alpha=0.65, zorder=0)
        ax_i.axvspan(638, 644, color="#FEF3C7", alpha=0.6, zorder=0)

    axB1.text(508, 4.4, "F508\nloop", ha="center", va="top", fontsize=7.4, fontweight="bold", color="#1D4ED8")
    axB1.text(552.5, 4.4, "LSGGQ\n(16/16\nlocked!)", ha="center", va="top", fontsize=7.4, fontweight="bold", color="#B91C1C")
    axB1.text(635, 4.4, "R-ext", ha="right", va="top", fontsize=7.4, fontweight="bold", color="#B45309")
    axB1.set_ylabel("C$\\alpha$ RMSF (Å)")
    axB1.set_ylim(0, 4.7)
    axB1.tick_params(labelbottom=False)
    axB1.grid(alpha=0.25, ls="--")
    axB1.legend(loc="upper left", fontsize=7.5)
    axB1.set_title("Per-Residue Flexibility Profile & Allosteric Locking")

    d_rmsf = r2["delta_Mut_minus_WT_A"].values
    axB2.axhline(0, color="#0F172A", lw=0.8)
    axB2.bar(res, d_rmsf, width=1.1, color=[C_MUT if v < 0 else "#2563EB" for v in d_rmsf], alpha=0.85)
    axB2.set_ylabel("$\\Delta$RMSF\n(G551D-WT)")
    axB2.set_xlabel("CFTR NBD1 Residue Number (PDB: 2PZE)")
    axB2.set_xlim(384, 647)
    axB2.set_ylim(-2.4, 0.9)
    axB2.grid(alpha=0.25, ls="--")

    # --- Panel C: Uniform n=3 Replicate Dot-Bar Comparisons ---
    axC = fig.add_subplot(gs[1, 0])
    panel_tag(axC, "C")

    sub2 = s4a[s4a["pdb_id"] == "2PZE"]
    wt2 = sub2[sub2["genotype"] == "WT"]
    mt2 = sub2[sub2["genotype"] == "G551D"]

    metrics_c = [
        ("rmsd_core_eq_A", "Core RMSD\n(excl. $\\pm$8)", "p=0.018*\ng=-2.54"),
        ("rmsf_all_mean_A", "Domain Mean\nRMSF", "p=0.0085**\ng=-3.16"),
        ("rmsf_region1_A", "F508 Loop\n(500-516)", "p=0.16\ng=-1.13"),
        ("rmsf_region2_A", "LSGGQ Motif\n(545-560)", "10x SD drop\ng=-1.39"),
        ("mut_site_rmsf_A", "Site 551\nC$\\alpha$ RMSF", "0% overlap\ng=-1.68"),
    ]
    x_c = np.arange(len(metrics_c))
    w = 0.34
    for idx, (col, lbl, note) in enumerate(metrics_c):
        w_vals = wt2[col].values
        m_vals = mt2[col].values
        axC.bar(idx - w / 2, w_vals.mean(), width=w, yerr=w_vals.std(ddof=1), color=C_WT, alpha=0.35,
                edgecolor=C_WT, lw=1.2, capsize=3, error_kw=dict(ecolor=C_WT, lw=1.0))
        axC.bar(idx + w / 2, m_vals.mean(), width=w, yerr=m_vals.std(ddof=1), color=C_MUT, alpha=0.35,
                edgecolor=C_MUT, lw=1.2, capsize=3, error_kw=dict(ecolor=C_MUT, lw=1.0))
        axC.scatter(np.full(3, idx - w / 2) + np.array([-0.05, 0, 0.05]), w_vals, color=C_WT, s=42, edgecolors="white", lw=0.6, zorder=5)
        axC.scatter(np.full(3, idx + w / 2) + np.array([-0.05, 0, 0.05]), m_vals, color=C_MUT, s=42, edgecolors="white", lw=0.6, zorder=5)
        top_y = max(w_vals.max(), m_vals.max()) + 0.14
        axC.text(idx, top_y, note, ha="center", va="bottom", fontsize=7.3, fontweight="bold",
                 color="#B91C1C" if "p=0.0" in note or "g=-1.39" in note or "g=-1.68" in note else "#475569")

    axC.set_xticks(x_c)
    axC.set_xticklabels([m[1] for m in metrics_c], fontsize=8.1)
    axC.set_ylabel("Distance / Fluctuation (Å, mean $\\pm$ SD, $n=3$)")
    axC.set_ylim(0, 2.25)
    axC.grid(axis="y", alpha=0.25, ls="--")
    p_wt = mpatches.Patch(facecolor=C_WT, alpha=0.45, edgecolor=C_WT, label="WT (n=3)")
    p_mt = mpatches.Patch(facecolor=C_MUT, alpha=0.45, edgecolor=C_MUT, label="G551D (n=3)")
    axC.legend(handles=[p_wt, p_mt], loc="upper right", fontsize=8.0)
    axC.set_title("Uniform $n=3$ Replicate Audit: G551D Rigidifies LSGGQ & Core")

    # --- Panel D: ATP-Pocket Latch2 Contraction vs Invariant Latch1 ---
    axD = fig.add_subplot(gs[1, 1])
    panel_tag(axD, "D")

    # Pooled equilibrated distributions (7.5-15 ns) of Latch 2 (464-551) + replicate means + Latch 1 inset
    wt_l2_all = np.concatenate([md_npz[f"{j}__latch2_A"][75:] for j in wt_jids])
    mt_l2_all = np.concatenate([md_npz[f"{j}__latch2_A"][75:] for j in mt_jids])
    xg_d = np.linspace(21.2, 26.2, 200)
    kde_wt = stats.gaussian_kde(wt_l2_all)(xg_d)
    kde_mt = stats.gaussian_kde(mt_l2_all)(xg_d)

    axD.fill_between(xg_d, kde_wt, color=C_WT, alpha=0.22, label="WT Latch 2 (K464–G551): $23.63 \\pm 0.72$ Å")
    axD.plot(xg_d, kde_wt, color=C_WT, lw=2.0)
    axD.fill_between(xg_d, kde_mt, color=C_MUT, alpha=0.26, label="G551D Latch 2 (K464–D551): $22.71 \\pm 0.18$ Å")
    axD.plot(xg_d, kde_mt, color=C_MUT, lw=2.0)

    # Replicate mean markers along bottom
    for rv in wt2["latch2_eq_A"].values:
        axD.scatter(rv, 0.04, color=C_WT, marker="^", s=70, edgecolors="#0F172A", lw=0.6, zorder=6)
    for rv in mt2["latch2_eq_A"].values:
        axD.scatter(rv, 0.04, color=C_MUT, marker="^", s=70, edgecolors="#0F172A", lw=0.6, zorder=6)

    axD.annotate("ATP-pocket contraction\n$\\Delta = -0.92$ Å ($g = -1.40$)\n4x SD collapse; 0% overlap",
                 xy=(22.71, 0.72), xytext=(24.15, 0.78), fontsize=7.8, fontweight="bold", color=C_MUT,
                 bbox=dict(boxstyle="round,pad=0.28", fc="#FFF1F2", ec=C_MUT, lw=0.7),
                 arrowprops=dict(arrowstyle="->", color=C_MUT, lw=1.2))
    axD.set_xlabel("Latch 2 Distance: Walker A K464 – LSGGQ 551 C$\\alpha$ (Å)")
    axD.set_ylabel("Equilibrated Density (7.5–15 ns)")
    axD.set_xlim(21.4, 26.2)
    axD.set_ylim(0, 1.15)
    axD.grid(alpha=0.25, ls="--")
    axD.legend(loc="upper left", fontsize=7.6)
    axD.set_title("ATP-Pocket Contraction (Latch 2) vs. Invariant F508 Scaffold")

    # Inset showing Latch 1 (508-551) invariance + Walker A/B contraction summary
    ax_i = axD.inset_axes([0.60, 0.14, 0.37, 0.34])
    d_lbls = ["F508-551\n(Latch1)", "K464-551\n(Latch2)", "G461-551\n(WalkA)", "D572-551\n(WalkB)"]
    d_vals = [
        mt2["latch1_eq_A"].mean() - wt2["latch1_eq_A"].mean(),
        mt2["latch2_eq_A"].mean() - wt2["latch2_eq_A"].mean(),
        mt2["dist_461_551_WalkerA_LSGGQ"].mean() - wt2["dist_461_551_WalkerA_LSGGQ"].mean(),
        mt2["dist_572_551_WalkerB_LSGGQ"].mean() - wt2["dist_572_551_WalkerB_LSGGQ"].mean(),
    ]
    ax_i.bar(np.arange(4), d_vals, color=["#94A3B8", C_MUT, "#EA580C", "#EA580C"], width=0.6, edgecolor="#0F172A", lw=0.5)
    ax_i.axhline(0, color="#0F172A", lw=0.8)
    ax_i.set_xticks(np.arange(4))
    ax_i.set_xticklabels(d_lbls, fontsize=6.2)
    ax_i.set_ylabel("$\\Delta$Dist (Å)", fontsize=6.8)
    ax_i.set_title("Pocket Contraction vs F508", fontsize=6.9, fontweight="bold", pad=2)
    ax_i.tick_params(labelsize=6.5)
    ax_i.set_ylim(-1.85, 0.35)
    ax_i.grid(axis="y", alpha=0.25, ls=":")

    fig.suptitle("Sim_P19 Suite P19B (2PZE): CFTR NBD1 G551D Locks the LSGGQ ATP-Signature Motif & Contracts the ATP Pocket",
                 fontsize=12.0, fontweight="bold", y=0.995)
    save_fig(fig, "Fig4_CFTR_NBD1_G551D_Explicit_MD")


# =============================================================================
# FIGURE 5: Suite P19B Part 2 — 3OTF HCN4 CNBD (WT vs S672R) + Combined Forest
# =============================================================================
def make_fig5(s4a: pd.DataFrame, s4b: pd.DataFrame, r3: pd.DataFrame, md_npz: np.lib.npyio.NpzFile) -> None:
    fig = plt.figure(figsize=(15.4, 10.2))
    gs = gridspec.GridSpec(2, 2, hspace=0.38, wspace=0.44)

    wt_jids = ["P19B_07_3OTF_HCN4_CNBD_WT_rep1", "P19B_08_3OTF_HCN4_CNBD_WT_rep2", "P19B_09_3OTF_HCN4_CNBD_WT_rep3"]
    mt_jids = ["P19B_10_3OTF_HCN4_CNBD_S672R_rep1", "P19B_11_3OTF_HCN4_CNBD_S672R_rep2", "P19B_12_3OTF_HCN4_CNBD_S672R_rep3"]
    t_ns = md_npz[f"{wt_jids[0]}__t_ns"]

    # --- Panel A: Time-resolved RMSD showing 16.7x Variance Collapse ---
    axA = fig.add_subplot(gs[0, 0])
    panel_tag(axA, "A")

    wt_rmsds = np.vstack([md_npz[f"{j}__rmsd_A"] for j in wt_jids])
    mt_rmsds = np.vstack([md_npz[f"{j}__rmsd_A"] for j in mt_jids])
    for i in range(3):
        axA.plot(t_ns, wt_rmsds[i], color=C_WT, alpha=0.45, lw=1.1, ls="-" if i != 1 else "--")
        axA.plot(t_ns, mt_rmsds[i], color=C_CLASS_B, alpha=0.45, lw=1.1)
    axA.plot(t_ns, wt_rmsds.mean(axis=0), color=C_WT, lw=2.3, label="WT Mean ($3.96 \\pm 1.65$ Å; core $3.62$ Å)")
    axA.plot(t_ns, mt_rmsds.mean(axis=0), color=C_CLASS_B, lw=2.3, label="S672R Mean ($2.63 \\pm 0.10$ Å; core $2.34$ Å)")
    axA.axvline(7.5, color="#334155", ls="--", lw=1.1)
    axA.axvspan(7.5, 15.0, color="#F8FAFC", alpha=0.7, zorder=0)
    axA.annotate("WT rep2 C-linker\nbreathing (5.81 Å)", xy=(12.2, 5.95), xytext=(8.5, 6.75),
                 fontsize=7.6, color=C_WT, fontweight="bold",
                 arrowprops=dict(arrowstyle="->", color=C_WT, lw=1.0))
    axA.text(11.3, 1.15, "S672R Rigidification:\n$-1.33$ Å RMSD ($-33.6\\%$)\n16.7x SD collapse\n0% core-RMSD overlap",
             ha="center", va="bottom", fontsize=7.5, fontweight="bold", color=C_CLASS_B,
             bbox=dict(boxstyle="round,pad=0.26", fc="#F0FDFA", ec=C_CLASS_B, lw=0.7))
    axA.set_xlabel("Simulation Time (ns)")
    axA.set_ylabel("Unwrapped C$\\alpha$ RMSD (Å)")
    axA.set_xlim(0, 15.1)
    axA.set_ylim(0.8, 7.8)
    axA.grid(alpha=0.25, ls="--")
    axA.legend(loc="upper left", fontsize=7.2)
    axA.set_title("3OTF HCN4 CNBD Backbone Stabilization Under S672R")

    # --- Panel B: Per-residue RMSF profile (521-717) ---
    gsB = gridspec.GridSpecFromSubplotSpec(2, 1, subplot_spec=gs[0, 1], height_ratios=[2.2, 1.0], hspace=0.08)
    axB1 = fig.add_subplot(gsB[0])
    axB2 = fig.add_subplot(gsB[1], sharex=axB1)
    panel_tag(axB1, "B", x=-0.12, y=1.12)

    res = r3["resnum"].values
    axB1.plot(res, r3["WT_mean_A"], color=C_WT, lw=1.7, label="WT ($n=3$, mean $\\pm$ SEM)")
    axB1.fill_between(res, r3["WT_mean_A"] - r3["WT_SEM_A"], r3["WT_mean_A"] + r3["WT_SEM_A"], color=C_WT, alpha=0.18)
    axB1.plot(res, r3["S672R_mean_A"], color=C_CLASS_B, lw=1.7, label="S672R ($n=3$, mean $\\pm$ SEM)")
    axB1.fill_between(res, r3["S672R_mean_A"] - r3["S672R_SEM_A"], r3["S672R_mean_A"] + r3["S672R_SEM_A"], color=C_CLASS_B, alpha=0.18)

    for ax_i in (axB1, axB2):
        ax_i.axvspan(521, 540, color="#F1F5F9", alpha=0.8, zorder=0)
        ax_i.axvspan(655, 680, color="#DBEAFE", alpha=0.55, zorder=0)
        ax_i.axvspan(695, 717, color="#CCFBF1", alpha=0.55, zorder=0)

    axB1.text(531, 4.1, "C-linker\nN-term", ha="center", va="top", fontsize=7.3, fontweight="bold", color="#475569")
    axB1.text(667.5, 4.1, "PBC\n(655-680)", ha="center", va="top", fontsize=7.4, fontweight="bold", color="#1D4ED8")
    axB1.text(706, 4.1, "C-helix\n(695-717)", ha="center", va="top", fontsize=7.4, fontweight="bold", color=C_CLASS_B)
    axB1.set_ylabel("C$\\alpha$ RMSF (Å)")
    axB1.set_ylim(0, 4.4)
    axB1.tick_params(labelbottom=False)
    axB1.grid(alpha=0.25, ls="--")
    axB1.legend(loc="upper center", fontsize=7.5)
    axB1.set_title("HCN4 CNBD Flexibility: C-Helix Hinge Lock vs. Tip Fraying")

    d_rmsf = r3["delta_Mut_minus_WT_A"].values
    axB2.axhline(0, color="#0F172A", lw=0.8)
    axB2.bar(res, d_rmsf, width=1.1, color=[C_CLASS_B if v < 0 else "#D97706" for v in d_rmsf], alpha=0.85)
    axB2.set_ylabel("$\\Delta$RMSF\n(S672R-WT)")
    axB2.set_xlabel("HCN4 CNBD Residue Number (PDB: 3OTF)")
    axB2.set_xlim(519, 719)
    axB2.set_ylim(-0.85, 0.95)
    axB2.grid(alpha=0.25, ls="--")

    # --- Panel C: Latch 1 (R669-S/R672) Electrostatic Widening ---
    axC = fig.add_subplot(gs[1, 0])
    panel_tag(axC, "C")

    sub3 = s4a[s4a["pdb_id"] == "3OTF"]
    wt3 = sub3[sub3["genotype"] == "WT"]
    mt3 = sub3[sub3["genotype"] == "S672R"]

    wt_l1_all = np.concatenate([md_npz[f"{j}__latch1_A"][75:] for j in wt_jids])
    mt_l1_all = np.concatenate([md_npz[f"{j}__latch1_A"][75:] for j in mt_jids])
    xg_c = np.linspace(6.7, 8.6, 200)
    kde_wt = stats.gaussian_kde(wt_l1_all)(xg_c)
    kde_mt = stats.gaussian_kde(mt_l1_all)(xg_c)

    axC.fill_between(xg_c, kde_wt, color=C_WT, alpha=0.22, label="WT R669–S672: $7.46 \\pm 0.06$ Å")
    axC.plot(xg_c, kde_wt, color=C_WT, lw=2.0)
    axC.fill_between(xg_c, kde_mt, color=C_CLASS_B, alpha=0.25, label="S672R R669–R672: $7.64 \\pm 0.21$ Å")
    axC.plot(xg_c, kde_mt, color=C_CLASS_B, lw=2.0)

    for rv in wt3["latch1_eq_A"].values:
        axC.scatter(rv, 0.08, color=C_WT, marker="^", s=70, edgecolors="#0F172A", lw=0.6, zorder=6)
    for rv in mt3["latch1_eq_A"].values:
        axC.scatter(rv, 0.08, color=C_CLASS_B, marker="^", s=70, edgecolors="#0F172A", lw=0.6, zorder=6)

    axC.annotate("Like-charge R669–R672\nelectrostatic widening\n$\\Delta = +0.18$ Å ($g = +0.95$)",
                 xy=(7.72, 1.35), xytext=(7.88, 1.95), fontsize=7.8, fontweight="bold", color=C_CLASS_B,
                 bbox=dict(boxstyle="round,pad=0.28", fc="#F0FDFA", ec=C_CLASS_B, lw=0.7),
                 arrowprops=dict(arrowstyle="->", color=C_CLASS_B, lw=1.1))
    axC.set_xlabel("Latch 1 Distance: R669 – S/R672 C$\\alpha$ in PBC (Å)")
    axC.set_ylabel("Equilibrated Density (7.5–15 ns)")
    axC.set_xlim(6.8, 8.55)
    axC.set_ylim(0, 2.75)
    axC.grid(alpha=0.25, ls="--")
    axC.legend(loc="upper left", fontsize=7.8)
    axC.set_title("PBC Latch 1 Electrostatic Widening (Sinus Bradycardia Defect)")

    # --- Panel D: Combined Suite P19B Hedges' g Effect-Size Forest Plot ---
    axD = fig.add_subplot(gs[1, 1])
    panel_tag(axD, "D")

    forest_items = [
        ("2PZE", "rmsf_all_mean_A", "2PZE: Domain RMSF (p=0.0085**)"),
        ("2PZE", "rmsd_core_eq_A", "2PZE: Core RMSD (p=0.018*)"),
        ("2PZE", "mut_site_rmsf_A", "2PZE: Site 551 RMSF"),
        ("2PZE", "dist_572_551_WalkerB_LSGGQ", "2PZE: Walker B–551 Dist"),
        ("2PZE", "latch2_eq_A", "2PZE: Latch 2 (ATP Pocket)"),
        ("2PZE", "rmsf_region2_A", "2PZE: LSGGQ RMSF (545–560)"),
        ("2PZE", "latch1_eq_A", "2PZE: Latch 1 (F508 Scaffold)"),
        ("3OTF", "rmsd_core_eq_A", "3OTF: Core RMSD (0% overlap)"),
        ("3OTF", "rmsd_eq_A", "3OTF: All-C$\\alpha$ RMSD (16.7x SD)"),
        ("3OTF", "latch1_eq_A", "3OTF: Latch 1 R669–672 (Widen)"),
        ("3OTF", "rg_eq_A", "3OTF: Radius of Gyration $R_g$"),
    ]
    gs_vals, f_lbls, f_cols = [], [], []
    for pdb, key, lbl in forest_items:
        r = s4b[(s4b["pdb_id"] == pdb) & (s4b["metric_key"] == key)].iloc[0]
        gs_vals.append(r["Hedges_g"])
        f_lbls.append(lbl)
        f_cols.append(C_MUT if pdb == "2PZE" else C_CLASS_B)

    y_f = np.arange(len(forest_items))[::-1]
    axD.axvline(0, color="#0F172A", lw=1.0)
    axD.axvspan(-0.8, 0.8, color="#F1F5F9", alpha=0.8, zorder=0, label="$|g|<0.8$ (small/mod)")
    axD.barh(y_f, gs_vals, color=f_cols, height=0.62, edgecolor="#0F172A", lw=0.5, alpha=0.88, zorder=3)
    for yi, gv in zip(y_f, gs_vals):
        ha = "right" if gv < 0 else "left"
        dx = -0.08 if gv < 0 else 0.08
        axD.text(gv + dx, yi, f"{gv:+.2f}", va="center", ha=ha, fontsize=7.6, fontweight="bold")
    axD.set_yticks(y_f)
    axD.set_yticklabels(f_lbls, fontsize=7.7)
    axD.set_xlabel("Bias-Corrected Effect Size: Hedges' $g$ (Mutant $-$ WT, $n=3$)")
    axD.set_xlim(-3.85, 1.75)
    axD.grid(axis="x", alpha=0.25, ls="--")
    axD.set_title("Suite P19B Effect-Size Audit (12/12 PBC-Free, max C$\\alpha$-C$\\alpha \\leq 4.12$ Å)")

    fig.suptitle("Sim_P19 Suite P19B (3OTF & Cross-MD Audit): HCN4 S672R Widens R669–672 & Rigidifies the CNBD Fold",
                 fontsize=12.0, fontweight="bold", y=0.995)
    save_fig(fig, "Fig5_HCN4_CNBD_S672R_Explicit_MD")


# =============================================================================
# FIGURE 6: Suite P19C — Clinical Ion-Channel Drug Partitioning & Selectivity
# =============================================================================
def make_fig6(s5: pd.DataFrame, cg_npz: np.lib.npyio.NpzFile) -> None:
    fig = plt.figure(figsize=(14.5, 9.8))
    gs = gridspec.GridSpec(2, 2, hspace=0.38, wspace=0.28)

    # Sort drugs by Kp_core ascending
    d5 = s5.sort_values("Kp_core", ascending=True).reset_index(drop=True)

    # --- Panel A: Core, Peak-Centered & Interfacial Kp across all 6 clinical drugs ---
    axA = fig.add_subplot(gs[0, 0])
    panel_tag(axA, "A")

    x = np.arange(len(d5))
    w = 0.27
    col_map = []
    for _, r in d5.iterrows():
        if r["drug_charge_e"] > 0:
            col_map.append(C_CAT)
        elif r["Kp_core"] < 0.90:
            col_map.append(C_EXCL)
        else:
            col_map.append(C_NEUT)

    elo = d5["Kp_core"] - d5["Kp_CI95_lo"]
    ehi = d5["Kp_CI95_hi"] - d5["Kp_core"]
    axA.bar(x - w, d5["Kp_core"], width=w, color=col_map, edgecolor="#0F172A", lw=0.6, alpha=0.92, label="$K_p$ Core (95% CI)", zorder=3)
    axA.errorbar(x - w, d5["Kp_core"], yerr=[elo, ehi], fmt="none", ecolor="#0F172A", lw=1.0, capsize=2.5, zorder=4)
    axA.bar(x, d5["Kp_peak_centered"], width=w, color=col_map, edgecolor="#0F172A", lw=0.6, alpha=0.52, hatch="//", label="$K_p$ Peak-Centered", zorder=3)
    axA.bar(x + w, d5["Kp_interface"], width=w, color="#F59E0B", edgecolor="#0F172A", lw=0.6, alpha=0.78, label="$K_p$ Interface", zorder=3)
    axA.axhline(1.0, color="#0F172A", ls="--", lw=1.1, zorder=2)

    lbls_a = [f"{r['drug']}\n({'+1e' if r['drug_charge_e']>0 else '0e'})\n[{r['condensate_scaffold']}]" for _, r in d5.iterrows()]
    for i, r in d5.iterrows():
        if r["p_vs_neutral"] < 0.001:
            axA.text(i - w, r["Kp_CI95_hi"] + 0.025, "***", ha="center", va="bottom", fontsize=9.5, fontweight="bold", color=C_EXCL)
        axA.text(i - w, 0.05, f"{r['Kp_core']:.2f}", ha="center", va="bottom", fontsize=7.2, fontweight="bold", color="white")

    axA.set_xticks(x)
    axA.set_xticklabels(lbls_a, fontsize=7.6)
    axA.set_ylabel("Drug Partition Coefficient $K_p$")
    axA.set_ylim(0, 1.38)
    axA.grid(axis="y", alpha=0.25, ls="--")
    axA.legend(loc="upper left", fontsize=7.6, ncol=3)
    axA.set_title("Zero Nonspecific Lipophilic Trapping Across 6 Clinical Drugs")

    # --- Panel B: r_coloc vs Transfer Free Energy dG_tr ---
    axB = fig.add_subplot(gs[0, 1])
    panel_tag(axB, "B")

    axB.axhline(0, color="#334155", lw=0.9, ls="--")
    axB.axvline(0, color="#334155", lw=0.9, ls="--")
    axB.axvspan(0, 0.28, ymin=0, ymax=0.58, color="#FEE2E2", alpha=0.35, zorder=0)
    axB.axvspan(-0.14, 0, ymin=0.45, ymax=1.0, color="#CCFBF1", alpha=0.30, zorder=0)

    ann_off = {
        "Cenobamate": (-0.095, -0.13),
        "Retigabine": (0.025, -0.10),
        "Suzetrigine": (0.032, -0.10),
        "Ivacaftor": (0.028, 0.14),
        "Ivabradine": (-0.098, -0.18),
        "Lidocaine": (-0.088, 0.12),
    }
    for i, r in d5.iterrows():
        c = col_map[i]
        mk = "D" if r["drug_charge_e"] > 0 else "o"
        xerr_lo = r["dG_kcal_mol"] - r["dG_kcal_CI95_lo"]
        xerr_hi = r["dG_kcal_CI95_hi"] - r["dG_kcal_mol"]
        yerr_lo = r["r_coloc"] - r["r_coloc_CI95_lo"]
        yerr_hi = r["r_coloc_CI95_hi"] - r["r_coloc"]
        axB.errorbar(r["dG_kcal_mol"], r["r_coloc"],
                     xerr=[[max(0, xerr_lo)], [max(0, xerr_hi)]],
                     yerr=[[max(0, yerr_lo)], [max(0, yerr_hi)]],
                     fmt=mk, color=c, markersize=8.5, markeredgecolor="#0F172A", ecolor="#475569",
                     lw=1.0, capsize=2.5, zorder=4)
        dx, dy = ann_off[r["drug"]]
        qtag = "+1e" if r["drug_charge_e"] > 0 else "0e"
        axB.annotate(f"{r['drug']} ({qtag})\n$K_p={r['Kp_core']:.2f}$",
                     (r["dG_kcal_mol"], r["r_coloc"]),
                     xytext=(r["dG_kcal_mol"] + dx, r["r_coloc"] + dy),
                     fontsize=7.6, fontweight="bold", color=c,
                     arrowprops=dict(arrowstyle="-", color="#94A3B8", lw=0.6))

    axB.text(0.252, -0.82, "Core-Excluded Regime ($\\Delta G>0$, $r<0$)", ha="right", va="bottom",
             fontsize=7.6, fontweight="bold", color=C_EXCL,
             bbox=dict(boxstyle="round,pad=0.22", fc="#FFF1F2", ec=C_EXCL, lw=0.6))
    axB.text(-0.122, 0.45, "Cationic Neutral / Weakly Positive (+1e)", ha="left", va="top",
             fontsize=7.6, fontweight="bold", color=C_CAT,
             bbox=dict(boxstyle="round,pad=0.22", fc="#F0FDFA", ec=C_CAT, lw=0.6))
    axB.set_xlabel("Transfer Free Energy $\\Delta G_{\\mathrm{tr}} = -RT \\ln K_p$ (kcal/mol, 95% CI)")
    axB.set_ylabel("Spatial Co-Localization $r_{\\mathrm{coloc}}$ (95% CI)")
    axB.set_xlim(-0.13, 0.265)
    axB.set_ylim(-0.86, 0.49)
    axB.grid(alpha=0.25, ls="--")
    axB.set_title("Selectivity Map: Core Exclusion vs. Cationic Neutrality")

    # --- Panel C: Head-to-Head in Identical Super-Dense SCN8A_4pS (258 mg/mL) ---
    axC = fig.add_subplot(gs[1, 0])
    panel_tag(axC, "C")
    axC2 = axC.twinx()
    axC2.spines["right"].set_visible(True)
    axC2.spines["right"].set_color("#0F766E")

    z_c = cg_npz["P19C_03_SCN8A_4pS_Cenobamate_0e__z_nm"]
    sc_m = cg_npz["P19C_03_SCN8A_4pS_Cenobamate_0e__sp__SCN8A_4pS__mean"]
    axC2.fill_between(z_c, 0, sc_m, color="#CCFBF1", alpha=0.55, zorder=1)
    axC2.plot(z_c, sc_m, color="#0F766E", lw=1.3, ls=":", label="SCN8A_4pS scaffold (~258 mg/mL)")

    # Normalize drug profiles to their dilute concentration (so y = local C(z)/C_dil = local Kp(z)!)
    def _circ_smooth(y):
        k = np.array([1.0, 2.0, 3.0, 2.0, 1.0]) / 9.0
        return np.convolve(np.concatenate([y[-2:], y, y[:2]]), k, mode="valid")

    for jid, drug, lbl, col in [
        ("P19C_03_SCN8A_4pS_Cenobamate_0e", "Cenobamate", "Cenobamate (0e): $K_p=0.75$, $r=-0.59$ (Excluded)", C_EXCL),
        ("P19C_06_SCN8A_4pS_Lidocaine_plus1e", "Lidocaine", "Lidocaine (+1e): $K_p=1.04$, $K_{p,\\mathrm{iface}}=1.10$ (Rescued)", C_CAT),
    ]:
        z = cg_npz[f"{jid}__z_nm"]
        m = cg_npz[f"{jid}__sp__{drug}__mean"]
        se = cg_npz[f"{jid}__sp__{drug}__sem"]
        dil_idx = np.r_[0:14, 65:80]
        c_dil = m[dil_idx].mean()
        y_raw = m / c_dil
        y_sm = _circ_smooth(y_raw)
        axC.plot(z, y_raw, color=col, lw=0.8, alpha=0.28, zorder=3)
        axC.plot(z, y_sm, color=col, lw=2.4, label=lbl, zorder=5)
        axC.fill_between(z, _circ_smooth((m - se) / c_dil), _circ_smooth((m + se) / c_dil), color=col, alpha=0.16, zorder=4)

    axC.axhline(1.0, color="#334155", ls="--", lw=1.0, zorder=2)
    axC.set_zorder(axC2.get_zorder() + 1)
    axC.patch.set_visible(False)
    axC.set_xlabel("Box Coordinate $z$ Relative to Condensate Center (nm)")
    axC.set_ylabel("Normalized Drug Enrichment $c_{\\mathrm{drug}}(z) / c_{\\mathrm{dil}}$")
    axC2.set_ylabel("SCN8A_4pS Scaffold Density (mg/mL)", color="#0F766E")
    axC.set_xlim(-46, 46)
    axC.set_ylim(0.55, 1.48)
    axC2.set_ylim(0, 320)
    axC.grid(alpha=0.25, ls="--")
    axC.legend(loc="upper right", fontsize=7.6)
    axC.set_title("Matched SCN8A_4pS Condensate: Steric Exclusion vs. +1e Rescue")

    # --- Panel D: 2x2 Mini-Grid of Remaining 4 Drugs ---
    gsD = gridspec.GridSpecFromSubplotSpec(2, 2, subplot_spec=gs[1, 1], hspace=0.45, wspace=0.30)
    mini_specs = [
        ("P19C_01_CFTR_R_Ivacaftor_0e", "CFTR_R", "Ivacaftor", "Ivacaftor (0e) / CFTR_R\n$K_p=0.99$, $r=+0.05$", C_NEUT),
        ("P19C_04_SCN10A_WT_Suzetrigine_VX548_0e", "SCN10A", "Suzetrigine", "Suzetrigine (0e) / SCN10A\n$K_p=0.95$, $r=-0.08$", C_NEUT),
        ("P19C_05_KCNQ2_WT_Retigabine_0e", "KCNQ2", "Retigabine", "Retigabine (0e) / KCNQ2\n$K_p=0.86$, $r=-0.44$", C_EXCL),
        ("P19C_02_HCN2_6pS_Ivabradine_plus1e", "HCN2_6pS", "Ivabradine", "Ivabradine (+1e) / HCN2_6pS\n$K_p=1.02$, $r=-0.08$", C_CAT),
    ]
    for idx, (jid, sc, dr, title, col) in enumerate(mini_specs):
        axm = fig.add_subplot(gsD[idx // 2, idx % 2])
        if idx == 0:
            panel_tag(axm, "D", x=-0.26, y=1.24)
        z = cg_npz[f"{jid}__z_nm"]
        sc_p = cg_npz[f"{jid}__sp__{sc}__mean"]
        dr_p = cg_npz[f"{jid}__sp__{dr}__mean"]
        dr_se = cg_npz[f"{jid}__sp__{dr}__sem"]
        dil_idx = np.r_[0:14, 65:80]
        c_dil = dr_p[dil_idx].mean()
        axm2 = axm.twinx()
        axm2.fill_between(z, 0, sc_p, color="#E2E8F0", alpha=0.65, zorder=0)
        axm2.set_yticks([])
        axm2.spines["right"].set_visible(False)
        y_r = dr_p / c_dil
        axm.plot(z, y_r, color=col, lw=0.7, alpha=0.28, zorder=3)
        axm.plot(z, _circ_smooth(y_r), color=col, lw=2.0, zorder=5)
        axm.fill_between(z, _circ_smooth((dr_p - dr_se) / c_dil), _circ_smooth((dr_p + dr_se) / c_dil), color=col, alpha=0.18, zorder=4)
        axm.axhline(1.0, color="#475569", ls="--", lw=0.8)
        axm.set_zorder(axm2.get_zorder() + 1)
        axm.patch.set_visible(False)
        axm.set_xlim(-46, 46)
        axm.set_ylim(0.58, 1.38)
        axm.set_title(title, fontsize=7.6, fontweight="bold", pad=3)
        if idx // 2 == 1:
            axm.set_xlabel("$z$ (nm)", fontsize=7.5)
        if idx % 2 == 0:
            axm.set_ylabel("$c/c_{\\mathrm{dil}}$", fontsize=7.5)
        axm.tick_params(labelsize=7.0)
        axm.grid(alpha=0.22, ls=":")

    fig.suptitle("Sim_P19 Suite P19C: Clinical Ion-Channel Drugs Evade Nonspecific Cytosolic IDR Condensate Trapping",
                 fontsize=12.0, fontweight="bold", y=0.995)
    save_fig(fig, "Fig6_Clinical_Drug_Partitioning_Selectivity")


def main() -> None:
    build_extra_tables()
    s1 = pd.read_csv(TABLES_DIR / "Table_S1_P19A_Channelome_CG_Master.csv")
    s1b = pd.read_csv(TABLES_DIR / "Table_S1b_P19A_AllSpecies_Detailed.csv")
    s2 = pd.read_csv(TABLES_DIR / "Table_S2_Bidirectional_Convergence_Audit.csv")
    s3 = pd.read_csv(TABLES_DIR / "Table_S3_PKA_PhosphoSwitching_Transitions.csv")
    s4a = pd.read_csv(TABLES_DIR / "Table_S4a_P19B_MD_Replicates_Master.csv")
    s4b = pd.read_csv(TABLES_DIR / "Table_S4b_P19B_MD_Statistics_n3.csv")
    r2 = pd.read_csv(TABLES_DIR / "Table_S4c_2PZE_PerResidue_RMSF.csv")
    r3 = pd.read_csv(TABLES_DIR / "Table_S4c_3OTF_PerResidue_RMSF.csv")
    s5 = pd.read_csv(TABLES_DIR / "Table_S5_P19C_Drug_Partitioning_Enriched.csv")
    diag = json.loads((DATA_DIR / "audit_diagnostics.json").read_text(encoding="utf-8"))
    cg_npz = np.load(DATA_DIR / "sim_p19_cg_profiles.npz")
    md_npz = np.load(DATA_DIR / "sim_p19_md_trajectories.npz")

    make_fig1(s1, s1b, s3, cg_npz)
    make_fig2(s1, s2, s3, diag)
    make_fig3(s1, s1b, cg_npz)
    make_fig4(s4a, s4b, r2, md_npz)
    make_fig5(s4a, s4b, r3, md_npz)
    make_fig6(s5, cg_npz)
    print("ALL 6 PUBLICATION FIGURES (350 DPI PNG + PDF) GENERATED SUCCESSFULLY.")


if __name__ == "__main__":
    main()
