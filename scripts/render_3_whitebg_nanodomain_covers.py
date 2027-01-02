#!/usr/bin/env python3
"""
Render 3 Pure-White-Background All-Heavy-Atom Crystallographic SSAO (0.25 A)
1:1 Nanodomain Cover Plates for Flagship Studies 21, 22, and 24:
  1. Study 21: Fig7_WhiteBG_1to1_Nav16_R1617Q_AIS_Nanodomain_Assembly.png
  2. Study 22: Fig7_WhiteBG_1to1_RAB7A_C5orf51_Endosome_vs_PSD95_Sorting.png
  3. Study 24: Fig7_WhiteBG_1to1_TLR4_Myddosome_PIP2_Acidotic_Sepsis.png

100% CPU-Only (CUDA_VISIBLE_DEVICES=""). Uses GoodsellRayScene 3-scale SSAO.
"""
from __future__ import annotations

import os
os.environ["CUDA_VISIBLE_DEVICES"] = ""

import math
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import matplotlib.colors as mcolors
from matplotlib.gridspec import GridSpec

RAY_DIR = r"C:\Users\patel\.gemini\antigravity\brain\6520771a-8ee1-466e-b738-d2a3d0388776\scratch"
if RAY_DIR not in sys.path:
    sys.path.insert(0, RAY_DIR)

from goodsell_allatom_raycaster import (
    GoodsellRayScene,
    load_cif_all_heavy_nm,
    orient_long_axis_to_z,
    rot3d_xz,
)

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Segoe UI", "Calibri"],
    "mathtext.fontset": "dejavusans",
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

ROOT = Path(__file__).resolve().parent.parent
STUDIES = ROOT / "studies"
SDIR = Path(r"C:\Users\patel\.gemini\antigravity\brain\6520771a-8ee1-466e-b738-d2a3d0388776\structures")


def load_pdb_chain_heavy(fp: Path, keep_chains: tuple[str, ...] | None = None):
    """Load heavy atoms as (xyz_nm, ch_ids, elems) centered at origin."""
    xyz, chs, els = [], [], []
    ch_map = {}
    with fp.open("r", encoding="utf-8", errors="ignore") as f:
        for ln in f:
            if ln.startswith("ENDMDL"):
                break
            if ln.startswith("ATOM  "):
                an = ln[12:16].strip()
                el = (ln[76:78].strip() or an[0]).upper()
                if el in ("H", "D") or an.startswith("H"):
                    continue
                ch = ln[21].strip() or "A"
                if keep_chains is not None and ch not in keep_chains:
                    continue
                if ch not in ch_map:
                    ch_map[ch] = len(ch_map)
                xyz.append([float(ln[30:38]) * 0.1, float(ln[38:46]) * 0.1, float(ln[46:54]) * 0.1])
                chs.append(ch_map[ch])
                els.append(el[0])
    arr = np.array(xyz, dtype=np.float32)
    arr -= arr.mean(axis=0)
    return arr, np.array(chs, dtype=np.int32), els


def add_small_mol_clusters(scene: GoodsellRayScene, centers_xz: list[tuple[float, float]], core_hex: str, accent_hex: str, y_depth: float = 3.2, seed: int = 11):
    """Add Goodsell-style 3D heavy-atom small-molecule clusters (drugs or ions)."""
    rng = np.random.default_rng(seed)
    c1 = np.array(mcolors.to_rgb(core_hex), dtype=np.float32)
    c2 = np.array(mcolors.to_rgb(accent_hex), dtype=np.float32)
    for cx, cz in centers_xz:
        pts, cols = [], []
        for _ in range(12):
            pts.append([cx + rng.normal(0, 0.24), y_depth + rng.normal(0, 0.20), cz + rng.normal(0, 0.24)])
            cols.append(c1)
        for _ in range(6):
            pts.append([cx + 0.22 + rng.normal(0, 0.16), y_depth + 0.12 + rng.normal(0, 0.14), cz + 0.16 + rng.normal(0, 0.16)])
            cols.append(c2)
        arr = np.array(pts, dtype=np.float32)
        scene.xs_list.append(arr[:, 0])
        scene.ys_list.append(arr[:, 1])
        scene.zs_list.append(arr[:, 2])
        scene.rgb_list.append(np.array(cols, dtype=np.float32))
        scene.oid_list.append(np.full(len(arr), scene.next_oid, dtype=np.int32))
        scene.bg_flag_list.append(np.zeros(len(arr), dtype=np.uint8))
        scene.next_oid += 1


def add_pip2_head_accents(scene: GoodsellRayScene, xs: np.ndarray, z_leaf: float, y_depth: float = -1.6, hex_col: str = "#e11d48", seed: int = 55):
    """Highlight anionic PIP2 inositol-bisphosphate headgroups along the intracellular leaflet."""
    rng = np.random.default_rng(seed)
    rgb = np.array(mcolors.to_rgb(hex_col), dtype=np.float32)
    pts = []
    for xl in xs:
        for _ in range(9):
            pts.append([xl + rng.normal(0, 0.18), y_depth + rng.normal(0, 0.22), z_leaf + rng.normal(0, 0.18)])
    arr = np.array(pts, dtype=np.float32)
    cols = np.clip(np.tile(rgb, (len(arr), 1)) + rng.normal(0, 0.03, (len(arr), 3)).astype(np.float32), 0, 1)
    scene.xs_list.append(arr[:, 0])
    scene.ys_list.append(arr[:, 1])
    scene.zs_list.append(arr[:, 2])
    scene.rgb_list.append(cols)
    scene.oid_list.append(np.full(len(arr), scene.next_oid, dtype=np.int32))
    scene.bg_flag_list.append(np.zeros(len(arr), dtype=np.uint8))
    scene.next_oid += 1


def add_endosome_arc_bilayer(scene: GoodsellRayScene, cx: float, cz: float, r_outer: float, deg_start: float, deg_end: float, thickness: float = 3.8, y_depth: float = -2.0, seed: int = 99):
    """Add curved PI3P-enriched late-endosomal bilayer arc."""
    rng = np.random.default_rng(seed)
    r_inner = r_outer - thickness
    thetas = np.linspace(math.radians(deg_start), math.radians(deg_end), max(18, int((deg_end - deg_start) * 0.55)))
    hg_pts, hg_cols, tail_pts = [], [], []
    for idx_t, th in enumerate(thetas):
        ct, st = math.cos(th), math.sin(th)
        for r_leaf, dir_r in ((r_outer - 0.28, -1.0), (r_inner + 0.28, +1.0)):
            jy = y_depth + rng.normal(0, 0.24)
            is_pi3p = (dir_r < 0) and (idx_t % 4 == 0)
            c_hg = [0.56, 0.24, 0.86] if is_pi3p else [0.84, 0.52, 0.10]
            px, pz = cx + r_leaf * ct, cz + r_leaf * st
            for _ in range(7):
                hg_pts.append([px + rng.normal(0, 0.16), jy + rng.normal(0, 0.16), pz + rng.normal(0, 0.16)])
                hg_cols.append(c_hg)
            for off in (-0.15, 0.15):
                for s in range(1, 9):
                    rr = r_leaf + dir_r * s * 0.19
                    tt = off + rng.normal(0, 0.04)
                    tail_pts.append([cx + rr * ct - tt * st, jy + rng.normal(0, 0.11), cz + rr * st + tt * ct])
    t_arr = np.array(tail_pts, dtype=np.float32)
    t_rgb = np.clip(np.tile(np.array([0.96, 0.83, 0.34], dtype=np.float32), (len(t_arr), 1)) + rng.normal(0, 0.03, (len(t_arr), 3)).astype(np.float32), 0, 1)
    h_arr = np.array(hg_pts, dtype=np.float32)
    h_rgb = np.clip(np.array(hg_cols, dtype=np.float32) + rng.normal(0, 0.03, (len(h_arr), 3)).astype(np.float32), 0, 1)
    for arr, rgb in ((t_arr, t_rgb), (h_arr, h_rgb)):
        scene.xs_list.append(arr[:, 0]); scene.ys_list.append(arr[:, 1]); scene.zs_list.append(arr[:, 2])
        scene.rgb_list.append(rgb)
        scene.oid_list.append(np.full(len(arr), scene.next_oid, dtype=np.int32))
        scene.bg_flag_list.append(np.zeros(len(arr), dtype=np.uint8))
        scene.next_oid += 1


def paint_radial_glow(ax, cx: float, cz: float, rx: float, rz: float, color_hex: str, max_alpha: float = 0.24):
    rgb = mcolors.to_rgb(color_hex)
    for k in range(10, 0, -1):
        frac = k / 10.0
        a = max_alpha * ((1.0 - frac * 0.72) ** 1.4) * 0.38
        el = mpatches.Ellipse((cx, cz), width=2.0 * rx * frac, height=2.0 * rz * frac,
                              facecolor=rgb, edgecolor="none", alpha=a, zorder=0)
        ax.add_patch(el)


def draw_legend_card(ax_leg, title: str, entries: list[tuple[str, str, str]], takeaways_title: str, takeaways: list[str], accent_hex: str):
    ax_leg.set_xlim(0, 1)
    ax_leg.set_ylim(0, 1)
    ax_leg.axis("off")

    box1 = mpatches.FancyBboxPatch((0.02, 0.39), 0.96, 0.59, boxstyle="round,pad=0.02,rounding_size=0.025",
                                   facecolor="#f8fafc", edgecolor="#cbd5e1", linewidth=1.4)
    ax_leg.add_patch(box1)
    ax_leg.text(0.06, 0.948, title, fontsize=10.8, fontweight="bold", color="#0f172a", va="top")

    y = 0.885
    step = 0.465 / max(1, len(entries))
    for col_hex, name, sub in entries:
        circ = mpatches.Ellipse((0.092, y - 0.017), width=0.042, height=0.024, facecolor=col_hex, edgecolor="#0f172a", linewidth=1.0)
        ax_leg.add_patch(circ)
        ax_leg.text(0.145, y, name, fontsize=9.4, fontweight="bold", color="#0f172a", va="top")
        ax_leg.text(0.145, y - 0.031, sub, fontsize=8.3, color="#475569", va="top")
        y -= step

    box2 = mpatches.FancyBboxPatch((0.02, 0.02), 0.96, 0.34, boxstyle="round,pad=0.02,rounding_size=0.025",
                                   facecolor="#fffbeb", edgecolor=accent_hex, linewidth=1.6)
    ax_leg.add_patch(box2)
    ax_leg.text(0.06, 0.335, takeaways_title, fontsize=10.4, fontweight="bold", color=accent_hex, va="top")
    ty = 0.280
    for tk in takeaways:
        ax_leg.text(0.06, ty, tk, fontsize=8.8, fontweight="bold", color="#1e293b", va="top", linespacing=1.30)
        ty -= 0.092


# ==============================================================================
# 1. STUDY 21: Human Nav1.6 (8FHD) p.R1617Q AIS Nanodomain Assembly
# ==============================================================================
def render_study21_nav16_ais():
    print("[1/3] Rendering Study 21 Pure-White 1:1 Nav1.6 (8FHD) p.R1617Q AIS Nanodomain...")
    nav_wt = orient_long_axis_to_z(load_pdb_chain_heavy(STUDIES / "study07_scn8a_nav16_channelopathy/pdbs/nav16_WT_8FHD_reference_deka_f1754.pdb"))
    nav_rq = orient_long_axis_to_z(load_pdb_chain_heavy(STUDIES / "study07_scn8a_nav16_channelopathy/pdbs/nav16_R1617Q_vixotrigine_quinidine_vsd4.pdb"))
    ctd_fgf = rot3d_xz(load_pdb_chain_heavy(STUDIES / "study21_nav16_r1617q_vsd_ais/pdbs/Boltz2_Human_Nav16_CTD_FGF14_AIS_Channelosome_Complex.pdb"), 30.0)
    vsd_wt = load_pdb_chain_heavy(STUDIES / "study21_nav16_r1617q_vsd_ais/pdbs/8FHD_Nav16_WT_Anionic_Neg40e_DIV_S4_Complex.pdb")
    vsd_rq = load_pdb_chain_heavy(STUDIES / "study21_nav16_r1617q_vsd_ais/pdbs/8FHD_Nav16_R1617Q_Anionic_Neg40e_DIV_S4_Complex.pdb")

    scene = GoodsellRayScene(xlim=(-24.0, 24.0), zlim=(-11.5, 19.5), px_nm=0.025)
    # Bilayer spans z = [-2.25, +2.25] nm
    scene.add_allatom_planar_bilayer(-23.5, -16.4, z_top=2.25, thickness=4.5, y_depth=-1.8, seed=21)
    scene.add_allatom_planar_bilayer(-7.8, -1.0, z_top=2.25, thickness=4.5, y_depth=-1.8, seed=22)
    scene.add_allatom_planar_bilayer(1.0, 7.8, z_top=2.25, thickness=4.5, y_depth=-1.8, seed=23)
    scene.add_allatom_planar_bilayer(16.4, 23.5, z_top=2.25, thickness=4.5, y_depth=-1.8, seed=24)
    add_pip2_head_accents(scene, np.concatenate([np.arange(-22.5, -17.0, 2.2), np.arange(-7.0, -1.6, 2.2), np.arange(1.8, 7.2, 2.2), np.arange(17.0, 22.8, 2.2)]), z_leaf=2.25)

    # Left: WT Nav1.6 (8FHD) + highlighted DIV S4 + Boltz-2 CTD-FGF14 + CK2-AnkG brush (-15.1 mV)
    scene.add_molecule(nav_wt, center_xz=(-12.2, 0.3), base_hex="#0f766e", y_depth=0.0)
    scene.add_molecule(vsd_wt, center_xz=(-8.6, 1.8), base_hex="#10b981", y_depth=2.5)
    scene.add_molecule(ctd_fgf, center_xz=(-15.4, 7.6), base_hex="#1d4ed8", y_depth=1.4)
    for bx, seed in [(-18.6, 101), (-15.0, 102), (-10.8, 103), (-6.4, 104)]:
        scene.add_idr_allatom([(bx, 2.4), (bx + 0.7, 6.2), (bx - 0.5, 10.2), (bx + 0.3, 13.0)], "#3b82f6", y_depth=-0.8, seed=seed)
    add_small_mol_clusters(scene, [(-17.4, 6.4), (-13.6, 10.6), (-10.0, 8.2), (-7.8, 11.4), (-12.0, 13.2)], "#10b981", "#34d399", y_depth=3.1, seed=11)

    # Right: Epilepsy p.R1617Q Nav1.6 + inverted DIV S4 + Q=0 Relutrigine/Cenobamate
    scene.add_molecule(nav_rq, center_xz=(12.2, 0.3), base_hex="#b91c1c", y_depth=0.0)
    scene.add_molecule(vsd_rq, center_xz=(8.6, 0.1), base_hex="#f59e0b", y_depth=2.5)
    scene.add_molecule(ctd_fgf, center_xz=(15.4, 7.6), base_hex="#6d28d9", y_depth=1.4)
    for bx, seed in [(6.4, 105), (10.8, 106), (15.0, 107), (18.6, 108)]:
        scene.add_idr_allatom([(bx, 2.4), (bx - 0.6, 6.2), (bx + 0.6, 10.2), (bx - 0.3, 13.0)], "#3b82f6", y_depth=-0.8, seed=seed)
    add_small_mol_clusters(scene, [(7.8, 11.6), (11.6, 9.2), (12.2, 5.0), (12.2, 0.8), (17.2, 11.8)], "#0284c7", "#f59e0b", y_depth=3.5, seed=12)

    img = scene.render_rgba()

    fig = plt.figure(figsize=(16.5, 9.3), dpi=350, facecolor="white")
    gs = GridSpec(1, 2, width_ratios=[2.45, 1.0], wspace=0.04, left=0.055, right=0.985, top=0.895, bottom=0.085)
    ax = fig.add_subplot(gs[0, 0])
    ax_leg = fig.add_subplot(gs[0, 1])

    ax.set_facecolor("white")
    paint_radial_glow(ax, -12.0, 8.8, 10.2, 6.2, "#2563eb", max_alpha=0.22)
    paint_radial_glow(ax, 12.0, 8.8, 10.2, 6.2, "#dc2626", max_alpha=0.18)
    ax.imshow(img, extent=[-24.0, 24.0, -11.5, 19.5], origin="lower", aspect="auto", zorder=2)
    ax.axvline(0.0, color="#0f172a", lw=2.2, ls="--", zorder=5)

    ax.text(-12.0, 18.0, "LEFT: WT HUMAN Nav1.6 (8FHD) + AIS BRUSH\n−40e Battery Pulls DIV S4 +3.40 Å* Inward Across F1561",
            ha="center", va="center", fontsize=9.6, fontweight="bold", color="white",
            bbox=dict(boxstyle="round,pad=0.45", fc="#0f766e", ec="#0f172a", lw=1.3), zorder=8)
    ax.text(12.0, 18.0, "RIGHT: EPILEPSY p.R1617Q (L4–5 MOUSE MODEL)\nBroken & Inverted Coupling (+4.63 Å**) · Q=0 AED Rescue",
            ha="center", va="center", fontsize=9.6, fontweight="bold", color="white",
            bbox=dict(boxstyle="round,pad=0.45", fc="#b91c1c", ec="#0f172a", lw=1.3), zorder=8)

    ax.annotate("CK2-AnkG + PIP2 Triad\nVd = −15.13 mV · Kp = 2,410×\nK+ Donnan Cloud = 4.61×",
                xy=(-15.5, 10.2), xytext=(-23.0, 13.6), fontsize=8.7, fontweight="bold", color="#1e3a8a",
                bbox=dict(boxstyle="round,pad=0.34", fc="#eff6ff", ec="#2563eb", lw=1.2),
                arrowprops=dict(arrowstyle="->", color="#2563eb", lw=1.6), zorder=9)
    ax.annotate("WT DIV S4 (R1617–R1629)\nPulled +3.40 Å* (Cζ) / +4.02 Å* (Cα)\nR1626 Crosses F1561 (+4.43 Å)",
                xy=(-8.6, 1.8), xytext=(-22.8, -8.2), fontsize=8.7, fontweight="bold", color="#065f46",
                bbox=dict(boxstyle="round,pad=0.34", fc="#ecfdf5", ec="#059669", lw=1.2),
                arrowprops=dict(arrowstyle="->", color="#059669", lw=1.6), zorder=9)
    ax.annotate("p.R1617Q Retracts +2.26 Å**\n(−1.12 e***) & Inverts −40e Stroke\n(+4.63 Å** Genotype × Condensate)",
                xy=(8.6, 0.1), xytext=(1.2, -8.2), fontsize=8.7, fontweight="bold", color="#9a3412",
                bbox=dict(boxstyle="round,pad=0.34", fc="#fff7ed", ec="#ea580c", lw=1.2),
                arrowprops=dict(arrowstyle="->", color="#ea580c", lw=1.6), zorder=9)
    ax.annotate("Relutrigine & Cenobamate (Q=0)\nBarrier-Free (|ΔG| ≤ 0.23 kJ/mol)\nBypass Broken DIV S4 -> Block INaP",
                xy=(12.2, 5.0), xytext=(8.8, 13.5), fontsize=8.7, fontweight="bold", color="#075985",
                bbox=dict(boxstyle="round,pad=0.34", fc="#f0f9ff", ec="#0284c7", lw=1.2),
                arrowprops=dict(arrowstyle="->", color="#0284c7", lw=1.6), zorder=9)

    ax.plot([16.8, 21.8], [-9.2, -9.2], color="#0f172a", lw=2.8, zorder=9)
    ax.plot([16.8, 16.8], [-9.7, -8.7], color="#0f172a", lw=2.2, zorder=9)
    ax.plot([21.8, 21.8], [-9.7, -8.7], color="#0f172a", lw=2.2, zorder=9)
    ax.text(19.3, -8.2, "5 nm (50 Å)\n1:1 PDB Scale", ha="center", va="bottom", fontsize=8.6, fontweight="bold", color="#0f172a", zorder=9)

    ax.text(-12.0, -10.7, "EXTRACELLULAR AIS SPACE (150 mM NaCl)", ha="center", fontsize=8.5, fontweight="bold", color="#475569")
    ax.text(12.0, -10.7, "ALL STRUCTURES RENDERED AT TRUE 1:1 ATOMIC SCALE", ha="center", fontsize=8.5, fontweight="bold", color="#475569")
    ax.set_xlabel("Axon Initial Segment (AIS) Membrane Cross-Section x (nm; Full Width = 48 nm = 480 Å)", fontsize=10.4, fontweight="bold", color="#0f172a")
    ax.set_ylabel("Vertical Axis z Relative to POPC + PIP2 Bilayer (nm)", fontsize=10.4, fontweight="bold", color="#0f172a")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.tick_params(labelsize=9.5)

    draw_legend_card(
        ax_leg,
        "1:1 AIS Channelosome Key (0.25 Å SSAO)",
        [
            ("#0f766e", "WT Human Nav1.6 (8FHD Cryo-EM)", "15,909 atoms; DIV S4 in emerald"),
            ("#b91c1c", "Epilepsy p.R1617Q Nav1.6", "DIV S4 retracted +2.26 Å** (-1.12 e)"),
            ("#1d4ed8", "Nav1.6 CTD × FGF14 (Boltz-2)", "Kp = 446.5 -> 21.3 (20.9× PKA switch)"),
            ("#3b82f6", "CK2-AnkG + AKAP5 Brush", "Vd = -15.13 mV; 2,410× PIP2 Triad"),
            ("#e11d48", "Anionic PIP2 Inner Leaflet", "Rose headgroups; 300 mM falsified"),
            ("#0284c7", "Relutrigine / Cenobamate (Q=0)", "Zero Donnan barrier vs Lidocaine +1e"),
        ],
        "Sim_P23 Headline Physics (30 GPU Runs):",
        [
            "1. WT Bioelectric Gating Stroke:\n   −40e battery pulls DIV S4 +3.40 Å* inward\n   (4.8× larger than Ci-VSP 4G7V).",
            "2. p.R1617Q Coupling Inversion:\n   Neutralizing R1617 retracts S4 +2.26 Å**\n   & inverts −40e stroke (+4.63 Å**).",
            "3. Precision L4–5 AED Selection:\n   Neutral INaP blockers cross −15.1 mV\n   AIS brushes barrier-free (<0.09 RT).",
        ],
        "#b45309",
    )

    fig.suptitle("True 1:1 All-Atom Axon Initial Segment (AIS) Nanodomain (Study 21 / Sim_P23):\nWT Human Nav1.6 (8FHD) Bioelectric DIV S4 Coupling vs. Epilepsy p.R1617Q Inversion",
                 fontsize=13.0, fontweight="bold", color="#0f172a", y=0.968)

    out_png = STUDIES / "study21_nav16_r1617q_vsd_ais/figures/Fig7_WhiteBG_1to1_Nav16_R1617Q_AIS_Nanodomain_Assembly.png"
    fig.savefig(out_png, dpi=350, facecolor="white")
    plt.close(fig)
    print(f"  Saved {out_png.name} ({out_png.stat().st_size/1024:.0f} KB)")


# ==============================================================================
# 2. STUDY 22: RAB7A-C5orf51 Late Endosome vs. PSD-95-GluN2B Sorting Tug-of-War
# ==============================================================================
def render_study22_rab7a_sorting():
    print("[2/3] Rendering Study 22 Pure-White 1:1 RAB7A/C5orf51 Endosome vs. PSD-95 Sorting...")
    c5_rab7_fp = STUDIES / "study22_rab7a_c5orf51_endosomal_r01/pdbs/9X2L_Human_C5orf51_RAB7A_Complex.pdb"
    rab7_rilp_fp = STUDIES / "study22_rab7a_c5orf51_endosomal_r01/pdbs/1YHN_Human_RAB7A_RILP_Effector_Complex.pdb"
    psd_glun_fp = STUDIES / "study22_rab7a_c5orf51_endosomal_r01/pdbs/Boltz2_Human_PSD95_PDZ2_GluN2B_ESDV_Synaptic_Retention.pdb"
    glua1_fp = SDIR / "pdb_00003kg2.cif"

    c5_rab7 = rot3d_xz(load_pdb_chain_heavy(c5_rab7_fp), 24.0)
    rab7_only = rot3d_xz(load_pdb_chain_heavy(c5_rab7_fp, keep_chains=("A",)), 30.0)
    rab7_rilp = rot3d_xz(load_pdb_chain_heavy(rab7_rilp_fp), -22.0)
    psd_glun = load_pdb_chain_heavy(psd_glun_fp)
    glua1_raw = orient_long_axis_to_z(load_cif_all_heavy_nm(glua1_fp))
    # Ensure ATD/LBD projects upward into cleft (flip z if wider lobe is at bottom)
    gp = glua1_raw[0].copy()
    if gp[gp[:, 2] < 0, 0].std() > gp[gp[:, 2] > 0, 0].std():
        gp[:, 2] *= -1.0
    glua1 = (gp, glua1_raw[1], glua1_raw[2])

    scene = GoodsellRayScene(xlim=(-24.0, 24.0), zlim=(-14.5, 22.5), px_nm=0.025)
    # Synaptic PSD membrane at z = [6.5, 10.9] nm
    scene.add_allatom_planar_bilayer(-23.5, -15.4, z_top=10.9, thickness=4.4, y_depth=-1.8, seed=41)
    scene.add_allatom_planar_bilayer(-9.4, -1.0, z_top=10.9, thickness=4.4, y_depth=-1.8, seed=42)
    scene.add_allatom_planar_bilayer(1.0, 6.2, z_top=10.9, thickness=4.4, y_depth=-1.8, seed=43)
    scene.add_allatom_planar_bilayer(12.2, 14.8, z_top=10.9, thickness=4.4, y_depth=-1.8, seed=44)
    scene.add_allatom_planar_bilayer(20.8, 23.5, z_top=10.9, thickness=4.4, y_depth=-1.8, seed=45)

    # Curved late-endosomal membranes near z = -8 nm
    add_endosome_arc_bilayer(scene, cx=-12.5, cz=-20.0, r_outer=13.2, deg_start=52, deg_end=128, seed=46)
    add_endosome_arc_bilayer(scene, cx=12.0, cz=-20.0, r_outer=13.2, deg_start=52, deg_end=128, seed=47)

    # LEFT: Intact RAB7A + C5orf51 + RILP clears GluN2B/GluA1 from PSD-95
    scene.add_molecule(glua1, center_xz=(-12.4, 13.0), base_hex="#0d9488", y_depth=0.0)
    scene.add_molecule(psd_glun, center_xz=(-12.8, 3.6), base_hex="#475569", y_depth=1.2)
    scene.add_molecule(c5_rab7, center_xz=(-14.8, -4.6), base_hex="#059669", y_depth=1.5)
    scene.add_molecule(rab7_rilp, center_xz=(-8.2, -4.2), base_hex="#7c3aed", y_depth=1.2)
    scene.add_idr_allatom([(-12.6, 2.0), (-11.8, -0.4), (-13.2, -2.8)], "#f59e0b", y_depth=0.6, seed=201)

    # RIGHT: Delta-C5orf51 / Rab7 cKO -> 4.0-4.8x GluN2B surge into PSD-95 + Aim 3 Rapamycin
    scene.add_molecule(glua1, center_xz=(9.2, 13.0), base_hex="#0d9488", y_depth=0.0)
    scene.add_molecule(glua1, center_xz=(17.8, 13.0), base_hex="#0f766e", y_depth=-0.5)
    for px, pz, ang in [(6.4, 3.9, 15), (11.2, 3.4, -20), (16.0, 3.8, 25), (20.2, 3.4, -12)]:
        scene.add_molecule(rot3d_xz(psd_glun, ang), center_xz=(px, pz), base_hex="#ea580c", y_depth=1.2)
    scene.add_molecule(rab7_only, center_xz=(11.8, -5.0), base_hex="#e11d48", y_depth=1.4)
    add_small_mol_clusters(scene, [(8.6, 0.8), (13.8, 1.1), (18.2, 0.6)], "#10b981", "#06b6d4", y_depth=3.1, seed=21)
    add_small_mol_clusters(scene, [(8.2, -11.2), (11.2, -11.8), (14.2, -11.4), (12.2, -13.0)], "#e11d48", "#fb7185", y_depth=3.1, seed=22)

    img = scene.render_rgba()

    fig = plt.figure(figsize=(16.5, 9.3), dpi=350, facecolor="white")
    gs = GridSpec(1, 2, width_ratios=[2.45, 1.0], wspace=0.04, left=0.055, right=0.985, top=0.895, bottom=0.085)
    ax = fig.add_subplot(gs[0, 0])
    ax_leg = fig.add_subplot(gs[0, 1])

    ax.set_facecolor("white")
    paint_radial_glow(ax, -11.5, -4.4, 8.8, 4.5, "#059669", max_alpha=0.22)
    paint_radial_glow(ax, 13.0, 3.7, 9.8, 4.2, "#ea580c", max_alpha=0.22)
    paint_radial_glow(ax, 12.0, -12.0, 6.2, 2.5, "#e11d48", max_alpha=0.22)
    ax.imshow(img, extent=[-24.0, 24.0, -14.5, 22.5], origin="lower", aspect="auto", zorder=2)
    ax.axvline(0.0, color="#0f172a", lw=2.2, ls="--", zorder=5)

    ax.text(-12.0, 20.9, "LEFT: INTACT RAB7A + C5orf51 + RILP\nSwitch-I Clamped (0.75 Å) · Strips GluN2B from PSD (Kp=0.53)",
            ha="center", va="center", fontsize=9.5, fontweight="bold", color="white",
            bbox=dict(boxstyle="round,pad=0.45", fc="#047857", ec="#0f172a", lw=1.3), zorder=8)
    ax.text(12.0, 20.9, "RIGHT: ΔC5orf51 / Rab7 cKO HYPEREXCITABILITY\n2.21×** Switch-I Explosion -> 4.0–4.8× GluN2B PSD Surge",
            ha="center", va="center", fontsize=9.5, fontweight="bold", color="white",
            bbox=dict(boxstyle="round,pad=0.45", fc="#b91c1c", ec="#0f172a", lw=1.3), zorder=8)

    ax.annotate("9X2L C5orf51–RAB7A + 1YHN RILP\nClamps Switch-I (0.75 ± 0.09 Å)\nPulls GluN2B Out (r = −0.493)",
                xy=(-13.8, -4.6), xytext=(-22.9, 0.2), fontsize=8.6, fontweight="bold", color="#065f46",
                bbox=dict(boxstyle="round,pad=0.34", fc="#ecfdf5", ec="#059669", lw=1.2),
                arrowprops=dict(arrowstyle="->", color="#059669", lw=1.6), zorder=9)
    ax.annotate("4.0–4.8× GluN2B ESDV Surge\nAnchored to PSD-95 PDZ2 (r = +0.776)\nDrives CA1 Epileptogenesis (Aim 2)",
                xy=(11.2, 3.4), xytext=(1.1, -0.7), fontsize=8.6, fontweight="bold", color="#9a3412",
                bbox=dict(boxstyle="round,pad=0.34", fc="#fff7ed", ec="#ea580c", lw=1.2),
                arrowprops=dict(arrowstyle="->", color="#ea580c", lw=1.6), zorder=9)
    ax.annotate("ΔC5orf51 RAB7A Unclamped\nSwitch-I 2.21×** (1.66 Å, g=+5.09)\nT22–Q67 Pocket Collapses −2.65 Å*",
                xy=(11.8, -5.0), xytext=(1.1, -9.0), fontsize=8.5, fontweight="bold", color="#9f1239",
                bbox=dict(boxstyle="round,pad=0.34", fc="#fff1f2", ec="#e11d48", lw=1.2),
                arrowprops=dict(arrowstyle="->", color="#e11d48", lw=1.6), zorder=9)
    ax.annotate("Aim 3: Rapamycin (Q=0, 1×)\nvs Chloroquine (+2e, 353k× Trap!)",
                xy=(13.6, -11.4), xytext=(14.4, -13.5), fontsize=8.2, fontweight="bold", color="#991b1b",
                bbox=dict(boxstyle="round,pad=0.28", fc="#fef2f2", ec="#dc2626", lw=1.2), zorder=9)

    ax.plot([-5.8, -0.8], [-12.9, -12.9], color="#0f172a", lw=2.8, zorder=9)
    ax.plot([-5.8, -5.8], [-13.4, -12.4], color="#0f172a", lw=2.2, zorder=9)
    ax.plot([-0.8, -0.8], [-13.4, -12.4], color="#0f172a", lw=2.2, zorder=9)
    ax.text(-3.3, -12.0, "5 nm (50 Å)\n1:1 PDB Scale", ha="center", va="bottom", fontsize=8.4, fontweight="bold", color="#0f172a",
            bbox=dict(boxstyle="round,pad=0.16", fc="white", ec="none", alpha=0.88), zorder=9)

    ax.set_xlabel("Postsynaptic Spine to Late-Endosome Cross-Section x (nm; Full Width = 48 nm = 480 Å)", fontsize=10.4, fontweight="bold", color="#0f172a")
    ax.set_ylabel("Vertical Axis z (nm; PSD Bilayer z = +9.2 nm, Endosome z = −8 nm)", fontsize=10.4, fontweight="bold", color="#0f172a")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.tick_params(labelsize=9.5)

    draw_legend_card(
        ax_leg,
        "1:1 Endosome–PSD Key (0.25 Å SSAO)",
        [
            ("#0d9488", "GluA1 AMPAR Tetramer (3KG2)", "Surface synaptic receptor pool"),
            ("#ea580c", "PSD-95 PDZ2 + GluN2B (Boltz-2)", "64 interface pairs, 6 salt bridges"),
            ("#059669", "9X2L C5orf51–RAB7A Complex", "Clamps Switch-I at 0.75 Å (n=3)"),
            ("#7c3aed", "1YHN RAB7A–RILP Effector", "T22N widens cleft +1.42 Å** (p=0.002)"),
            ("#e11d48", "ΔC5orf51 Unclamped RAB7A", "2.21×** Switch-I RMSF explosion"),
            ("#10b981", "Aim 3: Rapamycin vs Chloroquine", "1× neutral rescue vs 353k× trap"),
        ],
        "Sim_P24 / NIH R01 Aims 2–3 Proof:",
        [
            "1. Atomic C5orf51 Allosteric Clamp:\n   Deleting C5orf51 explodes Switch-I\n   2.21×** (p=0.0015**, g=+5.09).",
            "2. Synaptic GluN2B Retention Surge:\n   GluN2B jumps 4.0× (ΔC5orf51) to\n   4.8× (Rab7 cKO) into PSD-95.",
            "3. Zero-Barrier Aim 3 Rescue:\n   Rapamycin & Perampanel (Q=0) avoid\n   Chloroquine's 353,000× pH-4.8 trap.",
        ],
        "#047857",
    )

    fig.suptitle("True 1:1 All-Atom RAB7A–C5orf51 Late-Endosome vs. PSD-95–GluN2B Sorting (Study 22 / NIH R01):\nIntact Endosomal Clearance (Left) vs. ΔC5orf51 / Rab7 cKO Synaptic Retention Surge (Right)",
                 fontsize=12.8, fontweight="bold", color="#0f172a", y=0.968)

    out_png = STUDIES / "study22_rab7a_c5orf51_endosomal_r01/figures/Fig7_WhiteBG_1to1_RAB7A_C5orf51_Endosome_vs_PSD95_Sorting.png"
    fig.savefig(out_png, dpi=350, facecolor="white")
    plt.close(fig)
    print(f"  Saved {out_png.name} ({out_png.stat().st_size/1024:.0f} KB)")


# ==============================================================================
# 3. STUDY 24: TLR4 Myddosome (3MOP + TIRAP + MYD88) x PIP2 Acidotic Sepsis
# ==============================================================================
def render_study24_tlr4_myddosome():
    print("[3/3] Rendering Study 24 Pure-White 1:1 TLR4 Myddosome x PIP2 Acidotic Sepsis...")
    tower = orient_long_axis_to_z(load_pdb_chain_heavy(STUDIES / "study24_tlr4_myddosome_pip2_sepsis/pdbs/3MOP_Human_MYD88_IRAK4_IRAK2_Myddosome_Tower.pdb"))
    tirap = load_pdb_chain_heavy(STUDIES / "study24_tlr4_myddosome_pip2_sepsis/pdbs/2Y92_Human_TIRAP_TIR_S180L.pdb")
    myd88 = load_pdb_chain_heavy(STUDIES / "study24_tlr4_myddosome_pip2_sepsis/pdbs/2Z5V_Human_MYD88_TIR_L265P.pdb")
    het_wt = rot3d_xz(load_pdb_chain_heavy(STUDIES / "study24_tlr4_myddosome_pip2_sepsis/pdbs/Boltz2_Human_TIRAP_WT_MYD88_WT_TIR_Heterodimer.pdb"), 18.0)
    het_lp = rot3d_xz(load_pdb_chain_heavy(STUDIES / "study24_tlr4_myddosome_pip2_sepsis/pdbs/Boltz2_Human_TIRAP_WT_MYD88_L265P_Oncogenic_Heterodimer.pdb"), -18.0)

    scene = GoodsellRayScene(xlim=(-24.0, 24.0), zlim=(-9.5, 22.5), px_nm=0.025)
    scene.add_allatom_planar_bilayer(-23.5, -1.0, z_top=2.2, thickness=4.4, y_depth=-1.8, seed=61)
    scene.add_allatom_planar_bilayer(1.0, 23.5, z_top=2.2, thickness=4.4, y_depth=-1.8, seed=62)
    # Dense PIP2 cluster on right (60 mM acidotic sepsis leaflet)
    add_pip2_head_accents(scene, np.arange(-20.0, -4.0, 3.5), z_leaf=2.25, hex_col="#f43f5e", seed=63)
    add_pip2_head_accents(scene, np.arange(3.0, 21.5, 1.3), z_leaf=2.25, hex_col="#e11d48", seed=64)

    # LEFT: Physiological 150 mM WT / TIRAP S180L regulated recruitment
    scene.add_molecule(het_wt, center_xz=(-10.8, 5.0), base_hex="#0d9488", y_depth=1.0)
    scene.add_molecule(tirap, center_xz=(-17.2, 4.4), base_hex="#14b8a6", y_depth=0.4)
    scene.add_molecule(myd88, center_xz=(-5.8, 5.2), base_hex="#3b82f6", y_depth=0.4)
    scene.add_molecule(tower, center_xz=(-10.0, 13.5), base_hex="#2563eb", y_depth=-0.4)
    scene.add_idr_allatom([(-16.5, 2.3), (-16.8, 3.8)], "#14b8a6", y_depth=1.2, seed=301)
    scene.add_idr_allatom([(-10.8, 2.3), (-10.8, 4.0)], "#0d9488", y_depth=1.2, seed=302)

    # RIGHT: 60 mM Acidotic Sepsis (-7.07 mV, 9.3x PIP2 surge) + MYD88 L265P super-oligomer
    scene.add_molecule(het_lp, center_xz=(11.8, 4.9), base_hex="#dc2626", y_depth=1.2)
    scene.add_molecule(het_lp, center_xz=(18.0, 4.9), base_hex="#e11d48", y_depth=0.8)
    scene.add_molecule(tower, center_xz=(12.2, 13.4), base_hex="#dc2626", y_depth=-0.2)
    scene.add_molecule(tower, center_xz=(19.2, 13.6), base_hex="#7c3aed", y_depth=-1.0)
    for ax_x, sd in [(9.6, 303), (12.6, 304), (16.4, 305), (19.6, 306)]:
        scene.add_idr_allatom([(ax_x, 2.3), (ax_x + 0.3, 4.1)], "#e11d48", y_depth=1.2, seed=sd)
    # Atorvastatin (-1e, emerald-gold) enriching +22%* inside Myddosome vs Eritoran (-2e, violet) repelled outward
    add_small_mol_clusters(scene, [(10.8, 8.2), (14.6, 9.6), (16.8, 7.8), (13.4, 11.4)], "#10b981", "#f59e0b", y_depth=3.5, seed=31)
    add_small_mol_clusters(scene, [(4.2, 11.5), (5.4, 12.8), (22.4, 17.5)], "#7c3aed", "#c4b5fd", y_depth=3.5, seed=32)

    img = scene.render_rgba()

    fig = plt.figure(figsize=(16.5, 9.3), dpi=350, facecolor="white")
    gs = GridSpec(1, 2, width_ratios=[2.45, 1.0], wspace=0.04, left=0.055, right=0.985, top=0.895, bottom=0.085)
    ax = fig.add_subplot(gs[0, 0])
    ax_leg = fig.add_subplot(gs[0, 1])

    ax.set_facecolor("white")
    paint_radial_glow(ax, -11.5, 6.2, 8.8, 4.2, "#0d9488", max_alpha=0.18)
    paint_radial_glow(ax, 14.5, 7.0, 10.6, 6.8, "#dc2626", max_alpha=0.25)
    ax.imshow(img, extent=[-24.0, 24.0, -9.5, 22.5], origin="lower", aspect="auto", zorder=2)
    ax.axvline(0.0, color="#0f172a", lw=2.2, ls="--", zorder=5)

    ax.text(-12.0, 21.0, "LEFT: 150 mM WT / S180L REGULATED MYDDOSOME\nMild −2.6 mV PIP2 Tether · Single 3MOP Tower (r = 0.62)",
            ha="center", va="center", fontsize=9.5, fontweight="bold", color="white",
            bbox=dict(boxstyle="round,pad=0.45", fc="#0f766e", ec="#0f172a", lw=1.3), zorder=8)
    ax.text(12.0, 21.0, "RIGHT: 60 mM ACIDOTIC SEPSIS + MYD88 L265P\n9.3× PIP2 Surge (−7.07 mV) · Pre-Organized Super-Oligomer",
            ha="center", va="center", fontsize=9.5, fontweight="bold", color="white",
            bbox=dict(boxstyle="round,pad=0.45", fc="#b91c1c", ec="#0f172a", lw=1.3), zorder=8)

    ax.annotate("TIRAP Polybasic Tether (2Y92)\nKill-Switch Inverts r: +0.77 -> −0.16\nS180L Stabilizes TIR & Opens DD-Rim",
                xy=(-17.2, 4.4), xytext=(-23.2, 13.8), fontsize=8.4, fontweight="bold", color="#065f46",
                bbox=dict(boxstyle="round,pad=0.32", fc="#ecfdf5", ec="#059669", lw=1.2),
                arrowprops=dict(arrowstyle="->", color="#059669", lw=1.6), zorder=9)
    ax.annotate("3MOP Helical Myddosome Tower\n6× MYD88 + 4× IRAK4 + 4× IRAK2\n11,534 Heavy Atoms at 1:1 Scale",
                xy=(-10.0, 13.5), xytext=(-22.8, -6.6), fontsize=8.6, fontweight="bold", color="#1e3a8a",
                bbox=dict(boxstyle="round,pad=0.34", fc="#eff6ff", ec="#2563eb", lw=1.2),
                arrowprops=dict(arrowstyle="->", color="#2563eb", lw=1.6), zorder=9)
    ax.annotate("MYD88 L265P (2Z5V) Lock\nCD-Loop −21.8%* · AA-Loop −23.8%**\nBoosts Recruitment Kp: 2.33 -> 3.81",
                xy=(11.8, 4.9), xytext=(1.2, -6.6), fontsize=8.6, fontweight="bold", color="#9f1239",
                bbox=dict(boxstyle="round,pad=0.34", fc="#fff1f2", ec="#e11d48", lw=1.2),
                arrowprops=dict(arrowstyle="->", color="#e11d48", lw=1.6), zorder=9)
    ax.annotate("Atorvastatin (−1e): +22%* Core\nEnrichment (Kp=1.22*, p=0.049*)\nvs Eritoran (−2e) Repelled (0.89)",
                xy=(14.6, 9.6), xytext=(0.9, 15.6), fontsize=8.4, fontweight="bold", color="#065f46",
                bbox=dict(boxstyle="round,pad=0.32", fc="#ecfdf5", ec="#059669", lw=1.2),
                arrowprops=dict(arrowstyle="->", color="#059669", lw=1.6), zorder=9)

    ax.plot([16.8, 21.8], [-6.8, -6.8], color="#0f172a", lw=2.8, zorder=9)
    ax.plot([16.8, 16.8], [-7.3, -6.3], color="#0f172a", lw=2.2, zorder=9)
    ax.plot([21.8, 21.8], [-7.3, -6.3], color="#0f172a", lw=2.2, zorder=9)
    ax.text(19.3, -5.8, "5 nm (50 Å)\n1:1 PDB Scale", ha="center", va="bottom", fontsize=8.6, fontweight="bold", color="#0f172a", zorder=9)

    ax.text(-12.0, -8.5, "EXTRACELLULAR / LPS-TRIGGERED PLASMA MEMBRANE", ha="center", fontsize=8.5, fontweight="bold", color="#475569")
    ax.text(12.0, -8.5, "ALL STRUCTURES RENDERED AT TRUE 1:1 ATOMIC SCALE", ha="center", fontsize=8.5, fontweight="bold", color="#475569")
    ax.set_xlabel("Macrophage Plasma Membrane Cross-Section x (nm; Full Width = 48 nm = 480 Å)", fontsize=10.4, fontweight="bold", color="#0f172a")
    ax.set_ylabel("Vertical Axis z Above POPC + PIP2 Bilayer (nm)", fontsize=10.4, fontweight="bold", color="#0f172a")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.tick_params(labelsize=9.5)

    draw_legend_card(
        ax_leg,
        "1:1 Myddosome Key (0.25 Å SSAO)",
        [
            ("#2563eb", "3MOP Helical Myddosome Tower", "14-subunit MYD88–IRAK4–IRAK2 DD"),
            ("#0d9488", "2Y92 TIRAP TIR (S180L)", "Polybasic PIP2 sorting adaptor"),
            ("#dc2626", "2Z5V MYD88 TIR (L265P)", "Pre-organized CD/AA-loop core"),
            ("#7c3aed", "Boltz-2 TIRAP–MYD88 Dimer", "72 WT vs 22 L265P interface pairs"),
            ("#e11d48", "Anionic PIP2 Inner Leaflet", "9.3× Donnan surge at 60 mM (-7.1 mV)"),
            ("#10b981", "Atorvastatin vs Eritoran", "+22%* enrichment vs -2e exclusion"),
        ],
        "Sim_P26 Kagan Myddosome Proofs:",
        [
            "1. Acidotic Sepsis 9.3× Surge:\n   60 mM sepsis deepens PIP2 Donnan\n   to −7.07 mV (triad r -> +0.89).",
            "2. Bidirectional MYD88 Genetics:\n   L265P boosts Kp=3.81; BB-loop R196C\n   abolishes assembly (Kp=1.03, r=0.13).",
            "3. Sepsis Drug Partitioning:\n   Atorvastatin enriches +22%* (p=0.049*)\n   while Dexamethasone decouples (r=0.18).",
        ],
        "#b91c1c",
    )

    fig.suptitle("True 1:1 All-Atom TLR4 Myddosome × PIP2 Membrane Assembly (Study 24 / Sim_P26):\nPhysiological 150 mM WT (Left) vs. 60 mM Acidotic Sepsis & MYD88 L265P Super-Oligomer (Right)",
                 fontsize=12.8, fontweight="bold", color="#0f172a", y=0.968)

    out_png = STUDIES / "study24_tlr4_myddosome_pip2_sepsis/figures/Fig7_WhiteBG_1to1_TLR4_Myddosome_PIP2_Acidotic_Sepsis.png"
    fig.savefig(out_png, dpi=350, facecolor="white")
    plt.close(fig)
    print(f"  Saved {out_png.name} ({out_png.stat().st_size/1024:.0f} KB)")


if __name__ == "__main__":
    render_study21_nav16_ais()
    render_study22_rab7a_sorting()
    render_study24_tlr4_myddosome()
    print("All 3 pure-white-background 1:1 nanodomain cover plates rendered cleanly!")
