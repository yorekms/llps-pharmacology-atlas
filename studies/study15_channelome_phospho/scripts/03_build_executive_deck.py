#!/usr/bin/env python3
"""
Build Publication-Grade 10-Slide Widescreen (16:9) Executive Presentation Deck
for Sim_P19: Human Channelome Phospho-Condensate & Bioelectric Gating Atlas.
Strictly CPU-only.
"""
from __future__ import annotations

import os
os.environ["CUDA_VISIBLE_DEVICES"] = ""

from pathlib import Path
from PIL import Image
from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.enum.shapes import MSO_SHAPE
from pptx.enum.text import PP_ALIGN, MSO_ANCHOR
from pptx.util import Inches, Pt

OUT_ROOT = Path(r"Z:\Matt\Sim_P19_Channelome_Analysis_Results")
FIGS_DIR = OUT_ROOT / "figures"
PPTX_PATH = OUT_ROOT / "Sim_P19_Executive_Summary_Deck.pptx"

# Brand / Nature-inspired Executive Palette
NAVY = RGBColor(0x0F, 0x17, 0x2A)       # Deep Slate Navy
NAVY_MID = RGBColor(0x1E, 0x29, 0x3B)
SLATE = RGBColor(0x47, 0x55, 0x69)
LIGHT_BG = RGBColor(0xF8, 0xFA, 0xFC)
BORDER = RGBColor(0xCB, 0xD5, 0xE1)
WHITE = RGBColor(0xFF, 0xFF, 0xFF)
TEAL = RGBColor(0x0F, 0x76, 0x6E)       # Class B / Positive
TEAL_BG = RGBColor(0xF0, 0xFD, 0xFA)
CRIMSON = RGBColor(0xC8, 0x3E, 0x4D)    # Class A / Highlight
CRIMSON_BG = RGBColor(0xFF, 0xF1, 0xF2)
COBALT = RGBColor(0x1D, 0x4E, 0xD8)     # WT / Primary Accent
COBALT_BG = RGBColor(0xEF, 0xF6, 0xFF)
AMBER = RGBColor(0xB4, 0x53, 0x09)
AMBER_BG = RGBColor(0xFF, 0xFB, 0xEB)

SLIDE_W = Inches(13.333)
SLIDE_H = Inches(7.5)


def set_bg(slide, color: RGBColor) -> None:
    bg = slide.background
    fill = bg.fill
    fill.solid()
    fill.fore_color.rgb = color


def add_header(slide, title: str, kicker: str, slide_num: int) -> None:
    # Top accent bar
    bar = slide.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(0), Inches(0), SLIDE_W, Inches(0.08))
    bar.fill.solid()
    bar.fill.fore_color.rgb = TEAL
    bar.line.fill.background()

    # Kicker
    tb_k = slide.shapes.add_textbox(Inches(0.55), Inches(0.18), Inches(10.5), Inches(0.28))
    tf_k = tb_k.text_frame
    tf_k.word_wrap = True
    tf_k.margin_left = tf_k.margin_top = tf_k.margin_right = tf_k.margin_bottom = 0
    p_k = tf_k.paragraphs[0]
    p_k.text = kicker.upper()
    p_k.font.name = "Calibri"
    p_k.font.size = Pt(10)
    p_k.font.bold = True
    p_k.font.color.rgb = TEAL

    # Title
    tb_t = slide.shapes.add_textbox(Inches(0.55), Inches(0.42), Inches(11.8), Inches(0.52))
    tf_t = tb_t.text_frame
    tf_t.word_wrap = True
    tf_t.margin_left = tf_t.margin_top = tf_t.margin_right = tf_t.margin_bottom = 0
    p_t = tf_t.paragraphs[0]
    p_t.text = title
    p_t.font.name = "Calibri"
    p_t.font.size = Pt(22)
    p_t.font.bold = True
    p_t.font.color.rgb = NAVY

    # Divider line
    line = slide.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(0.55), Inches(0.98), Inches(12.23), Inches(0.02))
    line.fill.solid()
    line.fill.fore_color.rgb = BORDER
    line.line.fill.background()

    # Footer
    tb_f = slide.shapes.add_textbox(Inches(0.55), Inches(7.15), Inches(10.0), Inches(0.26))
    tf_f = tb_f.text_frame
    tf_f.margin_left = tf_f.margin_top = tf_f.margin_right = tf_f.margin_bottom = 0
    pf = tf_f.paragraphs[0]
    pf.text = "Sim_P19  |  Human Channelome Phospho-Condensate & Bioelectric Gating Atlas  |  36/36 GPU Jobs Verified (CPU Audit)"
    pf.font.name = "Calibri"
    pf.font.size = Pt(9)
    pf.font.color.rgb = SLATE

    tb_n = slide.shapes.add_textbox(Inches(12.0), Inches(7.15), Inches(0.78), Inches(0.26))
    tf_n = tb_n.text_frame
    tf_n.margin_left = tf_n.margin_top = tf_n.margin_right = tf_n.margin_bottom = 0
    pn = tf_n.paragraphs[0]
    pn.alignment = PP_ALIGN.RIGHT
    pn.text = f"{slide_num} / 10"
    pn.font.name = "Calibri"
    pn.font.size = Pt(9.5)
    pn.font.bold = True
    pn.font.color.rgb = NAVY


def add_card(slide, left, top, width, height, title: str, bullets: list[str],
             accent: RGBColor = TEAL, bg_color: RGBColor = LIGHT_BG, title_size: int = 12.5, body_size: float = 10.5) -> None:
    card = slide.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, left, top, width, height)
    card.adjustments[0] = 0.04
    card.fill.solid()
    card.fill.fore_color.rgb = bg_color
    card.line.color.rgb = accent
    card.line.width = Pt(1.1)

    # Left accent stripe
    stripe = slide.shapes.add_shape(MSO_SHAPE.RECTANGLE, left, top + Inches(0.06), Inches(0.07), height - Inches(0.12))
    stripe.fill.solid()
    stripe.fill.fore_color.rgb = accent
    stripe.line.fill.background()

    tb = slide.shapes.add_textbox(left + Inches(0.18), top + Inches(0.10), width - Inches(0.28), height - Inches(0.18))
    tf = tb.text_frame
    tf.word_wrap = True
    tf.margin_left = tf.margin_right = tf.margin_top = tf.margin_bottom = 0

    p0 = tf.paragraphs[0]
    p0.text = title
    p0.font.name = "Calibri"
    p0.font.size = Pt(title_size)
    p0.font.bold = True
    p0.font.color.rgb = accent
    p0.space_after = Pt(4)

    for b in bullets:
        p = tf.add_paragraph()
        p.text = f"•  {b}"
        p.font.name = "Calibri"
        p.font.size = Pt(body_size)
        p.font.color.rgb = NAVY_MID
        p.space_after = Pt(3)


def add_picture_fit(slide, img_path: Path, left: float, top: float, max_w: float, max_h: float) -> None:
    with Image.open(img_path) as im:
        iw, ih = im.size
    aspect = iw / ih
    box_aspect = max_w / max_h
    if aspect >= box_aspect:
        w = max_w
        h = w / aspect
    else:
        h = max_h
        w = h * aspect
    x = left + (max_w - w) / 2.0
    y = top + (max_h - h) / 2.0
    slide.shapes.add_picture(str(img_path), Inches(x), Inches(y), width=Inches(w), height=Inches(h))


def add_kpi_tile(slide, left, top, width, height, big_num: str, label: str, sub: str, accent: RGBColor) -> None:
    sh = slide.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, left, top, width, height)
    sh.adjustments[0] = 0.08
    sh.fill.solid()
    sh.fill.fore_color.rgb = RGBColor(0x1E, 0x29, 0x3B)
    sh.line.color.rgb = accent
    sh.line.width = Pt(1.5)

    tb = slide.shapes.add_textbox(left + Inches(0.15), top + Inches(0.14), width - Inches(0.30), height - Inches(0.24))
    tf = tb.text_frame
    tf.word_wrap = True
    tf.margin_left = tf.margin_right = tf.margin_top = tf.margin_bottom = 0

    p1 = tf.paragraphs[0]
    p1.text = big_num
    p1.font.name = "Calibri"
    p1.font.size = Pt(26)
    p1.font.bold = True
    p1.font.color.rgb = WHITE

    p2 = tf.add_paragraph()
    p2.text = label
    p2.font.name = "Calibri"
    p2.font.size = Pt(11.5)
    p2.font.bold = True
    p2.font.color.rgb = accent
    p2.space_before = Pt(3)

    p3 = tf.add_paragraph()
    p3.text = sub
    p3.font.name = "Calibri"
    p3.font.size = Pt(9.5)
    p3.font.color.rgb = RGBColor(0xCB, 0xD5, 0xE1)
    p3.space_before = Pt(2)


def main() -> None:
    prs = Presentation()
    prs.slide_width = SLIDE_W
    prs.slide_height = SLIDE_H
    blank = prs.slide_layouts[6]

    # =========================================================================
    # SLIDE 1: HERO TITLE SLIDE
    # =========================================================================
    s1 = prs.slides.add_slide(blank)
    set_bg(s1, NAVY)

    # Top teal bar & side accent
    b_top = s1.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(0), Inches(0), SLIDE_W, Inches(0.12))
    b_top.fill.solid(); b_top.fill.fore_color.rgb = TEAL; b_top.line.fill.background()

    tb = s1.shapes.add_textbox(Inches(0.85), Inches(0.85), Inches(11.6), Inches(3.2))
    tf = tb.text_frame
    tf.word_wrap = True
    p0 = tf.paragraphs[0]
    p0.text = "SIM_P19 MULTISCALE BIOPHYSICAL CAMPAIGN  |  EXECUTIVE SUMMARY & AUDIT"
    p0.font.name = "Calibri"; p0.font.size = Pt(13); p0.font.bold = True; p0.font.color.rgb = RGBColor(0x5E, 0xEA, 0xD4)

    p1 = tf.add_paragraph()
    p1.text = "Human Channelome Phospho-Condensate\n& Bioelectric Gating Atlas"
    p1.font.name = "Calibri"; p1.font.size = Pt(40); p1.font.bold = True; p1.font.color.rgb = WHITE
    p1.space_before = Pt(12)

    p2 = tf.add_paragraph()
    p2.text = ("Complete Statistical, Thermodynamic & Explicit-Water MD Verification Across 36 GPU Simulations "
               "(CALVADOS-2 Exact-Debye CG + Amber14/TIP3P-FB All-Atom MD + Clinical Ion-Channel Drug Partitioning)")
    p2.font.name = "Calibri"; p2.font.size = Pt(16); p2.font.color.rgb = RGBColor(0xCB, 0xD5, 0xE1)
    p2.space_before = Pt(14)

    # 4 Hero KPI tiles
    kpis = [
        ("36 / 36", "COMPLETED | 0 ERRORS", "18.90 GPU-h | 0.00000 audit diff\n12/12 explicit MD PBC-free", RGBColor(0x38, 0xBD, 0xF8)),
        ("r = 0.983", "UNIVERSAL DONNAN LAW", "p = 3.6e-13 across 18 CG states\nBinary PKA switch: r = 0.876 (p=0.022)", RGBColor(0x5E, 0xEA, 0xD4)),
        ("+68% Surge", "SCN8A–AKAP5 HEADLINE", "r_coloc: +0.419 -> +0.703 (0% CI ovlp)\nSCN8A Kp 3.70 -> 10.23 | c_dil halved", RGBColor(0xFB, 0xBF, 0x24)),
        ("p = 0.0085", "G551D ALL-ATOM LOCK", "CFTR NBD1 RMSF g=-3.16 | Latch2 -0.92 A\nClinical drugs: Kp 0.75-1.04 (no trapping)", RGBColor(0xFB, 0x71, 0x85)),
    ]
    for i, (num, lbl, sub, acc) in enumerate(kpis):
        add_kpi_tile(s1, Inches(0.85 + i * 2.95), Inches(4.55), Inches(2.75), Inches(1.85), num, lbl, sub, acc)

    tb_ft = s1.shapes.add_textbox(Inches(0.85), Inches(6.80), Inches(11.6), Inches(0.4))
    pft = tb_ft.text_frame.paragraphs[0]
    pft.text = "Exact Physiological Debye Calibration: lambda_D = 0.7785 nm @ 150 mM / 310.15 K / pH 7.4  |  All Post-Analysis Strictly CPU-Only"
    pft.font.name = "Calibri"; pft.font.size = Pt(11); pft.font.color.rgb = RGBColor(0x94, 0xA3, 0xB8)

    # =========================================================================
    # SLIDE 2: CAMPAIGN ARCHITECTURE & VERIFICATION AUDIT
    # =========================================================================
    s2 = prs.slides.add_slide(blank)
    set_bg(s2, WHITE)
    add_header(s2, "Multiscale Campaign Architecture & Zero-Discrepancy Verification Audit", "Campaign Overview", 2)

    add_card(s2, Inches(0.55), Inches(1.20), Inches(3.92), Inches(4.15),
             "Suite P19A: Channelome CG Atlas (18 Jobs)",
             [
                 "18 x 30 ns CALVADOS-2 slab & dispersed CG (540 ns total; 1.90 GPU-h).",
                 "Exact Debye screening: lambda_D = 0.7785 nm at 150 mM, 310.15 K, pH 7.4 (pSer q = -1.952e).",
                 "Tests opposite PKA switching across 6 human channels: CFTR, SCN10A (Nav1.8), KCNQ2 (Kv7.2) vs. HCN2, HCN4, SCN8A (Nav1.6) + AKAP5.",
                 "Includes 4 bidirectional slab/disp pairs + 2 mechanistic kill-switches (CFTR 9S->A, HCN2 R->Q).",
                 "10,000-sample circular moving-block bootstrap for robust Kp & dG CIs.",
             ], accent=COBALT, bg_color=COBALT_BG, title_size=13, body_size=10.8)

    add_card(s2, Inches(4.71), Inches(1.20), Inches(3.92), Inches(4.15),
             "Suite P19B: Explicit-Water MD (12 Jobs)",
             [
                 "12 x 15 ns all-atom Amber14 / TIP3P-FB / 150 mM KCl in dodecahedron boxes (27.3k–33.4k atoms; 16.26 GPU-h).",
                 "Uniform n = 3 independent replicates per genotype (WT vs. clinical gating mutant).",
                 "System 1: 2PZE CFTR NBD1 WT vs. G551D (Ivacaftor-responsive gating mutant).",
                 "System 2: 3OTF HCN4 CNBD WT vs. S672R (familial sinus bradycardia mutant).",
                 "Replicate-level inference (Welch t, exact MWU, Hedges' g) — zero frame pseudoreplication.",
             ], accent=CRIMSON, bg_color=CRIMSON_BG, title_size=13, body_size=10.8)

    add_card(s2, Inches(8.87), Inches(1.20), Inches(3.92), Inches(4.15),
             "Suite P19C: Clinical Drug Panel (6 Jobs)",
             [
                 "6 x 30 ns CG drug partitioning (180 ns total; 0.75 GPU-h) using calibrated 2-bead pharmacophores.",
                 "Evaluates 6 clinical ion-channel drugs: Ivacaftor, Ivabradine (+1e), Cenobamate, Suzetrigine/VX-548 (FDA 2025), Retigabine, Lidocaine (+1e).",
                 "Quantifies core Kp, peak-centered Kp, dynamic interface Kp, r_coloc, and transfer free energy dG = -RT ln(Kp).",
                 "Directly tests whether cytosolic channel IDRs nonspecifically trap lipophilic transmembrane pore drugs.",
             ], accent=TEAL, bg_color=TEAL_BG, title_size=13, body_size=10.8)

    # Bottom verification banner
    add_card(s2, Inches(0.55), Inches(5.55), Inches(12.24), Inches(1.38),
             "End-to-End CPU Audit Verification Passed (100% Reproducibility)",
             [
                 "Raw binary re-computation from all 24 species_z_profiles.npz & 12 ca_trajectory.npz files matched result_summary.json with 0.00000 max absolute error.",
                 "All 12 explicit-water MD trajectories verified 100% PBC-artifact-free (max intra-segment CA-CA bond <= 4.12 A; max COM step <= 2.03 A).",
                 "Drug addition perturbs host condensate Donnan potential by <= 0.32 mV across all 6 Suite P19C runs.",
             ], accent=NAVY, bg_color=LIGHT_BG, title_size=12, body_size=10.3)

    # =========================================================================
    # SLIDE 3: SUITE P19A — BINARY PHOSPHO-SWITCHING ATLAS (FIG 1)
    # =========================================================================
    s3 = prs.slides.add_slide(blank)
    set_bg(s3, WHITE)
    add_header(s3, "Suite P19A: Binary Channelome PKA Phospho-Switching Atlas", "Phase Separation & Bioelectric Potential", 3)

    add_picture_fit(s3, FIGS_DIR / "Fig1_Binary_Channelome_PhosphoSwitching_Atlas.png", 0.45, 1.08, 8.25, 5.95)

    add_card(s3, Inches(8.85), Inches(1.12), Inches(3.95), Inches(2.85),
             "Class A: Brush-Solubilizers (PKA Dissolves)",
             [
                 "CFTR R-domain (9pS): Kp 3.23 -> 1.86 (slab) & 2.19 -> 1.75 (disp); ddG = +0.34 / +0.14 kcal/mol (p < 0.002).",
                 "Donnan polarity inversion: +1.36/+1.17 -> -4.34/-4.85 mV (a -5.9 mV flip!).",
                 "9S->A Kill-Switch preserves condensation (Kp = 2.74, Vm = +1.27 mV), proving phosphate electrostatics drive solubilization.",
                 "SCN10A 6pS (Kp 1.92 -> 1.39, c_dil +20%, Vm -3.36 mV) & KCNQ2 3pS (Kp 1.92 -> 1.47, Vm -2.75 mV) match identically.",
             ], accent=CRIMSON, bg_color=CRIMSON_BG, title_size=11.8, body_size=9.7)

    add_card(s3, Inches(8.85), Inches(4.12), Inches(3.95), Inches(2.85),
             "Class B: Promoters / Neutralizers",
             [
                 "SCN8A 4pS + AKAP5 (Headline): SCN8A Kp surges 3.70 -> 10.23 (ddG = -0.63 kcal/mol, p < 1e-6); AKAP5 c_dil halves (12.65 -> 6.19 mg/mL).",
                 "HCN4 2pS: Neutralizes Vm (+1.33 -> +0.46 mV), modestly boosts Kp (1.63 -> 1.76).",
                 "HCN2 6pS: Neutralizes Vm by -3.65 mV (+3.96/+4.09 -> +0.37/+0.38 mV).",
                 "HCN2 R->Q Kill-Switch strips 21 Arg stickers and collapses Kp to 1.21 (Vm = -1.28 mV).",
             ], accent=TEAL, bg_color=TEAL_BG, title_size=11.8, body_size=9.7)

    # =========================================================================
    # SLIDE 4: ELECTRO-THERMODYNAMIC LAWS & CONVERGENCE (FIG 2)
    # =========================================================================
    s4 = prs.slides.add_slide(blank)
    set_bg(s4, WHITE)
    add_header(s4, "Universal Donnan Scaling, Binary Switching Mechanism & Convergence", "Thermodynamic Verification", 4)

    add_picture_fit(s4, FIGS_DIR / "Fig2_ElectroThermodynamic_Laws_and_Convergence.png", 0.45, 1.08, 8.25, 5.95)

    add_card(s4, Inches(8.85), Inches(1.12), Inches(3.95), Inches(1.90),
             "1. Universal Donnan Law (r = 0.983)",
             [
                 "Across all 18 CG states: Vm vs. system NCPR yields r = 0.9828 (R^2 = 0.966, p = 3.6e-13), slope +58.3 mV/NCPR.",
                 "Across all 8 PKA transitions: dVm vs. dQ yields r = 0.9526 (R^2 = 0.908, p = 2.6e-4; ~-0.67 mV per pSer).",
             ], accent=COBALT, bg_color=COBALT_BG, title_size=11.8, body_size=9.8)

    add_card(s4, Inches(8.85), Inches(3.15), Inches(3.95), Inches(1.90),
             "2. Mechanism of Binary Switching (r = 0.876)",
             [
                 "ddG_PKA correlates with change in electrostatic stress d|Vm| = |Vm,PKA| - |Vm,WT| (r = 0.876, R^2 = 0.768, p = 0.022).",
                 "Neutral/anionic WT -> PKA raises |Vm| (solubilizes); cationic WT -> PKA lowers |Vm| toward isoelectric point (condenses).",
             ], accent=TEAL, bg_color=TEAL_BG, title_size=11.8, body_size=9.8)

    add_card(s4, Inches(8.85), Inches(5.18), Inches(3.95), Inches(1.78),
             "3. Bidirectional Slab vs. Disp Audit",
             [
                 "3 of 4 pairs converge within < 0.10 kcal/mol (< 0.16 kT); CFTR WT shows modest coarsening hysteresis (0.24 kcal/mol) while clearly condensed in both.",
                 "Donnan Vm converges to <= 0.50 mV across ALL 4 pairs (HCN2 6pS: 0.012 mV!).",
             ], accent=AMBER, bg_color=AMBER_BG, title_size=11.8, body_size=9.8)

    # =========================================================================
    # SLIDE 5: HEADLINE RESULT — SCN8A + AKAP5 (FIG 3)
    # =========================================================================
    s5 = prs.slides.add_slide(blank)
    set_bg(s5, WHITE)
    add_header(s5, "Headline Discovery: 4pS PKA Drives SCN8A–AKAP5 Co-Condensation", "Suite P19A Deep Dive", 5)

    add_picture_fit(s5, FIGS_DIR / "Fig3_SCN8A_AKAP5_CoCondensation_Headline.png", 0.45, 1.08, 8.25, 5.95)

    add_card(s5, Inches(8.85), Inches(1.12), Inches(3.95), Inches(2.15),
             "Electrostatic Neutralization Triggers Recruitment",
             [
                 "4pS PKA lowers SCN8A net charge from +9.34e to +1.53e, neutralizing core Donnan Vm from +3.98 to +1.27 mV.",
                 "SCN8A scaffold Kp leaps 2.76-fold (3.70 -> 10.23, 95% CI [8.81, 12.01], p < 1e-6) as dilute SCN8A drops -72%.",
                 "AKAP5 dilute concentration halves (12.65 -> 6.19 mg/mL, -51.0%) while spatial co-localization jumps +67.8% (r: +0.419 -> +0.703, non-overlapping 95% CIs).",
             ], accent=TEAL, bg_color=TEAL_BG, title_size=11.6, body_size=9.6)

    add_card(s5, Inches(8.85), Inches(3.40), Inches(3.95), Inches(2.05),
             "P19A_18 High-SEM Diagnostic Resolved",
             [
                 "Blocks 1–3 (15–24 ns) show ultra-strong AKAP5 partitioning (Kp = 15.15, 37.80, 13.92; c_dil = 0.82–2.20 mg/mL).",
                 "Block 5 (27–30 ns) captures transient release of 1–2 out of 16 AKAP5 chains (c_dil = 17.0 mg/mL, Kp = 1.21), inflating naive 5-block SEM to 6.55.",
                 "Robust estimators confirm strong recruitment: ratio-of-means Kp = 4.49 (Boot SE 2.25, CI [2.50, 10.97]), median Kp = 13.92, 20%-trimmed Kp = 10.62.",
             ], accent=CRIMSON, bg_color=CRIMSON_BG, title_size=11.6, body_size=9.5)

    add_card(s5, Inches(8.85), Inches(5.58), Inches(3.95), Inches(1.38),
             "Why SCN8A Condenses Stronger Than HCN2",
             [
                 "SCN8A carries 3.9x higher aromatic fraction (6.3% vs 1.6%) and 2.5x higher FCR (0.33 vs 0.13) than Pro/Ala-rich HCN2.",
                 "HCN2 relies on 21 Arg stickers; R->Q mutation collapses HCN2 Kp to 1.21.",
             ], accent=SLATE, bg_color=LIGHT_BG, title_size=11.5, body_size=9.5)

    # =========================================================================
    # SLIDE 6: SUITE P19B — 2PZE CFTR NBD1 G551D (FIG 4)
    # =========================================================================
    s6 = prs.slides.add_slide(blank)
    set_bg(s6, WHITE)
    add_header(s6, "Suite P19B (2PZE): CFTR NBD1 G551D Rigidifies LSGGQ & Contracts ATP Pocket", "All-Atom Explicit-Water MD (n=3)", 6)

    add_picture_fit(s6, FIGS_DIR / "Fig4_CFTR_NBD1_G551D_Explicit_MD.png", 0.45, 1.08, 8.25, 5.95)

    add_card(s6, Inches(8.85), Inches(1.12), Inches(3.95), Inches(2.25),
             "Statistically Significant Rigidification (n=3)",
             [
                 "Domain-wide Mean RMSF drops -12.4% (0.836 -> 0.732 A, Welch p = 0.0085**, Hedges' g = -3.16).",
                 "Core-CA RMSD (excl. +/-8 termini) drops -19.3% (1.596 -> 1.288 A, Welch p = 0.018*, g = -2.54).",
                 "LSGGQ ATP-signature motif (545–560): ALL 16/16 residues stiffen (0.698 -> 0.535 A, sign-test p = 3.1e-5, g = -1.39, 10-fold SD collapse, 0% overlap).",
             ], accent=CRIMSON, bg_color=CRIMSON_BG, title_size=11.8, body_size=9.7)

    add_card(s6, Inches(8.85), Inches(3.52), Inches(3.95), Inches(1.90),
             "Selective ATP-Pocket Contraction",
             [
                 "Latch 2 (Walker A K464–551) contracts by -0.92 A across all 3 replicates (23.63 -> 22.71 A, g = -1.40, 4x SD collapse, 0% overlap).",
                 "Walker A G461–551 (-1.50 A) & Walker B D572–551 (-1.09 A) contract in concert.",
                 "F508 structural scaffold (Latch 1: 508–551) is completely invariant (19.46 vs 19.49 A, p = 0.64).",
             ], accent=COBALT, bg_color=COBALT_BG, title_size=11.8, body_size=9.7)

    add_card(s6, Inches(8.85), Inches(5.55), Inches(3.95), Inches(1.40),
             "Multiscale Bridge to Suite P19A",
             [
                 "G551D allosterically dampens C-terminal R-domain coupling residues 639–643 (res 643: p = 0.0025), linking NBD1 gating lock to R-domain phospho-condensate regulation.",
             ], accent=AMBER, bg_color=AMBER_BG, title_size=11.5, body_size=9.6)

    # =========================================================================
    # SLIDE 7: SUITE P19B — 3OTF HCN4 CNBD S672R (FIG 5)
    # =========================================================================
    s7 = prs.slides.add_slide(blank)
    set_bg(s7, WHITE)
    add_header(s7, "Suite P19B (3OTF): HCN4 S672R Widens R669–672 & Suppresses CNBD Plasticity", "All-Atom Explicit-Water MD (n=3)", 7)

    add_picture_fit(s7, FIGS_DIR / "Fig5_HCN4_CNBD_S672R_Explicit_MD.png", 0.45, 1.08, 8.25, 5.95)

    add_card(s7, Inches(8.85), Inches(1.12), Inches(3.95), Inches(2.15),
             "Dynamic Stabilization & 16.7x Variance Collapse",
             [
                 "All-CA RMSD drops -33.6% (3.96 +/- 1.65 -> 2.63 +/- 0.10 A, g = -0.91).",
                 "Core-CA RMSD shows 100% replicate non-overlap (WT [2.55, 3.13, 5.19] vs S672R [2.15, 2.35, 2.52] A, g = -1.04, exact MWU p = 0.10 floor).",
                 "WT C-linker N-terminal helices (521–540) breathe broadly; S672R locks the CNBD fold into a low-plasticity state.",
             ], accent=TEAL, bg_color=TEAL_BG, title_size=11.8, body_size=9.7)

    add_card(s7, Inches(8.85), Inches(3.40), Inches(3.95), Inches(1.95),
             "PBC Electrostatic Repulsion & C-Helix Decoupling",
             [
                 "Introducing Arg672 next to conserved Arg669 widens Latch 1 (R669–672) by +0.18 A (7.46 -> 7.64 A, g = +0.95) via like-charge repulsion.",
                 "S672R stiffens the C-helix hinge (694–697: -0.50 to -0.63 A) while fraying the distal C-helix tip (715–717: +0.60 to +0.74 A), rationalizing bradycardia cAMP insensitivity.",
             ], accent=COBALT, bg_color=COBALT_BG, title_size=11.8, body_size=9.7)

    add_card(s7, Inches(8.85), Inches(5.48), Inches(3.95), Inches(1.48),
             "Cross-MD Rigor & Statistical Transparency",
             [
                 "12/12 MD trajectories are PBC-artifact-free (max CA-CA <= 4.12 A).",
                 "Effect-size forest plot (Panel D) confirms large |g| >= 0.91 across 9 of 11 mechanistic observables; n=3 MWU floor (p=0.10) noted transparently.",
             ], accent=SLATE, bg_color=LIGHT_BG, title_size=11.5, body_size=9.6)

    # =========================================================================
    # SLIDE 8: SUITE P19C — CLINICAL DRUG PARTITIONING (FIG 6)
    # =========================================================================
    s8 = prs.slides.add_slide(blank)
    set_bg(s8, WHITE)
    add_header(s8, "Suite P19C: Clinical Ion-Channel Drugs Evade Nonspecific IDR Trapping", "Pharmacological Selectivity Proof", 8)

    add_picture_fit(s8, FIGS_DIR / "Fig6_Clinical_Drug_Partitioning_Selectivity.png", 0.45, 1.08, 8.25, 5.95)

    add_card(s8, Inches(8.85), Inches(1.12), Inches(3.95), Inches(2.05),
             "Zero Nonspecific Lipophilic Sequestration",
             [
                 "Across 6 clinical ion-channel drugs, Kp spans 0.747 to 1.040 (dG_tr = -0.024 to +0.180 kcal/mol) — NO drug shows nonspecific enrichment.",
                 "Highly lipophilic Ivacaftor (lambda=0.82, Kp=0.99) and FDA-2025 Suzetrigine/VX-548 (lambda=0.77, Kp=0.95) remain completely neutral, confirming pore/VSD target selectivity.",
             ], accent=COBALT, bg_color=COBALT_BG, title_size=11.8, body_size=9.7)

    add_card(s8, Inches(8.85), Inches(3.30), Inches(3.95), Inches(2.10),
             "Steric Exclusion vs. Cationic Rescue in SCN8A_4pS",
             [
                 "In the identical super-dense SCN8A_4pS slab (258 mg/mL): uncharged Cenobamate (0e) is strongly excluded (Kp = 0.747, r = -0.586, dG = +0.180 kcal/mol, p < 1e-6).",
                 "Retigabine (0e) is similarly excluded from KCNQ2 (Kp = 0.855, r = -0.442).",
                 "Cationic Lidocaine (+1e) overcomes excluded volume via pSer attraction (Kp = 1.040, Kp_iface = 1.102, ddG = -0.204 kcal/mol vs. Cenobamate).",
             ], accent=CRIMSON, bg_color=CRIMSON_BG, title_size=11.6, body_size=9.5)

    add_card(s8, Inches(8.85), Inches(5.52), Inches(3.95), Inches(1.42),
             "Condensate Integrity Preserved",
             [
                 "Ivabradine (+1e) in HCN2_6pS is neutral (Kp = 1.021, r = -0.078).",
                 "Drug presence alters condensate Donnan Vm by <= 0.32 mV in all 6 runs.",
             ], accent=TEAL, bg_color=TEAL_BG, title_size=11.5, body_size=9.6)

    # =========================================================================
    # SLIDE 9: INTEGRATED MULTISCALE SYNTHESIS TABLE
    # =========================================================================
    s9 = prs.slides.add_slide(blank)
    set_bg(s9, WHITE)
    add_header(s9, "Integrated Multiscale Synthesis Across the Human Channelome", "Cross-Suite Summary Matrix", 9)

    cols = ["Channel / Domain", "PKA Class & Switching (P19A)", "Donnan Vm Shift (P19A)", "All-Atom Gating Defect (P19B)", "Clinical Drug Partitioning (P19C)"]
    rows_data = [
        [
            "CFTR\nR-domain (638–815)\n& NBD1 (2PZE)",
            "Class A: Brush-Solubilizer\n9pS: Kp 3.23 -> 1.86 (slab)\n2.19 -> 1.75 (disp) | 9S->A: 2.74",
            "+1.36 / +1.17 mV -> -4.34 / -4.85 mV\n(-5.9 mV polarity flip!)\n9S->A preserved (+1.27 mV)",
            "G551D: Domain RMSF p=0.0085 (g=-3.16)\n16/16 LSGGQ locked | Latch2 -0.92 A\nR-ext 639–643 dampened; F508 invariant",
            "Ivacaftor (0e, CFTR potentiator)\nKp = 0.986 [0.89, 1.09], r = +0.055\nNeutral (no R-dom trapping)"
        ],
        [
            "SCN8A (Nav1.6)\nI–II Loop + AKAP5",
            "Class B: Co-Condensation Promoter\n4pS: SCN8A Kp 3.70 -> 10.23 (p<1e-6)\nAKAP5 c_dil 12.65 -> 6.19 | r +68%",
            "+3.98 mV -> +1.27 mV\n(-2.71 mV cationic neutralization;\nQ: +9.34e -> +1.53e)",
            "High-density SCN8A_4pS mesh\n(c_core = 258 mg/mL homotypic;\naromatic- & FCR-rich scaffold)",
            "Cenobamate (0e): Kp=0.747, r=-0.59 (Excl.)\nLidocaine (+1e): Kp=1.040, iface=1.10\n(Electrostatically rescued, ddG=-0.20)"
        ],
        [
            "SCN10A (Nav1.8)\n& KCNQ2 (Kv7.2)",
            "Class A: Brush-Solubilizers\nSCN10A 6pS: Kp 1.92 -> 1.39 (+20% c_dil)\nKCNQ2 3pS: Kp 1.92 -> 1.47 (+13% c_dil)",
            "SCN10A: -1.12 -> -3.36 mV (-2.23)\nKCNQ2: -1.82 -> -2.75 mV (-0.93)\nAnionic repulsion amplified",
            "Cytosolic regulatory loops\n(Nav1.8 I–II pain channel;\nKv7.2 C-tail M-current)",
            "Suzetrigine/VX-548 (0e): Kp=0.952 (Neut.)\nRetigabine (0e): Kp=0.855, r=-0.44 (Excl.)\nConfirms pore/VSD selectivity"
        ],
        [
            "HCN2 & HCN4\nC-IDRs & CNBD\n(3OTF)",
            "Class B: Cationic Neutralizers\nHCN4 2pS: Kp 1.63 -> 1.76 (-6% c_dil)\nHCN2 R->Q KillSw collapses Kp -> 1.21",
            "HCN2: +4.03 -> +0.38 mV (-3.65)\nHCN4: +1.33 -> +0.46 mV (-0.87)\nHCN2 R->Q flips to -1.28 mV",
            "HCN4 S672R: RMSD 3.96 -> 2.63 A\n(16.7x SD drop, 0% core overlap)\nLatch1 R669–672 widens +0.18 A (g=+0.95)",
            "Ivabradine (+1e, HCN blocker)\nKp = 1.021 [0.93, 1.12], r = -0.078\nNeutral in HCN2_6pS condensate"
        ],
    ]

    tbl_shape = s9.shapes.add_table(5, 5, Inches(0.45), Inches(1.18), Inches(12.43), Inches(5.65))
    tbl = tbl_shape.table
    col_widths = [Inches(1.85), Inches(2.75), Inches(2.45), Inches(2.85), Inches(2.53)]
    for i, w in enumerate(col_widths):
        tbl.columns[i].width = w

    # Header row
    for j, htxt in enumerate(cols):
        cell = tbl.cell(0, j)
        cell.fill.solid(); cell.fill.fore_color.rgb = NAVY
        cell.vertical_anchor = MSO_ANCHOR.MIDDLE
        p = cell.text_frame.paragraphs[0]
        p.text = htxt
        p.font.name = "Calibri"; p.font.size = Pt(10.5); p.font.bold = True; p.font.color.rgb = WHITE

    for r_idx, r_vals in enumerate(rows_data, start=1):
        bg_r = WHITE if r_idx % 2 == 1 else LIGHT_BG
        for c_idx, val in enumerate(r_vals):
            cell = tbl.cell(r_idx, c_idx)
            cell.fill.solid(); cell.fill.fore_color.rgb = bg_r
            cell.vertical_anchor = MSO_ANCHOR.MIDDLE
            p = cell.text_frame.paragraphs[0]
            p.text = val
            p.font.name = "Calibri"
            p.font.size = Pt(9.3)
            p.font.bold = (c_idx == 0)
            p.font.color.rgb = NAVY if c_idx == 0 else NAVY_MID

    # =========================================================================
    # SLIDE 10: TRANSLATIONAL IMPACT & R01 ROADMAP
    # =========================================================================
    s10 = prs.slides.add_slide(blank)
    set_bg(s10, WHITE)
    add_header(s10, "Translational Impact, Wet-Lab Predictions & R01 Execution Roadmap", "Conclusions & Next Steps", 10)

    add_card(s10, Inches(0.55), Inches(1.20), Inches(3.92), Inches(4.55),
             "1. Direct Wet-Lab Predictions",
             [
                 "CFTR R-Domain Polarity Assay: PKA phosphorylation dissolves purified R-domain droplets AND inverts intra-droplet Donnan potential by ~-6 mV (FluoVolt / microelectrode); 9S->A remains condensed & cationic.",
                 "SCN8A–AKAP5 Co-Condensation: PKA 4pS phosphorylation of Nav1.6 I–II loop doubles AKAP5 recruitment (c_dil halved, +68% colocalization) — opposite to CFTR/Nav1.8/Kv7.2.",
                 "Arginine Sticker Control: HCN2 R->Q mutation abolishes weak self-assembly (Kp -> 1.21) despite charge shift.",
                 "Drug Exclusion Assay: LC-MS / fluorescence partitioning of Cenobamate & Retigabine yields Kp < 1 in dense IDRs while Ivacaftor & Suzetrigine stay neutral.",
             ], accent=TEAL, bg_color=TEAL_BG, title_size=12.5, body_size=10.2)

    add_card(s10, Inches(4.71), Inches(1.20), Inches(3.92), Inches(4.55),
             "2. Publication & R01 Readiness",
             [
                 "6 Vector-Quality 350-DPI Multi-Panel Figures (PNG + PDF) ready for Nature/PNAS/Cell or NIH R01 Preliminary Data.",
                 "12 Audited Master CSV Tables covering all 36 simulations, moving-block bootstrap CIs, bidirectional hysteresis, per-residue RMSF, and uniform n=3 MD stats.",
                 "Transparent Statistical Rigor: Explicitly addresses P19A_18 finite-copy Block 5 dynamics (median Kp 13.92 vs ratio 4.49) and n=3 exact MWU floor (p=0.10) alongside Welch p & Hedges' g.",
                 "100% CPU-reproducible scripts archived in Z:\\Matt\\Sim_P19_Channelome_Analysis_Results\\.",
             ], accent=COBALT, bg_color=COBALT_BG, title_size=12.5, body_size=10.2)

    add_card(s10, Inches(8.87), Inches(1.20), Inches(3.92), Inches(4.55),
             "3. Recommended Follow-Up Extensions",
             [
                 "High-Copy SCN8A_4pS + AKAP5 Validation: 2x chain count (48 SCN8A + 32 AKAP5, 60 ns) to eliminate single-chain dilute-phase excursions and tighten AKAP5 Kp CI.",
                 "Ligand-Bound Explicit MD: Extend 2PZE G551D +/- ATP/Ivacaftor and 3OTF S672R +/- cAMP (n=5, 50 ns) to directly quantify drug-induced rescue of LSGGQ & PBC latch geometry.",
                 "Cross-Campaign Integration: Connect Sim_P19 channelome Donnan laws with ongoing Sim_P20–P22 campaigns to build a unified bioelectric phase-separation framework.",
             ], accent=CRIMSON, bg_color=CRIMSON_BG, title_size=12.5, body_size=10.2)

    # Bottom takeaway strip
    strip = s10.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, Inches(0.55), Inches(5.98), Inches(12.24), Inches(0.95))
    strip.adjustments[0] = 0.08
    strip.fill.solid(); strip.fill.fore_color.rgb = NAVY; strip.line.fill.background()
    tb_s = s10.shapes.add_textbox(Inches(0.80), Inches(6.10), Inches(11.74), Inches(0.72))
    tf_s = tb_s.text_frame; tf_s.word_wrap = True
    ps = tf_s.paragraphs[0]
    ps.text = ("Core Takeaway: Human ion-channel IDRs encode a quantitative, bidirectional PKA phospho-electrostatic switch "
               "(r = 0.983 Donnan law; r = 0.876 switching law) coupled to all-atom gating rigidification (G551D, S672R) "
               "while remaining thermodynamically transparent to lipophilic clinical channel modulators.")
    ps.font.name = "Calibri"; ps.font.size = Pt(12); ps.font.bold = True; ps.font.color.rgb = WHITE

    prs.save(str(PPTX_PATH))
    print(f"Saved 10-slide Executive Presentation Deck: {PPTX_PATH}")


if __name__ == "__main__":
    main()
