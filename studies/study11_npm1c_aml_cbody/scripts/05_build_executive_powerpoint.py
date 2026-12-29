#!/usr/bin/env python3
"""
Build Publication-Grade Widescreen (16:9) Executive PowerPoint Deck for Sim_P14:
Human NPM1c+ (W288fs) AML Nuclear C-Body & Oncology Drug-Sponge Redesign Atlas.

STRICTLY CPU-ONLY (python-pptx + PIL). Zero GPU calls.
"""
from __future__ import annotations

from pathlib import Path

from PIL import Image
from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.enum.shapes import MSO_SHAPE
from pptx.enum.text import MSO_ANCHOR, PP_ALIGN
from pptx.util import Inches, Pt

CAMPAIGN_ROOT = Path(r"Z:\Matt\Sim_P14_NPM1c_AML_CBody_and_Oncology_DrugSponge")
OUT_ROOT = CAMPAIGN_ROOT / "01_COMPLETE_ANALYSIS_AND_FIGURES"
FIG_DIR = OUT_ROOT / "02_Publication_Figures_350DPI"
OUT_PPTX = OUT_ROOT / "01_Executive_Report" / "SIM_P14_NPM1c_AML_Executive_Deck.pptx"

# Cohesive Executive Navy / Jewel Palette
C_NAVY = RGBColor(0x0F, 0x17, 0x2A)      # Deep Slate Navy
C_NAVY_MID = RGBColor(0x1E, 0x29, 0x3B)  # Slate 800
C_PURPLE = RGBColor(0x6D, 0x28, 0xD9)    # NPM1c+ Violet
C_TEAL = RGBColor(0x0D, 0x94, 0x88)      # IMAT_MOD1 Escape Teal
C_CRIMSON = RGBColor(0xDC, 0x26, 0x26)   # Kill-Switch / Resistance Crimson
C_AMBER = RGBColor(0xD9, 0x77, 0x06)     # Amber Accent
C_BLUE = RGBColor(0x25, 0x63, 0xEB)      # KMT2A Blue
C_GREEN = RGBColor(0x15, 0x80, 0x3D)     # NUP98-FG Green
C_WHITE = RGBColor(0xFF, 0xFF, 0xFF)
C_BG = RGBColor(0xF8, 0xFA, 0xFC)        # Crisp light canvas
C_CARD = RGBColor(0xFF, 0xFF, 0xFF)
C_BORDER = RGBColor(0xCB, 0xD5, 0xE1)
C_TEXT = RGBColor(0x1E, 0x29, 0x3B)
C_MUTED = RGBColor(0x64, 0x74, 0x8B)

FONT_MAIN = "Calibri"


def set_slide_bg(slide, color: RGBColor) -> None:
    bg = slide.background
    fill = bg.fill
    fill.solid()
    fill.fore_color.rgb = color


def add_header(slide, title: str, subtitle: str, slide_num: int, total_slides: int) -> None:
    set_slide_bg(slide, C_BG)
    # Top accent bar
    bar = slide.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(0), Inches(0), Inches(13.333), Inches(0.88))
    bar.fill.solid()
    bar.fill.fore_color.rgb = C_NAVY
    bar.line.fill.background()

    # Accent stripe
    stripe = slide.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(0), Inches(0.88), Inches(13.333), Inches(0.05))
    stripe.fill.solid()
    stripe.fill.fore_color.rgb = C_PURPLE
    stripe.line.fill.background()

    tb = slide.shapes.add_textbox(Inches(0.45), Inches(0.10), Inches(11.6), Inches(0.42))
    tf = tb.text_frame
    tf.word_wrap = True
    tf.margin_left = tf.margin_top = tf.margin_right = tf.margin_bottom = 0
    p = tf.paragraphs[0]
    p.text = title
    p.font.name = FONT_MAIN
    p.font.size = Pt(22)
    p.font.bold = True
    p.font.color.rgb = C_WHITE

    sb = slide.shapes.add_textbox(Inches(0.45), Inches(0.52), Inches(11.8), Inches(0.28))
    stf = sb.text_frame
    stf.word_wrap = True
    stf.margin_left = stf.margin_top = stf.margin_right = stf.margin_bottom = 0
    sp = stf.paragraphs[0]
    sp.text = subtitle
    sp.font.name = FONT_MAIN
    sp.font.size = Pt(11.5)
    sp.font.color.rgb = RGBColor(0xCB, 0xD5, 0xE1)

    # Footer
    ft = slide.shapes.add_textbox(Inches(0.45), Inches(7.16), Inches(10.0), Inches(0.25))
    ftf = ft.text_frame
    ftf.margin_left = ftf.margin_top = ftf.margin_right = ftf.margin_bottom = 0
    fp = ftf.paragraphs[0]
    fp.text = "Sim_P14 | Human NPM1c+ (W288fs) AML C-Body & Oncology Drug-Sponge Redesign Atlas (36/36 GPU Jobs | 100% CPU Post-Analysis)"
    fp.font.name = FONT_MAIN
    fp.font.size = Pt(9)
    fp.font.color.rgb = C_MUTED

    pg = slide.shapes.add_textbox(Inches(11.8), Inches(7.16), Inches(1.1), Inches(0.25))
    ptf = pg.text_frame
    ptf.margin_left = ptf.margin_top = ptf.margin_right = ptf.margin_bottom = 0
    pp = ptf.paragraphs[0]
    pp.alignment = PP_ALIGN.RIGHT
    pp.text = f"{slide_num} / {total_slides}"
    pp.font.name = FONT_MAIN
    pp.font.size = Pt(9.5)
    pp.font.bold = True
    pp.font.color.rgb = C_NAVY


def add_card(slide, left: float, top: float, width: float, height: float, accent: RGBColor,
             title: str, metric: str, detail: str) -> None:
    box = slide.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, Inches(left), Inches(top), Inches(width), Inches(height))
    box.fill.solid()
    box.fill.fore_color.rgb = C_CARD
    box.line.color.rgb = C_BORDER
    box.line.width = Pt(1.0)
    box.adjustments[0] = 0.04

    top_bar = slide.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(left), Inches(top), Inches(width), Inches(0.08))
    top_bar.fill.solid()
    top_bar.fill.fore_color.rgb = accent
    top_bar.line.fill.background()

    tb = slide.shapes.add_textbox(Inches(left + 0.16), Inches(top + 0.16), Inches(width - 0.32), Inches(height - 0.24))
    tf = tb.text_frame
    tf.word_wrap = True
    tf.margin_left = tf.margin_top = tf.margin_right = tf.margin_bottom = 0

    p1 = tf.paragraphs[0]
    p1.text = title
    p1.font.name = FONT_MAIN
    p1.font.size = Pt(11)
    p1.font.bold = True
    p1.font.color.rgb = C_MUTED

    p2 = tf.add_paragraph()
    p2.text = metric
    p2.space_before = Pt(4)
    p2.font.name = FONT_MAIN
    p2.font.size = Pt(22)
    p2.font.bold = True
    p2.font.color.rgb = accent

    p3 = tf.add_paragraph()
    p3.text = detail
    p3.space_before = Pt(5)
    p3.font.name = FONT_MAIN
    p3.font.size = Pt(10.5)
    p3.font.color.rgb = C_TEXT


def add_fitted_image(slide, img_path: Path, left: float, top: float, max_w: float, max_h: float) -> None:
    with Image.open(img_path) as im:
        iw, ih = im.size
    aspect = iw / ih
    if max_w / max_h > aspect:
        h = max_h
        w = h * aspect
    else:
        w = max_w
        h = w / aspect
    x = left + 0.5 * (max_w - w)
    y = top + 0.5 * (max_h - h)
    slide.shapes.add_picture(str(img_path), Inches(x), Inches(y), width=Inches(w), height=Inches(h))


def add_bullet_panel(slide, left: float, top: float, width: float, height: float, accent: RGBColor,
                     heading: str, bullets: list[tuple[str, str]]) -> None:
    box = slide.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, Inches(left), Inches(top), Inches(width), Inches(height))
    box.fill.solid()
    box.fill.fore_color.rgb = C_CARD
    box.line.color.rgb = C_BORDER
    box.line.width = Pt(1.0)
    box.adjustments[0] = 0.03

    stripe = slide.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(left), Inches(top), Inches(0.09), Inches(height))
    stripe.fill.solid()
    stripe.fill.fore_color.rgb = accent
    stripe.line.fill.background()

    tb = slide.shapes.add_textbox(Inches(left + 0.22), Inches(top + 0.14), Inches(width - 0.34), Inches(height - 0.24))
    tf = tb.text_frame
    tf.word_wrap = True
    tf.margin_left = tf.margin_top = tf.margin_right = tf.margin_bottom = 0

    p0 = tf.paragraphs[0]
    p0.text = heading
    p0.font.name = FONT_MAIN
    p0.font.size = Pt(13)
    p0.font.bold = True
    p0.font.color.rgb = accent

    for lead, body in bullets:
        p = tf.add_paragraph()
        p.space_before = Pt(7)
        r1 = p.add_run()
        r1.text = f"▪ {lead}: "
        r1.font.name = FONT_MAIN
        r1.font.size = Pt(10.5)
        r1.font.bold = True
        r1.font.color.rgb = C_NAVY
        r2 = p.add_run()
        r2.text = body
        r2.font.name = FONT_MAIN
        r2.font.size = Pt(10.5)
        r2.font.color.rgb = C_TEXT


def build_deck() -> None:
    prs = Presentation()
    prs.slide_width = Inches(13.333)
    prs.slide_height = Inches(7.5)
    blank = prs.slide_layouts[6]
    total_slides = 10

    # =========================================================================
    # SLIDE 1: Title Slide (Dark Executive Hero)
    # =========================================================================
    s1 = prs.slides.add_slide(blank)
    set_slide_bg(s1, C_NAVY)

    # Decorative geometry bars
    b1 = s1.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(0), Inches(0), Inches(0.28), Inches(7.5))
    b1.fill.solid(); b1.fill.fore_color.rgb = C_PURPLE; b1.line.fill.background()
    b2 = s1.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(0.28), Inches(0), Inches(0.10), Inches(7.5))
    b2.fill.solid(); b2.fill.fore_color.rgb = C_TEAL; b2.line.fill.background()

    tb = s1.shapes.add_textbox(Inches(0.85), Inches(1.15), Inches(11.6), Inches(2.5))
    tf = tb.text_frame; tf.word_wrap = True
    p = tf.paragraphs[0]
    p.text = "SIM_P14 EXECUTIVE BIOPHYSICS & PHARMACOLOGY ATLAS"
    p.font.name = FONT_MAIN; p.font.size = Pt(14); p.font.bold = True; p.font.color.rgb = C_TEAL

    p2 = tf.add_paragraph()
    p2.space_before = Pt(10)
    p2.text = "Human NPM1c+ (W288fs) AML Nuclear C-Body Assembly,\nExplicit-Water Structural Dynamics & Oncology Drug-Sponge Redesign"
    p2.font.name = FONT_MAIN; p2.font.size = Pt(31); p2.font.bold = True; p2.font.color.rgb = C_WHITE

    p3 = tf.add_paragraph()
    p3.space_before = Pt(14)
    p3.text = "Complete Multi-Scale Statistical, Structural & Condensate-Physics Synthesis (36 / 36 GPU Jobs, 0 Failures)"
    p3.font.name = FONT_MAIN; p3.font.size = Pt(16); p3.font.color.rgb = RGBColor(0xCB, 0xD5, 0xE1)

    # 4 dark KPI badges on title slide
    kpis = [
        ("36 / 36 Jobs", "0 Failures | 35.0 GPU-hrs", C_TEAL),
        ("3,947× Kp", "NPM1c+ / KMT2A Ignition", C_PURPLE),
        ("r: +0.99 → -0.95", "AcidicNull Total Eviction", C_CRIMSON),
        ("2.41× Escape", "IMAT_MOD1 (Q=0, p=0.0037)", C_AMBER),
    ]
    for i, (val, sub, col) in enumerate(kpis):
        lx = 0.85 + i * 2.95
        card = s1.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, Inches(lx), Inches(4.55), Inches(2.72), Inches(1.45))
        card.fill.solid(); card.fill.fore_color.rgb = C_NAVY_MID
        card.line.color.rgb = col; card.line.width = Pt(1.8)
        card.adjustments[0] = 0.08
        ctb = s1.shapes.add_textbox(Inches(lx + 0.18), Inches(4.73), Inches(2.36), Inches(1.12))
        ctf = ctb.text_frame; ctf.word_wrap = True
        cp1 = ctf.paragraphs[0]; cp1.text = val; cp1.font.name = FONT_MAIN; cp1.font.size = Pt(22); cp1.font.bold = True; cp1.font.color.rgb = col
        cp2 = ctf.add_paragraph(); cp2.space_before = Pt(6); cp2.text = sub; cp2.font.name = FONT_MAIN; cp2.font.size = Pt(11.5); cp2.font.color.rgb = C_WHITE

    ft1 = s1.shapes.add_textbox(Inches(0.85), Inches(6.65), Inches(11.6), Inches(0.45))
    ftf1 = ft1.text_frame
    fp1 = ftf1.paragraphs[0]
    fp1.text = "Exact Physical Debye-Hückel Calibration Verified (λD = 0.7785 nm @ 150 mM; 0.5505 nm @ 300 mM)  |  100% CPU-Only Analysis Pipeline"
    fp1.font.name = FONT_MAIN; fp1.font.size = Pt(11); fp1.font.color.rgb = RGBColor(0x94, 0xA3, 0xB8)

    # =========================================================================
    # SLIDE 2: Executive KPI Dashboard & Campaign Architecture
    # =========================================================================
    s2 = prs.slides.add_slide(blank)
    add_header(s2, "Executive Summary: Multi-Scale Validation Across All 3 Suites",
               "36/36 GPU jobs (0 failures) bridging atomistic 3HB/Menin MD to mesoscale C-bodies and rational drug-sponge escape", 2, total_slides)

    add_card(s2, 0.45, 1.15, 2.95, 2.10, C_PURPLE, "SUITE P14A: C-BODY IGNITION", "1,091× KMT2A Kp",
             "W288fs unfolding unlocks KMT2A co-condensation (Kp = 3,947 vs WT 3.62, r = +0.987, p = 1.6e-5).")
    add_card(s2, 3.62, 1.15, 2.95, 2.10, C_CRIMSON, "KILL-SWITCH #1: ACIDICNULL", "r = -0.950 Eviction",
             "Neutralizing acidic tracts flips NPM1c (-97.5 → +87.4), collapsing Kp 4,235× (f_core40 p = 6.8e-9). NES4A retains Kp = 2,069.")
    add_card(s2, 6.79, 1.15, 2.95, 2.10, C_AMBER, "SUITE P14B: ATOMISTIC MD", "-0.84 Å / -0.56 Å",
             "2VXD W288C/W290A collapses Latch L2 & H2-H3 (p=0.0048). 4GQ6 M327I tightens pocket L2 (p=1.7e-5) & loop width (p=0.014).")
    add_card(s2, 9.96, 1.15, 2.92, 2.10, C_TEAL, "SUITE P14C: IMAT_MOD1 ESCAPE", "Kp_scaf 2.03 → 0.84",
             "Neutral morpholine IMAT_MOD1 (Q=0) cuts f_core40 0.522 → 0.366 (p=0.0018) and flips r(Drug, NPM1c) from +0.851 → -0.452!")

    add_bullet_panel(s2, 0.45, 3.48, 6.10, 3.48, C_NAVY, "Campaign Architecture & Rigorous Verification", [
        ("Suite P14A (18 CG Jobs)", "CALVADOS-2 slab & dispersed pairs at exact λD = 0.7785 nm (150 mM) and 0.5505 nm (300 mM); 3M steps each."),
        ("Suite P14B (12 × 15 ns Explicit-Water MD)", "Amber14 + TIP3P-FB + 150 mM KCl with chain-aware PBC unwrapping: 2VXD (n=3, 13k atoms) & 4GQ6 Menin-MLL1 (n=2, 113k atoms)."),
        ("Suite P14C (6 Oncology Drug-Sponge Slabs)", "Venetoclax (+1), Imatinib (+2), IMAT_MOD1 (0), Doxorubicin (+1), Revumenib (+1), Cromolyn (-2) in NPM1c+/KMT2A C-bodies."),
        ("Cross-Atlas Integration", "Direct quantitative benchmark against Sim_P10_v2 (NLRP3 +), Sim_P12 (cGAS-dsDNA -), Sim_P13 (Tau/TDP-43), and 60 FDA Drugs."),
    ])

    add_bullet_panel(s2, 6.79, 3.48, 6.09, 3.48, C_PURPLE, "Three Breakthrough Physical Insights Uncovered on CPU", [
        ("Electrostatic Engine Over NES", "NES4A retains Kp=2,069 (slab) & 82.7 (disp) while AcidicNull inverts to r=-0.950: acidic tracts drive KMT2A recruitment."),
        ("Multiphase Core-Shell & Bimodal Remodeling", "NUP98-FG demixes into an inner hydrophobic core (r=-0.360) while Menin-IDR is excluded (Kp=0.34), requiring folded MLL1 bridging."),
        ("Spatial-Correlation Inversion of IMAT_MOD1", "Beyond box Kp (1.17→0.90), scaffold-masked Kp_scaf drops 2.41× (2.03→0.84, p=0.0037) with a Δr = -1.30 spatial flip!"),
        ("Two-Mode Revumenib Escape", "M327I constricts & destabilizes the pocket loop (+15% RMSF), while G331R projects a steric Arg wall while keeping MLL1 F9 locked."),
    ])

    # =========================================================================
    # SLIDE 3: Figure 1 — NPM1c+ Ignition & AcidicNull Inversion
    # =========================================================================
    s3 = prs.slides.add_slide(blank)
    add_header(s3, "Suite P14A: W288fs Unfolding Ignites KMT2A C-Bodies; AcidicNull Evicts Them",
               "1,091× KMT2A co-condensation jump vs WT; AcidicNull inverts colocalization (+0.987 → -0.950) while NES4A retains condensation", 3, total_slides)
    add_fitted_image(s3, FIG_DIR / "Fig1_NPM1c_W288fs_CBody_Ignition_and_AcidicNull_Inversion.png", 0.30, 1.02, 8.95, 6.02)
    add_bullet_panel(s3, 9.38, 1.05, 3.55, 5.95, C_PURPLE, "Key P14A Findings", [
        ("W288fs Double Trigger", "Unfolding C-term 3HB raises <λ> +17.6% and shifts pentamer charge -87.5 → -97.5."),
        ("Massive Coacervation", "KMT2A (+39.1) reaches Kp = 3,947 ± 159 (c_dil = 0.0015 mg/mL, f_core40 = 0.968, r = +0.987)."),
        ("AcidicNull Inversion", "Neutralizing A2/A3 tracts flips Q_pent to +87.4 → total eviction (Kp = 0.93 / 0.40, r = -0.564 / -0.950, p = 6.8e-9, g = 25.6)."),
        ("NES4A Control", "Retains Kp = 2,069 (slab) and 82.7 (disp, r = +0.973), proving electrostatic dominance."),
        ("300 mM Salt Falsifier", "Halving λD (0.78 → 0.55 nm) collapses Kp to 1.24 (p = 9.5e-7, g = 17.0)."),
    ])

    # =========================================================================
    # SLIDE 4: Figure 2 — Multiphase Client Sorting & Equilibration
    # =========================================================================
    s4 = prs.slides.add_slide(blank)
    add_header(s4, "Multiphase Client Sorting: NUP98-FG Core-Shell vs Menin-IDR Exclusion",
               "3-component slabs distinguish aromatic/FG core demixing from electrostatic coacervation and folded-pocket dependency", 4, total_slides)
    add_fitted_image(s4, FIG_DIR / "Fig2_Multiphase_Client_Sorting_NUP98FG_Menin_and_Convergence.png", 0.30, 1.02, 8.95, 6.02)
    add_bullet_panel(s4, 9.38, 1.05, 3.55, 5.95, C_GREEN, "Client Sorting Insights", [
        ("NUP98-FG Core-Shell", "High-aromatic NUP98-FG (<λ>=0.477, Q=+4.1) forms an inner core (61 mg/mL, Kp=3.26) wrapped by electrostatic NPM1c+/KMT2A shells (r=-0.360)."),
        ("Menin-IDR Excluded", "Free Menin-IDR (Q=+9.0) is depleted from the C-body core (Kp=0.34, f40=0.301, r=-0.314; vs NUP98 p=1.6e-6, g=9.6)."),
        ("Bridges to Suite P14B", "Proves Menin's AML C-body localization requires its folded MLL1-binding pocket (4GQ6) rather than IDR partitioning alone."),
        ("Thermodynamic Scale", "ΔG_transfer spans -5.10 kcal/mol (C-body) to +0.04 kcal/mol (AcidicNull) and +0.66 kcal/mol (Menin-IDR)."),
    ])

    # =========================================================================
    # SLIDE 5: Figure 3 — Suite P14B: 2VXD NPM1 3HB Atomistic Collapse
    # =========================================================================
    s5 = prs.slides.add_slide(blank)
    add_header(s5, "Suite P14B (2VXD): W288C/W290A Triggers Reproducible 3HB Core Collapse",
               "15 ns explicit-water Amber14/TIP3P-FB MD (n = 3 replicates): twin-tryptophan deletion draws Helix H3 inward onto H2", 5, total_slides)
    add_fitted_image(s5, FIG_DIR / "Fig3_2VXD_NPM1_3HB_W288C_W290A_HydrophobicCore_Collapse.png", 0.30, 1.02, 8.95, 6.02)
    add_bullet_panel(s5, 9.38, 1.05, 3.55, 5.95, C_CRIMSON, "2VXD Structural Findings", [
        ("3/3 Replicate Collapse", "Latch L2 (P22–W50/A50) contracts from 13.54 Å (13.02/13.73/13.88) to 12.70 Å (12.71/12.72/12.68; Δ=-0.84 Å, g=-2.07, block p=6.5e-4)."),
        ("Significant H2–H3 Pull", "Inter-helix d(H2–H3) contracts 10.66 → 10.33 Å (replicate Welch p = 0.0048, g = -3.71)."),
        ("Hydrophobic Cavity Void", "Trp-core Rg compacts 7.84 → 7.54 Å (Student p=0.027, g=-2.23) as H3 collapses into the missing indole volume."),
        ("Pre-Unfolding Seed", "Captures the exact initial core-destabilization event that unleashes the unfolded W288fs C-tail in AML C-bodies."),
    ])

    # =========================================================================
    # SLIDE 6: Figure 4 — Suite P14B: 4GQ6 Menin-MLL1 Clinical Revumenib Resistance
    # =========================================================================
    s6 = prs.slides.add_slide(blank)
    add_header(s6, "Suite P14B (4GQ6): Divergent Clinical Revumenib-Resistance Mechanisms",
               "15 ns explicit-water MD (~113k atoms, n = 2): M327I constricts & destabilizes pocket while G331R preserves MLL1 engagement", 6, total_slides)
    add_fitted_image(s6, FIG_DIR / "Fig4_4GQ6_Menin_MLL1_Revumenib_Resistance_Dynamics.png", 0.30, 1.02, 8.95, 6.02)
    add_bullet_panel(s6, 9.38, 1.05, 3.55, 5.95, C_NAVY, "4GQ6 Resistance Insights", [
        ("Loop Constriction (Both)", "Mutation loop width A322(M327)–A326(G331) narrows in M327I (6.14→5.98 Å, p=0.014, g=-4.76) and G331R (6.03 Å, p=0.044)."),
        ("M327I Dynamic Remodeling", "Tightens Latch L2 (A326–B11: 14.41→13.85 Å, block p=1.7e-5) while elevating pocket RMSF +15.1% (0.538→0.619 Å)."),
        ("G331R Steric Wall", "Preserves MLL1 engagement (L1=15.25 Å vs WT 15.15 Å; MLL1 RMSD=1.91 Å) while projecting Arg331 into the Revumenib cleft."),
        ("Drug-Design Takeaway", "Next-gen Menin-i must tolerate G331R steric bulk AND flexible/constricted M327I pocket geometry."),
    ])

    # =========================================================================
    # SLIDE 7: Figure 5 — Suite P14C: Oncology Drug-Sponge & IMAT_MOD1 Escape
    # =========================================================================
    s7 = prs.slides.add_slide(blank)
    add_header(s7, "Suite P14C: Oncology Drug-Sponge Trapping & IMAT_MOD1 Bioisostere Escape",
               "Cationic Venetoclax, Revumenib & Imatinib enrich in C-bodies; neutral morpholine IMAT_MOD1 (Q=0) escapes & inverts correlation!", 7, total_slides)
    add_fitted_image(s7, FIG_DIR / "Fig5_P14C_Oncology_DrugSponge_and_IMAT_MOD1_Escape.png", 0.30, 1.02, 8.95, 6.02)
    add_bullet_panel(s7, 9.38, 1.05, 3.55, 5.95, C_TEAL, "Flagship Escape Validation", [
        ("Cationic Sponge Hierarchy", "Venetoclax (+1) leads box Kp (1.42, r=+0.620), followed by Revumenib (+1, Kp=1.22), Imatinib (+2, f40=0.522, Kp_scaf=2.03, r=+0.851), Doxorubicin (+1, 1.10)."),
        ("IMAT_MOD1 (Q=0) Escapes!", "Morpholine bioisostere drops box Kp → 0.90, f_core40 0.522 → 0.366 (p=0.0018, g=2.87), and Kp_scaf 2.03 → 0.84 (2.41×, p=0.0037)!"),
        ("Spatial Flip (Δr = -1.30)", "r(Drug, NPM1c) inverts from +0.851 (trapped) to -0.452 (excluded); ΔΔG = +0.54 kcal/mol (p=1.7e-4)."),
        ("Bimodal Competition", "Dicationic Imatinib (+2) competes with KMT2A at slab center; neutral IMAT_MOD1 restores unperturbed C-body structure."),
    ])

    # =========================================================================
    # SLIDE 8: Figure 6 — Cross-Atlas Drug-Charge Grammar & Clinical Context
    # =========================================================================
    s8 = prs.slides.add_slide(blank)
    add_header(s8, "Cross-Atlas Electrostatic Grammar: NLRP3 (+) vs cGAS-dsDNA (-) vs NPM1c+",
               "Cromolyn (-2) acts as a 3.37× electro-polarity sensor across 4 campaigns; validates our 60-FDA-Drug Condensate Atlas", 8, total_slides)
    add_fitted_image(s8, FIG_DIR / "Fig6_CrossAtlas_DrugCharge_Grammar_NLRP3_cGAS_NPM1c_and_Clinical_Translation.png", 0.30, 1.02, 8.95, 6.02)
    add_bullet_panel(s8, 9.38, 1.05, 3.55, 5.95, C_AMBER, "Universal Condensate Rules", [
        ("Mirror-Image Donnan Rule", "Polybasic NLRP3 (P10) enriches anions (Cromolyn Kp=1.93) & repels cations (HCQ 0.87); polyanionic cGAS-dsDNA (P12) does the exact opposite (HCQ 2.19, Cromolyn 0.57)."),
        ("Polyampholyte AML C-Body", "NPM1c+/KMT2A enriches cations via acidic NPM1c (-97.5) while retaining modest Cromolyn (-2, Kp=1.17) affinity via polybasic KMT2A (+39.1)!"),
        ("Universal Neutral Escape", "Charge-neutral scaffolds (IMAT_MOD1, Colchicine, H151, RU521, EGCG) remain near Kp ≈ 0.90–1.02 across ALL 4 condensate archetypes."),
        ("60-FDA-Drug Alignment", "Directly validates our Acidic/RNA sponge liability tier for Venetoclax, Imatinib, and Doxorubicin."),
    ])

    # =========================================================================
    # SLIDE 9: Master Quantitative Comparison Table (All 3 Suites)
    # =========================================================================
    s9 = prs.slides.add_slide(blank)
    add_header(s9, "Master Quantitative Audit: Headline Metrics & Exact Statistical Evidence",
               "Complete verification of physical Debye calibration, block-level CG statistics, and replicate-level explicit-water MD", 9, total_slides)

    rows_data = [
        ["Suite / Experiment", "Comparison / Condition", "Primary Observable", "Effect Size / Fold", "Statistical Significance"],
        ["P14A (CG Slab)", "W288fs+KMT2A vs WT+KMT2A", "Kp: 3,947.2 vs 3.62 | f40: 0.968 vs 0.624", "1,091× Kp | g = 14.15", "Welch p = 1.58e-5 (f40 p = 1.72e-4)"],
        ["P14A (Kill-Switch #1)", "AcidicNull vs W288fs+KMT2A", "Kp: 0.93 (0.40 disp) | r: -0.564 (-0.950 disp)", "4,235× collapse | g = 25.64", "Welch p = 6.77e-9 (f40), 1.57e-5 (Kp)"],
        ["P14A (Kill-Switch #2)", "NES4A vs AcidicNull", "Kp: 2,068.9 (82.7 disp) | r: +0.965 (+0.973)", "2,220× retained | g = 14.44", "Welch p = 4.50e-8 (f40), 0.0098 (Kp)"],
        ["P14A (Salt Falsifier)", "300 mM (λD=0.551) vs 150 mM", "Kp: 1.24 vs 3,947.2 | f40: 0.447 vs 0.968", "3,173× collapse | g = 16.97", "Welch p = 9.49e-7 (f40), 1.57e-5 (Kp)"],
        ["P14A (3-Comp Clients)", "NUP98-FG vs Menin-IDR", "Kp: 3.26 (core-shell) vs 0.34 (excluded)", "9.47× client ratio | g = 9.59", "Welch p = 1.56e-6 (Kp), 0.0024 (f40)"],
        ["P14B (2VXD MD, n=3)", "W288C/W290A vs WT 3HB", "L2: 12.70 vs 13.54 Å | d(H2-H3): 10.33 vs 10.66 Å", "ΔL2=-0.84 Å | g(H2-H3)=-3.71", "Rep Welch p = 0.0048 (H2-H3); blk p = 6.5e-4 (L2)"],
        ["P14B (4GQ6 MD, n=2)", "M327I & G331R vs WT Menin", "Loop A322-326: 5.98 / 6.03 vs 6.14 Å | L2(M327I)=13.85", "g = -4.76 (M327I) / -2.76 (G331R)", "Rep Welch p = 0.014 / 0.044; blk p = 1.7e-5 (L2)"],
        ["P14C (Drug Escape)", "Imatinib (+2) vs IMAT_MOD1 (0)", "Kp_scaf: 2.03 → 0.84 | f40: 0.522 → 0.366 | r: +0.85 → -0.45", "2.41× Kp_scaf | g = 3.15", "Welch p = 0.0037 (Kp_scaf), 0.0018 (f40), 1.7e-4 (ΔG)"],
        ["P14C (Top AML Drugs)", "Venetoclax (+1) & Revumenib (+1)", "Box Kp: 1.42 / 1.22 | r(Drug, NPM1c): +0.62 / +0.43", "g = 2.42 / 2.49 vs IMAT_MOD1", "Welch p = 0.0058 / 0.0027 (Kp_scaf vs IMAT_MOD1)"],
    ]

    tbl_shape = s9.shapes.add_table(len(rows_data), 5, Inches(0.42), Inches(1.12), Inches(12.50), Inches(5.85))
    tbl = tbl_shape.table
    col_widths = [Inches(2.05), Inches(2.45), Inches(3.25), Inches(2.10), Inches(2.65)]
    for ci, cw in enumerate(col_widths):
        tbl.columns[ci].width = cw

    for ri, rdata in enumerate(rows_data):
        for ci, val in enumerate(rdata):
            cell = tbl.cell(ri, ci)
            cell.vertical_anchor = MSO_ANCHOR.MIDDLE
            cell.margin_left = Inches(0.08)
            cell.margin_right = Inches(0.08)
            cell.margin_top = Inches(0.04)
            cell.margin_bottom = Inches(0.04)
            cell.fill.solid()
            if ri == 0:
                cell.fill.fore_color.rgb = C_NAVY
            elif ri in (2, 8):
                cell.fill.fore_color.rgb = RGBColor(0xF0, 0xFD, 0xFA)  # Highlight kill-switch & IMAT_MOD1
            elif ri % 2 == 1:
                cell.fill.fore_color.rgb = C_WHITE
            else:
                cell.fill.fore_color.rgb = RGBColor(0xF1, 0xF5, 0xF9)

            p = cell.text_frame.paragraphs[0]
            p.text = val
            p.font.name = FONT_MAIN
            p.font.size = Pt(10.0 if ri == 0 else 9.3)
            p.font.bold = (ri == 0 or ci == 0 or ri in (2, 8) and ci in (2, 3))
            p.font.color.rgb = C_WHITE if ri == 0 else (C_TEAL if ri == 8 and ci >= 2 else (C_CRIMSON if ri == 2 and ci >= 2 else C_TEXT))

    # =========================================================================
    # SLIDE 10: Translational Roadmap & Falsifiable Wet-Lab Experiments
    # =========================================================================
    s10 = prs.slides.add_slide(blank)
    add_header(s10, "Translational Roadmap & Falsifiable Wet-Lab Validation Plan",
               "Actionable medicinal chemistry and cellular genetics experiments immediately unlocked by Sim_P14", 10, total_slides)

    add_bullet_panel(s10, 0.45, 1.15, 6.08, 5.75, C_TEAL, "1. Condensate-Aware Oncology Drug Redesign", [
        ("Head-to-Head IMAT_MOD1 Assay", "Measure confocal / LC-MS Kp of Imatinib (+2) vs Morpholino-IMAT_MOD1 (0) in recombinant NPM1c_W288fs + KMT2A droplets (150 mM KCl). Predicted: ≥2× sponge collapse & free-fraction recovery."),
        ("De-Risking Venetoclax (+1) & Revumenib (+1)", "Venetoclax exhibits #1 box Kp (1.42, extreme cLogP=8.66); Revumenib enriches at Kp=1.22. Evaluate neutral / low-pKa morpholine & β-fluoroethyl analogs to decouple BCL-2/Menin potency from off-target C-body trapping."),
        ("Cromolyn (-2) Polyampholyte Counter-Screen", "Use Cromolyn (-2) vs HCQ (+1) as a 2-probe diagnostic to classify any newly discovered oncogenic condensate's net Donnan polarity in <1 week."),
    ])

    add_bullet_panel(s10, 6.80, 1.15, 6.08, 5.75, C_PURPLE, "2. AML Genetics & Resistance-Proof Menin Inhibitors", [
        ("AcidicNull vs NES4A Cellular Knock-In", "Express NPM1c_AcidNull vs NPM1c_NES4A in OCI-AML3 / primary NPM1c+ blasts. Predicted: AcidicNull evicts KMT2A from nuclear C-bodies & shuts down HOXA9/MEIS1, while NES4A retains nuclear KMT2A coacervates."),
        ("Menin-MLL1 Bridge Disruption", "Since free Menin-IDR is excluded (Kp=0.34), disrupting the folded Menin-MLL1 interface selectively strips Menin out of C-bodies without requiring global NPM1c dissolution."),
        ("2nd-Gen Menin-i Against M327I & G331R", "Use our 4GQ6 equilibrated ensembles (M327I constricted/plastic loop; G331R steric Arg wall) for ensemble docking of neutral/weakly basic scaffolds that evade both pocket resistance AND C-body sponge sequestration."),
    ])

    OUT_PPTX.parent.mkdir(parents=True, exist_ok=True)
    prs.save(str(OUT_PPTX))
    print(f"[PPTX SAVED] {OUT_PPTX} ({OUT_PPTX.stat().st_size // 1024} KB, {total_slides} slides)")


if __name__ == "__main__":
    build_deck()
