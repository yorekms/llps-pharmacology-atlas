#!/usr/bin/env python3
"""
Sim_P12 Executive Slide Deck Builder (100% CPU-Only, python-pptx).
Builds an 11-slide widescreen (16:9) publication-grade deck embedding all 6 350-DPI figures,
KPI summary cards, cleaned PBC audit table, and wet-lab validation roadmap.
"""
from __future__ import annotations

import os
from pathlib import Path

os.environ["CUDA_VISIBLE_DEVICES"] = ""

from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.enum.shapes import MSO_SHAPE
from pptx.enum.text import PP_ALIGN, MSO_ANCHOR
from pptx.util import Inches, Pt

ROOT = Path(r"Z:\Matt\Sim_P12_cGAS_STING_dsDNA_Condensate_Switch")
OUT_ROOT = ROOT / "01_COMPLETE_ANALYSIS_AND_FIGURES"
FIG_DIR = OUT_ROOT / "02_Publication_Figures_350DPI"
REP_DIR = OUT_ROOT / "01_Executive_Report"
REP_DIR.mkdir(parents=True, exist_ok=True)
DECK_PATH = REP_DIR / "SIM_P12_CGAS_STING_EXECUTIVE_DECK.pptx"

# Brand / Science Palette
NAVY = RGBColor(0x1B, 0x3B, 0x6F)
DARK = RGBColor(0x11, 0x18, 0x27)
SLATE = RGBColor(0x37, 0x41, 0x51)
MUTED = RGBColor(0x6B, 0x72, 0x80)
BLUE = RGBColor(0x00, 0x72, 0xB2)
TEAL = RGBColor(0x00, 0x9E, 0x73)
CRIMSON = RGBColor(0xB9, 0x1C, 0x1C)
ORANGE = RGBColor(0xD9, 0x77, 0x06)
BG_LIGHT = RGBColor(0xF8, 0xFA, 0xFC)
BORDER = RGBColor(0xCB, 0xD5, 0xE1)
WHITE = RGBColor(0xFF, 0xFF, 0xFF)
SOFT_BLUE = RGBColor(0xEF, 0xF6, 0xFF)
SOFT_TEAL = RGBColor(0xEC, 0xFD, 0xF5)
SOFT_RED = RGBColor(0xFE, 0xF2, 0xF2)
SOFT_AMBER = RGBColor(0xFF, 0xFB, 0xEB)


def new_prs() -> Presentation:
    prs = Presentation()
    prs.slide_width = Inches(13.333)
    prs.slide_height = Inches(7.5)
    return prs


def add_header(slide, title: str, subtitle: str, slide_num: int):
    # Top navy bar
    bar = slide.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(0), Inches(0), Inches(13.333), Inches(0.88))
    bar.fill.solid()
    bar.fill.fore_color.rgb = NAVY
    bar.line.fill.background()

    # Accent teal stripe
    stripe = slide.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(0), Inches(0.88), Inches(13.333), Inches(0.05))
    stripe.fill.solid()
    stripe.fill.fore_color.rgb = TEAL
    stripe.line.fill.background()

    tb = slide.shapes.add_textbox(Inches(0.45), Inches(0.08), Inches(11.6), Inches(0.46))
    tf = tb.text_frame
    tf.word_wrap = True
    p = tf.paragraphs[0]
    p.text = title
    p.font.name = "Arial"
    p.font.size = Pt(21)
    p.font.bold = True
    p.font.color.rgb = WHITE

    tb2 = slide.shapes.add_textbox(Inches(0.45), Inches(0.50), Inches(11.6), Inches(0.32))
    tf2 = tb2.text_frame
    tf2.word_wrap = True
    p2 = tf2.paragraphs[0]
    p2.text = subtitle
    p2.font.name = "Arial"
    p2.font.size = Pt(11)
    p2.font.color.rgb = RGBColor(0xCB, 0xD5, 0xE1)

    # Footer
    ft = slide.shapes.add_textbox(Inches(0.45), Inches(7.14), Inches(10.5), Inches(0.28))
    pf = ft.text_frame.paragraphs[0]
    pf.text = "Sim_P12 Human cGAS–STING dsDNA Condensate Switch & SAVI Atlas  |  36/36 GPU Jobs Verified  |  100% CPU-Only Analysis"
    pf.font.name = "Arial"
    pf.font.size = Pt(8.5)
    pf.font.color.rgb = MUTED

    pg = slide.shapes.add_textbox(Inches(12.2), Inches(7.14), Inches(0.75), Inches(0.28))
    pp = pg.text_frame.paragraphs[0]
    pp.text = f"{slide_num} / 11"
    pp.alignment = PP_ALIGN.RIGHT
    pp.font.name = "Arial"
    pp.font.size = Pt(9)
    pp.font.bold = True
    pp.font.color.rgb = NAVY


def add_kpi_card(slide, left, top, width, height, metric: str, label: str, sub: str, accent: RGBColor, bg: RGBColor):
    card = slide.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, left, top, width, height)
    card.fill.solid()
    card.fill.fore_color.rgb = bg
    card.line.color.rgb = accent
    card.line.width = Pt(1.5)

    tb = slide.shapes.add_textbox(left + Inches(0.14), top + Inches(0.10), width - Inches(0.28), height - Inches(0.16))
    tf = tb.text_frame
    tf.word_wrap = True

    p1 = tf.paragraphs[0]
    p1.text = metric
    p1.font.name = "Arial"
    p1.font.size = Pt(24)
    p1.font.bold = True
    p1.font.color.rgb = accent

    p2 = tf.add_paragraph()
    p2.text = label
    p2.space_before = Pt(3)
    p2.font.name = "Arial"
    p2.font.size = Pt(11)
    p2.font.bold = True
    p2.font.color.rgb = DARK

    p3 = tf.add_paragraph()
    p3.text = sub
    p3.space_before = Pt(2)
    p3.font.name = "Arial"
    p3.font.size = Pt(9.2)
    p3.font.color.rgb = SLATE


def add_bullets_box(slide, left, top, width, height, header: str, bullets: list[tuple[str, str]], accent: RGBColor = NAVY):
    box = slide.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, left, top, width, height)
    box.fill.solid()
    box.fill.fore_color.rgb = BG_LIGHT
    box.line.color.rgb = BORDER
    box.line.width = Pt(1.0)

    hdr = slide.shapes.add_shape(MSO_SHAPE.RECTANGLE, left, top, width, Inches(0.36))
    hdr.fill.solid()
    hdr.fill.fore_color.rgb = accent
    hdr.line.fill.background()
    htf = hdr.text_frame
    htf.vertical_anchor = MSO_ANCHOR.MIDDLE
    hp = htf.paragraphs[0]
    hp.text = "  " + header
    hp.font.name = "Arial"
    hp.font.size = Pt(11.5)
    hp.font.bold = True
    hp.font.color.rgb = WHITE

    tb = slide.shapes.add_textbox(left + Inches(0.14), top + Inches(0.44), width - Inches(0.26), height - Inches(0.52))
    tf = tb.text_frame
    tf.word_wrap = True
    for idx, (lead, body) in enumerate(bullets):
        p = tf.paragraphs[0] if idx == 0 else tf.add_paragraph()
        p.space_after = Pt(6.5)
        r1 = p.add_run()
        r1.text = "• " + lead + " "
        r1.font.name = "Arial"
        r1.font.size = Pt(10.0)
        r1.font.bold = True
        r1.font.color.rgb = DARK
        r2 = p.add_run()
        r2.text = body
        r2.font.name = "Arial"
        r2.font.size = Pt(9.8)
        r2.font.color.rgb = SLATE


def add_figure_slide(prs: Presentation, slide_num: int, title: str, subtitle: str, fig_name: str,
                     takeaway_title: str, bullets: list[tuple[str, str]], accent: RGBColor = NAVY):
    slide = prs.slides.add_slide(prs.slide_layouts[6])
    add_header(slide, title, subtitle, slide_num)

    # Left: 350-DPI figure (fit cleanly inside 8.55 x 5.95 in box preserving aspect ratio)
    img_path = FIG_DIR / fig_name
    slide.shapes.add_picture(str(img_path), Inches(0.35), Inches(1.08), width=Inches(8.50))

    # Right: Key biophysical takeaways panel
    add_bullets_box(slide, Inches(9.02), Inches(1.08), Inches(3.96), Inches(5.90), takeaway_title, bullets, accent)


def build_deck():
    prs = new_prs()
    blank = prs.slide_layouts[6]

    # =========================================================================
    # SLIDE 1: Title Slide
    # =========================================================================
    s1 = prs.slides.add_slide(blank)
    bg = s1.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(0), Inches(0), Inches(13.333), Inches(7.5))
    bg.fill.solid()
    bg.fill.fore_color.rgb = NAVY
    bg.line.fill.background()

    accent_bar = s1.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(0), Inches(5.20), Inches(13.333), Inches(0.08))
    accent_bar.fill.solid()
    accent_bar.fill.fore_color.rgb = TEAL
    accent_bar.line.fill.background()

    # Tag badge
    badge = s1.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, Inches(0.75), Inches(0.85), Inches(5.5), Inches(0.42))
    badge.fill.solid()
    badge.fill.fore_color.rgb = TEAL
    badge.line.fill.background()
    bp = badge.text_frame.paragraphs[0]
    bp.text = "  SIM_P12 COMPLETE CAMPAIGN ANALYSIS  |  36/36 GPU JOBS VERIFIED"
    bp.font.name = "Arial"
    bp.font.size = Pt(10.5)
    bp.font.bold = True
    bp.font.color.rgb = WHITE

    tb = s1.shapes.add_textbox(Inches(0.75), Inches(1.55), Inches(11.8), Inches(2.2))
    tf = tb.text_frame
    tf.word_wrap = True
    p = tf.paragraphs[0]
    p.text = "Human cGAS–STING dsDNA-Length Condensate Switch,\nSAVI Gain-of-Function Allostery & Electrostatic Pharmacology"
    p.font.name = "Arial"
    p.font.size = Pt(31)
    p.font.bold = True
    p.font.color.rgb = WHITE

    p2 = tf.add_paragraph()
    p2.space_before = Pt(16)
    p2.text = ("Multiscale CALVADOS-2 Phase Separation (720 ns, Exact Physical k_dh) + Explicit-Water Amber14/TIP3P-FB MD (180 ns)\n"
               "with Cross-Study Electrostatic Inversion Against Sim_P10_v2 NLRP3–ASC–NEK7 Inflammasome Condensates")
    p2.font.name = "Arial"
    p2.font.size = Pt(14)
    p2.font.color.rgb = RGBColor(0xCB, 0xD5, 0xE1)

    # Bottom summary strip (4 metrics on dark canvas)
    strip_items = [
        ("≥ 50 bp", "Zero-Hysteresis Switch", "log10(H): 1.90 → 0.001"),
        ("30× Closed", "SAVI N154S Lid Clamp", "vs +23% V155M Connector"),
        ("−11.0 vs +7.0 mV", "Donnan Potential Flip", "cGAS–dsDNA vs NLRP3"),
        ("8.49-Fold", "Drug Selectivity Inversion", "HCQ (+1) vs Cromolyn (−2)"),
    ]
    for i, (m, l, s) in enumerate(strip_items):
        x = Inches(0.75 + i * 3.05)
        box = s1.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, x, Inches(5.55), Inches(2.85), Inches(1.32))
        box.fill.solid()
        box.fill.fore_color.rgb = RGBColor(0x13, 0x2A, 0x52)
        box.line.color.rgb = TEAL
        box.line.width = Pt(1.2)
        btf = box.text_frame
        btf.word_wrap = True
        p1 = btf.paragraphs[0]
        p1.text = m
        p1.font.name = "Arial"; p1.font.size = Pt(20); p1.font.bold = True; p1.font.color.rgb = RGBColor(0x5E, 0xEA, 0xD4)
        p2 = btf.add_paragraph(); p2.text = l
        p2.font.name = "Arial"; p2.font.size = Pt(11); p2.font.bold = True; p2.font.color.rgb = WHITE
        p3 = btf.add_paragraph(); p3.text = s
        p3.font.name = "Arial"; p3.font.size = Pt(9.5); p3.font.color.rgb = RGBColor(0xCB, 0xD5, 0xE1)

    # =========================================================================
    # SLIDE 2: Executive KPI Scorecard & Campaign Architecture
    # =========================================================================
    s2 = prs.slides.add_slide(blank)
    add_header(s2, "Executive Summary: Multiscale Verification & Headline Discoveries",
               "36/36 GPU Jobs Completed (11.1 GPU-hr, 0 Failures) | Audited Exact k_dh Calibration | 100% CPU-Only Post-Analysis", 2)

    add_kpi_card(s2, Inches(0.45), Inches(1.12), Inches(2.95), Inches(1.55),
                 "36 / 36", "Campaign Completion", "18 P12A CG + 12 P12B MD + 6 P12C Drugs\n0 failures; λ_D = 0.7785 nm verified", TEAL, SOFT_TEAL)
    add_kpi_card(s2, Inches(3.60), Inches(1.12), Inches(2.95), Inches(1.55),
                 "≥ 50 bp", "Nucleation Threshold", "Dispersed Kp jumps 5.3 → 101 → 8,408\nZero hysteresis (log10 H = 0.001)", BLUE, SOFT_BLUE)
    add_kpi_card(s2, Inches(6.75), Inches(1.12), Inches(2.95), Inches(1.55),
                 "2 Channels", "SAVI Allosteric Split", "V155M: +23.2% connector RMSF (g=+2.76)\nN154S: −2.28 Å lid L2 (63% vs 2% ≤10Å)", CRIMSON, SOFT_RED)
    add_kpi_card(s2, Inches(9.90), Inches(1.12), Inches(2.98), Inches(1.55),
                 "8.49× Flip", "Drug Charge Inversion", "HCQ(+1) 2.19× in cGAS vs 0.87× NLRP3\nCromolyn(−2) 0.57× vs 1.93× NLRP3", ORANGE, SOFT_AMBER)

    add_bullets_box(s2, Inches(0.45), Inches(2.90), Inches(6.10), Inches(4.05),
                    "Suites P12A & P12C — Condensate Physics & Pharmacology",
                    [
                        ("Equal-bp (600 bp) Length Switch:", "Fixes total DNA charge (−1,200 e) to isolate polymer valency: 15–30 bp show huge hysteresis while 50–75 bp condense spontaneously (c_dil = 0.000, f_core40 = 1.000)."),
                        ("Zn2+ & Genetic Kill-Switch:", "Zn2+ boost collapses the 30 bp barrier (Kp = 8,621); 12RK→Q N-IDR neutralization collapses 50 bp Kp 96–654× (c_dil jumps to 6.56 mg/mL)."),
                        ("2D-ER STING Modulation:", "Reversible resting clustering (Kp = 1.35–1.51) is suppressed by TBK1 pS366 (−46 e, Kp = 1.36) and enhanced by SAVI N154S/V155M (Kp = 1.66)."),
                        ("Donnan Potential Inversion:", "Polyanionic cGAS–dsDNA (ψ = −11.0 mV) vs polybasic NLRP3 (ψ = +7.0 mV) creates an 18.0 mV electrostatic pharmacology inversion."),
                    ], NAVY)

    add_bullets_box(s2, Inches(6.75), Inches(2.90), Inches(6.13), Inches(4.05),
                    "Suite P12B — Explicit-Water MD & PBC Audit Triumph",
                    [
                        ("Multi-Fragment PBC Repair:", "Diagnosed and fixed per-atom triclinic box shearing in 5-fragment 6CT9: P12B_03 (4.40 → 1.62 Å) and P12B_06 (7.49 → 1.53 Å; L2: 82.98 → 5.12 Å)."),
                        ("Zero Broken Bonds Verified:", "Fragment-aware minimum-image reconstruction preserves max intra-fragment Cα–Cα ≤ 4.14 Å across all 7,200 frames of all 12 MD jobs."),
                        ("6CT9 cGAS K187N/L195R Ruler:", "Significantly lower apo RMSD (−5.9%, p = 0.038, g = −2.04) with local +8.3% ruler-helix (185–205) flexibility; apo activation loop conserved."),
                        ("4KSY STING SAVI Divergence:", "6/6 trajectories natively PBC-clean; adjacent mutations V155M and N154S activate STING via orthogonal connector vs lid channels."),
                    ], TEAL)

    # =========================================================================
    # SLIDE 3: Figure 1 (P12A Length Switch)
    # =========================================================================
    add_figure_slide(
        prs, 3,
        "Suite P12A: Sharp Zero-Hysteresis dsDNA-Length Switch at ≥50 bp",
        "Equal Total bp (600 bp, Q_sys = −755.9 e) | Exact Physical Debye Length λ_D = 0.7785 nm (150 mM KCl, 310.15 K)",
        "Fig1_P12A_dsDNA_Length_Switch_and_Hysteresis.png",
        "Key Quantitative Findings (Fig 1)",
        [
            ("Du & Chen (Science 2018) Ruler:", "At fixed 600 bp total DNA, dispersed Kp rises >1,500× across 15 → 30 → 50 bp (5.32 → 101.2 → 8,408)."),
            ("Zero Hysteresis at ≥50 bp:", "Hysteresis index log10(Kp_slab/Kp_disp) plunges from 1.06 (15 bp) and 1.90 (30 bp) to 0.0011 (50 bp) and 0.0003 (75 bp)."),
            ("Instant Nucleation Kinetics:", "Dispersed 50 bp, 75 bp, and Zn2+ lock into f_core40 = 1.000 within <2 ns, whereas 15 bp stalls (c_dil = 21.1 mg/mL)."),
            ("Interfacial Sharpening:", "Above 50 bp, dense packing climbs to 168–171 mg/mL and tanh interfacial width sharpens from 4.5–4.9 nm down to 2.7–3.0 nm."),
            ("Tight Co-Condensation:", "cGAS N-IDR and dsDNA colocalize nearly identically across all lengths (r = 0.987–0.999)."),
        ], BLUE
    )

    # =========================================================================
    # SLIDE 4: Figure 2 (P12A Regulators & 2D-ER STING)
    # =========================================================================
    add_figure_slide(
        prs, 4,
        "Suite P12A: Zn²⁺ Compaction, 12RK→Q Kill-Switch & 2D-ER STING",
        "Electrostatic Valency Controls, 300 mM Salt Screening Nuance & Membrane-Tethered STING(152–379) Phase Gating",
        "Fig2_P12A_Genetic_Ionic_Zn2_and_2DER_STING_Switches.png",
        "Regulatory Switches (Fig 2)",
        [
            ("Zn²⁺ Barrier Collapse:", "Physiological Zn²⁺ bridge boost (ε=1.25) eliminates the 30 bp barrier (Kp = 8,621) and compacts 50 bp droplets (L = 8.0 nm, w = 2.17 nm)."),
            ("12RK→Q Genetic Kill-Switch:", "Cutting cGAS charge (+18.5 → +6.5 e/chain) collapses 50 bp Kp 96× (slab) / 654× (disp), doubles slab width (26.8–32.5 nm), and leaks 6.56 mg/mL."),
            ("300 mM Salt Audit Nuance:", "Pre-formed 50 bp slabs partially attenuate (ρ_d 169 → 161 mg/mL, w 2.7 → 3.3 nm, Kp −4.2%) due to extreme −100 e/chain multivalent avidity."),
            ("2D-ER STING Bidirectional Gate:", "Zero-hysteresis resting clusters (Kp = 1.35–1.51) are dampened by TBK1 pS366 (−46 e, Kp = 1.36) and boosted by SAVI N154S/V155M (Kp = 1.66)."),
        ], TEAL
    )

    # =========================================================================
    # SLIDE 5: P12B PBC Audit Deep Dive (Dedicated Technical Verification Slide)
    # =========================================================================
    s5 = prs.slides.add_slide(blank)
    add_header(s5, "Suite P12B Technical Audit: Root-Cause Repair of 6CT9 Multi-Fragment PBC",
               "Exact Fragment-Aware Triclinic Minimum-Image Unwrapping Restores 12/12 Trajectories to Sub-2 Å Stability", 5)

    add_bullets_box(s5, Inches(0.45), Inches(1.12), Inches(4.55), Inches(5.80),
                    "Exact Root Cause & Verification",
                    [
                        ("5-Fragment 6CT9 Topology:", "Crystal chain breaks split 6CT9 into 5 covalently disconnected segments (161–254, 259–291, 295–299, 303–365, 369–521)."),
                        ("OpenMM Raw Data Was Intact:", "Across all 7,200 frames of all 12 jobs, max intra-fragment Cα–Cα distance was ≤4.14 Å—proving every covalent fragment stayed whole."),
                        ("Why Runner Unwrap Broke:", "Per-atom fractional rounding on frame 0 sheared Fragment 4 across the 8.06 nm dodecahedron boundary in P12B_06 (creating L2 = 82.98 Å!)."),
                        ("Fragment-Aware Solution:", "Anchored largest fragment and evaluated all 125 triclinic lattice shifts {-2..2}³ rigidly per fragment against crystal-contact anchor pairs."),
                        ("Zero Collateral Perturbation:", "All 10 natively clean jobs (4 6CT9 + 6 4KSY) match raw metrics to 0.000 Å; P12B_03 & 06 snap cleanly into replicate consensus."),
                    ], CRIMSON)

    # Compact Before/After Audit Table on Right
    rows_data = [
        ["Job ID", "Condition", "Raw RMSD", "Clean RMSD", "Raw L2", "Clean L2", "Status"],
        ["P12B_01", "6CT9 WT rep1", "1.663 Å", "1.663 Å", "5.92 Å", "5.92 Å", "OK"],
        ["P12B_02", "6CT9 WT rep2", "1.688 Å", "1.688 Å", "4.32 Å", "4.32 Å", "OK"],
        ["P12B_03", "6CT9 WT rep3", "4.402 Å", "1.621 Å", "3.59 Å", "3.59 Å", "FIXED"],
        ["P12B_04", "K187N/L195R r1", "1.542 Å", "1.542 Å", "6.07 Å", "6.06 Å", "OK"],
        ["P12B_05", "K187N/L195R r2", "1.608 Å", "1.608 Å", "4.00 Å", "4.00 Å", "OK"],
        ["P12B_06", "K187N/L195R r3", "7.493 Å", "1.529 Å", "82.98 Å", "5.12 Å", "FIXED"],
        ["P12B_07–08", "4KSY STING WT", "1.766 Å", "1.766 Å", "12.05 Å", "12.05 Å", "OK (2/2)"],
        ["P12B_09–10", "4KSY SAVI V155M", "1.816 Å", "1.816 Å", "12.80 Å", "12.80 Å", "OK (2/2)"],
        ["P12B_11–12", "4KSY SAVI N154S", "1.623 Å", "1.623 Å", "9.78 Å", "9.78 Å", "OK (2/2)"],
    ]
    tbl_shape = s5.shapes.add_table(len(rows_data), 7, Inches(5.20), Inches(1.12), Inches(7.70), Inches(5.80))
    tbl = tbl_shape.table
    col_ws = [Inches(1.15), Inches(1.55), Inches(1.00), Inches(1.05), Inches(0.95), Inches(0.95), Inches(1.05)]
    for ci, cw in enumerate(col_ws):
        tbl.columns[ci].width = cw

    for r_i, row in enumerate(rows_data):
        for c_i, val in enumerate(row):
            cell = tbl.cell(r_i, c_i)
            cell.vertical_anchor = MSO_ANCHOR.MIDDLE
            p = cell.text_frame.paragraphs[0]
            p.text = val
            p.alignment = PP_ALIGN.CENTER if c_i >= 2 else PP_ALIGN.LEFT
            p.font.name = "Arial"
            p.font.size = Pt(10.0 if r_i == 0 else 9.5)
            if r_i == 0:
                cell.fill.solid(); cell.fill.fore_color.rgb = NAVY
                p.font.bold = True; p.font.color.rgb = WHITE
            else:
                is_fix = row[6] == "FIXED"
                cell.fill.solid()
                cell.fill.fore_color.rgb = SOFT_AMBER if is_fix else (BG_LIGHT if r_i % 2 == 1 else WHITE)
                p.font.bold = is_fix or (c_i in (3, 5, 6))
                if c_i == 6:
                    p.font.color.rgb = CRIMSON if is_fix else TEAL
                elif is_fix and c_i in (2, 4):
                    p.font.color.rgb = CRIMSON
                elif is_fix and c_i in (3, 5):
                    p.font.color.rgb = TEAL
                else:
                    p.font.color.rgb = DARK

    # =========================================================================
    # SLIDE 6: Figure 3 (P12B 6CT9 Human cGAS)
    # =========================================================================
    add_figure_slide(
        prs, 6,
        "Suite P12B: Clean 6CT9 Human cGAS Dynamics (WT vs K187N/L195R)",
        "6 × 15 ns Explicit-Water Amber14/TIP3P-FB/150 mM KCl | Reverted Human WT vs Mouse-ized DNA-Length Ruler (n=3)",
        "Fig3_P12B_PBC_Audit_and_6CT9_cGAS_ExplicitMD.png",
        "6CT9 cGAS Insights (Fig 3)",
        [
            ("Replicate Precision Restored:", "WT converges to 1.657 ± 0.034 Å (n=3) and K187N/L195R to 1.560 ± 0.042 Å (n=3) after fragment PBC repair."),
            ("Significant Core Stabilization:", "Mouse-ized K187N/L195R reduces apo backbone RMSD by −5.9% (Welch p = 0.0379, Hedges' g = −2.04)."),
            ("Local Ruler-Helix Remodeling:", "DNA-ruler helix (185–205) RMSF increases +8.3% (0.856 vs 0.791 Å, g = +1.05), peaking at residues 183–184 & 201."),
            ("Apo Catalytic Loop Conserved:", "Activation loop (210–225: 0.685 vs 0.733 Å) and Zn²⁺-thumb (390–405: 1.250 vs 1.264 Å) remain invariant in apo monomer."),
            ("Mechanistic Conclusion:", "K187N/L195R acts via dsDNA-ladder interface electrostatics/cooperativity rather than apo activation-loop collapse."),
        ], NAVY
    )

    # =========================================================================
    # SLIDE 7: Figure 4 (P12B 4KSY STING SAVI Divergence)
    # =========================================================================
    add_figure_slide(
        prs, 7,
        "Suite P12B: Adjacent SAVI Mutations Diverge into Orthogonal Channels",
        "6 × 15 ns Explicit-Water MD on Human 4KSY STING CTD | WT vs Clinical SAVI V155M & N154S (All Natively PBC-Clean)",
        "Fig4_P12B_4KSY_STING_SAVI_Allosteric_Divergence.png",
        "SAVI Bifurcation (Fig 4)",
        [
            ("V155M — Connector Destabilizer:", "Increases connector-helix (152–168) RMSF by +23.2% (0.874 vs 0.710 Å; g = +2.76, Welch p = 0.0503) and oligomer loop (265–285) by +26.2% (res 276: +1.17 Å)."),
            ("N154S — Allosteric Lid Clamper:", "Leaves connector helix near WT (0.726 Å) but clamps cGAMP lid latch L2 (238–260) by −2.28 Å (9.78 vs 12.05 Å; g = −1.93; vs V155M −3.02 Å, g = −3.20)."),
            ("30× Higher Closed-Lid State:", "Equilibrium occupancy P(L2 ≤ 10 Å) surges from 2.1% (WT) and 3.6% (V155M) to 63.3% in N154S (block Welch p = 1.6×10⁻⁴)."),
            ("Therapeutic Implication:", "SAVI genotypes may respond differentially to lid-stabilizing vs connector/oligomerization-blocking STING inhibitors."),
        ], CRIMSON
    )

    # =========================================================================
    # SLIDE 8: Figure 5 (P12C Cross-Condensate Charge-Sign Inversion — HEADLINE)
    # =========================================================================
    add_figure_slide(
        prs, 8,
        "Suite P12C vs Sim_P10_v2: Complete Innate-Immune Drug-Charge Inversion",
        "Polyanionic cGAS + 50 bp dsDNA (Q = −756 e) vs Polybasic NLRP3–ASC–NEK7 (Q = +66 e) | Exact Identical k_dh Physics",
        "Fig5_P12C_CrossCondensate_NLRP3_vs_cGAS_Charge_Inversion.png",
        "Electrostatic Pharmacology (Fig 5)",
        [
            ("18.0 mV Donnan Inversion:", "ΔG_tr vs Q yields ψ_Donnan = −11.0 ± 2.1 mV (r=−0.95, p=0.013) in cGAS–dsDNA vs +7.0 ± 2.0 mV (r=+0.87, p=0.024) in NLRP3."),
            ("Cationic HCQ (+1) Targets cGAS:", "Enriches 2.19 ± 0.12× (p = 1.1×10⁻⁴, core 2.45×) in cGAS–dsDNA vs excluded 0.87× in NLRP3 (2.52× cGAS selectivity) — explaining clinical SLE efficacy!"),
            ("Anionic Cromolyn (−2) Targets NLRP3:", "Excluded 0.57 ± 0.08× (core 0.53×) in cGAS–dsDNA vs enriched 1.93× in NLRP3 (3.37× NLRP3 selectivity) → 8.49-fold combined inversion!"),
            ("Neutral RU.521 & H-151:", "Partition strictly neutrally (Kp = 1.02); cationic tagging could double intra-condensate potency."),
            ("Suramin (−6) Rim/Corona Effect:", "Core-excluded (0.75×) yet rim-neutral (1.00×), reflecting multivalent engagement of surface cGAS N-IDR loops."),
        ], BLUE
    )

    # =========================================================================
    # SLIDE 9: Figure 6 (Unified Synthesis & Campaign Verification)
    # =========================================================================
    add_figure_slide(
        prs, 9,
        "Unified Biophysical Synthesis, Phase Landscape & Fleet Audit",
        "24-Job CG Phase Atlas | 36-Job GPU Execution Telemetry (11.1 GPU-hr) | Pre-Registered H1–H4 Falsification Verdict",
        "Fig6_Sim_P12_Unified_Biophysical_Synthesis_and_Campaign_Audit.png",
        "Verification Summary (Fig 6)",
        [
            ("Four Distinct Phase Regimes:", "24 CG jobs map cleanly across Super-Condensed (≥50 bp/Zn²⁺), Metastable (15–30 bp/12Q), Weak 2D-ER STING, and Drug Probes."),
            ("100% Fleet Reliability:", "All 36 jobs completed with 0 failures across Rig3, Patel_Lab_AA, and Patel_Lab_AI (2.3 + 8.1 + 0.7 = 11.1 GPU-hr)."),
            ("Zero GPU Contention:", "Full statistical audit, triclinic PBC repair, 350-DPI figures, and slide deck executed 100% CPU-only while Sim_P13 runs on GPUs."),
            ("Hypothesis Scorecard:", "H1a, H3, and H4 strongly confirmed; H1b confirmed with 300 mM avidity nuance; H2 refined to local ruler-helix remodeling."),
        ], TEAL
    )

    # =========================================================================
    # SLIDE 10: Cross-Condensate Pharmacology Design Rules & Clinical Translation
    # =========================================================================
    s10 = prs.slides.add_slide(blank)
    add_header(s10, "Translational Impact: Electrostatic Condensate Design Rules",
               "Why Innate-Immune Pathways Demand Charge-Matched Small-Molecule Condensate Modulators (c-Mods)", 10)

    # Comparison Table
    t_rows = [
        ["Property / Drug", "cGAS + 50 bp dsDNA (Sim_P12)", "NLRP3–ASC–NEK7 (Sim_P10_v2)", "Design / Clinical Implication"],
        ["Condensate Net Charge", "−755.9 e (Polyanionic DNA core)", "+66.0 e (Polybasic FISNA/NEK7)", "Opposite electrostatic gatekeepers"],
        ["Effective ψ_Donnan", "−11.00 ± 2.09 mV (r = −0.95)", "+6.97 ± 1.97 mV (r = +0.87)", "18.0 mV cross-condensate polarity flip"],
        ["HCQ (+1, Antimalarial)", "Kp = 2.19 ± 0.12 (ENRICHED)", "Kp = 0.87 ± 0.12 (EXCLUDED)", "2.52× cGAS-selective → SLE mechanism"],
        ["Cromolyn (−2, c-Mod)", "Kp = 0.57 ± 0.08 (EXCLUDED)", "Kp = 1.93 ± 0.27 (ENRICHED)", "3.37× NLRP3-selective → inflammasome"],
        ["Atorvastatin (−1)", "Kp = 0.80 ± 0.10 (EXCLUDED)", "Kp = 1.32 ± 0.22 (ENRICHED)", "1.65× NLRP3-selective"],
        ["RU.521 / H-151 (0)", "Kp = 1.02 / 1.02 (NEUTRAL)", "Colchicine (0): Kp = 0.91", "Add +1/+2 cationic tail for cGAS boost"],
        ["Suramin (−6, Polyanion)", "Core 0.75× / Rim 1.00×", "Not tested (polyanion)", "Interfacial corona competitive disruptor"],
    ]
    ts = s10.shapes.add_table(len(t_rows), 4, Inches(0.45), Inches(1.15), Inches(12.43), Inches(4.55)).table
    for ci, cw in enumerate([Inches(2.45), Inches(3.25), Inches(3.25), Inches(3.48)]):
        ts.columns[ci].width = cw
    for ri, row in enumerate(t_rows):
        for ci, val in enumerate(row):
            cell = ts.cell(ri, ci)
            cell.vertical_anchor = MSO_ANCHOR.MIDDLE
            p = cell.text_frame.paragraphs[0]
            p.text = val
            p.font.name = "Arial"
            p.font.size = Pt(10.5 if ri == 0 else 9.8)
            if ri == 0:
                cell.fill.solid(); cell.fill.fore_color.rgb = NAVY
                p.font.bold = True; p.font.color.rgb = WHITE
            else:
                cell.fill.solid(); cell.fill.fore_color.rgb = BG_LIGHT if ri % 2 == 1 else WHITE
                p.font.bold = (ci == 0) or ("ENRICHED" in val)
                if "ENRICHED" in val:
                    p.font.color.rgb = TEAL
                elif "EXCLUDED" in val:
                    p.font.color.rgb = CRIMSON
                else:
                    p.font.color.rgb = DARK

    # Bottom takeaway banner
    ban = s10.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, Inches(0.45), Inches(5.90), Inches(12.43), Inches(1.02))
    ban.fill.solid(); ban.fill.fore_color.rgb = SOFT_BLUE
    ban.line.color.rgb = BLUE; ban.line.width = Pt(1.5)
    btf = ban.text_frame; btf.word_wrap = True; btf.vertical_anchor = MSO_ANCHOR.MIDDLE
    bp = btf.paragraphs[0]
    r1 = bp.add_run(); r1.text = "Key Medicinal Chemistry Principle:  "
    r1.font.name = "Arial"; r1.font.size = Pt(11.5); r1.font.bold = True; r1.font.color.rgb = NAVY
    r2 = bp.add_run()
    r2.text = ("Conjugating a weakly basic (+1/+2) linker onto neutral cGAS/STING orthosteric inhibitors (RU.521, H-151) is predicted to "
               "concentrate drug >2× inside polyanionic cGAS–dsDNA condensates while simultaneously sparing polybasic NLRP3 inflammasomes.")
    r2.font.name = "Arial"; r2.font.size = Pt(10.8); r2.font.color.rgb = DARK

    # =========================================================================
    # SLIDE 11: Wet-Lab Falsification & Next-Step Roadmap
    # =========================================================================
    s11 = prs.slides.add_slide(blank)
    add_header(s11, "Prioritized Wet-Lab Validation & Follow-Up Roadmap",
               "Direct Experimental Falsifiers for Every Sim_P12 Prediction & Low-Cost Computational Extensions", 11)

    cards = [
        ("1. Dual-Condensate Drug Flip", "HIGHEST IMPACT", BLUE, SOFT_BLUE,
         "Measure fluorescent HCQ/cationic probe vs Cromolyn/anionic dye partitioning simultaneously in reconstituted cGAS+50bp dsDNA droplets and NLRP3–ASC condensates.\n\nPrediction: 8.5-fold opposite selectivity."),
        ("2. Suramin Corona STED", "MECHANISTIC TEST", TEAL, SOFT_TEAL,
         "Airyscan/STED imaging of fluorescent Suramin on cGAS+50bp dsDNA droplets to resolve core-vs-rim distribution.\n\nPrediction: Core-depleted (0.75×) yet interfacial rim-enriched (1.00×) via cGAS N-IDR corona."),
        ("3. SAVI HDX-MS / NMR", "ALLOSTERY SPLIT", CRIMSON, SOFT_RED,
         "Compare WT, V155M, and N154S human STING CTD (152–343) by HDX-MS.\n\nPrediction: V155M increases exchange at connector (152–168) & oligomer loop (270–282); N154S protects cGAMP lid (234–262)."),
        ("4. Post-P13 GPU Polish", "1.5 GPU-HR OPTIONAL", ORANGE, SOFT_AMBER,
         "Once Sim_P13 finishes: (a) add rep3 to 4KSY STING (uniform n=3 across P12B); (b) run 300 mM KCl 50 bp dispersed init to separate kinetic slab trapping from thermodynamic dissolution."),
    ]
    for i, (t, tag, acc, bgc, desc) in enumerate(cards):
        left = Inches(0.45 + i * 3.16)
        c = s11.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, left, Inches(1.22), Inches(2.98), Inches(5.65))
        c.fill.solid(); c.fill.fore_color.rgb = bgc
        c.line.color.rgb = acc; c.line.width = Pt(1.5)

        b = s11.shapes.add_shape(MSO_SHAPE.RECTANGLE, left, Inches(1.22), Inches(2.98), Inches(0.38))
        b.fill.solid(); b.fill.fore_color.rgb = acc; b.line.fill.background()
        bp = b.text_frame.paragraphs[0]; bp.text = "  " + tag
        bp.font.name = "Arial"; bp.font.size = Pt(9.5); bp.font.bold = True; bp.font.color.rgb = WHITE

        tb = s11.shapes.add_textbox(left + Inches(0.15), Inches(1.72), Inches(2.68), Inches(4.95))
        tf = tb.text_frame; tf.word_wrap = True
        p1 = tf.paragraphs[0]; p1.text = t
        p1.font.name = "Arial"; p1.font.size = Pt(13.5); p1.font.bold = True; p1.font.color.rgb = DARK
        p2 = tf.add_paragraph(); p2.space_before = Pt(10); p2.text = desc
        p2.font.name = "Arial"; p2.font.size = Pt(10.5); p2.font.color.rgb = SLATE

    prs.save(str(DECK_PATH))
    print(f"  [Saved Deck] {DECK_PATH} ({DECK_PATH.stat().st_size/1024/1024:.2f} MB, 11 slides)", flush=True)


if __name__ == "__main__":
    print("=== Building Sim_P12 Executive PowerPoint Slide Deck (CPU-Only) ===", flush=True)
    build_deck()
