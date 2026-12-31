#!/usr/bin/env python3
"""
03_build_executive_deck_p23.py
Build Executive Presentation Deck (10-Slide 16:9 Widescreen PPTX) for Sim_P23:
Human Nav1.6 (SCN8A 8FHD) DIV S4 Epilepsy p.R1617Q & Bioelectric AIS Condensate-Gating Coupling Atlas.
Strictly CPU-only: CUDA_VISIBLE_DEVICES="" enforced before imports.
"""
import os
os.environ["CUDA_VISIBLE_DEVICES"] = ""

from pathlib import Path
from pptx import Presentation
from pptx.util import Inches, Pt
from pptx.dml.color import RGBColor
from pptx.enum.text import PP_ALIGN, MSO_ANCHOR
from pptx.enum.shapes import MSO_SHAPE

OUT_ROOT = Path(r"Z:\Matt\Sim_P23_Nav16_R1617Q_Analysis_Results")
FIG_DIR = OUT_ROOT / "figures"
OUT_PPTX = OUT_ROOT / "Sim_P23_Executive_Summary_Deck.pptx"

NAVY = RGBColor(0x1B, 0x36, 0x5D)
DARK = RGBColor(0x21, 0x25, 0x29)
SLATE = RGBColor(0x49, 0x50, 0x57)
MUTED = RGBColor(0x6C, 0x75, 0x7D)
LIGHT_BG = RGBColor(0xF8, 0xF9, 0xFA)
CARD_BG = RGBColor(0xFF, 0xFF, 0xFF)
BORDER = RGBColor(0xDE, 0xE2, 0xE6)
TEAL = RGBColor(0x00, 0x9E, 0x73)
BLUE = RGBColor(0x00, 0x72, 0xB2)
VERMILION = RGBColor(0xD5, 0x5E, 0x00)
ORANGE = RGBColor(0xE6, 0x9F, 0x00)
PURPLE = RGBColor(0x7D, 0x3C, 0x98)
WHITE = RGBColor(0xFF, 0xFF, 0xFF)


def set_bg(slide, color):
    bg = slide.background
    fill = bg.fill
    fill.solid()
    fill.fore_color.rgb = color


def add_header(slide, title, subtitle, slide_num, total_slides=10):
    bar = slide.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(0), Inches(0), Inches(13.333), Inches(0.88))
    bar.fill.solid()
    bar.fill.fore_color.rgb = NAVY
    bar.line.fill.background()

    stripe = slide.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(0), Inches(0.88), Inches(13.333), Inches(0.05))
    stripe.fill.solid()
    stripe.fill.fore_color.rgb = TEAL
    stripe.line.fill.background()

    tb = slide.shapes.add_textbox(Inches(0.45), Inches(0.09), Inches(12.2), Inches(0.45))
    tf = tb.text_frame
    tf.word_wrap = True
    tf.margin_left = tf.margin_top = tf.margin_right = tf.margin_bottom = 0
    p = tf.paragraphs[0]
    p.text = title
    p.font.name = "Arial"
    p.font.size = Pt(19.2)
    p.font.bold = True
    p.font.color.rgb = WHITE

    tb2 = slide.shapes.add_textbox(Inches(0.45), Inches(0.52), Inches(12.4), Inches(0.32))
    tf2 = tb2.text_frame
    tf2.word_wrap = True
    tf2.margin_left = tf2.margin_top = tf2.margin_right = tf2.margin_bottom = 0
    p2 = tf2.paragraphs[0]
    p2.text = subtitle
    p2.font.name = "Arial"
    p2.font.size = Pt(10.1)
    p2.font.italic = True
    p2.font.color.rgb = RGBColor(0xD6, 0xEA, 0xF8)

    ft = slide.shapes.add_textbox(Inches(0.45), Inches(7.16), Inches(11.3), Inches(0.25))
    tf_f = ft.text_frame
    tf_f.margin_left = tf_f.margin_top = 0
    pf = tf_f.paragraphs[0]
    pf.text = "Sim_P23 Executive Audit | Human Nav1.6 (SCN8A 8FHD) DIV S4 Epilepsy p.R1617Q & Bioelectric AIS Condensate-Gating Coupling (30/30 GPU Runs)"
    pf.font.name = "Arial"
    pf.font.size = Pt(8.2)
    pf.font.color.rgb = MUTED

    pg = slide.shapes.add_textbox(Inches(12.0), Inches(7.16), Inches(0.9), Inches(0.25))
    tf_p = pg.text_frame
    tf_p.margin_right = tf_p.margin_top = 0
    pp = tf_p.paragraphs[0]
    pp.alignment = PP_ALIGN.RIGHT
    pp.text = f"{slide_num} / {total_slides}"
    pp.font.name = "Arial"
    pp.font.size = Pt(8.5)
    pp.font.bold = True
    pp.font.color.rgb = NAVY


def add_kpi_card(slide, left, top, width, height, accent_color, value_txt, label_txt, sub_txt):
    card = slide.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, left, top, width, height)
    card.adjustments[0] = 0.06
    card.fill.solid()
    card.fill.fore_color.rgb = CARD_BG
    card.line.color.rgb = BORDER
    card.line.width = Pt(1.0)

    top_bar = slide.shapes.add_shape(MSO_SHAPE.RECTANGLE, left, top, width, Inches(0.08))
    top_bar.fill.solid()
    top_bar.fill.fore_color.rgb = accent_color
    top_bar.line.fill.background()

    tb = slide.shapes.add_textbox(left + Inches(0.14), top + Inches(0.13), width - Inches(0.28), height - Inches(0.18))
    tf = tb.text_frame
    tf.word_wrap = True
    tf.margin_left = tf.margin_right = tf.margin_top = tf.margin_bottom = 0

    p1 = tf.paragraphs[0]
    p1.text = value_txt
    p1.font.name = "Arial"
    p1.font.size = Pt(21.5)
    p1.font.bold = True
    p1.font.color.rgb = accent_color

    p2 = tf.add_paragraph()
    p2.space_before = Pt(3)
    p2.text = label_txt
    p2.font.name = "Arial"
    p2.font.size = Pt(10.0)
    p2.font.bold = True
    p2.font.color.rgb = DARK

    p3 = tf.add_paragraph()
    p3.space_before = Pt(2)
    p3.text = sub_txt
    p3.font.name = "Arial"
    p3.font.size = Pt(8.4)
    p3.font.color.rgb = SLATE


def add_bullet_box(slide, left, top, width, height, heading, bullets, accent=NAVY, font_size=9.1):
    box = slide.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, left, top, width, height)
    box.adjustments[0] = 0.03
    box.fill.solid()
    box.fill.fore_color.rgb = CARD_BG
    box.line.color.rgb = BORDER
    box.line.width = Pt(1.0)

    bar = slide.shapes.add_shape(MSO_SHAPE.RECTANGLE, left, top, Inches(0.08), height)
    bar.fill.solid()
    bar.fill.fore_color.rgb = accent
    bar.line.fill.background()

    tb = slide.shapes.add_textbox(left + Inches(0.18), top + Inches(0.10), width - Inches(0.28), height - Inches(0.16))
    tf = tb.text_frame
    tf.word_wrap = True
    tf.margin_left = tf.margin_right = tf.margin_top = tf.margin_bottom = 0

    p0 = tf.paragraphs[0]
    p0.text = heading
    p0.font.name = "Arial"
    p0.font.size = Pt(10.6)
    p0.font.bold = True
    p0.font.color.rgb = accent

    for b_lead, b_body in bullets:
        p = tf.add_paragraph()
        p.space_before = Pt(4)
        r1 = p.add_run()
        r1.text = "• " + b_lead + " "
        r1.font.name = "Arial"
        r1.font.size = Pt(font_size)
        r1.font.bold = True
        r1.font.color.rgb = DARK
        r2 = p.add_run()
        r2.text = b_body
        r2.font.name = "Arial"
        r2.font.size = Pt(font_size)
        r2.font.color.rgb = SLATE


def add_styled_table(slide, left, top, width, height, headers, rows, col_widths=None, font_size=8.5):
    table_shape = slide.shapes.add_table(len(rows) + 1, len(headers), left, top, width, height)
    tbl = table_shape.table
    if col_widths:
        for i, cw in enumerate(col_widths):
            tbl.columns[i].width = cw

    for c_idx, h in enumerate(headers):
        cell = tbl.cell(0, c_idx)
        cell.fill.solid()
        cell.fill.fore_color.rgb = NAVY
        cell.vertical_anchor = MSO_ANCHOR.MIDDLE
        p = cell.text_frame.paragraphs[0]
        p.text = h
        p.font.name = "Arial"
        p.font.size = Pt(font_size)
        p.font.bold = True
        p.font.color.rgb = WHITE
        p.alignment = PP_ALIGN.CENTER if c_idx > 0 else PP_ALIGN.LEFT

    for r_idx, row in enumerate(rows):
        bg_c = WHITE if r_idx % 2 == 0 else RGBColor(0xF1, 0xF5, 0xF9)
        for c_idx, val in enumerate(row):
            cell = tbl.cell(r_idx + 1, c_idx)
            cell.fill.solid()
            cell.fill.fore_color.rgb = bg_c
            cell.vertical_anchor = MSO_ANCHOR.MIDDLE
            p = cell.text_frame.paragraphs[0]
            p.text = str(val)
            p.font.name = "Arial"
            p.font.size = Pt(font_size)
            p.font.bold = (c_idx == 0)
            p.font.color.rgb = DARK
            p.alignment = PP_ALIGN.CENTER if c_idx > 0 else PP_ALIGN.LEFT
    return table_shape


def add_figure_slide(prs, title, subtitle, fig_name, takeaways_title, bullets, accent, slide_num):
    slide = prs.slides.add_slide(prs.slide_layouts[6])
    set_bg(slide, LIGHT_BG)
    add_header(slide, title, subtitle, slide_num)

    img_path = str(FIG_DIR / fig_name)
    pic = slide.shapes.add_picture(img_path, Inches(0.30), Inches(1.05), width=Inches(9.18))
    if pic.height > Inches(5.96):
        scale = Inches(5.96) / pic.height
        pic.height = Inches(5.96)
        pic.width = int(pic.width * scale)

    add_bullet_box(slide, Inches(9.60), Inches(1.05), Inches(3.43), Inches(5.95),
                   takeaways_title, bullets, accent=accent, font_size=8.8)
    return slide


def main():
    prs = Presentation()
    prs.slide_width = Inches(13.333)
    prs.slide_height = Inches(7.5)

    # ================================================================
    # SLIDE 1: TITLE SLIDE
    # ================================================================
    s1 = prs.slides.add_slide(prs.slide_layouts[6])
    set_bg(s1, NAVY)

    stripe1 = s1.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(0), Inches(0), Inches(0.22), Inches(7.5))
    stripe1.fill.solid()
    stripe1.fill.fore_color.rgb = TEAL
    stripe1.line.fill.background()

    badge = s1.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, Inches(0.75), Inches(0.80), Inches(5.30), Inches(0.42))
    badge.adjustments[0] = 0.25
    badge.fill.solid()
    badge.fill.fore_color.rgb = RGBColor(0x13, 0x28, 0x47)
    badge.line.color.rgb = TEAL
    badge.line.width = Pt(1.2)
    p_b = badge.text_frame.paragraphs[0]
    p_b.text = "SIM_P23 MULTI-GPU CAMPAIGN | CPU-ONLY VERIFIED AUDIT"
    p_b.font.name = "Arial"
    p_b.font.size = Pt(10)
    p_b.font.bold = True
    p_b.font.color.rgb = RGBColor(0x7F, 0xE5, 0xC8)
    p_b.alignment = PP_ALIGN.CENTER

    tb_t = s1.shapes.add_textbox(Inches(0.75), Inches(1.42), Inches(11.9), Inches(1.85))
    tf_t = tb_t.text_frame
    tf_t.word_wrap = True
    p_t = tf_t.paragraphs[0]
    p_t.text = "Human Nav1.6 (SCN8A 8FHD) DIV S4 Epilepsy p.R1617Q &\nBioelectric AIS Condensate-Gating Coupling Atlas"
    p_t.font.name = "Arial"
    p_t.font.size = Pt(27.5)
    p_t.font.bold = True
    p_t.font.color.rgb = WHITE

    p_sub = tf_t.add_paragraph()
    p_sub.space_before = Pt(11)
    p_sub.text = "30/30 GPU Trajectories (840 ns: 300 ns All-Atom 8FHD DIV VSD + POPC PME & 540 ns Exact-Debye AIS CG) Bridged to Layer 4–5 Cortical Patch-Clamp Electrophysiology"
    p_sub.font.name = "Arial"
    p_sub.font.size = Pt(13.0)
    p_sub.font.color.rgb = RGBColor(0xD6, 0xEA, 0xF8)

    kpis_s1 = [
        ("30 / 30", "GPU Jobs Completed", "0 errors | 840.0 ns MD | 40.86 GPU-h across 3 CUDA nodes", TEAL),
        ("+3.40 / +4.02 Å", "WT DIV S4 Inward Stroke", "Anionic -40e battery pulls R1626 (R4) across F1561 (p=0.031*)", BLUE),
        ("+4.63 / +5.02 Å", "R1617Q Coupling Flip", "2x2 Genotype x Condensate interaction (p=0.0036**; -1.12e charge)", VERMILION),
        ("2,410x | 0 Sink", "PIP2 AIS Triad & AEDs", "CK2 -15.1 mV battery; Relutrigine/Cenobamate |dG| <= 0.23 kJ/mol", ORANGE),
    ]
    for i, (val, lbl, sub, col) in enumerate(kpis_s1):
        add_kpi_card(s1, Inches(0.75 + i * 3.02), Inches(4.25), Inches(2.86), Inches(1.88), col, val, lbl, sub)

    tb_f1 = s1.shapes.add_textbox(Inches(0.75), Inches(6.55), Inches(11.9), Inches(0.5))
    pf1 = tb_f1.text_frame.paragraphs[0]
    pf1.text = "Cryo-EM Template: Human Nav1.6 8FHD Chain A (1515–1645, DIV S1–S4)  |  Exact Debye λ_D = 0.7785 nm @ 150 mM / 310.15 K  |  Cross-Compared vs Sim_P22 (4G7V Ci-VSP) & L4–5 R1617Q Mice"
    pf1.font.name = "Arial"
    pf1.font.size = Pt(9.8)
    pf1.font.color.rgb = RGBColor(0xAD, 0xB5, 0xBD)

    # ================================================================
    # SLIDE 2: EXECUTIVE SUMMARY & FOUR HEADLINE BREAKTHROUGHS
    # ================================================================
    s2 = prs.slides.add_slide(prs.slide_layouts[6])
    set_bg(s2, LIGHT_BG)
    add_header(s2, "Executive Summary: Four Quantitative Biophysical Breakthroughs",
               "Direct all-atom proof that AIS condensates act as Donnan batteries gating human Nav1.6 DIV S4—and that epilepsy p.R1617Q severs coupling", 2)

    add_bullet_box(s2, Inches(0.42), Inches(1.08), Inches(6.15), Inches(5.90),
                   "All-Atom DIV VSD Gating & Electrostatics (Suite P23B — 12 x 25 ns PME)", [
                       ("1. Anionic Condensates Pull WT DIV S4 +3.40 Å (+4.02 Å Cα) Inward:", "Wetting a -40e condensate onto POPC + human 8FHD DIV VSD generates -37.1 mV Nernst-Donnan potential (4.61x K+, 0.32x Cl-), doubles inward core E_z (+179 -> +348 mV/nm), and pulls R1626 (R4) +4.43 Å across the F1561 plug (-0.59 -> +3.85 Å; p=0.031* Cα)."),
                       ("2. Cationic (+40e) Polarity Reversal Restores Outward Deployment:", "Flipping condensate charge to +40e (+44.7 mV, 3.35x Cl-, 0.16x K+) restores WT DIV S4 to -7.71 Å (3.12 Å Cζ / 3.65 Å Cα separation vs Anionic; 81.8 mV bipolar Donnan swing, F=215.5, p=3.0e-6***)."),
                       ("3. Epilepsy p.R1617Q Retracts S4 +2.26 Å at Rest & Inverts Coupling:", "Neutralizing R1 unpins E1551 (+2.60 Å), retracting Bare DIV S4 inward by +2.26 Å (p=0.0038**, g=+9.23; Cα +2.09 Å, p=0.031*) and dropping extracellular gating charge from 3.97e to 2.85e (p=5.0e-6***). Under an identical -39.0 mV anionic battery, R1617Q shifts -1.23 Å opposite (+4.63 Å Cζ / +5.02 Å Cα interaction, p=0.0036**)!"),
                       ("4. 4.8x Amplification Over Ci-VSP (Sim_P22 4G7V):", "5-Arg subthreshold human Nav1.6 DIV S4 responds 4.8x more strongly (+3.40 Å vs +0.71 Å) than 4-Arg high-threshold Ci-VSP."),
                   ], accent=BLUE, font_size=8.95)

    add_bullet_box(s2, Inches(6.76), Inches(1.08), Inches(6.15), Inches(5.90),
                   "AIS Microdomain Switches, AED Access & Cortical Ephys (P23A, P23C & L4–5)", [
                       ("5. Kinase-Tuned 22.9 mV AIS Donnan Dipole (Suite P23A):", "CK2 4pS phosphorylation of the Nav1.6 II–III AnkG-binding loop deepens AIS Donnan voltage from -11.47 to -15.13 mV (+10.7 pp AnkG wetting), while PKA 4pS on the C-tail releases FGF14 20.9x (Kp: 446.5x -> 21.3x, ddG = +7.84 kJ/mol)."),
                       ("6. PIP2 (-0.4 e/nm2) Ignites 2,410x AIS Triad Cooperativity:", "Combining PIP2-rich AIS membrane with Nav1.6_4pS + AnkG + AKAP5 drives Kp = 2,410x (84.3% mass in 0-20 nm, dG = -20.1 kJ/mol), completely abolished by the 300 mM high-salt falsifier (Kp = 0.992x, +0.42 mV)."),
                       ("7. Zero-Sink AIS Permeation of Neutral I_NaP Drugs (Suite P23C):", "Relutrigine/Prax-562 (0.915), NBI-921352 (0.926), Phenytoin (1.002), Cenobamate (1.027), and GS967 (1.053) cross Nav1.6_4pS+AnkG brushes barrier-free (|dG| <= 0.23 kJ/mol), while cationic Lidocaine (+1e) enriches 1.24x at the inner leaflet."),
                       ("8. Translational Bridge to Layer 4–5 R1617Q Mouse Patch-Clamp:", "Directly explains subthreshold ramp ignition (-53.2 mV RMP -> -50.9 mV threshold), 70-spike ~93 Hz bursting, and nominates Relutrigine & Cenobamate."),
                   ], accent=TEAL, font_size=8.95)

    # ================================================================
    # SLIDE 3: CAMPAIGN ARCHITECTURE & METHODOLOGICAL AUDITS
    # ================================================================
    s3 = prs.slides.add_slide(prs.slide_layouts[6])
    set_bg(s3, LIGHT_BG)
    add_header(s3, "Campaign Architecture & Three Independent CPU Methodological Audits",
               "30/30 GPU simulations verified on CPU (CUDA_VISIBLE_DEVICES=\"\") | Coordinate, Poisson, and PBC rigor established", 3)

    headers_s3 = ["Suite", "Biophysical Engine", "Jobs & Sampling", "System Scale", "Physical Calibration", "CPU Audit Status"]
    rows_s3 = [
        ["Suite P23A", "CALVADOS-2 2D-PM Bioelectric CG", "12 x 30 ns (360 ns)", "8,960 - 11,488 beads", "310.15 K, pH 7.4, ld=0.551-1.231 nm", "12 / 12 Exact Match"],
        ["Suite P23B (WT)", "Amber14 + POPC + 8FHD DIV PME", "6 x 25 ns (3 cond x n=2)", "45,156 - 45,896 atoms", "100 mM KCl, 1 bar, VSD 100% free", "6 / 6 Match | 0 PBC Tears"],
        ["Suite P23B (R1617Q)", "Amber14 + POPC + 8FHD DIV PME", "6 x 25 ns (incl. P23B_12)", "45,172 - 46,174 atoms", "ARG-1617-GLN, exact electroneutrality", "6 / 6 Match | 0 PBC Tears"],
        ["Suite P23C", "CALVADOS-2 AIS Drug-Tracer CG", "6 x 30 ns (180 ns)", "9,112 beads (60 drug)", "5 neutral AEDs (0e) + Lidocaine (+1e)", "6 / 6 Match | 5-blk SEMs"],
    ]
    add_styled_table(s3, Inches(0.42), Inches(1.08), Inches(12.50), Inches(2.25), headers_s3, rows_s3,
                     col_widths=[Inches(1.65), Inches(2.35), Inches(1.90), Inches(1.85), Inches(2.65), Inches(2.10)], font_size=8.6)

    add_bullet_box(s3, Inches(0.42), Inches(3.52), Inches(12.50), Inches(3.45),
                   "Three High-Value Biophysical & Statistical Audits Resolved From Raw .npz Trajectories", [
                       ("Audit 1 — Eliminating Arg1617 CZ vs. Gln1617 CD Side-Chain Reach Bias:", "Because Gln1617 CD is 2 covalent bonds shorter than Arg1617 CZ, we re-evaluated 4 orthogonal coordinates: 5-locus CZ/CD, conserved R2–R5 CZ (identical guanidinia), pure 1617–1629 backbone CA, and 3D S1–S3 Kabsch-aligned dz. Pure backbone CA shows an even stronger WT anionic stroke (+4.02 Å, p=0.031*) and 2x2 interaction (+5.02 Å, p=0.0036**), proving 93% (+2.09 / +2.26 Å) of R1617Q's baseline shift is genuine transmembrane helix translation."),
                       ("Audit 2 — Periodic FFT-Poisson vs. Open-Boundary Cumsum Integration:", "Single K+ wraps across z = +/-Lz/2 inject linear dipole slopes into open-boundary cumsum integration (`delta_Vm_intra_ext_mV`). Solving exact periodic 1D FFT-Poisson matching PME boundary conditions alongside thermodynamic Nernst–Donnan psi_K/Cl proves rock-solid replicate consistency (WT -37.1 vs R1617Q -39.0 mV, p=0.80 null; 81.8 mV bipolar swing, p=3.0e-6***)."),
                       ("Audit 3 — Chain-Continuity PBC Unwrapping, Electroneutrality & Stationarity:", "All 3,000 PME VSD frames have max CA–CA bond <= 4.12 Å (0 tears), S1–S3 RMSD 1.37–2.27 Å, net system charge |Q| <= 0.0002 e, and early (5–12.5 ns) vs. late (12.5–25 ns) S4 stationarity r = 0.969."),
                   ], accent=VERMILION, font_size=9.0)

    # ================================================================
    # SLIDES 4-9: EMBEDDED 350-DPI PUBLICATION FIGURES 1 TO 6
    # ================================================================
    add_figure_slide(
        prs,
        "Discovery 1: 2x3 Factorial Human Nav1.6 DIV S4 Gating & R1617Q Inversion",
        "Suite P23B (12 x 25 ns All-Atom POPC + 8FHD DIV VSD PME) | Anionic condensates pull WT S4 +3.40 Å inward; R1617Q breaks & inverts coupling",
        "Fig1_P23B_Human_Nav16_DIV_S4_R1617Q_2x3_Factorial_Gating_Discovery.png",
        "Key Factorial Results (Tables 2–4)", [
            ("WT Anionic Stroke:", "-40e battery pulls DIV S4 +3.40 Å inward (CZ p=0.047*; pure CA +4.02 Å, p=0.031*; pooled p=0.013*)."),
            ("R1626 (R4) Plug Crossing:", "WT R1626 CA moves +4.43 Å from above F1561 (-0.59 Å) into the intracellular vestibule (+3.85 Å)!"),
            ("R1617Q Baseline Defect:", "Bare R1617Q is already retracted +2.26 Å inward (p=0.0038**) with -1.12e less charge above F1561 (p=5.0e-6***)."),
            ("4.63 / 5.02 Å Inversion:", "R1617Q shifts -1.23 Å opposite under -40e (2x2 interaction p=0.0056** CZ; p=0.0036** CA)."),
        ], BLUE, 4
    )

    add_figure_slide(
        prs,
        "Discovery 2: PME Electrostatics, Nernst–Donnan Invariance & Core E-Field",
        "Suite P23B Electrostatics Post-Analysis | ~80 mV bipolar Donnan battery is 100% intact in R1617Q (p=0.80) and doubles core inward E_z",
        "Fig2_P23B_PME_Poisson_Electrostatics_Donnan_and_EField_Decomposition.png",
        "Electrostatic Proofs (Tables 2–4)", [
            ("Counterion Focusing:", "-40e concentrates K+ to 0.65 M (4.48x, Cl- 0.30x); +40e concentrates Cl- to 0.66 M (3.48x, K+ 0.22x)."),
            ("81.8 mV Bipolar Battery:", "Condensate F(2,6) = 215.5, p = 3.0e-6***; WT (-37.1 mV) and R1617Q (-39.0 mV) batteries are identical (p=0.80)."),
            ("Dielectric Cancellation:", "Periodic FFT-Poisson resolves +/-3 V POPC headgroup vs TIP3P-FB water dipole cancellation."),
            ("2x Core Electric Field:", "Anionic wetting surges inward ion+condensate E_z to +348 (WT) and +509 mV/nm (R1617Q, F=19.2, p=0.0025**)."),
        ], TEAL, 5
    )

    add_figure_slide(
        prs,
        "Discovery 3: 3D VSD Allostery, Coordinate Rigor & 4.8x Gain Over Ci-VSP",
        "Suite P23B 131-Residue 3D Mechanics + Sim_P22 (4G7V) Cross-Campaign Audit | Why R1617Q unpins E1551 and human DIV S4 amplifies Donnan voltage",
        "Fig3_P23B_3D_VSD_Allostery_PerResidue_RMSF_and_SimP22_Comparison.png",
        "Structural Mechanics (Tables 3, 7)", [
            ("Intact S1–S3 Bundle:", "All 12 trajectories preserve crisp four-helix VSD fold (S1–S3 RMSD 1.37–2.27 Å; localized loop breathing)."),
            ("4/4 Coordinate Consensus:", "CZ/CD (+4.63 Å), R2–R5 CZ (+3.91 Å), CA (+5.02 Å), and S1–S3 aligned dz (+3.25 Å) all confirm the flip."),
            ("E1551 Anchor Loss:", "R1617Q widens 1617–Glu1551 CA–CA by +2.60 Å (14.55 -> 17.16 Å) and tilts Bare S4 (19.7 vs 11.1 deg)."),
            ("4.8x Human Nav1.6 Gain:", "5-Arg subthreshold Nav1.6 DIV S4 (+3.40 Å) out-strokes 4-Arg Ci-VSP 4G7V (+0.71 Å) by 4.8x!"),
        ], VERMILION, 6
    )

    add_figure_slide(
        prs,
        "Discovery 4: AIS 2D-PM Kinase Switches, CK2 Battery & 2,410x PIP2 Triad",
        "Suite P23A (12 x 30 ns Exact-lambda_D 2D-PM AIS CG) | PKA tunes FGF14 21x, CK2 generates -15.1 mV, and PIP2 ignites AKAP5 triad assembly",
        "Fig4_P23A_AIS_2DPM_Condensate_Wetting_Kinase_and_PIP2_Switches.png",
        "AIS Microdomain Laws (Table 5)", [
            ("PKA 20.9x FGF14 Switch:", "C-tail PKA 4pS drops FGF14 Kp from 446.5x to 21.3x (ddG = +7.84 kJ/mol), dynamically tuning AIS retention."),
            ("CK2 -15.1 mV Generator:", "II–III loop CK2 4pS deepens AIS Donnan voltage from -11.47 to -15.13 mV and lifts AnkG 20-nm mass 57% -> 68%."),
            ("2,410x PIP2 AIS Triad:", "PIP2 (-0.4 e/nm2, 100 mM) surges Nav1.6–AnkG–AKAP5 Kp from 1.90x to 2,410x (84.3% wet mass, -20.1 kJ/mol)."),
            ("300 mM Salt Falsifier:", "High salt (ld=0.551 nm) collapses Kp to 0.992x and V_D to +0.42 mV; Slab/Disp parity dV_D = 0.32 mV."),
        ], ORANGE, 7
    )

    add_figure_slide(
        prs,
        "Discovery 5: Zero-Sink AIS Permeation of Clinical Persistent-Na+ Drugs",
        "Suite P23C (6 x 30 ns Exact-lambda_D AIS Drug Partitioning) | Neutral I_NaP blockers traverse phosphorylated AIS condensates without trapping",
        "Fig5_P23C_Precision_Epilepsy_AED_AIS_Partitioning_and_Thermodynamics.png",
        "AIS Pharmacology Rules (Table 6)", [
            ("Barrier-Free Neutral AEDs:", "Cenobamate (1.027), Phenytoin (1.002), GS967 (1.053), NBI-921352 (0.926), and Relutrigine (0.915) show |dG| <= 0.23 kJ/mol."),
            ("Donnan-Immune Delivery:", "Zero net charge (Q=0) renders Relutrigine & Cenobamate 100% immune to PKA/CK2 AIS Donnan swings."),
            ("Cationic Lidocaine (+1e):", "Enriches to Kp = 1.112x overall and 1.238x in the direct 3–9 nm inner-leaflet brush (dG = -0.28 kJ/mol)."),
            ("Pore vs DIV-VSD Choice:", "Pore I_NaP blockers (Relutrigine, Cenobamate) avoid R1617Q binding-site loss that threatens DIV-VSD sulfonamides."),
        ], PURPLE, 8
    )

    add_figure_slide(
        prs,
        "Translational Bridge to Layer 4–5 R1617Q Cortical Patch-Clamp & QC Atlas",
        "Connecting atomistic DIV S4 retraction & broken CK2-AnkG braking directly to Scn8a R1617Q/+ L4–5 ramp hyperexcitability (2025_9_11msy_0001.abf)",
        "Fig6_Translational_R1617Q_Layer45_Electrophysiology_Bridge_and_Master_Synthesis.png",
        "Electrophysiology Bridge (Table 8)", [
            ("2.29 mV Ramp Trigger:", "L4–5 R1617Q RMP (-53.19 mV) sits 2.29 mV below ramp threshold (-50.90 mV) inside the expanded I_NaP window."),
            ("70-Spike ~93 Hz Burst:", "+2.26 Å S4 retraction & -1.12e charge loss impair fast inactivation, driving 70 spikes (956 V/s upstroke, ISI 10.7 ms)."),
            ("Lost Homeostatic Brake:", "Severed CK2-AnkG anionic coupling (+4.63 Å flip) removes physiological AIS inactivation damping."),
            ("Falsifiable Slice Tests:", "CK2 inhibitor CX-4945 predicts 4–7 mV WT V1/2,inact shift vs blunted/inverted R1617Q response; Relutrigine rescue."),
        ], NAVY, 9
    )

    # ================================================================
    # SLIDE 10: WET-LAB FALSIFICATION ROADMAP & DELIVERABLE ARCHIVE
    # ================================================================
    s10 = prs.slides.add_slide(prs.slide_layouts[6])
    set_bg(s10, LIGHT_BG)
    add_header(s10, "Wet-Lab Electrophysiology Falsification Roadmap & Deliverable Archive",
               "Testable Layer 4–5 patch-clamp predictions + complete CPU-verified file manifest in Z:\\Matt\\Sim_P23_Nav16_R1617Q_Analysis_Results\\", 10)

    headers_s10 = ["Perturbation / Assay", "Target Biophysical Switch", "Predicted WT L4–5 Response", "Predicted R1617Q L4–5 Response"]
    rows_s10 = [
        ["CK2 Inhibition (CX-4945)", "Discharges -15.1 mV II–III/AnkG battery", "-4 to -7 mV hyperpolarizing h_inf shift", "Blunted or opposite (<1.5 mV) shift (Double-Dissociation!)"],
        ["PKA Activation (Forskolin)", "Nav1.6 C-tail 4pS -> 20.9x FGF14 release", "Reduces FGF14-mediated AIS inactivation brake", "Compounds R1617Q persistent Na+ ramp current"],
        ["Relutrigine / Cenobamate", "Q=0 barrier-free AIS access -> Pore I_NaP", "Modest threshold shift; preserves single AP", "Collapses 70-spike ramp burst & subthreshold I_NaP"],
        ["DIV-VSD Sulfonamide (NBI-921352)", "Binds extracellular DIV S4 Arg pocket", "Potent state-dependent Nav1.6 inhibition", "Right-shifted IC50 due to missing R1617 counterion"],
    ]
    add_styled_table(s10, Inches(0.42), Inches(1.08), Inches(12.50), Inches(2.55), headers_s10, rows_s10,
                     col_widths=[Inches(2.35), Inches(2.85), Inches(3.40), Inches(3.90)], font_size=8.6)

    add_bullet_box(s10, Inches(0.42), Inches(3.85), Inches(6.10), Inches(3.10),
                   "Summary of Bioelectric Channel-Condensate Rules", [
                       ("Rule 1 — Mammalian DIV S4 Is a Condensate Sensor:", "With 5 gating arginines poised 0.59 Å above F1561, human Nav1.6 DIV S4 translates ~38 mV AIS Donnan potentials into 3.4–4.0 Å gating strokes (4.8x stronger than Ci-VSP)."),
                       ("Rule 2 — Channelopathies Can Break Condensate Coupling:", "Even when the AIS condensate battery is 100% intact (-39 mV), losing R1 (p.R1617Q) unpins the outer S4 register and inverts mechanical transduction (+4.63 / +5.02 Å interaction)."),
                       ("Rule 3 — Neutral I_NaP Drugs Bypass AIS Electrostatics:", "Zero-charge pore modulators (Relutrigine, Cenobamate) cross phosphorylated AIS brushes without Donnan drift."),
                   ], accent=TEAL, font_size=8.9)

    add_bullet_box(s10, Inches(6.78), Inches(3.85), Inches(6.14), Inches(3.10),
                   "Verified Deliverable Suite (100% CPU-Only Execution)", [
                       ("Technical Report:", "Sim_P23_Comprehensive_Technical_Analysis_Report.md (full derivations, ANOVA & L4–5 bridge)."),
                       ("8 Master CSV Tables:", "Table1 (30-job audit) through Table8 (L4–5 cortical patch-clamp bridge)."),
                       ("6 x 350-DPI Figures:", "Fig1–Fig6 in 350-DPI PNG + vector PDF (Type 42 fonts, visually audited)."),
                       ("Reproducible Scripts:", "scripts/01_extract_and_audit_p23.py, 02_generate_figures_p23.py, 03_build_executive_deck_p23.py (CUDA_VISIBLE_DEVICES=\"\" — Sim_P24–P26 GPUs untouched)."),
                   ], accent=NAVY, font_size=8.9)

    prs.save(str(OUT_PPTX))
    print(f"Saved 10-slide executive presentation deck: {OUT_PPTX} ({OUT_PPTX.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
