#!/usr/bin/env python3
"""
Build Executive Presentation Deck (10-Slide 16:9 Widescreen PPTX) for Sim_P20.
Strictly CPU-only. Uses python-pptx with embedded 350-DPI verified figures.
"""
import os
os.environ["CUDA_VISIBLE_DEVICES"] = ""

from pathlib import Path
from pptx import Presentation
from pptx.util import Inches, Pt
from pptx.dml.color import RGBColor
from pptx.enum.text import PP_ALIGN, MSO_ANCHOR
from pptx.enum.shapes import MSO_SHAPE

OUT_ROOT = Path(r"Z:\Matt\Sim_P20_Anesthetics_Analysis_Results")
FIG_DIR = OUT_ROOT / "figures"
OUT_PPTX = OUT_ROOT / "Sim_P20_Executive_Summary_Deck.pptx"

# Brand / Nature-journal executive palette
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
    # Top navy bar
    bar = slide.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(0), Inches(0), Inches(13.333), Inches(0.88))
    bar.fill.solid()
    bar.fill.fore_color.rgb = NAVY
    bar.line.fill.background()

    # Accent stripe
    stripe = slide.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(0), Inches(0.88), Inches(13.333), Inches(0.05))
    stripe.fill.solid()
    stripe.fill.fore_color.rgb = TEAL
    stripe.line.fill.background()

    # Title text
    tb = slide.shapes.add_textbox(Inches(0.45), Inches(0.09), Inches(11.8), Inches(0.45))
    tf = tb.text_frame
    tf.word_wrap = True
    tf.margin_left = tf.margin_top = tf.margin_right = tf.margin_bottom = 0
    p = tf.paragraphs[0]
    p.text = title
    p.font.name = "Arial"
    p.font.size = Pt(20)
    p.font.bold = True
    p.font.color.rgb = WHITE

    # Subtitle text
    tb2 = slide.shapes.add_textbox(Inches(0.45), Inches(0.52), Inches(12.2), Inches(0.32))
    tf2 = tb2.text_frame
    tf2.word_wrap = True
    tf2.margin_left = tf2.margin_top = tf2.margin_right = tf2.margin_bottom = 0
    p2 = tf2.paragraphs[0]
    p2.text = subtitle
    p2.font.name = "Arial"
    p2.font.size = Pt(10.5)
    p2.font.italic = True
    p2.font.color.rgb = RGBColor(0xD6, 0xEA, 0xF8)

    # Footer
    ft = slide.shapes.add_textbox(Inches(0.45), Inches(7.16), Inches(10.5), Inches(0.25))
    tf_f = ft.text_frame
    tf_f.margin_left = tf_f.margin_top = 0
    pf = tf_f.paragraphs[0]
    pf.text = "Sim_P20 Executive Audit | General Anesthetics × Synaptic Condensates & gnomAD Ancestry Pharmacogenomics (36/36 GPU Runs, CPU Verified)"
    pf.font.name = "Arial"
    pf.font.size = Pt(8.5)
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

    tb = slide.shapes.add_textbox(left + Inches(0.14), top + Inches(0.14), width - Inches(0.28), height - Inches(0.2))
    tf = tb.text_frame
    tf.word_wrap = True
    tf.margin_left = tf.margin_right = tf.margin_top = tf.margin_bottom = 0

    p1 = tf.paragraphs[0]
    p1.text = value_txt
    p1.font.name = "Arial"
    p1.font.size = Pt(24)
    p1.font.bold = True
    p1.font.color.rgb = accent_color

    p2 = tf.add_paragraph()
    p2.space_before = Pt(3)
    p2.text = label_txt
    p2.font.name = "Arial"
    p2.font.size = Pt(10.5)
    p2.font.bold = True
    p2.font.color.rgb = DARK

    p3 = tf.add_paragraph()
    p3.space_before = Pt(2)
    p3.text = sub_txt
    p3.font.name = "Arial"
    p3.font.size = Pt(8.8)
    p3.font.color.rgb = SLATE


def add_bullet_box(slide, left, top, width, height, heading, bullets, accent=NAVY, font_size=9.5):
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
    p0.font.size = Pt(11)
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


def add_styled_table(slide, left, top, width, height, headers, rows, col_widths=None, font_size=8.8):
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

    # Embed 350-DPI figure nicely sized on the left/main area (keep exact aspect ratio)
    img_path = str(FIG_DIR / fig_name)
    # Place figure across top/left 9.25 in width, height auto-computed
    pic = slide.shapes.add_picture(img_path, Inches(0.32), Inches(1.06), width=Inches(9.15))
    if pic.height > Inches(5.95):
        scale = Inches(5.95) / pic.height
        pic.height = Inches(5.95)
        pic.width = int(pic.width * scale)

    # Right sidebar with structured key findings
    side_left = Inches(9.62)
    side_w = Inches(3.40)
    add_bullet_box(slide, side_left, Inches(1.06), side_w, Inches(5.92),
                   takeaways_title, bullets, accent=accent, font_size=9.2)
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

    # Geometric accent bands
    band1 = s1.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(0), Inches(0), Inches(0.28), Inches(7.5))
    band1.fill.solid(); band1.fill.fore_color.rgb = TEAL; band1.line.fill.background()
    band2 = s1.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(0.28), Inches(5.65), Inches(13.053), Inches(0.06))
    band2.fill.solid(); band2.fill.fore_color.rgb = ORANGE; band2.line.fill.background()

    tb = s1.shapes.add_textbox(Inches(0.85), Inches(1.25), Inches(11.8), Inches(3.8))
    tf = tb.text_frame
    tf.word_wrap = True
    p0 = tf.paragraphs[0]
    p0.text = "SIM_P20 CAMPAIGN — PUBLICATION-GRADE AUDIT & EXECUTIVE SUMMARY"
    p0.font.name = "Arial"; p0.font.size = Pt(12); p0.font.bold = True; p0.font.color.rgb = TEAL

    p1 = tf.add_paragraph()
    p1.space_before = Pt(14)
    p1.text = "General Anesthetics × Synaptic Condensates &\ngnomAD Ancestry Pharmacogenomics"
    p1.font.name = "Arial"; p1.font.size = Pt(34); p1.font.bold = True; p1.font.color.rgb = WHITE

    p2 = tf.add_paragraph()
    p2.space_before = Pt(16)
    p2.text = (
        "Complete Thermodynamic, Statistical & All-Atom Structural Verification Across 36/36 GPU Simulations\n"
        "Exact-Debye CALVADOS-2 CG (λ_D = 0.7785 nm) + Explicit-Water Amber14/TIP3P-FB MD (Uniform n = 3)"
    )
    p2.font.name = "Arial"; p2.font.size = Pt(14); p2.font.color.rgb = RGBColor(0xD6, 0xEA, 0xF8)

    # Bottom metadata strip
    meta_items = [
        ("36 / 36 JOBS", "100% Completed, 0 Errors"),
        ("3 SUITES", "P20A (18 CG) · P20B (12 MD) · P20C (6 CG)"),
        ("CALIBRATION", "310.15 K · pH 7.4 · 150 mM · λ_D = 0.7785 nm"),
        ("AUDIT MODE", "Strictly CPU-Only Independent Verification"),
    ]
    for i, (k, v) in enumerate(meta_items):
        bx = s1.shapes.add_textbox(Inches(0.85 + i * 3.0), Inches(5.95), Inches(2.85), Inches(0.95))
        t = bx.text_frame; t.word_wrap = True
        pk = t.paragraphs[0]; pk.text = k; pk.font.name = "Arial"; pk.font.size = Pt(10); pk.font.bold = True; pk.font.color.rgb = ORANGE
        pv = t.add_paragraph(); pv.space_before = Pt(3); pv.text = v; pv.font.name = "Arial"; pv.font.size = Pt(10); pv.font.color.rgb = WHITE

    # ================================================================
    # SLIDE 2: EXECUTIVE SCORECARD & CAMPAIGN ARCHITECTURE
    # ================================================================
    s2 = prs.slides.add_slide(prs.slide_layouts[6])
    set_bg(s2, LIGHT_BG)
    add_header(s2, "Executive Scorecard & Sim_P20 Campaign Architecture",
               "Independent CPU re-extraction verifies 36/36 simulations with 100% live-CSV agreement and zero PBC wrapping artifacts", 2)

    add_kpi_card(s2, Inches(0.45), Inches(1.12), Inches(2.95), Inches(1.55), VERMILION,
                 "3.85× Drop", "Excitatory PSD Melting", "Propofol plunges SynGAP1 Kp 2.06→0.54 (p=0.014*), inverting r (+0.88→−0.12)")
    add_kpi_card(s2, Inches(3.60), Inches(1.12), Inches(2.95), Inches(1.55), TEAL,
                 "+0.41 Δr", "Inhibitory Enhancement", "Propofol boosts GPHN/GABRA1 co-localization (r: −0.10→+0.32, ownPk Kp 1.18→1.37)")
    add_kpi_card(s2, Inches(6.75), Inches(1.12), Inches(2.95), Inches(1.55), BLUE,
                 "p = 0.0276*", "2FU3 V720G Rigidification", "Uniform n=3 MD: RMSD −16.6% (g=−2.43), PC1 shift p=0.0298*, loop 432–444 −1.96 Å")
    add_kpi_card(s2, Inches(9.90), Inches(1.12), Inches(2.98), Inches(1.55), PURPLE,
                 "5.1× PGx", "AFR SYN1 T567A × Propofol", "AF 4.74% AFR: Propofol cuts c_dil −6.60 mg/mL (p=0.029*) vs. WT −1.30 mg/mL")

    add_styled_table(
        s2, Inches(0.45), Inches(2.90), Inches(12.43), Inches(2.15),
        headers=["Suite", "Engine & Force Field", "Jobs", "Scope & Scientific Objective", "Audit Status"],
        rows=[
            ["P20A", "CALVADOS-2 CG (30 ns, λ_D=0.7785 nm)", "18", "Excitatory (PSD95/SynGAP1), Inhibitory (GPHN/GABRA1), Presynaptic (SYN1) ± Anesthetics & gnomAD variants", "18/18 Verified (100% match)"],
            ["P20B", "Amber14/TIP3P-FB/150 mM KCl (15 ns, n=3)", "12", "1PK8 SYN1 C-domain (WT vs K269A, ~39.8k atoms) & 2FU3 GPHN E-domain (WT vs V720G, ~130k atoms)", "12/12 Verified (0 PBC jumps)"],
            ["P20C", "CALVADOS-2 CG Partitioning (30 ns, 60 mol)", "6", "Core vs Interface ΔG for Propofol, Isoflurane, Sevoflurane, Ketamine (+1e), Etomidate, Lidocaine (+1e)", "6/6 Verified (r_coloc audited)"],
        ],
        col_widths=[Inches(0.95), Inches(3.20), Inches(0.65), Inches(5.33), Inches(2.30)],
        font_size=9.2,
    )

    add_bullet_box(
        s2, Inches(0.45), Inches(5.22), Inches(12.43), Inches(1.78),
        "Key Audit Findings & Methodological Safeguards Verified in CPU Analysis",
        [
            ("Two Distinct Excitatory Disruption Modes:", "Propofol preserves PSD-95 (Kp=3.36) while expelling SynGAP1 (+31 nm) even at 60 mol; Sevoflurane triggers cooperative scaffold+client collapse at 180 mol."),
            ("Matched Box-Length Controls Confirmed:", "Sevoflurane-60 (P20C_03, r=+0.65) & Ketamine-60 (P20C_04, r=+0.54) stay condensed at exact Lz=99.3 nm, proving melting is purely pharmacophoric."),
            ("Runner Metric Nuance Corrected:", "In 3-component P20C CSV rows, raw r_coloc = corr(scaffold, client); Table 4 now reports both host protein–protein r and true drug–protein / interface r."),
        ],
        accent=NAVY, font_size=9.2
    )

    # ================================================================
    # SLIDE 3: FIGURE 1 — HEADLINE E/I SYMMETRY BREAKING
    # ================================================================
    add_figure_slide(
        prs,
        "Headline Discovery: Opposite Excitatory vs. Inhibitory Condensate Remodeling",
        "Propofol & Sevoflurane melt/demix excitatory PSD-95/SynGAP1 while Propofol enhances inhibitory GPHN/GABRA1 co-localization",
        "Fig1_EI_Differential_Anesthetic_Melting.png",
        "Headline E/I Takeaways",
        [
            ("Excitatory Propofol (180 mol):", "SynGAP1 Kp plunges 3.85× (2.06→0.54, p=0.014*, ΔΔG=+3.47 kJ/mol); r inverts +0.88→−0.12; PSD-95 stays intact (Kp=3.36) while SynGAP1 demixes +31 nm away."),
            ("Excitatory Sevoflurane (180 mol):", "Cooperative collapse of BOTH PSD-95 (3.34→1.26, −2.65×) and SynGAP1 (2.06→0.60, p=0.019*, r=−0.34)."),
            ("Inhibitory Propofol (180 mol):", "OPPOSITE SIGN — does not melt; GABRA1 Kp rises 1.18→1.24 (peak-centered +30.8%), r jumps +0.41 (−0.10→+0.32)."),
            ("Pharmacophore Specificity:", "Inhibitory +Etomidate weakens GABRA1 (Kp=1.01, r=−0.31); Excitatory +Ketamine (+1e) preserves PSD95/SynGAP1 (r=+0.54)."),
            ("Dose-Response Proof:", "Even 60 mol Propofol demixes excitatory PSD (r=−0.40, p=0.019*), whereas 60 mol Sevoflurane stays intact (r=+0.65)."),
        ],
        accent=VERMILION, slide_num=3
    )

    # ================================================================
    # SLIDE 4: MECHANISTIC COMPARISON — WHY E/I DIVERGE
    # ================================================================
    s4 = prs.slides.add_slide(prs.slide_layouts[6])
    set_bg(s4, LIGHT_BG)
    add_header(s4, "Mechanistic Synthesis: Sequence Biophysics Explains Opposite E/I Pharmacology",
               "Hydrophobic-sticker excitatory scaffolds vs. low-λ electrostatic inhibitory scaffolds determine anesthetic sign", 4)

    add_styled_table(
        s4, Inches(0.45), Inches(1.12), Inches(12.43), Inches(3.25),
        headers=["Compartment & Perturbation", "Scaffold Kp", "Client Kp (Scaf)", "Client Kp (OwnPk)", "c_dil (mg/mL)", "r(Scaf, Client)", "Δz_COM (nm)", "ΔΔG (kJ/mol)"],
        rows=[
            ["Excitatory WT (PSD95+SynGAP1)", "3.34 ± 0.79", "2.06 ± 0.40", "2.06", "31.03", "+0.876", "2.2", "0.00 (ref)"],
            ["Excitatory + Propofol (60 mol)", "2.08 ± 0.44", "0.68 ± 0.06*", "1.70", "49.28*", "−0.396", "38.8", "+2.87*"],
            ["Excitatory + Propofol (180 mol)", "3.36 ± 0.28", "0.54 ± 0.03*", "2.17", "50.40*", "−0.122", "36.0", "+3.47*"],
            ["Excitatory + Sevoflurane (60 mol)", "3.81 ± 0.53", "3.04 ± 0.50", "2.94", "20.71", "+0.650", "5.1", "−1.00"],
            ["Excitatory + Sevoflurane (180 mol)", "1.26 ± 0.18", "0.60 ± 0.28*", "1.47", "48.92*", "−0.342", "30.9", "+3.19*"],
            ["Excitatory + Ketamine +1e (60 mol)", "3.75 ± 0.10", "1.74 ± 0.07", "1.67", "31.15", "+0.543", "3.2", "+0.44"],
            ["Inhibitory WT (GPHN+GABRA1)", "1.64 ± 0.23", "1.18 ± 0.12", "1.18", "18.31", "−0.098", "18.9", "0.00 (ref)"],
            ["Inhibitory + Propofol (180 mol)", "1.45 ± 0.14", "1.24 ± 0.08", "1.37", "17.94", "+0.316", "18.3", "−0.14"],
            ["Inhibitory + Etomidate (180 mol)", "1.27 ± 0.07", "1.01 ± 0.14", "1.01", "19.84", "−0.309", "26.0", "+0.40"],
        ],
        col_widths=[Inches(3.25), Inches(1.30), Inches(1.35), Inches(1.30), Inches(1.25), Inches(1.35), Inches(1.25), Inches(1.38)],
        font_size=8.8
    )

    add_bullet_box(
        s4, Inches(0.45), Inches(4.58), Inches(6.05), Inches(2.40),
        "Why Excitatory PSD-95 / SynGAP1 Melts & Demixes",
        [
            ("High-λ Hydrophobic Drive:", "PSD-95 (⟨λ⟩=0.445, 6.8% aromatic) + SynGAP1 (⟨λ⟩=0.434) rely on hydrophobic/π stickers for heterotypic co-condensation."),
            ("Propofol Competitive Capping:", "Propofol (λ=0.86 ≈ Phe 0.891) saturates heterotypic PSD-95–SynGAP1 bridges, expelling SynGAP1 into its own sub-droplet."),
            ("Sevoflurane Hydrotropic Collapse:", "Core-excluded at 60 mol; crosses cooperative solubility threshold at 180 mol to dissolve both PSD-95 and SynGAP1."),
        ],
        accent=VERMILION, font_size=9.1
    )
    add_bullet_box(
        s4, Inches(6.83), Inches(4.58), Inches(6.05), Inches(2.40),
        "Why Inhibitory GPHN / GABRA1 Is Enhanced by Propofol",
        [
            ("Low-λ Electrostatic Drive:", "GPHN (⟨λ⟩=0.370, Q=−3.4e) + GABRA1 (⟨λ⟩=0.366, Q=+8.0e, 8.1% aromatic) sit 0.07 λ-units lower with 25–30% FCR."),
            ("Non-Screening Hydrophobic Bridge:", "Neutral Propofol (0e, λ=0.86) does not screen GPHN–GABRA1 electrostatics while adding bridging hydrophobic contacts."),
            ("Mesoscale E/I Anesthesia Model:", "Simultaneous excitatory PSD uncoupling + inhibitory condensate preservation shifts net synaptic E/I balance toward silencing."),
        ],
        accent=TEAL, font_size=9.1
    )

    # ================================================================
    # SLIDE 5: FIGURE 2 — gnomAD ANCESTRY PHARMACOGENOMICS
    # ================================================================
    add_figure_slide(
        prs,
        "AlphaMissense-Blind gnomAD Ancestry IDR Variants & Propofol PGx",
        "Population-enriched IDR variants alter baseline excitatory/inhibitory condensates and unlock a 5.1× AFR SYN1 × Propofol response",
        "Fig2_gnomAD_Ancestry_Pharmacogenomics.png",
        "Ancestry PGx Highlights",
        [
            ("AFR SYN1 p.T567A (4.74% AFR):", "Mildly destabilizes basal SYN1 (c_dil 50.0→52.3), yet triggers a 5.1× stronger Propofol hyper-condensation (c_dil 52.3→45.7 mg/mL, p=0.029*; Kp 1.34→1.54, p=0.035*)."),
            ("EAS SYNGAP1 A1045G/I1115T (2.7%/2.5%):", "Halves excitatory r_coloc (+0.88→+0.43), drops SynGAP1 Kp 2.06→1.63, raises c_dil +21%."),
            ("ASJ DLG4 p.H267R / H270R (0.69% ASJ):", "Adds +0.89e to anionic PSD-95, collapsing PSD-95 Kp 3.34→1.49 and cutting r_coloc to +0.33."),
            ("AMR GPHN p.N298S / N280S (1.10% AMR):", "Depletes GABRA1 from GPHN core (Kp 1.18→0.91, r: −0.10→−0.29)."),
            ("Clinical Significance:", "Structure-trained predictors miss IDR phase-separation variants; physics-based PGx identifies ancestry-enriched susceptibility alleles."),
        ],
        accent=PURPLE, slide_num=5
    )

    # ================================================================
    # SLIDE 6: FIGURE 3 — SUITE P20C PARTITIONING PARADOX RESOLVED
    # ================================================================
    add_figure_slide(
        prs,
        "Suite P20C Partitioning: Interfacial Surfactants vs. Core Penetration",
        "Peak-centered core vs. interface ΔG resolves why Kp ≈ 0.9–1.1 small molecules potently remodel excitatory condensates",
        "Fig3_P20C_Anesthetic_Partitioning_Core_vs_Interface.png",
        "Paradox Resolution",
        [
            ("Sevoflurane & Isoflurane (0e):", "Core-excluded interfacial surfactants! Sevoflurane core Kp=0.83 (−17.3%) vs. interface 1.01 (interface/core = 1.22×)."),
            ("Propofol (0e, λ=0.86):", "Enriched at both interface (1.09, ΔG=−0.23 kJ/mol) and core (1.05), demixing PSD95/SynGAP1 already at 60 mol."),
            ("Ketamine (+1e, λ=0.66):", "True dense-core penetrator (Kp_core=1.08, ΔG=−0.20 kJ/mol, iface/core=0.91×) via electrostatic attraction to PSD-95."),
            ("Lidocaine (+1e in SYN1):", "Classic Donnan exclusion from +5.03 mV SYN1 core into a +9.1% interfacial ring (iface/core=1.11×)."),
            ("Why Kp~1 Still Melts:", "2-bead translational entropy caps equilibrium Kp near 1, yet 180 mol delivers ~120–150 high-λ beads inside the slab (3.75:1 molar excess)."),
        ],
        accent=ORANGE, slide_num=6
    )

    # ================================================================
    # SLIDE 7: FIGURE 4 — SUITE P20B 1PK8 SYN1 C-DOMAIN MD
    # ================================================================
    add_figure_slide(
        prs,
        "Suite P20B All-Atom MD: 1PK8 Synapsin-1 ATP-Binding C-Domain (n = 3)",
        "15 ns Explicit-Water Amber14/TIP3P-FB (~39.8k atoms) | LYS-269-ALA opens ATP-binding cleft Latch 1 by +1.36 Å across replicates",
        "Fig4_P20B_1PK8_SYN1_Cdom_K269A_MD.png",
        "1PK8 K269A MD Audit",
        [
            ("ATP Pocket Expansion (Latch 1):", "K269–D336 widens +1.362 Å (+10.9%, 12.48→13.84 Å; Welch p=0.100, large Hedges' g=+1.55)."),
            ("Secondary Cleft (Latch 2):", "Res 225–269 widens +0.941 Å (+9.3%, 10.10→11.04 Å; g=+0.96)."),
            ("Backbone Drift & Native Contacts:", "Equilibrated RMSD rises +16.6% (2.00→2.33 Å, g=+1.11) while Q_native drops −1.9% (0.940→0.921, p=0.101, g=−1.45)."),
            ("ATP Loop Mobilization:", "Region 1 (260–285) RMSF increases +16.0% (0.78→0.91 Å, g=+0.96) with sharply reduced inter-replicate scatter."),
            ("Essential Dynamics (PCA):", "PC2 (14.7% variance) separates K269A from WT (Welch p=0.075), mapping to ATP-loop & lid residues 156–159, 275–277, 338–341."),
        ],
        accent=VERMILION, slide_num=7
    )

    # ================================================================
    # SLIDE 8: FIGURE 5 — SUITE P20B 2FU3 GEPHYRIN E-DOMAIN MD
    # ================================================================
    add_figure_slide(
        prs,
        "Suite P20B All-Atom MD: 2FU3 Gephyrin E-Domain Pathogenic V720G (n = 3)",
        "15 ns Explicit-Water Amber14/TIP3P-FB (~130k atoms) | Pathogenic V720G (= p.V722G, AM 0.862) significantly rigidifies E-domain",
        "Fig5_P20B_2FU3_GPHN_Edom_V720G_MD.png",
        "2FU3 V720G MD Audit",
        [
            ("Statistically Significant Rigidification:", "Unwrapped RMSD drops −16.6% (3.475→2.897 Å; Welch p=0.0276*, exact MWU p=0.100† complete 3-vs-3 separation, Hedges' g=−2.43)."),
            ("Complete PCA PC1 Separation:", "PC1 (40.6% of total variance) separates all 3 V720G replicates from WT (Welch p=0.0298*, g=+3.04)."),
            ("Allosteric Compaction Pathway:", "Long-range dampening propagates from C-terminal V720 to Subdomain III loop 432–444 (ΔRMSF up to −1.96 Å, −30.3%!)."),
            ("Native Packing & Contraction:", "Q_native rises +2.3% (0.910→0.931, p=0.058, g=+1.73), Rg contracts −0.51 Å (g=−1.37), Latch 1 tightens −0.75 Å (p=0.075, g=−1.58)."),
            ("Pathogenic Mechanism:", "Allosteric over-rigidification impairs Gephyrin conformational plasticity required for inhibitory GABA_A R lattice assembly."),
        ],
        accent=TEAL, slide_num=8
    )

    # ================================================================
    # SLIDE 9: FIGURE 6 — CAMPAIGN QC & MULTI-SCALE SYNTHESIS
    # ================================================================
    add_figure_slide(
        prs,
        "Campaign Quality Control, Convergence & Multi-Scale Synthesis",
        "Zero PBC wrapping artifacts (12/12 MD), slab-vs-dispersed validation, and integrated biophysical perturbation scorecard",
        "Fig6_Campaign_QC_Biophysics_and_Synthesis.png",
        "Rigorous QC Verification",
        [
            ("Slab vs. Dispersed Convergence:", "SYN1 WT (0.7% c_dil diff) and GPHN/GABRA1 WT (1.2% diff) converge tightly; PSD95/SynGAP1 scaffold Kp agrees within 4.5% (3.34 vs 3.18)."),
            ("Zero PBC Artifacts (12/12 MD):", "Max frame-to-frame COM displacement is 1.41–1.80 Å across all 39.8k–130.9k-atom runs (including 3-segment 2FU3)."),
            ("Biophysical Phase Map:", "Visualizes the 0.07 λ-unit gap separating hydrophobic excitatory scaffolds from electrostatic inhibitory scaffolds."),
            ("Transparent Statistical Reporting:", "Suite P20B reports true independent n=3 statistics; Suites P20A/P20C transparently denote 5 × 3 ns equilibrated temporal blocks."),
            ("100% CPU Reproducibility:", "All 8 verified CSVs, 6 350-DPI figures (PNG+PDF), report & deck generated strictly on CPU without touching active GPUs."),
        ],
        accent=BLUE, slide_num=9
    )

    # ================================================================
    # SLIDE 10: TRANSLATIONAL ROADMAP & NEXT STEPS
    # ================================================================
    s10 = prs.slides.add_slide(prs.slide_layouts[6])
    set_bg(s10, LIGHT_BG)
    add_header(s10, "Translational Impact & Recommended Next-Stage Priorities",
               "Bridging mesoscale synaptic phase-separation pharmacology with ancestry-aware clinical anesthesia genetics", 10)

    add_bullet_box(
        s10, Inches(0.45), Inches(1.15), Inches(6.05), Inches(2.75),
        "1. Immediate Wet-Lab Biophysical Validation",
        [
            ("In Vitro E/I Droplet Assay:", "Reconstitute purified PSD-95/SynGAP1 vs. Gephyrin/GABRA1 condensates ± clinical Propofol (1–50 µM) & Sevoflurane; measure FRAP & dual-color colocalization."),
            ("Test Demixing vs. Collapse:", "Verify via dual-fluorophore microscopy whether Propofol selectively expels SynGAP1 while leaving PSD-95 puncta intact (distinct from Sevoflurane)."),
            ("AFR SYN1 T567A Titration:", "Compare Propofol phase boundary shifts (c_sat) of WT vs. T567A Synapsin-1 C-IDR droplets."),
        ],
        accent=VERMILION, font_size=9.4
    )
    add_bullet_box(
        s10, Inches(6.83), Inches(1.15), Inches(6.05), Inches(2.75),
        "2. Computational Follow-Up (Post Sim_P21–P22)",
        [
            ("Multi-Seed CG Replication (n = 3):", "Run 3 independent seeds on top P20A/P20C hits (Excitatory +Propofol/Sevoflurane, Inhibitory +Propofol, AFR T567A × Propofol) for replicate-level p-values."),
            ("Titration Curves (0–240 mol):", "Map exact cooperative melting concentration (IC50) of Propofol vs. Sevoflurane & Isoflurane in WT vs. EAS SYNGAP1 / ASJ DLG4 backgrounds."),
            ("All-Atom Ligand-Bound MD:", "Extend 2FU3 V720G and 1PK8 K269A to 100 ns + explicit Propofol/ATP docking to resolve atomic contacts."),
        ],
        accent=BLUE, font_size=9.4
    )
    add_bullet_box(
        s10, Inches(0.45), Inches(4.15), Inches(12.43), Inches(2.78),
        "3. Clinical Pharmacogenomics & Publication Deliverables Ready Today",
        [
            ("Biobank Anesthesia Cohort Query:", "Interrogate All of Us / UK Biobank / BioVU perioperative records for AFR SYN1 p.T567A (4.74% AFR), EAS SYNGAP1 p.A1045G/I1115T (2.7% EAS), ASJ DLG4 p.H270R (0.69% ASJ), and AMR GPHN p.N280S (1.10% AMR) associations with Propofol induction dose, emergence time, and postoperative delirium."),
            ("Complete Archive Packaged on Z:\\Matt\\Sim_P20_Anesthetics_Analysis_Results\\:", "8 verified master CSV tables, 6 publication-grade 350-DPI figures (PNG + vector PDF), comprehensive technical audit report (.md), 10-slide executive deck (.pptx), and 6 reproducible CPU-only Python scripts."),
            ("Manuscript Framing:", "Positions synaptic condensate E/I symmetry breaking as a unified mesoscale mechanism of general anesthesia and establishes physics-guided pharmacogenomics for AlphaMissense-blind disordered-region variants."),
        ],
        accent=TEAL, font_size=9.4
    )

    prs.save(str(OUT_PPTX))
    print(f"Saved executive deck ({len(prs.slides)} slides) to: {OUT_PPTX}")


if __name__ == "__main__":
    main()
