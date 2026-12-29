#!/usr/bin/env python3
"""
Sim_P13 CPU-Only Analysis Script 05:
Build a Publication-Grade 12-Slide Widescreen (16:9) Executive PowerPoint Deck
embedding all six 350-DPI figures, validated KPI cards, statistical tables, and wet-lab roadmap.
100% CPU-ONLY.
"""
from __future__ import annotations

import os
from pathlib import Path

os.environ["CUDA_VISIBLE_DEVICES"] = ""

import pandas as pd
from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.enum.shapes import MSO_SHAPE
from pptx.enum.text import MSO_ANCHOR, PP_ALIGN
from pptx.util import Inches, Pt

ROOT = Path(r"Z:\Matt\Sim_P13_Tau_TDP43_Aging_and_cMod_Rescue")
OUT_ROOT = ROOT / "01_COMPLETE_ANALYSIS_AND_FIGURES"
REP_DIR = OUT_ROOT / "01_Executive_Report"
FIG_DIR = OUT_ROOT / "02_Publication_Figures_350DPI"
TAB_DIR = OUT_ROOT / "03_Master_Tables_and_Statistics"
REP_DIR.mkdir(parents=True, exist_ok=True)

# Cohesive Executive Scientific Palette
C_NAVY = RGBColor(27, 54, 93)
C_DARK = RGBColor(34, 38, 46)
C_BLUE = RGBColor(0, 114, 178)
C_TEAL = RGBColor(0, 158, 115)
C_CRIMSON = RGBColor(178, 24, 43)
C_AMBER = RGBColor(217, 119, 6)
C_PURPLE = RGBColor(122, 81, 149)
C_SLATE = RGBColor(90, 101, 119)
C_BG_LIGHT = RGBColor(246, 248, 252)
C_CARD = RGBColor(255, 255, 255)
C_BORDER = RGBColor(214, 222, 234)
C_WHITE = RGBColor(255, 255, 255)


def set_slide_bg(slide, color: RGBColor) -> None:
    bg = slide.background
    fill = bg.fill
    fill.solid()
    fill.fore_color.rgb = color


def add_header(slide, title: str, subtitle: str, slide_num: int, total_slides: int = 12) -> None:
    # Top navy accent bar
    bar = slide.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(0), Inches(0), Inches(13.333), Inches(0.88))
    bar.fill.solid()
    bar.fill.fore_color.rgb = C_NAVY
    bar.line.fill.background()

    # Accent teal stripe under bar
    stripe = slide.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(0), Inches(0.88), Inches(13.333), Inches(0.05))
    stripe.fill.solid()
    stripe.fill.fore_color.rgb = C_TEAL
    stripe.line.fill.background()

    # Title
    tb = slide.shapes.add_textbox(Inches(0.45), Inches(0.08), Inches(11.6), Inches(0.46))
    tf = tb.text_frame
    tf.word_wrap = True
    p = tf.paragraphs[0]
    p.text = title
    p.font.name = "Calibri"
    p.font.size = Pt(22)
    p.font.bold = True
    p.font.color.rgb = C_WHITE

    # Subtitle
    sb = slide.shapes.add_textbox(Inches(0.45), Inches(0.51), Inches(11.6), Inches(0.32))
    stf = sb.text_frame
    stf.word_wrap = True
    sp = stf.paragraphs[0]
    sp.text = subtitle
    sp.font.name = "Calibri"
    sp.font.size = Pt(11.5)
    sp.font.color.rgb = RGBColor(208, 224, 242)

    # Footer
    ft = slide.shapes.add_textbox(Inches(0.45), Inches(7.16), Inches(10.5), Inches(0.28))
    fp = ft.text_frame.paragraphs[0]
    fp.text = "Sim_P13 Human Tau & TDP-43 Liquid-to-Amyloid Aging & c-Mod Rescue Atlas  |  Patel Lab  |  36/36 GPU Jobs Verified (CPU-Only Audit)"
    fp.font.name = "Calibri"
    fp.font.size = Pt(9.0)
    fp.font.color.rgb = C_SLATE

    pn = slide.shapes.add_textbox(Inches(12.1), Inches(7.16), Inches(0.85), Inches(0.28))
    pp = pn.text_frame.paragraphs[0]
    pp.text = f"{slide_num} / {total_slides}"
    pp.alignment = PP_ALIGN.RIGHT
    pp.font.name = "Calibri"
    pp.font.size = Pt(9.5)
    pp.font.bold = True
    pp.font.color.rgb = C_NAVY


def add_kpi_card(slide, left: float, top: float, width: float, height: float,
                 value: str, label: str, detail: str, accent: RGBColor) -> None:
    card = slide.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, Inches(left), Inches(top), Inches(width), Inches(height))
    card.fill.solid()
    card.fill.fore_color.rgb = C_CARD
    card.line.color.rgb = C_BORDER
    card.line.width = Pt(1.0)

    top_bar = slide.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(left), Inches(top), Inches(width), Inches(0.08))
    top_bar.fill.solid()
    top_bar.fill.fore_color.rgb = accent
    top_bar.line.fill.background()

    tb = slide.shapes.add_textbox(Inches(left + 0.14), Inches(top + 0.15), Inches(width - 0.28), Inches(height - 0.22))
    tf = tb.text_frame
    tf.word_wrap = True
    p0 = tf.paragraphs[0]
    p0.text = value
    p0.font.name = "Calibri"
    p0.font.size = Pt(24)
    p0.font.bold = True
    p0.font.color.rgb = accent

    p1 = tf.add_paragraph()
    p1.text = label
    p1.space_before = Pt(2)
    p1.font.name = "Calibri"
    p1.font.size = Pt(11.5)
    p1.font.bold = True
    p1.font.color.rgb = C_DARK

    p2 = tf.add_paragraph()
    p2.text = detail
    p2.space_before = Pt(3)
    p2.font.name = "Calibri"
    p2.font.size = Pt(9.5)
    p2.font.color.rgb = C_SLATE


def add_bullet_box(slide, left: float, top: float, width: float, height: float,
                   title: str, bullets: list[tuple[str, str]], accent: RGBColor = C_NAVY) -> None:
    box = slide.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, Inches(left), Inches(top), Inches(width), Inches(height))
    box.fill.solid()
    box.fill.fore_color.rgb = C_CARD
    box.line.color.rgb = C_BORDER
    box.line.width = Pt(1.0)

    hdr = slide.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(left), Inches(top), Inches(width), Inches(0.36))
    hdr.fill.solid()
    hdr.fill.fore_color.rgb = accent
    hdr.line.fill.background()
    htf = hdr.text_frame
    htf.vertical_anchor = MSO_ANCHOR.MIDDLE
    hp = htf.paragraphs[0]
    hp.text = f"  {title}"
    hp.font.name = "Calibri"
    hp.font.size = Pt(12)
    hp.font.bold = True
    hp.font.color.rgb = C_WHITE

    tb = slide.shapes.add_textbox(Inches(left + 0.14), Inches(top + 0.44), Inches(width - 0.28), Inches(height - 0.52))
    tf = tb.text_frame
    tf.word_wrap = True
    for i, (lead, body) in enumerate(bullets):
        p = tf.paragraphs[0] if i == 0 else tf.add_paragraph()
        p.space_before = Pt(4 if i > 0 else 0)
        p.space_after = Pt(2)
        r1 = p.add_run()
        r1.text = f"▸ {lead}: "
        r1.font.name = "Calibri"
        r1.font.size = Pt(10.5)
        r1.font.bold = True
        r1.font.color.rgb = C_DARK
        r2 = p.add_run()
        r2.text = body
        r2.font.name = "Calibri"
        r2.font.size = Pt(10.2)
        r2.font.color.rgb = C_SLATE


def add_figure_slide(prs: Presentation, title: str, subtitle: str, fig_path: Path,
                     takeaways: list[tuple[str, str]], slide_num: int, accent: RGBColor) -> None:
    slide = prs.slides.add_slide(prs.slide_layouts[6])
    set_slide_bg(slide, C_BG_LIGHT)
    add_header(slide, title, subtitle, slide_num)

    # Figure container on left (8.9 in wide, height scaled to fit 5.95 in)
    img_card = slide.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, Inches(0.32), Inches(1.06), Inches(8.98), Inches(5.96))
    img_card.fill.solid()
    img_card.fill.fore_color.rgb = C_WHITE
    img_card.line.color.rgb = C_BORDER
    img_card.line.width = Pt(1.0)

    # Fit PNG cleanly inside container preserving exact aspect ratio
    from PIL import Image
    with Image.open(fig_path) as im:
        iw, ih = im.size
    box_w, box_h = 8.78, 5.78
    scale = min(box_w / iw, box_h / ih)
    w_in, h_in = iw * scale, ih * scale
    x_in = 0.32 + (8.98 - w_in) / 2.0
    y_in = 1.06 + (5.96 - h_in) / 2.0
    slide.shapes.add_picture(str(fig_path), Inches(x_in), Inches(y_in), width=Inches(w_in), height=Inches(h_in))

    # Key Insights card on right
    add_bullet_box(slide, 9.45, 1.06, 3.56, 5.96, "Key Quantitative Findings", takeaways, accent=accent)


def style_table(table, headers: list[str], rows: list[list[str]], col_widths: list[float], font_sz: float = 9.0) -> None:
    for ci, w in enumerate(col_widths):
        table.columns[ci].width = Inches(w)
    for ci, h in enumerate(headers):
        cell = table.cell(0, ci)
        cell.fill.solid()
        cell.fill.fore_color.rgb = C_NAVY
        cell.vertical_anchor = MSO_ANCHOR.MIDDLE
        p = cell.text_frame.paragraphs[0]
        p.text = h
        p.font.name = "Calibri"
        p.font.size = Pt(font_sz + 0.5)
        p.font.bold = True
        p.font.color.rgb = C_WHITE
        p.alignment = PP_ALIGN.CENTER if ci > 0 else PP_ALIGN.LEFT

    for ri, row in enumerate(rows):
        bg = C_WHITE if ri % 2 == 0 else RGBColor(238, 243, 249)
        for ci, val in enumerate(row):
            cell = table.cell(ri + 1, ci)
            cell.fill.solid()
            cell.fill.fore_color.rgb = bg
            cell.vertical_anchor = MSO_ANCHOR.MIDDLE
            p = cell.text_frame.paragraphs[0]
            p.text = str(val)
            p.font.name = "Calibri"
            p.font.size = Pt(font_sz)
            p.font.bold = (ci == 0)
            p.font.color.rgb = C_DARK
            p.alignment = PP_ALIGN.CENTER if ci > 0 else PP_ALIGN.LEFT


def main() -> None:
    prs = Presentation()
    prs.slide_width = Inches(13.333)
    prs.slide_height = Inches(7.5)

    # =========================================================================
    # SLIDE 1: Hero Title Slide
    # =========================================================================
    s1 = prs.slides.add_slide(prs.slide_layouts[6])
    set_slide_bg(s1, C_NAVY)

    # Decorative geometric accent bars
    b1 = s1.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(0), Inches(0), Inches(0.28), Inches(7.5))
    b1.fill.solid(); b1.fill.fore_color.rgb = C_TEAL; b1.line.fill.background()
    b2 = s1.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(0.28), Inches(5.32), Inches(13.053), Inches(0.06))
    b2.fill.solid(); b2.fill.fore_color.rgb = C_AMBER; b2.line.fill.background()

    tb = s1.shapes.add_textbox(Inches(0.85), Inches(1.15), Inches(11.8), Inches(1.8))
    tf = tb.text_frame; tf.word_wrap = True
    p0 = tf.paragraphs[0]
    p0.text = "SIM_P13 EXECUTIVE BIOPHYSICAL ATLAS"
    p0.font.name = "Calibri"; p0.font.size = Pt(14); p0.font.bold = True; p0.font.color.rgb = C_TEAL
    p1 = tf.add_paragraph()
    p1.text = "Human Tau & TDP-43 Liquid-to-Amyloid Aging\nand Orthogonal c-Mod Rescue"
    p1.space_before = Pt(8)
    p1.font.name = "Calibri"; p1.font.size = Pt(36); p1.font.bold = True; p1.font.color.rgb = C_WHITE

    sub = s1.shapes.add_textbox(Inches(0.85), Inches(3.35), Inches(11.6), Inches(1.3))
    stf = sub.text_frame; stf.word_wrap = True
    sp = stf.paragraphs[0]
    sp.text = (
        "Complete Multiscale Analysis: 18 × 30 ns CALVADOS-2 Aging Slabs/Dispersions (Suite P13A)  •  "
        "12 × 15 ns Explicit-Water 5O3L & 7PY2 Cryo-EM Amyloid Filaments (Suite P13B)  •  "
        "6 × 30 ns FDA c-Mod Drug Partitioning Slabs (Suite P13C)"
    )
    sp.font.name = "Calibri"; sp.font.size = Pt(14.5); sp.font.color.rgb = RGBColor(212, 226, 242)

    # Bottom 4 hero metrics on dark navy slide
    hero_stats = [
        ("36 / 36 Jobs", "0 Failures | 17.86 GPU-hr"),
        ("λ_D = 0.7785 nm", "Exact 150 mM Debye-Hückel"),
        ("180 ns Explicit MD", "5O3L Tau PHF & 7PY2 TDP-43"),
        ("100% CPU Audit", "Zero GPU Interference w/ P14"),
    ]
    for idx, (val, desc) in enumerate(hero_stats):
        box = s1.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, Inches(0.85 + idx * 3.0), Inches(5.65), Inches(2.78), Inches(1.15))
        box.fill.solid(); box.fill.fore_color.rgb = RGBColor(38, 69, 114)
        box.line.color.rgb = C_TEAL; box.line.width = Pt(1.0)
        bt = box.text_frame; bt.word_wrap = True; bt.vertical_anchor = MSO_ANCHOR.MIDDLE
        bp0 = bt.paragraphs[0]; bp0.text = val; bp0.alignment = PP_ALIGN.CENTER
        bp0.font.name = "Calibri"; bp0.font.size = Pt(18); bp0.font.bold = True; bp0.font.color.rgb = C_WHITE
        bp1 = bt.add_paragraph(); bp1.text = desc; bp1.alignment = PP_ALIGN.CENTER
        bp1.font.name = "Calibri"; bp1.font.size = Pt(10.5); bp1.font.color.rgb = RGBColor(198, 218, 240)

    # =========================================================================
    # SLIDE 2: Executive KPI Dashboard & 5 Headline Discoveries
    # =========================================================================
    s2 = prs.slides.add_slide(prs.slide_layouts[6])
    set_slide_bg(s2, C_BG_LIGHT)
    add_header(s2, "Executive Summary: Five Validated Multiscale Discoveries",
               "Complete Statistical, Thermodynamic & Atomistic Audit Across Suites P13A, P13B & P13C", 2)

    add_kpi_card(s2, 0.40, 1.12, 2.98, 1.62, "2.82× (g=+9.89)", "ALS A315T/Q331K Escalation",
                 "TDP-43 c_dense: 55.5 → 156.5 mg/mL (f_core40 = 0.948/0.899); CK1 brake −58%", C_CRIMSON)
    add_kpi_card(s2, 3.58, 1.12, 2.98, 1.62, "+1.01 Å / −28%", "5O3L Tau I308P Unzipping",
                 "PHF6 (306–311) stack 5.09→6.10 Å (p=0.015); H-bond 73.5→45.5% (p=0.0012)", C_BLUE)
    add_kpi_card(s2, 6.76, 1.12, 2.98, 1.62, "2.81 Å (99.8%)", "7PY2 A315T Thr315 Latch",
                 "Rotamer-gated Thr315 Oγ1···Oγ1/O polar H-bond zipper in ultra-rigid 7PY2", C_PURPLE)
    add_kpi_card(s2, 9.94, 1.12, 2.98, 1.62, "−330e vs +120e", "Orthogonal c-Mod Selectivity",
                 "MB (+1) enriches & softens Tau+RNA (−14.5%); Atorvastatin (−1) compacts TDP-43 (+31%)", C_TEAL)

    add_bullet_box(s2, 0.40, 2.96, 6.18, 4.00, "Condensate Physics & Aging Axis (Suites P13A & P13C)", [
        ("Zero-Failure Physical Calibration", "All 24 CALVADOS-2 CG runs verified at exact λ_D = 0.7785 nm (310.15 K, 150 mM KCl); bidirectional slab/dispersed r = 0.9696."),
        ("TDP-43 ALS Aging Ladder", "WT (55.5 mg/mL, zero hysteresis) → M337V (97.1 mg/mL, 1.75×) → A315T/Q331K (156.5 mg/mL, 2.82×); CK1 pS409/pS410 acts as liquid brake; 6AroA collapses slab to 48.8 mg/mL."),
        ("Tau Aging & Liquid Decoupling", "AT8 4pST drives RNA-free self-LLPS (65.9/58.8 mg/mL); FTLD P301L raises compaction (+10.6%, p=0.037); I277P/I308P stays at WT liquid baseline."),
        ("Coupled c-Mod Host Remodeling", "Methylene Blue (+1) enriches in anionic Tau+RNA (Kp=1.35) & softens Tau (−14.5%); Atorvastatin (−1) enriches in cationic TDP-43 (Kp=1.34) but cross-links/compacts core (+31.3%)."),
    ], accent=C_NAVY)

    add_bullet_box(s2, 6.76, 2.96, 6.16, 4.00, "Atomistic Cryo-EM Fibril Structural Mechanics (Suite P13B)", [
        ("100% Clean 180 ns Explicit-Water MD", "Amber14/TIP3P-FB/150 mM KCl across 12 trajectories; verified max single-frame Cα jump 4.35–6.96 Å (zero PBC artifacts)."),
        ("5O3L AD Tau PHF (A—C—E—G)", "I308P abolishes site-308 backbone H-bond (93.3% → 0.0%), collapsing PHF6 H-bonds (−28%, g=−6.63) & expanding all-3-interface stacking (4.94 → 5.08 Å, p=0.0043, g=+4.49)."),
        ("7PY2 TDP-43 Topology Audit (B—A—D—C)", "Cryo-EM spatial audit identified true stacking order B—A—D—C (core layers A, D); 7PY2 is ~2.1× more rigid than 5O3L (RMSD 1.49 vs 3.06 Å)."),
        ("Familial ALS Fibril Compatibility", "Both M337V (mild core strain, RMSD 1.15→1.47 Å) & A315T (global stack unchanged, rotamer-gated Thr315 2.81 Å H-bond latch) preserve 7PY2 cross-β core."),
    ], accent=C_BLUE)

    # =========================================================================
    # SLIDE 3: Campaign Architecture & Physical Calibration Table
    # =========================================================================
    s3 = prs.slides.add_slide(prs.slide_layouts[6])
    set_slide_bg(s3, C_BG_LIGHT)
    add_header(s3, "Campaign Architecture, Debye–Hückel Calibration & Modeling Transparency",
               "36/36 Completed GPU Runs Across Dual Workstations (Patel_Lab_AA & Patel_Lab_AI) | Zero Failures", 3)

    tbl_shape = s3.shapes.add_table(5, 6, Inches(0.42), Inches(1.12), Inches(12.48), Inches(2.55))
    headers = ["Suite", "Engine & Force Field", "Jobs & Scale", "Compute (GPU-hr)", "Calibration / Topology Verified", "Headline Outcome"]
    rows = [
        ["P13A\n(Tau & TDP-43)", "CALVADOS-2 CG\n(310.15 K, pH 7.2, 0.15 M)", "18 × 30 ns\n(9 slab/disp pairs)", "1.73 h\n(~5.8 min/job)", "λ_D = 0.7785 nm (exact)\nBidirectional r = 0.9696", "TDP-43 ALS 2.82× escalation; CK1 brake; Tau AT8 self-LLPS"],
        ["P13B (5O3L)\nAD Tau PHF", "Amber14 + TIP3P-FB\n150 mM KCl (~59k atoms)", "6 × 15 ns = 90 ns\n(WT vs I308P, n=3)", "7.61 h\n(~76.1 min/job)", "Stack: A—C—E—G (core C,E)\nMax Cα jump ≤ 5.10 Å", "I308P unzips PHF6 (+1.01 Å, −28% H-bond, p=0.0012)"],
        ["P13B (7PY2)\nALS TDP-43", "Amber14 + TIP3P-FB\n150 mM KCl (~62k atoms)", "6 × 15 ns = 90 ns\n(WT, M337V, A315T, n=2)", "7.97 h\n(~79.7 min/job)", "Stack: B—A—D—C (core A,D)\nMax Cα jump ≤ 6.96 Å", "2.1× stiffer than 5O3L; A315T Thr315 Oγ1 2.81 Å latch"],
        ["P13C\nc-Mod Rescue", "CALVADOS-2 CG Slabs\n(5 FDA/polyphenol c-Mods)", "6 × 30 ns\n(4 Tau+RNA, 2 TDP-43)", "0.56 h\n(~5.6 min/job)", "λ_D = 0.7785 nm (exact)\nQ_host = −330e vs +120e", "MB(+1) enriches & softens Tau; Atorv(−1) compacts TDP-43"],
    ]
    style_table(tbl_shape.table, headers, rows, [1.55, 2.35, 1.80, 1.48, 2.30, 3.00], font_sz=9.2)

    add_bullet_box(s3, 0.42, 3.92, 6.08, 2.98, "Modeling Transparency & Methodological Audit", [
        ("Explicit ε_scale Accounting", "P301L (ε=1.15), M337V (ε=1.05), and A315T/Q331K (ε=1.12) pair primary-sequence mutations with phenomenological aging-compaction scaling; WT, AT8, I277P/I308P, CK1 pS409/410, 6AroA & all P13C runs are strictly ε=1.00."),
        ("Resolution of P13A_13 SEM Artifact", "Raw block-ratio SEM (1675.5) arose from Block-1 dilute depletion (0.012 mg/mL → 0.02 floor). Ratio-of-means + 5,000-draw block bootstrap yields tight 95% CI [31.5, 110.2] & f_core40 = 0.948 ± 0.009."),
        ("True Parallel Cross-β H-Bond Stagger", "Audited backbone geometry across dr ∈ {−1, 0, +1} (d_NO ≤ 3.5 Å, ∠N–H···O ≥ 120°), recovering canonical 63–67% H-bond occupancy in WT fibrils."),
    ], accent=C_TEAL)

    add_bullet_box(s3, 6.72, 3.92, 6.18, 2.98, "Statistical Rigor Standards Applied", [
        ("Dual-Level P13B Inference", "Every MD comparison reports BOTH independent-replicate Welch's t-test + bias-corrected Hedges' g (n=3 or n=2) AND 5-block equilibrium inference (Mann-Whitney U + Welch's t) with zero pseudoreplication obfuscation."),
        ("Full-Interface Fibril Auditing", "Evaluated all 3 adjacent cross-β interfaces (edge-core, interior core-core, core-edge) plus per-residue stacking, H-bond, and ΔRMSF profiles."),
        ("Zero-GPU Reproducibility", "All 5 analysis & visualization scripts execute 100% on CPU (<90 s total) with deterministic RNG seeds and cached NPZ arrays."),
    ], accent=C_PURPLE)

    # =========================================================================
    # SLIDES 4–9: The Six 350-DPI Figures with Executive Insights
    # =========================================================================
    add_figure_slide(
        prs,
        "Figure 1 | Suite P13A: Familial ALS TDP-43 Condensation Escalation & Phospho Brake",
        "Bidirectional CALVADOS-2 Slabs & Dispersions (10 × 30 ns, 150 mM KCl, λ_D = 0.7785 nm)",
        FIG_DIR / "Fig1_P13A_TDP43_ALS_Condensation_Escalation_and_Brakes.png",
        [
            ("Zero-Hysteresis WT Baseline", "WT TDP-43 LCD converges identically from slab (55.8 mg/mL, Kp=1.90) & dispersed (55.2 mg/mL, Kp=1.90) starts."),
            ("ALS M337V Escalation (1.75×)", "Raises c_dense to 103.0 / 91.3 mg/mL (Kp = 6.84 / 3.02; g=+3.42, p<1e-6) with slow nucleation lag."),
            ("ALS A315T/Q331K Collapse (2.82×)", "Drives hyper-dense core (161.6 / 151.3 mg/mL, f_core40 = 0.948 / 0.899, ΔG = −9.89 kJ/mol; g=+9.89)."),
            ("CK1 pS409/pS410 Liquid Brake", "Adding −3.8e/chain prevents hyper-condensation (77.1 / 53.3 mg/mL; −58% vs A315T/Q331K, g=−7.01, p<1e-6)."),
            ("6AroA Sticker Kill-Switch", "Ablating 6 W/F aromatics collapses the slab to 48.8 mg/mL (Kp=1.28, f_core40=0.446; −44% vs M337V)."),
        ],
        slide_num=4, accent=C_CRIMSON
    )

    add_figure_slide(
        prs,
        "Figure 2 | Suite P13A: Tau Coacervation Axis & Global Bidirectional Hysteresis Audit",
        "Tau K18+RNA, RNA-Free AT8 4pST Self-LLPS, FTLD P301L & I277P/I308P Across All 9 P13A Pairs",
        FIG_DIR / "Fig2_P13A_Tau_Coacervation_AT8_P301L_and_Bidirectional_Hysteresis.png",
        [
            ("AT8 4pST RNA-Free Self-LLPS", "Hyperphosphorylated Tau(151–378) self-coacervates without RNA (65.9 / 58.8 mg/mL, +35.5% vs K18+RNA, g=+2.47)."),
            ("FTLD P301L Compaction", "Elevates core density (+10.6% vs WT, p=0.037, g=+0.97) and Kp (2.02 / 1.64 vs 1.72 / 1.35) with near-zero hysteresis."),
            ("I277P/I308P Liquid Preservation", "Remains at physiological liquid baseline (44.6 / 44.3 mg/mL; −12.7% vs P301L, p=0.0078) while blocking amyloid in P13B."),
            ("Global Convergence Proof", "Across all 9 P13A pairs, slab vs dispersed c_dense yields Pearson r = 0.9696 with 8/9 pairs inside ±15%."),
            ("Sticker–Charge Phase Law", "Effective stickiness (λ̄ × ε_scale) and net charge separate Tau RNA-coacervation from aromatic TDP-43 aging."),
        ],
        slide_num=5, accent=C_BLUE
    )

    add_figure_slide(
        prs,
        "Figure 3 | Suite P13B: Explicit-Water 5O3L AD Tau PHF — I308P Unzips PHF6 Zipper",
        "90 ns Explicit-Water Amber14/TIP3P-FB/150 mM KCl (WT vs I308P Across All 4 Layers, n = 3 Each)",
        FIG_DIR / "Fig3_P13B_5O3L_TauPHF_I308P_BetaBreaker_Atomistic_Unzipping.png",
        [
            ("Global Zero-Overlap Expansion", "All-3-interface (A-C, C-E, E-G) Cα stacking expands from 4.940 ± 0.030 Å to 5.080 ± 0.019 Å (rep p=0.0043, g=+4.49)."),
            ("+1.01 Å Local PHF6 Unzipping", "PHF6 steric zipper (306–311) widens from 5.094 to 6.104 Å (rep p=0.0146, g=+3.92); site 308 widens 4.81 → 5.68 Å."),
            ("Cooperative H-Bond Collapse", "Proline abolishes residue-308 H-bond (93.3% → 0.0%) and collapses the flanking PHF6 ladder 73.5% → 45.5% (p=0.0012, g=−6.63)."),
            ("Site-Selective Dynamics", "Region 1 (306–316) RMSF rises +14.7% (1.37 → 1.57 Å), whereas distal C-core (330–355) is completely unaffected (1.41 → 1.42 Å)."),
            ("Native Contact Erosion", "Native fibril contacts Q drop monotonically across all 3 replicates (0.912 → 0.878, block p=1e-6, g=−2.34)."),
        ],
        slide_num=6, accent=C_CRIMSON
    )

    add_figure_slide(
        prs,
        "Figure 4 | Suite P13B: Explicit-Water 7PY2 ALS TDP-43 Rigidity & Thr315 Polar Latch",
        "90 ns Explicit-Water MD of 4-Layer Double-Spiral Core (B—A—D—C; WT, M337V, A315T, n = 2 Each)",
        FIG_DIR / "Fig4_P13B_7PY2_TDP43_ALS_Fibril_Stability_and_Thr315_Latch.png",
        [
            ("2.1× Stiffer Than Tau 5O3L", "7PY2 TDP-43 maintains ultra-low RMSD (1.36–1.89 Å; core A+D 1.07–1.52 Å) and Q = 0.945–0.966 across 90 ns."),
            ("Atomic A315T Polar Latch", "In A315T rep2, Thr315 Oγ1 locks into a 2.81 Å inter-layer H-bond latch (72.9% Oγ1···Oγ1 + 26.9% Oγ1···O = 99.8% eq occ!)."),
            ("M337V Core Packing Strain", "M337V mildly elevates core RMSD (1.15 → 1.47 Å, rep p=0.054, block p=5e-6) and site-337 Cα stack (+0.11 Å)."),
            ("Mature Fibril Compatibility", "Unlike I308P in Tau, neither ALS mutant unzips the 7PY2 cross-β H-bond core (61.2–62.3% vs 63.0% WT)."),
            ("Mechanistic Stage Separation", "Familial ALS mutations accelerate liquid condensate aging (P13A) while remaining structurally compatible with mature 7PY2."),
        ],
        slide_num=7, accent=C_PURPLE
    )

    add_figure_slide(
        prs,
        "Figure 5 | Suite P13C: Orthogonal Charge-Selective c-Mod Partitioning & Remodeling",
        "6 × 30 ns CALVADOS-2 Drug Partitioning Slabs Across Anionic Tau+RNA (−330e) vs Cationic TDP-43 (+120e)",
        FIG_DIR / "Fig5_P13C_Orthogonal_cMod_Charge_Selectivity_and_Host_Remodeling.png",
        [
            ("Opposite Host Electrostatics", "Tau K18 + polyU-RNA is strongly anionic (−330.1e); TDP-43 LCD is net cationic (+120.1e) and aromatic-rich."),
            ("Methylene Blue (+1) in Tau+RNA", "Selectively enriches (Kp=1.35, ΔG=−0.78 kJ/mol, f_core40=0.445) vs excluded neutral EGCG (Kp=0.91, p=0.050, g=+1.46)."),
            ("Atorvastatin (−1) in TDP-43", "Selectively enriches (Kp=1.34, ΔG=−0.76 kJ/mol, f_core40=0.462) vs flat neutral EGCG (Kp=1.03, f_core40=0.398)."),
            ("Host Remodeling Dichotomy", "MB (+1) softens Tau core by −14.5% (competitive counterion dispersal), whereas Atorvastatin (−1) compacts TDP-43 by +31.3% (anionic bridge)."),
            ("Actionable Med-Chem Rule", "Complementarity index −Q_drug×sgn(Q_host) predicts ΔG (r=−0.67); TDP-43 c-Mods require steric tuning to avoid cross-linking."),
        ],
        slide_num=8, accent=C_TEAL
    )

    add_figure_slide(
        prs,
        "Figure 6 | Unified Multiscale Synthesis, Effect-Size Forest & 36/36 Campaign QA",
        "Linking Coarse-Grained Condensate Aging (P13A) to Atomistic Fibril Mechanics (P13B) and Pharmacology (P13C)",
        FIG_DIR / "Fig6_Sim_P13_Unified_Liquid_to_Amyloid_Synthesis_and_Campaign_Audit.png",
        [
            ("Two-Scale Mechanism Map", "Cleanly separates selective amyloid-spine breakers (I277P/I308P), liquid aging accelerators (M337V, A315T), and liquid brakes (CK1, 6AroA)."),
            ("Large Reproducible Effect Sizes", "12 cross-suite discoveries exceed |g| > 1.25 (up to g = +9.89 in P13A and g = −6.63 / +4.49 in P13B)."),
            ("Scaffold Rigidity Contrast", "7PY2 TDP-43 double-spiral exhibits ~2.1× lower RMSD and ~1.8× lower RMSF than 5O3L AD Tau PHF."),
            ("Zero-Failure Execution Audit", "36/36 jobs completed in 17.86 GPU-hr across 2 lab rigs; 24/24 exact λ_D = 0.7785 nm; 12/12 clean triclinic PBC."),
        ],
        slide_num=9, accent=C_NAVY
    )

    # =========================================================================
    # SLIDE 10: Master Quantitative Table — Suite P13A & P13C
    # =========================================================================
    s10 = prs.slides.add_slide(prs.slide_layouts[6])
    set_slide_bg(s10, C_BG_LIGHT)
    add_header(s10, "Master Summary Table: CG Condensate Physics (P13A) & c-Mod Partitioning (P13C)",
               "Validated Ratio-of-Means Thermodynamics at 310.15 K, 150 mM KCl (λ_D = 0.7785 nm)", 10)

    df_s2 = pd.read_csv(TAB_DIR / "Table_S2_P13A_Bidirectional_Hysteresis.csv")
    df_s7 = pd.read_csv(TAB_DIR / "Table_S7_CrossCondensate_Tau_vs_TDP43_cMod_Selectivity.csv")

    t10a = s10.shapes.add_table(len(df_s2) + 1, 7, Inches(0.38), Inches(1.08), Inches(12.56), Inches(3.22))
    rows_a = []
    for _, r in df_s2.iterrows():
        rows_a.append([
            r["condition"],
            f"{r['eps_scale']:.2f}",
            f"{r['Kp_slab']:.2f} / {r['Kp_disp']:.2f}",
            f"{r['c_dense_slab_mg_mL']:.1f} / {r['c_dense_disp_mg_mL']:.1f}",
            f"{r['f_core40_slab']:.3f} / {r['f_core40_disp']:.3f}",
            f"{r['dG_slab_kJ_mol']:+.2f} / {r['dG_disp_kJ_mol']:+.2f}",
            r["convergence_grade"].replace("_", " "),
        ])
    style_table(t10a.table,
                ["P13A Condition", "ε_scale", "Kp (Slab / Disp)", "c_dense (mg/mL)", "f_core40 (S / D)", "ΔG (kJ/mol)", "Convergence Grade"],
                rows_a, [2.55, 0.85, 1.70, 1.95, 1.65, 1.65, 2.21], font_sz=8.4)

    t10b = s10.shapes.add_table(len(df_s7) + 1, 7, Inches(0.38), Inches(4.50), Inches(12.56), Inches(2.45))
    rows_c = []
    for _, r in df_s7.iterrows():
        rows_c.append([
            f"{r['drug_name'].split('_')[0]} ({r['drug_charge_e']:+.0f}e)",
            f"{r['host_condensate']} ({r['host_net_charge_e']:+.0f}e)",
            f"{r['Kp_drug']:.3f}",
            r["Kp_boot95_CI"],
            f"{r['f_core40_drug']:.4f}",
            f"{r['host_c_dense_delta_pct']:+.1f}%",
            r["mechanistic_class"],
        ])
    style_table(t10b.table,
                ["P13C c-Mod (Q)", "Host Condensate (Q_host)", "Kp", "95% Boot CI", "f_core40", "Host Δc_dense", "Mechanistic Classification"],
                rows_c, [1.75, 2.55, 0.90, 1.40, 1.05, 1.35, 3.56], font_sz=8.4)

    # =========================================================================
    # SLIDE 11: Master Quantitative Table — Suite P13B Explicit-Water Fibril MD
    # =========================================================================
    s11 = prs.slides.add_slide(prs.slide_layouts[6])
    set_slide_bg(s11, C_BG_LIGHT)
    add_header(s11, "Master Summary Table: Suite P13B Explicit-Water Amyloid MD (12 × 15 ns = 180 ns)",
               "Full-Interface Cross-β Stacking, Backbone H-Bond Occupancy & Replicate-Level Inferential Statistics", 11)

    df_s4 = pd.read_csv(TAB_DIR / "Table_S4_P13B_ExplicitMD_Condition_Summary.csv")
    t11a = s11.shapes.add_table(len(df_s4) + 1, 8, Inches(0.38), Inches(1.12), Inches(12.56), Inches(2.45))
    rows_b = []
    for _, r in df_s4.iterrows():
        rows_b.append([
            f"{r['condition']} (n={int(r['n_replicates'])})",
            f"{r['rmsd_all_eq_A_mean']:.2f} ± {r['rmsd_all_eq_A_SD']:.2f}",
            f"{r['rmsd_core2_eq_A_mean']:.2f} ± {r['rmsd_core2_eq_A_SD']:.2f}",
            f"{r['stack_runner_if_A_mean']:.3f} ± {r['stack_runner_if_A_SD']:.3f}",
            f"{r['stack_all3_mean_A_mean']:.3f} ± {r['stack_all3_mean_A_SD']:.3f}",
            f"{r['hbond_occ_all3_pct_mean']:.1f} ± {r['hbond_occ_all3_pct_SD']:.1f}%",
            f"{r['q_native_eq_mean']:.4f}",
            f"{r['rmsf_region1_mean_A_mean']:.2f} / {r['rmsf_region2_mean_A_mean']:.2f}",
        ])
    style_table(t11a.table,
                ["Condition", "Full RMSD (Å)", "Core-2 RMSD (Å)", "Runner IF Stack (Å)", "All-3-IF Stack (Å)", "Cross-β H-Bond", "Native Q", "R1 / R2 RMSF (Å)"],
                rows_b, [2.15, 1.45, 1.45, 1.65, 1.65, 1.55, 1.15, 1.51], font_sz=8.8)

    df_s5 = pd.read_csv(TAB_DIR / "Table_S5_P13B_ExplicitMD_Inferential_Stats.csv")
    key_sel = [
        ("5O3L: I308P vs WT", "stack_all3_mean_A"),
        ("5O3L: I308P vs WT", "phf6_306_311_CA_stack_A"),
        ("5O3L: I308P vs WT", "phf6_hbond_occ_pct"),
        ("5O3L: I308P vs WT", "q_native_eq"),
        ("7PY2: M337V vs WT", "rmsd_core2_eq_A"),
        ("7PY2: M337V vs WT", "site337_CA_stack_A"),
        ("7PY2: A315T vs WT", "site315_CA_stack_A"),
        ("7PY2: A315T vs WT", "latch1_dist_A"),
    ]
    rows_s5 = []
    for comp, ckey in key_sel:
        r = df_s5[(df_s5["comparison"] == comp) & (df_s5["col_key"] == ckey)].iloc[0]
        rows_s5.append([
            comp, r["metric"], f"{r['mean_mut']:.3f} vs {r['mean_wt']:.3f}",
            f"{r['delta_mut_minus_wt']:+.3f}", f"{r['rep_welch_p']:.4f}", f"{r['rep_hedges_g']:+.2f}",
            f"{r['block_welch_p']:.2e}",
        ])
    t11b = s11.shapes.add_table(len(rows_s5) + 1, 7, Inches(0.38), Inches(3.82), Inches(12.56), Inches(3.10))
    style_table(t11b.table,
                ["Comparison", "Key Atomistic Metric", "Mutant vs WT", "Δ (Mut − WT)", "Rep Welch p", "Rep Hedges' g", "Block Welch p"],
                rows_s5, [1.85, 3.65, 1.85, 1.25, 1.25, 1.35, 1.36], font_sz=8.6)

    # =========================================================================
    # SLIDE 12: Falsifiable Wet-Lab Validation Roadmap & Next-Step Campaigns
    # =========================================================================
    s12 = prs.slides.add_slide(prs.slide_layouts[6])
    set_slide_bg(s12, C_BG_LIGHT)
    add_header(s12, "Falsifiable Wet-Lab Validation Roadmap & Translational Takeaways",
               "Direct Experimental Tests for Tau/TDP-43 Condensate Aging, A315T Polar Latch, and c-Mod Pharmacology", 12)

    add_bullet_box(s12, 0.42, 1.12, 6.12, 5.82, "Four Direct Experimental Falsifiers", [
        ("1. Liquid-to-Amyloid Decoupling (Tau I277P/I308P)", "Pair FRAP/turbidity of Tau K18(I277P/I308P) + polyU-RNA with ThT fibrillization & negative-stain EM. Prediction: liquid droplets form normally (c_dense within 10% of WT) while PHF6 cross-β fibril nucleation is abolished."),
        ("2. TDP-43 ALS Escalation vs. CK1δ Phospho-Brake", "Measure c_sat and droplet core fluorescence of purified TDP-43 LCD WT, M337V, A315T/Q331K, CK1δ-treated pS409/pS410, and 6AroA at 150 mM KCl, 37 °C. Prediction: A315T/Q331K > M337V >> WT ≈ CK1 ≥ 6AroA."),
        ("3. Atomic A315T Polar Zipper (A315T vs A315V Control)", "Compare urea/SDS fibril stability and ssNMR chemical shifts of TDP-43 A315T vs isosteric hydrophobic A315V (which lacks Oγ1). Prediction: A315T exhibits a persistent ~2.8 Å inter-layer Thr315 Oγ1 H-bond population absent in A315V."),
        ("4. Orthogonal c-Mod Partitioning & Droplet Rheology", "Dual-color confocal Kp + FRAP viscosity of Methylene Blue (LMTM), Atorvastatin, and EGCG in Tau+RNA vs TDP-43 droplets. Prediction: MB enriches & fluidizes Tau+RNA; Atorvastatin enriches in TDP-43 and increases core compaction unless sterically modified."),
    ], accent=C_NAVY)

    add_bullet_box(s12, 6.78, 1.12, 6.12, 2.75, "Medicinal Chemistry Design Rules (Neuro c-Mods)", [
        ("Tau+RNA Coacervates (−330e Host)", "Monocationic planar aromatics (+1e, e.g., LMTM / phenothiazines) achieve optimal partitioning AND therapeutic softening via competitive RNA counterion dispersal."),
        ("TDP-43 LCD Condensates (+120e Host)", "Lipophilic monoanions (−1e) drive selective enrichment, but must incorporate steric bulk or monovalent cap geometry to prevent electrostatic cross-linking (+31.3% compaction seen with Atorvastatin)."),
    ], accent=C_TEAL)

    add_bullet_box(s12, 6.78, 4.10, 6.12, 2.84, "Immediate Computational Follow-Up (Post-P14)", [
        ("Extended 100 ns Explicit-Water MD of 7PY2 A315T vs A315V", "Quantify full rotamer transition rates and free-energy barrier of the Thr315 Oγ1···Oγ1 polar zipper across all 3 interfaces."),
        ("All-Atom Drug-Bound 5O3L & 7PY2 Docking/MD", "Test whether Methylene Blue binds directly to the 5O3L PHF6 groove (mimicking I308P unzipping) and screen non-bridging anionic TDP-43 c-Mods."),
        ("Portfolio Continuity", "All Sim_P13 tables, 350-DPI figures, and CPU scripts are archived cleanly under 01_COMPLETE_ANALYSIS_AND_FIGURES/."),
    ], accent=C_BLUE)

    out_pptx = REP_DIR / "SIM_P13_TAU_TDP43_EXECUTIVE_DECK.pptx"
    prs.save(str(out_pptx))
    print(f"Saved 12-slide widescreen executive deck cleanly: {out_pptx}")


if __name__ == "__main__":
    main()
