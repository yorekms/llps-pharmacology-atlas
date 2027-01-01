#!/usr/bin/env python3
r"""Build 10-slide 16:9 Executive Summary Deck for Sim_P26 (100% CPU-Only)."""
from __future__ import annotations

import os
os.environ["CUDA_VISIBLE_DEVICES"] = ""

from pathlib import Path
from PIL import Image
from pptx import Presentation
from pptx.util import Inches, Pt
from pptx.dml.color import RGBColor
from pptx.enum.text import PP_ALIGN
from pptx.enum.shapes import MSO_SHAPE

OUT_ROOT = Path(r"Z:\Matt\Sim_P26_TLR4_Myddosome_Analysis")
FIG_DIR = OUT_ROOT / "figures"
OUT_PPTX = OUT_ROOT / "Sim_P26_TLR4_Myddosome_Sepsis_Executive_Deck.pptx"

NAVY = RGBColor(0x0B, 0x17, 0x2A)
DARK = RGBColor(0x13, 0x23, 0x3D)
SLATE = RGBColor(0x47, 0x55, 0x69)
LIGHT_BG = RGBColor(0xF8, 0xFA, 0xFC)
WHITE = RGBColor(0xFF, 0xFF, 0xFF)
SKY = RGBColor(0x02, 0x84, 0xC7)
SKY_LT = RGBColor(0x38, 0xBD, 0xF8)
TEAL = RGBColor(0x0D, 0x94, 0x88)
GREEN = RGBColor(0x05, 0x96, 0x69)
RED = RGBColor(0xDC, 0x26, 0x26)
AMBER = RGBColor(0xD9, 0x77, 0x06)
PURPLE = RGBColor(0x7C, 0x3A, 0xED)
INK = RGBColor(0x0F, 0x17, 0x2A)
BORDER = RGBColor(0xCB, 0xD5, 0xE1)

prs = Presentation()
prs.slide_width = Inches(13.333)
prs.slide_height = Inches(7.5)
BLANK = prs.slide_layouts[6]


def set_bg(slide, color: RGBColor):
    fill = slide.background.fill
    fill.solid()
    fill.fore_color.rgb = color


def add_rect(slide, l, t, w, h, fill_c, line_c=None, lw=1.0, rounded=True):
    st = MSO_SHAPE.ROUNDED_RECTANGLE if rounded else MSO_SHAPE.RECTANGLE
    sh = slide.shapes.add_shape(st, Inches(l), Inches(t), Inches(w), Inches(h))
    sh.fill.solid()
    sh.fill.fore_color.rgb = fill_c
    if line_c:
        sh.line.color.rgb = line_c
        sh.line.width = Pt(lw)
    else:
        sh.line.fill.background()
    if rounded:
        sh.adjustments[0] = 0.06
    return sh


def add_text(slide, l, t, w, h, text, size=12, bold=False, color=INK, align=PP_ALIGN.LEFT, font="Calibri"):
    tb = slide.shapes.add_textbox(Inches(l), Inches(t), Inches(w), Inches(h))
    tf = tb.text_frame
    tf.word_wrap = True
    tf.margin_left = Inches(0.04)
    tf.margin_right = Inches(0.04)
    tf.margin_top = Inches(0.02)
    tf.margin_bottom = Inches(0.02)
    p = tf.paragraphs[0]
    p.alignment = align
    r = p.add_run()
    r.text = text
    r.font.name = font
    r.font.size = Pt(size)
    r.font.bold = bold
    r.font.color.rgb = color
    return tb


def add_bullets(slide, l, t, w, h, items, size=10.5, color=INK, space_after=6):
    tb = slide.shapes.add_textbox(Inches(l), Inches(t), Inches(w), Inches(h))
    tf = tb.text_frame
    tf.word_wrap = True
    tf.margin_left = Inches(0.05)
    tf.margin_right = Inches(0.05)
    tf.margin_top = Inches(0.03)
    tf.margin_bottom = Inches(0.03)
    for idx, (lead, body) in enumerate(items):
        p = tf.paragraphs[0] if idx == 0 else tf.add_paragraph()
        p.space_after = Pt(space_after)
        p.line_spacing = 1.15
        r1 = p.add_run()
        r1.text = "• " + lead + " "
        r1.font.name = "Calibri"
        r1.font.size = Pt(size)
        r1.font.bold = True
        r1.font.color.rgb = NAVY
        r2 = p.add_run()
        r2.text = body
        r2.font.name = "Calibri"
        r2.font.size = Pt(size)
        r2.font.color.rgb = color
    return tb


def add_header(slide, badge: str, title: str, page_num: int):
    set_bg(slide, LIGHT_BG)
    add_rect(slide, 0, 0, 13.333, 0.86, NAVY, rounded=False)
    add_rect(slide, 0.35, 0.16, 2.55, 0.24, SKY, rounded=True)
    add_text(slide, 0.37, 0.16, 2.51, 0.24, badge, size=8.8, bold=True, color=WHITE, align=PP_ALIGN.CENTER)
    add_text(slide, 0.35, 0.42, 11.9, 0.38, title, size=17.0, bold=True, color=WHITE)
    add_text(slide, 12.25, 0.18, 0.8, 0.28, f"{page_num} / 10", size=10.0, bold=True, color=SKY_LT, align=PP_ALIGN.RIGHT)
    add_text(slide, 0.35, 7.18, 12.6, 0.24,
             "Sim_P26 TLR4 Myddosome (TIRAP/MYD88/TICAM2) × PIP2 & Sepsis Atlas  |  36/36 GPU Runs (900 ns MD, 0 Errors)  |  100% CPU Post-Audit",
             size=8.5, color=SLATE)


def add_figure_slide(badge: str, title: str, fig_name: str, callout_title: str, bullets: list[tuple[str, str]],
                     accent: RGBColor, page_num: int):
    sl = prs.slides.add_slide(BLANK)
    add_header(sl, badge, title, page_num)
    card_l, card_t, card_w, card_h = 0.28, 0.98, 9.15, 6.08
    add_rect(sl, card_l, card_t, card_w, card_h, WHITE, line_c=BORDER, lw=1.0)
    img_path = FIG_DIR / fig_name
    with Image.open(img_path) as im:
        iw, ih = im.size
    max_w, max_h = card_w - 0.16, card_h - 0.16
    scale = min(max_w / iw, max_h / ih)
    pic_w, pic_h = iw * scale, ih * scale
    pic_l = card_l + (card_w - pic_w) / 2.0
    pic_t = card_t + (card_h - pic_h) / 2.0
    sl.shapes.add_picture(str(img_path), Inches(pic_l), Inches(pic_t), width=Inches(pic_w), height=Inches(pic_h))
    add_rect(sl, 9.58, 0.98, 3.48, 6.08, WHITE, line_c=accent, lw=1.8)
    add_rect(sl, 9.58, 0.98, 3.48, 0.46, accent, rounded=False)
    add_text(sl, 9.68, 1.04, 3.28, 0.34, callout_title, size=11.8, bold=True, color=WHITE)
    add_bullets(sl, 9.66, 1.54, 3.32, 5.42, bullets, size=10.3, color=INK, space_after=7)


# =============================================================================
# SLIDE 1: HERO TITLE SLIDE
# =============================================================================
s1 = prs.slides.add_slide(BLANK)
set_bg(s1, NAVY)
add_rect(s1, 0, 0, 13.333, 0.14, SKY_LT, rounded=False)
add_rect(s1, 0.65, 0.56, 4.75, 0.36, DARK, line_c=SKY_LT, lw=1.2)
add_text(s1, 0.72, 0.59, 4.62, 0.30, "PUBLICATION-GRADE BIOPHYSICAL AUDIT  |  SIM_P26",
         size=10.5, bold=True, color=SKY_LT)

add_text(s1, 0.65, 1.15, 12.0, 1.45,
         "TLR4 Myddosome (TIRAP / MYD88 / TICAM2)\n× PIP2 Wetting & Sepsis Pharmacology Atlas",
         size=35, bold=True, color=WHITE)
add_text(s1, 0.65, 2.70, 11.8, 0.78,
         "Exact-Debye Membrane Wetting & Genetics (720 ns CG) + Explicit-Water All-Atom TIR Dynamics (2Z5V MYD88 L265P & 2Y92 TIRAP S180L, 180 ns, n = 3) + 6 Clinical Sepsis Therapeutics (36/36 Completed, 0 Errors)",
         size=14.6, color=RGBColor(0xCB, 0xD5, 0xE1))

kpis = [
    ("9.3× (−7.07 mV)", "Acidotic Sepsis Switch", "60 mM super-nucleates PIP2+TIRAP\n+MYD88 (r=+0.89); 300 mM evicts", AMBER),
    ("−21.8% (p=0.011*)", "MYD88 L265P CD-Loop", "2Z5V n=3: CD-loop* & AA-loop**\npre-organized; Latch 2 +0.95 Å", RED),
    ("+0.54 Å (p=0.023*)", "TIRAP S180L DD-Rim", "2Y92 n=3: stabilizes core (1.79 Å)\n& dampens MYD88 Kp (1.77/1.87)", TEAL),
    ("Kp = 1.22 (p=0.049*)", "Atorvastatin Enriches", "ONLY sepsis drug enriched in core;\ncross-suite Dex audit resolved", GREEN),
]
for i, (val, lbl, sub, col) in enumerate(kpis):
    x0 = 0.65 + i * 3.06
    add_rect(s1, x0, 3.85, 2.88, 2.15, DARK, line_c=col, lw=2.0)
    add_rect(s1, x0, 3.85, 2.88, 0.12, col, rounded=False)
    add_text(s1, x0 + 0.14, 4.10, 2.60, 0.45, val, size=19.2, bold=True, color=WHITE)
    add_text(s1, x0 + 0.14, 4.60, 2.60, 0.40, lbl, size=11.5, bold=True, color=SKY_LT)
    add_text(s1, x0 + 0.14, 5.08, 2.60, 0.80, sub, size=9.6, color=RGBColor(0xCB, 0xD5, 0xE1))

add_text(s1, 0.65, 6.52, 12.0, 0.55,
         "Anchored to Jonathan Kagan's TLR4 Myddosome Architecture  •  12.99 GPU-hr across 3 CUDA Workstations  •  100% CPU Post-Audit on Z:\\Matt\\Sim_P26_TLR4_Myddosome_Analysis\\",
         size=10.3, color=RGBColor(0x94, 0xA3, 0xB8))


# =============================================================================
# SLIDE 2: KAGAN MYDDOSOME ARCHITECTURE & 3-SUITE CAMPAIGN DESIGN
# =============================================================================
s2 = prs.slides.add_slide(BLANK)
add_header(s2, "BIOLOGICAL FRAMEWORK", "Mapping Jonathan Kagan's TLR4 Myddosome Paradigm to Sim_P26 Multiscale Suites", 2)

add_rect(s2, 0.35, 1.05, 6.15, 5.95, WHITE, line_c=NAVY, lw=1.5)
add_rect(s2, 0.35, 1.05, 6.15, 0.45, NAVY, rounded=False)
add_text(s2, 0.48, 1.11, 5.90, 0.34, "Kagan TLR4 Signaling Pillars Tested in Sim_P26", size=12.5, bold=True, color=WHITE)
add_bullets(s2, 0.45, 1.60, 5.95, 5.25, [
    ("Sorting vs. Signaling Adaptors (Kagan & Medzhitov 2006):", "TIRAP (MAL) uses an N-terminal polybasic motif to bind plasma-membrane PIP2 and nucleate MYD88 Myddosome oligomers (3MOP DD tower + TIR filaments)."),
    ("Spatial Bifurcation at Endosomes (Kagan et al. 2008):", "Upon TLR4 endocytosis, anionic TICAM2 (TRAM, −11.3e) recruits TRIF for IFN-β; how does TRAM compete with TIRAP for MYD88 in dense assemblies?"),
    ("Human Disease Genetics:", "Waldenström MYD88 L265P drives constitutive TIR polymerization, BB-loop R196C causes pyogenic immunodeficiency, and TIRAP S180L (rs8177374) protects humans against severe septic shock."),
    ("Sepsis Microenvironment & Drugs:", "How does acidotic/hypotonic sepsis (60 mM) reshape PIP2 Donnan electrostatics, and which clinical sepsis drugs actually penetrate the Myddosome core?"),
], size=10.8, space_after=8)

suites = [
    ("Suite P26A · Exact-λ_D Myddosome Wetting & Genetics CG (18 × 30 ns = 540 ns)",
     "CALVADOS-2 @ 310.15 K (λ_D = 1.231 / 0.7785 / 0.5505 nm at 60 / 150 / 300 mM).\n• TIRAP + MYD88 ± PIP2 (slab/disp), S180L, Polybasic Kill-Switch, L265P, R196C.\n• Endosomal TICAM2 + MYD88, Full Triad, 60/150/300 mM salt, +150-mol TAK-242/Cromolyn/Dex.",
     SKY),
    ("Suite P26B · Explicit-Water All-Atom TIR Domain MD (12 × 15 ns = 180 ns, n = 3)",
     "Amber14 / TIP3P-FB / 150 mM KCl PME (~14k–15.3k atoms, 0 tears, ultra-tight 1.58–2.99 Å RMSD).\n• 2Z5V Human MYD88 TIR: WT (n=3) vs L265P [PDB Leu105 = UniProt Leu252 = RefSeq Leu265] (n=3).\n• 2Y92 Human TIRAP TIR: WT (n=3) vs S180L sepsis-protective variant (n=3).",
     RED),
    ("Suite P26C · Clinical Sepsis Drug Partitioning (6 × 30 ns = 180 ns)",
     "Direct partitioning & cross-suite integrity audit in PIP2-nucleated Myddosome:\nTAK-242 (0e), Cromolyn (−2e), Dexamethasone (0e), Atorvastatin (−1e), Eritoran-Core (−2e), Hydrocortisone (0e).",
     GREEN),
]
y0 = 1.05
for ttl, txt, col in suites:
    add_rect(s2, 6.72, y0, 6.26, 1.84, WHITE, line_c=col, lw=1.6)
    add_rect(s2, 6.72, y0, 0.14, 1.84, col, rounded=False)
    add_text(s2, 6.98, y0 + 0.10, 5.88, 0.34, ttl, size=11.3, bold=True, color=col)
    add_text(s2, 6.98, y0 + 0.46, 5.88, 1.32, txt, size=9.9, color=INK)
    y0 += 2.05


# =============================================================================
# SLIDES 3–7: FIGURE DEEP-DIVES (FIGS 1–5)
# =============================================================================
add_figure_slide(
    "SUITE P26A · PIP2 & GENETICS",
    "Discovery 1: Bidirectional MYD88 Genetics & Direct Proof of Kagan's TIRAP–PIP2 Tether",
    "Fig1_P26A_PIP2_Nucleation_and_Human_Myddosome_Genetics.png",
    "Sorting Tether & Genetics",
    [
        ("PIP2 Tether Falsification:", "WT PIP2 wets TIRAP (r=+0.77) & MYD88 (+0.69) at −2.73 mV; TIRAP Polybasic Kill-Switch (−10e) inverts r(TIRAP, PIP2) to −0.16 (PIP2 f40 0.51 → 0.37, Vd=−3.77 mV)!"),
        ("Bidirectional MYD88 Gating:", "Hyperactive L265P boosts core MYD88 (Kp=3.81, f40=0.593, r_PIP2=+0.78), while BB-loop LoF R196C collapses recruitment (Kp=1.03, f40=0.388, r_TM=+0.13)."),
        ("R196C Preserves Platform:", "Crucially, TIRAP–PIP2 stays intact in R196C (r=+0.79, TIRAP f40=0.62) — proving selective failure of TIRAP→MYD88 handoff."),
        ("Converged S180L Damping:", "TIRAP S180L converges tightly across slab/disp (Kp=1.77 vs 1.87, −24% vs WT+PIP2) while keeping PIP2 binding (+0.76)."),
    ],
    SKY, 3
)

add_figure_slide(
    "SUITE P26A · TRAM & SEPSIS SALT",
    "Discovery 2: Endosomal TICAM2 Competes With TIRAP; 60 mM Acidotic Sepsis Amplifies PIP2 9.3×",
    "Fig2_P26A_TICAM2_Endosome_Triad_and_Sepsis_Salt_Donnan_Switch.png",
    "Endosome & Sepsis Switch",
    [
        ("De Novo TRAM Nucleation:", "Anionic TICAM2 (−11.32e) powerfully co-nucleates MYD88 from dispersed solution (disp Kp=24.3, f40=0.795, r=+0.901; slab Kp=3.33, f40=0.658)."),
        ("Full TLR4 Triad Competition:", "In TIRAP + MYD88 + TICAM2 (P26A_13), TICAM2 competitively sequesters MYD88 (r=+0.77) away from TIRAP (r=+0.35)."),
        ("9.3× Acidotic Sepsis Surge:", "60 mM (λ_D=1.231 nm) amplifies PIP2 V_Donnan to −7.07 mV (vs −0.76 mV at 300 mM), locking all 3 species at r=+0.89 (dz=1.1 nm)!"),
        ("300 mM Salt Kill-Switch:", "High salt (λ_D=0.551 nm) evicts PIP2 completely (r(TIRAP,PIP2) flips +0.89 → −0.54; r(TIRAP,MYD88) drops 2.6× to +0.34)."),
    ],
    PURPLE, 4
)

add_figure_slide(
    "SUITE P26B · 2Z5V MYD88 L265P",
    "Discovery 3: MYD88 L265P Pre-Organizes BCD-Interface CD-Loop (−21.8%*) & Opens Latch 2 (+0.95 Å)",
    "Fig3_P26B_2Z5V_MYD88_L265P_Allosteric_TIR_PreOrganization.png",
    "2Z5V Allosteric Mechanics",
    [
        ("CD-Loop Entropic Pre-Org:", "L265P [PDB Leu105] rigidifies BCD-interface CD-loop (78–97) −21.8% (0.823 → 0.643 Å, 10× tighter SEM, p=0.0114*, p_W=0.0454*, g=−2.89)!"),
        ("AA-Loop Rigidification:", "N-terminal AA-loop (9–34) rigidifies −23.8% (0.847 → 0.645 Å, p=0.0053**, p_W=0.0073**, g=−3.59)."),
        ("Pro105 Allosteric Wedge:", "Proline kink cinches CD-base (L105–97: −2.39 Å, p=0.038*) while wedging βC78 (+1.10 Å, p_W=0.026*) & opening C-term αE (+2.29 Å, p=0.017*)."),
        ("Uniform Latch 2 Opening:", "L105–T130 [L265–T290] expands +0.95 Å across all 3 reps (18.93 → 19.87 Å, zero overlap, g=+1.53) — priming TIR filament assembly."),
    ],
    RED, 5
)

add_figure_slide(
    "SUITE P26B · 2Y92 TIRAP S180L",
    "Discovery 4: Sepsis-Protective TIRAP S180L Stabilizes Core (1.79 Å) & Shifts MYD88-Facing DD-Rim",
    "Fig4_P26B_2Y92_TIRAP_S180L_SepsisProtective_Stabilization.png",
    "2Y92 Sepsis Protection",
    [
        ("Core Backbone Stabilization:", "Hydrophobic Leu180 lowers global RMSD across all 3 reps (2.19 ± 0.16 → 1.79 ± 0.15 Å, −18.3%, g=−1.20) & cuts βC–αC crystal drift −0.95 Å."),
        ("MYD88-Facing DD-Rim Shift:", "Bulky Leu180 pushes DD-loop rim G204 outward (+0.54 Å, p_W=0.024*, g=+2.33) & αC166 (+0.77 Å, p_W=0.020*, g=+2.44)."),
        ("AB-Loop Cinching:", "Allosterically pulls AB-loop res 110 inward −2.01 Å (22.63 → 20.62 Å, p=0.0117*, p_W=0.017*, g=−2.88)."),
        ("Dual-Scale Human Genetics:", "Steric DD-rim remodeling + converged P26A MYD88 damping (Kp 1.77/1.87 vs 2.33) explains calibrated sepsis protection in S180L carriers."),
    ],
    TEAL, 6
)

add_figure_slide(
    "SUITE P26C · SEPSIS DRUGS",
    "Discovery 5: Atorvastatin (−1e) Selectively Enriches (+22%*); Cross-Suite Steroid Audit Resolved",
    "Fig5_P26C_Sepsis_Drug_Partitioning_and_CrossSuite_Audit.png",
    "Sepsis Drug Audit",
    [
        ("Atorvastatin Core Enrichment:", "ONLY sepsis drug to significantly enrich inside Myddosome (Kp=1.220 ± 0.083, p=0.049*, f40=0.437, ΔG=−0.51 kJ/mol, r_PIP2=+0.35): λ=0.78 beats −1e repulsion!"),
        ("TAK-242 Barrier-Free Access:", "Neutral TAK-242 (Kp=1.04) accesses cytosolic TLR4 Cys747 cleanly without disrupting assembly (P26A_16 r_TM=+0.73; P26C_01 +0.64)."),
        ("Eritoran & Hydrocortisone:", "Dianionic Eritoran-Core (−2e, Kp=0.89, r=−0.26) & Hydrocortisone (Kp=0.80, p=0.048*, r_TM=+0.79) are excluded from the core."),
        ("Cross-Suite Dexamethasone Audit:", "P26C_03 Dex r_TM=0.180 (60 mol, dz=22.3 nm) is NOT reproduced at 2.5× dose in P26A_18 (150 mol, r_TM=+0.693, MYD88 Kp=3.58) → nuclear GR mechanism!"),
    ],
    GREEN, 7
)


# =============================================================================
# SLIDE 8: MASTER QUANTITATIVE EVIDENCE TABLE
# =============================================================================
s8 = prs.slides.add_slide(BLANK)
add_header(s8, "MASTER EVIDENCE TABLE", "Verified Quantitative Summary Across Suites P26A (18 CG), P26B (12 All-Atom TIR, n = 3) & P26C (6 Drugs)", 8)

headers = ["Suite / System", "Primary Biophysical Observable", "Control / Baseline", "Perturbed / Mutant", "Fold / Δ Effect", "Statistical / Audit Proof", "Kagan / Sepsis Link"]
rows_tbl = [
    ["P26A · PIP2 Tether", "TIRAP PB-Kill (−10e) on PIP2 Wetting", "WT r(TIRAP,PIP2)=+0.77", "PB-Kill r(TIRAP,PIP2)=−0.16", "Δr = −0.93 (Inverted!)", "PIP2 f40 0.51 → 0.37; Vd −3.77", "Kagan 2006 Tether"],
    ["P26A · MYD88 Gen.", "L265P GoF vs R196C BB-Loop LoF", "WT+PIP2 Kp=2.33 (r=0.62)", "L265P 3.81 / R196C 1.03", "+63% / Complete Loss", "R196C keeps TIRAP–PIP2 +0.79", "Lymphoma vs LoF"],
    ["P26A · TICAM2", "Endosomal TRAM + MYD88 & Full Triad", "Slab Kp=3.33 (r=+0.69)", "Disp Kp=24.3 / Triad r=0.77", "De Novo Super-Nucleat.", "Triad r_MT=+0.77 vs r_TM=+0.35", "Endosomal TRIF"],
    ["P26A · Sepsis Salt", "60 mM Acidotic vs 300 mM High Salt", "300mM Vd=−0.76 (r_TP=−0.54)", "60mM Vd=−7.07 (r=+0.89)", "9.3× Vd / 2.6× r_TM", "λ_D 0.551 → 1.231 nm", "Septic Acidosis"],
    ["P26B · 2Z5V (n=3)", "MYD88 L265P CD-Loop & AA-Loop RMSF", "CD 0.823 / AA 0.847 Å", "CD 0.643 / AA 0.645 Å", "−21.8% / −23.8% Rigid", "p_W=0.045* / 0.007**, g=−2.9/−3.6", "BCD TIR Filament"],
    ["P26B · 2Z5V (n=3)", "L105–βC78 Wedge & Latch 2 Opening", "βC78 17.98 / L2 18.93 Å", "βC78 19.08 / L2 19.87 Å", "+1.10 Å* / +0.95 Å", "βC78 p_W=0.026*; CD97 −2.39 Å*", "Pro105 Allostery"],
    ["P26B · 2Y92 (n=3)", "TIRAP S180L DD-Rim, αC & AB-Loop", "DD 7.82 / AB 22.63 Å", "DD 8.36 / AB 20.62 Å", "+0.54 Å* / −2.01 Å*", "p_W=0.024* / 0.017*; RMSD 1.79 Å", "Sepsis Protection"],
    ["P26C · Atorva/TAK", "Atorvastatin (−1e) & TAK-242 (0e)", "Ideal Uniform Kp = 1.00", "Atorva 1.22* / TAK 1.04", "+22% Core Enriched*", "p=0.049* (Atorva), r_PIP2=+0.35", "Statin Pleiotropy"],
    ["P26C · Steroids", "Hydrocortisone & Cross-Suite Dex Audit", "P26C_03 Dex r_TM=0.18", "P26A_18 Dex (2.5×) +0.69", "Hydrocort Kp=0.803*", "p=0.048* (Hydro); Dex drift audit", "Nuclear GR Action"],
]

tbl_shape = s8.shapes.add_table(len(rows_tbl) + 1, len(headers), Inches(0.32), Inches(1.06), Inches(12.69), Inches(5.85))
tbl = tbl_shape.table
col_w = [1.48, 2.65, 1.80, 1.84, 1.62, 2.00, 1.30]
for ci, w in enumerate(col_w):
    tbl.columns[ci].width = Inches(w)

for ci, h in enumerate(headers):
    cell = tbl.cell(0, ci)
    cell.fill.solid(); cell.fill.fore_color.rgb = NAVY
    p = cell.text_frame.paragraphs[0]
    p.alignment = PP_ALIGN.LEFT
    r = p.add_run(); r.text = h; r.font.name = "Calibri"; r.font.size = Pt(9.8); r.font.bold = True; r.font.color.rgb = WHITE

for ri, rdata in enumerate(rows_tbl, start=1):
    bg = WHITE if ri % 2 == 1 else RGBColor(0xF1, 0xF5, 0xF9)
    for ci, val in enumerate(rdata):
        cell = tbl.cell(ri, ci)
        cell.fill.solid(); cell.fill.fore_color.rgb = bg
        p = cell.text_frame.paragraphs[0]
        r = p.add_run(); r.text = val; r.font.name = "Calibri"; r.font.size = Pt(9.1)
        if ci in (0, 4):
            r.font.bold = True
        r.font.color.rgb = RED if ("**" in val or "9.3×" in val or "−21.8%" in val or "+22%" in val or "Inverted!" in val) else INK


# =============================================================================
# SLIDE 9: MASTER SYNTHESIS & 36-JOB QC (FIG 6)
# =============================================================================
add_figure_slide(
    "SYNTHESIS & 36/36 QC",
    "End-to-End Kagan Myddosome Synthesis: All-Atom Forest Plot & 36-Job GPU Quality Control",
    "Fig6_Master_Kagan_Myddosome_Synthesis_and_36_Job_QC.png",
    "Campaign Rigor & QC",
    [
        ("100% Campaign Integrity:", "36/36 GPU trajectories COMPLETED (0 errors, 900.0 ns MD, 12.99 GPU-hr balanced across 3 workstations)."),
        ("Ultra-Tight All-Atom MD:", "All 12 explicit-water TIR trajectories converged at 1.58–2.99 Å RMSD with zero bond tears (max Cα–Cα <= 4.13 Å) & zero PBC wraps."),
        ("Exact Residue Cross-Map:", "Verified 2Z5V PDB Leu105 = UniProt Q99836-1 Leu252 = RefSeq NP_002459.2 Leu265; 8 significant allosteric/RMSF shifts (p < 0.05)."),
        ("Zero-GPU Post-Analysis:", "All extraction, statistical audits, figures, and deck builds ran 100% on CPU while Sim_P27 runs on all 3 GPUs."),
    ],
    NAVY, 9
)


# =============================================================================
# SLIDE 10: TESTABLE MACROPHAGE & SEPSIS EXPERIMENTAL ROADMAP
# =============================================================================
s10 = prs.slides.add_slide(BLANK)
add_header(s10, "WET-LAB ROADMAP", "Falsifiable Live-Cell Macrophage, HDX-MS & Sepsis Pharmacology Experiments", 10)

cards10 = [
    ("1. Live TIRF Acidotic/Osmotic Myddosome Assay",
     [
         ("60 vs 300 mM Shock Test:", "Image mScarlet-MYD88 + GFP-TIRAP puncta in LPS-stimulated iBMDMs under 60 mM acidotic (pH 6.8) vs 300 mM hyperosmolar shock."),
         ("PIP2 Depletion Control:", "Rapamycin-inducible Inp54p PIP2 phosphatase or TIRAP polybasic mutant should abolish plasma-membrane puncta (r_TP: +0.77 → −0.16)."),
     ], AMBER, 0.35, 1.08),
    ("2. HDX-MS & TIRF of L265P vs. R196C",
     [
         ("Entropic Pre-Org Verification:", "HDX-MS of purified MYD88 TIR WT vs L265P predicts −22% CD-loop (78–97) & −24% AA-loop (9–34) protection plus C-terminal αE opening."),
         ("Selective Handoff Failure:", "In MYD88−/− iBMDMs, R196C fails to assemble puncta despite intact GFP-TIRAP–PIP2 membrane patches."),
     ], RED, 6.82, 1.08),
    ("3. Endocytosis-Gated S180L vs. TRAM Assay",
     [
         ("Decouple PM vs Endosome:", "Use Dynasore in TIRAP WT vs S180L macrophages to separate calibrated TNF/IL-6 damping (PM Myddosome) from endosomal TRAM/TRIF IFN-β."),
         ("Competitive TRAM Binding:", "Test whether TICAM2 overexpression outcompetes TIRAP for MYD88 in intact cells (P26A_13 r_MT=+0.77 vs +0.35)."),
     ], TEAL, 0.35, 4.18),
    ("4. 15-Min Pre-Transcriptional Sepsis Drug Screen",
     [
         ("Direct Cytosolic Action:", "Acute 15-min pre-treatment of LPS macrophages with Atorvastatin (+22% core enrich) & TAK-242 (Cys747) vs Dexamethasone/Hydrocortisone."),
         ("Non-Genomic Falsifier:", "Predicts rapid p-IRAK4 / Myddosome blunting by TAK-242 & Atorvastatin, extracellular-only block by Eritoran, and zero rapid lysis by steroids."),
     ], GREEN, 6.82, 4.18),
]

for ttl, blts, col, x0, y0 in cards10:
    add_rect(s10, x0, y0, 6.16, 2.86, WHITE, line_c=col, lw=1.8)
    add_rect(s10, x0, y0, 6.16, 0.44, col, rounded=False)
    add_text(s10, x0 + 0.14, y0 + 0.06, 5.88, 0.34, ttl, size=12.0, bold=True, color=WHITE)
    add_bullets(s10, x0 + 0.10, y0 + 0.54, 5.96, 2.22, blts, size=10.5, color=INK, space_after=8)

prs.save(str(OUT_PPTX))
print(f"Saved {OUT_PPTX} ({OUT_PPTX.stat().st_size/1e6:.2f} MB, {len(prs.slides)} slides)")
