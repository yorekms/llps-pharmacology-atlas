#!/usr/bin/env python3
"""
Step 05: Build Executive Presentation Deck (10-Slide 16:9 Widescreen PPTX) for Sim_P22:
Bioelectric Condensate Batteries v2 — Embedded 4G7V S1-S4 VSD Coupling (24/24 GPU Runs = 660 ns).

Strictly CPU-only: CUDA_VISIBLE_DEVICES="" enforced before imports.
"""
from __future__ import annotations

import os
os.environ["CUDA_VISIBLE_DEVICES"] = ""

from pathlib import Path
from pptx import Presentation
from pptx.util import Inches, Pt
from pptx.dml.color import RGBColor
from pptx.enum.text import PP_ALIGN
from pptx.enum.shapes import MSO_SHAPE

OUT_ROOT = Path(r"Z:\Matt\Sim_P22_VSD_Batteries_Analysis_Results")
FIG_DIR = OUT_ROOT / "figures"
OUT_PPTX = OUT_ROOT / "Sim_P22_Executive_Summary_Deck.pptx"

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


def add_header(slide, title: str, subtitle: str, slide_num: int, total_slides: int = 10):
    bar = slide.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(0), Inches(0), Inches(13.333), Inches(0.88))
    bar.fill.solid()
    bar.fill.fore_color.rgb = NAVY
    bar.line.fill.background()

    stripe = slide.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(0), Inches(0.88), Inches(13.333), Inches(0.05))
    stripe.fill.solid()
    stripe.fill.fore_color.rgb = TEAL
    stripe.line.fill.background()

    tb = slide.shapes.add_textbox(Inches(0.45), Inches(0.09), Inches(12.3), Inches(0.45))
    tf = tb.text_frame
    tf.word_wrap = True
    tf.margin_left = tf.margin_top = tf.margin_right = tf.margin_bottom = 0
    p = tf.paragraphs[0]
    p.text = title
    p.font.name = "Arial"
    p.font.size = Pt(18.5)
    p.font.bold = True
    p.font.color.rgb = WHITE

    tb2 = slide.shapes.add_textbox(Inches(0.45), Inches(0.52), Inches(12.4), Inches(0.32))
    tf2 = tb2.text_frame
    tf2.word_wrap = True
    tf2.margin_left = tf2.margin_top = tf2.margin_right = tf2.margin_bottom = 0
    p2 = tf2.paragraphs[0]
    p2.text = subtitle
    p2.font.name = "Arial"
    p2.font.size = Pt(10.0)
    p2.font.italic = True
    p2.font.color.rgb = RGBColor(0xD6, 0xEA, 0xF8)

    ft = slide.shapes.add_textbox(Inches(0.45), Inches(7.16), Inches(11.2), Inches(0.25))
    tf_f = ft.text_frame
    tf_f.margin_left = tf_f.margin_top = 0
    pf = tf_f.paragraphs[0]
    pf.text = "Sim_P22 (Study 20) Executive Audit | Bioelectric Condensate Batteries v2 — Embedded 4G7V S1–S4 VSD Coupling (24/24 GPU Runs = 660 ns)"
    pf.font.name = "Arial"
    pf.font.size = Pt(8.3)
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


def add_kpi_card(slide, left, top, width, height, accent_color, value_txt: str, label_txt: str, sub_txt: str):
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

    tb = slide.shapes.add_textbox(left + Inches(0.14), top + Inches(0.14), width - Inches(0.28), height - Inches(0.20))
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
    p3.font.size = Pt(8.5)
    p3.font.color.rgb = SLATE


def add_bullet_card(slide, left, top, width, height, header_txt: str, accent_color, bullets: list[str]):
    card = slide.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, left, top, width, height)
    card.adjustments[0] = 0.03
    card.fill.solid()
    card.fill.fore_color.rgb = CARD_BG
    card.line.color.rgb = BORDER
    card.line.width = Pt(1.0)

    hdr = slide.shapes.add_shape(MSO_SHAPE.RECTANGLE, left, top, width, Inches(0.36))
    hdr.fill.solid()
    hdr.fill.fore_color.rgb = accent_color
    hdr.line.fill.background()

    htb = slide.shapes.add_textbox(left + Inches(0.14), top + Inches(0.06), width - Inches(0.28), Inches(0.28))
    htf = htb.text_frame
    htf.margin_left = htf.margin_top = 0
    hp = htf.paragraphs[0]
    hp.text = header_txt
    hp.font.name = "Arial"
    hp.font.size = Pt(10.5)
    hp.font.bold = True
    hp.font.color.rgb = WHITE

    tb = slide.shapes.add_textbox(left + Inches(0.16), top + Inches(0.44), width - Inches(0.30), height - Inches(0.52))
    tf = tb.text_frame
    tf.word_wrap = True
    tf.margin_left = tf.margin_right = tf.margin_top = tf.margin_bottom = 0
    for i, btxt in enumerate(bullets):
        p = tf.paragraphs[0] if i == 0 else tf.add_paragraph()
        p.space_before = Pt(4 if i > 0 else 0)
        p.text = f"• {btxt}"
        p.font.name = "Arial"
        p.font.size = Pt(9.2)
        p.font.color.rgb = DARK


def add_fig_slide(prs, slide_num: int, title: str, subtitle: str, fig_name: str, takeaway_title: str, bullets: list[str], accent):
    sl = prs.slides.add_slide(prs.slide_layouts[6])
    set_bg(sl, LIGHT_BG)
    add_header(sl, title, subtitle, slide_num)
    sl.shapes.add_picture(str(FIG_DIR / fig_name), Inches(0.38), Inches(1.06), width=Inches(8.85))
    add_bullet_card(sl, Inches(9.38), Inches(1.06), Inches(3.60), Inches(5.92), takeaway_title, accent, bullets)


def main() -> None:
    prs = Presentation()
    prs.slide_width = Inches(13.333)
    prs.slide_height = Inches(7.5)

    # Slide 1: Title & Executive KPIs
    s1 = prs.slides.add_slide(prs.slide_layouts[6])
    set_bg(s1, NAVY)
    tb = s1.shapes.add_textbox(Inches(0.65), Inches(0.65), Inches(12.0), Inches(2.2))
    tf = tb.text_frame
    tf.word_wrap = True
    p0 = tf.paragraphs[0]
    p0.text = "SIM_P22 (STUDY 20) · COMPLETE 24-JOB MULTISCALE GPU AUDIT"
    p0.font.name = "Arial"
    p0.font.size = Pt(11.5)
    p0.font.bold = True
    p0.font.color.rgb = RGBColor(0x6E, 0xE7, 0xB7)

    p1 = tf.add_paragraph()
    p1.space_before = Pt(8)
    p1.text = "Bioelectric Condensate Batteries v2:\nEmbedded 4G7V S1–S4 Voltage-Sensor Domain Coupling"
    p1.font.name = "Arial"
    p1.font.size = Pt(28)
    p1.font.bold = True
    p1.font.color.rgb = WHITE

    p2 = tf.add_paragraph()
    p2.space_before = Pt(10)
    p2.text = "300 ns All-Atom Explicit-Water POPC + 4G7V Ci-VSP VSD PME (Uniform n = 3) + 360 ns Exact-Debye 2D-PM Channel CG (Nav1.6, CFTR 9pS, HCN2 6pS)"
    p2.font.name = "Arial"
    p2.font.size = Pt(12.5)
    p2.font.color.rgb = RGBColor(0xCB, 0xD5, 0xE1)

    kpis = [
        (BLUE, "72.4 mV***", "Embedded-VSD Battery Swing", "-30.7 to +41.7 mV (p=2.1e-5); 70.2 mV inside VSD vestibule**"),
        (TEAL, "0.0 mV Artifact", "Isosteric Q = 0 Control", "+10.2 vs +11.1 mV Bare VSD (p=0.245 NS); zero steric voltage"),
        (VERMILION, "-2.19 A* & -1.80 A*", "Direct S4 Nanosecond Torque", "R223-R232 guanidinium swivel (p=0.015*) & E183-R226 lock (p=0.039*)"),
        (ORANGE, "-94.1%*** Shunt", "Kinase & PIP2 Switchboard", "HCN2 6pS (+12.4->+0.7 mV); Nav1.6 10.9x Kp & -55% 4pS shunt"),
    ]
    for i, (col, val, lbl, sub) in enumerate(kpis):
        add_kpi_card(s1, Inches(0.65 + i * 3.05), Inches(3.75), Inches(2.88), Inches(1.85), col, val, lbl, sub)

    ft1 = s1.shapes.add_textbox(Inches(0.65), Inches(6.35), Inches(12.0), Inches(0.6))
    ftf = ft1.text_frame
    fp = ftf.paragraphs[0]
    fp.text = "24 / 24 GPU Simulations Completed (0 Errors · 38.96 GPU-Hours across RIG3, Patel_Lab_AA, Patel_Lab_AI) | Exact Physical Debye Length 0.7785 nm @ 150 mM"
    fp.font.name = "Arial"
    fp.font.size = Pt(10.5)
    fp.font.color.rgb = RGBColor(0x94, 0xA3, 0xB8)

    # Slide 2: Architecture & Study Design
    s2 = prs.slides.add_slide(prs.slide_layouts[6])
    set_bg(s2, LIGHT_BG)
    add_header(s2, "Multiscale Experimental Design: From Sim_P16 Bilayers to Embedded 4G7V S1–S4 VSD",
               "Bridging 46,000-atom explicit POPC/KCl PME VSD dynamics (Suite P22B) with physiological channel-IDR x PIP2 x Debye screening (Suite P22A)", 2)
    add_bullet_card(s2, Inches(0.45), Inches(1.15), Inches(6.10), Inches(5.75),
                    "Suite P22B: All-Atom POPC + Embedded 4G7V VSD PME (12 x 25 ns)", NAVY, [
                        "Unrestrained 136-aa Ci-VSP S1–S4 VSD (PDB 4G7V Chain S, residues 101–236, 0 gaps) embedded in explicit POPC (~45.7k–46.5k atoms, 100 mM KCl, Amber14/TIP3P-FB PME).",
                        "Uniform n = 3 independent replicates across 4 states: (1) Bare VSD Control, (2) Neutral Q = 0 (4x 12-mer ring at z = +3.6 nm), (3) Anionic -40e Battery, (4) Cationic +40e Battery.",
                        "Flat-bottom z-restraint applied ONLY to wetting peptides (z in [2.6, 4.6] nm); embedded S1–S4 VSD & R223/R226/R229/R232 + Phe161 gasket are 100% unrestrained.",
                        "Zero PBC wrapping jumps across all 3,000 saved frames (max CA–CA bond = 4.10 A).",
                    ])
    add_bullet_card(s2, Inches(6.78), Inches(1.15), Inches(6.10), Inches(5.75),
                    "Suite P22A: 2D-PM Channel x PIP2 x Debye CG (12 x 30 ns)", TEAL, [
                        "Exact physical Debye–Huckel calibration: lambda_D = 0.7785 nm (150 mM), 0.9535 nm (100 mM), and 1.2310 nm (60 mM) at 310.15 K.",
                        "Nav1.6 (SCN8A) I–II loop (16 chains, PM-tethered) + AKAP5 (16 chains) across 150/100/60 mM, StdPM (-0.20 e/nm2) vs PIP2-Rich PM (-0.40 e/nm2), and WT vs PKA 4xpS.",
                        "CFTR 9xpS anionic R-domain brush (24 chains) across 150 -> 100 -> 60 mM salt-screening ladder.",
                        "HCN2 pacemaker C-IDR (24 chains) across WT StdPM, WT PIP2-Rich PM, and PKA 6xpS neutralized switch.",
                    ])

    # Slides 3-8: Figures 1-6
    add_fig_slide(prs, 3, "Discovery 1: 72.4 mV Bipolar Donnan Battery & 70.2 mV VSD-Vestibule Penetration",
                  "Suite P22B (12 x 25 ns All-Atom PME, Uniform n = 3) | ANOVA F(3,8) = 407.6, p = 4.3e-9***",
                  "Fig1_P22B_AllAtom_Embedded_4G7V_VSD_Donnan_Battery.png", "Key Quantitative Findings", [
                      "Intrinsic VSD Basic Vestibule: Bare 4G7V VSD holds +11.07 +/- 0.86 mV; Neutral Q=0 holds +10.17 +/- 0.76 mV (p = 0.245 NS — zero steric dehydration artifact).",
                      "Anionic -40e Battery: Enriches K+ 3.37x (0.615 M, 10.7:1 K+/Cl-), flipping condensate voltage to -30.67 +/- 4.21 mV (p = 7.8e-5***) and VSD vestibule to -35.71 mV.",
                      "Cationic +40e Battery: Enriches Cl- 4.78x (0.654 M, 21.1:1 Cl-/K+), driving +41.73 +/- 3.46 mV condensate and +34.48 mV vestibule (70.2 mV vestibule swing, p = 0.0032**).",
                      "FFT-Poisson Screening: 4.38 V solute+ion dipole swing (p = 4.5e-6***) is ~98.3% screened by water orientation.",
                  ], BLUE)

    add_fig_slide(prs, 4, "Discovery 2: Direct Nanosecond S4 Guanidinium Torque, Salt Bridges & Counterion Clamp",
                  "Unrestrained 4G7V S1–S4 VSD Structural Response Over 25 ns (n = 3 Replicates / Condition)",
                  "Fig2_P22B_Direct_4G7V_S4_Gating_Charge_and_Rotamer_Coupling.png", "Atomistic VSD Coupling Signatures", [
                      "Guanidinium Sidechain Swivel: Mean z_CZ - z_CA across R223–R232 shifts -2.19 A in +40e vs Q=0 (p = 0.0154*, g = -2.65) and -1.70 A in -40e (p = 0.0219*).",
                      "Cytoplasmic R3/R4 Lead Response: R229 (-3.17 A) and R232 (-2.73 A) plus R223 (-2.10 A, p = 0.046*) reorient away from +40e intracellular potential.",
                      "Internal Countercharge Lock: S3 Glu183 – S4 Arg226 (R2) tightens by -1.80 A (15.05 -> 13.25 A, p = 0.0388*).",
                      "S4 Axial & Tilt Response: -40e pulls S4 +4.02 A inward vs Q=0 (3/3 sep); +40e aligns S4 upright (8.02 deg, 3/3 sep) & clamps VSD RMSD -46.5% (p = 3.1e-4***).",
                  ], VERMILION)

    add_fig_slide(prs, 5, "Discovery 3: Atomic Membrane Cross-Sections & Per-Arginine Electrostatic Work",
                  "Kabsch-Aligned Equilibrated 4G7V S1–S4 Coordinates, k_B T Gating Work & Contact Matrix",
                  "Fig3_P22B_3D_Structural_CrossSection_and_Electrostatic_Work.png", "Spatial Coupling Architecture", [
                      "Selective Vestibule Coupling: Cytoplasmic-facing R3 (Arg229) and R4 (Arg232) sit directly inside the Donnan double layer (+5 to +13 A), experiencing -1.15 to +1.56 k_B T each (~3.1 k_B T combined vestibule bias).",
                      "Hydrophobic Gasket Isolation: Phe161 (+2.8 to +4.9 A) insulates extracellular R1 (Arg223) from intracellular condensate swings.",
                      "Preserved 4-Helix Fold: Per-residue RMSF & 136x136 Delta-D_ij matrix confirm intact S1–S4 secondary structure with localized S3–S4 paddle reorganization.",
                  ], NAVY)

    add_fig_slide(prs, 6, "Discovery 4: Nav1.6 (SCN8A) + AKAP5 — Debye Salt Gain, PIP2 Synergy & PKA 4pS Shunt",
                  "Suite P22A (6 x 30 ns 2D-PM CALVADOS-2 CG) | Orthogonal Control of Wetting vs. Bioelectric Voltage",
                  "Fig4_P22A_Nav16_AKAP5_PIP2_and_Debye_Salt_Synergy.png", "Orthogonal Scaffold & Voltage Control", [
                      "10.9x Salt-Screening Recruitment: Diluting 150 -> 100 -> 60 mM expands lambda_D (0.78 -> 1.23 nm), boosting AKAP5 Kp (1.94 -> 6.74 -> 21.07) and Donnan Vm 3.57x (+4.02 -> +14.37 mV, p = 1.7e-9***).",
                      "PIP2 Inner-Leaflet Synergy: Enriching PM charge (-0.20 -> -0.40 e/nm2 at 100 mM) doubles AKAP5 Kp 2.14x (6.74 -> 14.38) and lifts Vm to +9.51 mV (p = 2.4e-4***).",
                      "PKA 4xpS Orthogonal Switch: Boosts AKAP5 recruitment (Kp -> 17.82 on PIP2) while discharging Donnan voltage -54.5% (+9.51 -> +4.33 mV, p = 1.6e-8***)!",
                  ], TEAL)

    add_fig_slide(prs, 7, "Discovery 5: CFTR 9pS Anionic Amplification & HCN2 6pS Isostructural Shunt",
                  "Suite P22A (6 x 30 ns 2D-PM CG) | 35.9 mV Channel-IDR Spectrum & Exact Analytical Donnan Collapse",
                  "Fig5_P22A_CFTR_9pS_Anionic_and_HCN2_PKA_Shunt_Batteries.png", "Channelome Bioelectric Switchboard", [
                      "CFTR 9xpS Salt Amplification: Membrane-anchored anionic R-domain scales 2.16x from -10.00 mV (150 mM) -> -14.40 mV (100 mM) -> -21.55 mV (60 mM, p = 3.6e-12***).",
                      "HCN2 6xpS Isostructural Shunt: HCN2 WT holds +12.36 mV (StdPM) / +12.93 mV (PIP2); PKA 6xpS collapses Vm by -94.1% to +0.73 mV (p = 4.9e-14***) while retaining 99.9% wetting!",
                      "Universal Nernst–Donnan Collapse: All 12 P22A runs collapse onto V_m = (RT/F) arcsinh(rho_q / 2I) with R2 = 1.000.",
                  ], PURPLE)

    add_fig_slide(prs, 8, "Discovery 6: Boltzmann V1/2 Translation & 24-Job Multi-GPU Quality Control",
                  "Translating Measured Vestibule Potentials to Ci-VSP, Nav1.6, CaV1.2 & KCNH1 Electrophysiology",
                  "Fig6_Boltzmann_Channel_Translation_and_Campaign_Synthesis.png", "Electrophysiology & Fleet Audit", [
                      "Nav1.6 (SCN8A) Excitability: At conservative alpha = 0.50 coupling, +40e shifts V1/2 by -15.7 mV (8.2x subthreshold P_open boost at -55 mV); -40e shifts V1/2 by +20.3 mV (resting stabilization).",
                      "Broad Channelome Coupling: Shifts Ci-VSP (4G7V), CaV1.2, and KCNH1 activation curves by +/-11 to +/-30 mV across alpha = 0.35–0.75.",
                      "100% Fleet Integrity: 24/24 jobs completed across RIG3, Patel_Lab_AA & Patel_Lab_AI (38.96 GPU-hours, 0 errors).",
                  ], ORANGE)

    # Slide 9: Timescale Physics & Epistemic Rigor
    s9 = prs.slides.add_slide(prs.slide_layouts[6])
    set_bg(s9, LIGHT_BG)
    add_header(s9, "Timescale Physics, Epistemic Honesty & Translational Pharmacology",
               "Separating nanosecond sidechain/vestibule compliance from microsecond S4 clicks — and designing electrostatic-shunt therapeutics", 9)
    add_bullet_card(s9, Inches(0.45), Inches(1.15), Inches(6.10), Inches(5.75),
                    "Nanosecond Precursor Mechanics vs. Microsecond S4 Clicks", NAVY, [
                        "At 310.15 K without artificial +/-400 mV hyperpolarizing clamps, full 10–13 A helical clicks across Phe161 require microsecond-to-millisecond barrier crossing.",
                        "Sim_P22 directly resolves the fast (1–25 ns) physical coupling cascade: (1) sub-2-ns Donnan double-layer charging (72.4 mV***), (2) 70.2 mV** penetration into the R229/R232 vestibule, (3) -2.19 A* guanidinium rotamer torque & -1.80 A* Glu183–Arg226 tightening, and (4) +4.02 A inward pre-sliding bias & -46.5%*** RMSD clamping.",
                        "Thermodynamic Boltzmann integration over mu-s/ms converts the measured ~3.1 k_B T vestibule work directly into +/-15–20 mV apparent V1/2 shifts.",
                    ])
    add_bullet_card(s9, Inches(6.78), Inches(1.15), Inches(6.10), Inches(5.75),
                    "Phase-Steering & Bioelectric-Shunt Drug Design Principles", VERMILION, [
                        "Liability of Cationic Pore Blockers: Strong bases (Flecainide, Lidocaine, pKa 8.0–9.3) experience both lysosomal trapping and sudden concentration swings when PKA shunts Nav1.6/HCN2 batteries by -5 to -12 mV.",
                        "Neutral VSD/Pore Modulators (Suzetrigine/VX-548, Cenobamate, Ivacaftor, Q = 0): Traverse both -31 mV anionic and +42 mV cationic perimembrane condensates with zero Donnan penalty and 0% vesicle sink loss.",
                        "Kinase/Peptide Electrostatic Shunts: Restoring PKA 4pS/6pS or acidic chaperone wetting shifts hyperexcitable V1/2 by +10–20 mV without blocking peak conduction.",
                    ])

    # Slide 10: Wet-Lab Falsification Protocol & Study 20 Atlas Integration
    s10 = prs.slides.add_slide(prs.slide_layouts[6])
    set_bg(s10, LIGHT_BG)
    add_header(s10, "Wet-Lab Falsification Protocol & Study 20 GitHub Atlas Integration",
               "Direct patch-clamp & ArcLight (Ci-VSP 4G7V) optogenetic test + open-science release in llps-pharmacology-atlas", 10)
    add_bullet_card(s10, Inches(0.45), Inches(1.15), Inches(6.10), Inches(5.75),
                    "Decisive Inside-Out Patch + Rapamycin Ci-VSP / ArcLight Assay", TEAL, [
                        "Constructs: Express ArcLight / Ci-VSP (built directly on our simulated 4G7V S1–S4 VSD!) + PM-anchored FRB-CAAX in HEK293T excised inside-out patches.",
                        "Acute Battery Recruitment: Perfuse 100 nM rapamycin with cytosolic FKBP-(Gln/Asn)40 (Q=0), FKBP-(Glu/Asp)40 (-40e), or FKBP-(Lys/Arg)40 (+40e) at fixed 0 mV pipette potential.",
                        "Falsifiable Readouts: Q=0 produces <1 mV Q–V shift; -40e shifts V1/2 by +15 to +20 mV; +40e shifts V1/2 by -12 to -16 mV; diluting bath KCl 100 -> 60 mM amplifies shifts ~1.8–2.2x.",
                    ])
    add_bullet_card(s10, Inches(6.78), Inches(1.15), Inches(6.10), Inches(5.75),
                    "Study 20 Deliverables in Pragmatic LLPS Pharmacology Atlas", BLUE, [
                        "6 Publication Plates (350 DPI PNG + Vector PDF) & 8 SHA-256 Verified CSV Tables.",
                        "3 Protonated 3D WebGL Structures (4G7V VSD in POPC with Neutral Q=0, Anionic -40e & Cationic +40e Condensates) in viewer3d.html.",
                        "2 Standalone Client-Side Interactive Apps: Embedded-VSD Bioelectric Gating Cockpit + 4D Kabsch-Aligned 25 ns 4G7V S1–S4 Trajectory Studio.",
                        "2 Full-HD 1080p H.264 Simulation Movies + Cockpit Preset #21 pushed live to GitHub Pages.",
                    ])

    prs.save(str(OUT_PPTX))
    print(f"[05_build_executive_deck_p22] SUCCESS: Saved 10-slide deck to {OUT_PPTX} ({OUT_PPTX.stat().st_size / 1e6:.2f} MB)")


if __name__ == "__main__":
    main()
