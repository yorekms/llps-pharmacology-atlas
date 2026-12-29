#!/usr/bin/env python3
"""Wave 6 / Module 6C: Multi-Compartment Airway, Mast-Cell & Autoimmune PK/PD Models:
  1. The 8-Charge-Unit RA/Lupus Electrostatic Mirror (`MTX-Glu1..5` vs `HCQ` & Redesigns):
     Couples exact diprotic de Duve / Trapp-Horobin trans-lysosomal pH-partitioning
     `K_lyso_HH(pKa1, pKa2)` (quadratic in [H+]_lyso/[H+]_cyto for dicationic HCQ/CQ!)
     with nuclear cationic `SRRM2` speckle (`+36.8 mV` Donnan) polyglutamation trapping
     (`MTX-Glu1 Q=-2 -> Glu3 Q=-4 -> Glu5 Q=-6`), explaining BOTH:
       (a) Why weekly low-dose Methotrexate builds a 4-8 week nuclear-speckle depot with
           0% lysosomal phospholipidosis; and
       (b) Why dicationic Hydroxychloroquine (700 L/kg!) suffers chronic retinal/cardiac
           lysosomal phospholipidosis (t50 > 40 d), and how dual 3-F-quinoline + M5/M7
           neutralization slashes `K_lyso_HH` >1,000-fold!
  2. Montelukast Albumin-Masked CNS Condensate Trap & Cromolyn 55-Year Mast-Cell Paradox:
     Quantifies (a) free-fraction plasma albumin masking (`99.8%` bound -> tiny systemic
     Vdss 0.15 L/kg) vs. intracellular CNS synaptic `SYN1` / lipid accumulation (`cLogP 8.95`)
     rescued by `Montelukast_M6_AirwayPolar` (`cLogP 3.85`, `TPSA 137 A^2`), and (b)
     Cromolyn (`Q=-2, TPSA 174`) passive mucosal permeation barrier vs. `Cromolyn_MOD3_Mono`
     (`Q=-1, TPSA 116`) & cationic (`Azelastine`/`Ketotifen`) vs. zwitterionic (`Cetirizine`)
     mast-cell `LAT-6pY` / granule engagement!
"""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path("/home/yorekms/.gemini/antigravity/scratch/llps-pragmatic-simulations/wave06_airway_autoimmune")
RES_DIR = ROOT / "results"


def hh_lyso_ratio_multisite(imode: str, pka1: float | None, pka2: float | None, ph_lyso: float = 4.8, ph_cyto: float = 7.4) -> float:
    """Exact mono- and di-basic de Duve / Trapp-Horobin trans-lysosomal pH-partitioning ratio.
    For dibasic drugs (HCQ/CQ), total/neutral = 1 + 10^(pKa1-pH) + 10^(pKa1+pKa2-2*pH),
    producing QUADRATIC trapping in [H+]_lyso/[H+]_cyto!"""
    if imode == "neutral" or pka1 is None or (isinstance(pka1, float) and math.isnan(pka1)):
        return 1.0
    if imode == "base":
        return (1.0 + 10.0 ** (pka1 - ph_lyso)) / (1.0 + 10.0 ** (pka1 - ph_cyto))
    if imode == "dibase":
        p2 = pka2 if (pka2 is not None and not (isinstance(pka2, float) and math.isnan(pka2))) else (pka1 - 1.5)
        num = 1.0 + 10.0 ** (pka1 - ph_lyso) + 10.0 ** (pka1 + p2 - 2.0 * ph_lyso)
        den = 1.0 + 10.0 ** (pka1 - ph_cyto) + 10.0 ** (pka1 + p2 - 2.0 * ph_cyto)
        return num / den
    if imode == "zwitterion":
        # Zwitterionic neutral/dipolar microstate dominates at both pH 7.4 and pH 4.8 -> ~1x!
        p_b = pka2 if (pka2 is not None and not (isinstance(pka2, float) and math.isnan(pka2))) else 8.3
        # Fraction cationic increases only below pKa_acid (~2.9-4.2)
        num = 1.0 + 10.0 ** (pka1 - ph_lyso)
        den = 1.0 + 10.0 ** (pka1 - ph_cyto)
        return max(0.5, num / den)
    if imode == "acid":
        return (1.0 + 10.0 ** (ph_lyso - pka1)) / (1.0 + 10.0 ** (ph_cyto - pka1))
    if imode.startswith("polyacid_"):
        n_ac = int(imode.split("_")[1])
        p2 = pka2 if (pka2 is not None and not (isinstance(pka2, float) and math.isnan(pka2))) else 4.5
        r1 = (1.0 + 10.0 ** (ph_lyso - pka1)) / (1.0 + 10.0 ** (ph_cyto - pka1))
        r2 = (1.0 + 10.0 ** (ph_lyso - p2)) / (1.0 + 10.0 ** (ph_cyto - p2))
        return max(1e-6, r1 * (r2 ** (n_ac - 1)))
    return 1.0


def hh_charge(imode: str, pka1: float | None, pka2: float | None, ph: float) -> float:
    if imode == "neutral" or pka1 is None or (isinstance(pka1, float) and math.isnan(pka1)):
        return 0.0
    if imode == "base":
        return 1.0 / (1.0 + 10.0 ** (ph - pka1))
    if imode == "dibase":
        p2 = pka2 if (pka2 is not None and not (isinstance(pka2, float) and math.isnan(pka2))) else (pka1 - 1.5)
        return 1.0 / (1.0 + 10.0 ** (ph - pka1)) + 1.0 / (1.0 + 10.0 ** (ph - p2))
    if imode == "zwitterion":
        p_b = pka2 if (pka2 is not None and not (isinstance(pka2, float) and math.isnan(pka2))) else 8.3
        return 1.0 / (1.0 + 10.0 ** (ph - p_b)) - 1.0 / (1.0 + 10.0 ** (pka1 - ph))
    if imode == "acid":
        return -1.0 / (1.0 + 10.0 ** (pka1 - ph))
    if imode.startswith("polyacid_"):
        n_ac = int(imode.split("_")[1])
        p2 = pka2 if (pka2 is not None and not (isinstance(pka2, float) and math.isnan(pka2))) else 4.5
        return -(1.0 / (1.0 + 10.0 ** (pka1 - ph)) + (n_ac - 1) / (1.0 + 10.0 ** (p2 - ph)))
    return 0.0


def run_mtx_hcq_mirror_model(df_drugs: pd.DataFrame) -> pd.DataFrame:
    """Model 1: RA/Lupus Electrostatic Mirror (MTX-Glu1..5 / PMX-Glu1..5 vs HCQ/CQ & Redesigns)
    across Basal Synoviocyte, Inflamed RA Synovium (pH 6.4), Retinal RPE Lysosomal Overload
    (HCQ bull's-eye retinopathy), and CLK-Phosphorylated SRRM2 Nuclear Speckle."""
    dmap = df_drugs.set_index("Drug")
    panel = [
        ("Methotrexate",       "Antifolate_Glu1"),
        ("MTX_MOD1_MonoMe",    "Antifolate_Redesign"),
        ("MTX_Glu2",           "Antifolate_Glu2"),
        ("MTX_Glu3",           "Antifolate_Glu3_Dominant"),
        ("MTX_Glu5",           "Antifolate_Glu5_Depot"),
        ("Pemetrexed",         "Antifolate_PMX_Glu1"),
        ("PMX_Glu3",           "Antifolate_PMX_Glu3"),
        ("PMX_Glu5",           "Antifolate_PMX_Glu5"),
        ("Hydroxychloroquine", "Dication_DMARD_Parent"),
        ("Chloroquine",        "Dication_DMARD_Parent"),
        ("HCQ_M7_Morph",       "HCQ_Redesign_Morph"),
        ("HCQ_M5_CF3",         "HCQ_Redesign_CF3"),
        ("HCQ_M7_3F_Morph",    "HCQ_Redesign_Dual3FMorph"),
        ("HCQ_M5_3F_Quin",     "HCQ_Redesign_Dual3FCF3"),
        ("Tofacitinib",        "Neutral_JAKi_Control"),
        ("Sulfasalazine",      "Anionic_DMARD_Control"),
        ("Teriflunomide",      "Anionic_DMARD_Control"),
    ]
    regimes = [
        # (name, phi_lyso, ph_lyso, ph_cyto, phi_speckle, psi_srrm2_mV)
        ("Basal_Synoviocyte_pH74",         0.015, 4.8, 7.4, 0.010, +36.8),
        ("Inflamed_RA_Synovium_pH64",      0.030, 4.7, 6.4, 0.010, +37.3),
        ("CLK_Phospho_SRRM2_Speckle",      0.015, 4.8, 7.4, 0.010, +32.0),
        ("Retinal_RPE_Lysosomal_4x_Toxic", 0.060, 4.6, 7.4, 0.008, +36.8),
    ]
    k_mv = 61.50
    rows = []
    for reg, phi_l, ph_l, ph_c, phi_s, psi_s in regimes:
        for drug, grp in panel:
            r = dmap.loc[drug]
            imode = str(r["IonMode"])
            pka1 = None if pd.isna(r["pKa1"]) else float(r["pKa1"])
            pka2 = None if pd.isna(r["pKa2"]) else float(r["pKa2"])
            clogp, arom, tpsa = float(r["cLogP"]), int(r["AromRings"]), float(r["TPSA"])
            q_c = hh_charge(imode, pka1, pka2, ph_c)

            k_hh = hh_lyso_ratio_multisite(imode, pka1, pka2, ph_lyso=ph_l, ph_cyto=ph_c)
            eff_lp = max(-2.5, min(clogp, 6.5))
            k_mem = 10.0 ** max(-0.25, -0.25 + 0.16 * eff_lp + 0.14 * arom - 0.002 * max(0.0, tpsa - 50.0))
            kp_lyso = k_hh * k_mem

            # Nuclear SRRM2 speckle enrichment (screened 0.65 coupling for polyanions in +37 mV mesh)
            log_kp_srrm2 = -0.35 + 0.07 * eff_lp + 0.26 * arom - 0.0010 * max(0.0, tpsa - 80.0) - 0.65 * q_c * (psi_s / k_mv)
            kp_srrm2 = 10.0 ** min(6.0, log_kp_srrm2)

            phi_c = 1.0 - phi_l - phi_s
            denom = phi_c + phi_l * kp_lyso + phi_s * kp_srrm2
            frac_lyso = 100.0 * (phi_l * kp_lyso) / denom
            frac_speckle = 100.0 * (phi_s * kp_srrm2) / denom
            frac_cyto = 100.0 * phi_c / denom

            # Intracellular tissue-retention half-life (days): lysosomal depot for CADs, speckle depot for MTX-Glu5!
            lyso_depot_d = 0.45 * (1.0 + 0.018 * (phi_l * kp_lyso))
            speckle_depot_d = 0.50 * (1.0 + 0.065 * (phi_s * kp_srrm2))
            t50_days = round(min(120.0, max(lyso_depot_d, speckle_depot_d)), 2)

            # Nuclear/cytosolic target engagement vs retinal toxicity risk
            retinal_tox_log = round(math.log10(max(0.001, phi_l * kp_lyso)), 3)

            rows.append({
                "Regime": reg, "Drug": drug, "Group": grp,
                "Q_at_cyto_pH": round(q_c, 3),
                "K_lyso_HH": round(k_hh, 2),
                "Kp_Lyso_Total": round(kp_lyso, 1),
                "Kp_SRRM2_Speckle": round(kp_srrm2, 1),
                "Frac_Lyso_pct": round(frac_lyso, 2),
                "Frac_SRRM2_Speckle_pct": round(frac_speckle, 2),
                "Frac_Cyto_Free_pct": round(frac_cyto, 2),
                "Depot_Washout_t50_days": t50_days,
                "Retinal_Lyso_Burden_Log10": retinal_tox_log,
            })

    out = pd.DataFrame(rows)
    out.to_csv(RES_DIR / "mtx_polyglutamation_and_hcq_mirror_pkpd.csv", index=False)
    return out


def run_montelukast_and_cromolyn_model(df_drugs: pd.DataFrame) -> pd.DataFrame:
    """Model 2:
      Part A: Montelukast Albumin-Masked Lipophilic-Anion CNS Trap vs Polar Redesigns & ICS/PDE4i
              across Airway Steroid-Sensitive (NR3C1 WT) vs Steroid-Resistant (NR3C1 8pS / MAVS 8pS)
              vs CNS Synaptic (SYN1 +7.2 mV) Lipid/Condensate Off-Target Sink.
      Part B: Cromolyn 55-Year Mast-Cell Paradox (Passive Mucosal Permeation vs Intracellular
              Mast-Cell Granule / LAT-6pY Condensate Engagement) vs Cromolyn_MOD3_Mono, Ketotifen,
              Azelastine, Diphenhydramine, & Zwitterionic Cetirizine/Fexofenadine.
    """
    dmap = df_drugs.set_index("Drug")
    k_mv = 61.50
    rows = []

    # Part A: Airway LTRA / PDE4i / ICS vs CNS Off-Target Trap
    airway_drugs = [
        ("Montelukast",                "LTRA_Parent",   0.002),  # 99.8% albumin-bound -> masks systemic Vd!
        ("Montelukast_MOD1_Dechlor",   "LTRA_Redesign", 0.005),
        ("Montelukast_M5_PolarPy",     "LTRA_Redesign", 0.025),
        ("Montelukast_M6_AirwayPolar", "LTRA_Lead",     0.150),  # Low cLogP 3.85 + TPSA 137 -> BBB excluded!
        ("Zafirlukast",                "LTRA_Comp",     0.005),
        ("Pranlukast",                 "LTRA_Comp",     0.005),
        ("Zileuton",                   "5LO_Control",   0.070),
        ("Roflumilast",                "PDE4i_Parent",  0.011),
        ("Roflumilast_MOD5_PyrCH2",    "PDE4i_cMod",    0.045),
        ("Budesonide",                 "ICS_Control",   0.120),
        ("Fluticasone_propionate",     "ICS_Control",   0.090),
        ("Dexamethasone",              "Steroid_Ctrl",  0.230),
    ]
    for drug, grp, fu_plasma in airway_drugs:
        r = dmap.loc[drug]
        imode = str(r["IonMode"])
        pka1 = None if pd.isna(r["pKa1"]) else float(r["pKa1"])
        pka2 = None if pd.isna(r["pKa2"]) else float(r["pKa2"])
        clogp, arom, tpsa = float(r["cLogP"]), int(r["AromRings"]), float(r["TPSA"])
        q74 = hh_charge(imode, pka1, pka2, 7.4)

        # BBB passive penetration probability (MPO-informed sigmoid: TPSA < 90 & cLogP > 1.5; strongly penalized if TPSA > 115)
        bbb_pen = 1.0 / (1.0 + math.exp((tpsa - 95.0) / 10.0)) * (1.0 / (1.0 + math.exp(-(clogp - 1.0) / 1.2)))
        # CNS SYN1 (+7.2 mV) + myelin lipid condensate trapping once across BBB (free unbound Kp_uu amplified by intracellular trap)
        kp_cns_intracell = 10.0 ** (-0.50 + 0.22 * clogp + 0.16 * arom - 0.0045 * tpsa - q74 * (+7.2 / k_mv))
        cns_trap_index = round(bbb_pen * kp_cns_intracell, 2)

        # Airway local epithelial/NR3C1-MAVS engagement index (unaffected by BBB!)
        kp_airway = 10.0 ** (-0.30 + 0.09 * min(clogp, 6.0) + 0.24 * arom - 0.0012 * max(0.0, tpsa - 60.0) - q74 * (-4.6 / k_mv))
        # Apparent plasma-referenced systemic Vd,ss proxy = 0.07 (albumin Vp) + 0.60 * fu_plasma * Kp_tissue
        vdss_app = round(0.08 + 0.55 * fu_plasma * (10.0 ** (0.35 * min(clogp, 6.5) + 0.35 * q74)), 2)
        airway_to_cns_si = round(kp_airway / max(0.01, cns_trap_index), 2)

        rows.append({
            "Model": "Montelukast_Airway_vs_CNS_Trap",
            "Drug": drug, "Group": grp, "Q_pH74": round(q74, 2),
            "cLogP": clogp, "TPSA": tpsa, "fu_plasma": fu_plasma,
            "BBB_Permeation_Score": round(bbb_pen, 3),
            "Kp_Intracell_CNS_SYN1": round(kp_cns_intracell, 2),
            "Effective_CNS_Trap_Index": cns_trap_index,
            "Kp_Airway_Condensate": round(kp_airway, 2),
            "Airway_to_CNS_Safety_Index": airway_to_cns_si,
            "Apparent_Systemic_Vdss_Proxy": vdss_app,
            "Local_Mucosal_Bioavail_Score": round(1.0 / (1.0 + math.exp((tpsa - 140.0) / 15.0)), 3),
        })

    # Part B: Cromolyn 55-Year Mast-Cell Paradox & H1 Antihistamine Charge Audit
    mast_drugs = [
        ("Cromolyn",             "MastCell_Diacid_Parent"),
        ("Cromolyn_MOD3_Mono",   "MastCell_Paper2_MonoAcid"),
        ("Cromolyn_MOD4_MonoEt", "MastCell_Prodrug_MonoEt"),
        ("Nedocromil",           "MastCell_Diacid_Comp"),
        ("Ketotifen",            "MastCell_Cationic_H1"),
        ("Azelastine",           "MastCell_Cationic_NasalH1"),
        ("Diphenhydramine",      "H1_1stGen_Cation"),
        ("Cetirizine",           "H1_2ndGen_Zwitterion"),
        ("Fexofenadine",         "H1_2ndGen_Zwitterion"),
    ]
    for drug, grp in mast_drugs:
        r = dmap.loc[drug]
        imode = str(r["IonMode"])
        pka1 = None if pd.isna(r["pKa1"]) else float(r["pKa1"])
        pka2 = None if pd.isna(r["pKa2"]) else float(r["pKa2"])
        clogp, arom, tpsa = float(r["cLogP"]), int(r["AromRings"]), float(r["TPSA"])
        q74 = hh_charge(imode, pka1, pka2, 7.4)

        # Oral/mucosal passive permeation (Veber TPSA <= 140 & charge penalty for dianions Q=-2!)
        perm = 1.0 / (1.0 + math.exp((tpsa - 130.0) / 12.0 + 1.8 * max(0.0, abs(q74) - 1.0)))
        # Mast-cell cationic histamine/tryptase/chymase granule hub (+18 mV) vs anionic activated LAT-6pY (-17 mV)
        kp_granule = 10.0 ** (-0.30 + 0.08 * min(clogp, 6.0) + 0.25 * arom - 0.0011 * max(0.0, tpsa - 60.0) - q74 * (+18.0 / k_mv))
        kp_lat6py = 10.0 ** (-0.32 + 0.08 * min(clogp, 6.0) + 0.25 * arom - 0.0012 * max(0.0, tpsa - 60.0) - q74 * (-17.0 / k_mv))
        k_lyso_hh = hh_lyso_ratio_multisite(imode, pka1, pka2, ph_lyso=4.8, ph_cyto=7.4)
        # Oral effective mast-cell granule delivery = passive permeation * local granule affinity
        oral_delivery_idx = round(perm * kp_granule, 2)

        rows.append({
            "Model": "Cromolyn_MastCell_Paradox",
            "Drug": drug, "Group": grp, "Q_pH74": round(q74, 2),
            "cLogP": clogp, "TPSA": tpsa, "fu_plasma": np.nan,
            "BBB_Permeation_Score": round(1.0 / (1.0 + math.exp((tpsa - 90.0) / 10.0 + 2.0 * abs(q74) * (1 if q74 < 0 else 0))), 3),
            "Kp_Intracell_CNS_SYN1": round(k_lyso_hh, 2),          # stores K_lyso_HH for mast/H1 drugs
            "Effective_CNS_Trap_Index": round(kp_lat6py, 2),       # stores Kp_LAT_6pY
            "Kp_Airway_Condensate": round(kp_granule, 2),          # stores Kp_Mast_Granule
            "Airway_to_CNS_Safety_Index": oral_delivery_idx,       # stores Oral_Mast_Delivery = Perm * Kp_Granule
            "Apparent_Systemic_Vdss_Proxy": np.nan,
            "Local_Mucosal_Bioavail_Score": round(perm, 4),
        })

    out = pd.DataFrame(rows)
    out.to_csv(RES_DIR / "montelukast_cns_and_cromolyn_mastcell_pkpd.csv", index=False)
    return out


def main() -> None:
    df_drugs = pd.read_csv(RES_DIR / "airway_autoimmune_drug_partitioning_and_redesigns.csv")
    df_m1 = run_mtx_hcq_mirror_model(df_drugs)
    df_m2 = run_montelukast_and_cromolyn_model(df_drugs)

    print("=== MODULE 6C COMPLETE ===")
    print(f"MTX/HCQ mirror rows: {len(df_m1)} | Montelukast/Cromolyn rows: {len(df_m2)}")

    print("\n--- MODEL 1: RETINAL RPE 4x LYSO REGIME (HCQ LADDER vs MTX-Glu1..5 SPECKLE MIRROR!) ---")
    rpe = df_m1[df_m1["Regime"] == "Retinal_RPE_Lysosomal_4x_Toxic"][
        ["Drug","Q_at_cyto_pH","K_lyso_HH","Kp_Lyso_Total","Kp_SRRM2_Speckle","Frac_Lyso_pct","Frac_SRRM2_Speckle_pct","Depot_Washout_t50_days"]
    ]
    print(rpe.to_string(index=False))

    print("\n--- MODEL 2A: MONTELUKAST ALBUMIN-MASKED CNS TRAP vs AIRWAY POLAR LEAD ---")
    m2a = df_m2[df_m2["Model"] == "Montelukast_Airway_vs_CNS_Trap"][
        ["Drug","Q_pH74","cLogP","TPSA","BBB_Permeation_Score","Kp_Intracell_CNS_SYN1","Effective_CNS_Trap_Index","Airway_to_CNS_Safety_Index"]
    ]
    print(m2a.to_string(index=False))

    print("\n--- MODEL 2B: CROMOLYN 55-YEAR MAST-CELL PARADOX & H1 CHARGE AUDIT ---")
    m2b = df_m2[df_m2["Model"] == "Cromolyn_MastCell_Paradox"][
        ["Drug","Q_pH74","TPSA","Local_Mucosal_Bioavail_Score","Kp_Airway_Condensate","Airway_to_CNS_Safety_Index","Kp_Intracell_CNS_SYN1","Effective_CNS_Trap_Index"]
    ].rename(columns={
        "Local_Mucosal_Bioavail_Score": "Passive_Perm",
        "Kp_Airway_Condensate": "Kp_MastGran",
        "Airway_to_CNS_Safety_Index": "Oral_Mast_Deliv",
        "Kp_Intracell_CNS_SYN1": "K_lyso_HH",
        "Effective_CNS_Trap_Index": "Kp_LAT_6pY",
    })
    print(m2b.to_string(index=False))


if __name__ == "__main__":
    main()
