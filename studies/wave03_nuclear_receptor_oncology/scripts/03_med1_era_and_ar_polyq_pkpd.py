#!/usr/bin/env python3
"""Wave 3 / Module 3C: Mechanistic Multi-Compartment Nuclear Receptor Oncology
PK/PD Resistance Models.

1. ER+ Breast Cancer (`MED1-ERa` & CDK4/6i):
   Mass-conservation multi-compartment model (Nucleoplasm + MED1 Super-Enhancer
   Condensates + Acidic Lysosomal/RNA Sponge) simulating:
     - Klein et al. Science 2020 `MED1` chr17q12 amplification (`3x-6x` phi_MED1
       volume dilution with 100% WT ERa LBD!)
     - Dual MED1 amplification + Tumor Lysosomal Expansion (`Abemaciclib` Q=+2
       vacuolization trap vs. `Palbociclib` vs. `Abemaciclib_M7_Morph` Q=0)
     - Warburg Tumor Acidosis (`pH 6.4`, +4.6e MED1 His protonation)
     - Ancestry-stratified `MED1 p.S1167F` (ASJ) aromatic gain

2. Prostate Cancer (`AR-NTD` PolyQ, `p.G216R`, CRPC `Ack1 +6pY`, `AR-V7` & Mouse):
   Evaluates how PolyQ tract length (19Q AFR vs 23Q Ref vs 24Q EAS vs 46Q SBMA),
   CRPC Ack1/Src 6pY hyperphosphorylation, and LBD-deleted `AR-V7` (+4e CE3 tail)
   reshape local `AR-NTD` & `AR+MED1` drug partitioning and transcriptional
   suppression across Enzalutamide, Apalutamide, Darolutamide, M4_cMod anionic
   redesigns, and direct TAU5 binders (`EPI-001`, `EPI-7386 Masofaniten`).
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path("/home/yorekms/.gemini/antigravity/scratch/llps-pragmatic-simulations/wave03_nuclear_receptor_oncology")
RES_DIR = ROOT / "results"


def main() -> None:
    df_drugs = pd.read_csv(RES_DIR / "nr_drug_partitioning_and_redesigns.csv").set_index("Drug")
    k_mv = 61.50  # 2.303 RT / F at 310 K

    # =========================================================================
    # MODEL 1: ER+ Breast Cancer MED1-ERa Dilution & CDK4/6i Lysosomal Sponge
    # =========================================================================
    er_regimes = [
        # (name, phi_med1, phi_lyso, dpsi_med1_mV, dpsi_lyso_mV, arom_boost_log10)
        ("Basal_ER_WT",                 0.010, 0.020,  0.0,  0.0, 0.00),
        ("MED1_Amp_3x_chr17q12",        0.030, 0.020,  0.0,  0.0, 0.00),
        ("MED1_Amp_6x_Klein2020",       0.060, 0.020,  0.0,  0.0, 0.00),
        ("MED1_Amp_Plus_Lyso_Exp",      0.050, 0.060,  0.0, -4.0, 0.00),
        ("Warburg_Tumor_Acidosis_pH64", 0.025, 0.050, +4.0, -6.0, 0.00),
        ("MED1_p.S1167F_ASJ_Sticker",   0.035, 0.020,  0.0,  0.0, 0.12),
    ]

    er_drugs = [
        ("Tamoxifen", 1.0),
        ("Tamoxifen_M5_CF3", 1.0),
        ("4OH_Tamoxifen", 0.4),
        ("4OH_Tamoxifen_M5_CF3", 0.4),
        ("Raloxifene", 0.6),
        ("Raloxifene_33diF_Pip", 0.6),
        ("Elacestrant", 0.5),
        ("Elacestrant_M5_CF3", 0.5),
        ("Fulvestrant", 0.4),
        ("Abemaciclib", 0.5),
        ("Abemaciclib_M7_Morph", 0.5),
        ("Palbociclib", 0.6),
        ("Palbociclib_M5_CF3", 0.6),
        ("Ribociclib", 0.7),
    ]

    # Fixed total intracellular drug load C_tot = 1.0 uM (fixed clinical plasma exposure)
    # Conservation: C_tot = (1 - phi_med1 - phi_lyso)*C_free + phi_med1*Kp_med1*C_free + phi_lyso*Kp_lyso*C_free
    er_rows = []
    for rname, phi_m, phi_l, dpsi_m, dpsi_l, arom_b in er_regimes:
        phi_bulk = max(0.05, 1.0 - phi_m - phi_l)
        for dname, ic50_uM in er_drugs:
            row = df_drugs.loc[dname]
            q = float(row["Q_pH74"])
            arom = int(row["AromRings"])
            kp_m = float(row["Kp_MED1_Hub"]) * (10.0 ** (-q * dpsi_m / k_mv + arom_b * (arom / 3.0)))
            kp_l = float(row["Kp_Acid_Lyso"]) * (10.0 ** (-q * dpsi_l / k_mv))

            denom = phi_bulk + phi_m * kp_m + phi_l * kp_l
            c_free = 1.0 / denom
            c_med1 = kp_m * c_free
            c_lyso = kp_l * c_free
            frac_lyso_trapped = (phi_l * c_lyso) / 1.0
            frac_med1_loaded = (phi_m * c_med1) / 1.0

            # Effective target engagement inside MED1 super-enhancer (ERa) or free+MED1 nuclear pool (CDK4/6)
            if row["Class"] == "ER_SERM_SERD":
                c_eff = c_med1
            else:
                # Folded CDK4/6 sits in nucleoplasm + MED1/CCND1 transcription zones, depleted by lysosomal sink
                c_eff = 0.6 * c_free + 0.4 * c_med1
            target_occ_pct = 100.0 * c_eff / (c_eff + ic50_uM)

            er_rows.append({
                "Regime": rname,
                "Drug": dname,
                "Class": row["Class"],
                "Q_pH74": q,
                "phi_MED1": phi_m,
                "phi_Lyso": phi_l,
                "Kp_MED1_eff": round(kp_m, 2),
                "Kp_Lyso_eff": round(kp_l, 2),
                "C_free_uM": round(c_free, 4),
                "C_MED1_uM": round(c_med1, 3),
                "Frac_Lyso_Trapped_pct": round(100.0 * frac_lyso_trapped, 1),
                "Frac_MED1_Loaded_pct": round(100.0 * frac_med1_loaded, 1),
                "Target_Engagement_pct": round(target_occ_pct, 1),
            })

    df_er = pd.DataFrame(er_rows)
    # Compute dilution retention ratio relative to Basal_ER_WT
    basal_map = df_er[df_er["Regime"] == "Basal_ER_WT"].set_index("Drug")["C_MED1_uM"].to_dict()
    df_er["MED1_Retention_vs_Basal_pct"] = df_er.apply(
        lambda r: round(100.0 * r["C_MED1_uM"] / basal_map[r["Drug"]], 1), axis=1
    )
    df_er.to_csv(RES_DIR / "med1_era_tamoxifen_dilution_pkpd.csv", index=False)

    # =========================================================================
    # MODEL 2: Prostate Cancer AR-NTD PolyQ, p.G216R, CRPC 6pY, AR-V7 & Mouse
    # =========================================================================
    ar_regimes = [
        # (name, lbd_intact, ar_activity_gain, phi_ar, dpsi_arntd_mV, dpsi_med1_mV, notes)
        ("Human_AR_23Q_WT_HSPC",      1.0, 1.00, 0.015,  0.0,  0.0, "Canonical 23Q hormone-sensitive PCa"),
        ("Human_AR_19Q_AFR_Aggr",     1.0, 1.35, 0.020, -0.5, +1.0, "Shorter 19Q AFR allele: +35% transactivation gain & higher PCa risk"),
        ("Human_AR_24Q_EAS_Modal",    1.0, 0.92, 0.014,  0.0,  0.0, "Longer 24Q EAS modal allele: lower basal transactivation"),
        ("Human_AR_46Q_SBMA_ClinVar", 1.0, 0.55, 0.045, +1.0,  0.0, "Expanded 46Q SBMA: hyper-condensed / hardened toxic PolyQ inclusions"),
        ("Human_AR_G216R_SAS",        1.0, 1.15, 0.022, +1.5, +1.0, "1.25% SAS triple-Arg patch alters NTD electrostatics"),
        ("CRPC_AR_TAU5_Ack1_6pY",     0.8, 1.65, 0.035, -8.0,  0.0, "CRPC Ack1/Src +6pY makes AR-TAU5 hyper-anionic (-22.8e)"),
        ("CRPC_AR_V7_LBD_Deleted",    0.0, 1.90, 0.040, +6.0, +4.0, "LBD deleted (0% LBD pocket!) + +4e CE3 tail driving constitutive MED1 hub"),
        ("Mouse_Ar_Preclinical_WT",   1.0, 0.78, 0.010, +3.5, -1.0, "No pos-58 PolyQ + 36% less negative NTD charge vs Human"),
    ]

    # (drug, lbd_weight, ntd_tau5_weight, med1_cmod_weight, ic50_uM)
    ar_drugs = [
        ("Enzalutamide",         1.00, 0.05, 0.05, 1.2),
        ("Enzalutamide_M4_cMod", 0.85, 0.15, 0.75, 1.2),
        ("Apalutamide",          1.00, 0.05, 0.05, 1.3),
        ("Apalutamide_M4_cMod",  0.85, 0.15, 0.75, 1.3),
        ("Darolutamide",         1.00, 0.05, 0.05, 1.1),
        ("Bicalutamide",         0.85, 0.00, 0.00, 2.5),
        ("EPI_001_Ralaniten",    0.00, 1.00, 0.20, 2.0),
        ("EPI_7386_Masofaniten", 0.00, 1.00, 0.35, 0.8),
    ]

    ar_rows = []
    for rname, lbd_intact, act_gain, phi_ar, dpsi_ar, dpsi_m, note in ar_regimes:
        phi_l = 0.03
        phi_bulk = 1.0 - phi_ar - phi_l
        for dname, w_lbd, w_ntd, w_cmod, ic50 in ar_drugs:
            row = df_drugs.loc[dname]
            q = float(row["Q_pH74"])
            kp_ar = float(row["Kp_AR_NTD_TAU5"]) * (10.0 ** (-q * dpsi_ar / k_mv))
            kp_arv7_m = float(row["Kp_ARV7_MED1"]) * (10.0 ** (-q * dpsi_m / k_mv))
            kp_l = float(row["Kp_Acid_Lyso"])

            c_free = 1.0 / (phi_bulk + phi_ar * kp_arv7_m + phi_l * kp_l)
            c_ar = kp_ar * c_free
            c_hub = kp_arv7_m * c_free

            # Effective transcriptional inhibition signal combines LBD antagonism (requires intact LBD)
            # + direct TAU5 condensate dissolution + anionic c-Mod disruption of AR/MED1 hub
            eff_lbd = lbd_intact * w_lbd * c_ar
            eff_ntd = w_ntd * c_ar
            eff_cmod = w_cmod * c_hub
            c_eff_total = eff_lbd + eff_ntd + eff_cmod

            # Higher basal AR transactivation gain (19Q AFR, CRPC Ack1 6pY, AR-V7) raises effective IC50
            ic50_regime = ic50 * act_gain
            suppression_pct = 100.0 * c_eff_total / (c_eff_total + ic50_regime)

            ar_rows.append({
                "Regime": rname,
                "Drug": dname,
                "Q_pH74": q,
                "LBD_Intact": lbd_intact,
                "AR_Activity_Gain": act_gain,
                "Kp_AR_NTD_eff": round(kp_ar, 2),
                "Kp_ARV7_MED1_eff": round(kp_arv7_m, 2),
                "C_AR_Hub_uM": round(c_hub, 3),
                "Transcriptional_Suppression_pct": round(suppression_pct, 1),
                "Regime_Note": note,
            })

    df_ar = pd.DataFrame(ar_rows)
    df_ar.to_csv(RES_DIR / "ar_polyq_and_arv7_resistance_pkpd.csv", index=False)

    print("=== MODULE 3C COMPLETE ===")
    print("\n--- ER+ BREAST CANCER: Basal WT vs. MED1 Amp 6x vs. Dual MED1+Lyso Exp ---")
    piv_er = df_er.pivot(index="Drug", columns="Regime", values="Target_Engagement_pct")[
        ["Basal_ER_WT", "MED1_Amp_6x_Klein2020", "MED1_Amp_Plus_Lyso_Exp", "Warburg_Tumor_Acidosis_pH64"]
    ]
    piv_lyso = df_er[df_er["Regime"] == "MED1_Amp_Plus_Lyso_Exp"].set_index("Drug")["Frac_Lyso_Trapped_pct"]
    piv_er["Lyso_Trapped_pct(Dual)"] = piv_lyso
    print(piv_er.loc[[d for d, _ in er_drugs]].to_string())

    print("\n--- PROSTATE CANCER: HSPC 23Q vs. 19Q AFR vs. CRPC 6pY vs. AR-V7 vs. Mouse ---")
    piv_ar = df_ar.pivot(index="Drug", columns="Regime", values="Transcriptional_Suppression_pct")[
        ["Human_AR_23Q_WT_HSPC", "Human_AR_19Q_AFR_Aggr", "CRPC_AR_TAU5_Ack1_6pY", "CRPC_AR_V7_LBD_Deleted", "Mouse_Ar_Preclinical_WT"]
    ]
    print(piv_ar.loc[[d for d, *_ in ar_drugs]].to_string())


if __name__ == "__main__":
    main()
