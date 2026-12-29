#!/usr/bin/env python3
"""Wave 4 / Module 4C: Multi-Compartment Tumor PK/PD Models for:
  1. Non-Mutational TKI Acidic-Lysosome Sponge Resistance (Gotink CCR 2011;
     Imatinib, Osimertinib, Gefitinib, Sunitinib, Crizotinib vs. M5/M7 &
     clinical neutral benchmarks Nilotinib, Erlotinib, Axitinib, Lorlatinib +
     Bafilomycin A1 lysosomal alkalinization rescue control).
  2. Warburg pH 7.4 -> 6.4 -> 6.0 His-Rich CMGC Splicing-Kinase Speckle
     Gating (DYRK1A 13-His + CLK1/4 vs. Cirtuvivint, Cirtuvivint_M7_Morph,
     Lorecivivint, Harmine, TG003, SRPIN340).
"""

from __future__ import annotations

from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path("/home/yorekms/.gemini/antigravity/scratch/llps-pragmatic-simulations/wave04_tki_sponge_cmgc_ph")
RES_DIR = ROOT / "results"


def main() -> None:
    df_d = pd.read_csv(RES_DIR / "tki_cmgc_drug_partitioning_and_redesigns.csv").set_index("Drug")
    k_mv = 61.50

    # =========================================================================
    # MODEL 1: TKI Non-Mutational Lysosomal-Sponge Resistance & BafA1 Rescue
    # =========================================================================
    # Ion-trapping factor scales with (pH_cyto - pH_lyso) for basic drugs +
    # Donnan/hydrophobic lysosomal partitioning Kp_Acid_Lyso.
    tki_regimes = [
        # (name, phi_lyso, ph_lyso, ph_cyto, phi_target_hub)
        ("Sensitive_Baseline_Tumor",     0.015, 5.2, 7.4, 0.015),
        ("Persister_3xLyso_pH49",        0.045, 4.9, 7.4, 0.015),
        ("Resistant_Gotink_6xLyso_pH46", 0.090, 4.6, 7.4, 0.015),
        ("Warburg_pH64_Plus_4xLyso",     0.060, 4.8, 6.4, 0.020),
        ("BafA1_Lyso_Alkalinized_pH68",  0.090, 6.8, 7.4, 0.015),
    ]

    tki_list = [
        ("Imatinib",             "ABL1_Cationic", 0.25),
        ("Imatinib_M7_Morph",    "ABL1_Cationic", 0.25),
        ("Nilotinib",            "ABL1_Cationic", 0.25),
        ("Dasatinib",            "ABL1_Cationic", 0.25),
        ("Gefitinib",            "EGFR_Anionic",  0.20),
        ("Erlotinib",            "EGFR_Anionic",  0.20),
        ("Osimertinib",          "EGFR_Anionic",  0.20),
        ("Osimertinib_M7_Morph", "EGFR_Anionic",  0.20),
        ("Osimertinib_M5_CF3",   "EGFR_Anionic",  0.20),
        ("Sunitinib",            "VEGFR2_Anionic", 0.25),
        ("Sunitinib_M7_Morph",   "VEGFR2_Anionic", 0.25),
        ("Axitinib",             "VEGFR2_Anionic", 0.25),
        ("Crizotinib",           "ALK_Neutral",   0.25),
        ("Crizotinib_M5_CF3",    "ALK_Neutral",   0.25),
        ("Lorlatinib",           "ALK_Neutral",   0.25),
    ]

    tki_rows = []
    for rname, phi_l, ph_l, ph_c, phi_t in tki_regimes:
        phi_bulk = 1.0 - phi_l - phi_t
        # Delta-pH relative to baseline pH_l=5.2 modulates lysosomal Donnan+protonation trap
        dph_trap = max(-1.6, 5.2 - ph_l)
        dpsi_acid_c = +4.0 if ph_c <= 6.5 else 0.0
        for dname, target_type, ic50_uM in tki_list:
            row = df_d.loc[dname]
            q74 = float(row["Q_pH74"])
            q_lyso = float(row["Q_Lyso_pH50"])

            # Lysosomal partitioning responds strongly to pH_lyso for Q_lyso > 0 (Henderson-Hasselbalch ion trapping)
            if q_lyso > 0:
                if ph_l >= 6.5:
                    # Bafilomycin A1 collapses acidic gradient!
                    kp_lyso_eff = float(row["Kp_Acid_Lyso"]) / (10.0 ** (0.65 * q_lyso))
                else:
                    kp_lyso_eff = float(row["Kp_Acid_Lyso"]) * (10.0 ** (0.45 * q_lyso * dph_trap))
            else:
                kp_lyso_eff = float(row["Kp_Acid_Lyso"])

            if target_type == "ABL1_Cationic":
                kp_tgt = float(row["Kp_ABL1_CLK_Hub"]) * (10.0 ** (-q74 * dpsi_acid_c / k_mv))
            elif target_type in ("EGFR_Anionic", "VEGFR2_Anionic"):
                kp_tgt = float(row["Kp_EGFR_SRPK_Hub"])
            else:
                kp_tgt = 0.5 * (float(row["Kp_ABL1_CLK_Hub"]) + float(row["Kp_EGFR_SRPK_Hub"]))

            # Conservation at C_tot = 1.0 uM
            c_free = 1.0 / (phi_bulk + phi_l * kp_lyso_eff + phi_t * kp_tgt)
            frac_lyso = 100.0 * (phi_l * kp_lyso_eff * c_free)
            c_target_eff = 0.5 * c_free + 0.5 * (kp_tgt * c_free) if target_type != "ABL1_Cationic" else 0.4 * c_free + 0.6 * (kp_tgt * c_free)
            occ_pct = 100.0 * c_target_eff / (c_target_eff + ic50_uM)

            tki_rows.append({
                "Regime": rname,
                "Drug": dname,
                "Target_Type": target_type,
                "Q_pH74": q74,
                "Q_Lyso_pH50": q_lyso,
                "phi_Lyso": phi_l,
                "pH_Lyso": ph_l,
                "Kp_Lyso_eff": round(kp_lyso_eff, 2),
                "Kp_Target_Hub": round(kp_tgt, 2),
                "C_free_uM": round(c_free, 4),
                "Frac_Lyso_Sequestered_pct": round(frac_lyso, 1),
                "Target_Engagement_pct": round(occ_pct, 1),
            })

    df_tki = pd.DataFrame(tki_rows)
    base_c = df_tki[df_tki["Regime"] == "Sensitive_Baseline_Tumor"].set_index("Drug")["C_free_uM"].to_dict()
    df_tki["Apparent_IC50_Shift_fold"] = df_tki.apply(
        lambda r: round(base_c[r["Drug"]] / max(1e-6, r["C_free_uM"]), 2), axis=1
    )
    df_tki.to_csv(RES_DIR / "tki_lysosomal_sponge_resistance_pkpd.csv", index=False)

    # =========================================================================
    # MODEL 2: Warburg pH 7.4 -> 6.4 -> 6.0 His-Rich CMGC Speckle Gating
    # =========================================================================
    cmgc_regimes = [
        # (name, pH, psi_dyrk1a_mV, psi_clk14_mV, phi_lyso)
        ("Physiological_pH74",    7.4,  -1.2, +17.8, 0.020),
        ("Mild_Acidosis_pH68",    6.8,  +2.0, +20.5, 0.035),
        ("Warburg_Tumor_pH64",    6.4,  +4.6, +22.8, 0.055),
        ("Deep_Ischemic_pH60",    6.0,  +7.2, +24.8, 0.070),
    ]
    cmgc_drugs = [
        ("Cirtuvivint_SM08502",  0.30),
        ("Cirtuvivint_M7_Morph", 0.30),
        ("Lorecivivint",         0.30),
        ("Harmine",              0.40),
        ("TG003",                0.40),
        ("SRPIN340",             0.40),
    ]

    cmgc_rows = []
    for rname, ph, psi_dyrk, psi_clk, phi_l in cmgc_regimes:
        phi_sp = 0.020
        phi_bulk = 1.0 - phi_l - phi_sp
        for dname, ic50 in cmgc_drugs:
            row = df_d.loc[dname]
            q74 = float(row["Q_pH74"])
            q_lyso = float(row["Q_Lyso_pH50"])
            clogp = float(row["cLogP"])
            arom = int(row["AromRings"])
            tpsa = float(row["TPSA"])
            # Protonate Harmine slightly more at pH 6.4/6.0 (pKa~7.6)
            q_ph = q74 if dname != "Harmine" else (1.0 / (1.0 + 10.0 ** (ph - 7.6)))

            kp_dyrk = 10.0 ** (-0.30 + 0.09 * clogp + 0.26 * arom - 0.0013 * max(0.0, tpsa - 60.0) - q_ph * (psi_dyrk / k_mv))
            kp_clk = 10.0 ** (-0.28 + 0.09 * clogp + 0.27 * arom - 0.0013 * max(0.0, tpsa - 60.0) - q_ph * (psi_clk / k_mv))
            kp_lyso = float(row["Kp_Acid_Lyso"]) * (10.0 ** (0.20 * q_lyso * (7.4 - ph)))

            c_free = 1.0 / (phi_bulk + phi_l * kp_lyso + phi_sp * kp_clk)
            c_dyrk = kp_dyrk * c_free
            c_clk = kp_clk * c_free
            occ_dyrk = 100.0 * c_dyrk / (c_dyrk + ic50)
            occ_clk = 100.0 * c_clk / (c_clk + ic50)

            cmgc_rows.append({
                "Regime": rname,
                "pH": ph,
                "Drug": dname,
                "Q_at_pH": round(q_ph, 2),
                "Kp_DYRK1A_Speckle": round(kp_dyrk, 2),
                "Kp_CLK14_Speckle": round(kp_clk, 2),
                "Frac_Lyso_pct": round(100.0 * phi_l * kp_lyso * c_free, 1),
                "DYRK1A_Engagement_pct": round(occ_dyrk, 1),
                "CLK14_Engagement_pct": round(occ_clk, 1),
            })

    df_cmgc = pd.DataFrame(cmgc_rows)
    df_cmgc.to_csv(RES_DIR / "cmgc_ph_switch_speckle_pkpd.csv", index=False)

    print("=== MODULE 4C COMPLETE ===")
    print("\n--- TKI LYSOSOMAL SPONGE RESISTANCE & BAFILOMYCIN A1 RESCUE (Target Engagement %) ---")
    piv = df_tki.pivot(index="Drug", columns="Regime", values="Target_Engagement_pct")[
        ["Sensitive_Baseline_Tumor", "Resistant_Gotink_6xLyso_pH46", "Warburg_pH64_Plus_4xLyso", "BafA1_Lyso_Alkalinized_pH68"]
    ]
    piv["Lyso_Trap_pct(6x)"] = df_tki[df_tki["Regime"] == "Resistant_Gotink_6xLyso_pH46"].set_index("Drug")["Frac_Lyso_Sequestered_pct"]
    piv["IC50_Shift(6x)"] = df_tki[df_tki["Regime"] == "Resistant_Gotink_6xLyso_pH46"].set_index("Drug")["Apparent_IC50_Shift_fold"]
    print(piv.loc[[d for d, *_ in tki_list]].to_string())

    print("\n--- CMGC WARBURG pH 7.4 -> 6.4 -> 6.0 SPECKLE ENGAGEMENT ---")
    piv_c = df_cmgc.pivot(index="Drug", columns="Regime", values="CLK14_Engagement_pct")[
        ["Physiological_pH74", "Warburg_Tumor_pH64", "Deep_Ischemic_pH60"]
    ]
    piv_d = df_cmgc.pivot(index="Drug", columns="Regime", values="DYRK1A_Engagement_pct")[
        ["Physiological_pH74", "Warburg_Tumor_pH64"]
    ]
    piv_c["DYRK1A_pH74"] = piv_d["Physiological_pH74"]
    piv_c["DYRK1A_pH64"] = piv_d["Warburg_Tumor_pH64"]
    print(piv_c.loc[[d for d, _ in cmgc_drugs]].to_string())


if __name__ == "__main__":
    main()
