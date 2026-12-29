#!/usr/bin/env python3
"""
Sim_P15 CPU-Only Master Summary Table Builder (Script 03):
Merges all 36 completed Sim_P15 jobs into unified publication tables and builds:
  - MASTER_SIM_P15_36JOBS_ALL_METRICS.csv
  - Table5_DualPole_cAMP_RIa_vs_PDE4D_Comparison.csv
  - Table5B_CrossAtlas_DrugCharge_Partitioning_P10_P12_P13_P14_P15.csv
  - TableS5_Clinical_Genetics_Tier1_Alignment.csv

STRICTLY 100% CPU-ONLY. Zero GPU usage.
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(r"Z:\Matt\Sim_P15_PRKAR1A_PKA_and_AR_PolyQ_Clinical_Atlas")
LIVE_CSV = ROOT / "LIVE_SIM_P15_PRKAR1A_AR_SUMMARY.csv"
OUT_TABLES = ROOT / "01_COMPLETE_ANALYSIS_AND_FIGURES" / "03_Master_Tables_and_Statistics"
P6B_CSV = Path(r"Z:\Matt\Sim_Audit_kdh_PDE_TRPM8_Closure\Table_P6Bv2_Exact_kdh_24Job_Summary.csv")
P6B_21_JSON = Path(r"Z:\Matt\Sim_Audit_kdh_PDE_TRPM8_Closure\results\P6Bv2_21_DrugSorting_Zatolmilast_Nerandomilast_in_PDE4D5_PSD95\result_summary.json")
P14_CROSS_CSV = Path(r"Z:\Matt\Sim_P14_NPM1c_AML_CBody_and_Oncology_DrugSponge\01_COMPLETE_ANALYSIS_AND_FIGURES\03_Master_Tables_and_Statistics\Table5_CrossAtlas_DrugCharge_Partitioning_P10_P12_P13_P14.csv")
CLINICAL_CSV = Path(r"C:\Users\patel\.gemini\antigravity\scratch\contact-site-idr-llps\results\clinical_condensate_genetics_tier1.csv")

RT_KCAL = 1.987204259e-3 * 310.15


def main() -> None:
    df_live = pd.read_csv(LIVE_CSV)
    df_cg = pd.read_csv(OUT_TABLES / "Table1_Master_CG_Condensate_and_DrugPart_Summary.csv")
    df_md = pd.read_csv(OUT_TABLES / "Table6_P15B_ExplicitWater_MD_AllReplicates.csv")
    df_p15c = pd.read_csv(OUT_TABLES / "Table4_P15C_Condensate_Pharmacology_Summary.csv")

    assert len(df_live) == 36, f"Expected 36 jobs, got {len(df_live)}"
    assert (df_live["status"] == "COMPLETED").all(), "Non-completed jobs detected!"

    # 1. Unified 36-job MASTER_SIM_P15_36JOBS_ALL_METRICS.csv
    cg_extra = df_cg[[
        "job_id", "particle_count", "scaffold_species", "partner_species",
        "dG_focal_kcal_mol", "dG_focal_SEM", "c_dense_focal_mg_mL",
        "Kp_focal_scaf", "Kp_focal_scaf_SEM", "dG_focal_scaf_kcal_mol",
        "Kp_scaffold", "c_dil_raw_scaffold_mg_mL", "f_core40_scaffold",
        "r_focal_scaffold", "r_focal_partner", "RimToCore_focal",
    ]]
    md_extra = df_md[[
        "job_id", "state", "pdb_file", "n_ca", "rg_eq_A",
        "rmsd_eq_SD_A", "latch1_SD_A", "latch2_SD_A",
    ]]
    df_master = df_live.merge(cg_extra, on="job_id", how="left").merge(md_extra, on="job_id", how="left")
    df_master.to_csv(OUT_TABLES / "MASTER_SIM_P15_36JOBS_ALL_METRICS.csv", index=False)

    # 2. Table 5: Dual-Pole cAMP Architecture (Sim_P15 PRKAR1A RIa Sink vs Sim_P6Bv2 PDE4D Sink — BOTH exact lambda_D = 0.7785 nm!)
    dual_rows = [
        # Pole 1: PKA RIa cAMP-Sequestration Sink (Sim_P15)
        {
            "cAMP_pole": "Pole 1: PKA RIa cAMP-Buffering Sink (Sim_P15)",
            "campaign": "Sim_P15",
            "state_label": "PRKAR1A RIa WT + PKA-Ca (Slab)",
            "species": "PRKAR1A_RIa",
            "debye_length_nm": 0.7785,
            "Kp_core": 3.109,
            "Kp_SEM": 0.857,
            "f_core40": 0.6186,
            "dG_kcal_mol": round(-RT_KCAL * math.log(3.109), 4),
            "clinical_mechanism": "Physiological RIa condensate buffers cAMP & spatially constrains PKA-Ca (Zhang Cell 2020)",
        },
        {
            "cAMP_pole": "Pole 1: PKA RIa cAMP-Buffering Sink (Sim_P15)",
            "campaign": "Sim_P15",
            "state_label": "PRKAR1A cAMP-Activated (Slab)",
            "species": "PRKAR1A_cAMP",
            "debye_length_nm": 0.7785,
            "Kp_core": 1.880,
            "Kp_SEM": 0.206,
            "f_core40": 0.4718,
            "dG_kcal_mol": round(-RT_KCAL * math.log(1.880), 4),
            "clinical_mechanism": "cAMP-driven conformational activation weakens slab partitioning (-40% Kp)",
        },
        {
            "cAMP_pole": "Pole 1: PKA RIa cAMP-Buffering Sink (Sim_P15)",
            "campaign": "Sim_P15",
            "state_label": "FLC DNAJB1-PRKACA Oncofusion (Slab / Disp)",
            "species": "DNAJB1_PRKACA",
            "debye_length_nm": 0.7785,
            "Kp_core": 1.658,
            "Kp_SEM": 0.227,
            "f_core40": 0.4599,
            "dG_kcal_mol": round(-RT_KCAL * math.log(1.658), 4),
            "clinical_mechanism": "FLC J-domain propeller (2.59x RMSF) dissolves RIa condensation (Kp 3.11->1.66 slab; 1.92->1.40 disp)",
        },
        {
            "cAMP_pole": "Pole 1: PKA RIa cAMP-Buffering Sink (Sim_P15)",
            "campaign": "Sim_P15",
            "state_label": "Carney Complex Monomer (Disp)",
            "species": "PRKAR1A_Carney",
            "debye_length_nm": 0.7785,
            "Kp_core": 1.414,
            "Kp_SEM": 0.067,
            "f_core40": 0.4762,
            "dG_kcal_mol": round(-RT_KCAL * math.log(1.414), 4),
            "clinical_mechanism": "Loss of D/D dimer valency + CNB-B R335C destabilization (+27.6% local RMSF, p=0.011)",
        },
        {
            "cAMP_pole": "Pole 1: PKA RIa Drug Partitioning (Sim_P15C)",
            "campaign": "Sim_P15C",
            "state_label": "Zatolmilast (-1) in PRKAR1A RIa",
            "species": "Zatolmilast_Anion",
            "debye_length_nm": 0.7785,
            "Kp_core": 1.070,
            "Kp_SEM": 0.113,
            "f_core40": 0.4095,
            "dG_kcal_mol": round(-RT_KCAL * math.log(1.070), 4),
            "clinical_mechanism": "Mild RIa enrichment (2.0x higher core Kp than in PDE4D5/PSD95; r_RIa_PKA=+0.694)",
        },
        {
            "cAMP_pole": "Pole 1: PKA RIa Drug Partitioning (Sim_P15C)",
            "campaign": "Sim_P15C",
            "state_label": "H-89 (+1) in PRKAR1A RIa",
            "species": "H89_Cat1",
            "debye_length_nm": 0.7785,
            "Kp_core": 1.188,
            "Kp_SEM": 0.122,
            "f_core40": 0.4267,
            "dG_kcal_mol": round(-RT_KCAL * math.log(1.188), 4),
            "clinical_mechanism": "Cationic PKA inhibitor enriched in net-negative (-14.8e/dimer) RIa condensates",
        },
    ]

    # Pull verified Pole 2 PDE4D rows directly from P6Bv2 CSV & JSON
    if P6B_CSV.is_file():
        df_p6 = pd.read_csv(P6B_CSV).set_index("job_id")
        p6_specs = [
            ("P6Bv2_19_Unified_Hell_CaV12_AKAP5_PSD95_PDE4D9_PDE4D5_Basal", "PDE4D5 Basal PSD95/AKAP5 Capture", "Basal nanodomain capture locks PDE4D5 inside AKAP5/PSD95 cAMP sink (Kp_reg=63.97)"),
            ("P6Bv2_20_Unified_Hell_CaV12_pS1928_PSD95_PDE4D9_PDE4D5_pS126_Burst", "PDE4D5 pS126 + CaV1.2 pS1928 PKA Burst", "PKA phosphorylation burst evicts PDE4D5 from PSD95 core (Kp 63.97->0.02; Rim/Core=27.6x)"),
            ("P6Bv2_17_PDE4D5_WT_3Way_RACK1_ARRB2_vs_PSD95_TugOfWar", "PDE4D5 WT (3-Way RACK1/ARRB2/PSD95)", "WT PDE4D5 partitions into PSD95 scaffold (Kp=1.68, f_core40=0.511)"),
            ("P6Bv2_18_PDE4D5_pS126_3Way_RACK1_ARRB2_vs_PSD95_TugOfWar", "PDE4D5 pS126 (3-Way Tug-of-War Eviction)", "PKA pS126 evicts PDE4D5 (Kp 1.68->0.56, ddG=+0.67 kcal/mol)"),
            ("P6Bv2_21_DrugSorting_Zatolmilast_Nerandomilast_in_PDE4D5_PSD95", "PDE4D5 in PSD95 + Zatolmilast", "PDE4D5 retained (Kp=1.69); rim-biased interface (RimToCore=1.77)"),
        ]
        for jid, lbl, mech in p6_specs:
            if jid in df_p6.index:
                r = df_p6.loc[jid]
                dual_rows.append({
                    "cAMP_pole": "Pole 2: PDE4D Hydrolytic Sink (Sim_P6Bv2)",
                    "campaign": "Sim_P6Bv2",
                    "state_label": lbl,
                    "species": str(r["focal_species"]),
                    "debye_length_nm": float(r["debye_length_nm"]),
                    "Kp_core": round(float(r["Kp_focal_core_reg"]), 3),
                    "Kp_SEM": np.nan,
                    "f_core40": round(float(r["f_core40"]), 4),
                    "dG_kcal_mol": round(float(r["dG_cond_kcal_mol"]), 4),
                    "clinical_mechanism": mech,
                })
    if P6B_21_JSON.is_file():
        d21 = json.loads(P6B_21_JSON.read_text(encoding="utf-8"))
        kp_z = float(d21["Kp_Zatolmilast_Anion"])
        dual_rows.append({
            "cAMP_pole": "Pole 2: PDE4D Drug Partitioning (Sim_P6Bv2)",
            "campaign": "Sim_P6Bv2",
            "state_label": "Zatolmilast (-1) in PDE4D5/PSD95",
            "species": "Zatolmilast_Anion",
            "debye_length_nm": float(d21["debye_length_nm"]),
            "Kp_core": round(kp_z, 3),
            "Kp_SEM": round(float(d21["Kp_Zatolmilast_Anion_SEM"]), 3),
            "f_core40": round(float(d21["f_core40_Zatolmilast_Anion"]), 4),
            "dG_kcal_mol": round(-RT_KCAL * math.log(kp_z), 4),
            "clinical_mechanism": "Anionic Zatolmilast excluded from PSD95 core (Kp=0.536) & concentrated at rim (Rim/Core=1.81)",
        })

    df_dual = pd.DataFrame(dual_rows)
    df_dual.to_csv(OUT_TABLES / "Table5_DualPole_cAMP_RIa_vs_PDE4D_Comparison.csv", index=False)

    # 3. Cross-Atlas Drug-Charge Table (P10_v2 + P12 + P13 + P14 + P15C = 30 drugs across 5 campaigns!)
    if P14_CROSS_CSV.is_file():
        df_cross = pd.read_csv(P14_CROSS_CSV)
        p15_rows = []
        for _, r in df_p15c.iterrows():
            is_ar = "AR_24Q" in str(r["condensate_host"])
            p15_rows.append({
                "atlas": "Sim_P15: AR 24Q + MED1_IDR" if is_ar else "Sim_P15: PRKAR1A RIa + PKA-Ca",
                "condensate_polarity": "PolyQ/Balanced (AR -9.5e + MED1 +20.8e)" if is_ar else "Acidic Dimer (-14.8e/RIa)",
                "ionic_M": float(r["ionic_M"]),
                "drug": str(r["focal_species"]),
                "drug_charge_Q": int(r["drug_charge_Q"]),
                "Kp": float(r["Kp_focal"]),
                "Kp_SEM": float(r["Kp_focal_SEM"]),
                "f_core40": float(r["f_core40_focal"]),
                "dG_kcal_mol": float(r["dG_focal_kcal_mol"]),
            })
        df_cross_all = pd.concat([df_cross, pd.DataFrame(p15_rows)], ignore_index=True)
        df_cross_all.to_csv(OUT_TABLES / "Table5B_CrossAtlas_DrugCharge_Partitioning_P10_to_P15.csv", index=False)

    # 4. Clinical Genetics Tier-1 Alignment Table
    if CLINICAL_CSV.is_file():
        df_clin = pd.read_csv(CLINICAL_CSV)
        sim_map = {
            "PRKAR1A / DNAJB1-PRKACA (PKA RIα)": "Sim_P15A/B/C: FLC Kp 3.11->1.66 (slab), 1.92->1.40 (disp); 4WB7 J-dom 2.59x RMSF (p=7.0e-5) with 0.44% core change (p=0.96); 4MX3 R335C CNB-B local RMSF +27.6% (p=0.011)",
            "AR NTD PolyQ (AFR 19Q vs EAS 24Q / 46Q)": "Sim_P15A/C: Monotonic c_sat drop 19Q (34.05) -> 24Q (31.40) -> 46Q (28.44 mg/mL; -0.186 mg/mL/Q, p=0.022); Aro2A kill-switch -> 36.16 mg/mL (p=0.0032); Enzalutamide Kp=0.88 vs EPI-001 Kp=1.00",
            "MED1 Expansion (ER+ Breast Cancer)": "Sim_P15A/C: AR_24Q+MED1 co-condensation r=+0.26/+0.37 (MED1 Kp=1.10/1.12); Tamoxifen (+1) Kp=1.01, r(AR,MED1)=+0.41 vs Enzalutamide Kp=0.88",
            "PDE4D (Acrodysostosis-2)": "Sim_P6Bv2 Dual-Pole Ref (lambda_D=0.7785 nm): Basal PDE4D5 Kp_reg=63.97 -> PKA pS126 burst 0.02; Zatolmilast Kp_core=0.536 (Rim/Core=1.81) vs 1.070 in PRKAR1A",
            "NPM1c+ (~30–35% Adult AML)": "Sim_P14 Ref (36/36 jobs): W288fs C-body ignition; Venetoclax (+1) Kp=1.42; Imatinib (+2) -> IMAT_MOD1 (0) sponge escape",
        }
        df_clin["Sim_Atlas_Verification"] = df_clin["Gene_Target"].map(lambda g: sim_map.get(g, "Cross-campaign Tier-1 reference"))
        df_clin.to_csv(OUT_TABLES / "TableS5_Clinical_Genetics_Tier1_Alignment.csv", index=False)

    print("Master tables successfully built!")
    print(f"  MASTER_SIM_P15_36JOBS_ALL_METRICS.csv: {len(df_master)} rows x {len(df_master.columns)} cols")
    print(f"  Table5_DualPole_cAMP_RIa_vs_PDE4D_Comparison.csv: {len(df_dual)} rows")
    if P14_CROSS_CSV.is_file():
        print(f"  Table5B_CrossAtlas_DrugCharge_Partitioning_P10_to_P15.csv: {len(df_cross_all)} rows")

    # Print full Table 7 and top 4WB7/4MX3 details for verification
    df_t7 = pd.read_csv(OUT_TABLES / "Table7_P15B_ExplicitWater_MD_Statistical_Summary.csv")
    print("\n--- COMPLETE TABLE 7 (ALL 32 MD TESTS) ---")
    print(df_t7[["system_comparison", "metric", "WT_mean", "Mut_mean", "pct_change", "p_rep_student", "p_rep_welch", "hedges_g_rep", "p_block_welch_n15"]].to_string(index=False))


if __name__ == "__main__":
    main()
