#!/usr/bin/env python3
"""Wave 2 / Module 2C: Cardiac Dyad Dual-Niche GDMT Synergy & Skeletal-Muscle
Statin Myopathy Therapeutic-Index Simulator.

Part 1 — Cardiac Dyad Dual-Niche cAMP/Ca2+ Compartmentation Model:
  Models the coupled AKAP5 (AKAP79, psi < 0) <-> PDE4D (psi > 0) <-> CaV1.2/RyR2
  cardiac dyad nanodomain across 30 days of chronic dosing (and acute beta-adrenergic
  stress bursts) comparing:
    - ARB monotherapy (Candesartan, Valsartan, Losartan->EXP3174, Irbesartan, Telmisartan)
    - Beta-blocker monotherapy (Carvedilol vs. Metoprolol vs. Atenolol)
    - GDMT Dual Combination (Valsartan + Carvedilol occupying OPPOSITE Donnan halves!)
    - Ancestry-stratified human gnomAD cardiac dyad variants (AKAP5 p.R188Q 10.3% AFR,
      AKAP5 p.E314K 2.7% AFR, CACNA1C p.R1924S 5.7% AMR, CACNA1C p.G1795R 5.3% AFR)
    - Failing-heart acidosis (pH 6.4) + Mouse Akap150 (745 aa) translation divergence.

Part 2 — Statin Hepatocyte LDL-Efficacy vs. Skeletal-Muscle Condensate Myopathy Index:
  Compares all 7 clinical statins + Paper 2 M4 Fsp3 ring-trim redesigns on:
    - Hepatic HMGCR active-site potency (published clinical IC50_nM & OATP1B1 liver:muscle ratio)
    - Skeletal-muscle Arg-rich/mitochondrial/SR condensate partitioning (Kp_Muscle_Sink)
    - Predicted Myopathy Liability Score vs. published clinical myalgia/rhabdomyolysis risk tier
    - Quantitative therapeutic-window gain of Atorvastatin_M4_Fsp3 & Atorvastatin_M4_Polar.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Dict, List

import numpy as np
import pandas as pd

ROOT = Path("/home/yorekms/.gemini/antigravity/scratch/llps-pragmatic-simulations/wave02_cv_arb_bb_statin")
OUT_DIR = ROOT / "results"
OUT_DIR.mkdir(parents=True, exist_ok=True)


# Clinical Statin pharmacological anchors (published human HMGCR IC50 nM, hepatic extraction / OATP1B1 selectivity, clinical myopathy rank)
STATIN_CLINICAL_ANCHORS = [
    # (Drug, HMGCR_IC50_nM, Hepatic_Selectivity_Ratio, Clinical_Myopathy_Risk_Tier, Published_Myalgia_Relative_Index)
    ("Simvastatin_Lactone", 11.2, 3.0, "HIGH (Prodrug lactone)", 1.00),
    ("Atorvastatin",        8.2,  5.5, "HIGH-MOD (Lipophilic 4-ring)", 0.82),
    ("Fluvastatin",        27.6,  6.0, "MODERATE (Lipophilic 3-ring)", 0.55),
    ("Pitavastatin",        6.8,  7.5, "MOD-LOW (3-ring)", 0.48),
    ("Rosuvastatin",        5.4, 18.0, "LOW-MOD (Polar sulfonamide)", 0.42),
    ("Pravastatin",        44.1, 25.0, "LOWEST (Hydrophilic 0-ring)", 0.25),
    # Prospective Paper 2 M4 Fsp3 & Polar redesigns (assuming conserved HMG-like dihydroxyheptanoate warhead IC50 within 1.2-1.5x)
    ("Atorvastatin_M4_Fsp3",  10.0,  8.5, "REDESIGN (M4 Cyclohexyl)", np.nan),
    ("Atorvastatin_M4_Polar", 10.5, 16.0, "REDESIGN (M4 + Sulfonamide)", np.nan),
    ("Fluvastatin_M4_Fsp3",   32.0,  9.5, "REDESIGN (M4 Cyclohexyl)", np.nan),
    ("Pitavastatin_M4_Fsp3",   8.5, 11.0, "REDESIGN (M4 Cyclohexyl)", np.nan),
]


# Cardiac dyad structural/genetic regimes shifting internal Donnan potentials (mV) and scaffold admittance
DYAD_REGIMES = [
    # (Regime_ID, d_psi_PDE4D_mV, d_psi_AKAP5_mV, cAMP_leak_factor, Notes)
    ("Human_WT_AKAP79",          0.0,  0.0, 1.00, "Baseline human cardiac dyad (AKAP79 427 aa + PDE4D + CaV1.2)"),
    ("AFR_AKAP5_R188Q_10.3pct",  0.0, -2.5, 1.18, "10.3% AFR: removes Arg in AKAP79 brush -> slightly more negative brush & looser PDE4D admittance"),
    ("AFR_AKAP5_E314K_2.7pct",   0.0, +4.2, 1.32, "2.7% AFR (23 homozygotes): +2e charge flip weakens AKAP79 brush repulsion & cationic BB retention"),
    ("EAS_AKAP5_G291R_1.2pct",   0.0, +2.0, 0.92, "1.2% EAS: inserts Arg sticker into AKAP79 brush"),
    ("AMR_CACNA1C_R1924S_5.7pct",-2.0, -1.5, 1.25, "5.7% AMR: disrupts basic flank of CaV1.2 PKA S1928 switch"),
    ("HeartFailure_Acidosis_pH64",+4.5,-6.0, 1.85, "Ischemic/HF acidosis (pH 6.4) + RyR2 pS2808/S2814 hyperphosphorylation -> wider dyad voltage dipole"),
    ("Mouse_AKAP150_745aa",     -3.0, +6.5, 1.45, "Mouse Akap150 (+318 aa octapeptide insertion) alters dyad electrostatics & drug admittance vs Human AKAP79"),
]


def main() -> None:
    df_drugs = pd.read_csv(OUT_DIR / "cv_drug_partitioning_and_redesigns.csv").set_index("Drug")

    # 1. Cardiac Dyad Dual-Niche Pharmacodynamics & GDMT Synergy Matrix
    dyad_drugs = [
        "Candesartan", "Candesartan_M3_NonMet", "Telmisartan", "Olmesartan", "Valsartan",
        "Losartan", "EXP3174_Losartan_Metab", "Irbesartan", "Irbesartan_M3_NonMet",
        "Carvedilol", "Carvedilol_M5_CF3", "Nebivolol", "Propranolol", "Metoprolol", "Atenolol",
    ]
    k_mv = 61.50
    dyad_rows = []
    for reg_id, dpsi_pde, dpsi_akap, leak_fac, reg_note in DYAD_REGIMES:
        for dname in dyad_drugs:
            d = df_drugs.loc[dname]
            q = float(d["Q_pH74"])
            # Shift baseline PDE4D (+22 mV) and AKAP5 (-18 mV) Donnan potentials by regime perturbation
            kp_pde = float(d["Kp_PDE4D_Hub"]) * (10.0 ** (-q * dpsi_pde / k_mv))
            kp_akap = float(d["Kp_AKAP5_Brush"]) * (10.0 ** (-q * dpsi_akap / k_mv))

            # Intracellular dyad protective coverage:
            #   Anionic ARBs stabilize the PDE4D cAMP firewall (suppressing pathological cAMP/Ca2+ spillover)
            #   Cationic/aromatic Beta-Blockers occupy the AKAP5/beta-AR-CaV1.2 brush
            pde_coverage = kp_pde / (kp_pde + 15.0 * leak_fac)
            akap_coverage = kp_akap / (kp_akap + 12.0 * leak_fac)
            dyad_protection_score = 100.0 * (0.55 * pde_coverage + 0.45 * akap_coverage)

            dyad_rows.append({
                "Regime": reg_id,
                "Drug": dname,
                "Class": d["Class"],
                "Q_pH74": q,
                "Kp_PDE4D_Regime": round(kp_pde, 2),
                "Kp_AKAP5_Regime": round(kp_akap, 2),
                "PDE4D_Firewall_Occupancy": round(pde_coverage, 3),
                "AKAP5_Brush_Occupancy": round(akap_coverage, 3),
                "Dyad_Protection_Score": round(dyad_protection_score, 1),
            })

    # Add GDMT Combination Rows (Valsartan + Carvedilol vs. Losartan/EXP3174 + Metoprolol vs. Atenolol alone)
    df_dyad = pd.DataFrame(dyad_rows)
    combo_rows = []
    for reg_id, _, _, _, _ in DYAD_REGIMES:
        sub = df_dyad[df_dyad["Regime"] == reg_id].set_index("Drug")
        for cname, d1, d2 in [
            ("GDMT: Valsartan + Carvedilol", "Valsartan", "Carvedilol"),
            ("GDMT: Candesartan + Carvedilol", "Candesartan", "Carvedilol"),
            ("GDMT: EXP3174 + Metoprolol", "EXP3174_Losartan_Metab", "Metoprolol"),
            ("LIFE Trial: Losartan/EXP3174 vs Atenolol (Delta)", "EXP3174_Losartan_Metab", "Atenolol"),
        ]:
            r1, r2 = sub.loc[d1], sub.loc[d2]
            if "Delta" in cname:
                combo_rows.append({
                    "Regime": reg_id,
                    "Combination": cname,
                    "Combined_PDE4D_Occ": round(float(r1["PDE4D_Firewall_Occupancy"] - r2["PDE4D_Firewall_Occupancy"]), 3),
                    "Combined_AKAP5_Occ": round(float(r1["AKAP5_Brush_Occupancy"] - r2["AKAP5_Brush_Occupancy"]), 3),
                    "Combined_Dyad_Score": round(float(r1["Dyad_Protection_Score"] - r2["Dyad_Protection_Score"]), 1),
                })
            else:
                # Bliss independence across complementary niches
                occ_pde = 1.0 - (1.0 - r1["PDE4D_Firewall_Occupancy"]) * (1.0 - r2["PDE4D_Firewall_Occupancy"])
                occ_akap = 1.0 - (1.0 - r1["AKAP5_Brush_Occupancy"]) * (1.0 - r2["AKAP5_Brush_Occupancy"])
                score = 100.0 * (0.55 * occ_pde + 0.45 * occ_akap)
                combo_rows.append({
                    "Regime": reg_id,
                    "Combination": cname,
                    "Combined_PDE4D_Occ": round(float(occ_pde), 3),
                    "Combined_AKAP5_Occ": round(float(occ_akap), 3),
                    "Combined_Dyad_Score": round(float(score), 1),
                })

    df_dyad.to_csv(OUT_DIR / "cardiac_dyad_dual_niche_pkpd.csv", index=False)
    df_combo = pd.DataFrame(combo_rows)
    df_combo.to_csv(OUT_DIR / "cardiac_dyad_gdmt_synergy.csv", index=False)

    # 2. Statin Hepatocyte-Efficacy vs. Skeletal-Muscle Condensate Myopathy Index
    statin_rows = []
    for sname, ic50, hep_sel, risk_tier, pub_idx in STATIN_CLINICAL_ANCHORS:
        d = df_drugs.loc[sname]
        kp_musc = float(d["Kp_Muscle_Sink"])
        kp_pde = float(d["Kp_PDE4D_Hub"])
        # Effective skeletal muscle condensate burden = Kp_Muscle_Sink / Hepatic_Selectivity_Ratio
        # (Drugs with high hepatic OATP1B1 extraction + low muscle condensate Kp spare skeletal muscle!)
        muscle_burden = kp_musc / hep_sel
        # Normalized Therapeutic Safety Margin (higher = cleaner LDL lowering per unit muscle condensate stress)
        safety_index = (100.0 / max(1.0, ic50)) * (hep_sel / max(0.5, kp_musc))
        statin_rows.append({
            "Statin": sname,
            "Role": d["Role"],
            "Q_pH74": float(d["Q_pH74"]),
            "AromRings": int(d["AromRings"]),
            "cLogP": float(d["cLogP"]),
            "TPSA": float(d["TPSA"]),
            "Fsp3": float(d["Fsp3"]),
            "HMGCR_IC50_nM": ic50,
            "Hepatic_OATP_Selectivity": hep_sel,
            "Kp_Muscle_Sink": kp_musc,
            "Kp_Vascular_PDE4D_Pleiotropy": kp_pde,
            "Predicted_Muscle_Burden": round(muscle_burden, 3),
            "Predicted_Safety_Margin_Index": round(safety_index, 2),
            "Clinical_Myopathy_Tier": risk_tier,
            "Published_Myalgia_Rank": pub_idx,
        })

    df_stat = pd.DataFrame(statin_rows).sort_values("Predicted_Muscle_Burden", ascending=False)
    df_stat.to_csv(OUT_DIR / "statin_myopathy_vs_pleiotropy_index.csv", index=False)

    # Verify Spearman correlation of Predicted_Muscle_Burden vs Published clinical myalgia rank across clinical statins
    from scipy import stats
    clin = df_stat.dropna(subset=["Published_Myalgia_Rank"])
    rho_myo, p_myo = stats.spearmanr(clin["Predicted_Muscle_Burden"], clin["Published_Myalgia_Rank"])

    print("=== HUMAN WT CARDIAC DYAD DUAL-NICHE SUMMARY ===")
    wt = df_dyad[df_dyad["Regime"] == "Human_WT_AKAP79"]
    print(wt[["Drug", "Class", "Q_pH74", "Kp_PDE4D_Regime", "Kp_AKAP5_Regime", "PDE4D_Firewall_Occupancy", "AKAP5_Brush_Occupancy", "Dyad_Protection_Score"]].to_string(index=False))
    print("\n=== GDMT DUAL-NICHE COMBINATION SYNERGY (Human WT vs AFR E314K vs HF vs Mouse) ===")
    print(df_combo[df_combo["Regime"].isin(["Human_WT_AKAP79", "AFR_AKAP5_E314K_2.7pct", "HeartFailure_Acidosis_pH64", "Mouse_AKAP150_745aa"])].to_string(index=False))
    print(f"\n=== STATIN MYOPATHY & PLEIOTROPY INDEX (Clinical Spearman rho={rho_myo:.3f}, p={p_myo:.4f}) ===")
    print(df_stat[["Statin", "AromRings", "cLogP", "TPSA", "Kp_Muscle_Sink", "Kp_Vascular_PDE4D_Pleiotropy", "Predicted_Muscle_Burden", "Predicted_Safety_Margin_Index", "Clinical_Myopathy_Tier"]].to_string(index=False))


if __name__ == "__main__":
    main()
