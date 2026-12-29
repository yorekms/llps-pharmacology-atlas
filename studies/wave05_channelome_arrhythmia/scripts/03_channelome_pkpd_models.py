#!/usr/bin/env python3
"""Wave 5 / Module 5C: Multi-Compartment Channelome PK/PD Models:
  1. Antiarrhythmic Lysosomal Phospholipidosis & Loading/Washout Hysteresis Model
     (Combines exact de Duve / Trapp-Horobin trans-lysosomal pH-partitioning
     K_lyso_HH(pKa) with hydrophobic membrane/condensate binding across Basal
     Myocardium, Ischemic Border pH 6.4, Failing-Heart CaMKII SCN5A 8pST, and
     Pulmonary Macrophage Lysosomal Expansion [Amiodarone pneumonitis]).
  2. Epilepsy AIS Phospho-Gated SCN2A/SCN8A & CFTR R-Domain PKA (+8pS) Gating
     PK/PD Model (Comparing neutral antiseizure NaV blockers vs cationic cardiac
     NaV blockers in seizure-focus acidosis & AIS phosphorylation, and anionic
     Lumacaftor/Elexacaftor vs neutral Tezacaftor/Ivacaftor/LUMA_MOD1 across
     CFTR Basal 0pS -> PKA 8pS electrostatic inversion).
"""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path("/home/yorekms/.gemini/antigravity/scratch/llps-pragmatic-simulations/wave05_channelome_phospho_llps")
RES_DIR = ROOT / "results"


def hh_lyso_ratio(imode: str, pka: float | None, ph_lyso: float = 4.8, ph_cyto: float = 7.4) -> float:
    """Exact de Duve / Trapp-Horobin trans-lysosomal Henderson-Hasselbalch ratio."""
    if imode == "neutral" or pka is None or (isinstance(pka, float) and math.isnan(pka)):
        return 1.0
    if imode == "base":
        return (1.0 + 10.0 ** (pka - ph_lyso)) / (1.0 + 10.0 ** (pka - ph_cyto))
    if imode == "acid":
        return (1.0 + 10.0 ** (ph_lyso - pka)) / (1.0 + 10.0 ** (ph_cyto - pka))
    if imode == "diacid":
        return ((1.0 + 10.0 ** (ph_lyso - pka)) / (1.0 + 10.0 ** (ph_cyto - pka))) ** 2
    return 1.0


def hh_charge(imode: str, pka: float | None, ph: float) -> float:
    if imode == "neutral" or pka is None or (isinstance(pka, float) and math.isnan(pka)):
        return 0.0
    if imode == "base":
        return 1.0 / (1.0 + 10.0 ** (ph - pka))
    if imode == "acid":
        return -1.0 / (1.0 + 10.0 ** (pka - ph))
    if imode == "diacid":
        return -2.0 / (1.0 + 10.0 ** (pka - ph))
    return 0.0


def run_antiarrhythmic_hysteresis_model(df_drugs: pd.DataFrame) -> pd.DataFrame:
    """Model chronic antiarrhythmic lysosomal phospholipidosis burden, onset/washout
    hysteresis (t50 days), and myocardial/pacemaker channel engagement across regimes."""
    dmap = df_drugs.set_index("Drug")
    panel = [
        ("Amiodarone", "Class_III_hERG_NaV"),
        ("Amiodarone_M7_Morph", "Class_III_hERG_NaV"),
        ("Amiodarone_33diF_Pip", "Class_III_hERG_NaV"),
        ("Amiodarone_M5_CF3", "Class_III_hERG_NaV"),
        ("Amiodarone_M7_Polar", "Class_III_hERG_NaV"),
        ("Dronedarone", "Class_III_hERG_NaV"),
        ("Dronedarone_M5_CF3", "Class_III_hERG_NaV"),
        ("Flecainide", "Class_IC_SCN5A"),
        ("Flecainide_M7_Morph", "Class_IC_SCN5A"),
        ("Flecainide_55diF_Pip", "Class_IC_SCN5A"),
        ("Propafenone", "Class_IC_SCN5A"),
        ("Propafenone_M7_Morph", "Class_IC_SCN5A"),
        ("Sotalol", "Class_III_Control"),
        ("Dofetilide", "Class_III_hERG"),
        ("Dofetilide_M5_CF3", "Class_III_hERG"),
        ("Ranolazine", "Late_INa_SCN5A"),
        ("Ranolazine_33diF", "Late_INa_SCN5A"),
        ("Ivabradine", "Pacemaker_HCN4"),
        ("Ivabradine_M5_CF3", "Pacemaker_HCN4"),
        ("Lidocaine", "Class_IB_Ischemic"),
        ("Vernakalant", "Atrial_pH_Gated"),
    ]

    regimes = [
        # (name, phi_lyso, ph_lyso, ph_cyto, psi_target_mV, note)
        ("Basal_Healthy_Myocardium",       0.015, 4.9, 7.4, -2.2, "Normal cardiomyocyte lysosomes (1.5% vol), basal SCN5A"),
        ("Ischemic_Border_pH64",           0.015, 4.9, 6.4, -0.1, "Acute myocardial ischemia pH 6.4 (His protonation neutralizes SCN5A)"),
        ("Failing_Heart_CaMKII_SCN5A_8pST",0.030, 4.8, 7.2, -8.3, "HF 2x lysosomal biogenesis + CaMKII 8pST anionic SCN5A (-8.3 mV)"),
        ("Pulmonary_Phospholipidosis_4x",  0.060, 4.6, 7.4, -2.2, "Chronic Amiodarone pulmonary macrophage 4x acidic-lysosome expansion"),
        ("Sinoatrial_Node_HCN4_Hub",       0.015, 4.9, 7.4, +4.9, "SA-node cationic HCN4 C-IDR pacemaker hub (+4.9 mV)"),
    ]

    k_mv = 61.50
    rows = []
    for reg, phi_l, ph_l, ph_c, psi_t, _ in regimes:
        for drug, role in panel:
            r = dmap.loc[drug]
            imode = str(r["IonMode"])
            pka = None if pd.isna(r["pKa"]) else float(r["pKa"])
            clogp = float(r["cLogP"])
            arom = int(r["AromRings"])
            tpsa = float(r["TPSA"])

            q_c = hh_charge(imode, pka, ph_c)
            k_hh = hh_lyso_ratio(imode, pka, ph_lyso=ph_l, ph_cyto=ph_c)
            # Membrane/phospholipid affinity scales mildly with cLogP + aromaticity (capped realistically)
            k_mem = 10.0 ** max(-0.2, -0.25 + 0.18 * min(clogp, 6.5) + 0.14 * arom - 0.002 * max(0.0, tpsa - 50.0))
            kp_lyso_eff = k_hh * k_mem

            # Target channel IDR local enrichment relative to bulk cytosol
            log_kp_targ = -0.30 + 0.09 * min(clogp, 6.0) + 0.22 * arom - 0.0013 * max(0.0, tpsa - 60.0) - q_c * (psi_t / k_mv)
            kp_targ = 10.0 ** log_kp_targ

            # Intracellular mass balance (normalized C_total = 10x EC50 baseline for clear drug comparison)
            phi_t = 0.01
            phi_c = 1.0 - phi_l - phi_t
            denom = phi_c + phi_l * kp_lyso_eff + phi_t * kp_targ
            frac_lyso = 100.0 * (phi_l * kp_lyso_eff) / denom
            c_free_rel = 1.0 / denom

            # Effective loading / washout depot time scale (days): base 0.5d clearance amplified by intracellular sponge partition
            t50_washout_days = round(0.45 * (1.0 + 0.042 * (phi_l * kp_lyso_eff)), 2)

            # Channel engagement at standard clinical cytosolic exposure (C_nom = 4.0 * IC50 in basal neutral ref)
            # Accounts for free fraction depletion by lysosomes AND local channel-IDR Donnan enrichment
            e_ratio = (4.0 * c_free_rel * (kp_targ ** 0.45))
            eng_pct = 100.0 * e_ratio / (1.0 + e_ratio)

            # Phospholipidosis risk index = log10(phi_l * kp_lyso_eff) normalized
            pld_index = round(math.log10(max(0.01, phi_l * kp_lyso_eff)), 3)

            rows.append({
                "Regime": reg, "Drug": drug, "Class_Role": role,
                "pKa": pka if pka is not None else np.nan,
                "Q_at_cyto_pH": round(q_c, 3),
                "K_lyso_HH": round(k_hh, 2),
                "Kp_Lyso_Total": round(kp_lyso_eff, 1),
                "Kp_Target_IDR": round(kp_targ, 2),
                "Frac_Lyso_Trapped_pct": round(frac_lyso, 2),
                "Washout_t50_days": t50_washout_days,
                "Phospholipidosis_LogIndex": pld_index,
                "Channel_Engagement_pct": round(eng_pct, 2),
            })

    out = pd.DataFrame(rows)
    out.to_csv(RES_DIR / "antiarrhythmic_phospholipidosis_hysteresis_pkpd.csv", index=False)
    return out


def run_epilepsy_ais_and_cftr_model(df_drugs: pd.DataFrame) -> pd.DataFrame:
    """Compare antiseizure NaV blockers vs cationic cardiac NaV blockers across AIS
    SCN2A/SCN8A phospho/acidosis switches AND CFTR modulators across Basal 0pS -> PKA 8pS."""
    dmap = df_drugs.set_index("Drug")
    k_mv = 61.50
    rows = []

    # Part A: Epilepsy AIS SCN2A/SCN8A Regimes
    ais_drugs = [
        ("Carbamazepine", "Neutral_AED"),
        ("Eslicarbazepine", "Neutral_AED"),
        ("Phenytoin", "Neutral_AED"),
        ("Lamotrigine", "WeakBase_AED_pKa57"),
        ("Lacosamide", "Neutral_AED"),
        ("Cenobamate", "Neutral_AED"),
        ("Valproic_Acid", "Anionic_AED"),
        ("Flecainide", "Cationic_NaV_Comparator"),
        ("Flecainide_55diF_Pip", "PhaseSteered_NaV_Comparator"),
        ("Lidocaine", "WeakCation_NaV_Comparator"),
    ]
    ais_regimes = [
        ("AIS_Basal_SCN2A_pH74",         7.4, +1.5, 0.015),
        ("AIS_Seizure_Acidosis_pH64",    6.4, +3.1, 0.015),
        ("AIS_CK2_PKA_8pS_Phospho",      7.4, -4.1, 0.015),
        ("AIS_Epileptic_LysoExpand_3x",  6.8, -4.1, 0.045),
    ]
    for reg, ph_c, psi_ais, phi_l in ais_regimes:
        for drug, grp in ais_drugs:
            r = dmap.loc[drug]
            imode = str(r["IonMode"])
            pka = None if pd.isna(r["pKa"]) else float(r["pKa"])
            clogp, arom, tpsa = float(r["cLogP"]), int(r["AromRings"]), float(r["TPSA"])
            q_c = hh_charge(imode, pka, ph_c)
            k_hh = hh_lyso_ratio(imode, pka, ph_lyso=4.9, ph_cyto=ph_c)
            k_mem = 10.0 ** max(-0.2, -0.25 + 0.18 * min(clogp, 6.0) + 0.14 * arom - 0.002 * max(0.0, tpsa - 50.0))
            kp_lyso = k_hh * k_mem
            kp_ais = 10.0 ** (-0.30 + 0.09 * min(clogp, 6.0) + 0.24 * arom - 0.0013 * max(0.0, tpsa - 60.0) - q_c * (psi_ais / k_mv))
            denom = (1.0 - phi_l - 0.01) + phi_l * kp_lyso + 0.01 * kp_ais
            frac_lyso = 100.0 * (phi_l * kp_lyso) / denom
            e_ratio = 5.0 * (1.0 / denom) * (kp_ais ** 0.40)
            eng = 100.0 * e_ratio / (1.0 + e_ratio)
            rows.append({
                "System": "Epilepsy_AIS_SCN2A", "Regime": reg, "Drug": drug, "Group": grp,
                "pH_cyto": ph_c, "psi_IDR_mV": psi_ais, "Q_at_pH": round(q_c, 3),
                "Kp_Target_IDR": round(kp_ais, 2), "Frac_Lyso_Trapped_pct": round(frac_lyso, 2),
                "Target_Engagement_pct": round(eng, 2),
            })

    # Part B: CFTR R-Domain Basal 0pS -> PKA 8pS / 10pS Electrostatic Gate (Paper 2 Exp 12)
    cftr_drugs = [
        ("Lumacaftor", "Anionic_Corrector_Q-1"),
        ("Lumacaftor_MOD1_Amide", "Paper2_Neutral_Amide_Q0"),
        ("Lumacaftor_MOD2_Bump", "Paper2_Anionic_Bump_Q-1"),
        ("Elexacaftor", "Trikafta_Anionic_Q-1"),
        ("Tezacaftor", "Trikafta_Neutral_Q0"),
        ("Ivacaftor", "Trikafta_Potentiator_Q0"),
    ]
    cftr_regimes = [
        ("CFTR_Basal_0pS_pH74",         7.4, -2.9, 0.015),
        ("CFTR_Airway_Acidosis_pH64",   6.4, -1.9, 0.015),
        ("CFTR_PKA_8pS_Activated",      7.4, -11.9, 0.015),
        ("CFTR_PKA_10pS_MaxActivated",  7.4, -14.0, 0.015),
        ("CFTR_Mouse_Basal_0pS",        7.4, -1.4, 0.015),
    ]
    for reg, ph_c, psi_r, phi_l in cftr_regimes:
        for drug, grp in cftr_drugs:
            r = dmap.loc[drug]
            imode = str(r["IonMode"])
            pka = None if pd.isna(r["pKa"]) else float(r["pKa"])
            clogp, arom, tpsa = float(r["cLogP"]), int(r["AromRings"]), float(r["TPSA"])
            q_c = hh_charge(imode, pka, ph_c)
            k_hh = hh_lyso_ratio(imode, pka, ph_lyso=4.9, ph_cyto=ph_c)
            k_mem = 10.0 ** max(-0.2, -0.25 + 0.18 * min(clogp, 6.0) + 0.14 * arom - 0.002 * max(0.0, tpsa - 50.0))
            kp_lyso = k_hh * k_mem
            kp_r = 10.0 ** (-0.30 + 0.09 * min(clogp, 6.0) + 0.24 * arom - 0.0013 * max(0.0, tpsa - 60.0) - q_c * (psi_r / k_mv))
            denom = (1.0 - phi_l - 0.01) + phi_l * kp_lyso + 0.01 * kp_r
            frac_lyso = 100.0 * (phi_l * kp_lyso) / denom
            e_ratio = 4.0 * (1.0 / denom) * (kp_r ** 0.45)
            eng = 100.0 * e_ratio / (1.0 + e_ratio)
            rows.append({
                "System": "CFTR_RDomain_PKA", "Regime": reg, "Drug": drug, "Group": grp,
                "pH_cyto": ph_c, "psi_IDR_mV": psi_r, "Q_at_pH": round(q_c, 3),
                "Kp_Target_IDR": round(kp_r, 2), "Frac_Lyso_Trapped_pct": round(frac_lyso, 2),
                "Target_Engagement_pct": round(eng, 2),
            })

    out = pd.DataFrame(rows)
    out.to_csv(RES_DIR / "epilepsy_ais_and_cftr_pka_pkpd.csv", index=False)
    return out


def main() -> None:
    df_drugs = pd.read_csv(RES_DIR / "channelome_drug_partitioning_and_redesigns.csv")
    df_aa = run_antiarrhythmic_hysteresis_model(df_drugs)
    df_ec = run_epilepsy_ais_and_cftr_model(df_drugs)

    print("=== MODULE 5C COMPLETE ===")
    print(f"Antiarrhythmic hysteresis rows: {len(df_aa)} | Epilepsy+CFTR rows: {len(df_ec)}")
    print("\n--- PULMONARY PHOSPHOLIPIDOSIS 4x LYSO REGIME (AMIODARONE LADDER & COMPARATORS) ---")
    p4 = df_aa[df_aa["Regime"] == "Pulmonary_Phospholipidosis_4x"][["Drug","pKa","K_lyso_HH","Kp_Lyso_Total","Frac_Lyso_Trapped_pct","Washout_t50_days","Channel_Engagement_pct"]]
    print(p4.to_string(index=False))

    print("\n--- SINOATRIAL HCN4 HUB REGIME (IVABRADINE vs M5_CF3) ---")
    sa = df_aa[(df_aa["Regime"] == "Sinoatrial_Node_HCN4_Hub") & (df_aa["Drug"].isin(["Ivabradine","Ivabradine_M5_CF3","Amiodarone","Amiodarone_M5_CF3","Sotalol"]))]
    print(sa[["Drug","Q_at_cyto_pH","Kp_Target_IDR","Frac_Lyso_Trapped_pct","Channel_Engagement_pct"]].to_string(index=False))

    print("\n--- EPILEPSY AIS (NEUTRAL AEDs vs CATIONIC NaV BLOCKERS IN 3x LYSO) ---")
    ais3 = df_ec[(df_ec["System"] == "Epilepsy_AIS_SCN2A") & (df_ec["Regime"] == "AIS_Epileptic_LysoExpand_3x")]
    print(ais3[["Drug","Group","Q_at_pH","Kp_Target_IDR","Frac_Lyso_Trapped_pct","Target_Engagement_pct"]].to_string(index=False))

    print("\n--- CFTR R-DOMAIN BASAL 0pS vs PKA 10pS ELECTROSTATIC GATE ---")
    cf = df_ec[(df_ec["System"] == "CFTR_RDomain_PKA") & (df_ec["Regime"].isin(["CFTR_Basal_0pS_pH74","CFTR_PKA_10pS_MaxActivated"]))]
    print(cf[["Regime","Drug","Q_at_pH","Kp_Target_IDR","Target_Engagement_pct"]].to_string(index=False))


if __name__ == "__main__":
    main()
