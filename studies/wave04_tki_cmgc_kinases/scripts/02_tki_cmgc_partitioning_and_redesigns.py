#!/usr/bin/env python3
"""Wave 4 / Module 4B: Oncology TKI Acidic-Sponge Resistance & CMGC Splicing
Kinase Inhibitor Audit — Empirical Lombardo Human Vd,ss Validation & RDKit
Phase-Steering M4/M5/M7 Redesigns.

Audits:
  1. Pure Lombardo Targeted-Oncology / Kinase Inhibitor Human Vd,ss Cohort (n=19),
     highlighting the iconic 29.9x in-human EGFR quinazoline matched pair:
     Gefitinib (Q=+1, cLogP=2.86, Vdss=23.0 L/kg) vs. Erlotinib (Q=0, cLogP=3.41,
     Vdss=0.77 L/kg), plus Nintedanib (Q=+2, 15.0 L/kg) vs. Semaxanib (SU5416,
     neutral Sunitinib parent, 0.98 L/kg) and Pazopanib (0.16 L/kg).
  2. Curated 28-compound panel spanning CML (BCR-ABL1), NSCLC (EGFR/ALK),
     RCC (VEGFR2), BTK/BRAF controls, and CMGC splicing kinases (CLK1/2/4,
     DYRK1A, SRPK1/2) paired with Paper 2 & Wave 4 M4/M5/M7 redesigns.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Dict, Tuple

import numpy as np
import pandas as pd
from scipy import stats

from rdkit import Chem
from rdkit.Chem import Descriptors, Crippen, Lipinski, QED, rdMolDescriptors, FilterCatalog

ROOT = Path("/home/yorekms/.gemini/antigravity/scratch/llps-pragmatic-simulations/wave04_tki_sponge_cmgc_ph")
REF_DIR = ROOT / "data" / "reference"
OUT_DIR = ROOT / "results"
OUT_DIR.mkdir(parents=True, exist_ok=True)


def calc_paper2_log10_kp(q74: float, clogp: float, arom: int, tpsa: float) -> Tuple[float, float, float]:
    base = -0.35 + 0.08 * clogp + 0.28 * arom - 0.0012 * max(0.0, tpsa - 60.0)
    return (
        float(base + 0.55 * q74),
        float(base - 0.55 * q74),
        float(-0.50 + 0.22 * clogp + 0.15 * arom - 0.004 * tpsa),
    )


def calc_tki_cmgc_4niche_kp(
    q74: float,
    q_lyso: float,
    clogp: float,
    arom: int,
    tpsa: float,
    fsp3: float,
    psi_lyso_mv: float = -35.0,
    psi_abl_clk_mv: float = +22.0,
    psi_acid_cmgc_mv: float = +26.0,
    psi_egfr_srpk_mv: float = -18.0,
) -> Dict[str, float]:
    """4-niche TKI & CMGC kinase condensate partitioning (T=310 K, k=61.50 mV)."""
    k_mv = 61.50

    # 1. Tumor Acidic Lysosome / Vacuolization Sponge (uses lysosomal pH 5.0 charge q_lyso!)
    log_kp_lyso = -0.35 + 0.08 * clogp + 0.28 * arom - 0.0012 * max(0.0, tpsa - 60.0) - q_lyso * (psi_lyso_mv / k_mv)

    # 2. Cationic ABL1 C-IDR / Basal CLK1/2/4 Hub (+22 mV)
    log_kp_abl_clk = -0.30 + 0.09 * clogp + 0.27 * arom - 0.0013 * max(0.0, tpsa - 60.0) - q74 * (psi_abl_clk_mv / k_mv)

    # 3. Warburg Acidosis pH 6.4 Protonated DYRK1A/CLK1/4 Speckle Hub (+26 mV)
    log_kp_acid_cmgc = -0.28 + 0.09 * clogp + 0.27 * arom - 0.0013 * max(0.0, tpsa - 60.0) - q74 * (psi_acid_cmgc_mv / k_mv)

    # 4. Polyanionic EGFR 7pY / VEGFR2 5pY / SRPK1/2 Brush Hub (-18 mV)
    log_kp_egfr_srpk = -0.32 + 0.09 * clogp + 0.24 * arom - 0.0014 * max(0.0, tpsa - 55.0) - 0.15 * fsp3 - q74 * (psi_egfr_srpk_mv / k_mv)

    return {
        "log10_Kp_Acid_Lyso": round(log_kp_lyso, 3),
        "Kp_Acid_Lyso": round(10.0 ** log_kp_lyso, 2),
        "log10_Kp_ABL1_CLK_Hub": round(log_kp_abl_clk, 3),
        "Kp_ABL1_CLK_Hub": round(10.0 ** log_kp_abl_clk, 2),
        "log10_Kp_Warburg_CMGC": round(log_kp_acid_cmgc, 3),
        "Kp_Warburg_CMGC": round(10.0 ** log_kp_acid_cmgc, 2),
        "log10_Kp_EGFR_SRPK_Hub": round(log_kp_egfr_srpk, 3),
        "Kp_EGFR_SRPK_Hub": round(10.0 ** log_kp_egfr_srpk, 2),
        "Target_to_Lyso_Ratio_CLK": round(10.0 ** (log_kp_acid_cmgc - log_kp_lyso), 3),
    }


# 28-Compound PubChem/Paper-2 Verified TKI & CMGC Splicing Kinase Panel
# (Name, Class, Role, SMILES, Q_pH74, Q_lyso_pH50, VDss_obs, Note)
TKI_CMGC_PANEL = [
    # --- Class A: CML / BCR-ABL1 TKIs (ABL1 C-IDR = +25.8e cationic!) ---
    ("Imatinib", "CML_ABL1", "Parent (Q=+1/+2 Lyso)", "CC1=C(C=C(C=C1)NC(=O)C2=CC=C(C=C2)CN3CCN(CC3)C)NC4=NC=CC(=N4)C5=CN=CC=C5", +1.0, +2.0, 3.90, "CML standard: piperazine protonates in lysosomes (Q=+2) & repelled from +25.8e ABL1 C-IDR"),
    ("Imatinib_M7_Morph", "CML_ABL1", "Redesign (M7 Morph Q=0)", "Cc1ccc(NC(=O)c2ccc(CN3CCOCC3)cc2)cc1Nc1nccc(-c2cccnc2)n1", 0.0, 0.0, None, "Paper 2 IMAT_MOD1_MORPH: 2HYY Vina -11.87 (0.33 A RMSD), QED 0.31->0.40, >12x less acidic trap"),
    ("Dasatinib", "CML_ABL1", "2nd-Gen (pKa~7.0)", "CC1=C(C(=CC=C1)Cl)NC(=O)C2=CN=C(S2)NC3=CC(=NC(=N3)C)N4CCN(CC4)CCO", +0.5, +1.0, None, "2nd-gen BCR-ABL1 TKI: lower basicity hydroxyethylpiperazine moderates lysosomal trapping"),
    ("Nilotinib", "CML_ABL1", "2nd-Gen Neutral (Q=0)", "CC1=C(C=C(C=C1)C(=O)NC2=CC(=CC(=C2)C(F)(F)F)N3C=C(N=C3)C)NC4=NC=CC(=N4)C5=CN=CC=C5", 0.0, 0.0, None, "Clinical proof-of-concept: replaces Imatinib piperazine with neutral methylimidazole -> escapes sponge!"),
    ("Bosutinib", "CML_ABL1", "2nd-Gen (Q=+1/+2 Lyso)", "CN1CCN(CC1)CCCOC2=C(C=C3C(=C2)N=CC(=C3NC4=CC(=C(C=C4Cl)Cl)OC)C#N)OC", +1.0, +2.0, None, "N-methylpiperazine tail drives high lysosomal accumulation & GI toxicity"),
    ("Ponatinib", "CML_ABL1", "3rd-Gen T315I (Q=+1/+2)", "CC1=C(C=C(C=C1)C(=O)NC2=CC(=CC(=C2)CN3CCN(CC3)C)C(F)(F)F)C#CC4=CN=C5N4N=CC=C5", +1.0, +2.0, None, "3rd-gen T315I TKI: extreme 5-ring + N-methylpiperazine acidic-sponge load"),

    # --- Class B: NSCLC EGFR TKIs (EGFR C-tail = -16.7e -> -30.3e 7pY!) ---
    ("Gefitinib", "NSCLC_EGFR", "1st-Gen (Q=+1, Vd 23!)", "COC1=C(C=C2C(=C1)N=CN=C2NC3=CC(=C(C=C3)F)Cl)OCCCN4CCOCC4", +0.5, +1.0, 23.00, "Lombardo Vdss=23.0 L/kg (29.9x higher than Erlotinib on identical quinazoline core!)"),
    ("Erlotinib", "NSCLC_EGFR", "1st-Gen Neutral (Vd 0.77)", "COCCOC1=C(C=C2C(=C1)C(=NC=N2)NC3=CC=CC(=C3)C#C)OCCOC", 0.0, 0.0, 0.77, "IN-HUMAN MATCHED PAIR: Q=0 drops Vdss 29.9x vs Gefitinib despite HIGHER cLogP (3.41 vs 2.86)!"),
    ("Osimertinib", "NSCLC_EGFR", "3rd-Gen T790M (Q=+1)", "CN1C=C(C2=CC=CC=C21)C3=NC(=NC=C3)NC4=C(C=C(C(=C4)NC(=O)C=C)N(C)CCN(C)C)OC", +1.0, +1.5, None, "NSCLC standard of care: dimethylaminoethyl tail drives non-mutational lysosomal persister resistance"),
    ("Osimertinib_M5_CF3", "NSCLC_EGFR", "Redesign (M5 CF3 Q=0)", "C=CC(=O)Nc1cc(Nc2nccc(-c3cn(C)c4ccccc34)n2)c(OC)cc1N(C)CCN(C)CC(F)(F)F", 0.0, 0.0, None, "Paper 2 M5: neutralizes basic tail Q +1->0, slashes lysosomal persister trapping >6x!"),
    ("Osimertinib_M7_Morph", "NSCLC_EGFR", "Redesign (M7 Morph Q=0)", "C=CC(=O)Nc1cc(Nc2nccc(-c3cn(C)c4ccccc34)n2)c(OC)cc1N(C)CCN1CCOCC1", 0.0, 0.0, None, "Wave 4 Goldilocks morpholine swap (pKa~6.5): cuts lysosomal trap while improving QED & solubility!"),
    ("Afatinib", "NSCLC_EGFR", "2nd-Gen Cov (Q=+1)", "CN(C)C/C=C/C(=O)NC1=C(C=C2C(=C1)C(=NC=N2)NC3=CC(=C(C=C3)F)Cl)O[C@H]4CCOC4", +1.0, +1.0, None, "Covalent EGFR TKI with basic dimethylaminocrotonamide warhead"),
    ("Lapatinib", "NSCLC_EGFR", "HER2/EGFR (Q=+1)", "CS(=O)(=O)CCNCC1=CC=C(O1)C2=CC3=C(C=C2)N=CN=C3NC4=CC(=C(C=C4)OCC5=CC(=CC=C5)F)Cl", +1.0, +1.0, None, "4-ring HER2/EGFR TKI: heavy lipophilic + cationic acidic trapping"),

    # --- Class C: RCC VEGFR2, ALK & Folded/Neutral Kinase Controls ---
    ("Sunitinib", "RCC_ALK_Ctrl", "RCC VEGFR2 (Q=+1)", "CCN(CC)CCNC(=O)C1=C(NC(=C1C)/C=C\\2/C3=C(C=CC(=C3)F)NC2=O)C", +1.0, +1.0, None, "Gotink CCR 2011 landmark: >100x lysosomal sequestration drives reversible non-mutational RCC resistance"),
    ("Sunitinib_M7_Morph", "RCC_ALK_Ctrl", "Redesign (M7 Morph Q=0)", "Cc1[nH]c(/C=C2\\C(=O)Nc3ccc(F)cc32)c(C)c1C(=O)NCCN1CCOCC1", 0.0, 0.0, None, "Paper 2 SUNIT_MOD1_MORPH: 4AGD Vina -10.80 vs -9.67 (0.81 A RMSD), QED 0.54->0.66, escapes lysosome!"),
    ("Semaxanib_SU5416", "RCC_ALK_Ctrl", "Neutral Parent (Vd 0.98)", "Cc1[nH]c(/C=C2\\C(=O)Nc3ccccc32)c(C)c1", 0.0, 0.0, 0.98, "Lombardo Vdss=0.98 L/kg: neutral indolinone scaffold of Sunitinib without diethylaminoethyl tail"),
    ("Axitinib", "RCC_ALK_Ctrl", "2nd-Gen VEGFR2 (Q=0)", "CNC(=O)C1=CC=CC=C1SC2=CC3=C(C=C2)C(=NN3)/C=C/C4=CC=CC=N4", 0.0, 0.0, None, "Neutral 2nd-gen RCC VEGFR2 TKI: active in Sunitinib-resistant RCC by avoiding lysosomal sponge!"),
    ("Pazopanib", "RCC_ALK_Ctrl", "RCC VEGFR2 (Q=0, Vd 0.16)", "CC1=C(C=C(C=C1)NC2=NC=CC(=N2)N(C)C3=CC4=NN(C(=C4C=C3)C)C)S(=O)(=O)N", 0.0, 0.0, 0.16, "Lombardo Vdss=0.16 L/kg: neutral polar sulfonamide VEGFR2 TKI"),
    ("Crizotinib", "RCC_ALK_Ctrl", "ALK/MET (Q=+1)", "C[C@H](C1=C(C=CC(=C1Cl)F)Cl)OC2=C(N=CC(=C2)C3=CN(N=C3)C4CCNCC4)N", +1.0, +1.0, None, "1st-gen ALK TKI: piperidine Q=+1 drives lysosomal sequestration & poor CNS durability"),
    ("Crizotinib_M5_CF3", "RCC_ALK_Ctrl", "Redesign (M5 CF3 Q=0)", "C[C@@H](Oc1cc(-c2cnn(C3CCN(CC(F)(F)F)CC3)c2)cnc1N)c1c(Cl)ccc(F)c1Cl", 0.0, 0.0, None, "Paper 2 M5: neutralizes piperidine Q +1->0, cuts acidic-sponge trap 3.6x"),
    ("Lorlatinib", "RCC_ALK_Ctrl", "3rd-Gen ALK (Q=0)", "C[C@@H]1C2=C(C=CC(=C2)F)C(=O)N(CC3=NN(C(=C3C4=CC(=C(N=C4)N)O1)C#N)C)C", 0.0, 0.0, None, "3rd-gen neutral macrocyclic ALK TKI: escapes lysosomal trap & achieves high CNS penetration"),
    ("Ibrutinib", "RCC_ALK_Ctrl", "BTK IDR-Free Ctrl (Q=0)", "C=CC(=O)N1CCC[C@H](C1)N2C3=NC=NC(=C3C(=N2)C4=CC=C(C=C4)OC5=CC=CC=C5)N", 0.0, 0.0, 9.75, "Folded IDR-free BTK control (Q=0, Lombardo Vdss=9.75 L/kg)"),
    ("Vemurafenib", "RCC_ALK_Ctrl", "BRAF Ctrl (Q=0)", "CCCS(=O)(=O)NC1=C(C(=C(C=C1)F)C(=O)C2=CNC3=C2C=C(C=N3)C4=CC=C(C=C4)Cl)F", 0.0, 0.0, None, "4-ring neutral BRAF V600E control"),
    ("Vemurafenib_M4_Fsp3", "RCC_ALK_Ctrl", "Redesign (M4 Fsp3 Q=0)", "CCCS(=O)(=O)Nc1ccc(F)c(C(=O)c2c[nH]c3ncc(C4CCCCC4)cc23)c1F", 0.0, 0.0, None, "Paper 2 M4 cyclohexyl trim: QED improves 0.33->0.47, cuts hydrophobic sequestration 2x"),

    # --- Class D: CMGC His-Rich Splicing Kinase Inhibitors (CLK1/2/4, DYRK1A, SRPK1/2) ---
    ("Cirtuvivint_SM08502", "CMGC_Splicing", "Clinical CLK/DYRK (Q=+1)", "CN1CCN(CC1)C2=NC=CC(=C2)C(=O)NC3=NC=C4C=CC(=CC4=C3)C5=CN(N=C5)C", +1.0, +2.0, None, "Phase 1/2 pan-CLK/DYRK inhibitor: N-Me-piperazine suffers BOTH lysosomal trap & pH 6.4 CLK/DYRK repulsion!"),
    ("Cirtuvivint_M7_Morph", "CMGC_Splicing", "Redesign (M7 Morph Q=0)", "O1CCN(CC1)c1cc(C(=O)Nc2ncc3ccc(-c4cn(C)nc4)cc3c2)ccn1", 0.0, 0.0, None, "Wave 4 M7 morpholine swap: escapes lysosomal trap >13x AND penetrates pH 6.4 protonated CLK/DYRK speckles!"),
    ("Lorecivivint", "CMGC_Splicing", "Clinical CLK2/DYRK (Q=0)", "CC(C)CC(=O)NC1=CN=CC(=C1)C2=CC3=C(C=C2)NN=C3C4=NC5=C(N4)C=NC=C5C6=CC(=CC=C6)F", 0.0, 0.0, None, "Neutral clinical CLK2/DYRK1A inhibitor: pH-invariant speckle penetration across pH 7.4->6.4"),
    ("Harmine", "CMGC_Splicing", "Classic DYRK1A (Q=+0.6)", "CC1=NC=CC2=C1NC3=C2C=CC(=C3)OC", +0.6, +1.0, None, "Weakly basic DYRK1A inhibitor (pKa~7.6): loses DYRK1A speckle access under pH 6.4 acidosis!"),
    ("TG003", "CMGC_Splicing", "Tool CLK1/4 (Q=0)", "CCN\\1C2=C(C=CC(=C2)OC)S/C1=C\\C(=O)C", 0.0, 0.0, None, "Neutral benzothiazole CLK1/4 tool inhibitor: pH-invariant"),
    ("SRPIN340", "CMGC_Splicing", "Tool SRPK1/2 (Q=0)", "C1CCN(CC1)C2=C(C=C(C=C2)C(F)(F)F)NC(=O)C3=CC=NC=C3", 0.0, 0.0, None, "Neutral SRPK1/2 inhibitor targeting polyanionic SRPK spacer condensates"),
]


def main() -> None:
    # 1. Pure Lombardo Targeted-Oncology / Kinase / Signaling Cohort Audit
    df_lomb = pd.read_csv(REF_DIR / "lombardo_human_vdss_condensate_audit.csv")
    for col in ["VDss_L_kg", "log10_VDss", "log10_Kp_Acid", "log10_Kp_Arg", "cLogP", "Q_pH74"]:
        df_lomb[col] = pd.to_numeric(df_lomb[col], errors="coerce")

    pure_targeted = {
        "Nintedanib": "TKI_Cationic",
        "Gefitinib": "TKI_Cationic",
        "Cobimetinib": "TKI_Cationic",
        "Imatinib": "TKI_Cationic",
        "Trametinib": "TKI_Neutral",
        "Ibrutinib": "TKI_Neutral",
        "Tofacitinib": "TKI_Neutral",
        "Semaxanib": "TKI_Neutral",
        "Erlotinib": "TKI_Neutral",
        "Dinaciclib": "TKI_Neutral",
        "Pazopanib": "TKI_Neutral",
        "Bortezomib": "Targeted_Other",
        "Ixazomib": "Targeted_Other",
        "Carfilzomib": "Targeted_Other",
        "Deferolimus": "Targeted_Other",
        "Temsirolimus": "Targeted_Other",
        "Zotarolimus": "Targeted_Other",
        "Belinostat": "Targeted_Other",
        "Vorinostat": "Targeted_Other",
        "Romidepsin": "Targeted_Other",
    }
    df_lomb["Targeted_Class"] = df_lomb["Drug_ID"].map(pure_targeted).fillna("")
    df_tki = df_lomb[df_lomb["Targeted_Class"] != ""].copy().sort_values(["Q_pH74", "VDss_L_kg"], ascending=[False, False])
    df_tki.to_csv(OUT_DIR / "lombardo_tki_targeted_cohort_audit.csv", index=False)

    rho_acid, p_acid = stats.spearmanr(df_tki["log10_Kp_Acid"], df_tki["log10_VDss"])
    rho_clogp, p_clogp = stats.spearmanr(df_tki["cLogP"], df_tki["log10_VDss"])

    # Pure kinase inhibitors only (n=11: 4 cationic vs 7 neutral)
    df_kin = df_tki[df_tki["Targeted_Class"].isin(["TKI_Cationic", "TKI_Neutral"])].copy()
    k_cat = df_kin[df_kin["Q_pH74"] >= 1]
    k_neu = df_kin[df_kin["Q_pH74"] == 0]
    u_kn, p_kn = stats.mannwhitneyu(k_cat["VDss_L_kg"], k_neu["VDss_L_kg"], alternative="greater")

    all_cat = df_tki[df_tki["Q_pH74"] >= 1]
    all_neu = df_tki[df_tki["Q_pH74"] == 0]
    u_all, p_all = stats.mannwhitneyu(all_cat["VDss_L_kg"], all_neu["VDss_L_kg"], alternative="greater")

    # 2. Curated 30-Compound RDKit & 4-Niche TKI/CMGC Audit
    pains_params = FilterCatalog.FilterCatalogParams()
    pains_params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
    pains_cat = FilterCatalog.FilterCatalog(pains_params)

    rows = []
    for name, dclass, role, smi, q74, q_lyso, vdss_obs, note in TKI_CMGC_PANEL:
        mol = Chem.MolFromSmiles(smi)
        assert mol is not None, f"Invalid SMILES for {name}: {smi}"
        mw = Descriptors.MolWt(mol)
        clogp = Crippen.MolLogP(mol)
        tpsa = rdMolDescriptors.CalcTPSA(mol)
        hbd = Lipinski.NumHDonors(mol)
        hba = Lipinski.NumHAcceptors(mol)
        arom = rdMolDescriptors.CalcNumAromaticRings(mol)
        rot = Lipinski.NumRotatableBonds(mol)
        fsp3 = rdMolDescriptors.CalcFractionCSP3(mol)
        qed_val = QED.qed(mol)
        pains_flag = "FAIL" if pains_cat.HasMatch(mol) else "Clean"

        l_acid, l_arg, l_hyd = calc_paper2_log10_kp(q_lyso, clogp, arom, tpsa)
        niche = calc_tki_cmgc_4niche_kp(q74, q_lyso, clogp, arom, tpsa, fsp3)

        rows.append({
            "Drug": name,
            "Class": dclass,
            "Role": role,
            "SMILES": Chem.MolToSmiles(mol, isomericSmiles=True),
            "Q_pH74": q74,
            "Q_Lyso_pH50": q_lyso,
            "MW": round(mw, 1),
            "cLogP": round(clogp, 2),
            "TPSA": round(tpsa, 1),
            "HBD": hbd,
            "HBA": hba,
            "AromRings": arom,
            "RotBonds": rot,
            "Fsp3": round(fsp3, 3),
            "QED": round(qed_val, 3),
            "PAINS": pains_flag,
            "VDss_obs_L_kg": vdss_obs,
            "log10_Kp_Acid_P2": round(l_acid, 3),
            "log10_Kp_Arg_P2": round(l_arg, 3),
            **niche,
            "Clinical_Note": note,
        })

    df_panel = pd.DataFrame(rows)
    df_panel.to_csv(OUT_DIR / "tki_cmgc_drug_partitioning_and_redesigns.csv", index=False)

    # 3. Head-to-Head Parent vs. Redesign / Clinical Benchmark Deltas
    pairs = [
        ("Imatinib", "Imatinib_M7_Morph"),
        ("Imatinib", "Nilotinib"),
        ("Gefitinib", "Erlotinib"),
        ("Osimertinib", "Osimertinib_M5_CF3"),
        ("Osimertinib", "Osimertinib_M7_Morph"),
        ("Sunitinib", "Sunitinib_M7_Morph"),
        ("Sunitinib", "Axitinib"),
        ("Crizotinib", "Crizotinib_M5_CF3"),
        ("Crizotinib", "Lorlatinib"),
        ("Vemurafenib", "Vemurafenib_M4_Fsp3"),
        ("Cirtuvivint_SM08502", "Cirtuvivint_M7_Morph"),
        ("Cirtuvivint_SM08502", "Lorecivivint"),
    ]
    idx = df_panel.set_index("Drug")
    deltas = []
    for a, b in pairs:
        ra, rb = idx.loc[a], idx.loc[b]
        deltas.append({
            "Ref_Drug": a,
            "Comp_Drug": b,
            "Q_Lyso_change": f"{ra['Q_Lyso_pH50']:+.1f} -> {rb['Q_Lyso_pH50']:+.1f}",
            "Lyso_Trap_Reduction_A_over_B": round(float(ra["Kp_Acid_Lyso"] / rb["Kp_Acid_Lyso"]), 2),
            "ABL1_CLK_Gain_B_over_A": round(float(rb["Kp_ABL1_CLK_Hub"] / ra["Kp_ABL1_CLK_Hub"]), 2),
            "Warburg_CMGC_Gain_B_over_A": round(float(rb["Kp_Warburg_CMGC"] / ra["Kp_Warburg_CMGC"]), 2),
            "CMGC_to_Lyso_Selectivity_Gain": round(float(rb["Target_to_Lyso_Ratio_CLK"] / ra["Target_to_Lyso_Ratio_CLK"]), 2),
            "QED_change": f"{ra['QED']:.2f} -> {rb['QED']:.2f}",
            "PAINS_Comp": rb["PAINS"],
        })
    df_deltas = pd.DataFrame(deltas)
    df_deltas.to_csv(OUT_DIR / "tki_cmgc_redesign_pair_deltas.csv", index=False)

    summary = {
        "lombardo_targeted_n": int(len(df_tki)),
        "lombardo_tki_kp_acid_spearman_rho": round(float(rho_acid), 4),
        "lombardo_tki_kp_acid_p": float(f"{p_acid:.3e}"),
        "lombardo_tki_clogp_spearman_rho": round(float(rho_clogp), 4),
        "lombardo_tki_clogp_p": float(f"{p_clogp:.3e}"),
        "median_vdss_targeted_cation_L_kg": round(float(all_cat["VDss_L_kg"].median()), 2),
        "median_vdss_targeted_neutral_L_kg": round(float(all_neu["VDss_L_kg"].median()), 2),
        "targeted_cation_vs_neutral_fold": round(float(all_cat["VDss_L_kg"].median() / all_neu["VDss_L_kg"].median()), 2),
        "mw_targeted_cat_vs_neu_p": float(f"{p_all:.4f}"),
        "pure_kinase_cat_median_L_kg": round(float(k_cat["VDss_L_kg"].median()), 2),
        "pure_kinase_neu_median_L_kg": round(float(k_neu["VDss_L_kg"].median()), 2),
        "pure_kinase_cat_vs_neu_fold": round(float(k_cat["VDss_L_kg"].median() / k_neu["VDss_L_kg"].median()), 2),
        "mw_pure_kinase_cat_vs_neu_p": float(f"{p_kn:.4f}"),
        "gefitinib_vs_erlotinib_vdss_fold": round(23.0 / 0.77, 1),
        "pains_clean_count": f"{int((df_panel['PAINS'] == 'Clean').sum())}/{len(df_panel)}",
    }
    (OUT_DIR / "module4B_summary.json").write_text(json.dumps(summary, indent=2))

    print("=== MODULE 4B COMPLETE ===")
    print(json.dumps(summary, indent=2))
    print("\n=== CURATED 30-COMPOUND TKI & CMGC PANEL ===")
    print(df_panel[["Drug", "Class", "Q_pH74", "Q_Lyso_pH50", "cLogP", "QED", "PAINS", "Kp_Acid_Lyso", "Kp_ABL1_CLK_Hub", "Kp_Warburg_CMGC", "Kp_EGFR_SRPK_Hub"]].to_string(index=False))
    print("\n=== PARENT VS REDESIGN DELTAS ===")
    print(df_deltas.to_string(index=False))


if __name__ == "__main__":
    main()
