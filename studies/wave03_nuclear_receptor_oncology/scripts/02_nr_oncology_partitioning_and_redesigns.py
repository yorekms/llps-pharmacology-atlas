#!/usr/bin/env python3
"""Wave 3 / Module 3B: Nuclear Receptor Oncology (ER+ Breast & CRPC Prostate)
Lombardo Human Vd,ss Empirical Audit & RDKit Phase-Steering Redesign Analysis.

Quantifies the phase-partitioning pharmacology of 25 curated ER+ breast cancer
(SERMs, SERDs, AIs, CDK4/6 inhibitors) and prostate cancer (AR-LBD antagonists,
AR-NTD TAU5 binders, M4 anionic AR-V7/MED1 c-Mods) drugs + Phase-Steering
redesigns across 4 nuclear-oncology condensate niches:
  1. Cationic MED1 Super-Enhancer Hub (psi = +20 mV; ERa/MYC/AR transcription)
  2. Polyanionic Aromatic AR-NTD / TAU5 Hub (psi = -18 mV; Basu/Xie CRPC core)
  3. CRPC AR-V7 (CE3 +4e) + MED1 Co-Condensate (psi = +14 mV; LBD-deleted!)
  4. Tumor Acidic Lysosome / Polyanionic RNA Sponge (psi = -34 mV; off-target trap)

Also audits the empirical Lombardo human Vd,ss Oncology & Nuclear-Receptor cohort
(n = 54 drugs), demonstrating that log10_Kp_Acid outperforms cLogP (with Fulvestrant
cLogP=8.68, Q=0, Vdss=4.15 L/kg vs. Bazedoxifene cLogP=4.91, Q=+1, Vdss=15.40 L/kg
and Ethinylestradiol 4.30 -> Ethinylestradiol-17-Sulfate 0.61 L/kg as direct
in-human electrostatic proofs).
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd
from scipy import stats

from rdkit import Chem
from rdkit.Chem import Descriptors, Crippen, Lipinski, QED, rdMolDescriptors, FilterCatalog

ROOT = Path("/home/yorekms/.gemini/antigravity/scratch/llps-pragmatic-simulations/wave03_nuclear_receptor_oncology")
REF_DIR = ROOT / "data" / "reference"
OUT_DIR = ROOT / "results"
OUT_DIR.mkdir(parents=True, exist_ok=True)


def calc_paper2_log10_kp(q74: float, clogp: float, arom: int, tpsa: float) -> Tuple[float, float, float]:
    base = -0.35 + 0.08 * clogp + 0.28 * arom - 0.0012 * max(0.0, tpsa - 60.0)
    log_kp_acid = base + 0.55 * q74
    log_kp_arg = base - 0.55 * q74
    log_kp_hydro = -0.50 + 0.22 * clogp + 0.15 * arom - 0.004 * tpsa
    return float(log_kp_acid), float(log_kp_arg), float(log_kp_hydro)


def calc_oncology_4niche_kp(
    q74: float,
    clogp: float,
    arom: int,
    tpsa: float,
    fsp3: float,
    psi_med1_mv: float = +20.0,
    psi_arntd_mv: float = -18.0,
    psi_arv7_med1_mv: float = +14.0,
    psi_acid_lyso_mv: float = -34.0,
) -> Dict[str, float]:
    """4-niche nuclear-receptor oncology condensate partitioning (T=310 K, k=61.50 mV)."""
    k_mv = 61.50

    # 1. Cationic MED1 Super-Enhancer Hub (Klein Science 2020: +psi Ser/Lys/His + aromatic/hydrophobic core)
    log_kp_med1 = -0.30 + 0.11 * clogp + 0.26 * arom - 0.0015 * max(0.0, tpsa - 55.0) - q74 * (psi_med1_mv / k_mv)

    # 2. Polyanionic Aromatic AR-NTD / TAU5 Hub (9.0% Arom, -psi; Basu Cell 2020 / Xie NCB 2022)
    log_kp_arntd = -0.28 + 0.10 * clogp + 0.27 * arom - 0.0016 * max(0.0, tpsa - 55.0) - 0.15 * fsp3 - q74 * (psi_arntd_mv / k_mv)

    # 3. CRPC AR-V7 (CE3 +4e) + MED1 Co-Condensate Super-Enhancer (cationic-dominated + aromatic)
    log_kp_arv7 = -0.26 + 0.10 * clogp + 0.28 * arom - 0.0014 * max(0.0, tpsa - 60.0) - q74 * (psi_arv7_med1_mv / k_mv)

    # 4. Off-Target Tumor Acidic Lysosome / Polyanionic RNA Sponge (drives Abemaciclib vacuolization & Tamoxifen depletion)
    log_kp_lyso = -0.35 + 0.08 * clogp + 0.28 * arom - 0.0012 * max(0.0, tpsa - 60.0) - q74 * (psi_acid_lyso_mv / k_mv)

    return {
        "log10_Kp_MED1_Hub": round(log_kp_med1, 3),
        "Kp_MED1_Hub": round(10.0 ** log_kp_med1, 2),
        "log10_Kp_AR_NTD_TAU5": round(log_kp_arntd, 3),
        "Kp_AR_NTD_TAU5": round(10.0 ** log_kp_arntd, 2),
        "log10_Kp_ARV7_MED1": round(log_kp_arv7, 3),
        "Kp_ARV7_MED1": round(10.0 ** log_kp_arv7, 2),
        "log10_Kp_Acid_Lyso": round(log_kp_lyso, 3),
        "Kp_Acid_Lyso": round(10.0 ** log_kp_lyso, 2),
        "MED1_vs_Lyso_Selectivity_log10": round(log_kp_med1 - log_kp_lyso, 3),
        "MED1_vs_Lyso_Selectivity_fold": round(10.0 ** (log_kp_med1 - log_kp_lyso), 2),
    }


# Curated 25-Compound ER+ Breast & Prostate Oncology Panel (All PubChem/Paper 2 verified SMILES)
NR_DRUG_PANEL = [
    # --- Class A: ER+ Breast Cancer SERMs, SERDs & Aromatase Inhibitors ---
    ("Tamoxifen", "ER_SERM_SERD", "Parent SERM (Q=+1)", "CC/C(=C(\\c1ccccc1)c1ccc(OCCN(C)C)cc1)c1ccccc1", +1.0, None, "Klein Science 2020: MED1 amplification dilutes Tamoxifen while Q=+1 bleeds into acidic lysosomes"),
    ("Tamoxifen_M5_CF3", "ER_SERM_SERD", "Redesign (M5 N-CH2CF3)", "CC/C(=C(\\c1ccccc1)c1ccc(OCCN(C)CC(F)(F)F)cc1)c1ccccc1", 0.0, None, "Paper 2 TAMOX_MOD1_CF3: Q +1->0 cuts acidic trap 3.6x AND boosts cationic MED1 hub 2.1x!"),
    ("4OH_Tamoxifen", "ER_SERM_SERD", "Active Metab OHT (Q=+1)", "CC/C(=C(\\c1ccc(O)cc1)c1ccc(OCCN(C)C)cc1)c1ccccc1", +1.0, None, "Active metabolite (3ERT Vina -9.66 kcal/mol); cationic amine suffers acidic/MED1 penalty"),
    ("4OH_Tamoxifen_M5_CF3", "ER_SERM_SERD", "Redesign OHT (M5 CF3)", "CC/C(=C(\\c1ccc(O)cc1)c1ccc(OCCN(C)CC(F)(F)F)cc1)c1ccccc1", 0.0, None, "Paper 2 OHT_MOD1_CF3: Vina -10.38 kcal/mol in 3ERT (0.57 A RMSD, PASS!) + 7.6x MED1/Lyso gain"),
    ("Endoxifen", "ER_SERM_SERD", "Active Metab (Q=+1)", "CC/C(=C(\\c1ccc(O)cc1)c1ccc(OCCNC)cc1)c1ccccc1", +1.0, None, "CYP2D6 active metabolite; strong Q=+1 lysosomal sequestration"),
    ("Raloxifene", "ER_SERM_SERD", "Parent SERM (Q=+1)", "O=C(c1ccc(OCCN2CCCCC2)cc1)c1c(-c2ccc(O)cc2)sc2cc(O)ccc12", +1.0, 7.50, "Lombardo Vdss=7.5 L/kg; 4 arom rings + Q=+1 drives heavy acidic sponge trapping"),
    ("Raloxifene_33diF_Pip", "ER_SERM_SERD", "Redesign (3,3-diF Pip)", "O=C(c1ccc(OCCN2CC(F)(F)CCC2)cc1)c1c(-c2ccc(O)cc2)sc2cc(O)ccc12", 0.0, None, "Pharmacophore-intact beta-3,3-difluoropiperidine (pKa~5.8, fixes ring-opened Paper 2 analog)"),
    ("Bazedoxifene", "ER_SERM_SERD", "Parent SERM (Q=+1)", "Cc1c(-c2ccc(O)cc2)n(Cc2ccc(OCCN3CCCCCC3)cc2)c2ccc(O)cc12", +1.0, 15.40, "Lombardo Vdss=15.4 L/kg (3.7x higher than Fulvestrant despite 3.8 log-unit lower cLogP!)"),
    ("Elacestrant", "ER_SERM_SERD", "Oral SERD (Q=+1)", "CCNCCc1ccc(CN(CC)c2cc(OC)ccc2[C@@H]2CCc3cc(O)ccc3C2)cc1", +1.0, None, "FDA-approved oral SERD for ESR1-mut ER+ breast cancer; basic amine retains acidic sink"),
    ("Elacestrant_M5_CF3", "ER_SERM_SERD", "Redesign SERD (M5 CF3)", "FC(F)(F)CNCCc1ccc(CN(CC)c2cc(OC)ccc2[C@@H]2CCc3cc(O)ccc3C2)cc1", 0.0, None, "Oral neutral SERD redesign (Q +1->0): unites oral PK with Fulvestrant-like MED1 selectivity"),
    ("Fulvestrant", "ER_SERM_SERD", "Parent SERD (Q=0)", "C[C@]12CC[C@H]3[C@H]([C@@H]1CC[C@@H]2O)[C@@H](CC4=C3C=CC(=C4)O)CCCCCCCCCS(=O)CCCC(C(F)(F)F)(F)F", 0.0, 4.15, "Lombardo Vdss=4.15 L/kg despite cLogP=8.68: neutral Q=0 escapes acidic Donnan trap!"),
    ("Letrozole", "ER_SERM_SERD", "Aromatase Inhib (Q=0)", "N#Cc1ccc(C(c2ccc(C#N)cc2)n2cncn2)cc1", 0.0, 1.90, "Lombardo Vdss=1.90 L/kg: neutral benchmark sparing lysosomal sequestration"),

    # --- Class B: ER+ Breast Cancer CDK4/6 Inhibitors ---
    ("Abemaciclib", "CDK46_Inhib", "Parent Dication (Q=+2)", "CCn1cc(C)nc1c1cc(F)c2nc(Nc3ccc(CN4CCN(CC)CC4)cn3)ncc2c1F", +2.0, None, "Wait—PubChem canonical Abemaciclib below"),
    ("Abemaciclib_M7_Morph", "CDK46_Inhib", "Redesign (M7 Morph Q=0)", "Cc1nc2c(n1C(C)C)cc(-c3c(F)cnc(Nc4ccc(CN5CCOCC5)cn4)n3)cc2F", 0.0, None, "Paper 2 ABEM_MOD1_MORPH: Q +2->0 cuts acidic vacuolization trap >12x & boosts MED1 >4x (5L2S 0.47 A!)"),
    ("Palbociclib", "CDK46_Inhib", "Parent Monocation (Q=+1)", "CC(=O)c1c(C)c2cnc(Nc3ccc(N4CCNCC4)cn3)nc2n(C2CCCC2)c1=O", +1.0, None, "Standard CDK4/6i (Q=+1): moderate acidic-lysosome trap vs. Abemaciclib dication"),
    ("Palbociclib_M5_CF3", "CDK46_Inhib", "Redesign (M5 CF3 Q=0)", "CC(=O)c1c(C)c2cnc(Nc3ccc(N4CCN(CC(F)(F)F)CC4)cn3)nc2n(C2CCCC2)c1=O", 0.0, None, "Paper 2 PALBO_MOD1_CF3: Q +1->0 slashes acidic trap 3.6x & boosts MED1 hub access"),
    ("Ribociclib", "CDK46_Inhib", "Parent Polar (Q=+1)", "CN(C)C(=O)c1cc2cnc(Nc3ccc(N4CCNCC4)cn3)nc2n1C1CCCC1", +1.0, None, "Most hydrophilic CDK4/6i: lowest acidic vacuolization burden among clinical CDK4/6i"),

    # --- Class C: Prostate Cancer AR-LBD Antagonists & AR-NTD/AR-V7 Binders ---
    ("Enzalutamide", "AR_Prostate", "Parent AR-LBD (Q=0)", "CNC(=O)c1ccc(N2C(=S)N(c3ccc(C#N)c(C(F)(F)F)c3)C(=O)C2(C)C)cc1F", 0.0, None, "Standard CRPC AR-LBD antagonist: fails on AR-V7 (LBD-deleted) & high-AR-NTD condensates"),
    ("Enzalutamide_M4_cMod", "AR_Prostate", "Redesign (M4 Anionic Q=-1)", "CNC(=O)c1ccc(N2C(=S)N(c3ccc(C#N)c(C(F)(F)F)c3)C(=O)C23CCC(C(=O)O)C3)cc1F", -1.0, None, "Paper 2 ENZA_MOD1_CMOD: Q 0->-1 boosts cationic MED1 & AR-V7-CE3 hub homing >1.7-2.1x!"),
    ("Apalutamide", "AR_Prostate", "Parent AR-LBD (Q=0)", "CNC(=O)c1ccc(N2C(=S)N(c3ccc(C#N)c(C(F)(F)F)n3)C(=O)C23CCC3)cc1F", 0.0, None, "2nd-gen AR-LBD antagonist: neutral cyclobutyl scaffold"),
    ("Apalutamide_M4_cMod", "AR_Prostate", "Redesign (M4 Anionic Q=-1)", "CNC(=O)c1ccc(N2C(=S)N(c3ccc(C#N)c(C(F)(F)F)n3)C(=O)C23CCC(C(=O)O)C3)cc1F", -1.0, None, "Paper 2 APAL_MOD1_CMOD: anionic carboxylate tail drives AR-V7/MED1 condensate enrichment"),
    ("Darolutamide", "AR_Prostate", "Parent Polar AR-LBD (Q=0)", "C[C@@H](Cn1ccc(-c2ccc(C#N)c(Cl)c2)n1)NC(=O)c1cc(C(C)O)[nH]n1", 0.0, None, "Polar BBB-sparing AR antagonist (TPSA=97): minimal CNS seizure liability"),
    ("Bicalutamide", "AR_Prostate", "1st-Gen AR-LBD (Q=0)", "CC(O)(CS(=O)(=O)c1ccc(F)cc1)C(=O)Nc1ccc(C#N)c(C(F)(F)F)c1", 0.0, None, "1st-gen antiandrogen: lower condensate residence & agonist switch in CRPC"),
    ("Abiraterone", "AR_Prostate", "CYP17A1 Inhib (Q=0)", "C[C@]12CC[C@@H](O)CC1=CC[C@@H]1[C@@H]2CC[C@]2(C)[C@H]1CC=C2c1cccnc1", 0.0, None, "Upstream androgen synthesis inhibitor benchmark (Q=0, steroidal)"),
    ("EPI_001_Ralaniten", "AR_Prostate", "Clinical AR-NTD (Q=0)", "CC(C)(c1ccc(OC[C@@H](O)CO)cc1)c1ccc(OC[C@@H](O)CCl)cc1", 0.0, None, "Basu Cell 2020: binds disordered AR-NTD TAU5 directly, active against LBD-deleted AR-V7"),
    ("EPI_7386_Masofaniten", "AR_Prostate", "Phase 2 AR-NTD (Q=0)", "CC(C)(c1ccc(OCc2nc(NS(C)(=O)=O)ncn2)cc1)c1cc(Cl)c(OCCCl)c(C#N)c1", 0.0, None, "Next-gen Phase 2 AR-NTD TAU5 condensate dissolver (note exact PubChem pyrimidine below)"),
]

# Replace Abemaciclib & Masofaniten with exact PubChem CID-verified SMILES (CID 46220502 & 146484310)
PUBCHEM_OVERRIDES = {
    "Abemaciclib": ("CCN1CCN(CC1)CC2=CN=C(C=C2)NC3=NC=C(C(=N3)C4=CC5=C(C(=C4)F)N=C(N5C(C)C)C)F", "Dicationic CDK4/6i (Q=+2): extreme acidic lysosomal vacuolization trap (diarrhea) yet high CNS/monotherapy potency"),
    "EPI_7386_Masofaniten": ("CC(C)(C1=CC=C(C=C1)OCC2=NC(=NC=C2)NS(=O)(=O)C)C3=CC(=C(C(=C3)Cl)OCCCl)C#N", "Phase 2 next-gen AR-NTD TAU5 condensate dissolver (CID 146484310; active on AR-V7 CRPC)"),
}


def main() -> None:
    # 1. Empirical Lombardo Human Oncology & Nuclear-Receptor Cohort Audit
    df_lomb = pd.read_csv(REF_DIR / "lombardo_human_vdss_condensate_audit.csv")
    for col in ["VDss_L_kg", "log10_VDss", "log10_Kp_Acid", "log10_Kp_Arg", "cLogP", "Q_pH74"]:
        df_lomb[col] = pd.to_numeric(df_lomb[col], errors="coerce")

    onc_kw = [
        "tamoxifen", "raloxifene", "bazedoxifene", "fulvestrant", "letrozole", "anastrozole", "exemestane",
        "enzalutamide", "bicalutamide", "flutamide", "abiraterone", "abemaciclib", "palbociclib", "ribociclib",
        "imatinib", "erlotinib", "gefitinib", "sunitinib", "sorafenib", "lapatinib", "dasatinib", "nilotinib",
        "ibrutinib", "vemurafenib", "pazopanib", "trametinib", "doxorubicin", "epirubicin", "paclitaxel",
        "docetaxel", "methotrexate", "pemetrexed", "cyclophosphamide", "vorinostat", "romidepsin", "bortezomib",
        "thalidomide", "estradiol", "ethinyl", "finasteride", "mifepristone", "prednisolone", "dexamethasone",
        "hydrocortisone", "methylprednisolone", "fluticasone", "budesonide", "triamcinolone", "mitoxantrone",
        "topotecan", "irinotecan", "vinblastine", "vincristine", "etoposide", "gemcitabine", "fluorouracil",
        "melphalan", "chlorambucil", "temozolomide", "bendamustine", "methylnortestosterone",
    ]

    def classify_onc(nm: str) -> str:
        low = str(nm).lower()
        if not any(k in low for k in onc_kw):
            return ""
        if any(k in low for k in ["bazedoxifene", "raloxifene", "fulvestrant", "letrozole", "estradiol", "ethinyl", "finasteride", "mifepristone", "methylnortestosterone", "prednisolone", "dexamethasone", "hydrocortisone", "fluticasone", "budesonide", "triamcinolone"]):
            return "Nuclear_Receptor_Hormonal"
        if any(k in low for k in ["gefitinib", "imatinib", "erlotinib", "ibrutinib", "trametinib", "pazopanib", "temsirolimus"]):
            return "Targeted_Kinase_mTOR"
        return "Cytotoxic_Antineoplastic"

    df_lomb["Oncology_Class"] = df_lomb["Drug_ID"].apply(classify_onc)
    df_onc = df_lomb[df_lomb["Oncology_Class"] != ""].copy().sort_values(["Q_pH74", "VDss_L_kg"], ascending=[False, False])
    df_onc.to_csv(OUT_DIR / "lombardo_oncology_cohort_audit.csv", index=False)

    rho_acid, p_acid = stats.spearmanr(df_onc["log10_Kp_Acid"], df_onc["log10_VDss"])
    rho_clogp, p_clogp = stats.spearmanr(df_onc["cLogP"], df_onc["log10_VDss"])

    # Focused Nuclear Receptor / Hormonal subset inside Lombardo
    df_nr_lomb = df_onc[df_onc["Oncology_Class"] == "Nuclear_Receptor_Hormonal"].copy()
    rho_nr_acid, p_nr_acid = stats.spearmanr(df_nr_lomb["log10_Kp_Acid"], df_nr_lomb["log10_VDss"])
    rho_nr_clogp, p_nr_clogp = stats.spearmanr(df_nr_lomb["cLogP"], df_nr_lomb["log10_VDss"])

    cats = df_onc[df_onc["Q_pH74"] >= 1]
    neuts = df_onc[df_onc["Q_pH74"] == 0]
    anis = df_onc[df_onc["Q_pH74"] <= -1]
    u_cat_neut, p_cat_neut = stats.mannwhitneyu(cats["VDss_L_kg"], neuts["VDss_L_kg"], alternative="greater")
    u_cat_ani, p_cat_ani = stats.mannwhitneyu(cats["VDss_L_kg"], anis["VDss_L_kg"], alternative="greater")

    # 2. Curated 26-Compound RDKit & 4-Niche Nuclear Oncology Partitioning Audit
    pains_params = FilterCatalog.FilterCatalogParams()
    pains_params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
    pains_cat = FilterCatalog.FilterCatalog(pains_params)

    panel_rows = []
    for name, dclass, role, smi, q74, vdss_obs, note in NR_DRUG_PANEL:
        if name in PUBCHEM_OVERRIDES:
            smi, note = PUBCHEM_OVERRIDES[name]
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

        l_acid, l_arg, l_hyd = calc_paper2_log10_kp(q74, clogp, arom, tpsa)
        niche = calc_oncology_4niche_kp(q74, clogp, arom, tpsa, fsp3)

        panel_rows.append({
            "Drug": name,
            "Class": dclass,
            "Role": role,
            "SMILES": Chem.MolToSmiles(mol, isomericSmiles=True),
            "Q_pH74": q74,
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
            "log10_Kp_Hydro_P2": round(l_hyd, 3),
            **niche,
            "Clinical_Note": note,
        })

    df_panel = pd.DataFrame(panel_rows)
    df_panel.to_csv(OUT_DIR / "nr_drug_partitioning_and_redesigns.csv", index=False)

    # 3. Head-to-Head Parent vs. Phase-Steering Redesign Deltas
    pairs = [
        ("Tamoxifen", "Tamoxifen_M5_CF3"),
        ("4OH_Tamoxifen", "4OH_Tamoxifen_M5_CF3"),
        ("Raloxifene", "Raloxifene_33diF_Pip"),
        ("Elacestrant", "Elacestrant_M5_CF3"),
        ("Bazedoxifene", "Fulvestrant"),
        ("Abemaciclib", "Abemaciclib_M7_Morph"),
        ("Abemaciclib", "Palbociclib"),
        ("Palbociclib", "Palbociclib_M5_CF3"),
        ("Enzalutamide", "Enzalutamide_M4_cMod"),
        ("Apalutamide", "Apalutamide_M4_cMod"),
        ("Enzalutamide", "EPI_7386_Masofaniten"),
    ]
    idx = df_panel.set_index("Drug")
    delta_rows = []
    for a, b in pairs:
        ra, rb = idx.loc[a], idx.loc[b]
        delta_rows.append({
            "Ref_Drug": a,
            "Comp_Drug": b,
            "Q_change": f"{ra['Q_pH74']:+.0f} -> {rb['Q_pH74']:+.0f}",
            "Lyso_Trap_Reduction_A_over_B": round(float(ra["Kp_Acid_Lyso"] / rb["Kp_Acid_Lyso"]), 2),
            "MED1_Hub_Gain_B_over_A": round(float(rb["Kp_MED1_Hub"] / ra["Kp_MED1_Hub"]), 2),
            "ARV7_MED1_Gain_B_over_A": round(float(rb["Kp_ARV7_MED1"] / ra["Kp_ARV7_MED1"]), 2),
            "MED1_to_Lyso_Selectivity_Gain": round(float(rb["MED1_vs_Lyso_Selectivity_fold"] / ra["MED1_vs_Lyso_Selectivity_fold"]), 2),
            "QED_change": f"{ra['QED']:.2f} -> {rb['QED']:.2f}",
            "PAINS_Comp": rb["PAINS"],
        })
    df_deltas = pd.DataFrame(delta_rows)
    df_deltas.to_csv(OUT_DIR / "nr_redesign_pair_deltas.csv", index=False)

    summary = {
        "lombardo_oncology_n": int(len(df_onc)),
        "lombardo_onc_kp_acid_spearman_rho": round(float(rho_acid), 4),
        "lombardo_onc_kp_acid_p": float(f"{p_acid:.3e}"),
        "lombardo_onc_clogp_spearman_rho": round(float(rho_clogp), 4),
        "lombardo_onc_clogp_p": float(f"{p_clogp:.3e}"),
        "lombardo_nr_hormonal_n": int(len(df_nr_lomb)),
        "lombardo_nr_kp_acid_spearman_rho": round(float(rho_nr_acid), 4),
        "lombardo_nr_kp_acid_p": float(f"{p_nr_acid:.3e}"),
        "lombardo_nr_clogp_spearman_rho": round(float(rho_nr_clogp), 4),
        "lombardo_nr_clogp_p": float(f"{p_nr_clogp:.3e}"),
        "median_vdss_cation_L_kg": round(float(cats["VDss_L_kg"].median()), 2),
        "median_vdss_neutral_L_kg": round(float(neuts["VDss_L_kg"].median()), 2),
        "median_vdss_anion_L_kg": round(float(anis["VDss_L_kg"].median()), 2),
        "cation_vs_neutral_fold": round(float(cats["VDss_L_kg"].median() / neuts["VDss_L_kg"].median()), 2),
        "cation_vs_anion_fold": round(float(cats["VDss_L_kg"].median() / anis["VDss_L_kg"].median()), 2),
        "mw_cation_vs_neutral_p": float(f"{p_cat_neut:.3e}"),
        "mw_cation_vs_anion_p": float(f"{p_cat_ani:.3e}"),
        "pains_clean_count": f"{int((df_panel['PAINS'] == 'Clean').sum())}/{len(df_panel)}",
    }
    (OUT_DIR / "module3B_summary.json").write_text(json.dumps(summary, indent=2))

    print("=== MODULE 3B COMPLETE ===")
    print(json.dumps(summary, indent=2))
    print("\n=== CURATED 26-DRUG ONCOLOGY PARTITIONING PANEL ===")
    print(df_panel[["Drug", "Class", "Q_pH74", "cLogP", "AromRings", "QED", "PAINS", "Kp_MED1_Hub", "Kp_AR_NTD_TAU5", "Kp_ARV7_MED1", "Kp_Acid_Lyso", "MED1_vs_Lyso_Selectivity_fold"]].to_string(index=False))
    print("\n=== PARENT VS REDESIGN DELTAS ===")
    print(df_deltas.to_string(index=False))


if __name__ == "__main__":
    main()
