#!/usr/bin/env python3
"""Wave 2 / Module 2B: Cardiovascular & Metabolic Blockbusters (ARBs vs. Beta-Blockers
& Statins) — Lombardo Human Vd,ss Validation, Dual-Niche Cardiac Dyad Partitioning,
and Phase-Steering Redesign Audit (RDKit).

Quantifies the mirror-image electrostatic pharmacology across the largest chronic
patient population worldwide (>500M patients):
  1. Anionic ARBs (Q=-1/-2) & Statins (Q=-1): Low whole-body acidic Vd,ss yet
     25-295x enrichment into cationic Arg-rich PDE4D / vascular / muscle hubs
     (with 6-ring Telmisartan as the unique high-Vdss nuclear/PPARg outlier).
  2. Cationic Beta-Blockers (Q=+1): 5-10x higher whole-body Vd,ss via acidic
     compartment trapping, excluded from cationic PDE4D, yet enriching in
     polyanionic AKAP5 (AKAP79) & hyperphosphorylated HF dyad niches — creating
     complementary dual-niche GDMT synergy (ARB + Carvedilol/Beta-Blocker).
  3. Statin Pleiotropy & Myopathy Gradient: Aromatic ring & cLogP staircase
     (Atorvastatin 4 rings > Pitavastatin/Fluvastatin 3 > Rosuvastatin 2 >
     Pravastatin 0 rings) + Paper 2 M4 Fsp3 ring-trim redesigns.
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd
from scipy import stats

from rdkit import Chem
from rdkit.Chem import Descriptors, Crippen, Lipinski, QED, rdMolDescriptors, FilterCatalog

ROOT = Path("/home/yorekms/.gemini/antigravity/scratch/llps-pragmatic-simulations/wave02_cv_arb_bb_statin")
REF_DIR = ROOT / "data" / "reference"
OUT_DIR = ROOT / "results"
OUT_DIR.mkdir(parents=True, exist_ok=True)


def calc_paper2_log10_kp(q74: float, clogp: float, arom: int, tpsa: float) -> Tuple[float, float, float]:
    base = -0.35 + 0.08 * clogp + 0.28 * arom - 0.0012 * max(0.0, tpsa - 60.0)
    log_kp_acid = base + 0.55 * q74
    log_kp_arg = base - 0.55 * q74
    log_kp_hydro = -0.50 + 0.22 * clogp + 0.15 * arom - 0.004 * tpsa
    return float(log_kp_acid), float(log_kp_arg), float(log_kp_hydro)


def calc_cardiac_muscle_kp(
    q74: float,
    clogp: float,
    arom: int,
    tpsa: float,
    fsp3: float,
    psi_pde4d_mv: float = +22.0,
    psi_akap5_mv: float = -18.0,
    psi_hf_dyad_mv: float = -24.0,
    psi_muscle_arg_mv: float = +18.0,
) -> Dict[str, float]:
    """4-niche cardiovascular & skeletal-muscle condensate partitioning (T=310 K)."""
    k_mv = 61.50  # 2.303 RT / F

    # 1. Cationic Arg-rich PDE4D / Vascular Signalosome Hub (psi > 0, Arg-rich + aromatic)
    log_kp_pde4d = -0.32 + 0.09 * clogp + 0.29 * arom - 0.0012 * max(0.0, tpsa - 60.0) - q74 * (psi_pde4d_mv / k_mv)

    # 2. Polyanionic AKAP5 (AKAP79) Cardiac Dyad Brush (psi < 0, Lys-brush / polar-acidic)
    log_kp_akap5 = -0.38 + 0.07 * clogp + 0.18 * arom - 0.0015 * max(0.0, tpsa - 55.0) - q74 * (psi_akap5_mv / k_mv)

    # 3. Failing-Heart Hyperphosphorylated CaV1.2/RyR2 Dyad Niche (stronger -psi, aromatic/hydrophobic)
    log_kp_hf_dyad = -0.30 + 0.10 * clogp + 0.24 * arom - 0.0015 * max(0.0, tpsa - 50.0) - q74 * (psi_hf_dyad_mv / k_mv)

    # 4. Skeletal Muscle Off-Target Arg-Rich / Mitochondrial / HMGCR-IDR Sink (drives statin myopathy!)
    #    Penalized by high TPSA (e.g. Pravastatin/Rosuvastatin) and high Fsp3; amplified by flat aromatics + lipophilicity + anionicity
    log_kp_muscle = -0.36 + 0.14 * clogp + 0.26 * arom - 0.0035 * max(0.0, tpsa - 75.0) - 0.35 * fsp3 - q74 * (psi_muscle_arg_mv / k_mv)

    return {
        "log10_Kp_PDE4D_Hub": round(log_kp_pde4d, 3),
        "Kp_PDE4D_Hub": round(10.0 ** log_kp_pde4d, 2),
        "log10_Kp_AKAP5_Brush": round(log_kp_akap5, 3),
        "Kp_AKAP5_Brush": round(10.0 ** log_kp_akap5, 2),
        "log10_Kp_HF_Dyad": round(log_kp_hf_dyad, 3),
        "Kp_HF_Dyad": round(10.0 ** log_kp_hf_dyad, 2),
        "log10_Kp_Muscle_Sink": round(log_kp_muscle, 3),
        "Kp_Muscle_Sink": round(10.0 ** log_kp_muscle, 2),
        "Dyad_Polarity_Preference_log10": round(log_kp_pde4d - log_kp_akap5, 3),
    }


# Curated Cardiovascular (ARBs vs. Beta-Blockers) & Statin Panel + Paper 2 M3/M4/M5 Redesigns
CV_DRUG_PANEL = [
    # --- Class 3A: ARBs (Anionic c-Mod / PDE4D Hub Enrichers) ---
    ("Candesartan", "ARB", "Parent (Q=-2)", "CCOc1nc2cccc(C(=O)O)c2n1Cc1ccc(-c2ccccc2-c2nnn[nH]2)cc1", -2.0, 0.13, "Q=-2, 5 arom rings: extreme PDE4D/Arg-hub enrichment + CNS stroke/migraine benefit"),
    ("Candesartan_M3_NonMet", "ARB", "Redesign (M3 Non-Metal)", "CCOc1nc2cccc(C(=O)O)c2n1Cc1ccc(-c2cccc(C(=O)O)c2)cc1", -2.0, None, "Tetrazole->meta-carboxylate: trims ring count 5->4, eliminates Mg802 chelation"),
    ("Telmisartan", "ARB", "Parent (Q=-1, 6-Ring)", "CCCc1nc2c(C)cc(-c3nc4ccccc4n3C)cc2n1Cc1ccc(-c2ccccc2C(=O)O)cc1", -1.0, 5.30, "Unique 6-ring ARB: Lombardo Vdss=5.3 L/kg + extreme PPARg/nuclear pleiotropy"),
    ("Olmesartan", "ARB", "Parent (Q=-2)", "CCCc1nc(C(C)(C)O)c(C(=O)O)n1Cc1ccc(-c2ccccc2-c2nnn[nH]2)cc1", -2.0, 0.25, "Q=-2 dianion: direct intracellular cAMP & TNF-a suppression beyond BP"),
    ("Valsartan", "ARB", "Parent (Q=-2, GDMT)", "CCCCC(=O)N(Cc1ccc(-c2ccccc2-c2nnn[nH]2)cc1)[C@@H](C(=O)O)C(C)C", -2.0, 0.22, "HF GDMT cornerstone (Entresto/valsartan): low Vdss=0.22 L/kg, high Arg-hub selectivity"),
    ("Losartan", "ARB", "Parent Prodrug (Q=-1)", "CCCCc1nc(Cl)c(CO)n1Cc1ccc(-c2ccccc2-c2nnn[nH]2)cc1", -1.0, 0.37, "Parent Q=-1 (Vdss=0.37 L/kg): oxidized by CYP2C9 to dianionic EXP3174"),
    ("EXP3174_Losartan_Metab", "ARB", "Active Metabolite (Q=-2)", "CCCCc1nc(Cl)c(C(=O)O)n1Cc1ccc(-c2ccccc2-c2nnn[nH]2)cc1", -2.0, 0.17, "IN-HUMAN METABOLIC SWITCH: -CH2OH -> -COO- flips Q -1->-2, jumping Arg-hub Kp >3.5x!"),
    ("Irbesartan", "ARB", "Parent (Q=-1)", "CCCCC1=NC2(CCCC2)C(=O)N1Cc1ccc(-c2ccccc2-c2nnn[nH]2)cc1", -1.0, 0.94, "Paper 2 benchmark: docks PDE4D 3G4G (-11.3 kcal/mol) + AT1R-independent neuro/renal protection"),
    ("Irbesartan_M3_NonMet", "ARB", "Redesign (M3 Non-Metal)", "CCCCC1=NC2(CCCC2)C(=O)N1Cc1ccc(-c2cccc(C(=O)O)c2)cc1", -1.0, None, "Paper 2 IRBE_MOD1_NONMET: lifts off Mg802 (4.68 A), improves QED 0.56->0.70"),

    # --- Class 3B: Beta-Blockers (Cationic AKAP5 / Acidic Dyad Complement) ---
    ("Carvedilol", "BetaBlocker", "Parent (4-Ring GDMT)", "COc1ccccc1OCCNCC(O)COc1cccc2[nH]c3ccccc3c12", +1.0, 1.30, "Unique HF GDMT beta-blocker: 4 rings + Q=+1 hits acidic AKAP5/HF dyad & antioxidative remodeling"),
    ("Carvedilol_M5_CF3", "BetaBlocker", "Redesign (M5 N-CH2CF3)", "COc1ccccc1OCCN(CC(F)(F)F)CC(O)COc1cccc2[nH]c3ccccc3c12", 0.0, None, "Paper 2 M5: neutralizes Q +1->0, cuts acidic-sponge trapping while keeping carbazole"),
    ("Nebivolol", "BetaBlocker", "Parent (High-Vdss BB)", "Oc1ccc2c(c1)O[C@H](C(O)CNC(O)[C@@H]1CCc3cc(F)ccc3O1)CC2", +1.0, 11.0, "Lombardo Vdss=11.0 L/kg: high acidic/endothelial retention + NO-mediated vasodilation"),
    ("Propranolol", "BetaBlocker", "Parent (Lipophilic BB)", "CC(C)NCC(O)COc1cccc2ccccc12", +1.0, 3.10, "Lombardo Vdss=3.1 L/kg: CNS/membrane-stabilizing side effects vs. Atenolol"),
    ("Metoprolol", "BetaBlocker", "Parent (Standard BB)", "COCCc1ccc(OCC(O)CNC(C)C)cc1", +1.0, 3.10, "Lombardo Vdss=3.1 L/kg: 1 arom ring, repelled from PDE4D, pure beta1R blockade"),
    ("Atenolol", "BetaBlocker", "Parent (Hydrophilic BB)", "CC(C)NCC(O)COc1ccc(CC(N)=O)cc1", +1.0, 0.95, "Lombardo Vdss=0.95 L/kg: poor stroke reduction vs. ARBs in LIFE trial (Losartan vs Atenolol!)"),
    ("Sotalol", "BetaBlocker", "Parent (Pro-Arrhythmic)", "CC(C)NCC(O)c1ccc(NS(C)(=O)=O)cc1", +1.0, 1.30, "Class III hERG/torsades liability; zero PDE4D hub enrichment"),

    # --- Class 4: Statins (Lipophilic Pleiotropy/Myopathy vs. Hydrophilic Sparing) ---
    ("Atorvastatin", "Statin", "Parent (4-Ring Lipophilic)", "CC(C)c1c(C(=O)Nc2ccccc2)c(-c2ccccc2)c(-c2ccc(F)cc2)n1CC[C@@H](O)C[C@@H](O)CC(=O)O", -1.0, 5.40, "4 arom rings, cLogP 6.3: strong eNOS/anti-inflammatory pleiotropy + high muscle myopathy"),
    ("Atorvastatin_M4_Fsp3", "Statin", "Redesign (M4 Fsp3 Trim)", "CC(C)c1c(C(=O)NC2CCCCC2)c(-c2ccccc2)c(-c2ccc(F)cc2)n1CC[C@@H](O)C[C@@H](O)CC(=O)O", -1.0, None, "Paper 2 ATOR_MOD1_FSP3: anilide->cyclohexyl trims arom 4->3 & boosts Fsp3 to cut muscle sink!"),
    ("Atorvastatin_M4_Polar", "Statin", "Redesign (M4 +Sulfonamide)", "CC(C)c1c(C(=O)NC2CCCCC2)c(-c2ccc(S(N)(=O)=O)cc2)c(-c2ccc(F)cc2)n1CC[C@@H](O)C[C@@H](O)CC(=O)O", -1.0, None, "Rosuvastatin-inspired polar sulfonamide + M4 cyclohexyl: slashes muscle sink while keeping HMGCR core"),
    ("Fluvastatin", "Statin", "Parent (3-Ring Lipophilic)", "CC(C)n1c(/C=C/[C@@H](O)C[C@@H](O)CC(=O)O)c(-c2ccc(F)cc2)c2ccccc21", -1.0, 0.42, "3 arom rings: high intracellular/muscle accumulation & non-lipid antiproliferative effects"),
    ("Fluvastatin_M4_Fsp3", "Statin", "Redesign (M4 Fsp3 Trim)", "CC(C)n1c(/C=C/[C@@H](O)C[C@@H](O)CC(=O)O)c(C2CCC(F)CC2)c2ccccc21", -1.0, None, "Paper 2 M4: fluorophenyl->fluorocyclohexyl cuts off-target Arg/muscle partitioning"),
    ("Pitavastatin", "Statin", "Parent (3-Ring Lipophilic)", "O=C(O)C[C@H](O)C[C@H](O)/C=C/c1c(C2CC2)nc2ccccc2c1-c1ccc(F)cc1", -1.0, 0.90, "3 arom rings: high c-Mod enrichment, eNOS pleiotropy"),
    ("Pitavastatin_M4_Fsp3", "Statin", "Redesign (M4 Fsp3 Trim)", "O=C(O)C[C@H](O)C[C@H](O)/C=C/c1c(C2CC2)nc2ccccc2c1C1CCC(F)CC1", -1.0, None, "Paper 2 M4 cyclohexyl trim"),
    ("Simvastatin_Lactone", "Statin", "Parent Prodrug (Q=0)", "CCC(C)(C)C(=O)O[C@H]1C[C@@H](C)C=C2C=C[C@H](C)[C@H](CC[C@@H]3C[C@@H](O)CC(=O)O3)[C@@H]21", 0.0, 1.50, "Neutral lipophilic lactone prodrug: highest clinical myopathy rate via membrane/SR accumulation"),
    ("Simvastatin_Acid", "Statin", "Active Open Acid (Q=-1)", "CCC(C)(C)C(=O)O[C@H]1C[C@@H](C)C=C2C=C[C@H](C)[C@H](CC[C@@H](O)C[C@@H](O)CC(=O)O)[C@@H]21", -1.0, 0.85, "Active hydroxy-acid form (0 arom rings, aliphatic decalin)"),
    ("Rosuvastatin", "Statin", "Parent (2-Ring Polar)", "CC(C)c1nc(N(C)S(C)(=O)=O)nc(-c2ccc(F)cc2)c1/C=C/[C@@H](O)C[C@@H](O)CC(=O)O", -1.0, 1.70, "2 arom rings + polar sulfonamide (TPSA=141): lower myopathy than Atorvastatin/Simvastatin + strong CRP drop"),
    ("Pravastatin", "Statin", "Parent (0-Ring Hydrophilic)", "CC[C@H](C)C(=O)O[C@H]1C[C@H](O)C=C2C=C[C@H](C)[C@H](CC[C@@H](O)C[C@@H](O)CC(=O)O)[C@@H]21", -1.0, 0.46, "0 arom rings, TPSA=124: lowest clinical myopathy & minimal off-target pleiotropy"),
]


def main() -> None:
    # 1. Empirical Lombardo CV/Statin cohort statistical audit
    df_lomb = pd.read_csv(REF_DIR / "lombardo_human_vdss_condensate_audit.csv")
    df_lomb["VDss_L_kg"] = pd.to_numeric(df_lomb["VDss_L_kg"], errors="coerce")
    df_lomb["log10_VDss"] = pd.to_numeric(df_lomb["log10_VDss"], errors="coerce")
    df_lomb["log10_Kp_Acid"] = pd.to_numeric(df_lomb["log10_Kp_Acid"], errors="coerce")
    df_lomb["log10_Kp_Arg"] = pd.to_numeric(df_lomb["log10_Kp_Arg"], errors="coerce")
    df_lomb["cLogP"] = pd.to_numeric(df_lomb["cLogP"], errors="coerce")
    df_lomb["Q_pH74"] = pd.to_numeric(df_lomb["Q_pH74"], errors="coerce")

    arb_names = {"losartan", "valsartan", "irbesartan", "candesartan", "olmesartan", "telmisartan", "eprosartan", "azilsartan"}
    bb_names = {"carvedilol", "propranolol", "metoprolol", "atenolol", "sotalol", "bisoprolol", "nebivolol", "nadolol", "timolol", "pindolol", "labetalol", "esmolol", "betaxolol", "acebutolol", "alprenolol", "oxprenolol"}
    statin_names = {"atorvastatin", "rosuvastatin", "pravastatin", "simvastatin", "fluvastatin", "pitavastatin", "lovastatin (acid)", "cerivastatin"}
    other_cv = {"amlodipine", "nifedipine", "verapamil", "diltiazem", "lisinopril", "enalaprilat", "captopril", "furosemide", "digoxin", "amiodarone"}

    def classify_cv(nm: str) -> str:
        low = nm.lower()
        if low in arb_names:
            return "ARB"
        if low in bb_names:
            return "BetaBlocker"
        if low in statin_names:
            return "Statin"
        if low in other_cv:
            return "Other_CV"
        return ""

    df_lomb["CV_Class"] = df_lomb["Drug_ID"].apply(classify_cv)
    df_cv = df_lomb[df_lomb["CV_Class"] != ""].copy().sort_values(["CV_Class", "VDss_L_kg"], ascending=[True, False])
    df_cv.to_csv(OUT_DIR / "lombardo_cv_statin_cohort_audit.csv", index=False)

    rho_cv_acid, p_cv_acid = stats.spearmanr(df_cv["log10_Kp_Acid"], df_cv["log10_VDss"])
    rho_cv_clogp, p_cv_clogp = stats.spearmanr(df_cv["cLogP"], df_cv["log10_VDss"])

    # Mann-Whitney U test: Beta-Blockers vs ARBs on empirical Vd,ss AND on predicted log10_Kp_Arg
    arbs = df_cv[df_cv["CV_Class"] == "ARB"]
    bbs = df_cv[df_cv["CV_Class"] == "BetaBlocker"]
    statins = df_cv[df_cv["CV_Class"] == "Statin"]
    u_vdss, p_vdss = stats.mannwhitneyu(bbs["VDss_L_kg"], arbs["VDss_L_kg"], alternative="greater")
    u_arg, p_arg = stats.mannwhitneyu(arbs["log10_Kp_Arg"], bbs["log10_Kp_Arg"], alternative="greater")

    # 2. RDKit characterization & 4-niche cardiac/muscle partitioning for curated CV + Redesign panel
    pains_params = FilterCatalog.FilterCatalogParams()
    pains_params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
    pains_cat = FilterCatalog.FilterCatalog(pains_params)

    panel_rows = []
    for name, dclass, role, smi, q74, vdss_obs, note in CV_DRUG_PANEL:
        mol = Chem.MolFromSmiles(smi)
        assert mol is not None, f"Invalid SMILES for {name}: {smi}"
        mw = Descriptors.MolWt(mol)
        clogp = Crippen.MolLogP(mol)
        tpsa = rdMolDescriptors.CalcTPSA(mol)
        hbd = Lipinski.NumHDonors(mol)
        hba = Lipinski.NumHAcceptors(mol)
        arom = rdMolDescriptors.CalcNumAromaticRings(mol)
        rotb = rdMolDescriptors.CalcNumRotatableBonds(mol)
        fsp3 = rdMolDescriptors.CalcFractionCSP3(mol)
        qed_val = QED.qed(mol)
        pains_hit = pains_cat.HasMatch(mol)
        p2_acid, p2_arg, p2_hydro = calc_paper2_log10_kp(q74, clogp, arom, tpsa)
        cm = calc_cardiac_muscle_kp(q74, clogp, arom, tpsa, fsp3)

        panel_rows.append({
            "Drug": name,
            "Class": dclass,
            "Role": role,
            "SMILES": Chem.MolToSmiles(mol, canonical=True),
            "Q_pH74": q74,
            "MW": round(mw, 1),
            "cLogP": round(clogp, 2),
            "TPSA": round(tpsa, 1),
            "HBD": hbd,
            "HBA": hba,
            "AromRings": arom,
            "RotBonds": rotb,
            "Fsp3": round(fsp3, 3),
            "QED": round(qed_val, 3),
            "PAINS": "ALERT" if pains_hit else "Clean",
            "VDss_obs_L_kg": vdss_obs if vdss_obs is not None else np.nan,
            "log10_Kp_Acid_P2": round(p2_acid, 3),
            "log10_Kp_Arg_P2": round(p2_arg, 3),
            **cm,
            "Clinical_Note": note,
        })

    df_panel = pd.DataFrame(panel_rows)
    df_panel.to_csv(OUT_DIR / "cv_drug_partitioning_and_redesigns.csv", index=False)

    # Redesign / clinical pair deltas
    pairs = [
        ("Losartan", "EXP3174_Losartan_Metab"),
        ("Irbesartan", "Irbesartan_M3_NonMet"),
        ("Candesartan", "Candesartan_M3_NonMet"),
        ("Carvedilol", "Carvedilol_M5_CF3"),
        ("Atorvastatin", "Atorvastatin_M4_Fsp3"),
        ("Atorvastatin", "Atorvastatin_M4_Polar"),
        ("Fluvastatin", "Fluvastatin_M4_Fsp3"),
        ("Pitavastatin", "Pitavastatin_M4_Fsp3"),
        ("Atorvastatin", "Pravastatin"),
        ("Candesartan", "Atenolol"),
    ]
    idx = df_panel.set_index("Drug")
    pair_rows = []
    for a, b in pairs:
        pa, pb = idx.loc[a], idx.loc[b]
        pair_rows.append({
            "Ref_Drug": a,
            "Comp_Drug": b,
            "Q_change": f"{pa['Q_pH74']:+.0f} -> {pb['Q_pH74']:+.0f}",
            "Arom_change": f"{int(pa['AromRings'])} -> {int(pb['AromRings'])}",
            "Fsp3_change": f"{pa['Fsp3']:.2f} -> {pb['Fsp3']:.2f}",
            "Kp_PDE4D_ratio_B_over_A": round(float(pb["Kp_PDE4D_Hub"] / pa["Kp_PDE4D_Hub"]), 2),
            "Kp_AKAP5_ratio_B_over_A": round(float(pb["Kp_AKAP5_Brush"] / pa["Kp_AKAP5_Brush"]), 2),
            "Kp_Muscle_Sink_reduction_A_over_B": round(float(pa["Kp_Muscle_Sink"] / pb["Kp_Muscle_Sink"]), 2),
            "QED_change": f"{pa['QED']:.2f} -> {pb['QED']:.2f}",
        })
    pd.DataFrame(pair_rows).to_csv(OUT_DIR / "cv_redesign_pair_deltas.csv", index=False)

    summary = {
        "lombardo_cv_n": int(len(df_cv)),
        "lombardo_cv_spearman_logKpAcid_vs_logVDss": {"rho": round(float(rho_cv_acid), 4), "p": float(p_cv_acid)},
        "lombardo_cv_spearman_cLogP_vs_logVDss": {"rho": round(float(rho_cv_clogp), 4), "p": float(p_cv_clogp)},
        "class_medians_lombardo": {
            "ARB": {"n": int(len(arbs)), "median_VDss": round(float(arbs["VDss_L_kg"].median()), 3), "median_logKp_Arg": round(float(arbs["log10_Kp_Arg"].median()), 3)},
            "BetaBlocker": {"n": int(len(bbs)), "median_VDss": round(float(bbs["VDss_L_kg"].median()), 3), "median_logKp_Arg": round(float(bbs["log10_Kp_Arg"].median()), 3)},
            "Statin": {"n": int(len(statins)), "median_VDss": round(float(statins["VDss_L_kg"].median()), 3), "median_logKp_Arg": round(float(statins["log10_Kp_Arg"].median()), 3)},
        },
        "mannwhitney_BB_higher_VDss_than_ARB_p": float(p_vdss),
        "mannwhitney_ARB_higher_ArgHub_than_BB_p": float(p_arg),
        "pair_deltas": pair_rows,
    }
    (OUT_DIR / "module2B_summary.json").write_text(json.dumps(summary, indent=2))
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
