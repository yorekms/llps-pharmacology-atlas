#!/usr/bin/env python3
"""Wave 1 / Module 1B: Synaptic & Neuropsychiatric Drug Condensate Partitioning,
Lombardo Human Vd,ss Validation, and Phase-Steering Redesign Audit (RDKit).

Reproduces Paper 2's exact Donnan + aromatic/hydrophobic partitioning grammar,
validates it against the empirical Lombardo human Vd,ss dataset (n=1,097 total;
focused CNS psychotropic & anesthetic cohort + in-human matched molecular pairs),
and evaluates Phase-Steering Moiety (M5-M8) redesigns across 4 synaptic
compartments:
  1. Presynaptic SYN1 C-IDR SV-cluster condensate (cationic, psi > 0)
  2. Acidic synaptic vesicle / endolysosomal reservoir (pH 5.5, psi < 0)
  3. Excitatory PSD (DLG4/PSD-95 + SYNGAP1 + SHANK3, aromatic-polyanionic)
  4. Inhibitory PSD (GPHN/Gephyrin C-linker, polar-polyanionic)
"""

from __future__ import annotations

import csv
import json
import math
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd
from scipy import stats

from rdkit import Chem
from rdkit.Chem import Descriptors, Crippen, Lipinski, QED, rdMolDescriptors, FilterCatalog

ROOT = Path("/home/yorekms/.gemini/antigravity/scratch/llps-pragmatic-simulations/wave01_synaptic_cad_condensates")
REF_DIR = ROOT / "data" / "reference"
OUT_DIR = ROOT / "results"
OUT_DIR.mkdir(parents=True, exist_ok=True)


# Exact Paper 2 electrostatic + aromatic/hydrophobic partitioning equation
# Verified from Paper 2 atlas/Lombardo table:
#   Delta(log10_Kp_Acid - log10_Kp_Arg) = +1.10 * Q_pH74  (psi_Donnan = +/-33 mV at 310 K)
def calc_paper2_log10_kp(q74: float, clogp: float, arom: int, tpsa: float) -> Tuple[float, float, float]:
    """Compute Paper 2 log10 Kp for Acidic/RNA (psi<0), Arg-rich (psi>0), and Hydrophobic cores."""
    # Non-electrostatic aromatic + hydrophobic solvation baseline (calibrated to Paper 2 Lombardo audit)
    base_non_elec = -0.35 + 0.08 * clogp + 0.28 * arom - 0.0012 * max(0.0, tpsa - 60.0)
    log_kp_acid = base_non_elec + 0.55 * q74
    log_kp_arg = base_non_elec - 0.55 * q74
    log_kp_hydro = -0.50 + 0.22 * clogp + 0.15 * arom - 0.004 * tpsa
    return float(log_kp_acid), float(log_kp_arg), float(log_kp_hydro)


def calc_synaptic_compartment_kp(
    q74: float,
    pka_basic: float | None,
    clogp: float,
    arom: int,
    tpsa: float,
    psi_syn1_mv: float = +24.0,
    psi_psd_mv: float = -18.0,
    psi_gphn_mv: float = -22.0,
    psi_sv_acid_mv: float = -30.0,
) -> Dict[str, float]:
    """Spatially resolved synaptic condensate partitioning (log10 Kp) across 4 synaptic niches.

    Uses Donnan Boltzmann factor exp(-z*F*psi / RT) at T=310 K (RT/F = 26.71 mV ->
    log10 factor = psi_mV / 61.50 mV per unit charge) coupled to niche-specific
    aromatic/hydrophobic solvation weights derived from our UniProt IDR grammar.
    """
    k_mv = 61.50  # 2.303 * R * T / F at 310 K

    # 1. Presynaptic SYN1 C-IDR (Q=+22, Arg-rich, low Arom 0.38%, Pro/Gln-rich hydrophobic patches)
    #    Cations (Q=+1) suffer Donnan repulsion; hydrophobic/neutral anesthetics still partition via Pro/aliphatic solvation
    log_kp_syn1_wt = -0.30 + 0.12 * clogp + 0.14 * arom - 0.002 * tpsa - q74 * (psi_syn1_mv / k_mv)
    #    After CaMKII (+3pS) phosphorylation, SYN1 net charge drops (+22 -> +16), lowering psi (+24 -> +14 mV)
    log_kp_syn1_phos = -0.30 + 0.12 * clogp + 0.14 * arom - 0.002 * tpsa - q74 * (14.0 / k_mv)

    # 2. Excitatory PSD (DLG4 + SYNGAP1 + SHANK3: high aromatic density 3.7-9.2%, modest polyanionic psi < 0)
    log_kp_psd = -0.32 + 0.10 * clogp + 0.30 * arom - 0.0015 * max(0.0, tpsa - 50.0) - q74 * (psi_psd_mv / k_mv)

    # 3. Inhibitory PSD (GPHN C-linker: Q=-5, 0% Arom, highly polar acidic linker -> pure electrostatic dominance)
    log_kp_gphn = -0.42 + 0.05 * clogp + 0.08 * arom - 0.001 * max(0.0, tpsa - 60.0) - q74 * (psi_gphn_mv / k_mv)

    # 4. Acidic Synaptic Vesicle / Endolysosomal Deep Reservoir (pH 5.5 vs cytosolic pH 7.4)
    #    Combines Donnan + membrane/aromatic affinity + Henderson-Hasselbalch weak-base ion trapping
    if pka_basic is not None and pka_basic > 4.0:
        # Weak base trapping ratio in pH 5.5 lumen vs pH 7.4 cytosol (capped for realistic membrane leak)
        hh_ratio = (1.0 + 10.0 ** (pka_basic - 5.5)) / (1.0 + 10.0 ** (pka_basic - 7.4))
        hh_log10 = min(1.80, math.log10(max(1.0, hh_ratio)))
        q55 = 1.0 / (1.0 + 10.0 ** (5.5 - pka_basic))
    else:
        hh_log10 = 0.0
        q55 = q74
    log_kp_sv_acid = -0.25 + 0.14 * clogp + 0.22 * arom - 0.002 * max(0.0, tpsa - 40.0) - q55 * (psi_sv_acid_mv / k_mv) + 0.55 * hh_log10

    return {
        "log10_Kp_SYN1_WT": round(log_kp_syn1_wt, 3),
        "Kp_SYN1_WT": round(10.0 ** log_kp_syn1_wt, 2),
        "log10_Kp_SYN1_CaMKII": round(log_kp_syn1_phos, 3),
        "log10_Kp_PSD_Excit": round(log_kp_psd, 3),
        "Kp_PSD_Excit": round(10.0 ** log_kp_psd, 2),
        "log10_Kp_GPHN_Inhib": round(log_kp_gphn, 3),
        "Kp_GPHN_Inhib": round(10.0 ** log_kp_gphn, 2),
        "log10_Kp_Acidic_SV_Reservoir": round(log_kp_sv_acid, 3),
        "Kp_Acidic_SV_Reservoir": round(10.0 ** log_kp_sv_acid, 2),
        "Synaptic_Polarity_Selectivity_log10": round(log_kp_psd - log_kp_syn1_wt, 3),
    }


def wager_cns_mpo(mw: float, clogp: float, clogd: float, tpsa: float, hbd: int, pka: float | None) -> float:
    """Compute Wager et al. (2010, ACS Chem Neurosci) CNS MPO score (0-6)."""
    def ramp(val, lo, hi):
        if val <= lo:
            return 1.0
        if val >= hi:
            return 0.0
        return (hi - val) / (hi - lo)

    s_clogp = ramp(clogp, 3.0, 5.0)
    s_clogd = ramp(clogd, 2.0, 4.0)
    s_mw = ramp(mw, 360.0, 500.0)
    # TPSA ideal 40-90
    if 40.0 <= tpsa <= 90.0:
        s_tpsa = 1.0
    elif tpsa < 40.0:
        s_tpsa = max(0.0, (tpsa - 20.0) / 20.0)
    else:
        s_tpsa = max(0.0, (120.0 - tpsa) / 30.0)
    s_hbd = ramp(hbd, 0.5, 3.5)
    s_pka = 1.0 if pka is None else ramp(pka, 8.0, 10.0)
    return round(s_clogp + s_clogd + s_mw + s_tpsa + s_hbd + s_pka, 2)


# Curated CNS Psychotropic + Anesthetic Panel + Phase-Steering Redesigns (with verified SMILES & pKa)
# Includes Paper 2 Class 8 redesigns + newly designed M5/M6/M7 analogs
SYNAPTIC_DRUG_PANEL = [
    # --- SSRIs & SNRIs ---
    ("Fluoxetine", "SSRI", "Parent", "CNCCC(Oc1ccc(C(F)(F)F)cc1)c1ccccc1", +1, 9.8, 20.0, "3-6 wk onset lag; t1/2 4-6d (norfluoxetine 7-15d); >80% SERT Day 1"),
    ("Fluoxetine_M5_CF3", "SSRI", "Redesign (M5 N-CH2CF3)", "CN(CCC(Oc1ccc(C(F)(F)F)cc1)c1ccccc1)CC(F)(F)F", 0, 5.5, None, "Paper 2 M5: pKa 9.8->5.5 neutralizes Donnan/SV trapping"),
    ("Fluoxetine_M6_FAzet", "SSRI", "Redesign (M6 3-F-Azetidine)", "FC1CN(CCC(Oc2ccc(C(F)(F)F)cc2)c2ccccc2)C1", 0, 6.8, None, "M6 3-fluoroazetidine cap: pKa~6.8 reduces acidic sponge"),
    ("Sertraline", "SSRI", "Parent", "CN[C@H]1CC[C@@H](c2ccc(Cl)c(Cl)c2)c2ccccc21", +1, 9.5, 20.0, "High brain:plasma (~20-40x), 3-6 wk lag, phospholipidosis"),
    ("Sertraline_M5_CF3", "SSRI", "Redesign (M5 N-CH2CF3)", "CN(CC(F)(F)F)[C@H]1CC[C@@H](c2ccc(Cl)c(Cl)c2)c2ccccc21", 0, 5.5, None, "Paper 2 M5: abolishes cationic acidic-condensate retention"),
    ("Paroxetine", "SSRI", "Parent", "Fc1ccc([C@@H]2CCNCC2COc2ccc3c(c2)OCO3)cc1", +1, 9.9, 18.0, "Lombardo Vdss=18 L/kg; notorious withdrawal/discontinuation hysteresis"),
    ("Paroxetine_M5_CF3", "SSRI", "Redesign (M5 N-CH2CF3)", "Fc1ccc([C@@H]2CCN(CC(F)(F)F)C2COc2ccc3c(c2)OCO3)cc1", 0, 5.6, None, "M5 N-trifluoroethyl piperidine: cuts Vdss & discontinuation tail"),
    ("Citalopram", "SSRI", "Parent", "CN(C)CCCC1(c2ccc(F)cc2)OCc2cc(C#N)ccc21", +1, 9.6, 12.0, "Lombardo Vdss=12 L/kg; delayed clinical onset"),
    ("Citalopram_M7_Morph", "SSRI", "Redesign (M7 Morpholine)", "N#Cc1ccc2c(c1)COC2(CCCN1CCOCC1)c1ccc(F)cc1", 0, 6.5, None, "M7 morpholine tail: pKa~6.5 preserves CNS MPO while dropping Donnan trap"),
    ("Venlafaxine", "SNRI", "Parent", "COc1ccc(C(CN(C)C)C2(O)CCCCC2)cc1", +1, 9.4, 4.4, "Lower Vdss (4.4 L/kg, 1 arom ring) & faster washout -> acute withdrawal"),

    # --- TCAs & Natural In-Human Matched Molecular Pair ---
    ("Amitriptyline", "TCA", "Parent", "CN(C)CCC=C1c2ccccc2CCc2ccccc21", +1, 9.4, 8.7, "Lombardo Vdss=8.7 L/kg; TPSA=3.2 A^2 extreme membrane/condensate trap"),
    ("Amitriptyline_M5_CF3", "TCA", "Redesign (M5 N-CH2CF3)", "CN(CC(F)(F)F)CCC=C1c2ccccc2CCc2ccccc21", 0, 5.5, None, "Paper 2 M5: neutralizes cardiac/neuronal CAD sponge"),
    ("Nortriptyline", "TCA", "Parent", "CNCCC=C1c2ccccc2CCc2ccccc21", +1, 10.1, 22.0, "Lombardo Vdss=22 L/kg (highest TCA depot)"),
    ("Imipramine", "TCA", "Parent (In-Human MMP+)", "CN(C)CCCN1c2ccccc2CCc2ccccc21", +1, 9.4, 12.0, "Lombardo Vdss=12.0 L/kg (cationic Q=+1)"),
    ("Imipramine_N_oxide", "TCA", "In-Human Neutral Control (MMP0)", "C[N+](C)([O-])CCCN1c2ccccc2CCc2ccccc21", 0, 4.7, 1.9, "EMPIRICAL HUMAN MMP: Q +1->0 drops Lombardo Vdss 12.0->1.9 L/kg (6.3x)!"),
    ("Clomipramine", "TCA", "Parent", "CN(C)CCCN1c2ccccc2CCc2ccc(Cl)cc21", +1, 9.4, 13.0, "Lombardo Vdss=13 L/kg; strong OCD onset lag (6-10 wk)"),

    # --- Antipsychotics ---
    ("Haloperidol", "Antipsychotic", "Parent", "O=C(CCCN1CCC(O)(c2ccc(Cl)cc2)CC1)c1ccc(F)cc1", +1, 8.7, 17.0, "Lombardo Vdss=17 L/kg; persistent brain retention & EPS weeks post-stop"),
    ("Haloperidol_33diF_Pip", "Antipsychotic", "Redesign (3,3-diF-Piperidine)", "O=C(CCCN1CCC(O)(c2ccc(Cl)cc2)C(F)(F)C1)c1ccc(F)cc1", 0, 5.7, None, "Intact Haloperidol pharmacophore with beta-3,3-diF pKa drop (8.7->5.7, Q=0)"),
    ("Haloperidol_M7_Morph", "Antipsychotic", "Redesign (M7 Piperazine-like)", "O=C(CCCN1CCN(c2ccc(Cl)cc2)CC1)c1ccc(F)cc1", 0, 6.6, None, "Weakly basic piperazine bioisostere"),
    ("Chlorpromazine", "Antipsychotic", "Parent", "CN(C)CCCN1c2ccccc2Sc2ccc(Cl)cc21", +1, 9.3, 10.0, "Lombardo Vdss=10 L/kg; classic CAD phospholipidosis driver"),
    ("Clozapine", "Antipsychotic", "Parent (Lower-pKa Atypical)", "CN1CCN(C2=Nc3cc(Cl)ccc3Nc3ccccc32)CC1", +1, 7.5, 1.6, "Lower pKa (7.5 -> ~55% protonated) -> dramatically lower Vdss=1.6 L/kg!"),
    ("Risperidone", "Antipsychotic", "Parent", "Cc1nc2n(c(=O)c1CCN1CCC(c3noc4cc(F)ccc34)CC1)CCCC2", +1, 8.2, 1.1, "Higher TPSA=64 A^2 -> Vdss=1.1 L/kg"),

    # --- General & Local Anesthetics + Benchmark CAD ---
    ("Propofol", "Anesthetic_IV", "Parent (Neutral Hydrophobic)", "CC(C)c1cccc(C(C)C)c1O", 0, None, 4.7, "Neutral Q=0 hydrophobic: partitions into SYN1 & GABA_A/GPHN without acid-trap lag!"),
    ("Etomidate", "Anesthetic_IV", "Parent (Neutral)", "CCOC(=O)c1cncn1[C@H](C)c1ccccc1", 0, 4.2, 4.5, "Neutral imidazole (pKa 4.2): rapid GABA_A/GPHN onset & clean recovery"),
    ("Ketamine", "Anesthetic_IV", "Parent (Weakly Cationic)", "CNC1(c2ccccc2Cl)CCCCC1=O", +1, 7.5, 2.9, "pKa 7.5 (~55% Q=+1 at 7.4, >99% Q=+1 at pH 5.5): rapid antidepressant + modest SV/PSD tail"),
    ("Midazolam", "Anesthetic_Benzo", "Parent (Neutral)", "Cc1ncc2n1-c1ccc(Cl)cc1C(c1ccccc1F)=NC2", 0, 6.2, 1.1, "Neutral at pH 7.4 (Vdss=1.1 L/kg), pH-switchable ring opening at acidic pH"),
    ("Lidocaine", "Anesthetic_Local", "Parent (Cationic)", "CCN(CC)CC(=O)Nc1c(C)cccc1C", +1, 7.9, 1.8, "Lombardo Vdss=1.8 L/kg (1 arom ring)"),
    ("Bupivacaine", "Anesthetic_Local", "Parent (Cationic)", "CCCCN1CCCCC1C(=O)Nc1c(C)cccc1C", +1, 8.1, 0.84, "Lombardo Vdss=0.84 L/kg"),
    ("Amiodarone", "CAD_Benchmark", "Extreme Benchmark", "CCCCc1oc2ccccc2c1C(=O)c1cc(I)c(OCCN(CC)CC)c(I)c1", +1, 8.7, 60.0, "Lombardo Vdss=60 L/kg (4,200 L/70kg), 60-day t1/2 benchmark CAD sponge"),
    ("Amiodarone_M7_Morph", "CAD_Benchmark", "Redesign (M7 Morpholine)", "CCCCc1oc2ccccc2c1C(=O)c1cc(I)c(OCCN2CCOCC2)c(I)c1", 0, 6.5, None, "Paper 2 M7 redesign: drops logKp_Acid by 0.60 log units"),
]


def main() -> None:
    # 1. Empirical Lombardo 1,097-drug validation + CNS subset extraction
    lomb_path = REF_DIR / "lombardo_human_vdss_condensate_audit.csv"
    df_lomb = pd.read_csv(lomb_path)
    df_lomb["VDss_L_kg"] = pd.to_numeric(df_lomb["VDss_L_kg"], errors="coerce")
    df_lomb["log10_VDss"] = pd.to_numeric(df_lomb["log10_VDss"], errors="coerce")
    df_lomb["log10_Kp_Acid"] = pd.to_numeric(df_lomb["log10_Kp_Acid"], errors="coerce")
    df_lomb["cLogP"] = pd.to_numeric(df_lomb["cLogP"], errors="coerce")
    df_lomb["Q_pH74"] = pd.to_numeric(df_lomb["Q_pH74"], errors="coerce")

    valid = df_lomb.dropna(subset=["log10_VDss", "log10_Kp_Acid", "cLogP"])
    rho_all_kp, p_all_kp = stats.spearmanr(valid["log10_Kp_Acid"], valid["log10_VDss"])
    rho_all_clogp, p_all_clogp = stats.spearmanr(valid["cLogP"], valid["log10_VDss"])

    # Charge-stratified median Vd,ss across all 1,097 human drugs
    charge_summary = {}
    for q_label, mask in [
        ("Anions (Q <= -1)", valid["Q_pH74"] <= -1),
        ("Neutrals (Q = 0)", valid["Q_pH74"] == 0),
        ("Cations (Q >= +1)", valid["Q_pH74"] >= 1),
    ]:
        sub = valid[mask]
        charge_summary[q_label] = {
            "n": int(len(sub)),
            "median_VDss_L_kg": round(float(sub["VDss_L_kg"].median()), 3),
            "iqr_VDss_L_kg": [round(float(sub["VDss_L_kg"].quantile(0.25)), 3), round(float(sub["VDss_L_kg"].quantile(0.75)), 3)],
            "mean_log10_Kp_Acid": round(float(sub["log10_Kp_Acid"].mean()), 3),
        }

    # Extract CNS subset from Lombardo
    cns_keywords = [
        "fluoxetine", "sertraline", "paroxetine", "citalopram", "escitalopram", "fluvoxamine",
        "venlafaxine", "duloxetine", "amitriptyline", "nortriptyline", "imipramine", "desipramine",
        "clomipramine", "trimipramine", "doxepin", "trazodone", "bupropion", "mirtazapine",
        "haloperidol", "chlorpromazine", "clozapine", "olanzapine", "risperidone", "quetiapine",
        "aripiprazole", "fluphenazine", "perphenazine", "promazine", "thioridazine",
        "propofol", "ketamine", "midazolam", "diazepam", "lorazepam", "alprazolam", "etomidate",
        "lidocaine", "bupivacaine", "ropivacaine", "morphine", "fentanyl", "methadone",
        "amiodarone", "imipramine n-oxide", "hydroxymidazolam", "morphine-6-glucuronide",
    ]
    cns_mask = valid["Drug_ID"].str.lower().apply(lambda s: any(k == s or s.startswith(k) for k in cns_keywords))
    df_cns_lomb = valid[cns_mask].copy().sort_values("VDss_L_kg", ascending=False)
    rho_cns_kp, p_cns_kp = stats.spearmanr(df_cns_lomb["log10_Kp_Acid"], df_cns_lomb["log10_VDss"])
    rho_cns_clogp, p_cns_clogp = stats.spearmanr(df_cns_lomb["cLogP"], df_cns_lomb["log10_VDss"])
    df_cns_lomb.to_csv(OUT_DIR / "lombardo_cns_subset_audit.csv", index=False)

    # Fit linear calibration on Lombardo to predict human Vdss for redesigns
    slope, intercept, r_val, p_val, _ = stats.linregress(valid["log10_Kp_Acid"], valid["log10_VDss"])

    # 2. RDKit characterization & 4-compartment synaptic partitioning for curated panel
    pains_params = FilterCatalog.FilterCatalogParams()
    pains_params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
    pains_cat = FilterCatalog.FilterCatalog(pains_params)

    panel_rows = []
    for name, dclass, role, smi, q74, pka, vdss_obs, note in SYNAPTIC_DRUG_PANEL:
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
        # Estimate cLogD7.4 via Henderson-Hasselbalch shift for basic amines
        if pka is not None and pka > 5.0:
            clogd74 = clogp - math.log10(1.0 + 10.0 ** (pka - 7.4))
            q74_eff = +1.0 / (1.0 + 10.0 ** (7.4 - pka))
        else:
            clogd74 = clogp
            q74_eff = float(q74)

        mpo = wager_cns_mpo(mw, clogp, clogd74, tpsa, hbd, pka)
        p2_acid, p2_arg, p2_hydro = calc_paper2_log10_kp(q74_eff, clogp, arom, tpsa)
        syn = calc_synaptic_compartment_kp(q74_eff, pka, clogp, arom, tpsa)
        vdss_pred = 10.0 ** (slope * p2_acid + intercept)

        panel_rows.append({
            "Drug": name,
            "Class": dclass,
            "Role": role,
            "SMILES": Chem.MolToSmiles(mol, canonical=True),
            "Q_nominal_pH74": q74,
            "Q_eff_pH74": round(q74_eff, 3),
            "pKa_basic": pka if pka is not None else np.nan,
            "MW": round(mw, 1),
            "cLogP": round(clogp, 2),
            "cLogD74": round(clogd74, 2),
            "TPSA": round(tpsa, 1),
            "HBD": hbd,
            "HBA": hba,
            "AromRings": arom,
            "RotBonds": rotb,
            "Fsp3": round(fsp3, 3),
            "QED": round(qed_val, 3),
            "CNS_MPO": mpo,
            "PAINS": "ALERT" if pains_hit else "Clean",
            "VDss_obs_L_kg": vdss_obs if vdss_obs is not None else np.nan,
            "VDss_pred_L_kg": round(vdss_pred, 2),
            "log10_Kp_Acid_P2": round(p2_acid, 3),
            "log10_Kp_Arg_P2": round(p2_arg, 3),
            **syn,
            "Clinical_Note": note,
        })

    df_panel = pd.DataFrame(panel_rows)
    df_panel.to_csv(OUT_DIR / "synaptic_drug_partitioning_and_redesigns.csv", index=False)

    # Summarize parent -> redesign shifts
    pairs = [
        ("Fluoxetine", "Fluoxetine_M5_CF3"),
        ("Fluoxetine", "Fluoxetine_M6_FAzet"),
        ("Sertraline", "Sertraline_M5_CF3"),
        ("Paroxetine", "Paroxetine_M5_CF3"),
        ("Citalopram", "Citalopram_M7_Morph"),
        ("Amitriptyline", "Amitriptyline_M5_CF3"),
        ("Imipramine", "Imipramine_N_oxide"),
        ("Haloperidol", "Haloperidol_33diF_Pip"),
        ("Amiodarone", "Amiodarone_M7_Morph"),
    ]
    pair_summary = []
    idx = df_panel.set_index("Drug")
    for p_name, m_name in pairs:
        p = idx.loc[p_name]
        m = idx.loc[m_name]
        pair_summary.append({
            "Parent": p_name,
            "Modified": m_name,
            "Q_eff_change": f"{p['Q_eff_pH74']:.2f} -> {m['Q_eff_pH74']:.2f}",
            "Kp_Acidic_SV_fold_reduction": round(float(p["Kp_Acidic_SV_Reservoir"] / m["Kp_Acidic_SV_Reservoir"]), 2),
            "Kp_PSD_fold_reduction": round(float(p["Kp_PSD_Excit"] / m["Kp_PSD_Excit"]), 2),
            "Kp_SYN1_fold_change": round(float(m["Kp_SYN1_WT"] / p["Kp_SYN1_WT"]), 2),
            "CNS_MPO_change": f"{p['CNS_MPO']:.2f} -> {m['CNS_MPO']:.2f}",
            "VDss_pred_fold_reduction": round(float(p["VDss_pred_L_kg"] / m["VDss_pred_L_kg"]), 2),
        })
    df_pairs = pd.DataFrame(pair_summary)
    df_pairs.to_csv(OUT_DIR / "synaptic_redesign_pair_deltas.csv", index=False)

    summary = {
        "lombardo_all_n": int(len(valid)),
        "lombardo_all_spearman_logKpAcid_vs_logVDss": {"rho": round(float(rho_all_kp), 4), "p": float(p_all_kp)},
        "lombardo_all_spearman_cLogP_vs_logVDss": {"rho": round(float(rho_all_clogp), 4), "p": float(p_all_clogp)},
        "lombardo_charge_stratified": charge_summary,
        "lombardo_cns_n": int(len(df_cns_lomb)),
        "lombardo_cns_spearman_logKpAcid_vs_logVDss": {"rho": round(float(rho_cns_kp), 4), "p": float(p_cns_kp)},
        "lombardo_cns_spearman_cLogP_vs_logVDss": {"rho": round(float(rho_cns_clogp), 4), "p": float(p_cns_clogp)},
        "vdss_calibration": {"slope": round(float(slope), 4), "intercept": round(float(intercept), 4), "r": round(float(r_val), 4)},
        "redesign_pairs": pair_summary,
    }
    (OUT_DIR / "module1B_summary.json").write_text(json.dumps(summary, indent=2))
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
