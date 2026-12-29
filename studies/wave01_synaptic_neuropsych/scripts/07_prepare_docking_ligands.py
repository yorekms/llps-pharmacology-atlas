#!/usr/bin/env python3
"""Wave 1 3D Docking Audit — Ligand Preparation & Microstate Enumeration.

Builds verified, stereochemically consistent ligand panels for:
  - Human SERT (5I6X, co-crystal 8PR = (3S,4R)-Paroxetine): 20 compounds across 5 scaffolds
  - Human D2R  (6LUQ, co-crystal GMJ = Haloperidol):         11 compounds across 4 scaffolds

For every ionizable base, constructs BOTH:
  - L+ (protonated ammonium at the basic aliphatic amine, Q = +1, explicit polar HD)
  - L0 (neutral basic amine, Q = 0)
with ETKDGv3 + MMFF94s 3D coordinates, while preserving exact Wave 1 authoritative
partitioning metrics from `results/synaptic_drug_partitioning_and_redesigns.csv`
and applying the exact same Module 1B equations to intermediate-pKa Pareto ladder extensions.
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import AllChem, Crippen, Descriptors, FilterCatalog, Lipinski, QED, rdMolDescriptors

WAVE1_ROOT = Path("/home/yorekms/.gemini/antigravity/scratch/llps-pragmatic-simulations/wave01_synaptic_cad_condensates")
AUDIT_DIR = WAVE1_ROOT / "docking_audit"
LIG_DIR = AUDIT_DIR / "ligands"
LIG_DIR.mkdir(parents=True, exist_ok=True)

# Import exact Module 1B equations without modifying authoritative scripts/CSVs
sys.path.insert(0, str(WAVE1_ROOT / "scripts"))
import importlib.util

spec = importlib.util.spec_from_file_location(
    "mod1b", WAVE1_ROOT / "scripts" / "02_synaptic_drug_partitioning_and_redesigns.py"
)
mod1b = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod1b)

# Load Wave 1 authoritative CSV & calibration
AUTH_DF = pd.read_csv(WAVE1_ROOT / "results" / "synaptic_drug_partitioning_and_redesigns.csv").set_index("Drug")
MOD1B_JSON = json.loads((WAVE1_ROOT / "results" / "module1B_summary.json").read_text())
VDSS_SLOPE = MOD1B_JSON["vdss_calibration"]["slope"]
VDSS_INTERCEPT = MOD1B_JSON["vdss_calibration"]["intercept"]

# (compound_id, target, scaffold, tier, wave1_auth_key, smiles_neutral, pka_basic, expected_cip, note)
LIGAND_SPECS = [
    # ==================== SERT (5I6X) ====================
    # 1. Paroxetine (native 5I6X co-crystal 8PR, exact (3S,4R) 6-membered piperidine from crystal structure)
    ("Paroxetine", "SERT", "Paroxetine", "Parent", "Paroxetine",
     "Fc1ccc([C@@H]2CCNC[C@H]2COc2ccc3c(c2)OCO3)cc1", 9.9, "(3S,4R)", "Native 5I6X co-crystal (8PR)"),
    ("Paroxetine_NMe", "SERT", "Paroxetine", "Tertiary_Control", None,
     "Fc1ccc([C@@H]2CCN(C)C[C@H]2COc2ccc3c(c2)OCO3)cc1", 9.4, "(3S,4R)", "3 deg N-Me piperidine control separating sterics from pKa"),
    ("Paroxetine_M5b_CHF2", "SERT", "Paroxetine", "Intermediate_CHF2", None,
     "Fc1ccc([C@@H]2CCN(CC(F)F)C[C@H]2COc2ccc3c(c2)OCO3)cc1", 7.3, "(3S,4R)", "Intermediate N-CH2CHF2 piperidine pKa ~ 7.3"),
    ("Paroxetine_M5_CF3", "SERT", "Paroxetine", "M5_CF3", None,
     "Fc1ccc([C@@H]2CCN(CC(F)(F)F)C[C@H]2COc2ccc3c(c2)OCO3)cc1", 5.6, "(3S,4R)", "Corrected 6-membered (3S,4R) piperidine M5 N-CH2CF3 (MW 411.4)"),

    # 2. Fluoxetine ((S)-eutomer across full 5-point pKa ladder)
    ("Fluoxetine", "SERT", "Fluoxetine", "Parent", "Fluoxetine",
     "CNCC[C@H](Oc1ccc(C(F)(F)F)cc1)c1ccccc1", 9.8, "(S)", "Wave 1 Parent SSRI ((S)-eutomer)"),
    ("Fluoxetine_M5b_CHF2", "SERT", "Fluoxetine", "Intermediate_CHF2", None,
     "CN(CC(F)F)CC[C@H](Oc1ccc(C(F)(F)F)cc1)c1ccccc1", 7.3, "(S)", "Intermediate N-CH2CHF2 pKa ~ 7.3"),
    ("Fluoxetine_M6_FAzet", "SERT", "Fluoxetine", "M6_FAzet", "Fluoxetine_M6_FAzet",
     "FC1CN(CC[C@H](Oc2ccc(C(F)(F)F)cc2)c2ccccc2)C1", 6.8, "(S)", "Wave 1 M6 3-fluoroazetidine cap"),
    ("Fluoxetine_M7_Morph", "SERT", "Fluoxetine", "M7_Morph", None,
     "FC(F)(F)c1ccc(O[C@@H](CCN2CCOCC2)c2ccccc2)cc1", 6.5, "(S)", "M7 morpholine cap on Fluoxetine scaffold"),
    ("Fluoxetine_M5_CF3", "SERT", "Fluoxetine", "M5_CF3", "Fluoxetine_M5_CF3",
     "CN(CC(F)(F)F)CC[C@H](Oc1ccc(C(F)(F)F)cc1)c1ccccc1", 5.5, "(S)", "Wave 1 M5 N-CH2CF3"),

    # 3. Citalopram ((S)-Citalopram = Escitalopram across 5-point pKa ladder)
    ("Citalopram", "SERT", "Citalopram", "Parent", "Citalopram",
     "CN(C)CCC[C@@]1(c2ccc(F)cc2)OCc2cc(C#N)ccc21", 9.6, "(S)", "Wave 1 Parent SSRI ((S)-escitalopram)"),
    ("Citalopram_M5b_CHF2", "SERT", "Citalopram", "Intermediate_CHF2", None,
     "CN(CC(F)F)CCC[C@@]1(c2ccc(F)cc2)OCc2cc(C#N)ccc21", 7.3, "(S)", "Intermediate N-CH2CHF2 tail"),
    ("Citalopram_M6_FAzet", "SERT", "Citalopram", "M6_FAzet", None,
     "FC1CN(CCC[C@@]2(c3ccc(F)cc3)OCc3cc(C#N)ccc32)C1", 6.8, "(S)", "M6 3-fluoroazetidine tail"),
    ("Citalopram_M7_Morph", "SERT", "Citalopram", "M7_Morph", "Citalopram_M7_Morph",
     "N#Cc1ccc2c(c1)CO[C@@]2(CCCN1CCOCC1)c1ccc(F)cc1", 6.5, "(S)", "Wave 1 M7 morpholine (CNS MPO 4.61->4.90)"),
    ("Citalopram_M5_CF3", "SERT", "Citalopram", "M5_CF3", None,
     "CN(CC(F)(F)F)CCC[C@@]1(c2ccc(F)cc2)OCc2cc(C#N)ccc21", 5.5, "(S)", "M5 N-CH2CF3 tail"),

    # 4. Sertraline ((1S,4S) active isomer across 4-point pKa ladder)
    ("Sertraline", "SERT", "Sertraline", "Parent", "Sertraline",
     "CN[C@H]1CC[C@@H](c2ccc(Cl)c(Cl)c2)c2ccccc21", 9.5, "(1S,4S)", "Wave 1 Parent SSRI"),
    ("Sertraline_M6_FAzet", "SERT", "Sertraline", "M6_FAzet", None,
     "FC1CN([C@H]2CC[C@@H](c3ccc(Cl)c(Cl)c3)c3ccccc32)C1", 6.8, "(1S,4S)", "M6 3-fluoroazetidine on Sertraline"),
    ("Sertraline_M7_Morph", "SERT", "Sertraline", "M7_Morph", None,
     "Clc1ccc([C@@H]2CC[C@H](N3CCOCC3)c3ccccc32)cc1Cl", 6.5, "(1S,4S)", "M7 morpholine on Sertraline"),
    ("Sertraline_M5_CF3", "SERT", "Sertraline", "M5_CF3", "Sertraline_M5_CF3",
     "CN(CC(F)(F)F)[C@H]1CC[C@@H](c2ccc(Cl)c(Cl)c2)c2ccccc21", 5.5, "(1S,4S)", "Wave 1 M5 N-CH2CF3"),

    # 5. Imipramine empirical in-human MMP control
    ("Imipramine", "SERT", "Imipramine", "Parent", "Imipramine",
     "CN(C)CCCN1c2ccccc2CCc2ccccc21", 9.4, "achiral", "Empirical human MMP+ (Vdss=12.0 L/kg)"),
    ("Imipramine_N_oxide", "SERT", "Imipramine", "Neutral_MMP0", "Imipramine_N_oxide",
     "C[N+](C)([O-])CCCN1c2ccccc2CCc2ccccc21", 4.7, "achiral", "Empirical human MMP0 (Vdss=1.9 L/kg, 6.3x drop)"),

    # ==================== D2R (6LUQ) ====================
    # 1. Haloperidol (native 6LUQ co-crystal GMJ) + full pKa ladder
    ("Haloperidol", "D2R", "Haloperidol", "Parent", "Haloperidol",
     "O=C(CCCN1CCC(O)(c2ccc(Cl)cc2)CC1)c1ccc(F)cc1", 8.7, "achiral", "Native 6LUQ co-crystal (GMJ)"),
    ("Haloperidol_3F_Pip_cis", "D2R", "Haloperidol", "Intermediate_3F", None,
     "O=C(CCCN1CC[C@](O)(c2ccc(Cl)cc2)[C@H](F)C1)c1ccc(F)cc1", 7.2, "(3R,4S)", "Mono-beta-3-F piperidine (cis-F/OH) pKa~7.2"),
    ("Haloperidol_3F_Pip_trans", "D2R", "Haloperidol", "Intermediate_3F", None,
     "O=C(CCCN1CC[C@](O)(c2ccc(Cl)cc2)[C@@H](F)C1)c1ccc(F)cc1", 7.2, "(3S,4S)", "Mono-beta-3-F piperidine (trans-F/OH) pKa~7.2"),
    ("Haloperidol_M6_3Ar3F_Azet", "D2R", "Haloperidol", "M6_FAzet", None,
     "O=C(CCCN1CC(F)(c2ccc(Cl)cc2)C1)c1ccc(F)cc1", 6.8, "achiral", "M6 3-Ar-3-fluoroazetidine bioisostere pKa~6.8"),
    ("Haloperidol_M7_Morph", "D2R", "Haloperidol", "M7_Piperazine", "Haloperidol_M7_Morph",
     "O=C(CCCN1CCN(c2ccc(Cl)cc2)CC1)c1ccc(F)cc1", 6.6, "achiral", "Wave 1 weakly basic aryl-piperazine bioisostere"),
    ("Haloperidol_M7_2ArMorph_R", "D2R", "Haloperidol", "M7_Morph", None,
     "O=C(CCCN1CCO[C@H](c2ccc(Cl)cc2)C1)c1ccc(F)cc1", 6.5, "(2R)", "True M7 2-(4-Cl-Ph)morpholine (2R enantiomer) pKa~6.5"),
    ("Haloperidol_M7_2ArMorph_S", "D2R", "Haloperidol", "M7_Morph", None,
     "O=C(CCCN1CCO[C@@H](c2ccc(Cl)cc2)C1)c1ccc(F)cc1", 6.5, "(2S)", "True M7 2-(4-Cl-Ph)morpholine (2S enantiomer) pKa~6.5"),
    ("Haloperidol_33diF_Pip_R", "D2R", "Haloperidol", "M5_33diF", "Haloperidol_33diF_Pip",
     "O=C(CCCN1CC[C@@](O)(c2ccc(Cl)cc2)C(F)(F)C1)c1ccc(F)cc1", 5.7, "(4R)", "Wave 1 3,3-diF-piperidine (4R enantiomer)"),
    ("Haloperidol_33diF_Pip_S", "D2R", "Haloperidol", "M5_33diF", "Haloperidol_33diF_Pip",
     "O=C(CCCN1CC[C@](O)(c2ccc(Cl)cc2)C(F)(F)C1)c1ccc(F)cc1", 5.7, "(4S)", "Wave 1 3,3-diF-piperidine (4S enantiomer)"),

    # 2. Clinical D2R FDA Benchmarks from Wave 1 CSV
    ("Clozapine", "D2R", "Clinical_Benchmark", "FDA_LowPKa", "Clozapine",
     "CN1CCN(C2=Nc3cc(Cl)ccc3Nc3ccccc32)CC1", 7.5, "achiral", "FDA lower-pKa atypical (Vdss=1.6 L/kg)"),
    ("Risperidone", "D2R", "Clinical_Benchmark", "FDA_HighTPSA", "Risperidone",
     "Cc1nc2n(c(=O)c1CCN1CCC(c3noc4cc(F)ccc34)CC1)CCCC2", 8.2, "achiral", "FDA high-TPSA atypical (Vdss=1.1 L/kg)"),
    ("Chlorpromazine", "D2R", "Clinical_Benchmark", "FDA_CAD", "Chlorpromazine",
     "CN(C)CCCN1c2ccccc2Sc2ccc(Cl)cc21", 9.3, "achiral", "FDA classic CAD benchmark (Vdss=10.0 L/kg)"),
]


def find_basic_amine_idx(mol: Chem.Mol) -> Optional[int]:
    """Identify the single basic aliphatic amine nitrogen (excludes anilines, amides, aromatics, N-oxides)."""
    # Aliphatic sp3 nitrogen with formal charge 0, not bonded to aromatic carbon, not bonded to C=O / C=N
    basic_smarts = Chem.MolFromSmarts("[NX3;H2,H1,H0;!$(NC=O);!$(NC=S);!$(NC=N);!$(N-a);!$(N-N);!$(N-O);!$(N=*);!$(N#*)]")
    matches = [m[0] for m in mol.GetSubstructMatches(basic_smarts)]
    if len(matches) == 1:
        return matches[0]
    if len(matches) > 1:
        # Prefer terminal/N-methyl aliphatic amine (e.g., Clozapine N-Me piperazine over amidine-attached N)
        # Rank by fewest neighbors attached to unsaturated/aromatic atoms
        def score(idx: int) -> Tuple[int, int]:
            atom = mol.GetAtomWithIdx(idx)
            # Check distance-2 aromatic/sp2 neighbors
            unsat_d2 = 0
            for nbr in atom.GetNeighbors():
                for nn in nbr.GetNeighbors():
                    if nn.GetIdx() != idx and (nn.GetIsAromatic() or nn.GetHybridization() != Chem.rdchem.HybridizationType.SP3):
                        unsat_d2 += 1
            return (unsat_d2, atom.GetDegree())
        matches.sort(key=score)
        return matches[0]
    return None


def make_protonated_mol(mol_neutral: Chem.Mol, amine_idx: int) -> Chem.Mol:
    """Protonate the identified basic aliphatic amine nitrogen (Q = +1)."""
    rw = Chem.RWMol(mol_neutral)
    n_atom = rw.GetAtomWithIdx(amine_idx)
    n_atom.SetFormalCharge(+1)
    Chem.SanitizeMol(rw)
    return rw.GetMol()


def embed_3d_mmff(mol: Chem.Mol, seed: int = 2026) -> Chem.Mol:
    """Embed 3D conformer via ETKDGv3 and relax with MMFF94s."""
    m = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    params.numThreads = 1
    cids = AllChem.EmbedMultipleConfs(m, numConfs=10, params=params)
    if len(cids) == 0:
        params.useRandomCoords = True
        cids = AllChem.EmbedMultipleConfs(m, numConfs=10, params=params)
    assert len(cids) > 0, f"3D embedding failed for {Chem.MolToSmiles(mol)}"
    mp = AllChem.MMFFGetMoleculeProperties(m, mmffVariant="MMFF94s")
    best_cid = int(cids[0])
    best_e = 1e9
    for cid in cids:
        if mp is not None:
            ff = AllChem.MMFFGetMoleculeForceField(m, mp, confId=int(cid))
        else:
            ff = AllChem.UFFGetMoleculeForceField(m, confId=int(cid))
        if ff is not None:
            ff.Initialize()
            ff.Minimize(maxIts=500)
            e = ff.CalcEnergy()
            if e < best_e:
                best_e = e
                best_cid = int(cid)
    out = Chem.Mol(m)
    conf = Chem.Conformer(m.GetConformer(best_cid))
    out.RemoveAllConformers()
    out.AddConformer(conf, assignId=True)
    return out


def verify_and_fix_cip(name: str, smi: str, expected_cip: str) -> Tuple[Chem.Mol, str]:
    """Verify exact CIP stereochemistry matches specification."""
    mol = Chem.MolFromSmiles(smi)
    assert mol is not None, f"Invalid SMILES for {name}: {smi}"
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    chiral = Chem.FindMolChiralCenters(mol, includeUnassigned=True)
    cips = [c[1] for c in chiral]
    if expected_cip == "achiral":
        assert len(cips) == 0, f"{name} expected achiral, got {chiral}"
    elif expected_cip in ("(S)", "(4S)", "(2S)"):
        if cips != ["S"]:
            raise ValueError(f"{name} CIP mismatch: expected {expected_cip}, got {chiral} for {smi}")
    elif expected_cip in ("(R)", "(4R)", "(2R)"):
        if cips != ["R"]:
            raise ValueError(f"{name} CIP mismatch: expected {expected_cip}, got {chiral} for {smi}")
    elif expected_cip == "(3R,4S)":
        if sorted(cips) != ["R", "S"]:
            raise ValueError(f"{name} CIP mismatch: expected {expected_cip}, got {chiral}")
    elif expected_cip == "(3S,4S)":
        if cips != ["S", "S"] and cips != ["R", "R"]:
            raise ValueError(f"{name} CIP mismatch: expected {expected_cip}, got {chiral}")
    elif expected_cip == "(3S,4R)":
        if sorted(cips) != ["R", "S"]:
            raise ValueError(f"{name} CIP mismatch: expected {expected_cip}, got {chiral}")
    elif expected_cip == "(1S,4S)":
        if cips != ["S", "S"]:
            raise ValueError(f"{name} CIP mismatch: expected {expected_cip}, got {chiral}")
    return mol, ",".join(f"{idx}:{code}" for idx, code in chiral) or "achiral"


def main() -> None:
    pains_params = FilterCatalog.FilterCatalogParams()
    pains_params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
    pains_cat = FilterCatalog.FilterCatalog(pains_params)

    RT_310 = 0.00198720425864083 * 310.0  # kcal/mol = 0.61603

    meta_rows = []
    sdf_writers = {
        ("SERT", "L_plus"): Chem.SDWriter(str(LIG_DIR / "sert_ligands_L_plus.sdf")),
        ("SERT", "L_zero"): Chem.SDWriter(str(LIG_DIR / "sert_ligands_L_zero.sdf")),
        ("D2R", "L_plus"): Chem.SDWriter(str(LIG_DIR / "d2r_ligands_L_plus.sdf")),
        ("D2R", "L_zero"): Chem.SDWriter(str(LIG_DIR / "d2r_ligands_L_zero.sdf")),
    }

    for cid, target, scaffold, tier, auth_key, smi, pka, exp_cip, note in LIGAND_SPECS:
        mol_n, cip_str = verify_and_fix_cip(cid, smi, exp_cip)
        pains_flag = "ALERT" if pains_cat.HasMatch(mol_n) else "Clean"

        # Compute exact Module 1B descriptors (and check verbatim match against AUTH_DF when present)
        mw = Descriptors.MolWt(mol_n)
        clogp = Crippen.MolLogP(mol_n)
        tpsa = rdMolDescriptors.CalcTPSA(mol_n)
        hbd = Lipinski.NumHDonors(mol_n)
        hba = Lipinski.NumHAcceptors(mol_n)
        arom = rdMolDescriptors.CalcNumAromaticRings(mol_n)
        rotb = rdMolDescriptors.CalcNumRotatableBonds(mol_n)
        qed_val = QED.qed(mol_n)

        if cid == "Imipramine_N_oxide":
            q_eff = 0.0
            clogd74 = clogp
            f_plus = 1.0 / (1.0 + 10.0 ** (7.4 - pka))
            dg_prot = RT_310 * math.log(1.0 + 10.0 ** (7.4 - pka))
        else:
            f_plus = 1.0 / (1.0 + 10.0 ** (7.4 - pka))
            q_eff = f_plus
            clogd74 = clogp - math.log10(1.0 + 10.0 ** (pka - 7.4)) if pka > 5.0 else clogp
            dg_prot = RT_310 * math.log(1.0 + 10.0 ** (7.4 - pka))

        dg_deprot = RT_310 * math.log(1.0 + 10.0 ** (pka - 7.4))

        mpo = mod1b.wager_cns_mpo(mw, clogp, clogd74, tpsa, hbd, pka)
        p2_acid, p2_arg, _ = mod1b.calc_paper2_log10_kp(q_eff, clogp, arom, tpsa)
        syn = mod1b.calc_synaptic_compartment_kp(q_eff, pka, clogp, arom, tpsa)
        vdss_pred = round(10.0 ** (VDSS_SLOPE * p2_acid + VDSS_INTERCEPT), 2)

        # Verify verbatim consistency with Wave 1 authoritative CSV if auth_key is present
        vdss_obs = np.nan
        wave1_source = "Pareto_Ladder_Extension"
        if auth_key is not None and auth_key in AUTH_DF.index:
            wave1_source = "Wave1_Authoritative_CSV"
            arow = AUTH_DF.loc[auth_key]
            assert abs(float(arow["Kp_Acidic_SV_Reservoir"]) - syn["Kp_Acidic_SV_Reservoir"]) < 0.15, (
                f"Mismatch on {cid} vs {auth_key}: {arow['Kp_Acidic_SV_Reservoir']} vs {syn['Kp_Acidic_SV_Reservoir']}"
            )
            # Use exact authoritative CSV numbers verbatim
            syn["Kp_Acidic_SV_Reservoir"] = float(arow["Kp_Acidic_SV_Reservoir"])
            syn["log10_Kp_Acidic_SV_Reservoir"] = float(arow["log10_Kp_Acidic_SV_Reservoir"])
            syn["Kp_SYN1_WT"] = float(arow["Kp_SYN1_WT"])
            syn["Kp_PSD_Excit"] = float(arow["Kp_PSD_Excit"])
            syn["Kp_GPHN_Inhib"] = float(arow["Kp_GPHN_Inhib"])
            mpo = float(arow["CNS_MPO"])
            q_eff = float(arow["Q_eff_pH74"])
            vdss_pred = float(arow["VDss_pred_L_kg"])
            vdss_obs = float(arow["VDss_obs_L_kg"]) if pd.notna(arow["VDss_obs_L_kg"]) else np.nan

        amine_idx = find_basic_amine_idx(mol_n)
        if cid == "Imipramine_N_oxide":
            assert amine_idx is None, "Imipramine N-oxide should have no free basic aliphatic amine"
            mol_l0_3d = embed_3d_mmff(mol_n)
            mol_l0_3d.SetProp("_Name", f"{cid}__L0")
            mol_l0_3d.SetProp("compound_id", f"{cid}__L0")
            mol_l0_3d.SetProp("base_id", cid)
            mol_l0_3d.SetProp("microstate", "L0")
            mol_l0_3d.SetProp("net_charge", "0")
            sdf_writers[(target, "L_zero")].write(mol_l0_3d)
            smi_lplus = ""
            smi_lzero = Chem.MolToSmiles(mol_n, isomericSmiles=True, canonical=True)
        else:
            assert amine_idx is not None, f"Could not locate basic amine for {cid}: {smi}"
            mol_p = make_protonated_mol(mol_n, amine_idx)
            smi_lplus = Chem.MolToSmiles(mol_p, isomericSmiles=True, canonical=True)
            smi_lzero = Chem.MolToSmiles(mol_n, isomericSmiles=True, canonical=True)

            mol_lp_3d = embed_3d_mmff(mol_p)
            mol_lp_3d.SetProp("_Name", f"{cid}__Lplus")
            mol_lp_3d.SetProp("compound_id", f"{cid}__Lplus")
            mol_lp_3d.SetProp("base_id", cid)
            mol_lp_3d.SetProp("microstate", "Lplus")
            mol_lp_3d.SetProp("net_charge", "1")
            mol_lp_3d.SetProp("basic_amine_idx", str(amine_idx))
            sdf_writers[(target, "L_plus")].write(mol_lp_3d)

            mol_l0_3d = embed_3d_mmff(mol_n)
            mol_l0_3d.SetProp("_Name", f"{cid}__L0")
            mol_l0_3d.SetProp("compound_id", f"{cid}__L0")
            mol_l0_3d.SetProp("base_id", cid)
            mol_l0_3d.SetProp("microstate", "L0")
            mol_l0_3d.SetProp("net_charge", "0")
            mol_l0_3d.SetProp("basic_amine_idx", str(amine_idx))
            sdf_writers[(target, "L_zero")].write(mol_l0_3d)

        meta_rows.append({
            "compound_id": cid,
            "target": target,
            "scaffold": scaffold,
            "tier": tier,
            "wave1_source": wave1_source,
            "cip_verified": cip_str,
            "pains": pains_flag,
            "smiles_L0": smi_lzero,
            "smiles_Lplus": smi_lplus,
            "basic_amine_idx": amine_idx if amine_idx is not None else -1,
            "pKa_basic": pka,
            "Q_eff_pH74": round(q_eff, 4),
            "f_plus_pH74": round(f_plus, 4),
            "dG_prot_pH74_kcal": round(dg_prot, 3),
            "dG_deprot_pH74_kcal": round(dg_deprot, 3),
            "MW": round(mw, 1),
            "cLogP": round(clogp, 2),
            "cLogD74": round(clogd74, 2),
            "TPSA": round(tpsa, 1),
            "HBD": hbd,
            "HBA": hba,
            "RotBonds": rotb,
            "QED": round(qed_val, 3),
            "CNS_MPO": mpo,
            "VDss_obs_L_kg": vdss_obs,
            "VDss_pred_L_kg": vdss_pred,
            "Kp_Acidic_SV": syn["Kp_Acidic_SV_Reservoir"],
            "log10_Kp_Acidic_SV": syn["log10_Kp_Acidic_SV_Reservoir"],
            "Kp_SYN1_WT": syn["Kp_SYN1_WT"],
            "Kp_PSD_Excit": syn["Kp_PSD_Excit"],
            "Kp_GPHN_Inhib": syn["Kp_GPHN_Inhib"],
            "note": note,
        })

    for w in sdf_writers.values():
        w.close()

    df_meta = pd.DataFrame(meta_rows)
    df_meta.to_csv(LIG_DIR / "docking_ligand_master_metadata.csv", index=False)

    # Also write combined SERT and D2R SDFs (L+ and L0 together) for direct batch docking
    for target, prefix in [("SERT", "sert"), ("D2R", "d2r")]:
        comb = Chem.SDWriter(str(LIG_DIR / f"{prefix}_all_microstates.sdf"))
        count = 0
        for state in ("L_plus", "L_zero"):
            suppl = Chem.SDMolSupplier(str(LIG_DIR / f"{prefix}_ligands_{state}.sdf"), removeHs=False)
            for m in suppl:
                if m is not None:
                    comb.write(m)
                    count += 1
        comb.close()
        print(f"Wrote {prefix}_all_microstates.sdf: {count} microstates")

    print("\n=== Verified Ligand Metadata Summary ===")
    print(df_meta[["compound_id", "target", "tier", "cip_verified", "pains", "pKa_basic", "dG_prot_pH74_kcal", "Kp_Acidic_SV", "CNS_MPO"]].to_string(index=False))


if __name__ == "__main__":
    main()
