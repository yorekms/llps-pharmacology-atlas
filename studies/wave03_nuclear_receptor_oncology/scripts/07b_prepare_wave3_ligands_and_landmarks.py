#!/usr/bin/env python3
# /// script
# requires-python = ">=3.10"
# dependencies = [
#     "gemmi",
#     "meeko",
#     "numpy",
#     "openbabel-wheel",
#     "pandas",
#     "rdkit",
# ]
# ///
"""Step 2 of Wave 3 3D Docking Pareto Audit:
1. Re-verify exact pocket landmark coordinates directly on the pH 7.4 OpenMM/PDBFixer
   protonated receptors (3ERT, 1ERR, 7TE7, 5L2S, 7SJ3, 2PIV, 5T8E, 1Z95).
2. Curate, PAINS-screen, and compute Wave 3 Module 3B (4-niche) + Module 3D (MD-coupled
   CALVADOS-2 slab) partitioning across all parent oncology drugs, Wave 3 redesigns,
   NEW Goldilocks pKa 6.6-7.2 ERa analogs, NEW CDK4/6 M7_Morph/33diF_Pip analogs,
   and NEW lower-TPSA / aromatic-anion AR-V7 bioisosteres.
3. Generate matched L+/L0 microstates for ERa & CDK4/6 basic amines and physiological
   anionic/neutral states for AR-LBD ligands, embed 3D ETKDGv3 + aqueous (eps=80)
   MMFF94s conformers, and export Meeko PDBQTs.
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import gemmi
import numpy as np
import pandas as pd
from meeko import MoleculePreparation, PDBQTWriterLegacy
from openbabel import openbabel as ob
from rdkit import Chem
from rdkit.Chem import AllChem, Crippen, Descriptors, FilterCatalog, Lipinski, QED, rdMolDescriptors

ROOT = Path("/home/yorekms/.gemini/antigravity/scratch/llps-pragmatic-simulations/wave03_nuclear_receptor_oncology")
AUDIT_DIR = ROOT / "docking_audit"
REC_DIR = AUDIT_DIR / "receptors"
LIG_DIR = AUDIT_DIR / "ligands"
LIG_DIR.mkdir(parents=True, exist_ok=True)

RT_310 = 0.00198720425864083 * 310.0  # 0.616033 kcal/mol
K_MV = 61.50  # 2.303 RT / F at 310 K


def f_plus_ph74(pka: float) -> float:
    return 1.0 / (1.0 + 10.0 ** (7.4 - pka))


def calc_wave3_partitioning(q_eff: float, clogp: float, arom: int, tpsa: float, fsp3: float) -> Dict[str, float]:
    """Exact Module 3B 4-niche & Module 3D MD-coupled partitioning formulas from Wave 3 scripts 02 & 06."""
    log_kp_med1 = -0.30 + 0.11 * clogp + 0.26 * arom - 0.0015 * max(0.0, tpsa - 55.0) - q_eff * (+20.0 / K_MV)
    log_kp_arntd = -0.28 + 0.10 * clogp + 0.27 * arom - 0.0016 * max(0.0, tpsa - 55.0) - 0.15 * fsp3 - q_eff * (-18.0 / K_MV)
    log_kp_arv7 = -0.26 + 0.10 * clogp + 0.28 * arom - 0.0014 * max(0.0, tpsa - 60.0) - q_eff * (+14.0 / K_MV)
    log_kp_lyso = -0.35 + 0.08 * clogp + 0.28 * arom - 0.0012 * max(0.0, tpsa - 60.0) - q_eff * (-34.0 / K_MV)

    # Exact Module 3D MD-coupled slab partitioning (calvados2_wave3_summary.csv):
    # O1_MED1_ESR1_Human_WT: c_dense=164.03, psi=+7.25 mV
    # O1_MED1_ESR1_Phospho_4pS: c_dense=159.25, psi=+7.95 mV
    # O1_MED1_ESR1_TumorAcidosis_pH64: c_dense=184.43, psi=+11.52 mV
    # O3_AR_V7_TAU5_CE3_MED1: c_dense=220.05, psi=+3.87 mV
    # O3_AR_TAU5_CRPC_6pY: c_dense=95.87, psi=-8.21 mV
    def md_kp(c_den: float, psi_mv: float) -> float:
        ds = min(1.5, max(10.0, c_den) / 200.0)
        logk = (-0.30 + 0.10 * clogp + 0.26 * arom - 0.0015 * max(0.0, tpsa - 55.0)) * ds - q_eff * (psi_mv / K_MV)
        return round(10.0 ** logk, 2)

    return {
        "Kp_MED1_Hub": round(10.0 ** log_kp_med1, 2),
        "Kp_AR_NTD_TAU5": round(10.0 ** log_kp_arntd, 2),
        "Kp_ARV7_MED1": round(10.0 ** log_kp_arv7, 2),
        "Kp_Acid_Lyso": round(10.0 ** log_kp_lyso, 2),
        "MED1_vs_Lyso_Selectivity": round(10.0 ** (log_kp_med1 - log_kp_lyso), 2),
        "MD_Kp_MED1_WT": md_kp(164.03, +7.25),
        "MD_Kp_MED1_4pS": md_kp(159.25, +7.95),
        "MD_Kp_MED1_pH64": md_kp(184.43, +11.52),
        "MD_Kp_ARV7_MED1": md_kp(220.05, +3.87),
        "MD_Kp_AR_TAU5_6pY": md_kp(95.87, -8.21),
    }


def obabel_ph74_charge(smiles: str) -> int:
    conv = ob.OBConversion()
    conv.SetInAndOutFormats("smi", "can")
    mol = ob.OBMol()
    conv.ReadString(mol, smiles)
    mol.AddHydrogens(False, True, 7.4)
    return int(mol.GetTotalCharge())


def verify_protonated_landmarks() -> None:
    """Confirm landmark coordinates directly from the pH 7.4 OpenMM protonated PDBs."""
    pockets = json.loads((REC_DIR / "wave3_pockets.json").read_text())

    def atom_xyz(pdb_path: Path, chain_id: str, resseq: int, aname: str) -> List[float]:
        st = gemmi.read_structure(str(pdb_path))
        for res in st[0][chain_id]:
            if res.seqid.num == resseq:
                a = res.find_atom(aname, "*")
                if a:
                    return [round(a.pos.x, 3), round(a.pos.y, 3), round(a.pos.z, 3)]
        raise ValueError(f"Missing {pdb_path.name} {chain_id}:{resseq}:{aname}")

    for key, pk in pockets.items():
        rp = Path(pk["receptor_pdb"])
        assert rp.exists() and Path(pk["receptor_pdbqt"]).exists(), f"Missing protonated receptor for {key}"
        new_lm = {}
        for lm_key in pk["landmarks"]:
            ch, res_str, aname = lm_key.split("_")
            rnum = int("".join(c for c in res_str if c.isdigit()))
            new_lm[lm_key] = atom_xyz(rp, ch, rnum, aname)
        pk["landmarks"] = new_lm
    (REC_DIR / "wave3_pockets.json").write_text(json.dumps(pockets, indent=2))
    print(f"Verified exact pH 7.4 protonated landmarks for all {len(pockets)} receptors.")


def build_3d_and_pdbqt(full_id: str, smiles_ion: str) -> Tuple[Path, Path, int]:
    mol = Chem.MolFromSmiles(smiles_ion)
    assert mol is not None, f"Failed parsing ionized SMILES for {full_id}: {smiles_ion}"
    net_q = Chem.GetFormalCharge(mol)
    mol_h = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = 20261221
    res = AllChem.EmbedMolecule(mol_h, params)
    if res != 0:
        params.useRandomCoords = True
        res = AllChem.EmbedMolecule(mol_h, params)
    assert res == 0, f"ETKDGv3 failed for {full_id}"
    mp = AllChem.MMFFGetMoleculeProperties(mol_h, mmffVariant="MMFF94s")
    if mp is not None:
        mp.SetMMFFDielectricConstant(80.0)
        ff = AllChem.MMFFGetMoleculeForceField(mol_h, mp)
        if ff is not None:
            ff.Initialize()
            ff.Minimize(maxIts=500)
    mol_h.SetProp("_Name", full_id)
    sdf_p = LIG_DIR / f"{full_id}.sdf"
    w = Chem.SDWriter(str(sdf_p))
    w.write(mol_h)
    w.close()

    prep = MoleculePreparation()
    setups = prep.prepare(mol_h)
    pdbqt_str, is_ok, err = PDBQTWriterLegacy.write_string(setups[0])
    assert is_ok, f"Meeko PDBQT failed for {full_id}: {err}"
    pdbqt_p = LIG_DIR / f"{full_id}.pdbqt"
    pdbqt_p.write_text(pdbqt_str)
    return sdf_p, pdbqt_p, net_q


# Compound Specification Schema:
# (target, scaffold, compound_id, tier, source, neutral_smiles, lplus_or_ion_smiles, pKa_basic, q_eff_condensate, dock_mode, note)
# dock_mode:
#   "Lplus_L0" -> dock BOTH Lplus (protonated amine) and L0 (neutral amine)
#   "Single"   -> dock single physiological microstate (lplus_or_ion_smiles if provided else neutral_smiles)
COMPOUND_SPECS: List[Tuple[str, str, str, str, str, str, Optional[str], Optional[float], float, str, str]] = [
    # ===================== 1A. HUMAN ERa (3ERT, 1.90 A, OHT Pocket) =====================
    ("ERA_3ERT", "4OH_Tamoxifen", "4OH_Tamoxifen", "Parent_Crystal", "Wave3_3B",
     "CC/C(=C(\\c1ccc(O)cc1)c1ccc(OCCN(C)C)cc1)c1ccccc1",
     "CC/C(=C(\\c1ccc(O)cc1)c1ccc(OCC[NH+](C)C)cc1)c1ccccc1",
     8.8, f_plus_ph74(8.8), "Lplus_L0", "Crystal OHT active metabolite (pKa=8.8, f+=0.96)"),
    ("ERA_3ERT", "4OH_Tamoxifen", "4OH_Tamoxifen_M5_CF3", "Redesign_M5", "Wave3_3B",
     "CC/C(=C(\\c1ccc(O)cc1)c1ccc(OCCN(C)CC(F)(F)F)cc1)c1ccccc1",
     "CC/C(=C(\\c1ccc(O)cc1)c1ccc(OCC[NH+](C)CC(F)(F)F)cc1)c1ccccc1",
     4.8, f_plus_ph74(4.8), "Lplus_L0", "Wave 3 M5 N-CH2CF3 (est pKa=4.8, f+=0.003; tests Asp351 cliff)"),
    ("ERA_3ERT", "4OH_Tamoxifen", "4OH_Tamoxifen_M7_Morph", "Redesign_Goldilocks_M7", "New_Goldilocks",
     "CC/C(=C(\\c1ccc(O)cc1)c1ccc(OCCN2CCOCC2)cc1)c1ccccc1",
     "CC/C(=C(\\c1ccc(O)cc1)c1ccc(OCC[NH+]2CCOCC2)cc1)c1ccccc1",
     6.6, f_plus_ph74(6.6), "Lplus_L0", "NEW Goldilocks morpholine (est pKa=6.6, f+=0.14)"),
    ("ERA_3ERT", "4OH_Tamoxifen", "4OH_Tamoxifen_M6_FAzet", "Redesign_Goldilocks_M6", "New_Goldilocks",
     "CC/C(=C(\\c1ccc(O)cc1)c1ccc(OCCN2CC(F)C2)cc1)c1ccccc1",
     "CC/C(=C(\\c1ccc(O)cc1)c1ccc(OCC[NH+]2CC(F)C2)cc1)c1ccccc1",
     6.8, f_plus_ph74(6.8), "Lplus_L0", "NEW Goldilocks 3-fluoroazetidine (est pKa=6.8, f+=0.20, compact)"),
    ("ERA_3ERT", "4OH_Tamoxifen", "4OH_Tamoxifen_M6_3FPip_S", "Redesign_Goldilocks_M6", "New_Goldilocks",
     "CC/C(=C(\\c1ccc(O)cc1)c1ccc(OCCN2CCC[C@@H](F)C2)cc1)c1ccccc1",
     "CC/C(=C(\\c1ccc(O)cc1)c1ccc(OCC[NH+]2CCC[C@@H](F)C2)cc1)c1ccccc1",
     7.2, f_plus_ph74(7.2), "Lplus_L0", "NEW Goldilocks (3S)-3-fluoropiperidine (est pKa=7.2, f+=0.39)"),
    ("ERA_3ERT", "4OH_Tamoxifen", "4OH_Tamoxifen_M6_2FEt", "Redesign_Goldilocks_M6", "New_Goldilocks",
     "CC/C(=C(\\c1ccc(O)cc1)c1ccc(OCCN(C)CCF)cc1)c1ccccc1",
     "CC/C(=C(\\c1ccc(O)cc1)c1ccc(OCC[NH+](C)CCF)cc1)c1ccccc1",
     6.9, f_plus_ph74(6.9), "Lplus_L0", "NEW Goldilocks N-methyl-N-(2-fluoroethyl) (est pKa=6.9, f+=0.24)"),
    ("ERA_3ERT", "Tamoxifen", "Tamoxifen", "Parent_Prodrug", "Wave3_3B",
     "CC/C(=C(\\c1ccccc1)c1ccc(OCCN(C)C)cc1)c1ccccc1",
     "CC/C(=C(\\c1ccccc1)c1ccc(OCC[NH+](C)C)cc1)c1ccccc1",
     8.8, f_plus_ph74(8.8), "Lplus_L0", "Parent prodrug SERM (lacks 4-OH Glu353/Arg394 phenol)"),
    ("ERA_3ERT", "Tamoxifen", "Tamoxifen_M5_CF3", "Redesign_M5", "Wave3_3B",
     "CC/C(=C(\\c1ccccc1)c1ccc(OCCN(C)CC(F)(F)F)cc1)c1ccccc1",
     "CC/C(=C(\\c1ccccc1)c1ccc(OCC[NH+](C)CC(F)(F)F)cc1)c1ccccc1",
     4.8, f_plus_ph74(4.8), "Lplus_L0", "Wave 3 Tamoxifen M5 N-CH2CF3 prodrug"),
    ("ERA_3ERT", "Tamoxifen", "Tamoxifen_M7_Morph", "Redesign_Goldilocks_M7", "New_Goldilocks",
     "CC/C(=C(\\c1ccccc1)c1ccc(OCCN2CCOCC2)cc1)c1ccccc1",
     "CC/C(=C(\\c1ccccc1)c1ccc(OCC[NH+]2CCOCC2)cc1)c1ccccc1",
     6.6, f_plus_ph74(6.6), "Lplus_L0", "NEW Goldilocks Tamoxifen morpholine prodrug"),
    ("ERA_3ERT", "4OH_Tamoxifen", "Endoxifen", "Parent_Clinical", "Wave3_3B",
     "CC/C(=C(\\c1ccc(O)cc1)c1ccc(OCCNC)cc1)c1ccccc1",
     "CC/C(=C(\\c1ccc(O)cc1)c1ccc(OCC[NH2+]C)cc1)c1ccccc1",
     9.1, f_plus_ph74(9.1), "Lplus_L0", "CYP2D6 active secondary-amine metabolite (pKa=9.1)"),
    ("ERA_3ERT", "Fulvestrant", "Fulvestrant", "Parent_Clinical_Neutral", "Wave3_3B",
     "C[C@]12CC[C@H]3[C@H]([C@@H]1CC[C@@H]2O)[C@@H](CC4=C3C=CC(=C4)O)CCCCCCCCCS(=O)CCCC(C(F)(F)F)(F)F",
     None, None, 0.0, "Single", "Clinical neutral SERD (Q=0, steric H12 disruptor, no Asp351 salt bridge)"),
    ("ERA_3ERT", "Bazedoxifene", "Bazedoxifene_3ERT", "Parent_Clinical", "Wave3_3B",
     "Cc1c(-c2ccc(O)cc2)n(Cc2ccc(OCCN3CCCCCC3)cc2)c2ccc(O)cc12",
     "Cc1c(-c2ccc(O)cc2)n(Cc2ccc(OCC[NH+]3CCCCCC3)cc2)c2ccc(O)cc12",
     9.1, f_plus_ph74(9.1), "Lplus_L0", "Clinical indole SERM cross-docked in 3ERT (Lombardo Vdss=15.4 L/kg)"),

    # ===================== 1B. HUMAN ERa (1ERR, 2.60 A, RAL Pocket) =====================
    ("ERA_1ERR", "Raloxifene", "Raloxifene", "Parent_Crystal", "Wave3_3B",
     "O=C(c1ccc(OCCN2CCCCC2)cc1)c1c(-c2ccc(O)cc2)sc2cc(O)ccc12",
     "O=C(c1ccc(OCC[NH+]2CCCCC2)cc1)c1c(-c2ccc(O)cc2)sc2cc(O)ccc12",
     9.0, f_plus_ph74(9.0), "Lplus_L0", "Crystal RAL parent (pKa=9.0, Asp351=2.66 A in 1ERR)"),
    ("ERA_1ERR", "Raloxifene", "Raloxifene_33diF_Pip", "Redesign_33diF_Pip", "Wave3_3B",
     "O=C(c1ccc(OCCN2CCCC(F)(F)C2)cc1)c1c(-c2ccc(O)cc2)sc2cc(O)ccc12",
     "O=C(c1ccc(OCC[NH+]2CCCC(F)(F)C2)cc1)c1c(-c2ccc(O)cc2)sc2cc(O)ccc12",
     5.8, f_plus_ph74(5.8), "Lplus_L0", "Wave 3 pharmacophore-intact beta-3,3-difluoropiperidine (est pKa=5.8)"),
    ("ERA_1ERR", "Raloxifene", "Raloxifene_M7_Morph", "Redesign_Goldilocks_M7", "New_Goldilocks",
     "O=C(c1ccc(OCCN2CCOCC2)cc1)c1c(-c2ccc(O)cc2)sc2cc(O)ccc12",
     "O=C(c1ccc(OCC[NH+]2CCOCC2)cc1)c1c(-c2ccc(O)cc2)sc2cc(O)ccc12",
     6.6, f_plus_ph74(6.6), "Lplus_L0", "NEW Goldilocks morpholine (est pKa=6.6, QED 0.370)"),
    ("ERA_1ERR", "Raloxifene", "Raloxifene_M6_FAzet", "Redesign_Goldilocks_M6", "New_Goldilocks",
     "O=C(c1ccc(OCCN2CC(F)C2)cc1)c1c(-c2ccc(O)cc2)sc2cc(O)ccc12",
     "O=C(c1ccc(OCC[NH+]2CC(F)C2)cc1)c1c(-c2ccc(O)cc2)sc2cc(O)ccc12",
     6.8, f_plus_ph74(6.8), "Lplus_L0", "NEW Goldilocks 3-fluoroazetidine (est pKa=6.8, compact)"),
    ("ERA_1ERR", "Raloxifene", "Raloxifene_M6_3FPip_S", "Redesign_Goldilocks_M6", "New_Goldilocks",
     "O=C(c1ccc(OCCN2CCC[C@@H](F)C2)cc1)c1c(-c2ccc(O)cc2)sc2cc(O)ccc12",
     "O=C(c1ccc(OCC[NH+]2CCC[C@@H](F)C2)cc1)c1c(-c2ccc(O)cc2)sc2cc(O)ccc12",
     7.2, f_plus_ph74(7.2), "Lplus_L0", "NEW Goldilocks (3S)-3-fluoropiperidine (est pKa=7.2)"),
    ("ERA_1ERR", "Raloxifene", "Raloxifene_M6_3FPip_R", "Redesign_Goldilocks_M6", "New_Goldilocks",
     "O=C(c1ccc(OCCN2CCC[C@H](F)C2)cc1)c1c(-c2ccc(O)cc2)sc2cc(O)ccc12",
     "O=C(c1ccc(OCC[NH+]2CCC[C@H](F)C2)cc1)c1c(-c2ccc(O)cc2)sc2cc(O)ccc12",
     7.2, f_plus_ph74(7.2), "Lplus_L0", "NEW Goldilocks (3R)-3-fluoropiperidine enantioselectivity control"),
    ("ERA_1ERR", "Bazedoxifene", "Bazedoxifene_1ERR", "Parent_Clinical", "Wave3_3B",
     "Cc1c(-c2ccc(O)cc2)n(Cc2ccc(OCCN3CCCCCC3)cc2)c2ccc(O)cc12",
     "Cc1c(-c2ccc(O)cc2)n(Cc2ccc(OCC[NH+]3CCCCCC3)cc2)c2ccc(O)cc12",
     9.1, f_plus_ph74(9.1), "Lplus_L0", "Clinical indole SERM in 1ERR benzothiophene pocket"),

    # ===================== 1C. HUMAN ERa (7TE7, 1.85 A, Elacestrant I0V Pocket) =====================
    ("ERA_7TE7", "Elacestrant", "Elacestrant", "Parent_Crystal", "Wave3_3B",
     "CCNCCc1ccc(CN(CC)c2cc(OC)ccc2[C@@H]2CCc3cc(O)ccc3C2)cc1",
     "CC[NH2+]CCc1ccc(CN(CC)c2cc(OC)ccc2[C@@H]2CCc3cc(O)ccc3C2)cc1",
     9.8, f_plus_ph74(9.8), "Lplus_L0", "Crystal I0V FDA oral SERD (pKa=9.8, Asp351=2.57 A in 7TE7)"),
    ("ERA_7TE7", "Elacestrant", "Elacestrant_M5_CF3", "Redesign_M5", "Wave3_3B",
     "CCN(Cc1ccc(CCNCC(F)(F)F)cc1)c1cc(OC)ccc1[C@@H]1CCc2cc(O)ccc2C1",
     "CCN(Cc1ccc(CC[NH2+]CC(F)(F)F)cc1)c1cc(OC)ccc1[C@@H]1CCc2cc(O)ccc2C1",
     5.2, f_plus_ph74(5.2), "Lplus_L0", "Wave 3 M5 N-CH2CF3 oral SERD (est pKa=5.2, retains sec-NH)"),
    ("ERA_7TE7", "Elacestrant", "Elacestrant_M7_Morph", "Redesign_Goldilocks_M7", "New_Goldilocks",
     "CCN(Cc1ccc(CCN2CCOCC2)cc1)c1cc(OC)ccc1[C@@H]1CCc2cc(O)ccc2C1",
     "CCN(Cc1ccc(CC[NH+]2CCOCC2)cc1)c1cc(OC)ccc1[C@@H]1CCc2cc(O)ccc2C1",
     6.6, f_plus_ph74(6.6), "Lplus_L0", "NEW Goldilocks morpholine (est pKa=6.6, QED 0.416)"),
    ("ERA_7TE7", "Elacestrant", "Elacestrant_M6_FAzet", "Redesign_Goldilocks_M6", "New_Goldilocks",
     "CCN(Cc1ccc(CCN2CC(F)C2)cc1)c1cc(OC)ccc1[C@@H]1CCc2cc(O)ccc2C1",
     "CCN(Cc1ccc(CC[NH+]2CC(F)C2)cc1)c1cc(OC)ccc1[C@@H]1CCc2cc(O)ccc2C1",
     6.8, f_plus_ph74(6.8), "Lplus_L0", "NEW Goldilocks 3-fluoroazetidine (est pKa=6.8, QED 0.407)"),
    ("ERA_7TE7", "Elacestrant", "Elacestrant_M6_2FEt_Sec", "Redesign_Goldilocks_M6", "New_Goldilocks",
     "CCN(Cc1ccc(CCNCCF)cc1)c1cc(OC)ccc1[C@@H]1CCc2cc(O)ccc2C1",
     "CCN(Cc1ccc(CC[NH2+]CCF)cc1)c1cc(OC)ccc1[C@@H]1CCc2cc(O)ccc2C1",
     7.1, f_plus_ph74(7.1), "Lplus_L0", "NEW Goldilocks secondary N-(2-fluoroethyl) (pKa=7.1, retains NH2+ donor!)"),
    ("ERA_7TE7", "Elacestrant", "Elacestrant_M6_22diFEt_Sec", "Redesign_Goldilocks_M6", "New_Goldilocks",
     "CCN(Cc1ccc(CCNCC(F)F)cc1)c1cc(OC)ccc1[C@@H]1CCc2cc(O)ccc2C1",
     "CCN(Cc1ccc(CC[NH2+]CC(F)F)cc1)c1cc(OC)ccc1[C@@H]1CCc2cc(O)ccc2C1",
     6.0, f_plus_ph74(6.0), "Lplus_L0", "NEW secondary N-(2,2-difluoroethyl) (est pKa=6.0, retains NH2+ donor)"),

    # ===================== 2A. HUMAN CDK6 (5L2S, 2.27 A, 6ZV Abemaciclib) =====================
    ("CDK6_5L2S", "Abemaciclib", "Abemaciclib_CDK6", "Parent_Crystal", "Wave3_3B",
     "CCN1CCN(Cc2ccc(Nc3ncc(F)c(-c4cc(F)c5nc(C)n(C(C)C)c5c4)n3)nc2)CC1",
     "CC[NH+]1CCN(Cc2ccc(Nc3ncc(F)c(-c4cc(F)c5nc(C)n(C(C)C)c5c4)n3)nc2)CC1",
     8.3, 2.0, "Lplus_L0", "Crystal 6ZV parent (pKa1=8.3; lysosomal dication Q=+2, Kp_Lyso=178.9x)"),
    ("CDK6_5L2S", "Abemaciclib", "Abemaciclib_M7_Morph_CDK6", "Redesign_M7", "Wave3_3B",
     "Cc1nc2c(F)cc(-c3nc(Nc4ccc(CN5CCOCC5)cn4)ncc3F)cc2n1C(C)C",
     "Cc1nc2c(F)cc(-c3nc(Nc4ccc(C[NH+]5CCOCC5)cn4)ncc3F)cc2n1C(C)C",
     6.5, 0.0, "Lplus_L0", "Wave 3 hero M7 morpholine (Q=0, 62x selectivity, QED 0.432)"),
    ("CDK6_5L2S", "Abemaciclib", "Abemaciclib_33diF_Pip_CDK6", "Redesign_33diF_Pip", "New_Docking_Audit",
     "Cc1nc2c(F)cc(-c3nc(Nc4ccc(CN5CCCC(F)(F)C5)cn4)ncc3F)cc2n1C(C)C",
     None, 5.7, 0.0, "Single", "NEW endocyclic 3,3-difluoropiperidine CDK4/6i (pKa=5.7, Q=0)"),
    ("CDK6_5L2S", "Palbociclib", "Palbociclib_CDK6", "Parent_Clinical", "Wave3_3B",
     "CC(=O)c1c(C)c2cnc(Nc3ccc(N4CCNCC4)cn3)nc2n(C2CCCC2)c1=O",
     "CC(=O)c1c(C)c2cnc(Nc3ccc(N4CC[NH2+]CC4)cn3)nc2n(C2CCCC2)c1=O",
     8.8, 1.0, "Single", "Clinical monocation CDK4/6i parent (Q=+1)"),
    ("CDK6_5L2S", "Palbociclib", "Palbociclib_M5_CF3_CDK6", "Redesign_M5", "Wave3_3B",
     "CC(=O)c1c(C)c2cnc(Nc3ccc(N4CCN(CC(F)(F)F)CC4)cn3)nc2n(C2CCCC2)c1=O",
     None, 5.2, 0.0, "Single", "Wave 3 Palbociclib M5 N-CH2CF3 (Q=0)"),
    ("CDK6_5L2S", "Palbociclib", "Palbociclib_M7_Morph_CDK6", "Redesign_M7", "New_Docking_Audit",
     "CC(=O)c1c(C)c2cnc(Nc3ccc(N4CCOCC4)cn3)nc2n(C2CCCC2)c1=O",
     None, 6.5, 0.0, "Single", "NEW compact Palbociclib morpholine (Q=0, QED 0.593 > parent 0.575!)"),
    ("CDK6_5L2S", "Ribociclib", "Ribociclib_CDK6", "Parent_Clinical", "Wave3_3B",
     "CN(C)C(=O)c1cc2cnc(Nc3ccc(N4CCNCC4)cn3)nc2n1C1CCCC1",
     "CN(C)C(=O)c1cc2cnc(Nc3ccc(N4CC[NH2+]CC4)cn3)nc2n1C1CCCC1",
     8.9, 1.0, "Single", "Clinical polar CDK4/6i parent (Q=+1)"),
    ("CDK6_5L2S", "Ribociclib", "Ribociclib_M7_Morph_CDK6", "Redesign_M7", "New_Docking_Audit",
     "CN(C)C(=O)c1cc2cnc(Nc3ccc(N4CCOCC4)cn3)nc2n1C1CCCC1",
     None, 6.5, 0.0, "Single", "NEW compact Ribociclib morpholine (Q=0, QED 0.658!)"),

    # ===================== 2B. HUMAN CDK4 (7SJ3, 2.51 A, 6ZV Abemaciclib + Cyclin D3) =====================
    ("CDK4_7SJ3", "Abemaciclib", "Abemaciclib_CDK4", "Parent_Crystal", "Wave3_3B",
     "CCN1CCN(Cc2ccc(Nc3ncc(F)c(-c4cc(F)c5nc(C)n(C(C)C)c5c4)n3)nc2)CC1",
     "CC[NH+]1CCN(Cc2ccc(Nc3ncc(F)c(-c4cc(F)c5nc(C)n(C(C)C)c5c4)n3)nc2)CC1",
     8.3, 2.0, "Lplus_L0", "Crystal 6ZV in active CDK4-Cyclin D3 (replaces apo 2W96)"),
    ("CDK4_7SJ3", "Abemaciclib", "Abemaciclib_M7_Morph_CDK4", "Redesign_M7", "Wave3_3B",
     "Cc1nc2c(F)cc(-c3nc(Nc4ccc(CN5CCOCC5)cn4)ncc3F)cc2n1C(C)C",
     "Cc1nc2c(F)cc(-c3nc(Nc4ccc(C[NH+]5CCOCC5)cn4)ncc3F)cc2n1C(C)C",
     6.5, 0.0, "Lplus_L0", "Wave 3 hero M7 morpholine in active CDK4-Cyclin D3"),
    ("CDK4_7SJ3", "Abemaciclib", "Abemaciclib_33diF_Pip_CDK4", "Redesign_33diF_Pip", "New_Docking_Audit",
     "Cc1nc2c(F)cc(-c3nc(Nc4ccc(CN5CCCC(F)(F)C5)cn4)ncc3F)cc2n1C(C)C",
     None, 5.7, 0.0, "Single", "NEW endocyclic 3,3-difluoropiperidine in active CDK4-Cyclin D3"),
    ("CDK4_7SJ3", "Palbociclib", "Palbociclib_CDK4", "Parent_Clinical", "Wave3_3B",
     "CC(=O)c1c(C)c2cnc(Nc3ccc(N4CCNCC4)cn3)nc2n(C2CCCC2)c1=O",
     "CC(=O)c1c(C)c2cnc(Nc3ccc(N4CC[NH2+]CC4)cn3)nc2n(C2CCCC2)c1=O",
     8.8, 1.0, "Single", "Clinical monocation in active CDK4-Cyclin D3"),
    ("CDK4_7SJ3", "Palbociclib", "Palbociclib_M5_CF3_CDK4", "Redesign_M5", "Wave3_3B",
     "CC(=O)c1c(C)c2cnc(Nc3ccc(N4CCN(CC(F)(F)F)CC4)cn3)nc2n(C2CCCC2)c1=O",
     None, 5.2, 0.0, "Single", "Wave 3 Palbociclib M5 in active CDK4-Cyclin D3"),
    ("CDK4_7SJ3", "Palbociclib", "Palbociclib_M7_Morph_CDK4", "Redesign_M7", "New_Docking_Audit",
     "CC(=O)c1c(C)c2cnc(Nc3ccc(N4CCOCC4)cn3)nc2n(C2CCCC2)c1=O",
     None, 6.5, 0.0, "Single", "NEW compact Palbociclib morpholine in active CDK4-Cyclin D3"),
    ("CDK4_7SJ3", "Ribociclib", "Ribociclib_CDK4", "Parent_Clinical", "Wave3_3B",
     "CN(C)C(=O)c1cc2cnc(Nc3ccc(N4CCNCC4)cn3)nc2n1C1CCCC1",
     "CN(C)C(=O)c1cc2cnc(Nc3ccc(N4CC[NH2+]CC4)cn3)nc2n1C1CCCC1",
     8.9, 1.0, "Single", "Clinical polar CDK4/6i in active CDK4-Cyclin D3"),
    ("CDK4_7SJ3", "Ribociclib", "Ribociclib_M7_Morph_CDK4", "Redesign_M7", "New_Docking_Audit",
     "CN(C)C(=O)c1cc2cnc(Nc3ccc(N4CCOCC4)cn3)nc2n1C1CCCC1",
     None, 6.5, 0.0, "Single", "NEW compact Ribociclib morpholine in active CDK4-Cyclin D3"),

    # ===================== 3A. HUMAN AR-LBD W741L (1Z95, 1.80 A, Expanded Nonsteroidal Antiandrogen) =====================
    ("ARLBD_1Z95", "Bicalutamide", "Bicalutamide_R", "Parent_Crystal", "Wave3_3B",
     "C[C@](CS(=O)(=O)c1ccc(F)cc1)(C(=O)Nc1ccc(C#N)c(C(F)(F)F)c1)O",
     None, None, 0.0, "Single", "Crystal 198 (R)-Bicalutamide reference in 1Z95"),
    ("ARLBD_1Z95", "DHT", "DHT_1Z95", "Endogenous_Control", "Crystal_2PIV",
     "C[C@]12CCC(=O)C[C@@H]1CC[C@@H]3[C@@H]2CC[C@]4([C@H]3CC[C@@H]4O)C",
     None, None, 0.0, "Single", "Endogenous steroid control in 1Z95"),
    ("ARLBD_1Z95", "Enzalutamide", "Enzalutamide", "Parent_Clinical", "Wave3_3B",
     "CNC(=O)c1ccc(N2C(=S)N(c3ccc(C#N)c(C(F)(F)F)c3)C(=O)C2(C)C)cc1F",
     None, None, 0.0, "Single", "Parent 2nd-gen CRPC AR-LBD antagonist (Q=0, MD_ARV7=4.43x)"),
    ("ARLBD_1Z95", "Enzalutamide", "Enzalutamide_M4_cMod", "Redesign_M4", "Wave3_3B",
     "CNC(=O)c1ccc(N2C(=S)N(c3ccc(C#N)c(C(F)(F)F)c3)C(=O)C23CCC(C(=O)O)C3)cc1F",
     "CNC(=O)c1ccc(N2C(=S)N(c3ccc(C#N)c(C(F)(F)F)c3)C(=O)C23CCC(C(=O)[O-])C3)cc1F",
     None, -1.0, "Single", "Wave 3 M4 spiro-cyclobutyl-COO- (Q=-1, TPSA=113.7, MD_ARV7=4.27x)"),
    ("ARLBD_1Z95", "Enzalutamide", "Enzalutamide_M4_Tetrazole", "Redesign_Bioisostere", "New_Bioisostere",
     "CNC(=O)c1ccc(N2C(=S)N(c3ccc(C#N)c(C(F)(F)F)c3)C(=O)C23CCC(c4nnn[nH]4)C3)cc1F",
     "CNC(=O)c1ccc(N2C(=S)N(c3ccc(C#N)c(C(F)(F)F)c3)C(=O)C23CCC(c4nnn[n-]4)C3)cc1F",
     None, -1.0, "Single", "NEW spiro-cyclobutyl-tetrazolate (Q=-1, +1 arom, MD_ARV7=6.98x!)"),
    ("ARLBD_1Z95", "Enzalutamide", "Enzalutamide_M4_OHIsoxazole", "Redesign_Bioisostere", "New_Bioisostere",
     "CNC(=O)c1ccc(N2C(=S)N(c3ccc(C#N)c(C(F)(F)F)c3)C(=O)C23CCC(c4cc(O)no4)C3)cc1F",
     "CNC(=O)c1ccc(N2C(=S)N(c3ccc(C#N)c(C(F)(F)F)c3)C(=O)C23CCC(c4cc([O-])no4)C3)cc1F",
     None, -1.0, "Single", "NEW spiro-3-OH-isoxazole anion (Q=-1, +1 arom, MD_ARV7=9.70x > EPI-7386!)"),
    ("ARLBD_1Z95", "Enzalutamide", "Enzalutamide_M4_Triflamide", "Redesign_Bioisostere", "New_Bioisostere",
     "CNC(=O)c1ccc(N2C(=S)N(c3ccc(C#N)c(C(F)(F)F)c3)C(=O)C23CCC(NS(=O)(=O)C(F)(F)F)C3)cc1F",
     "CNC(=O)c1ccc(N2C(=S)N(c3ccc(C#N)c(C(F)(F)F)c3)C(=O)C23CCC([N-]S(=O)(=O)C(F)(F)F)C3)cc1F",
     None, -1.0, "Single", "NEW spiro-triflamide anion (Q=-1, lipophilic sulfonamide bioisostere)"),
    ("ARLBD_1Z95", "Enzalutamide", "Enzalutamide_M4_AcylSulfon", "Redesign_Bioisostere", "New_Bioisostere",
     "CNC(=O)c1ccc(N2C(=S)N(c3ccc(C#N)c(C(F)(F)F)c3)C(=O)C23CCC(C(=O)NS(C)(=O)=O)C3)cc1F",
     "CNC(=O)c1ccc(N2C(=S)N(c3ccc(C#N)c(C(F)(F)F)c3)C(=O)C23CCC(C(=O)[N-]S(C)(=O)=O)C3)cc1F",
     None, -1.0, "Single", "NEW spiro-acylsulfonamide anion (Q=-1, TPSA=139.7 high-TPSA comparator)"),
    ("ARLBD_1Z95", "Enzalutamide", "Enzalutamide_Bz_Tetrazole", "Redesign_LowTPSA_Bioisostere", "New_Bioisostere",
     "Fc1cc(N2C(=S)N(c3ccc(C#N)c(C(F)(F)F)c3)C(=O)C2(C)C)ccc1-c1nnn[nH]1",
     "Fc1cc(N2C(=S)N(c3ccc(C#N)c(C(F)(F)F)c3)C(=O)C2(C)C)ccc1-c1nnn[n-]1",
     None, -1.0, "Single", "NEW low-TPSA CONHMe->tetrazolate (TPSA=101.8, MW=475, MD_ARV7=8.58x!)"),
    ("ARLBD_1Z95", "Enzalutamide", "Enzalutamide_Bz_COOH", "Redesign_LowTPSA_Bioisostere", "New_Bioisostere",
     "O=C(O)c1ccc(N2C(=S)N(c3ccc(C#N)c(C(F)(F)F)c3)C(=O)C2(C)C)cc1F",
     "O=C([O-])c1ccc(N2C(=S)N(c3ccc(C#N)c(C(F)(F)F)c3)C(=O)C2(C)C)cc1F",
     None, -1.0, "Single", "NEW lowest-TPSA CONHMe->COO- (M1 metabolite analog, TPSA=84.6, MW=451)"),
    ("ARLBD_1Z95", "Apalutamide", "Apalutamide", "Parent_Clinical", "Wave3_3B",
     "CNC(=O)c1ccc(N2C(=S)N(c3ccc(C#N)c(C(F)(F)F)n3)C(=O)C23CCC3)cc1F",
     None, None, 0.0, "Single", "Parent 2nd-gen pyridyl CRPC antagonist (Q=0)"),
    ("ARLBD_1Z95", "Apalutamide", "Apalutamide_M4_cMod", "Redesign_M4", "Wave3_3B",
     "CNC(=O)c1ccc(N2C(=S)N(c3ccc(C#N)c(C(F)(F)F)n3)C(=O)C23CCC(C(=O)O)C3)cc1F",
     "CNC(=O)c1ccc(N2C(=S)N(c3ccc(C#N)c(C(F)(F)F)n3)C(=O)C23CCC(C(=O)[O-])C3)cc1F",
     None, -1.0, "Single", "Wave 3 Apalutamide M4 carboxylate (Q=-1)"),
    ("ARLBD_1Z95", "Apalutamide", "Apalutamide_M4_Tetrazole", "Redesign_Bioisostere", "New_Bioisostere",
     "CNC(=O)c1ccc(N2C(=S)N(c3ccc(C#N)c(C(F)(F)F)n3)C(=O)C23CCC(c4nnn[nH]4)C3)cc1F",
     "CNC(=O)c1ccc(N2C(=S)N(c3ccc(C#N)c(C(F)(F)F)n3)C(=O)C23CCC(c4nnn[n-]4)C3)cc1F",
     None, -1.0, "Single", "NEW Apalutamide M4 tetrazolate (Q=-1, +1 arom, MD_ARV7=5.70x)"),
    ("ARLBD_1Z95", "Apalutamide", "Apalutamide_M4_OHIsoxazole", "Redesign_Bioisostere", "New_Bioisostere",
     "CNC(=O)c1ccc(N2C(=S)N(c3ccc(C#N)c(C(F)(F)F)n3)C(=O)C23CCC(c4cc(O)no4)C3)cc1F",
     "CNC(=O)c1ccc(N2C(=S)N(c3ccc(C#N)c(C(F)(F)F)n3)C(=O)C23CCC(c4cc([O-])no4)C3)cc1F",
     None, -1.0, "Single", "NEW Apalutamide M4 3-OH-isoxazole anion (Q=-1, +1 arom)"),
    ("ARLBD_1Z95", "Darolutamide", "Darolutamide", "Parent_Clinical", "Wave3_3B",
     "CC(O)c1cc(C(=O)N[C@@H](C)Cn2ccc(-c3ccc(C#N)c(Cl)c3)n2)n[nH]1",
     None, None, 0.0, "Single", "Parent BBB-sparing polar AR-LBD antagonist (Q=0)"),
    ("ARLBD_1Z95", "EPI_7386", "EPI_7386_Masofaniten", "AR_NTD_Control", "Wave3_3B",
     "CC(C)(c1ccc(OCc2ccnc(NS(C)(=O)=O)n2)cc1)c1cc(Cl)c(OCCCl)c(C#N)c1",
     None, None, 0.0, "Single", "Clinical AR-NTD TAU5 binder (non-LBD control; MD_ARV7=9.31x)"),
    ("ARLBD_1Z95", "EPI_7386", "EPI_7386_Triflamide", "AR_NTD_Anionic_Redesign", "New_Bioisostere",
     "CC(C)(c1ccc(OCc2ccnc(NS(=O)(=O)C(F)(F)F)n2)cc1)c1cc(Cl)c(OCCCl)c(C#N)c1",
     "CC(C)(c1ccc(OCc2ccnc([N-]S(=O)(=O)C(F)(F)F)n2)cc1)c1cc(Cl)c(OCCCl)c(C#N)c1",
     None, -1.0, "Single", "NEW zero-dTPSA anionic EPI-7386 triflamide (Q=-1, MD_ARV7=13.49x!)"),

    # ===================== 3B. HUMAN WT AR-LBD (5T8E, 2.71 A, WT Trp741 Steric-Gating Audit) =====================
    ("ARLBD_5T8E", "SARM_77U", "SARM_77U", "Parent_Crystal", "Crystal_5T8E",
     "Cc1c(ccc(c1Cl)C#N)N2CC[C@@H]([C@@H]2C)O",
     None, None, 0.0, "Single", "Crystal 77U WT benzonitrile SARM reference in 5T8E"),
    ("ARLBD_5T8E", "Bicalutamide", "Bicalutamide_R_5T8E", "WT_Gating_Control", "Wave3_3B",
     "C[C@](CS(=O)(=O)c1ccc(F)cc1)(C(=O)Nc1ccc(C#N)c(C(F)(F)F)c1)O",
     None, None, 0.0, "Single", "WT closed-H12 Trp741 steric gating test for Bicalutamide"),
    ("ARLBD_5T8E", "Enzalutamide", "Enzalutamide_5T8E", "WT_Gating_Control", "Wave3_3B",
     "CNC(=O)c1ccc(N2C(=S)N(c3ccc(C#N)c(C(F)(F)F)c3)C(=O)C2(C)C)cc1F",
     None, None, 0.0, "Single", "WT closed-H12 Trp741 steric gating test for Enzalutamide"),
    ("ARLBD_5T8E", "Enzalutamide", "Enzalutamide_M4_cMod_5T8E", "WT_Gating_Control", "Wave3_3B",
     "CNC(=O)c1ccc(N2C(=S)N(c3ccc(C#N)c(C(F)(F)F)c3)C(=O)C23CCC(C(=O)O)C3)cc1F",
     "CNC(=O)c1ccc(N2C(=S)N(c3ccc(C#N)c(C(F)(F)F)c3)C(=O)C23CCC(C(=O)[O-])C3)cc1F",
     None, -1.0, "Single", "WT closed-H12 gating test for M4_cMod"),
    ("ARLBD_5T8E", "Enzalutamide", "Enzalutamide_Bz_Tetrazole_5T8E", "WT_Gating_Control", "New_Bioisostere",
     "Fc1cc(N2C(=S)N(c3ccc(C#N)c(C(F)(F)F)c3)C(=O)C2(C)C)ccc1-c1nnn[nH]1",
     "Fc1cc(N2C(=S)N(c3ccc(C#N)c(C(F)(F)F)c3)C(=O)C2(C)C)ccc1-c1nnn[n-]1",
     None, -1.0, "Single", "WT closed-H12 gating test for Bz_Tetrazole"),
    ("ARLBD_5T8E", "Enzalutamide", "Enzalutamide_Bz_COOH_5T8E", "WT_Gating_Control", "New_Bioisostere",
     "O=C(O)c1ccc(N2C(=S)N(c3ccc(C#N)c(C(F)(F)F)c3)C(=O)C2(C)C)cc1F",
     "O=C([O-])c1ccc(N2C(=S)N(c3ccc(C#N)c(C(F)(F)F)c3)C(=O)C2(C)C)cc1F",
     None, -1.0, "Single", "WT closed-H12 gating test for Bz_COOH"),
    ("ARLBD_5T8E", "Darolutamide", "Darolutamide_5T8E", "WT_Gating_Control", "Wave3_3B",
     "CC(O)c1cc(C(=O)N[C@@H](C)Cn2ccc(-c3ccc(C#N)c(Cl)c3)n2)n[nH]1",
     None, None, 0.0, "Single", "WT closed-H12 gating test for Darolutamide"),

    # ===================== 3C. HUMAN WT AR-LBD (2PIV, 1.95 A, DHT Redock Benchmark) =====================
    ("ARLBD_2PIV", "DHT", "DHT_2PIV", "Parent_Crystal", "Crystal_2PIV",
     "C[C@]12CCC(=O)C[C@@H]1CC[C@@H]3[C@@H]2CC[C@]4([C@H]3CC[C@@H]4O)C",
     None, None, 0.0, "Single", "Crystal DHT reference in 2PIV WT AR-LBD"),
]


def main() -> None:
    verify_protonated_landmarks()

    pains_params = FilterCatalog.FilterCatalogParams()
    pains_params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
    pains_cat = FilterCatalog.FilterCatalog(pains_params)

    meta_rows = []
    micro_rows = []

    for spec in COMPOUND_SPECS:
        tgt, scaf, cid, tier, src, smi_neut, smi_ion, pka, q_eff, dmode, note = spec
        mol_n = Chem.MolFromSmiles(smi_neut)
        assert mol_n is not None, f"Invalid neutral SMILES for {cid}: {smi_neut}"
        can_n = Chem.MolToSmiles(mol_n, isomericSmiles=True)

        mw = round(float(Descriptors.MolWt(mol_n)), 1)
        clogp = round(float(Crippen.MolLogP(mol_n)), 2)
        tpsa = round(float(rdMolDescriptors.CalcTPSA(mol_n)), 1)
        hbd = int(Lipinski.NumHDonors(mol_n))
        hba = int(Lipinski.NumHAcceptors(mol_n))
        arom = int(rdMolDescriptors.CalcNumAromaticRings(mol_n))
        rotb = int(Lipinski.NumRotatableBonds(mol_n))
        fsp3 = round(float(rdMolDescriptors.CalcFractionCSP3(mol_n)), 3)
        qed_v = round(float(QED.qed(mol_n)), 3)
        pains = "FAIL" if pains_cat.HasMatch(mol_n) else "Clean"
        assert pains == "Clean", f"PAINS alert on {cid}!"

        ob_q = obabel_ph74_charge(can_n)
        fp = f_plus_ph74(pka) if pka is not None else np.nan
        dgp = (-RT_310 * math.log(max(fp, 1e-12))) if pka is not None else 0.0
        part = calc_wave3_partitioning(q_eff, clogp, arom, tpsa, fsp3)

        meta_rows.append({
            "target": tgt,
            "scaffold": scaf,
            "compound_id": cid,
            "tier": tier,
            "source": src,
            "dock_mode": dmode,
            "SMILES_neutral": can_n,
            "pKa_basic": pka if pka is not None else np.nan,
            "f_plus_pH74": round(fp, 4) if not np.isnan(fp) else np.nan,
            "dG_prot_pH74_kcal": round(dgp, 3),
            "Q_eff_condensate": round(q_eff, 3),
            "OBabel_Q_pH74": ob_q,
            "MW": mw,
            "cLogP": clogp,
            "TPSA": tpsa,
            "HBD": hbd,
            "HBA": hba,
            "AromRings": arom,
            "RotBonds": rotb,
            "Fsp3": fsp3,
            "QED": qed_v,
            "PAINS": pains,
            **part,
            "note": note,
        })

        if dmode == "Lplus_L0":
            assert smi_ion is not None, f"Missing L+ SMILES for {cid}"
            for mtag, smi_use in [("Lplus", smi_ion), ("L0", can_n)]:
                fid = f"{cid}__{mtag}"
                sdf_p, pdbqt_p, nq = build_3d_and_pdbqt(fid, smi_use)
                micro_rows.append({
                    "target": tgt,
                    "compound_id": cid,
                    "microstate": mtag,
                    "full_id": fid,
                    "net_charge": nq,
                    "smiles_microstate": Chem.MolToSmiles(Chem.MolFromSmiles(smi_use), isomericSmiles=True),
                    "sdf_path": str(sdf_p),
                    "pdbqt_path": str(pdbqt_p),
                })
        else:
            smi_use = smi_ion if smi_ion is not None else can_n
            nq_check = Chem.GetFormalCharge(Chem.MolFromSmiles(smi_use))
            mtag = f"Q{nq_check:+d}" if nq_check != 0 else "L0"
            fid = f"{cid}__{mtag}"
            sdf_p, pdbqt_p, nq = build_3d_and_pdbqt(fid, smi_use)
            micro_rows.append({
                "target": tgt,
                "compound_id": cid,
                "microstate": mtag,
                "full_id": fid,
                "net_charge": nq,
                "smiles_microstate": Chem.MolToSmiles(Chem.MolFromSmiles(smi_use), isomericSmiles=True),
                "sdf_path": str(sdf_p),
                "pdbqt_path": str(pdbqt_p),
            })

    df_meta = pd.DataFrame(meta_rows)
    df_u = pd.DataFrame(micro_rows)
    df_meta.to_csv(LIG_DIR / "wave3_docking_ligand_master_metadata.csv", index=False)
    df_u.to_csv(LIG_DIR / "wave3_docking_microstates_manifest.csv", index=False)
    print(f"Prepared {len(df_meta)} PAINS-clean compound entries ({len(df_u)} 3D microstates) across {df_meta['target'].nunique()} human receptors!")
    print(df_meta.groupby("target").size().to_string())


if __name__ == "__main__":
    main()
