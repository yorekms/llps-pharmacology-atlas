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
"""Step 2 of Wave 4 3D Kinase Docking Pareto Audit:
1. Re-verify exact pocket landmark coordinates directly on all 15 pH 7.4 OpenMM/PDBFixer
   protonated human kinase receptors.
2. Curate, PAINS-screen, and compute authoritative Wave 4 Module 4B (4-niche) & Module 4D
   (explicit CALVADOS-2 MD-coupled slab) partitioning across all clinical TKIs, CMGC splicing
   kinase inhibitors, Wave 4 M5/M7 redesigns, and NEW Goldilocks pKa 6.5-7.2 & neutral-isostere
   upgrades.
3. Generate matched L+/L0 microstates for basic amines (to rigorously audit buried H-bond/salt-
   bridge penalties vs. solvent-exposed exit vectors) and physiological microstates for neutral
   and anionic benchmarks, embed 3D ETKDGv3 + aqueous (eps=80) MMFF94s conformers, and export
   Meeko PDBQTs.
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

ROOT = Path("/home/yorekms/.gemini/antigravity/scratch/llps-pragmatic-simulations/wave04_tki_sponge_cmgc_ph")
RES_W4 = ROOT / "results"
AUDIT_DIR = ROOT / "docking_audit"
REC_DIR = AUDIT_DIR / "receptors"
LIG_DIR = AUDIT_DIR / "ligands"
LIG_DIR.mkdir(parents=True, exist_ok=True)

K_MV = 61.50  # 2.303 RT / F at 310 K


def f_plus(pka: float, ph: float) -> float:
    return 1.0 / (1.0 + 10.0 ** (ph - pka))


def calc_wave4_4niche_and_md_kp(
    q74: float,
    q_lyso: float,
    clogp: float,
    arom: int,
    tpsa: float,
    fsp3: float,
    q_ph64: Optional[float] = None,
) -> Dict[str, float]:
    """Exact Module 4B (script 02) & Module 4D (script 06) partitioning formulas."""
    # Module 4B 4-niche
    log_kp_lyso = -0.35 + 0.08 * clogp + 0.28 * arom - 0.0012 * max(0.0, tpsa - 60.0) - q_lyso * (-35.0 / K_MV)
    log_kp_abl_clk = -0.30 + 0.09 * clogp + 0.27 * arom - 0.0013 * max(0.0, tpsa - 60.0) - q74 * (+22.0 / K_MV)
    log_kp_acid_cmgc = -0.28 + 0.09 * clogp + 0.27 * arom - 0.0013 * max(0.0, tpsa - 60.0) - q74 * (+26.0 / K_MV)
    log_kp_egfr_srpk = -0.32 + 0.09 * clogp + 0.24 * arom - 0.0014 * max(0.0, tpsa - 55.0) - 0.15 * fsp3 - q74 * (-18.0 / K_MV)

    # Module 4D explicit MD-coupled slab partitioning (verbatim calvados2_wave4_summary.csv):
    # K3_ABL1_CIDR_Human_WT_pH74:     c_dense=138.95, psi=+7.68
    # K3_ABL1_CIDR_S972L_ASJ_pH74:    c_dense=194.85, psi=+10.47
    # K3_EGFR_CTail_Active_7pY:       c_dense=101.00, psi=-10.27
    # K3_VEGFR2_KDR_CTail_Human_WT:   c_dense=81.17,  psi=-6.77
    # K1_DYRK1A_Human_Acidosis_pH64:  c_dense=204.06, psi=+7.53
    # K1_CLK1_SRPK1_Acidosis_pH64:    c_dense=345.57, psi=+5.87
    # K2_CLK2_SRPK2_Acidosis_pH64:    c_dense=375.40, psi=-1.42
    q64 = q_ph64 if q_ph64 is not None else (min(q_lyso, q74 + 0.35) if q_lyso > q74 else q74)

    def md_kp(c_den: float, psi_mv: float, q_use: float) -> float:
        ds = min(1.5, max(10.0, c_den) / 200.0)
        lk = (-0.30 + 0.09 * clogp + 0.27 * arom - 0.0013 * max(0.0, tpsa - 60.0)) * ds - q_use * (psi_mv / K_MV)
        return round(10.0 ** lk, 2)

    return {
        "Kp_Acid_Lyso": round(10.0 ** log_kp_lyso, 2),
        "Kp_ABL1_CLK_Hub": round(10.0 ** log_kp_abl_clk, 2),
        "Kp_Warburg_CMGC": round(10.0 ** log_kp_acid_cmgc, 2),
        "Kp_EGFR_SRPK_Hub": round(10.0 ** log_kp_egfr_srpk, 2),
        "Target_to_Lyso_Ratio_CLK": round(10.0 ** (log_kp_acid_cmgc - log_kp_lyso), 3),
        "MD_Kp_ABL1_WT": md_kp(138.95, +7.68, q74),
        "MD_Kp_ABL1_S972L": md_kp(194.85, +10.47, q74),
        "MD_Kp_EGFR_7pY": md_kp(101.00, -10.27, q74),
        "MD_Kp_VEGFR2_WT": md_kp(81.17, -6.77, q74),
        "MD_Kp_DYRK1A_pH64": md_kp(204.06, +7.53, q64),
        "MD_Kp_CLK1_SRPK1_pH64": md_kp(345.57, +5.87, q64),
        "MD_Kp_CLK2_SRPK2_pH64": md_kp(375.40, -1.42, q64),
    }


def obabel_ph74_charge(smiles: str) -> int:
    conv = ob.OBConversion()
    conv.SetInAndOutFormats("smi", "can")
    mol = ob.OBMol()
    conv.ReadString(mol, smiles)
    mol.AddHydrogens(False, True, 7.4)
    return int(mol.GetTotalCharge())


def verify_protonated_landmarks() -> None:
    pockets = json.loads((REC_DIR / "wave4_pockets.json").read_text())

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
        pk["box_size"] = 22.0
    (REC_DIR / "wave4_pockets.json").write_text(json.dumps(pockets, indent=2))
    print(f"Verified exact pH 7.4 protonated landmarks for all {len(pockets)} kinase receptors.")


def build_3d_and_pdbqt(full_id: str, smiles_ion: str) -> Tuple[Path, Path, int]:
    mol = Chem.MolFromSmiles(smiles_ion)
    assert mol is not None, f"Failed parsing SMILES for {full_id}: {smiles_ion}"
    net_q = Chem.GetFormalCharge(mol)
    mol_h = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = 20261224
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
# (target, scaffold, compound_id, wave4_drug_name, tier, source,
#  neutral_smiles, ion_smiles, pKa_basic, q74_override, q_lyso_override, dock_mode, note)
# dock_mode:
#   "Lplus_L0" -> dock BOTH Lplus (protonated amine) and L0 (neutral amine)
#   "Single"   -> dock single physiological microstate (ion_smiles if provided else neutral_smiles)
COMPOUND_SPECS: List[Tuple[str, str, str, Optional[str], str, str, str, Optional[str], Optional[float], Optional[float], Optional[float], str, str]] = [
    # ===================== 1A. HUMAN ABL1 (2HYY, 2.40 A, DFG-out STI Imatinib) =====================
    ("ABL1_2HYY", "Imatinib", "Imatinib", "Imatinib", "Parent_Crystal", "Wave4_4B",
     "Cc1ccc(NC(=O)c2ccc(CN3CCN(C)CC3)cc2)cc1Nc1nccc(-c2cccnc2)n1",
     "Cc1ccc(NC(=O)c2ccc(CN3CC[NH+](C)CC3)cc2)cc1Nc1nccc(-c2cccnc2)n1",
     8.1, None, None, "Lplus_L0", "Crystal STI parent (pKa=8.1; Ile360:O=2.72 A / His361:O=3.12 A H-bond)"),
    ("ABL1_2HYY", "Imatinib", "Imatinib_M7_Morph", "Imatinib_M7_Morph", "Redesign_M7", "Wave4_4B",
     "Cc1ccc(NC(=O)c2ccc(CN3CCOCC3)cc2)cc1Nc1nccc(-c2cccnc2)n1",
     "Cc1ccc(NC(=O)c2ccc(C[NH+]3CCOCC3)cc2)cc1Nc1nccc(-c2cccnc2)n1",
     6.6, None, None, "Lplus_L0", "Wave 4 hero M7 morpholine (QED 0.397, 35.9x sel; tests Ile360:O H-bond)"),
    ("ABL1_2HYY", "Imatinib", "Imatinib_M7_Piperazinone", None, "Redesign_Neutral_HBD", "New_Wave4_3D",
     "Cc1ccc(NC(=O)c2ccc(CN3CC(=O)NCC3)cc2)cc1Nc1nccc(-c2cccnc2)n1",
     "Cc1ccc(NC(=O)c2ccc(C[NH+]3CC(=O)NCC3)cc2)cc1Nc1nccc(-c2cccnc2)n1",
     6.2, f_plus(6.2, 7.4), f_plus(6.2, 5.0), "Lplus_L0", "NEW piperazin-2-one (pKa~6.2 + lactam NH donor)"),
    ("ABL1_2HYY", "Imatinib", "Imatinib_M7_CyclicUrea", None, "Redesign_ZeroBasic_HBD", "New_Wave4_3D",
     "Cc1ccc(NC(=O)c2ccc(CN3CCCNC3=O)cc2)cc1Nc1nccc(-c2cccnc2)n1",
     None, None, 0.0, 0.0, "Single", "NEW 1-benzyl-tetrahydropyrimidin-2-one: truly Q=0 at pH 4.6 + neutral urea NH donor for Ile360:O!"),
    ("ABL1_2HYY", "Imatinib", "Imatinib_M7_Morph3One", None, "Redesign_ZeroBasic_Amide", "New_Wave4_3D",
     "Cc1ccc(NC(=O)c2ccc(CN3C(=O)COCC3)cc2)cc1Nc1nccc(-c2cccnc2)n1",
     None, None, 0.0, 0.0, "Single", "NEW 4-benzylmorpholin-3-one: truly Q=0 at pH 4.6 neutral lactam isostere of M7_Morph!"),
    ("ABL1_2HYY", "Imatinib", "Imatinib_M6_2FEt_Pip", None, "Redesign_Goldilocks_M6", "New_Wave4_3D",
     "Cc1ccc(NC(=O)c2ccc(CN3CCN(CCF)CC3)cc2)cc1Nc1nccc(-c2cccnc2)n1",
     "Cc1ccc(NC(=O)c2ccc(CN3CC[NH+](CCF)CC3)cc2)cc1Nc1nccc(-c2cccnc2)n1",
     6.8, f_plus(6.8, 7.4), f_plus(6.8, 5.0), "Lplus_L0", "NEW Goldilocks N-(2-fluoroethyl)piperazine (est pKa=6.8; preserves distal NH+)"),
    ("ABL1_2HYY", "Imatinib", "Imatinib_M6_3FPip_S", None, "Redesign_Goldilocks_M6", "New_Wave4_3D",
     "Cc1ccc(NC(=O)c2ccc(CN3CCC[C@@H](F)C3)cc2)cc1Nc1nccc(-c2cccnc2)n1",
     "Cc1ccc(NC(=O)c2ccc(C[NH+]3CCC[C@@H](F)C3)cc2)cc1Nc1nccc(-c2cccnc2)n1",
     7.0, f_plus(7.0, 7.4), f_plus(7.0, 5.0), "Lplus_L0", "NEW Goldilocks (3S)-3-fluoropiperidine (est pKa=7.0)"),
    ("ABL1_2HYY", "Imatinib", "Imatinib_M6_33diF_Pip", None, "Redesign_33diF_Pip", "New_Wave4_3D",
     "Cc1ccc(NC(=O)c2ccc(CN3CCCC(F)(F)C3)cc2)cc1Nc1nccc(-c2cccnc2)n1",
     "Cc1ccc(NC(=O)c2ccc(C[NH+]3CCCC(F)(F)C3)cc2)cc1Nc1nccc(-c2cccnc2)n1",
     5.8, f_plus(5.8, 7.4), f_plus(5.8, 5.0), "Lplus_L0", "NEW beta-3,3-difluoropiperidine (est pKa=5.8)"),
    ("ABL1_2HYY", "Nilotinib", "Nilotinib", "Nilotinib", "Clinical_Neutral", "Wave4_4B",
     "Cc1cn(-c2cc(NC(=O)c3ccc(C)c(Nc4nccc(-c5cccnc5)n4)c3)cc(C(F)(F)F)c2)cn1",
     None, None, None, None, "Single", "Clinical neutral Q=0 benchmark (36.4x sel, QED 0.266)"),
    ("ABL1_2HYY", "Ponatinib", "Ponatinib", "Ponatinib", "Parent_Clinical", "Wave4_4B",
     "Cc1ccc(C(=O)Nc2cc(CN3CCN(C)CC3)cc(C(F)(F)F)c2)cc1C#Cc1cnc2cccnn12",
     "Cc1ccc(C(=O)Nc2cc(CN3CC[NH+](C)CC3)cc(C(F)(F)F)c2)cc1C#Cc1cnc2cccnn12",
     8.1, None, None, "Lplus_L0", "3rd-gen T315I TKI (181x lysosomal sponge load)"),
    ("ABL1_2HYY", "Ponatinib", "Ponatinib_M7_Morph", None, "Redesign_M7", "New_Wave4_3D",
     "Cc1ccc(C(=O)Nc2cc(CN3CCOCC3)cc(C(F)(F)F)c2)cc1C#Cc1cnc2cccnn12",
     "Cc1ccc(C(=O)Nc2cc(C[NH+]3CCOCC3)cc(C(F)(F)F)c2)cc1C#Cc1cnc2cccnn12",
     6.6, 0.0, 0.0, "Lplus_L0", "NEW Ponatinib M7 morpholine (pKa~6.6)"),
    ("ABL1_2HYY", "Ponatinib", "Ponatinib_M7_Morph3One", None, "Redesign_ZeroBasic_Amide", "New_Wave4_3D",
     "Cc1ccc(C(=O)Nc2cc(CN3C(=O)COCC3)cc(C(F)(F)F)c2)cc1C#Cc1cnc2cccnn12",
     None, None, 0.0, 0.0, "Single", "NEW Ponatinib morpholin-3-one: truly Q=0 at pH 4.6 (slashes 181x sponge!)"),

    # ===================== 1B. HUMAN ABL1 (3CS9, 2.21 A, DFG-out NIL Nilotinib) =====================
    ("ABL1_3CS9", "Nilotinib", "Nilotinib", "Nilotinib", "Parent_Crystal", "Wave4_4B",
     "Cc1cn(-c2cc(NC(=O)c3ccc(C)c(Nc4nccc(-c5cccnc5)n4)c3)cc(C(F)(F)F)c2)cn1",
     None, None, None, None, "Single", "Crystal NIL neutral Q=0 benchmark"),
    ("ABL1_3CS9", "Imatinib", "Imatinib", "Imatinib", "Parent_Clinical", "Wave4_4B",
     "Cc1ccc(NC(=O)c2ccc(CN3CCN(C)CC3)cc2)cc1Nc1nccc(-c2cccnc2)n1",
     "Cc1ccc(NC(=O)c2ccc(CN3CC[NH+](C)CC3)cc2)cc1Nc1nccc(-c2cccnc2)n1",
     8.1, None, None, "Single", "Cross-docked Imatinib (L+) in Nilotinib 3CS9 pocket"),
    ("ABL1_3CS9", "Imatinib", "Imatinib_M7_Morph", "Imatinib_M7_Morph", "Redesign_M7", "Wave4_4B",
     "Cc1ccc(NC(=O)c2ccc(CN3CCOCC3)cc2)cc1Nc1nccc(-c2cccnc2)n1",
     None, 6.6, None, None, "Single", "Wave 4 M7 morpholine (L0) in 3CS9 pocket"),
    ("ABL1_3CS9", "Imatinib", "Imatinib_M7_Piperazinone", None, "Redesign_Neutral_HBD", "New_Wave4_3D",
     "Cc1ccc(NC(=O)c2ccc(CN3CC(=O)NCC3)cc2)cc1Nc1nccc(-c2cccnc2)n1",
     None, 6.2, f_plus(6.2, 7.4), f_plus(6.2, 5.0), "Single", "NEW piperazin-2-one (L0) in 3CS9 pocket"),
    ("ABL1_3CS9", "Imatinib", "Imatinib_M7_CyclicUrea", None, "Redesign_ZeroBasic_HBD", "New_Wave4_3D",
     "Cc1ccc(NC(=O)c2ccc(CN3CCCNC3=O)cc2)cc1Nc1nccc(-c2cccnc2)n1",
     None, None, 0.0, 0.0, "Single", "NEW zero-basicity cyclic urea in 3CS9 pocket"),
    ("ABL1_3CS9", "Imatinib", "Imatinib_M6_2FEt_Pip", None, "Redesign_Goldilocks_M6", "New_Wave4_3D",
     "Cc1ccc(NC(=O)c2ccc(CN3CCN(CCF)CC3)cc2)cc1Nc1nccc(-c2cccnc2)n1",
     None, 6.8, f_plus(6.8, 7.4), f_plus(6.8, 5.0), "Single", "NEW Goldilocks fluoroethylpiperazine (L0) in 3CS9 pocket"),
    ("ABL1_3CS9", "Ponatinib", "Ponatinib", "Ponatinib", "Parent_Clinical", "Wave4_4B",
     "Cc1ccc(C(=O)Nc2cc(CN3CCN(C)CC3)cc(C(F)(F)F)c2)cc1C#Cc1cnc2cccnn12",
     "Cc1ccc(C(=O)Nc2cc(CN3CC[NH+](C)CC3)cc(C(F)(F)F)c2)cc1C#Cc1cnc2cccnn12",
     8.1, None, None, "Single", "3rd-gen T315I TKI (L+) in 3CS9 pocket"),
    ("ABL1_3CS9", "Ponatinib", "Ponatinib_M7_Morph", None, "Redesign_M7", "New_Wave4_3D",
     "Cc1ccc(C(=O)Nc2cc(CN3CCOCC3)cc(C(F)(F)F)c2)cc1C#Cc1cnc2cccnn12",
     None, 6.6, 0.0, 0.0, "Single", "NEW Ponatinib M7 morpholine (L0) in 3CS9 pocket"),

    # ===================== 2A. HUMAN WT EGFR (6JXT, 2.31 A, intact Phe723, YY3 Osimertinib) =====================
    ("EGFR_6JXT", "Osimertinib", "Osimertinib", "Osimertinib", "Parent_Crystal", "Wave4_4B",
     "C=CC(=O)Nc1cc(Nc2nccc(-c3cn(C)c4ccccc34)n2)c(OC)cc1N(C)CCN(C)C",
     "C=CC(=O)Nc1cc(Nc2nccc(-c3cn(C)c4ccccc34)n2)c(OC)cc1N(C)CC[NH+](C)C",
     9.0, None, None, "Single", "WT crystal YY3 parent (L+; Asp800:OD2=3.15 A; upgrades 4ZAU 2.80 A)"),
    ("EGFR_6JXT", "Osimertinib", "Osimertinib_M7_Morph", "Osimertinib_M7_Morph", "Redesign_M7", "Wave4_4B",
     "C=CC(=O)Nc1cc(Nc2nccc(-c3cn(C)c4ccccc34)n2)c(OC)cc1N(C)CCN1CCOCC1",
     None, 6.6, None, None, "Single", "Wave 4 Goldilocks morpholine (L0; 18.6x sel, 8.37x->1.63x shift)"),
    ("EGFR_6JXT", "Osimertinib", "Osimertinib_M5_CF3", "Osimertinib_M5_CF3", "Redesign_M5", "Wave4_4B",
     "C=CC(=O)Nc1cc(Nc2nccc(-c3cn(C)c4ccccc34)n2)c(OC)cc1N(C)CCN(C)CC(F)(F)F",
     None, 4.8, None, None, "Single", "Wave 4 M5 CF3 (L0; 19.2x sel; tests Asp800 & steric bulk)"),
    ("EGFR_6JXT", "Osimertinib", "Osimertinib_M6_FAzet", None, "Redesign_Goldilocks_M6", "New_Wave4_3D",
     "C=CC(=O)Nc1cc(Nc2nccc(-c3cn(C)c4ccccc34)n2)c(OC)cc1N(C)CCN1CC(F)C1",
     None, 6.8, f_plus(6.8, 7.4), f_plus(6.8, 5.0), "Single", "NEW compact Goldilocks 3-fluoroazetidine (L0; est pKa=6.8)"),
    ("EGFR_6JXT", "Osimertinib", "Osimertinib_M6_2FEt", None, "Redesign_Goldilocks_M6", "New_Wave4_3D",
     "C=CC(=O)Nc1cc(Nc2nccc(-c3cn(C)c4ccccc34)n2)c(OC)cc1N(C)CCN(C)CCF",
     None, 6.9, f_plus(6.9, 7.4), f_plus(6.9, 5.0), "Single", "NEW minimal-steric monofluoroethyl (L0; est pKa=6.9)"),
    ("EGFR_6JXT", "Osimertinib", "Osimertinib_M7_MethoxyEt", None, "Redesign_Neutral_Ether", "New_Wave4_3D",
     "C=CC(=O)Nc1cc(Nc2nccc(-c3cn(C)c4ccccc34)n2)c(OC)cc1N(C)CCOC",
     None, None, 0.0, 0.0, "Single", "NEW Erlotinib-inspired neutral 2-methoxyethyl ether (Q=0 everywhere, higher QED)"),

    # ===================== 2B. HUMAN L858R/T790M/C797S EGFR (6LUD, 2.05 A, non-covalent YY3, Asp800=3.05 A) =====================
    ("EGFR_6LUD", "Osimertinib", "Osimertinib", "Osimertinib", "Parent_Crystal", "Wave4_4B",
     "C=CC(=O)Nc1cc(Nc2nccc(-c3cn(C)c4ccccc34)n2)c(OC)cc1N(C)CCN(C)C",
     "C=CC(=O)Nc1cc(Nc2nccc(-c3cn(C)c4ccccc34)n2)c(OC)cc1N(C)CC[NH+](C)C",
     9.0, None, None, "Lplus_L0", "2.05 A non-covalent L858R/T790M/C797S YY3 crystal (Asp800:OD2=3.05 A)"),
    ("EGFR_6LUD", "Osimertinib", "Osimertinib_M7_Morph", "Osimertinib_M7_Morph", "Redesign_M7", "Wave4_4B",
     "C=CC(=O)Nc1cc(Nc2nccc(-c3cn(C)c4ccccc34)n2)c(OC)cc1N(C)CCN1CCOCC1",
     "C=CC(=O)Nc1cc(Nc2nccc(-c3cn(C)c4ccccc34)n2)c(OC)cc1N(C)CC[NH+]1CCOCC1",
     6.6, None, None, "Lplus_L0", "Wave 4 Goldilocks morpholine in 2.05 A non-covalent T790M/C797S pocket"),
    ("EGFR_6LUD", "Osimertinib", "Osimertinib_M5_CF3", "Osimertinib_M5_CF3", "Redesign_M5", "Wave4_4B",
     "C=CC(=O)Nc1cc(Nc2nccc(-c3cn(C)c4ccccc34)n2)c(OC)cc1N(C)CCN(C)CC(F)(F)F",
     "C=CC(=O)Nc1cc(Nc2nccc(-c3cn(C)c4ccccc34)n2)c(OC)cc1N(C)CC[NH+](C)CC(F)(F)F",
     4.8, None, None, "Lplus_L0", "Wave 4 M5 CF3 in 2.05 A T790M/C797S pocket"),
    ("EGFR_6LUD", "Osimertinib", "Osimertinib_M6_FAzet", None, "Redesign_Goldilocks_M6", "New_Wave4_3D",
     "C=CC(=O)Nc1cc(Nc2nccc(-c3cn(C)c4ccccc34)n2)c(OC)cc1N(C)CCN1CC(F)C1",
     "C=CC(=O)Nc1cc(Nc2nccc(-c3cn(C)c4ccccc34)n2)c(OC)cc1N(C)CC[NH+]1CC(F)C1",
     6.8, f_plus(6.8, 7.4), f_plus(6.8, 5.0), "Lplus_L0", "NEW Goldilocks 3-fluoroazetidine in 2.05 A T790M/C797S pocket"),
    ("EGFR_6LUD", "Osimertinib", "Osimertinib_M6_2FEt", None, "Redesign_Goldilocks_M6", "New_Wave4_3D",
     "C=CC(=O)Nc1cc(Nc2nccc(-c3cn(C)c4ccccc34)n2)c(OC)cc1N(C)CCN(C)CCF",
     "C=CC(=O)Nc1cc(Nc2nccc(-c3cn(C)c4ccccc34)n2)c(OC)cc1N(C)CC[NH+](C)CCF",
     6.9, f_plus(6.9, 7.4), f_plus(6.9, 5.0), "Lplus_L0", "NEW Goldilocks monofluoroethyl in 2.05 A T790M/C797S pocket"),
    ("EGFR_6LUD", "Osimertinib", "Osimertinib_M7_MethoxyEt", None, "Redesign_Neutral_Ether", "New_Wave4_3D",
     "C=CC(=O)Nc1cc(Nc2nccc(-c3cn(C)c4ccccc34)n2)c(OC)cc1N(C)CCOC",
     None, None, 0.0, 0.0, "Single", "NEW neutral 2-methoxyethyl ether in 2.05 A T790M/C797S pocket"),

    # ===================== 2C. HUMAN WT EGFR (4WKQ 1.85 A Gefitinib & 1M17 2.60 A Erlotinib) =====================
    ("EGFR_4WKQ", "Gefitinib", "Gefitinib", "Gefitinib", "Parent_Crystal", "Wave4_4B",
     "COc1cc2ncnc(Nc3ccc(F)c(Cl)c3)c2cc1OCCCN1CCOCC1",
     "COc1cc2ncnc(Nc3ccc(F)c(Cl)c3)c2cc1OCCC[NH+]1CCOCC1",
     7.2, None, None, "Lplus_L0", "Crystal IRE parent (Lombardo Vdss=23.0 L/kg, Asp800:OD2=3.46 A)"),
    ("EGFR_4WKQ", "Erlotinib", "Erlotinib", "Erlotinib", "Clinical_Neutral", "Wave4_4B",
     "C#Cc1cccc(Nc2ncnc3cc(OCCOC)c(OCCOC)cc23)c1",
     None, None, None, None, "Single", "In-human 29.9x neutral matched pair (Vdss=0.77 L/kg)"),
    ("EGFR_4WKQ", "Afatinib", "Afatinib", "Afatinib", "Parent_Clinical", "Wave4_4B",
     "CN(C)C/C=C/C(=O)Nc1cc2c(Nc3ccc(F)c(Cl)c3)ncnc2cc1O[C@H]1CCOC1",
     "C[NH+](C)C/C=C/C(=O)Nc1cc2c(Nc3ccc(F)c(Cl)c3)ncnc2cc1O[C@H]1CCOC1",
     8.2, None, None, "Single", "2nd-gen covalent EGFR TKI (L+, basic dimethylaminocrotonamide)"),
    ("EGFR_4WKQ", "Afatinib", "Afatinib_M7_Morph", None, "Redesign_M7", "New_Wave4_3D",
     "O1CCN(CC1)C/C=C/C(=O)Nc1cc2c(Nc3ccc(F)c(Cl)c3)ncnc2cc1O[C@H]1CCOC1",
     None, 6.5, 0.0, 0.0, "Single", "NEW Afatinib M7 morpholine crotonamide (L0)"),
    ("EGFR_1M17", "Erlotinib", "Erlotinib", "Erlotinib", "Parent_Crystal", "Wave4_4B",
     "C#Cc1cccc(Nc2ncnc3cc(OCCOC)c(OCCOC)cc23)c1",
     None, None, None, None, "Single", "Crystal AQ4 neutral benchmark (Vdss=0.77 L/kg)"),
    ("EGFR_1M17", "Gefitinib", "Gefitinib", "Gefitinib", "Parent_Clinical", "Wave4_4B",
     "COc1cc2ncnc(Nc3ccc(F)c(Cl)c3)c2cc1OCCCN1CCOCC1",
     "COc1cc2ncnc(Nc3ccc(F)c(Cl)c3)c2cc1OCCC[NH+]1CCOCC1",
     7.2, None, None, "Single", "Cross-docked Gefitinib (L+) in Erlotinib 1M17 pocket"),

    # ===================== 3. HUMAN VEGFR2 / KDR (4AGD Sunitinib & 4AG8 Axitinib) =====================
    ("VEGFR2_4AGD", "Sunitinib", "Sunitinib", "Sunitinib", "Parent_Crystal", "Wave4_4B",
     "CCN(CC)CCNC(=O)c1c(C)[nH]c(/C=C2\\C(=O)Nc3ccc(F)cc32)c1C",
     "CC[NH+](CC)CCNC(=O)c1c(C)[nH]c(/C=C2\\C(=O)Nc3ccc(F)cc32)c1C",
     8.95, None, None, "Lplus_L0", "Crystal B49 Gotink 2011 lysosomal-resistance landmark (solvent exit)"),
    ("VEGFR2_4AGD", "Sunitinib", "Sunitinib_M7_Morph", "Sunitinib_M7_Morph", "Redesign_M7", "Wave4_4B",
     "Cc1[nH]c(/C=C2\\C(=O)Nc3ccc(F)cc32)c(C)c1C(=O)NCCN1CCOCC1",
     "Cc1[nH]c(/C=C2\\C(=O)Nc3ccc(F)cc32)c(C)c1C(=O)NCC[NH+]1CCOCC1",
     6.6, None, None, "Lplus_L0", "Wave 4 hero M7 morpholine (QED 0.658, 9.6x sel, 2.29x->1.10x shift)"),
    ("VEGFR2_4AGD", "Sunitinib", "Sunitinib_M6_FAzet", None, "Redesign_Goldilocks_M6", "New_Wave4_3D",
     "Cc1[nH]c(/C=C2\\C(=O)Nc3ccc(F)cc32)c(C)c1C(=O)NCCN1CC(F)C1",
     None, 6.8, f_plus(6.8, 7.4), f_plus(6.8, 5.0), "Single", "NEW compact Sunitinib 3-fluoroazetidine (L0; est pKa=6.8)"),
    ("VEGFR2_4AGD", "Sunitinib", "Sunitinib_M7_MethoxyEt", None, "Redesign_Neutral_Ether", "New_Wave4_3D",
     "Cc1[nH]c(/C=C2\\C(=O)Nc3ccc(F)cc32)c(C)c1C(=O)NCCOC",
     None, None, 0.0, 0.0, "Single", "NEW zero-basicity neutral 2-methoxyethyl Sunitinib (Q=0 everywhere, high QED)"),
    ("VEGFR2_4AGD", "Semaxanib", "Semaxanib_SU5416", "Semaxanib_SU5416", "Clinical_Neutral", "Wave4_4B",
     "Cc1cc(C)c(/C=C2\\C(=O)Nc3ccccc32)[nH]1",
     None, None, None, None, "Single", "Lombardo Vdss=0.98 L/kg neutral indolinone parent"),
    ("VEGFR2_4AGD", "Axitinib", "Axitinib", "Axitinib", "Clinical_Neutral", "Wave4_4B",
     "CNC(=O)c1ccccc1Sc1ccc2c(/C=C/c3ccccn3)n[nH]c2c1",
     None, None, None, None, "Single", "Neutral 2nd-gen RCC TKI active in Sunitinib-resistant RCC"),
    ("VEGFR2_4AG8", "Axitinib", "Axitinib", "Axitinib", "Parent_Crystal", "Wave4_4B",
     "CNC(=O)c1ccccc1Sc1ccc2c(/C=C/c3ccccn3)n[nH]c2c1",
     None, None, None, None, "Single", "Crystal AXI neutral 2nd-gen VEGFR2 benchmark"),
    ("VEGFR2_4AG8", "Pazopanib", "Pazopanib", "Pazopanib", "Clinical_Neutral", "Wave4_4B",
     "Cc1ccc(Nc2nccc(N(C)c3ccc4c(C)n(C)nc4c3)n2)cc1S(N)(=O)=O",
     None, None, None, None, "Single", "Lombardo Vdss=0.16 L/kg neutral polar sulfonamide"),
    ("VEGFR2_4AG8", "Sunitinib", "Sunitinib_M7_Morph", "Sunitinib_M7_Morph", "Redesign_M7", "Wave4_4B",
     "Cc1[nH]c(/C=C2\\C(=O)Nc3ccc(F)cc32)c(C)c1C(=O)NCCN1CCOCC1",
     None, None, None, None, "Single", "Cross-docked neutral Sunitinib_M7_Morph in 4AG8"),

    # ===================== 4. HUMAN ALK (2XP2 Crizotinib & 4CLI Lorlatinib) =====================
    ("ALK_2XP2", "Crizotinib", "Crizotinib", "Crizotinib", "Parent_Crystal", "Wave4_4B",
     "C[C@@H](Oc1cc(-c2cnn(C3CCNCC3)c2)cnc1N)c1c(Cl)ccc(F)c1Cl",
     "C[C@@H](Oc1cc(-c2cnn(C3CC[NH2+]CC3)c2)cnc1N)c1c(Cl)ccc(F)c1Cl",
     9.4, None, None, "Lplus_L0", "Crystal VGH parent (piperidine N24 -> Asp1203=5.46 A solvent exit)"),
    ("ALK_2XP2", "Crizotinib", "Crizotinib_M5_CF3", "Crizotinib_M5_CF3", "Redesign_M5", "Wave4_4B",
     "C[C@@H](Oc1cc(-c2cnn(C3CCN(CC(F)(F)F)CC3)c2)cnc1N)c1c(Cl)ccc(F)c1Cl",
     None, 5.0, None, None, "Single", "Wave 4 M5 CF3 (L0; cLogP 6.31, QED 0.298; tests steric & QED trade-off)"),
    ("ALK_2XP2", "Crizotinib", "Crizotinib_M7_THP", None, "Redesign_Neutral_Isostere", "New_Wave4_3D",
     "C[C@@H](Oc1cc(-c2cnn(C3CCOCC3)c2)cnc1N)c1c(Cl)ccc(F)c1Cl",
     None, None, 0.0, 0.0, "Single", "NEW exact 4-tetrahydropyran steric isostere (Q=0 everywhere, MW 451, QED >0.55!)"),
    ("ALK_2XP2", "Crizotinib", "Crizotinib_M7_NAc", None, "Redesign_Neutral_Amide", "New_Wave4_3D",
     "C[C@@H](Oc1cc(-c2cnn(C3CCN(C(C)=O)CC3)c2)cnc1N)c1c(Cl)ccc(F)c1Cl",
     None, None, 0.0, 0.0, "Single", "NEW neutral N-acetylpiperidine (Q=0 everywhere, improved polarity)"),
    ("ALK_2XP2", "Crizotinib", "Crizotinib_M6_33diF_Pip", None, "Redesign_33diF_Pip", "New_Wave4_3D",
     "C[C@@H](Oc1cc(-c2cnn(C3C(F)(F)CNCC3)c2)cnc1N)c1c(Cl)ccc(F)c1Cl",
     "C[C@@H](Oc1cc(-c2cnn(C3C(F)(F)C[NH2+]CC3)c2)cnc1N)c1c(Cl)ccc(F)c1Cl",
     5.8, f_plus(5.8, 7.4), f_plus(5.8, 5.0), "Lplus_L0", "NEW beta-3,3-difluoropiperidine (est pKa=5.8, retains NH)"),
    ("ALK_2XP2", "Lorlatinib", "Lorlatinib", "Lorlatinib", "Clinical_Neutral", "Wave4_4B",
     "C[C@H]1Oc2cc(cnc2N)-c2c(nn(C)c2C#N)CN(C)C(=O)c2ccc(F)cc21",
     None, None, None, None, "Single", "3rd-gen neutral macrocyclic ALK benchmark (QED 0.615)"),
    ("ALK_4CLI", "Lorlatinib", "Lorlatinib", "Lorlatinib", "Parent_Crystal", "Wave4_4B",
     "C[C@H]1Oc2cc(cnc2N)-c2c(nn(C)c2C#N)CN(C)C(=O)c2ccc(F)cc21",
     None, None, None, None, "Single", "Crystal 5P8 macrocyclic ALK benchmark"),
    ("ALK_4CLI", "Crizotinib", "Crizotinib", "Crizotinib", "Parent_Clinical", "Wave4_4B",
     "C[C@@H](Oc1cc(-c2cnn(C3CCNCC3)c2)cnc1N)c1c(Cl)ccc(F)c1Cl",
     "C[C@@H](Oc1cc(-c2cnn(C3CC[NH2+]CC3)c2)cnc1N)c1c(Cl)ccc(F)c1Cl",
     9.4, None, None, "Single", "Crizotinib (L+) cross-docked in 4CLI"),
    ("ALK_4CLI", "Crizotinib", "Crizotinib_M7_THP", None, "Redesign_Neutral_Isostere", "New_Wave4_3D",
     "C[C@@H](Oc1cc(-c2cnn(C3CCOCC3)c2)cnc1N)c1c(Cl)ccc(F)c1Cl",
     None, None, 0.0, 0.0, "Single", "NEW Crizotinib_M7_THP cross-docked in 4CLI"),

    # ===================== 5A. HUMAN DYRK1A (3ANR 2.60 A Harmine & 6S14 1.05 A KQW) =====================
    ("DYRK1A_3ANR", "Harmine", "Harmine", "Harmine", "Parent_Crystal", "Wave4_4B",
     "COc1ccc2c(c1)[nH]c1c(C)nccc12",
     "COc1ccc2c(c1)[nH]c1c(C)[nH+]ccc12",
     7.6, None, None, "Lplus_L0", "Crystal HRM parent (pKa=7.6; loses DYRK1A speckle access at pH 6.4)"),
    ("DYRK1A_3ANR", "Cirtuvivint", "Cirtuvivint_SM08502", "Cirtuvivint_SM08502", "Parent_Clinical", "Wave4_4B",
     "CN1CCN(c2cc(C(=O)Nc3cc4cc(-c5cnn(C)c5)ccc4cn3)ccn2)CC1",
     "C[NH+]1CCN(c2cc(C(=O)Nc3cc4cc(-c5cnn(C)c5)ccc4cn3)ccn2)CC1",
     8.4, None, None, "Lplus_L0", "Clinical pan-CLK/DYRK inhibitor (N-Me-piperazine Q=+1/+2 lyso)"),
    ("DYRK1A_3ANR", "Cirtuvivint", "Cirtuvivint_M7_Morph", "Cirtuvivint_M7_Morph", "Redesign_M7", "Wave4_4B",
     "Cn1cc(-c2ccc3cnc(NC(=O)c4ccnc(N5CCOCC5)c4)cc3c2)cn1",
     None, None, None, None, "Single", "Wave 4 hero 2-morpholinopyridine (truly Q=0 at pH 7.4 & pH 4.6!, 36.9x sel, QED 0.552)"),
    ("DYRK1A_3ANR", "Cirtuvivint", "Cirtuvivint_M7_4OHPip", None, "Redesign_Neutral_HBD", "New_Wave4_3D",
     "Cn1cc(-c2ccc3cnc(NC(=O)c4ccnc(N5CCC(O)CC5)c4)cc3c2)cn1",
     None, None, 0.0, 0.0, "Single", "NEW 2-(4-hydroxypiperidin-1-yl)pyridine (truly Q=0 + neutral OH HBD)"),
    ("DYRK1A_3ANR", "Cirtuvivint", "Cirtuvivint_M7_33diF_Pip", None, "Redesign_33diF_Pip", "New_Wave4_3D",
     "Cn1cc(-c2ccc3cnc(NC(=O)c4ccnc(N5CCCC(F)(F)C5)c4)cc3c2)cn1",
     None, None, 0.0, 0.0, "Single", "NEW 2-(3,3-difluoropiperidin-1-yl)pyridine (truly Q=0 everywhere)"),
    ("DYRK1A_3ANR", "Cirtuvivint", "Cirtuvivint_M6_2FEt_Pip", None, "Redesign_Goldilocks_M6", "New_Wave4_3D",
     "Cn1cc(-c2ccc3cnc(NC(=O)c4ccnc(N5CCN(CCF)CC5)c4)cc3c2)cn1",
     None, 6.8, f_plus(6.8, 7.4), f_plus(6.8, 5.0), "Single", "NEW Goldilocks N-(2-fluoroethyl)piperazine (L0; est pKa=6.8)"),
    ("DYRK1A_3ANR", "Lorecivivint", "Lorecivivint", "Lorecivivint", "Clinical_Neutral", "Wave4_4B",
     "CC(C)CC(=O)Nc1cncc(-c2ccc3[nH]nc(-c4nc5c(-c6cccc(F)c6)cncc5[nH]4)c3c2)c1",
     None, None, None, None, "Single", "Clinical neutral CLK2/DYRK1A benchmark (Q=0, QED 0.244)"),
    ("DYRK1A_3ANR", "TG003", "TG003", "TG003", "Tool_Neutral", "Wave4_4B",
     "CCN1/C(=C/C(C)=O)Sc2ccc(OC)cc21",
     None, None, None, None, "Single", "Neutral benzothiazole CMGC tool benchmark"),

    ("DYRK1A_6S14", "KQW_Crystal", "KQW_6S14_Ref", None, "Parent_Crystal", "RCSB_6S14",
     "CN(C1CC1)c2nccc(n2)c3cnn4ncccc34",
     None, None, 0.0, 0.0, "Single", "1.05 A DYRK1A crystal redocking benchmark (upgrades 7A4O partial ANP)"),
    ("DYRK1A_6S14", "Cirtuvivint", "Cirtuvivint_SM08502", "Cirtuvivint_SM08502", "Parent_Clinical", "Wave4_4B",
     "CN1CCN(c2cc(C(=O)Nc3cc4cc(-c5cnn(C)c5)ccc4cn3)ccn2)CC1",
     "C[NH+]1CCN(c2cc(C(=O)Nc3cc4cc(-c5cnn(C)c5)ccc4cn3)ccn2)CC1",
     8.4, None, None, "Lplus_L0", "Clinical pan-CLK/DYRK inhibitor in 1.05 A DYRK1A"),
    ("DYRK1A_6S14", "Cirtuvivint", "Cirtuvivint_M7_Morph", "Cirtuvivint_M7_Morph", "Redesign_M7", "Wave4_4B",
     "Cn1cc(-c2ccc3cnc(NC(=O)c4ccnc(N5CCOCC5)c4)cc3c2)cn1",
     None, None, None, None, "Single", "Wave 4 hero M7 morpholine in 1.05 A DYRK1A"),
    ("DYRK1A_6S14", "Cirtuvivint", "Cirtuvivint_M7_4OHPip", None, "Redesign_Neutral_HBD", "New_Wave4_3D",
     "Cn1cc(-c2ccc3cnc(NC(=O)c4ccnc(N5CCC(O)CC5)c4)cc3c2)cn1",
     None, None, 0.0, 0.0, "Single", "NEW neutral 4-OH-piperidine in 1.05 A DYRK1A"),
    ("DYRK1A_6S14", "Cirtuvivint", "Cirtuvivint_M7_33diF_Pip", None, "Redesign_33diF_Pip", "New_Wave4_3D",
     "Cn1cc(-c2ccc3cnc(NC(=O)c4ccnc(N5CCCC(F)(F)C5)c4)cc3c2)cn1",
     None, None, 0.0, 0.0, "Single", "NEW neutral 3,3-diF-piperidine in 1.05 A DYRK1A"),
    ("DYRK1A_6S14", "Cirtuvivint", "Cirtuvivint_M6_2FEt_Pip", None, "Redesign_Goldilocks_M6", "New_Wave4_3D",
     "Cn1cc(-c2ccc3cnc(NC(=O)c4ccnc(N5CCN(CCF)CC5)c4)cc3c2)cn1",
     None, 6.8, f_plus(6.8, 7.4), f_plus(6.8, 5.0), "Single", "NEW Goldilocks fluoroethylpiperazine (L0) in 1.05 A DYRK1A"),
    ("DYRK1A_6S14", "Lorecivivint", "Lorecivivint", "Lorecivivint", "Clinical_Neutral", "Wave4_4B",
     "CC(C)CC(=O)Nc1cncc(-c2ccc3[nH]nc(-c4nc5c(-c6cccc(F)c6)cncc5[nH]4)c3c2)c1",
     None, None, None, None, "Single", "Clinical neutral benchmark in 1.05 A DYRK1A"),
    ("DYRK1A_6S14", "Harmine", "Harmine", "Harmine", "Parent_Clinical", "Wave4_4B",
     "COc1ccc2c(c1)[nH]c1c(C)nccc12",
     "COc1ccc2c(c1)[nH]c1c(C)[nH+]ccc12",
     7.6, None, None, "Single", "Harmine (L+) in 1.05 A DYRK1A"),

    # ===================== 6A. HUMAN CLK1 (6ZLN, 1.70 A, 0 gaps, PKB GW807982X) =====================
    ("CLK1_6ZLN", "PKB_Crystal", "PKB_6ZLN_Ref", None, "Parent_Crystal", "RCSB_6ZLN",
     "CCOc1ccc2n(ncc2c3ccnc(Nc4cc(OC)cc(c4)C(F)(F)F)n3)n1",
     None, None, 0.0, 0.0, "Single", "1.70 A CLK1 crystal redocking benchmark (GW807982X; upgrades 6Q8P 3.00 A)"),
    ("CLK1_6ZLN", "Cirtuvivint", "Cirtuvivint_SM08502", "Cirtuvivint_SM08502", "Parent_Clinical", "Wave4_4B",
     "CN1CCN(c2cc(C(=O)Nc3cc4cc(-c5cnn(C)c5)ccc4cn3)ccn2)CC1",
     "C[NH+]1CCN(c2cc(C(=O)Nc3cc4cc(-c5cnn(C)c5)ccc4cn3)ccn2)CC1",
     8.4, None, None, "Lplus_L0", "Clinical pan-CLK/DYRK inhibitor (pH 6.4 CLK1/4 engagement collapses 83.6->44.7%)"),
    ("CLK1_6ZLN", "Cirtuvivint", "Cirtuvivint_M7_Morph", "Cirtuvivint_M7_Morph", "Redesign_M7", "Wave4_4B",
     "Cn1cc(-c2ccc3cnc(NC(=O)c4ccnc(N5CCOCC5)c4)cc3c2)cn1",
     None, None, None, None, "Single", "Wave 4 hero M7 morpholine (Q=0 everywhere, rescues pH 6.4 engagement to 95.7%!)"),
    ("CLK1_6ZLN", "Cirtuvivint", "Cirtuvivint_M7_4OHPip", None, "Redesign_Neutral_HBD", "New_Wave4_3D",
     "Cn1cc(-c2ccc3cnc(NC(=O)c4ccnc(N5CCC(O)CC5)c4)cc3c2)cn1",
     None, None, 0.0, 0.0, "Single", "NEW neutral 4-OH-piperidine in 1.70 A CLK1"),
    ("CLK1_6ZLN", "Cirtuvivint", "Cirtuvivint_M7_33diF_Pip", None, "Redesign_33diF_Pip", "New_Wave4_3D",
     "Cn1cc(-c2ccc3cnc(NC(=O)c4ccnc(N5CCCC(F)(F)C5)c4)cc3c2)cn1",
     None, None, 0.0, 0.0, "Single", "NEW neutral 3,3-diF-piperidine in 1.70 A CLK1"),
    ("CLK1_6ZLN", "Cirtuvivint", "Cirtuvivint_M6_2FEt_Pip", None, "Redesign_Goldilocks_M6", "New_Wave4_3D",
     "Cn1cc(-c2ccc3cnc(NC(=O)c4ccnc(N5CCN(CCF)CC5)c4)cc3c2)cn1",
     None, 6.8, f_plus(6.8, 7.4), f_plus(6.8, 5.0), "Single", "NEW Goldilocks fluoroethylpiperazine (L0) in 1.70 A CLK1"),
    ("CLK1_6ZLN", "Lorecivivint", "Lorecivivint", "Lorecivivint", "Clinical_Neutral", "Wave4_4B",
     "CC(C)CC(=O)Nc1cncc(-c2ccc3[nH]nc(-c4nc5c(-c6cccc(F)c6)cncc5[nH]4)c3c2)c1",
     None, None, None, None, "Single", "Clinical neutral CLK2/DYRK1A benchmark in CLK1"),
    ("CLK1_6ZLN", "TG003", "TG003", "TG003", "Tool_Neutral", "Wave4_4B",
     "CCN1/C(=C/C(C)=O)Sc2ccc(OC)cc21",
     None, None, None, None, "Single", "Neutral CLK1/4 tool benchmark"),

    # ===================== 6B. HUMAN CLK2 (6FYL 1.95 A CX-4945 & 6FYI 2.60 A TG003) =====================
    ("CLK2_6FYL", "CX4945_Crystal", "CX4945_6FYL_Ref", None, "Parent_Crystal", "RCSB_6FYL",
     "OC(=O)c1ccc2c(c1)nc(Nc3cccc(Cl)c3)c4ccncc24",
     "[O-]C(=O)c1ccc2c(c1)nc(Nc3cccc(Cl)c3)c4ccncc24",
     None, -1.0, -1.0, "Single", "1.95 A CLK2 crystal redocking benchmark (CX-4945 / 3NG carboxylate Q=-1)"),
    ("CLK2_6FYL", "Cirtuvivint", "Cirtuvivint_SM08502", "Cirtuvivint_SM08502", "Parent_Clinical", "Wave4_4B",
     "CN1CCN(c2cc(C(=O)Nc3cc4cc(-c5cnn(C)c5)ccc4cn3)ccn2)CC1",
     "C[NH+]1CCN(c2cc(C(=O)Nc3cc4cc(-c5cnn(C)c5)ccc4cn3)ccn2)CC1",
     8.4, None, None, "Lplus_L0", "Clinical pan-CLK/DYRK inhibitor in 1.95 A CLK2"),
    ("CLK2_6FYL", "Cirtuvivint", "Cirtuvivint_M7_Morph", "Cirtuvivint_M7_Morph", "Redesign_M7", "Wave4_4B",
     "Cn1cc(-c2ccc3cnc(NC(=O)c4ccnc(N5CCOCC5)c4)cc3c2)cn1",
     None, None, None, None, "Single", "Wave 4 hero M7 morpholine in 1.95 A CLK2"),
    ("CLK2_6FYL", "Cirtuvivint", "Cirtuvivint_M7_4OHPip", None, "Redesign_Neutral_HBD", "New_Wave4_3D",
     "Cn1cc(-c2ccc3cnc(NC(=O)c4ccnc(N5CCC(O)CC5)c4)cc3c2)cn1",
     None, None, 0.0, 0.0, "Single", "NEW neutral 4-OH-piperidine in 1.95 A CLK2"),
    ("CLK2_6FYL", "Cirtuvivint", "Cirtuvivint_M7_33diF_Pip", None, "Redesign_33diF_Pip", "New_Wave4_3D",
     "Cn1cc(-c2ccc3cnc(NC(=O)c4ccnc(N5CCCC(F)(F)C5)c4)cc3c2)cn1",
     None, None, 0.0, 0.0, "Single", "NEW neutral 3,3-diF-piperidine in 1.95 A CLK2"),
    ("CLK2_6FYL", "Cirtuvivint", "Cirtuvivint_M6_2FEt_Pip", None, "Redesign_Goldilocks_M6", "New_Wave4_3D",
     "Cn1cc(-c2ccc3cnc(NC(=O)c4ccnc(N5CCN(CCF)CC5)c4)cc3c2)cn1",
     None, 6.8, f_plus(6.8, 7.4), f_plus(6.8, 5.0), "Single", "NEW Goldilocks fluoroethylpiperazine (L0) in 1.95 A CLK2"),
    ("CLK2_6FYL", "Lorecivivint", "Lorecivivint", "Lorecivivint", "Clinical_Neutral", "Wave4_4B",
     "CC(C)CC(=O)Nc1cncc(-c2ccc3[nH]nc(-c4nc5c(-c6cccc(F)c6)cncc5[nH]4)c3c2)c1",
     None, None, None, None, "Single", "Clinical neutral CLK2/DYRK1A benchmark in 1.95 A CLK2"),
    ("CLK2_6FYL", "TG003", "TG003", "TG003", "Tool_Neutral", "Wave4_4B",
     "CCN1/C(=C/C(C)=O)Sc2ccc(OC)cc21",
     None, None, None, None, "Single", "Neutral benzothiazole tool in 1.95 A CLK2"),

    ("CLK2_6FYI", "TG003", "TG003", "TG003", "Parent_Crystal", "Wave4_4B",
     "CCN1/C(=C/C(C)=O)Sc2ccc(OC)cc21",
     None, None, None, None, "Single", "2.60 A CLK2 crystal redocking benchmark (EAE = TG003)"),
    ("CLK2_6FYI", "Cirtuvivint", "Cirtuvivint_SM08502", "Cirtuvivint_SM08502", "Parent_Clinical", "Wave4_4B",
     "CN1CCN(c2cc(C(=O)Nc3cc4cc(-c5cnn(C)c5)ccc4cn3)ccn2)CC1",
     "C[NH+]1CCN(c2cc(C(=O)Nc3cc4cc(-c5cnn(C)c5)ccc4cn3)ccn2)CC1",
     8.4, None, None, "Single", "Cirtuvivint (L+) in 6FYI"),
    ("CLK2_6FYI", "Cirtuvivint", "Cirtuvivint_M7_Morph", "Cirtuvivint_M7_Morph", "Redesign_M7", "Wave4_4B",
     "Cn1cc(-c2ccc3cnc(NC(=O)c4ccnc(N5CCOCC5)c4)cc3c2)cn1",
     None, None, None, None, "Single", "Cirtuvivint_M7_Morph in 6FYI"),
    ("CLK2_6FYI", "Lorecivivint", "Lorecivivint", "Lorecivivint", "Clinical_Neutral", "Wave4_4B",
     "CC(C)CC(=O)Nc1cncc(-c2ccc3[nH]nc(-c4nc5c(-c6cccc(F)c6)cncc5[nH]4)c3c2)c1",
     None, None, None, None, "Single", "Lorecivivint in 6FYI"),
]


def main() -> None:
    verify_protonated_landmarks()

    # Load authoritative Wave 4 Module 4B & Module 4D tables for verbatim lookup
    df_4b = pd.read_csv(RES_W4 / "tki_cmgc_drug_partitioning_and_redesigns.csv").set_index("Drug")
    df_4d = pd.read_csv(RES_W4 / "calvados2_wave4_md_coupled_drug_partitioning.csv")
    md_pivot = df_4d.pivot(index="Drug", columns="Slab_Job", values="MD_Coupled_Kp_fold")

    pains_params = FilterCatalog.FilterCatalogParams()
    pains_params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
    pains_cat = FilterCatalog.FilterCatalog(pains_params)

    manifest_rows = []
    seen_ligs: Dict[str, Tuple[str, str, int]] = {}
    n_microstates = 0

    for (target, scaffold, cid, w4_name, tier, source, smi_neu, smi_ion, pka, q74_ov, qly_ov, dmode, note) in COMPOUND_SPECS:
        mol_n = Chem.MolFromSmiles(smi_neu)
        assert mol_n is not None, f"Invalid neutral SMILES for {cid}: {smi_neu}"
        pains_flag = "FAIL" if pains_cat.HasMatch(mol_n) else "Clean"
        assert pains_flag == "Clean", f"PAINS FAIL on {cid}!"

        mw = round(Descriptors.MolWt(mol_n), 1)
        clogp = round(Crippen.MolLogP(mol_n), 2)
        tpsa = round(rdMolDescriptors.CalcTPSA(mol_n), 1)
        hbd = int(Lipinski.NumHDonors(mol_n))
        hba = int(Lipinski.NumHAcceptors(mol_n))
        arom = int(rdMolDescriptors.CalcNumAromaticRings(mol_n))
        rotb = int(Lipinski.NumRotatableBonds(mol_n))
        fsp3 = round(rdMolDescriptors.CalcFractionCSP3(mol_n), 3)
        qed_val = round(QED.qed(mol_n), 3)
        ob_q74 = obabel_ph74_charge(smi_neu)

        # Pull verbatim Wave 4 values if drug exists in Module 4B; else compute with exact Wave 4 equations
        if w4_name is not None and w4_name in df_4b.index:
            r4 = df_4b.loc[w4_name]
            q74_use = float(r4["Q_pH74"])
            qly_use = float(r4["Q_Lyso_pH50"])
            kp_lyso = float(r4["Kp_Acid_Lyso"])
            kp_abl = float(r4["Kp_ABL1_CLK_Hub"])
            kp_cmgc = float(r4["Kp_Warburg_CMGC"])
            kp_egfr = float(r4["Kp_EGFR_SRPK_Hub"])
            sel_clk = float(r4["Target_to_Lyso_Ratio_CLK"])
            if w4_name in md_pivot.index:
                mr = md_pivot.loc[w4_name]
                md_abl_wt = float(mr["K3_ABL1_CIDR_Human_WT_pH74"])
                md_abl_mut = float(mr["K3_ABL1_CIDR_S972L_ASJ_pH74"])
                md_egfr_7py = float(mr["K3_EGFR_CTail_Active_7pY"])
                md_vegfr2 = float(mr["K3_VEGFR2_KDR_CTail_Human_WT"])
                md_dyrk64 = float(mr["K1_DYRK1A_Human_Acidosis_pH64"])
                md_clk164 = float(mr["K1_CLK1_SRPK1_Acidosis_pH64"])
                md_clk264 = float(mr["K2_CLK2_SRPK2_Acidosis_pH64"])
            else:
                calc = calc_wave4_4niche_and_md_kp(q74_use, qly_use, clogp, arom, tpsa, fsp3)
                md_abl_wt = calc["MD_Kp_ABL1_WT"]
                md_abl_mut = calc["MD_Kp_ABL1_S972L"]
                md_egfr_7py = calc["MD_Kp_EGFR_7pY"]
                md_vegfr2 = calc["MD_Kp_VEGFR2_WT"]
                md_dyrk64 = calc["MD_Kp_DYRK1A_pH64"]
                md_clk164 = calc["MD_Kp_CLK1_SRPK1_pH64"]
                md_clk264 = calc["MD_Kp_CLK2_SRPK2_pH64"]
        else:
            q74_use = float(q74_ov) if q74_ov is not None else (f_plus(pka, 7.4) if pka is not None else 0.0)
            qly_use = float(qly_ov) if qly_ov is not None else (f_plus(pka, 5.0) if pka is not None else 0.0)
            q64_use = f_plus(pka, 6.4) if (pka is not None and q74_ov is not None and q74_ov > 0) else q74_use
            calc = calc_wave4_4niche_and_md_kp(q74_use, qly_use, clogp, arom, tpsa, fsp3, q_ph64=q64_use)
            kp_lyso = calc["Kp_Acid_Lyso"]
            kp_abl = calc["Kp_ABL1_CLK_Hub"]
            kp_cmgc = calc["Kp_Warburg_CMGC"]
            kp_egfr = calc["Kp_EGFR_SRPK_Hub"]
            sel_clk = calc["Target_to_Lyso_Ratio_CLK"]
            md_abl_wt = calc["MD_Kp_ABL1_WT"]
            md_abl_mut = calc["MD_Kp_ABL1_S972L"]
            md_egfr_7py = calc["MD_Kp_EGFR_7pY"]
            md_vegfr2 = calc["MD_Kp_VEGFR2_WT"]
            md_dyrk64 = calc["MD_Kp_DYRK1A_pH64"]
            md_clk164 = calc["MD_Kp_CLK1_SRPK1_pH64"]
            md_clk264 = calc["MD_Kp_CLK2_SRPK2_pH64"]

        states = []
        if dmode == "Lplus_L0":
            assert smi_ion is not None, f"Lplus_L0 requires ion_smiles for {cid}"
            states.append(("Lplus", smi_ion))
            states.append(("L0", smi_neu))
        else:
            st_name = "Lminus" if (smi_ion and "[O-]" in smi_ion) else ("Lplus" if (smi_ion and "+" in smi_ion) else "L0")
            states.append((st_name, smi_ion if smi_ion else smi_neu))

        state_files = {}
        for st_label, st_smi in states:
            lig_key = f"{cid}_{st_label}"
            if lig_key not in seen_ligs:
                sdf_p, pdbqt_p, net_q = build_3d_and_pdbqt(lig_key, st_smi)
                seen_ligs[lig_key] = (str(sdf_p), str(pdbqt_p), net_q)
            sdf_str, pdbqt_str, net_q = seen_ligs[lig_key]
            state_files[st_label] = {"lig_key": lig_key, "sdf": sdf_str, "pdbqt": pdbqt_str, "net_q": net_q, "smiles": st_smi}
            n_microstates += 1

        manifest_rows.append({
            "target": target,
            "scaffold": scaffold,
            "compound_id": cid,
            "wave4_drug_name": w4_name or "",
            "tier": tier,
            "source": source,
            "dock_mode": dmode,
            "neutral_smiles": Chem.MolToSmiles(mol_n, isomericSmiles=True),
            "pKa_basic": pka,
            "f_plus_pH74": round(f_plus(pka, 7.4), 4) if pka is not None else (0.0 if q74_use >= 0 else np.nan),
            "f_plus_pH50": round(f_plus(pka, 5.0), 4) if pka is not None else (0.0 if qly_use >= 0 else np.nan),
            "Q_pH74": round(q74_use, 3),
            "Q_Lyso_pH50": round(qly_use, 3),
            "OBabel_Q74": ob_q74,
            "MW": mw,
            "cLogP": clogp,
            "TPSA": tpsa,
            "HBD": hbd,
            "HBA": hba,
            "AromRings": arom,
            "RotBonds": rotb,
            "Fsp3": fsp3,
            "QED": qed_val,
            "PAINS": pains_flag,
            "Kp_Acid_Lyso": kp_lyso,
            "Kp_Acid_Lyso_HH_pH50": round(10.0 ** (-0.35 + 0.08 * clogp + 0.28 * arom - 0.0012 * max(0.0, tpsa - 60.0) - (max(qly_use, f_plus(pka, 5.0)) if pka is not None else qly_use) * (-35.0 / K_MV)), 2),
            "Kp_ABL1_CLK_Hub": kp_abl,
            "Kp_Warburg_CMGC": kp_cmgc,
            "Kp_EGFR_SRPK_Hub": kp_egfr,
            "Target_to_Lyso_Ratio_CLK": sel_clk,
            "MD_Kp_ABL1_WT": md_abl_wt,
            "MD_Kp_ABL1_S972L": md_abl_mut,
            "MD_Kp_EGFR_7pY": md_egfr_7py,
            "MD_Kp_VEGFR2_WT": md_vegfr2,
            "MD_Kp_DYRK1A_pH64": md_dyrk64,
            "MD_Kp_CLK1_SRPK1_pH64": md_clk164,
            "MD_Kp_CLK2_SRPK2_pH64": md_clk264,
            "states_json": json.dumps(state_files),
            "note": note,
        })

    df_m = pd.DataFrame(manifest_rows)
    out_csv = LIG_DIR / "wave4_docking_ligands_manifest.csv"
    df_m.to_csv(out_csv, index=False)
    print(f"Prepared {len(df_m)} target-compound entries ({len(seen_ligs)} unique 3D PDBQTs, {n_microstates} target-microstate docking tasks = {n_microstates * 5} Vina runs at n=5).")
    print(f"PAINS clean: {(df_m['PAINS'] == 'Clean').sum()} / {len(df_m)}")
    print(f"Saved -> {out_csv}")


if __name__ == "__main__":
    main()
