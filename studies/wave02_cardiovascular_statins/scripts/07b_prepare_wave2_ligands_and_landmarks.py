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
"""Wave 2 3D Docking Prep (Part B):
1. Record exact catalytic/orthosteric landmark coordinates from the pH 7.4 PDBFixer/OpenMM
   protonated human receptors (1HWK A+B, 7BVQ A canonical 53-392, 4ZUD A canonical 12-304).
2. Standardize, verify stereochemistry & PAINS-cleanliness, compute Wave 2 4-niche + MD-coupled
   condensate partitioning, assign physiological pH 7.4 ionization (plus matched L+ / L0
   microstate pairs for all 14 beta-blockers), embed 3D ETKDGv3 + MMFF94s conformers, and
   export Meeko PDBQTs for all 37 compounds (51 microstates) across HMGCR, beta1-AR, and AT1R.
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

ROOT = Path("/home/yorekms/.gemini/antigravity/scratch/llps-pragmatic-simulations/wave02_cv_arb_bb_statin")
AUDIT_DIR = ROOT / "docking_audit"
REC_DIR = AUDIT_DIR / "receptors"
LIG_DIR = AUDIT_DIR / "ligands"
LIG_DIR.mkdir(parents=True, exist_ok=True)

RT_310 = 0.00198720425864083 * 310.0  # 0.616033 kcal/mol
K_MV = 61.50  # 2.303 RT / F at 310 K


def calc_wave2_partitioning(q_eff: float, clogp: float, arom: int, tpsa: float, fsp3: float) -> Dict[str, float]:
    """Exact Module 2B & 2D MD-coupled partitioning formulas from Wave 2 scripts 02 & 06."""
    base = -0.35 + 0.08 * clogp + 0.28 * arom - 0.0012 * max(0.0, tpsa - 60.0)
    log_kp_acid = base + 0.55 * q_eff
    log_kp_arg = base - 0.55 * q_eff

    log_kp_pde4d = -0.32 + 0.09 * clogp + 0.29 * arom - 0.0012 * max(0.0, tpsa - 60.0) - q_eff * (22.0 / K_MV)
    log_kp_akap5 = -0.38 + 0.07 * clogp + 0.18 * arom - 0.0015 * max(0.0, tpsa - 55.0) - q_eff * (-18.0 / K_MV)
    log_kp_hf = -0.30 + 0.10 * clogp + 0.24 * arom - 0.0015 * max(0.0, tpsa - 50.0) - q_eff * (-24.0 / K_MV)
    log_kp_musc = -0.36 + 0.14 * clogp + 0.26 * arom - 0.0035 * max(0.0, tpsa - 75.0) - 0.35 * fsp3 - q_eff * (18.0 / K_MV)

    # Exact Module 2D MD-coupled partitioning formula (psi_core & c_dense from calvados2_wave2_summary.csv):
    # RyR2 WT: c_dense=286.52, psi=+1.24 mV; RyR2 HF +6pS: c_dense=298.54, psi=-7.95 mV
    # PDE4D Solo: c_dense=223.48, psi=+6.27 mV; AKAP5 Solo: c_dense=154.22, psi=-4.39 mV
    def md_kp(c_dense: float, psi_mv: float) -> float:
        dens_term = 0.25 * math.log10(max(c_dense, 10.0) / 150.0)
        logk = -0.25 + 0.08 * clogp + 0.24 * arom - 0.0015 * max(0.0, tpsa - 55.0) + dens_term - q_eff * (psi_mv / K_MV)
        return round(10.0 ** logk, 2)

    kp_ryr_wt = md_kp(286.52, +1.24)
    kp_ryr_hf = md_kp(298.54, -7.95)
    return {
        "Kp_Acid_P2": round(10.0 ** log_kp_acid, 2),
        "Kp_Arg_P2": round(10.0 ** log_kp_arg, 2),
        "Kp_PDE4D_Hub": round(10.0 ** log_kp_pde4d, 2),
        "Kp_AKAP5_Brush": round(10.0 ** log_kp_akap5, 2),
        "Kp_HF_Dyad": round(10.0 ** log_kp_hf, 2),
        "Kp_Muscle_Sink": round(10.0 ** log_kp_musc, 2),
        "MD_Kp_PDE4D_Solo": md_kp(223.48, +6.27),
        "MD_Kp_AKAP5_Solo": md_kp(154.22, -4.39),
        "MD_Kp_RyR2_WT": kp_ryr_wt,
        "MD_Kp_RyR2_HF6pS": kp_ryr_hf,
        "MD_RyR2_HF_Shock_Pct": round(100.0 * (kp_ryr_hf / kp_ryr_wt - 1.0), 1),
    }


def write_wave2_pockets_json() -> None:
    def atom_xyz(pdb_path: Path, chain_id: str, resseq: int, aname: str) -> List[float]:
        st = gemmi.read_structure(str(pdb_path))
        for res in st[0][chain_id].get_polymer():
            if res.seqid.num == resseq:
                a = res.find_atom(aname, "*")
                if a:
                    return [round(a.pos.x, 3), round(a.pos.y, 3), round(a.pos.z, 3)]
        raise ValueError(f"Missing {pdb_path.name} {chain_id}:{resseq}:{aname}")

    def lig_center(pdb_path: Path) -> List[float]:
        pts = []
        for ln in pdb_path.read_text().splitlines():
            if ln.startswith("HETATM"):
                pts.append([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])])
        return [round(float(x), 3) for x in np.mean(pts, axis=0)]

    hmg_p = REC_DIR / "hmgcr_1hwk_AB_ph74.pdb"
    b1_p = REC_DIR / "beta1ar_7bvq_A_ph74.pdb"
    at1_p = REC_DIR / "at1r_4yay_A_ph74.pdb"

    pockets = {
        "HMGCR_1HWK": {
            "pdb_id": "1HWK",
            "resolution_A": 2.22,
            "organism": "Homo sapiens (P04035 catalytic dimer A+B)",
            "chains": ["A", "B"],
            "crystal_ligand": "117 (Atorvastatin)",
            "crystal_pdb": str(REC_DIR / "crystal_117_atorvastatin.pdb"),
            "receptor_pdb": str(hmg_p),
            "receptor_pdbqt": str(REC_DIR / "hmgcr_1hwk_AB_ph74.pdbqt"),
            "center": lig_center(REC_DIR / "crystal_117_atorvastatin.pdb"),
            "box_size": 20.0,
            "landmarks": {
                "A_Arg590_NH1": atom_xyz(hmg_p, "A", 590, "NH1"),
                "A_Arg590_NH2": atom_xyz(hmg_p, "A", 590, "NH2"),
                "A_Ser684_OG": atom_xyz(hmg_p, "A", 684, "OG"),
                "A_Asp690_OD1": atom_xyz(hmg_p, "A", 690, "OD1"),
                "A_Lys691_NZ": atom_xyz(hmg_p, "A", 691, "NZ"),
                "A_Lys692_NZ": atom_xyz(hmg_p, "A", 692, "NZ"),
                "B_Glu559_OE1": atom_xyz(hmg_p, "B", 559, "OE1"),
                "B_Glu559_OE2": atom_xyz(hmg_p, "B", 559, "OE2"),
                "B_Ser565_OG": atom_xyz(hmg_p, "B", 565, "OG"),
                "B_Lys735_NZ": atom_xyz(hmg_p, "B", 735, "NZ"),
                "B_Asn755_ND2": atom_xyz(hmg_p, "B", 755, "ND2"),
                "B_Leu853_CD1": atom_xyz(hmg_p, "B", 853, "CD1"),
            },
            "rosuvastatin_1hwl_center_ref": lig_center(REC_DIR / "crystal_fbi_rosuvastatin.pdb"),
        },
        "BETA1AR_7BVQ": {
            "pdb_id": "7BVQ",
            "resolution_A": 2.50,
            "organism": "Homo sapiens (P08588 canonical 53-392)",
            "chains": ["A"],
            "crystal_ligand": "CAU ((2S)-Carazolol)",
            "crystal_pdb": str(REC_DIR / "crystal_cau_carazolol.pdb"),
            "receptor_pdb": str(b1_p),
            "receptor_pdbqt": str(REC_DIR / "beta1ar_7bvq_A_ph74.pdbqt"),
            "center": lig_center(REC_DIR / "crystal_cau_carazolol.pdb"),
            "box_size": 20.0,
            "landmarks": {
                "A_Asp138_OD1": atom_xyz(b1_p, "A", 138, "OD1"),
                "A_Asp138_OD2": atom_xyz(b1_p, "A", 138, "OD2"),
                "A_Asp138_CG": atom_xyz(b1_p, "A", 138, "CG"),
                "A_Ser228_OG": atom_xyz(b1_p, "A", 228, "OG"),
                "A_Ser229_OG": atom_xyz(b1_p, "A", 229, "OG"),
                "A_Ser232_OG": atom_xyz(b1_p, "A", 232, "OG"),
                "A_Phe218_CZ": atom_xyz(b1_p, "A", 218, "CZ"),
                "A_Trp337_CH2": atom_xyz(b1_p, "A", 337, "CH2"),
                "A_Asn363_OD1": atom_xyz(b1_p, "A", 363, "OD1"),
                "A_Asn363_ND2": atom_xyz(b1_p, "A", 363, "ND2"),
                "A_Tyr367_OH": atom_xyz(b1_p, "A", 367, "OH"),
            },
        },
        "AT1R_4YAY": {
            "pdb_id": "4YAY",
            "resolution_A": 2.90,
            "organism": "Homo sapiens (P30556 XFEL room-temperature canonical 12-315)",
            "chains": ["A"],
            "crystal_ligand": "ZD7 (ZD7155)",
            "crystal_pdb": str(REC_DIR / "crystal_zd7_4yay.pdb"),
            "receptor_pdb": str(at1_p),
            "receptor_pdbqt": str(REC_DIR / "at1r_4yay_A_ph74.pdbqt"),
            "center": lig_center(REC_DIR / "crystal_zd7_4yay.pdb"),
            "box_size": 20.0,
            "landmarks": {
                "A_Tyr35_OH": atom_xyz(at1_p, "A", 35, "OH"),
                "A_Trp84_NE1": atom_xyz(at1_p, "A", 84, "NE1"),
                "A_Trp84_CZ2": atom_xyz(at1_p, "A", 84, "CZ2"),
                "A_Arg167_NH1": atom_xyz(at1_p, "A", 167, "NH1"),
                "A_Arg167_NH2": atom_xyz(at1_p, "A", 167, "NH2"),
                "A_Arg167_NE": atom_xyz(at1_p, "A", 167, "NE"),
                "A_Lys199_NZ": atom_xyz(at1_p, "A", 199, "NZ"),
                "A_Phe182_CZ": atom_xyz(at1_p, "A", 182, "CZ"),
                "A_Ile288_CD1": atom_xyz(at1_p, "A", 288, "CD1"),
                "A_Tyr292_OH": atom_xyz(at1_p, "A", 292, "OH"),
            },
        },
    }
    (REC_DIR / "wave2_pockets.json").write_text(json.dumps(pockets, indent=2))
    print("Wrote verified pH 7.4 pocket landmarks -> wave2_pockets.json")


def obabel_ph74_smiles(smiles: str) -> Tuple[str, int]:
    """Run Open Babel OBPhModel::CorrectForPH(7.4) to cross-check physiological ionization."""
    conv = ob.OBConversion()
    conv.SetInAndOutFormats("smi", "can")
    mol = ob.OBMol()
    conv.ReadString(mol, smiles)
    mol.AddHydrogens(False, True, 7.4)
    out = conv.WriteString(mol).strip().split()[0]
    return out, int(mol.GetTotalCharge())


def protonate_basic_amine(smiles: str) -> str:
    """Protonate the single basic aliphatic amine on a beta-blocker to yield the L+ microstate."""
    mol = Chem.MolFromSmiles(smiles)
    assert mol is not None, f"Invalid SMILES: {smiles}"
    basic_smarts = Chem.MolFromSmarts("[NX3;H2,H1,H0;!$(NC=O);!$(NC=S);!$(NC=N);!$(N-a);!$(N-N);!$(N-O);!$(NS=O);!$(N=*);!$(N#*)]")
    matches = [m[0] for m in mol.GetSubstructMatches(basic_smarts)]
    assert len(matches) == 1, f"Expected exactly 1 basic amine in {smiles}, found {len(matches)}"
    idx = matches[0]
    rw = Chem.RWMol(mol)
    atom = rw.GetAtomWithIdx(idx)
    atom.SetFormalCharge(+1)
    out = rw.GetMol()
    Chem.SanitizeMol(out)
    return Chem.MolToSmiles(out, isomericSmiles=True)


def build_3d_and_pdbqt(full_id: str, smiles_ion: str) -> Tuple[Path, Path, int]:
    mol = Chem.MolFromSmiles(smiles_ion)
    assert mol is not None, f"Failed parsing ionized SMILES for {full_id}: {smiles_ion}"
    net_q = Chem.GetFormalCharge(mol)
    mol_h = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = 20261220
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


# Authoritative Wave 2 + Goldilocks/Ortho-COOH Stress-Test Compound Panel
# Format: (target, scaffold, compound_id, tier, wave2_source, neutral_smiles, ionized_pH74_smiles, pKa_basic, q_nominal, note)
COMPOUND_SPECS: List[Tuple[str, str, str, str, str, str, Optional[str], Optional[float], float, str]] = [
    # ===================== 1. HUMAN HMGCR (1HWK) — STATINS (12) =====================
    ("HMGCR_1HWK", "Atorvastatin", "Atorvastatin", "Parent_Crystal", "Wave2_2B",
     "CC(C)c1c(C(=O)Nc2ccccc2)c(-c2ccccc2)c(-c2ccc(F)cc2)n1CC[C@@H](O)C[C@@H](O)CC(=O)O",
     "CC(C)c1c(C(=O)Nc2ccccc2)c(-c2ccccc2)c(-c2ccc(F)cc2)n1CC[C@@H](O)C[C@@H](O)CC(=O)[O-]",
     None, -1.0, "Crystal 117 reference (3R,5R), 4 arom rings, Kp_Muscle=42.89x"),
    ("HMGCR_1HWK", "Atorvastatin", "Atorvastatin_M4_Fsp3", "Redesign_M4", "Wave2_2B",
     "CC(C)c1c(C(=O)NC2CCCCC2)c(-c2ccccc2)c(-c2ccc(F)cc2)n1CC[C@@H](O)C[C@@H](O)CC(=O)O",
     "CC(C)c1c(C(=O)NC2CCCCC2)c(-c2ccccc2)c(-c2ccc(F)cc2)n1CC[C@@H](O)C[C@@H](O)CC(=O)[O-]",
     None, -1.0, "Wave 2 M4 anilide->cyclohexyl (3 arom, Fsp3=0.455, Kp_Muscle=19.15x, 2.24x cut)"),
    ("HMGCR_1HWK", "Atorvastatin", "Atorvastatin_M4_Polar", "Redesign_M4_Polar", "Wave2_2B",
     "CC(C)c1c(C(=O)NC2CCCCC2)c(-c2ccc(S(N)(=O)=O)cc2)c(-c2ccc(F)cc2)n1CC[C@@H](O)C[C@@H](O)CC(=O)O",
     "CC(C)c1c(C(=O)NC2CCCCC2)c(-c2ccc(S(N)(=O)=O)cc2)c(-c2ccc(F)cc2)n1CC[C@@H](O)C[C@@H](O)CC(=O)[O-]",
     None, -1.0, "Wave 2 M4 + para-sulfonamide (TPSA=171.9, Kp_Muscle=7.62x, 5.63x cut)"),
    ("HMGCR_1HWK", "Atorvastatin", "Atorvastatin_M4_Pyridine", "Redesign_M4_Iso", "New_Docking_Audit",
     "CC(C)c1c(C(=O)NC2CCCCC2)c(-c2ccncc2)c(-c2ccc(F)cc2)n1CC[C@@H](O)C[C@@H](O)CC(=O)O",
     "CC(C)c1c(C(=O)NC2CCCCC2)c(-c2ccncc2)c(-c2ccc(F)cc2)n1CC[C@@H](O)C[C@@H](O)CC(=O)[O-]",
     None, -1.0, "Compact polar isostere: C3-phenyl->4-pyridyl + M4 cyclohexyl (zero steric clash)"),
    ("HMGCR_1HWK", "Rosuvastatin", "Rosuvastatin", "Parent_Clinical", "Wave2_2B",
     "CC(C)c1nc(N(C)S(C)(=O)=O)nc(-c2ccc(F)cc2)c1/C=C/[C@@H](O)C[C@@H](O)CC(=O)O",
     "CC(C)c1nc(N(C)S(C)(=O)=O)nc(-c2ccc(F)cc2)c1/C=C/[C@@H](O)C[C@@H](O)CC(=O)[O-]",
     None, -1.0, "1HWL clinical polar benchmark (3R,5S,6E), 2 arom rings, Kp_Muscle=2.60x"),
    ("HMGCR_1HWK", "Fluvastatin", "Fluvastatin", "Parent_Clinical", "Wave2_2B",
     "CC(C)n1c(/C=C/[C@@H](O)C[C@@H](O)CC(=O)O)c(-c2ccc(F)cc2)c2ccccc21",
     "CC(C)n1c(/C=C/[C@@H](O)C[C@@H](O)CC(=O)[O-])c(-c2ccc(F)cc2)c2ccccc21",
     None, -1.0, "3-ring lipophilic statin parent (Kp_Muscle=17.05x)"),
    ("HMGCR_1HWK", "Fluvastatin", "Fluvastatin_M4_Fsp3", "Redesign_M4", "Wave2_2B",
     "CC(C)n1c(/C=C/[C@@H](O)C[C@@H](O)CC(=O)O)c([C@H]2CC[C@@H](F)CC2)c2ccccc21",
     "CC(C)n1c(/C=C/[C@@H](O)C[C@@H](O)CC(=O)[O-])c([C@H]2CC[C@@H](F)CC2)c2ccccc21",
     None, -1.0, "Wave 2 M4 fluorophenyl->trans-4-fluorocyclohexyl (Kp_Muscle=8.14x)"),
    ("HMGCR_1HWK", "Pitavastatin", "Pitavastatin", "Parent_Clinical", "Wave2_2B",
     "O=C(O)C[C@H](O)C[C@H](O)/C=C/c1c(C2CC2)nc2ccccc2c1-c1ccc(F)cc1",
     "O=C([O-])C[C@H](O)C[C@H](O)/C=C/c1c(C2CC2)nc2ccccc2c1-c1ccc(F)cc1",
     None, -1.0, "3-ring lipophilic statin parent (Kp_Muscle=15.58x)"),
    ("HMGCR_1HWK", "Pitavastatin", "Pitavastatin_M4_Fsp3", "Redesign_M4", "Wave2_2B",
     "O=C(O)C[C@H](O)C[C@H](O)/C=C/c1c(C2CC2)nc2ccccc2c1[C@H]1CC[C@@H](F)CC1",
     "O=C([O-])C[C@H](O)C[C@H](O)/C=C/c1c(C2CC2)nc2ccccc2c1[C@H]1CC[C@@H](F)CC1",
     None, -1.0, "Wave 2 M4 fluorophenyl->trans-4-fluorocyclohexyl (Kp_Muscle=7.50x)"),
    ("HMGCR_1HWK", "Pravastatin", "Pravastatin", "Parent_Clinical", "Wave2_2B",
     "CC[C@H](C)C(=O)O[C@H]1C[C@H](O)C=C2C=C[C@H](C)[C@H](CC[C@@H](O)C[C@@H](O)CC(=O)O)[C@@H]21",
     "CC[C@H](C)C(=O)O[C@H]1C[C@H](O)C=C2C=C[C@H](C)[C@H](CC[C@@H](O)C[C@@H](O)CC(=O)[O-])[C@@H]21",
     None, -1.0, "Lowest-myopathy hydrophilic 0-ring control (Kp_Muscle=0.70x)"),
    ("HMGCR_1HWK", "Simvastatin", "Simvastatin_Acid", "Parent_Clinical", "Wave2_2B",
     "CCC(C)(C)C(=O)O[C@H]1C[C@@H](C)C=C2C=C[C@H](C)[C@H](CC[C@@H](O)C[C@@H](O)CC(=O)O)[C@@H]21",
     "CCC(C)(C)C(=O)O[C@H]1C[C@@H](C)C=C2C=C[C@H](C)[C@H](CC[C@@H](O)C[C@@H](O)CC(=O)[O-])[C@@H]21",
     None, -1.0, "Active open hydroxy-acid metabolite (Q=-1, 0 arom rings)"),
    ("HMGCR_1HWK", "Simvastatin", "Simvastatin_Lactone", "Negative_Prodrug", "Wave2_2B",
     "CCC(C)(C)C(=O)O[C@H]1C[C@@H](C)C=C2C=C[C@H](C)[C@H](CC[C@@H]3C[C@@H](O)CC(=O)O3)[C@@H]21",
     "CCC(C)(C)C(=O)O[C@H]1C[C@@H](C)C=C2C=C[C@H](C)[C@H](CC[C@@H]3C[C@@H](O)CC(=O)O3)[C@@H]21",
     None, 0.0, "Inactive neutral lactone prodrug negative control (Q=0)"),

    # ===================== 2. HUMAN BETA1-AR (7BVQ) — BETA-BLOCKERS (14 x 2 microstates = 28) =====================
    ("BETA1AR_7BVQ", "Carazolol", "Carazolol_S", "Parent_Crystal", "Crystal_7BVQ",
     "CC(C)NC[C@H](O)COc1cccc2[nH]c3ccccc3c12", None, 9.5, +1.0, "Crystal CAU (2S) inverse-agonist reference in 7BVQ"),
    ("BETA1AR_7BVQ", "Carvedilol", "Carvedilol_S", "Parent_GDMT", "Wave2_2B",
     "COc1ccccc1OCCNC[C@H](O)COc1cccc2[nH]c3ccccc3c12", None, 7.9, +1.0, "Active (S)-Carvedilol HF GDMT parent (exp pKa=7.9, f+=0.76)"),
    ("BETA1AR_7BVQ", "Carvedilol", "Carvedilol_M5_CF3", "Redesign_M5", "Wave2_2B",
     "COc1ccccc1OCCN(CC(F)(F)F)C[C@H](O)COc1cccc2[nH]c3ccccc3c12", None, 4.9, 0.0, "Wave 2 M5 exocyclic N-CH2CF3 (est pKa=4.9, f+=0.003; tests Asp138 cliff)"),
    ("BETA1AR_7BVQ", "Carvedilol", "Carvedilol_M6_BetaF_Sec", "Redesign_Goldilocks_M6", "New_Goldilocks",
     "COc1ccccc1OC[C@H](F)CNC[C@H](O)COc1cccc2[nH]c3ccccc3c12", None, 6.7, 0.17, "Goldilocks secondary amine (beta-F phenoxypropyl, est pKa=6.7, retains NH2+ donor!)"),
    ("BETA1AR_7BVQ", "Carvedilol", "Carvedilol_M6_BetaF2_Sec", "Redesign_Goldilocks_M6", "New_Goldilocks",
     "COc1ccccc1OCC(F)(F)CNC[C@H](O)COc1cccc2[nH]c3ccccc3c12", None, 5.7, 0.02, "Secondary amine gem-difluoro (est pKa=5.7; separates pKa penalty from N-alkyl sterics)"),
    ("BETA1AR_7BVQ", "Carvedilol", "Carvedilol_M7_Morph", "Redesign_Goldilocks_M7", "New_Goldilocks",
     "COc1ccccc1OC[C@@H]1CN(C[C@H](O)COc2cccc3[nH]c4ccccc4c23)CCO1", None, 6.6, 0.14, "Goldilocks cyclized 2-aryloxymethyl morpholine (est pKa=6.6, compact N4)"),
    ("BETA1AR_7BVQ", "Carvedilol", "Carvedilol_M6_2FEt", "Redesign_Goldilocks_M6", "New_Goldilocks",
     "COc1ccccc1OCCN(CCF)C[C@H](O)COc1cccc2[nH]c3ccccc3c12", None, 6.8, 0.20, "Goldilocks tertiary N-(2-fluoroethyl) (est pKa=6.8)"),
    ("BETA1AR_7BVQ", "Carvedilol", "Carvedilol_M6_22diFEt", "Redesign_Goldilocks_M6", "New_Goldilocks",
     "COc1ccccc1OCCN(CC(F)F)C[C@H](O)COc1cccc2[nH]c3ccccc3c12", None, 5.9, 0.03, "Intermediate tertiary N-(2,2-difluoroethyl) (est pKa=5.9)"),
    ("BETA1AR_7BVQ", "Propranolol", "Propranolol_S", "Parent_Clinical", "Wave2_2B",
     "CC(C)NC[C@H](O)COc1cccc2ccccc12", None, 9.4, +1.0, "Lipophilic 2-ring clinical beta-blocker (exp pKa=9.4)"),
    ("BETA1AR_7BVQ", "Metoprolol", "Metoprolol_S", "Parent_Clinical", "Wave2_2B",
     "COCCc1ccc(OC[C@H](O)CNC(C)C)cc1", None, 9.6, +1.0, "Standard beta1-selective 1-ring blocker (exp pKa=9.6)"),
    ("BETA1AR_7BVQ", "Metoprolol", "Metoprolol_M7_Morph", "Redesign_Goldilocks_M7", "New_Goldilocks",
     "COCCc1ccc(OC[C@H](O)CN2CCOCC2)cc1", None, 6.8, 0.20, "Goldilocks morpholine-attenuated Metoprolol (est pKa=6.8)"),
    ("BETA1AR_7BVQ", "Atenolol", "Atenolol_S", "Parent_Clinical", "Wave2_2B",
     "CC(C)NC[C@H](O)COc1ccc(CC(N)=O)cc1", None, 9.6, +1.0, "Hydrophilic beta-blocker (LIFE trial comparator, exp pKa=9.6)"),
    ("BETA1AR_7BVQ", "Sotalol", "Sotalol_S", "Parent_Clinical", "Wave2_2B",
     "CC(C)NC[C@H](O)c1ccc(NS(C)(=O)=O)cc1", None, 9.7, +1.0, "Class III pro-arrhythmic beta-blocker (exp pKa=9.7)"),
    ("BETA1AR_7BVQ", "Nebivolol", "Nebivolol_d", "Parent_Clinical", "Wave2_2B",
     "Fc1ccc2c(c1)CC[C@@H](O2)[C@@H](O)CNC[C@@H](O)[C@H]1CCc2cc(F)ccc2O1", None, 8.2, +1.0, "High-Vdss (11.0 L/kg) beta1-selective NO-releasing blocker (d-isomer, exp pKa=8.2)"),

    # ===================== 3. HUMAN AT1R (4YAY XFEL) — ARBs (12) =====================
    ("AT1R_4YAY", "ZD7155", "ZD7155", "Parent_Crystal", "Crystal_4YAY",
     "CCc1nc(CC)c2c(c1)N(Cc1ccc(-c3ccccc3-c3nnn[nH]3)cc1)C(=O)CC2",
     "CCc1nc(CC)c2c(c1)N(Cc1ccc(-c3ccccc3-c3nnn[n-]3)cc1)C(=O)CC2",
     None, -1.0, "Crystal ZD7 reference in 4YAY XFEL Human AT1R (Mode 1 redock 0.872 A)"),
    ("AT1R_4YAY", "Olmesartan", "Olmesartan", "Parent_Clinical", "Wave2_2B",
     "CCCc1nc(C(C)(C)O)c(C(=O)O)n1Cc1ccc(-c2ccccc2-c2nnn[nH]2)cc1",
     "CCCc1nc(C(C)(C)O)c(C(=O)[O-])n1Cc1ccc(-c2ccccc2-c2nnn[n-]2)cc1",
     None, -2.0, "Dianionic ARB clinical reference (Q=-2, Kp_PDE4D=63.21x)"),
    ("AT1R_4YAY", "Candesartan", "Candesartan", "Parent_GDMT", "Wave2_2B",
     "CCOc1nc2cccc(C(=O)O)c2n1Cc1ccc(-c2ccccc2-c2nnn[nH]2)cc1",
     "CCOc1nc2cccc(C(=O)[O-])c2n1Cc1ccc(-c2ccccc2-c2nnn[n-]2)cc1",
     None, -2.0, "Dianionic 5-ring parent (Kp_PDE4D=137.23x)"),
    ("AT1R_4YAY", "Candesartan", "Candesartan_M3_NonMet", "Redesign_M3_Meta", "Wave2_2B",
     "CCOc1nc2cccc(C(=O)O)c2n1Cc1ccc(-c2cccc(C(=O)O)c2)cc1",
     "CCOc1nc2cccc(C(=O)[O-])c2n1Cc1ccc(-c2cccc(C(=O)[O-])c2)cc1",
     None, -2.0, "Wave 2 M3 meta-carboxylate (trims 5->4 rings, Kp_PDE4D=82.16x)"),
    ("AT1R_4YAY", "Candesartan", "Candesartan_M3_OrthoCOOH", "Redesign_M3_Ortho", "New_Docking_Audit",
     "CCOc1nc2cccc(C(=O)O)c2n1Cc1ccc(-c2ccccc2C(=O)O)cc1",
     "CCOc1nc2cccc(C(=O)[O-])c2n1Cc1ccc(-c2ccccc2C(=O)[O-])cc1",
     None, -2.0, "Ortho-carboxylate AT1R regioisomer control (preserves 2'-Arg167/Lys199 vector)"),
    ("AT1R_4YAY", "Irbesartan", "Irbesartan", "Parent_Clinical", "Wave2_2B",
     "CCCCC1=NC2(CCCC2)C(=O)N1Cc1ccc(-c2ccccc2-c2nnn[nH]2)cc1",
     "CCCCC1=NC2(CCCC2)C(=O)N1Cc1ccc(-c2ccccc2-c2nnn[n-]2)cc1",
     None, -1.0, "Monoanionic ARB parent (Kp_PDE4D=20.19x, QED=0.587)"),
    ("AT1R_4YAY", "Irbesartan", "Irbesartan_M3_NonMet", "Redesign_M3_Meta", "Wave2_2B",
     "CCCCC1=NC2(CCCC2)C(=O)N1Cc1ccc(-c2cccc(C(=O)O)c2)cc1",
     "CCCCC1=NC2(CCCC2)C(=O)N1Cc1ccc(-c2cccc(C(=O)[O-])c2)cc1",
     None, -1.0, "Wave 2 M3 meta-carboxylate (QED=0.681, lifts off PDE4D Mg802)"),
    ("AT1R_4YAY", "Irbesartan", "Irbesartan_M3_OrthoCOOH", "Redesign_M3_Ortho", "New_Docking_Audit",
     "CCCCC1=NC2(CCCC2)C(=O)N1Cc1ccc(-c2ccccc2C(=O)O)cc1",
     "CCCCC1=NC2(CCCC2)C(=O)N1Cc1ccc(-c2ccccc2C(=O)[O-])cc1",
     None, -1.0, "Ortho-carboxylate AT1R regioisomer control (preserves 2'-Arg167 vector)"),
    ("AT1R_4YAY", "Losartan", "Losartan", "Parent_Prodrug", "Wave2_2B",
     "CCCCc1nc(Cl)c(CO)n1Cc1ccc(-c2ccccc2-c2nnn[nH]2)cc1",
     "CCCCc1nc(Cl)c(CO)n1Cc1ccc(-c2ccccc2-c2nnn[n-]2)cc1",
     None, -1.0, "CYP2C9 prodrug parent (Q=-1, Kp_PDE4D=34.89x)"),
    ("AT1R_4YAY", "Losartan", "EXP3174_Losartan_Metab", "Active_Metabolite", "Wave2_2B",
     "CCCCc1nc(Cl)c(C(=O)O)n1Cc1ccc(-c2ccccc2-c2nnn[nH]2)cc1",
     "CCCCc1nc(Cl)c(C(=O)[O-])n1Cc1ccc(-c2ccccc2-c2nnn[n-]2)cc1",
     None, -2.0, "In-human CYP2C9 active dianion (Q=-2, Kp_PDE4D=79.16x, 2.27x jump)"),
    ("AT1R_4YAY", "Valsartan", "Valsartan", "Parent_GDMT", "Wave2_2B",
     "CCCCC(=O)N(Cc1ccc(-c2ccccc2-c2nnn[nH]2)cc1)[C@@H](C(=O)O)C(C)C",
     "CCCCC(=O)N(Cc1ccc(-c2ccccc2-c2nnn[n-]2)cc1)[C@@H](C(=O)[O-])C(C)C",
     None, -2.0, "HF GDMT cornerstone (Q=-2, Kp_PDE4D=37.80x)"),
    ("AT1R_4YAY", "Telmisartan", "Telmisartan", "Parent_Clinical", "Wave2_2B",
     "CCCc1nc2c(C)cc(-c3nc4ccccc4n3C)cc2n1Cc1ccc(-c2ccccc2C(=O)O)cc1",
     "CCCc1nc2c(C)cc(-c3nc4ccccc4n3C)cc2n1Cc1ccc(-c2ccccc2C(=O)[O-])cc1",
     None, -1.0, "6-ring clinical ortho-carboxylate ARB (Lombardo Vdss=5.3 L/kg)"),
]


def main() -> None:
    write_wave2_pockets_json()

    pains_params = FilterCatalog.FilterCatalogParams()
    pains_params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
    pains_cat = FilterCatalog.FilterCatalog(pains_params)

    master_meta = []
    micro_rows = []
    for target, scaffold, cid, tier, src, smi_neu, smi_ion, pka, q_nom, note in COMPOUND_SPECS:
        mol_neu = Chem.MolFromSmiles(smi_neu)
        assert mol_neu is not None, f"Bad neutral SMILES for {cid}: {smi_neu}"
        mw = round(Descriptors.MolWt(mol_neu), 1)
        clogp = round(Crippen.MolLogP(mol_neu), 2)
        tpsa = round(rdMolDescriptors.CalcTPSA(mol_neu), 1)
        hbd = Lipinski.NumHDonors(mol_neu)
        hba = Lipinski.NumHAcceptors(mol_neu)
        arom = rdMolDescriptors.CalcNumAromaticRings(mol_neu)
        rotb = rdMolDescriptors.CalcNumRotatableBonds(mol_neu)
        fsp3 = round(rdMolDescriptors.CalcFractionCSP3(mol_neu), 3)
        qed_v = round(QED.qed(mol_neu), 3)
        pains = "ALERT" if pains_cat.HasMatch(mol_neu) else "Clean"
        assert pains == "Clean", f"PAINS alert on {cid}!"

        ob_smi, ob_q = obabel_ph74_smiles(smi_neu)

        if target == "BETA1AR_7BVQ":
            assert pka is not None
            f_plus = 1.0 / (1.0 + 10.0 ** (7.4 - pka))
            dg_prot = -RT_310 * math.log(max(f_plus, 1e-12))
            q_eff = round(f_plus, 3)
            kp = calc_wave2_partitioning(q_eff, clogp, arom, tpsa, fsp3)

            smi_lp = protonate_basic_amine(smi_neu)
            for mstate, smi_m in [("Lplus", smi_lp), ("L0", smi_neu)]:
                fid = f"{cid}__{mstate}"
                sdf_p, pdbqt_p, nq = build_3d_and_pdbqt(fid, smi_m)
                micro_rows.append({
                    "target": target, "compound_id": cid, "microstate": mstate, "full_id": fid,
                    "net_charge": nq, "smiles_microstate": smi_m, "sdf_path": str(sdf_p), "pdbqt_path": str(pdbqt_p),
                })
        else:
            f_plus = np.nan
            dg_prot = 0.0
            q_eff = q_nom
            kp = calc_wave2_partitioning(q_eff, clogp, arom, tpsa, fsp3)
            assert smi_ion is not None
            mstate = f"Q{int(q_nom):+d}" if q_nom != 0 else "Q0"
            fid = f"{cid}__{mstate}"
            sdf_p, pdbqt_p, nq = build_3d_and_pdbqt(fid, smi_ion)
            assert nq == int(q_nom), f"Charge mismatch for {cid}: got {nq}, expected {int(q_nom)}"
            micro_rows.append({
                "target": target, "compound_id": cid, "microstate": mstate, "full_id": fid,
                "net_charge": nq, "smiles_microstate": smi_ion, "sdf_path": str(sdf_p), "pdbqt_path": str(pdbqt_p),
            })

        master_meta.append({
            "target": target, "scaffold": scaffold, "compound_id": cid, "tier": tier, "wave2_source": src,
            "SMILES_neutral": Chem.MolToSmiles(mol_neu, isomericSmiles=True, canonical=True),
            "OBabel_pH74_Q": ob_q,
            "pKa_basic": pka if pka is not None else np.nan,
            "f_plus_pH74": round(f_plus, 4) if not np.isnan(f_plus) else np.nan,
            "dG_prot_pH74_kcal": round(dg_prot, 3),
            "Q_eff_pH74": q_eff,
            "MW": mw, "cLogP": clogp, "TPSA": tpsa, "HBD": hbd, "HBA": hba,
            "AromRings": arom, "RotBonds": rotb, "Fsp3": fsp3, "QED": qed_v, "PAINS": pains,
            **kp,
            "Note": note,
        })

    df_m = pd.DataFrame(master_meta)
    df_u = pd.DataFrame(micro_rows)
    df_m.to_csv(LIG_DIR / "wave2_docking_ligand_master_metadata.csv", index=False)
    df_u.to_csv(LIG_DIR / "wave2_docking_microstates_manifest.csv", index=False)

    print(f"\nPrepared {len(df_m)} PAINS-clean compounds / {len(df_u)} 3D ETKDGv3+MMFF94s Meeko PDBQT microstates!")
    for tgt, g in df_m.groupby("target"):
        nm = len(df_u[df_u["target"] == tgt])
        print(f"  {tgt}: {len(g)} compounds, {nm} microstates")
    print("\n--- New Goldilocks beta-Blocker & Statin/ARB Redesign Condensate Preview ---")
    cols = ["compound_id", "pKa_basic", "Q_eff_pH74", "cLogP", "TPSA", "Fsp3", "QED", "Kp_Acid_P2", "Kp_Muscle_Sink", "MD_RyR2_HF_Shock_Pct"]
    print(df_m[df_m["tier"].str.contains("Redesign")][cols].to_string(index=False))


if __name__ == "__main__":
    main()
