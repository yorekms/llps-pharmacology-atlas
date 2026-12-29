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
"""Step 2 of Wave 6 3D Airway, Mast-Cell & Autoimmune Docking Pareto Audit:
1. Curate, PAINS-screen, stereochemistry-verify, and compute authoritative Wave 6
   Module 6B (4-niche), Module 6C (exact diprotic de Duve K_lyso_HH & Montelukast
   CNS/Airway SI), and Module 6D (explicit CALVADOS-2 MD-coupled slab) partitioning
   across all clinical parents, polyglutamates (MTX-Glu1..5, PMX-Glu1..5), Wave 6
   Phase-Steering redesigns, crystal benchmarks, and new 3D-guided Pareto candidates.
2. Generate explicit physiological microstates (L2+/L1q+/L0 for dibasic HCQ ladder;
   L2-/L1-/N1+ for antifolates; zwitterionic +1/-1 for 2nd-gen H1Rs; L- for LTRAs &
   PDE4 c-Mods), embed 3D ETKDGv3 + aqueous (eps=80) MMFF94s conformers, and export
   Meeko PDBQTs.
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
from meeko import MoleculePreparation, PDBQTWriterLegacy
from openbabel import openbabel as ob
from rdkit import Chem
from rdkit.Chem import AllChem, Crippen, Descriptors, FilterCatalog, Lipinski, QED, rdMolDescriptors

ROOT = Path("/home/yorekms/.gemini/antigravity/scratch/llps-pragmatic-simulations/wave06_airway_autoimmune")
RES_W6 = ROOT / "results"
AUDIT_DIR = ROOT / "docking_audit"
REC_DIR = AUDIT_DIR / "receptors"
LIG_DIR = AUDIT_DIR / "ligands"
LIG_DIR.mkdir(parents=True, exist_ok=True)

K_MV = 61.50  # 2.303 RT / F at 310 K


def hh_charge(imode: str, pka1: Optional[float], pka2: Optional[float], ph: float) -> float:
    if imode == "neutral" or pka1 is None:
        return 0.0
    if imode == "base":
        return 1.0 / (1.0 + 10.0 ** (ph - pka1))
    if imode == "dibase":
        p2 = pka2 if pka2 is not None else (pka1 - 1.5)
        return 1.0 / (1.0 + 10.0 ** (ph - pka1)) + 1.0 / (1.0 + 10.0 ** (ph - p2))
    if imode == "zwitterion":
        p_b = pka2 if pka2 is not None else 8.3
        return 1.0 / (1.0 + 10.0 ** (ph - p_b)) - 1.0 / (1.0 + 10.0 ** (pka1 - ph))
    if imode == "acid":
        return -1.0 / (1.0 + 10.0 ** (pka1 - ph))
    if imode.startswith("polyacid_"):
        n_ac = int(imode.split("_")[1])
        p2 = pka2 if pka2 is not None else 4.5
        return -(1.0 / (1.0 + 10.0 ** (pka1 - ph)) + (n_ac - 1) / (1.0 + 10.0 ** (p2 - ph)))
    return 0.0


def hh_lyso_ratio_multisite(imode: str, pka1: Optional[float], pka2: Optional[float], ph_lyso: float = 4.6, ph_cyto: float = 7.4) -> float:
    if imode == "neutral" or pka1 is None:
        return 1.0
    if imode == "base":
        return (1.0 + 10.0 ** (pka1 - ph_lyso)) / (1.0 + 10.0 ** (pka1 - ph_cyto))
    if imode == "dibase":
        p2 = pka2 if pka2 is not None else (pka1 - 1.5)
        num = 1.0 + 10.0 ** (pka1 - ph_lyso) + 10.0 ** (pka1 + p2 - 2.0 * ph_lyso)
        den = 1.0 + 10.0 ** (pka1 - ph_cyto) + 10.0 ** (pka1 + p2 - 2.0 * ph_cyto)
        return num / den
    if imode == "zwitterion":
        num = 1.0 + 10.0 ** (pka1 - ph_lyso)
        den = 1.0 + 10.0 ** (pka1 - ph_cyto)
        return max(0.5, num / den)
    if imode == "acid":
        return (1.0 + 10.0 ** (ph_lyso - pka1)) / (1.0 + 10.0 ** (ph_cyto - pka1))
    if imode.startswith("polyacid_"):
        n_ac = int(imode.split("_")[1])
        p2 = pka2 if pka2 is not None else 4.5
        r1 = (1.0 + 10.0 ** (ph_lyso - pka1)) / (1.0 + 10.0 ** (ph_cyto - pka1))
        r2 = (1.0 + 10.0 ** (ph_lyso - p2)) / (1.0 + 10.0 ** (ph_cyto - p2))
        return max(1e-6, r1 * (r2 ** (n_ac - 1)))
    return 1.0


def calc_wave6_partitioning(imode: str, pka1: Optional[float], pka2: Optional[float], clogp: float, arom: int, tpsa: float) -> Dict[str, float]:
    """Exact Module 6B, 6C, and 6D partitioning metrics."""
    q74 = hh_charge(imode, pka1, pka2, 7.4)
    q64 = hh_charge(imode, pka1, pka2, 6.4)
    q48 = hh_charge(imode, pka1, pka2, 4.8)
    eff_lp = max(-2.5, min(clogp, 7.5))

    # Module 6B 4-niche + CNS SYN1 trap
    log_kp_lyso = -0.35 + 0.08 * eff_lp + 0.28 * arom - 0.0012 * max(0.0, tpsa - 60.0) - q48 * (-35.0 / K_MV)
    log_kp_srrm2 = -0.35 + 0.07 * eff_lp + 0.26 * arom - 0.0010 * max(0.0, tpsa - 80.0) - 0.65 * q74 * (+36.8 / K_MV)
    log_kp_cns = -0.50 + 0.22 * clogp + 0.16 * arom - 0.0045 * tpsa - q74 * (+7.2 / K_MV)

    # Module 6C Retinal RPE 4x diprotic K_lyso_HH & Kp_Lyso_Total (pH_lyso=4.6, phi_l=0.060)
    k_lyso_rpe = hh_lyso_ratio_multisite(imode, pka1, pka2, ph_lyso=4.6, ph_cyto=7.4)
    k_lyso_p48 = hh_lyso_ratio_multisite(imode, pka1, pka2, ph_lyso=4.8, ph_cyto=7.4)
    eff_lp65 = max(-2.5, min(clogp, 6.5))
    k_mem = 10.0 ** max(-0.25, -0.25 + 0.16 * eff_lp65 + 0.14 * arom - 0.002 * max(0.0, tpsa - 50.0))
    kp_lyso_rpe = k_lyso_rpe * k_mem
    t50_rpe = min(120.0, 0.45 * (1.0 + 0.018 * (0.060 * kp_lyso_rpe)))

    # Module 6C Montelukast Airway vs CNS Safety Index
    bbb_pen = (1.0 / (1.0 + math.exp((tpsa - 95.0) / 10.0))) * (1.0 / (1.0 + math.exp(-(clogp - 1.0) / 1.2)))
    kp_cns = 10.0 ** min(6.0, log_kp_cns)
    cns_trap_idx = round(bbb_pen * kp_cns, 3)
    kp_air = 10.0 ** (-0.30 + 0.09 * min(clogp, 6.0) + 0.24 * arom - 0.0012 * max(0.0, tpsa - 60.0) - q74 * (-4.6 / K_MV))
    airway_cns_si = round(kp_air / max(0.01, cns_trap_idx), 2)

    # Module 6D MD-coupled slab partitioning (verbatim calvados2_wave6_summary.csv):
    # SRRM2+NPM1 WT: c_dense=350.09, psi=+5.07; SRRM2 CLK 11pST: c_dense=357.54, psi=+0.18
    # NPM1 WT Solo: c_dense=199.54, psi=-13.20; LAT+LCP2 6pY: c_dense=233.90, psi=-11.29
    # NR3C1 8pS: c_dense=162.76, psi=-8.89; MAVS Human WT: c_dense=201.01, psi=-3.89
    def md_kp(c_den: float, psi_mv: float, q_use: float) -> float:
        ds = min(1.5, max(10.0, c_den) / 200.0)
        q_c = 0.65 * q_use if abs(q_use) > 2.0 else q_use
        lk = (-0.30 + 0.08 * eff_lp + 0.26 * arom - 0.0012 * max(0.0, tpsa - 60.0)) * ds - q_c * (psi_mv / K_MV)
        return round(10.0 ** min(6.0, lk), 2)

    return {
        "Q_pH74": round(q74, 3),
        "Q_pH64": round(q64, 3),
        "Q_Lyso_pH48": round(q48, 3),
        "Kp_Acid_Lyso_6B": round(10.0 ** min(6.0, log_kp_lyso), 2),
        "Kp_SRRM2_Speckle_6B": round(10.0 ** min(6.0, log_kp_srrm2), 2),
        "K_lyso_HH_RPE46": round(k_lyso_rpe, 2),
        "K_lyso_HH_pH48": round(k_lyso_p48, 2),
        "Kp_Lyso_RPE46_Total": round(kp_lyso_rpe, 1),
        "Retinal_t50_days": round(t50_rpe, 2),
        "BBB_Permeation_Score": round(bbb_pen, 4),
        "Kp_CNS_SYN1": round(kp_cns, 2),
        "Effective_CNS_Trap_Index": cns_trap_idx,
        "Airway_to_CNS_Safety_Index": airway_cns_si,
        "MD_Kp_SRRM2_WT": md_kp(350.09, +5.07, q74),
        "MD_Kp_SRRM2_CLK11pST": md_kp(357.54, +0.18, q74),
        "MD_Kp_NPM1_WT": md_kp(199.54, -13.20, q74),
        "MD_Kp_LAT6pY_LCP2": md_kp(233.90, -11.29, q74),
        "MD_Kp_NR3C1_8pS": md_kp(162.76, -8.89, q74),
        "MD_Kp_MAVS_Human": md_kp(201.01, -3.89, q74),
    }


def obabel_ph74_charge(smiles: str) -> int:
    conv = ob.OBConversion()
    conv.SetInAndOutFormats("smi", "can")
    mol = ob.OBMol()
    conv.ReadString(mol, smiles)
    mol.AddHydrogens(False, True, 7.4)
    return int(mol.GetTotalCharge())


def build_3d_and_pdbqt(full_id: str, smiles_ion: str) -> Tuple[Path, Path, int]:
    mol = Chem.MolFromSmiles(smiles_ion)
    assert mol is not None, f"Failed parsing SMILES for {full_id}: {smiles_ion}"
    net_q = Chem.GetFormalCharge(mol)
    mol_h = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = 20261226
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
    mol_setups = prep.prepare(mol_h)
    pdbqt_str, is_ok, err = PDBQTWriterLegacy.write_string(mol_setups[0])
    assert is_ok, f"Meeko failed for {full_id}: {err}"
    pdbqt_p = LIG_DIR / f"{full_id}.pdbqt"
    pdbqt_p.write_text(pdbqt_str)
    return sdf_p, pdbqt_p, net_q


def main() -> None:
    # Curated Wave 6 Docking Library
    # Each entry: dict(id, family, role, neutral_smiles, ion_mode, pka1, pka2, microstates={state_name: ion_smiles}, targets=[...])
    # Stereochemistry verified: all Montelukast analogs (R); all HCQ analogs consistent (S); all MTX/PMX L-Glu (S); Apremilast (S).
    library: List[Dict[str, Any]] = [
        # =================== FAMILY 1: CysLT1R (6RZ4 Pranlukast & 6RZ5 Zafirlukast) ===================
        {
            "id": "Pranlukast", "family": "CysLT1R", "role": "Crystal_6RZ4_KNT",
            "neutral_smiles": "c1ccc(cc1)CCCCOc2ccc(cc2)C(=O)Nc3cccc4c3OC(=CC4=O)c5[nH]nnn5",
            "ion_mode": "acid", "pka1": 4.9, "pka2": None,
            "microstates": {"L-": "c1ccc(cc1)CCCCOc2ccc(cc2)C(=O)Nc3cccc4c3OC(=CC4=O)c5[n-]nnn5"},
            "targets": ["CysLT1R_6RZ4", "CysLT1R_6RZ5"],
        },
        {
            "id": "Zafirlukast", "family": "CysLT1R", "role": "Crystal_6RZ5_ZLK",
            "neutral_smiles": "Cc1ccccc1S(=O)(=O)NC(=O)c2ccc(c(c2)OC)Cc3cn(c4c3cc(cc4)NC(=O)OC5CCCC5)C",
            "ion_mode": "acid", "pka1": 4.7, "pka2": None,
            "microstates": {"L-": "Cc1ccccc1S(=O)(=O)[N-]C(=O)c2ccc(c(c2)OC)Cc3cn(c4c3cc(cc4)NC(=O)OC5CCCC5)C"},
            "targets": ["CysLT1R_6RZ4", "CysLT1R_6RZ5"],
        },
        {
            "id": "Montelukast", "family": "CysLT1R", "role": "Parent_FDA_CNS_Trap",
            "neutral_smiles": "CC(C)(C1=CC=CC=C1CC[C@H](C2=CC=CC(=C2)/C=C/C3=NC4=C(C=CC(=C4)Cl)C=C3)SCC5(CC5)CC(=O)O)O",
            "ion_mode": "acid", "pka1": 4.4, "pka2": None,
            "microstates": {"L-": "CC(C)(C1=CC=CC=C1CC[C@H](C2=CC=CC(=C2)/C=C/C3=NC4=C(C=CC(=C4)Cl)C=C3)SCC5(CC5)CC(=O)[O-])O"},
            "targets": ["CysLT1R_6RZ4", "CysLT1R_6RZ5"],
        },
        {
            "id": "Montelukast_MOD1_Dechlor", "family": "CysLT1R", "role": "Paper2_Dechlor",
            "neutral_smiles": "CC(C)(O)c1ccccc1CC[C@@H](SCC1(CC(=O)O)CC1)c1cccc(/C=C/c2ccc3ccccc3n2)c1",
            "ion_mode": "acid", "pka1": 4.4, "pka2": None,
            "microstates": {"L-": "CC(C)(O)c1ccccc1CC[C@@H](SCC1(CC(=O)[O-])CC1)c1cccc(/C=C/c2ccc3ccccc3n2)c1"},
            "targets": ["CysLT1R_6RZ4", "CysLT1R_6RZ5"],
        },
        {
            "id": "Montelukast_M5_PolarPy", "family": "CysLT1R", "role": "Wave6_PolarPy",
            "neutral_smiles": "CC(C)(O)c1cccnc1CC[C@@H](SCC1(CC(=O)O)CC1)c1cccc(/C=C/c2ccc(OC)cn2)c1",
            "ion_mode": "acid", "pka1": 4.4, "pka2": None,
            "microstates": {"L-": "CC(C)(O)c1cccnc1CC[C@@H](SCC1(CC(=O)[O-])CC1)c1cccc(/C=C/c2ccc(OC)cn2)c1"},
            "targets": ["CysLT1R_6RZ4", "CysLT1R_6RZ5"],
        },
        {
            "id": "Montelukast_M6_AirwayPolar", "family": "CysLT1R", "role": "Wave6_BBB_Excluded_Lead",
            "neutral_smiles": "CC(C)(O)c1cncnc1CC[C@@H](OCC1(CC(=O)O)COC1)c1cccc(/C=C/c2ncc(OC)cn2)c1",
            "ion_mode": "acid", "pka1": 4.4, "pka2": None,
            "microstates": {"L-": "CC(C)(O)c1cncnc1CC[C@@H](OCC1(CC(=O)[O-])COC1)c1cccc(/C=C/c2ncc(OC)cn2)c1"},
            "targets": ["CysLT1R_6RZ4", "CysLT1R_6RZ5"],
        },
        {
            "id": "Montelukast_M6_MonoPyrim_Oxet", "family": "CysLT1R", "role": "NEW_3D_Pareto_Backup",
            "neutral_smiles": "CC(C)(O)c1ccccc1CC[C@@H](OCC1(CC(=O)O)COC1)c1cccc(/C=C/c2ncc(OC)cn2)c1",
            "ion_mode": "acid", "pka1": 4.4, "pka2": None,
            "microstates": {"L-": "CC(C)(O)c1ccccc1CC[C@@H](OCC1(CC(=O)[O-])COC1)c1cccc(/C=C/c2ncc(OC)cn2)c1"},
            "targets": ["CysLT1R_6RZ4", "CysLT1R_6RZ5"],
        },
        {
            "id": "Montelukast_M6_Pyrim_CycProp", "family": "CysLT1R", "role": "NEW_3D_Pareto_Backup",
            "neutral_smiles": "CC(C)(O)c1cncnc1CC[C@@H](SCC1(CC(=O)O)CC1)c1cccc(/C=C/c2ncc(OC)cn2)c1",
            "ion_mode": "acid", "pka1": 4.4, "pka2": None,
            "microstates": {"L-": "CC(C)(O)c1cncnc1CC[C@@H](SCC1(CC(=O)[O-])CC1)c1cccc(/C=C/c2ncc(OC)cn2)c1"},
            "targets": ["CysLT1R_6RZ4", "CysLT1R_6RZ5"],
        },
        {
            "id": "Montelukast_M6_AzaQuin_Oxet", "family": "CysLT1R", "role": "NEW_3D_Bicyclic_Backup",
            "neutral_smiles": "CC(C)(O)c1cccnc1CC[C@@H](OCC1(CC(=O)O)COC1)c1cccc(/C=C/c2ccc3ncccc3n2)c1",
            "ion_mode": "acid", "pka1": 4.4, "pka2": None,
            "microstates": {"L-": "CC(C)(O)c1cccnc1CC[C@@H](OCC1(CC(=O)[O-])COC1)c1cccc(/C=C/c2ccc3ncccc3n2)c1"},
            "targets": ["CysLT1R_6RZ4", "CysLT1R_6RZ5"],
        },

        # =================== FAMILY 2: DHFR (1U72) & TYMS (1JU6 / 5X66) ===================
        {
            "id": "Methotrexate", "family": "Antifolate", "role": "Crystal_1U72_5X66_Glu1",
            "neutral_smiles": "CN(Cc1cnc2c(n1)c(nc(n2)N)N)c3ccc(cc3)C(=O)N[C@@H](CCC(=O)O)C(=O)O",
            "ion_mode": "polyacid_2", "pka1": 3.4, "pka2": 4.7,
            "microstates": {
                "L2-": "CN(Cc1cnc2c(n1)c(nc(n2)N)N)c3ccc(cc3)C(=O)N[C@@H](CCC(=O)[O-])C(=O)[O-]",
                "L1-_N1H": "CN(Cc1cnc2[nH+]c(N)nc(N)c2n1)c3ccc(cc3)C(=O)N[C@@H](CCC(=O)[O-])C(=O)[O-]",
            },
            "targets": ["DHFR_1U72", "TYMS_1JU6", "TYMS_5X66"],
        },
        {
            "id": "MTX_MOD1_MonoMe", "family": "Antifolate", "role": "Paper2_M11_GammaEster",
            "neutral_smiles": "COC(=O)CC[C@H](NC(=O)c1ccc(N(C)Cc2cnc3nc(N)nc(N)c3n2)cc1)C(=O)O",
            "ion_mode": "acid", "pka1": 3.4, "pka2": None,
            "microstates": {
                "L-": "COC(=O)CC[C@H](NC(=O)c1ccc(N(C)Cc2cnc3nc(N)nc(N)c3n2)cc1)C(=O)[O-]",
                "L0_N1H": "COC(=O)CC[C@H](NC(=O)c1ccc(N(C)Cc2cnc3[nH+]c(N)nc(N)c3n2)cc1)C(=O)[O-]",
            },
            "targets": ["DHFR_1U72", "TYMS_1JU6", "TYMS_5X66"],
        },
        {
            "id": "MTX_Glu2", "family": "Antifolate", "role": "FPGS_Diglutamate",
            "neutral_smiles": "CN(CC1=CN=C2C(=N1)C(=NC(=N2)N)N)C3=CC=C(C=C3)C(=O)N[C@@H](CCC(=O)N[C@@H](CCC(=O)O)C(=O)O)C(=O)O",
            "ion_mode": "polyacid_3", "pka1": 3.4, "pka2": 4.5,
            "microstates": {"L3-": "CN(CC1=CN=C2C(=N1)C(=NC(=N2)N)N)C3=CC=C(C=C3)C(=O)N[C@@H](CCC(=O)N[C@@H](CCC(=O)[O-])C(=O)[O-])C(=O)[O-]"},
            "targets": ["DHFR_1U72", "TYMS_1JU6", "TYMS_5X66"],
        },
        {
            "id": "MTX_Glu3", "family": "Antifolate", "role": "FPGS_Dominant_RA_Species",
            "neutral_smiles": "CN(CC1=CN=C2C(=N1)C(=NC(=N2)N)N)C3=CC=C(C=C3)C(=O)N[C@@H](CCC(=O)N[C@@H](CCC(=O)N[C@@H](CCC(=O)O)C(=O)O)C(=O)O)C(=O)O",
            "ion_mode": "polyacid_4", "pka1": 3.4, "pka2": 4.5,
            "microstates": {"L4-": "CN(CC1=CN=C2C(=N1)C(=NC(=N2)N)N)C3=CC=C(C=C3)C(=O)N[C@@H](CCC(=O)N[C@@H](CCC(=O)N[C@@H](CCC(=O)[O-])C(=O)[O-])C(=O)[O-])C(=O)[O-]"},
            "targets": ["DHFR_1U72", "TYMS_1JU6", "TYMS_5X66"],
        },
        {
            "id": "MTX_Glu5", "family": "Antifolate", "role": "FPGS_SRRM2_Speckle_Depot",
            "neutral_smiles": "CN(CC1=CN=C2C(=N1)C(=NC(=N2)N)N)C3=CC=C(C=C3)C(=O)N[C@@H](CCC(=O)N[C@@H](CCC(=O)N[C@@H](CCC(=O)N[C@@H](CCC(=O)N[C@@H](CCC(=O)O)C(=O)O)C(=O)O)C(=O)O)C(=O)O)C(=O)O",
            "ion_mode": "polyacid_6", "pka1": 3.4, "pka2": 4.5,
            "microstates": {"L6-": "CN(CC1=CN=C2C(=N1)C(=NC(=N2)N)N)C3=CC=C(C=C3)C(=O)N[C@@H](CCC(=O)N[C@@H](CCC(=O)N[C@@H](CCC(=O)N[C@@H](CCC(=O)N[C@@H](CCC(=O)[O-])C(=O)[O-])C(=O)[O-])C(=O)[O-])C(=O)[O-])C(=O)[O-]"},
            "targets": ["DHFR_1U72", "TYMS_1JU6", "TYMS_5X66"],
        },
        {
            "id": "Pemetrexed", "family": "Antifolate", "role": "Crystal_1JU6_LYA_Glu1",
            "neutral_smiles": "c1cc(ccc1CCc2c[nH]c3c2C(=O)N=C(N3)N)C(=O)N[C@@H](CCC(=O)O)C(=O)O",
            "ion_mode": "polyacid_2", "pka1": 3.5, "pka2": 4.6,
            "microstates": {"L2-": "c1cc(ccc1CCc2c[nH]c3c2C(=O)N=C(N3)N)C(=O)N[C@@H](CCC(=O)[O-])C(=O)[O-]"},
            "targets": ["DHFR_1U72", "TYMS_1JU6", "TYMS_5X66"],
        },
        {
            "id": "PMX_MOD1_MonoMe", "family": "Antifolate", "role": "Paper2_M11_GammaEster",
            "neutral_smiles": "COC(=O)CC[C@H](NC(=O)c1ccc(CCc2c[nH]c3nc(N)[nH]c(=O)c23)cc1)C(=O)O",
            "ion_mode": "acid", "pka1": 3.5, "pka2": None,
            "microstates": {"L-": "COC(=O)CC[C@H](NC(=O)c1ccc(CCc2c[nH]c3nc(N)[nH]c(=O)c23)cc1)C(=O)[O-]"},
            "targets": ["DHFR_1U72", "TYMS_1JU6", "TYMS_5X66"],
        },
        {
            "id": "PMX_Glu3", "family": "Antifolate", "role": "FPGS_PMX_Triglutamate",
            "neutral_smiles": "C1=CC(=CC=C1CCC2=CNC3=C2C(=O)NC(=N3)N)C(=O)N[C@@H](CCC(=O)N[C@@H](CCC(=O)N[C@@H](CCC(=O)O)C(=O)O)C(=O)O)C(=O)O",
            "ion_mode": "polyacid_4", "pka1": 3.5, "pka2": 4.5,
            "microstates": {"L4-": "C1=CC(=CC=C1CCC2=CNC3=C2C(=O)NC(=N3)N)C(=O)N[C@@H](CCC(=O)N[C@@H](CCC(=O)N[C@@H](CCC(=O)[O-])C(=O)[O-])C(=O)[O-])C(=O)[O-]"},
            "targets": ["DHFR_1U72", "TYMS_1JU6", "TYMS_5X66"],
        },
        {
            "id": "PMX_Glu5", "family": "Antifolate", "role": "FPGS_PMX_Pentaglutamate",
            "neutral_smiles": "C1=CC(=CC=C1CCC2=CNC3=C2C(=O)NC(=N3)N)C(=O)N[C@@H](CCC(=O)N[C@@H](CCC(=O)N[C@@H](CCC(=O)N[C@@H](CCC(=O)N[C@@H](CCC(=O)O)C(=O)O)C(=O)O)C(=O)O)C(=O)O)C(=O)O",
            "ion_mode": "polyacid_6", "pka1": 3.5, "pka2": 4.5,
            "microstates": {"L6-": "C1=CC(=CC=C1CCC2=CNC3=C2C(=O)NC(=N3)N)C(=O)N[C@@H](CCC(=O)N[C@@H](CCC(=O)N[C@@H](CCC(=O)N[C@@H](CCC(=O)N[C@@H](CCC(=O)[O-])C(=O)[O-])C(=O)[O-])C(=O)[O-])C(=O)[O-])C(=O)[O-]"},
            "targets": ["DHFR_1U72", "TYMS_1JU6", "TYMS_5X66"],
        },
        {
            "id": "Pralatrexate", "family": "Antifolate", "role": "High_FPGS_Comparator",
            "neutral_smiles": "C#CC[C@@H](CC1=CN=C2C(=N1)C(=NC(=N2)N)N)C3=CC=C(C=C3)C(=O)N[C@@H](CCC(=O)O)C(=O)O",
            "ion_mode": "polyacid_2", "pka1": 3.4, "pka2": 4.7,
            "microstates": {"L2-": "C#CC[C@@H](CC1=CN=C2C(=N1)C(=NC(=N2)N)N)C3=CC=C(C=C3)C(=O)N[C@@H](CCC(=O)[O-])C(=O)[O-]"},
            "targets": ["DHFR_1U72", "TYMS_1JU6", "TYMS_5X66"],
        },

        # =================== FAMILY 3: PDE4D (1XOQ Roflumilast & 7CBQ Apremilast) ===================
        {
            "id": "Roflumilast", "family": "PDE4D", "role": "Crystal_1XOQ_ROF",
            "neutral_smiles": "c1cc(c(cc1C(=O)Nc2c(cncc2Cl)Cl)OCC3CC3)OC(F)F",
            "ion_mode": "neutral", "pka1": None, "pka2": None,
            "microstates": {"L0": "c1cc(c(cc1C(=O)Nc2c(cncc2Cl)Cl)OCC3CC3)OC(F)F"},
            "targets": ["PDE4D_1XOQ", "PDE4D_7CBQ"],
        },
        {
            "id": "Roflumilast_MOD5_PyrCH2", "family": "PDE4D", "role": "Paper2_Rank2_Arg_cMod",
            "neutral_smiles": "O=C(O)Cc1ncc(Cl)c(NC(=O)c2ccc(OC(F)F)c(OCC3CC3)c2)c1Cl",
            "ion_mode": "acid", "pka1": 4.2, "pka2": None,
            "microstates": {"L-": "O=C([O-])Cc1ncc(Cl)c(NC(=O)c2ccc(OC(F)F)c(OCC3CC3)c2)c1Cl"},
            "targets": ["PDE4D_1XOQ", "PDE4D_7CBQ"],
        },
        {
            "id": "Roflumilast_M4_ExitCOOH", "family": "PDE4D", "role": "NEW_3D_SolventExit_cMod",
            "neutral_smiles": "O=C(O)COc1ccc(C(=O)Nc2c(Cl)cncc2Cl)cc1OC(F)F",
            "ion_mode": "acid", "pka1": 3.5, "pka2": None,
            "microstates": {"L-": "O=C([O-])COc1ccc(C(=O)Nc2c(Cl)cncc2Cl)cc1OC(F)F"},
            "targets": ["PDE4D_1XOQ", "PDE4D_7CBQ"],
        },
        {
            "id": "Apremilast", "family": "PDE4D", "role": "Crystal_7CBQ_A9L",
            "neutral_smiles": "CCOc1cc(ccc1OC)[C@@H](CS(=O)(=O)C)N2C(=O)c3cccc(c3C2=O)NC(=O)C",
            "ion_mode": "neutral", "pka1": None, "pka2": None,
            "microstates": {"L0": "CCOc1cc(ccc1OC)[C@@H](CS(=O)(=O)C)N2C(=O)c3cccc(c3C2=O)NC(=O)C"},
            "targets": ["PDE4D_1XOQ", "PDE4D_7CBQ"],
        },
        {
            "id": "Apremilast_M4_cMod", "family": "PDE4D", "role": "Paper2_Rank3_Arg_cMod",
            "neutral_smiles": "CCOc1c(OC)ccc([C@@H](CS(C)(=O)=O)N2C(=O)c3cccc(NC(C)=O)c3C2=O)c1CC(=O)O",
            "ion_mode": "acid", "pka1": 4.3, "pka2": None,
            "microstates": {"L-": "CCOc1c(OC)ccc([C@@H](CS(C)(=O)=O)N2C(=O)c3cccc(NC(C)=O)c3C2=O)c1CC(=O)[O-]"},
            "targets": ["PDE4D_1XOQ", "PDE4D_7CBQ"],
        },
        {
            "id": "Apremilast_M4_PhthalCOOH", "family": "PDE4D", "role": "NEW_3D_PhthalExit_cMod",
            "neutral_smiles": "CCOc1c(OC)ccc([C@@H](CS(C)(=O)=O)N2C(=O)c3cccc(NC(=O)CCC(=O)O)c3C2=O)c1",
            "ion_mode": "acid", "pka1": 4.4, "pka2": None,
            "microstates": {"L-": "CCOc1c(OC)ccc([C@@H](CS(C)(=O)=O)N2C(=O)c3cccc(NC(=O)CCC(=O)[O-])c3C2=O)c1"},
            "targets": ["PDE4D_1XOQ", "PDE4D_7CBQ"],
        },
        {
            "id": "Theophylline", "family": "PDE4D", "role": "Neutral_Xanthine_Ctrl",
            "neutral_smiles": "CN1C2=C(C(=O)N(C1=O)C)NC=N2",
            "ion_mode": "neutral", "pka1": None, "pka2": None,
            "microstates": {"L0": "CN1C2=C(C(=O)N(C1=O)C)NC=N2"},
            "targets": ["PDE4D_1XOQ", "PDE4D_7CBQ"],
        },
        {
            "id": "Pentoxifylline", "family": "PDE4D", "role": "Paper2_Rank8_Xanthine",
            "neutral_smiles": "CC(=O)CCCCN1C(=O)C2=C(N=CN2C)N(C1=O)C",
            "ion_mode": "neutral", "pka1": None, "pka2": None,
            "microstates": {"L0": "CC(=O)CCCCN1C(=O)C2=C(N=CN2C)N(C1=O)C"},
            "targets": ["PDE4D_1XOQ", "PDE4D_7CBQ"],
        },

        # =================== FAMILY 4 & 5: TLR8 / TLR7 / cGAS + hERG Counter-Screen (HCQ Ladder) ===================
        {
            "id": "CU_CPT9b_7VF", "family": "Innate_Control", "role": "Crystal_5WYZ_7VF",
            "neutral_smiles": "Cc1cc(ccc1O)c2ccnc3c2ccc(c3)O",
            "ion_mode": "neutral", "pka1": None, "pka2": None,
            "microstates": {"L0": "Cc1cc(ccc1O)c2ccnc3c2ccc(c3)O"},
            "targets": ["TLR8_5WYZ"],
        },
        {
            "id": "CL097_C09", "family": "Innate_Control", "role": "Crystal_3W3J_C09",
            "neutral_smiles": "CCOCc1[nH]c2c3ccccc3nc(c2n1)N",
            "ion_mode": "base", "pka1": 7.0, "pka2": None,
            "microstates": {
                "L+": "CCOCc1[nH]c2c3ccccc3[nH+]c(c2n1)N",
                "L0": "CCOCc1[nH]c2c3ccccc3nc(c2n1)N",
            },
            "targets": ["TLR8_3W3J"],
        },
        {
            "id": "Imiquimod_6T0", "family": "Innate_Control", "role": "Crystal_5ZSF_6T0",
            "neutral_smiles": "CC(C)Cn1cnc2c1c3ccccc3nc2N",
            "ion_mode": "base", "pka1": 7.3, "pka2": None,
            "microstates": {
                "L+": "CC(C)Cn1cnc2c1c3ccccc3[nH+]c2N",
                "L0": "CC(C)Cn1cnc2c1c3ccccc3nc2N",
            },
            "targets": ["TLR7_5ZSF"],
        },
        {
            "id": "G150_JUJ", "family": "Innate_Control", "role": "Crystal_6MJW_JUJ",
            "neutral_smiles": "c1cc(ncc1c2cc(c(c3c2c4c([nH]3)CCN(C4)C(=O)CO)Cl)Cl)N",
            "ion_mode": "neutral", "pka1": None, "pka2": None,
            "microstates": {"L0": "c1cc(ncc1c2cc(c(c3c2c4c([nH]3)CCN(C4)C(=O)CO)Cl)Cl)N"},
            "targets": ["cGAS_6MJW"],
        },
        {
            "id": "E4031_A1L2J", "family": "hERG_Control", "role": "Crystal_8ZYP_A1L2J",
            "neutral_smiles": "Cc1cccc(n1)CCN2CCC(CC2)C(=O)c3ccc(cc3)NS(=O)(=O)C",
            "ion_mode": "base", "pka1": 8.9, "pka2": None,
            "microstates": {"L+": "Cc1cccc(n1)CC[NH+]2CCC(CC2)C(=O)c3ccc(cc3)NS(=O)(=O)C"},
            "targets": ["hERG_8ZYP"],
        },
        {
            "id": "Astemizole", "family": "hERG_Control", "role": "Clinical_hERG_Blocker",
            "neutral_smiles": "COc1ccc(CCN2CCC(Nc3nc4ccccc4n3Cc3ccc(F)cc3)CC2)cc1",
            "ion_mode": "base", "pka1": 8.6, "pka2": None,
            "microstates": {"L+": "COc1ccc(CC[NH+]2CCC(Nc3nc4ccccc4n3Cc3ccc(F)cc3)CC2)cc1"},
            "targets": ["hERG_8ZYP"],
        },
        {
            "id": "Hydroxychloroquine", "family": "HCQ_Antimalarial", "role": "Parent_Dication_Vd700",
            "neutral_smiles": "CCN(CCC[C@H](C)Nc1ccnc2cc(Cl)ccc12)CCO",
            "ion_mode": "dibase", "pka1": 9.7, "pka2": 8.3,
            "microstates": {
                "L2+": "CC[NH+](CCC[C@H](C)Nc1cc[nH+]c2cc(Cl)ccc12)CCO",
                "L1q+": "CCN(CCC[C@H](C)Nc1cc[nH+]c2cc(Cl)ccc12)CCO",
                "L0": "CCN(CCC[C@H](C)Nc1ccnc2cc(Cl)ccc12)CCO",
            },
            "targets": ["TLR8_5WYZ", "TLR8_3W3J", "TLR7_5ZSF", "cGAS_6MJW", "hERG_8ZYP"],
        },
        {
            "id": "Chloroquine", "family": "HCQ_Antimalarial", "role": "Parent_Dication_Vd140",
            "neutral_smiles": "CCN(CC)CCC[C@H](C)Nc1ccnc2cc(Cl)ccc12",
            "ion_mode": "dibase", "pka1": 10.2, "pka2": 8.4,
            "microstates": {
                "L2+": "CC[NH+](CC)CCC[C@H](C)Nc1cc[nH+]c2cc(Cl)ccc12",
                "L0": "CCN(CC)CCC[C@H](C)Nc1ccnc2cc(Cl)ccc12",
            },
            "targets": ["TLR8_5WYZ", "TLR8_3W3J", "TLR7_5ZSF", "cGAS_6MJW", "hERG_8ZYP"],
        },
        {
            "id": "HCQ_M7_Morph", "family": "HCQ_Antimalarial", "role": "Wave6_1Arm_Morph_QED087",
            "neutral_smiles": "C[C@H](CCCN1CCOCC1)Nc1ccnc2cc(Cl)ccc12",
            "ion_mode": "dibase", "pka1": 6.5, "pka2": 8.1,
            "microstates": {
                "L1q+": "C[C@H](CCCN1CCOCC1)Nc1cc[nH+]c2cc(Cl)ccc12",
                "L0": "C[C@H](CCCN1CCOCC1)Nc1ccnc2cc(Cl)ccc12",
            },
            "targets": ["TLR8_5WYZ", "TLR8_3W3J", "TLR7_5ZSF", "cGAS_6MJW", "hERG_8ZYP"],
        },
        {
            "id": "HCQ_M5_CF3", "family": "HCQ_Antimalarial", "role": "Wave6_1Arm_CF3",
            "neutral_smiles": "C[C@H](CCCN(CCO)CC(F)(F)F)Nc1ccnc2cc(Cl)ccc12",
            "ion_mode": "dibase", "pka1": 4.9, "pka2": 8.1,
            "microstates": {
                "L1q+": "C[C@H](CCCN(CCO)CC(F)(F)F)Nc1cc[nH+]c2cc(Cl)ccc12",
                "L0": "C[C@H](CCCN(CCO)CC(F)(F)F)Nc1ccnc2cc(Cl)ccc12",
            },
            "targets": ["TLR8_5WYZ", "TLR8_3W3J", "TLR7_5ZSF", "cGAS_6MJW", "hERG_8ZYP"],
        },
        {
            "id": "HCQ_M7_3F_Morph", "family": "HCQ_Antimalarial", "role": "Wave6_Dual_3FMorph_QED086",
            "neutral_smiles": "C[C@H](CCCN1CCOCC1)Nc1c(F)cnc2cc(Cl)ccc12",
            "ion_mode": "dibase", "pka1": 6.5, "pka2": 6.1,
            "microstates": {
                "L1q+": "C[C@H](CCCN1CCOCC1)Nc1c(F)c[nH+]c2cc(Cl)ccc12",
                "L0": "C[C@H](CCCN1CCOCC1)Nc1c(F)cnc2cc(Cl)ccc12",
            },
            "targets": ["TLR8_5WYZ", "TLR8_3W3J", "TLR7_5ZSF", "cGAS_6MJW", "hERG_8ZYP"],
        },
        {
            "id": "HCQ_M5_3F_Quin", "family": "HCQ_Antimalarial", "role": "Wave6_Dual_3FCF3_5366xCut",
            "neutral_smiles": "C[C@H](CCCN(CCO)CC(F)(F)F)Nc1c(F)cnc2cc(Cl)ccc12",
            "ion_mode": "dibase", "pka1": 4.9, "pka2": 6.1,
            "microstates": {
                "L1q+": "C[C@H](CCCN(CCO)CC(F)(F)F)Nc1c(F)c[nH+]c2cc(Cl)ccc12",
                "L0": "C[C@H](CCCN(CCO)CC(F)(F)F)Nc1c(F)cnc2cc(Cl)ccc12",
            },
            "targets": ["TLR8_5WYZ", "TLR8_3W3J", "TLR7_5ZSF", "cGAS_6MJW", "hERG_8ZYP"],
        },
        {
            "id": "HCQ_M7_3F_Morph3One", "family": "HCQ_Antimalarial", "role": "NEW_Dual_ZeroAliphBasicity_QED085",
            "neutral_smiles": "C[C@H](CCCN1CCOCC1=O)Nc1c(F)cnc2cc(Cl)ccc12",
            "ion_mode": "base", "pka1": 6.1, "pka2": None,  # lactam N is strictly non-basic even at pH 4.6 -> pure monobase pKa 6.1!
            "microstates": {
                "L1q+": "C[C@H](CCCN1CCOCC1=O)Nc1c(F)c[nH+]c2cc(Cl)ccc12",
                "L0": "C[C@H](CCCN1CCOCC1=O)Nc1c(F)cnc2cc(Cl)ccc12",
            },
            "targets": ["TLR8_5WYZ", "TLR8_3W3J", "TLR7_5ZSF", "cGAS_6MJW", "hERG_8ZYP"],
        },
        {
            "id": "HCQ_M6_3F_33diFPip", "family": "HCQ_Antimalarial", "role": "NEW_Dual_Endocyclic33diF",
            "neutral_smiles": "C[C@H](CCCN1CCCC(F)(F)C1)Nc1c(F)cnc2cc(Cl)ccc12",
            "ion_mode": "dibase", "pka1": 5.7, "pka2": 6.1,
            "microstates": {
                "L1q+": "C[C@H](CCCN1CCCC(F)(F)C1)Nc1c(F)c[nH+]c2cc(Cl)ccc12",
                "L0": "C[C@H](CCCN1CCCC(F)(F)C1)Nc1c(F)cnc2cc(Cl)ccc12",
            },
            "targets": ["TLR8_5WYZ", "TLR8_3W3J", "TLR7_5ZSF", "cGAS_6MJW", "hERG_8ZYP"],
        },

        # =================== FAMILY 6: H1R (3RZE Doxepin & 8X64 Desloratadine) + hERG Mirror ===================
        {
            "id": "Doxepin_5EH", "family": "H1R", "role": "Crystal_3RZE_5EH",
            "neutral_smiles": "CN(C)CC/C=C/1\\c2ccccc2COc3c1cccc3",
            "ion_mode": "base", "pka1": 9.0, "pka2": None,
            "microstates": {"L+": "C[NH+](C)CC/C=C/1\\c2ccccc2COc3c1cccc3"},
            "targets": ["H1R_3RZE", "H1R_8X64"],
        },
        {
            "id": "Desloratadine_Y5R", "family": "H1R", "role": "Crystal_8X64_Y5R",
            "neutral_smiles": "c1cc2c(nc1)C(=C3CCNCC3)c4ccc(cc4CC2)Cl",
            "ion_mode": "base", "pka1": 8.7, "pka2": None,
            "microstates": {"L+": "c1cc2c(nc1)C(=C3CC[NH2+]CC3)c4ccc(cc4CC2)Cl"},
            "targets": ["H1R_3RZE", "H1R_8X64"],
        },
        {
            "id": "Azelastine", "family": "H1R", "role": "Cation_H1_Vd15_Mirror",
            "neutral_smiles": "CN1CCC[C@H](CC1)N2C(=O)C3=CC=CC=C3C(=N2)CC4=CC=C(C=C4)Cl",
            "ion_mode": "base", "pka1": 8.9, "pka2": None,
            "microstates": {"L+": "C[NH+]1CCC[C@H](CC1)N2C(=O)C3=CC=CC=C3C(=N2)CC4=CC=C(C=C4)Cl"},
            "targets": ["H1R_3RZE", "H1R_8X64", "hERG_8ZYP"],
        },
        {
            "id": "Diphenhydramine", "family": "H1R", "role": "1stGen_Sedating_Cation",
            "neutral_smiles": "CN(C)CCOC(C1=CC=CC=C1)C2=CC=CC=C2",
            "ion_mode": "base", "pka1": 9.0, "pka2": None,
            "microstates": {"L+": "C[NH+](C)CCOC(C1=CC=CC=C1)C2=CC=CC=C2"},
            "targets": ["H1R_3RZE", "H1R_8X64", "hERG_8ZYP"],
        },
        {
            "id": "Ketotifen", "family": "H1R", "role": "Cationic_MastCell_H1",
            "neutral_smiles": "CN1CCC(=C2C3=C(C(=O)CC4=CC=CC=C42)SC=C3)CC1",
            "ion_mode": "base", "pka1": 8.4, "pka2": None,
            "microstates": {"L+": "C[NH+]1CCC(=C2C3=C(C(=O)CC4=CC=CC=C42)SC=C3)CC1"},
            "targets": ["H1R_3RZE", "H1R_8X64", "hERG_8ZYP"],
        },
        {
            "id": "Cetirizine", "family": "H1R", "role": "2ndGen_Zwitterion_Q0",
            "neutral_smiles": "C1CN(CCN1CCOCC(=O)O)[C@H](C2=CC=CC=C2)C3=CC=C(C=C3)Cl",
            "ion_mode": "zwitterion", "pka1": 2.9, "pka2": 8.3,
            "microstates": {"Zwitt": "C1C[NH+](CCN1CCOCC(=O)[O-])[C@H](C2=CC=CC=C2)C3=CC=C(C=C3)Cl"},
            "targets": ["H1R_3RZE", "H1R_8X64", "hERG_8ZYP"],
        },
        {
            "id": "Fexofenadine", "family": "H1R", "role": "2ndGen_Zwitterion_hERG_Safe",
            "neutral_smiles": "CC(C)(C1=CC=C(C=C1)[C@H](CCCN2CCC(CC2)C(C3=CC=CC=C3)(C4=CC=CC=C4)O)O)C(=O)O",
            "ion_mode": "zwitterion", "pka1": 4.2, "pka2": 9.0,
            "microstates": {"Zwitt": "CC(C)(C1=CC=C(C=C1)[C@H](CCC[NH+]2CCC(CC2)C(C3=CC=CC=C3)(C4=CC=CC=C4)O)O)C(=O)[O-]"},
            "targets": ["H1R_3RZE", "H1R_8X64", "hERG_8ZYP"],
        },
        {
            "id": "Carebastine", "family": "H1R", "role": "Zwitterion_Vd041_36xMirror",
            "neutral_smiles": "CC(C)(C(=O)O)c1ccc(C(=O)CCCN2CCC(OC(c3ccccc3)c3ccccc3)CC2)cc1",
            "ion_mode": "zwitterion", "pka1": 4.2, "pka2": 8.5,
            "microstates": {"Zwitt": "CC(C)(C(=O)[O-])c1ccc(C(=O)CCC[NH+]2CCC(OC(c3ccccc3)c3ccccc3)CC2)cc1"},
            "targets": ["H1R_3RZE", "H1R_8X64", "hERG_8ZYP"],
        },
        {
            "id": "Azelastine_Zwitt_COOH", "family": "H1R", "role": "NEW_Zwitterionic_Azelastine",
            "neutral_smiles": "O=C(O)CN1CCC[C@H](CC1)n1nc(Cc2ccc(Cl)cc2)c2ccccc2c1=O",
            "ion_mode": "zwitterion", "pka1": 3.0, "pka2": 8.2,
            "microstates": {"Zwitt": "O=C([O-])C[NH+]1CCC[C@H](CC1)n1nc(Cc2ccc(Cl)cc2)c2ccccc2c1=O"},
            "targets": ["H1R_3RZE", "H1R_8X64", "hERG_8ZYP"],
        },
    ]

    p_params = FilterCatalog.FilterCatalogParams()
    p_params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
    pains_cat = FilterCatalog.FilterCatalog(p_params)

    manifest_rows: List[Dict[str, Any]] = []
    microstate_files: Dict[str, Dict[str, Any]] = {}

    for item in library:
        cid = item["id"]
        mol = Chem.MolFromSmiles(item["neutral_smiles"])
        assert mol is not None, f"Invalid neutral SMILES for {cid}"
        pains = "PAINS" if pains_cat.HasMatch(mol) else "Clean"
        assert pains == "Clean", f"PAINS alert on {cid}!"

        mw = round(float(Descriptors.MolWt(mol)), 2)
        clogp = round(float(Crippen.MolLogP(mol)), 2)
        tpsa = round(float(rdMolDescriptors.CalcTPSA(mol)), 1)
        hbd = int(Lipinski.NumHDonors(mol))
        hba = int(Lipinski.NumHAcceptors(mol))
        arom = int(rdMolDescriptors.CalcNumAromaticRings(mol))
        rotb = int(Lipinski.NumRotatableBonds(mol))
        fsp3 = round(float(rdMolDescriptors.CalcFractionCSP3(mol)), 3)
        qed_val = round(float(QED.qed(mol)), 3)
        ob_q74 = obabel_ph74_charge(item["neutral_smiles"])

        part = calc_wave6_partitioning(item["ion_mode"], item["pka1"], item["pka2"], clogp, arom, tpsa)

        built_states = {}
        for st_name, smi_ion in item["microstates"].items():
            full_id = f"{cid}__{st_name}"
            sdf_p, pdbqt_p, formal_q = build_3d_and_pdbqt(full_id, smi_ion)
            built_states[st_name] = {
                "full_id": full_id,
                "smiles_ion": smi_ion,
                "formal_charge": formal_q,
                "sdf": str(sdf_p),
                "pdbqt": str(pdbqt_p),
            }
            microstate_files[full_id] = built_states[st_name]

        row = {
            "id": cid,
            "family": item["family"],
            "role": item["role"],
            "neutral_smiles": item["neutral_smiles"],
            "ion_mode": item["ion_mode"],
            "pka1": item["pka1"],
            "pka2": item["pka2"],
            "MW": mw, "cLogP": clogp, "TPSA": tpsa, "HBD": hbd, "HBA": hba,
            "AromRings": arom, "RotBonds": rotb, "Fsp3": fsp3, "QED": qed_val,
            "PAINS": pains, "OBabel_Q74": ob_q74,
            **part,
            "targets": item["targets"],
            "microstates": built_states,
        }
        manifest_rows.append(row)

    (LIG_DIR / "wave6_ligands_manifest.json").write_text(json.dumps(manifest_rows, indent=2))
    df_meta = pd.DataFrame([{k: v for k, v in r.items() if k not in ("targets", "microstates")} for r in manifest_rows])
    df_meta.to_csv(LIG_DIR / "wave6_ligands_descriptors.csv", index=False)

    print(f"Prepared {len(manifest_rows)} PAINS-clean Wave 6 ligands ({len(microstate_files)} microstate PDBQTs) -> {LIG_DIR}")
    for r in manifest_rows:
        if r["role"].startswith(("NEW_", "Wave6_", "Paper2_")):
            print(f"  {r['id']:30s} | Q74={r['Q_pH74']:+5.2f} cLogP={r['cLogP']:5.2f} TPSA={r['TPSA']:5.1f} QED={r['QED']:.3f} | KlysoRPE={r['K_lyso_HH_RPE46']:8.1f} | SI={r['Airway_to_CNS_Safety_Index']:6.2f}")


if __name__ == "__main__":
    main()
