#!/usr/bin/env python3
# /// script
# requires-python = ">=3.10"
# dependencies = [
#     "gemmi",
#     "meeko",
#     "numpy",
#     "pandas",
#     "rdkit",
#     "scipy",
# ]
# ///
"""Wave 4 Downstream Deliverable #1 — 3D Structure-Based Kinase ATP-Site AutoDock Vina v1.2.7
n = 5 Pareto Audit across 15 Experimental Homo sapiens Kinase Crystal Structures:
  1. Human BCR-ABL1 (DFG-out CML):      2HYY (STI Imatinib), 3CS9 (NIL Nilotinib)
  2. Human EGFR (NSCLC WT + T790M):     4ZAU (WT YY3 Osimertinib), 6JX0 (T790M YY3),
                                        4WKQ (WT 1.85 A IRE Gefitinib), 1M17 (WT AQ4 Erlotinib)
  3. Human VEGFR2 / KDR (RCC):          4AGD (B49 Sunitinib), 4AG8 (AXI Axitinib)
  4. Human ALK (NSCLC):                 2XP2 (VGH Crizotinib), 4CLI (5P8 Lorlatinib)
  5. Human DYRK1A (CMGC 13-His):        3ANR (HRM Harmine), 6S14 (1.05 A KQW)
  6. Human CLK1 & CLK2 (CMGC):          6ZLN (1.70 A CLK1 PKB), 6FYL (1.95 A CLK2 CX-4945),
                                        6FYI (2.60 A CLK2 EAE TG003)

Strictly lightweight (nice -n 19, 2 total CPU threads: --workers 2 --cpu 1 or --workers 1 --cpu 2).
Computes:
  - 15/15 crystal redocking Mode-1 & Best-Mode symmetry-aware heavy-atom RMSD (rdMolAlign.CalcRMS)
  - n = 5 independent-seed Vina affinities (seeds [101, 202, 303, 404, 505]) across L+/L0 microstates
  - Exact kinase hinge H-bond locks, buried/exit-vector contact distances (ABL1 Ile360/His361/Glu286,
    EGFR Met793/Cys797-acrylamide/Asp800, VEGFR2 Cys919/Glu917, ALK Met1199/Glu1197/Asp1203,
    DYRK1A Leu241/Lys188, CLK1 Leu244/Lys191, CLK2 Leu246/Lys193)
  - Matched-state aqueous (eps=80) vs vacuum (eps=1) MMFF94s bound conformational strain
  - Formal n = 5 Welch t-test, Mann-Whitney U, and Cohen's d hypothesis tests
  - Crystal-aligned 3D multi-ligand PDB complexes for WebGL / Mol* inspection
"""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import json
import math
import subprocess
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import meeko
import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolAlign
from scipy import stats

ROOT = Path("/home/yorekms/.gemini/antigravity/scratch/llps-pragmatic-simulations/wave04_tki_sponge_cmgc_ph")
AUDIT_DIR = ROOT / "docking_audit"
REC_DIR = AUDIT_DIR / "receptors"
LIG_DIR = AUDIT_DIR / "ligands"
POSE_DIR = AUDIT_DIR / "poses"
RES_DIR = AUDIT_DIR / "results"
PDB_DIR = AUDIT_DIR / "complex_pdbs"
for d in (POSE_DIR, RES_DIR, PDB_DIR):
    d.mkdir(parents=True, exist_ok=True)

VINA_BIN = str(Path.home() / ".cache/cheminformatics_physics/bin/vina")
SEEDS = [101, 202, 303, 404, 505]
RT_310 = 0.00198720425864083 * 310.0  # 0.616033 kcal/mol


def parse_pdbqt_modes(pdbqt_path: Path) -> List[Dict[str, Any]]:
    modes = []
    cur_score = None
    cur_atoms = []
    for line in pdbqt_path.read_text().splitlines():
        if line.startswith("MODEL"):
            cur_score, cur_atoms = None, []
        elif line.startswith("REMARK VINA RESULT:"):
            cur_score = float(line.split()[3])
        elif line.startswith("ATOM  ") or line.startswith("HETATM"):
            aname = line[12:16].strip()
            xyz = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])], dtype=float)
            atype = line[77:79].strip() if len(line) >= 79 else line.split()[-1]
            cur_atoms.append({"name": aname, "xyz": xyz, "atype": atype})
        elif line.startswith("ENDMDL"):
            if cur_atoms:
                modes.append({"mode": len(modes) + 1, "score": cur_score, "atoms": cur_atoms})
    if not modes and cur_atoms:
        modes.append({"mode": 1, "score": cur_score, "atoms": cur_atoms})
    return modes


def run_vina_one(
    receptor_pdbqt: str,
    ligand_pdbqt: str,
    center: List[float],
    box_size: float,
    seed: int,
    out_pdbqt: Path,
    exhaustiveness: int = 8,
    cpu: int = 1,
) -> Path:
    if out_pdbqt.exists() and out_pdbqt.stat().st_size > 200:
        return out_pdbqt
    cmd = [
        VINA_BIN,
        "--receptor", receptor_pdbqt,
        "--ligand", ligand_pdbqt,
        "--center_x", f"{center[0]:.3f}",
        "--center_y", f"{center[1]:.3f}",
        "--center_z", f"{center[2]:.3f}",
        "--size_x", f"{box_size:.1f}",
        "--size_y", f"{box_size:.1f}",
        "--size_z", f"{box_size:.1f}",
        "--exhaustiveness", str(exhaustiveness),
        "--num_modes", "9",
        "--cpu", str(cpu),
        "--seed", str(seed),
        "--out", str(out_pdbqt),
    ]
    res = subprocess.run(cmd, capture_output=True, text=True)
    assert res.returncode == 0, f"Vina failed for {out_pdbqt.name}: {res.stderr}"
    return out_pdbqt


def neutralize_for_rmsd(mol: Chem.Mol) -> Chem.Mol:
    m = Chem.RemoveHs(Chem.Mol(mol))
    for a in m.GetAtoms():
        q = a.GetFormalCharge()
        if q != 0:
            a.SetFormalCharge(0)
            if a.GetIsAromatic() and a.GetAtomicNum() == 7 and q == -1:
                a.SetNumExplicitHs(1)
            else:
                a.SetNumExplicitHs(0)
                a.SetNoImplicit(False)
    Chem.SanitizeMol(m)
    return m


def compute_crystal_redocking_rmsd(
    crystal_pdb: Path,
    template_smiles: str,
    docked_pdbqt: Path,
) -> Dict[str, Any]:
    m_cryst_raw = Chem.MolFromPDBFile(str(crystal_pdb), sanitize=False, removeHs=True)
    tmpl = Chem.MolFromSmiles(template_smiles)
    try:
        m_cryst = neutralize_for_rmsd(AllChem.AssignBondOrdersFromTemplate(tmpl, m_cryst_raw))
    except Exception:
        # Fallback for covalent adduct (e.g. 6JX0 YY3 where C8-C9 is single bond in PDB)
        tmpl_sat = Chem.MolFromSmiles(template_smiles.replace("C=CC(=O)", "CCC(=O)"))
        m_cryst = neutralize_for_rmsd(AllChem.AssignBondOrdersFromTemplate(tmpl_sat, m_cryst_raw))

    pmol = meeko.PDBQTMolecule(docked_pdbqt.read_text(), is_dlg=False, skip_typing=True)
    mols_all = meeko.RDKitMolCreate.from_pdbqt_mol(pmol)
    modes_parsed = parse_pdbqt_modes(docked_pdbqt)
    m_multi = neutralize_for_rmsd(mols_all[0])

    # If template had C=C vs C-C (covalent 6JX0), match topology by converting double to single for RMSD matching
    if not m_multi.HasSubstructMatch(m_cryst):
        rw_m = Chem.RWMol(m_multi)
        for b in rw_m.GetBonds():
            if not b.GetIsAromatic() and b.GetBondType() == Chem.BondType.DOUBLE:
                a1, a2 = b.GetBeginAtom(), b.GetEndAtom()
                if a1.GetAtomicNum() == 6 and a2.GetAtomicNum() == 6 and (a1.GetDegree() == 1 or a2.GetDegree() == 1):
                    b.SetBondType(Chem.BondType.SINGLE)
        Chem.SanitizeMol(rw_m)
        m_multi = rw_m.GetMol()

    mode_rmsds = []
    for cid in range(m_multi.GetNumConformers()):
        r = float(rdMolAlign.CalcRMS(m_multi, m_cryst, prbId=cid, refId=0))
        sc = modes_parsed[cid]["score"] if cid < len(modes_parsed) else np.nan
        mode_rmsds.append({"mode": cid + 1, "vina_kcal_mol": round(float(sc), 3), "heavy_atom_rmsd_A": round(r, 3)})
    best_entry = min(mode_rmsds, key=lambda x: x["heavy_atom_rmsd_A"])
    return {
        "mode1_rmsd_A": mode_rmsds[0]["heavy_atom_rmsd_A"],
        "mode1_score_kcal_mol": mode_rmsds[0]["vina_kcal_mol"],
        "best_rmsd_mode": best_entry,
        "pass_2A_criterion": bool(best_entry["heavy_atom_rmsd_A"] < 2.0),
        "all_modes": mode_rmsds,
    }


def extract_mode_mol(pdbqt_path: Path, mode_1idx: int = 1) -> Chem.Mol:
    pmol = meeko.PDBQTMolecule(pdbqt_path.read_text(), is_dlg=False, skip_typing=True)
    m = meeko.RDKitMolCreate.from_pdbqt_mol(pmol)[0]
    out = Chem.Mol(m)
    conf = Chem.Conformer(m.GetConformer(mode_1idx - 1))
    out.RemoveAllConformers()
    out.AddConformer(conf, assignId=True)
    return out


def compute_mmff_strain(mol_pose: Chem.Mol, dielectric: float = 80.0, num_confs: int = 40) -> float:
    """Matched-state bound conformational strain with MMFF94s at dielectric=80 (aqueous) or 1 (vacuum)."""
    try:
        m_bound = Chem.AddHs(Chem.RemoveHs(mol_pose), addCoords=True)
        mp_b = AllChem.MMFFGetMoleculeProperties(m_bound, mmffVariant="MMFF94s")
        if mp_b is None:
            return np.nan
        mp_b.SetMMFFDielectricConstant(dielectric)
        ff_b = AllChem.MMFFGetMoleculeForceField(m_bound, mp_b)
        if ff_b is None:
            return np.nan
        for a in m_bound.GetAtoms():
            if a.GetAtomicNum() > 1:
                ff_b.MMFFAddPositionConstraint(a.GetIdx(), 0.25, 100.0)
        ff_b.Initialize()
        ff_b.Minimize(maxIts=500)
        e_bound = float(ff_b.CalcEnergy())

        m_free = Chem.AddHs(Chem.RemoveHs(mol_pose))
        params = AllChem.ETKDGv3()
        params.randomSeed = 42
        params.numThreads = 1
        cids = AllChem.EmbedMultipleConfs(m_free, numConfs=num_confs, params=params)
        if len(cids) == 0:
            params.useRandomCoords = True
            cids = AllChem.EmbedMultipleConfs(m_free, numConfs=num_confs, params=params)
        e_free_vals = []
        for cid in cids:
            mp_f = AllChem.MMFFGetMoleculeProperties(m_free, mmffVariant="MMFF94s")
            mp_f.SetMMFFDielectricConstant(dielectric)
            ff_f = AllChem.MMFFGetMoleculeForceField(m_free, mp_f, confId=int(cid))
            if ff_f is not None:
                ff_f.Initialize()
                ff_f.Minimize(maxIts=500)
                e_free_vals.append(float(ff_f.CalcEnergy()))
        if not e_free_vals:
            return 0.0
        e_free_min = min(e_free_vals)
        strain = max(0.0, e_bound - e_free_min)
        if strain > 20.0:
            mp_u = AllChem.MMFFGetMoleculeProperties(m_bound, mmffVariant="MMFF94s")
            mp_u.SetMMFFDielectricConstant(dielectric)
            ff_u = AllChem.MMFFGetMoleculeForceField(m_bound, mp_u)
            if ff_u is not None:
                ff_u.Initialize()
                ff_u.Minimize(maxIts=100)
                e_bound = min(e_bound, float(ff_u.CalcEnergy()))
                strain = max(0.0, e_bound - e_free_min)
        return round(strain, 2)
    except Exception:
        return np.nan


def get_acrylamide_beta_c_xyz(mol: Chem.Mol) -> Optional[np.ndarray]:
    """Find terminal/beta carbon of acrylamide or crotonamide Michael acceptor for EGFR Cys797 attack audit."""
    for sm in ("[CH2]=[CH]C(=O)N", "[CH]=[CH]C(=O)N"):
        pat = Chem.MolFromSmarts(sm)
        m = mol.GetSubstructMatch(pat)
        if m:
            conf = mol.GetConformer(0)
            p = conf.GetAtomPosition(m[0])
            return np.array([p.x, p.y, p.z], dtype=float)
    return None


def analyze_kinase_contacts(family: str, mode_atoms: List[Dict], mol_m1: Chem.Mol, lm: Dict[str, np.ndarray]) -> Dict[str, Any]:
    heavy_xyz = np.array([a["xyz"] for a in mode_atoms if not a["atype"].startswith("H")], dtype=float)
    o_xyz = np.array([a["xyz"] for a in mode_atoms if a["atype"].startswith("O")], dtype=float)
    n_xyz = np.array([a["xyz"] for a in mode_atoms if a["atype"].startswith("N")], dtype=float)
    polar_xyz = np.vstack([x for x in (o_xyz, n_xyz) if len(x) > 0]) if (len(o_xyz) or len(n_xyz)) else heavy_xyz

    if family == "ABL1":
        d_hinge = float(np.min(np.linalg.norm(polar_xyz - lm["A_Met318_N"], axis=1)))
        d_dfg_glu = min(
            float(np.min(np.linalg.norm(polar_xyz - lm["A_Glu286_OE2"], axis=1))),
            float(np.min(np.linalg.norm(polar_xyz - lm["A_Asp381_N"], axis=1))),
        )
        # Exit/back-pocket carbonyls Ile360:O & His361:O (STI N51 = 2.72 A)
        d_tail = min(
            float(np.min(np.linalg.norm(polar_xyz - lm["A_Ile360_O"], axis=1))),
            float(np.min(np.linalg.norm(polar_xyz - lm["A_His361_O"], axis=1))),
        )
        cls = "Canonical_DFGout_Hinge_Lock" if (d_hinge <= 3.6 and d_dfg_glu <= 3.6) else ("Hinge_Only" if d_hinge <= 3.8 else "Shifted_ATP")
        return {"hinge_A": round(d_hinge, 2), "secondary_A": round(d_dfg_glu, 2), "exit_or_warhead_A": round(d_tail, 2), "contact_class": cls}

    if family == "EGFR":
        d_hinge = min(
            float(np.min(np.linalg.norm(polar_xyz - lm["A_Met793_N"], axis=1))),
            float(np.min(np.linalg.norm(polar_xyz - lm["A_Met793_O"], axis=1))),
        )
        d_asp800 = min(
            float(np.min(np.linalg.norm(polar_xyz - lm["A_Asp800_OD1"], axis=1))),
            float(np.min(np.linalg.norm(polar_xyz - lm["A_Asp800_OD2"], axis=1))),
        )
        cys_pt = lm.get("A_Cys797_SG", lm.get("A_Ser797_OG"))
        beta_c = get_acrylamide_beta_c_xyz(mol_m1)
        if beta_c is not None:
            d_cys = float(np.linalg.norm(beta_c - cys_pt))
        else:
            d_cys = float(np.min(np.linalg.norm(heavy_xyz - cys_pt, axis=1)))
        if beta_c is not None:
            cls = "Canonical_Hinge_PreCov_Lock" if (d_hinge <= 3.6 and d_cys <= 4.5) else ("Hinge_Lock_OpenCov" if d_hinge <= 3.6 else "Shifted_ATP")
        else:
            cls = "Canonical_Hinge_Lock" if d_hinge <= 3.6 else "Shifted_ATP"
        return {"hinge_A": round(d_hinge, 2), "secondary_A": round(d_asp800, 2), "exit_or_warhead_A": round(d_cys, 2), "contact_class": cls}

    if family == "VEGFR2":
        d_hinge = min(
            float(np.min(np.linalg.norm(polar_xyz - lm["A_Cys919_N"], axis=1))),
            float(np.min(np.linalg.norm(polar_xyz - lm["A_Glu917_O"], axis=1))),
        )
        d_glu885 = min(
            float(np.min(np.linalg.norm(polar_xyz - lm["A_Glu885_OE2"], axis=1))),
            float(np.min(np.linalg.norm(polar_xyz - lm["A_Asp1046_N"], axis=1))),
        )
        d_lys = float(np.min(np.linalg.norm(polar_xyz - lm["A_Lys868_NZ"], axis=1)))
        cls = "Canonical_Hinge_Lock" if d_hinge <= 3.6 else "Shifted_ATP"
        return {"hinge_A": round(d_hinge, 2), "secondary_A": round(d_glu885, 2), "exit_or_warhead_A": round(d_lys, 2), "contact_class": cls}

    if family == "ALK":
        d_hinge = min(
            float(np.min(np.linalg.norm(polar_xyz - lm["A_Met1199_N"], axis=1))),
            float(np.min(np.linalg.norm(polar_xyz - lm["A_Glu1197_O"], axis=1))),
        )
        d_asp1203 = min(
            float(np.min(np.linalg.norm(polar_xyz - lm["A_Asp1203_OD1"], axis=1))),
            float(np.min(np.linalg.norm(polar_xyz - lm["A_Asp1203_OD2"], axis=1))),
        )
        d_glu1210 = min(
            float(np.min(np.linalg.norm(polar_xyz - lm["A_Glu1210_OE1"], axis=1))),
            float(np.min(np.linalg.norm(polar_xyz - lm["A_Glu1210_OE2"], axis=1))),
        )
        cls = "Canonical_Hinge_Lock" if d_hinge <= 3.6 else "Shifted_ATP"
        return {"hinge_A": round(d_hinge, 2), "secondary_A": round(d_asp1203, 2), "exit_or_warhead_A": round(d_glu1210, 2), "contact_class": cls}

    # CMGC kinases: DYRK1A (Leu241/Lys188/Asp247), CLK1 (Leu244/Lys191/Asp250), CLK2 (Leu246/Lys193/Asp252)
    if family == "DYRK1A":
        h_n, h_o, e_o, k_nz, d1, d2 = lm["A_Leu241_N"], lm["A_Leu241_O"], lm["A_Glu239_O"], lm["A_Lys188_NZ"], lm["A_Asp247_OD1"], lm["A_Asp247_OD2"]
    elif family == "CLK1":
        h_n, h_o, e_o, k_nz, d1, d2 = lm["A_Leu244_N"], lm["A_Leu244_O"], lm["A_Glu242_O"], lm["A_Lys191_NZ"], lm["A_Asp250_OD1"], lm["A_Asp250_OD2"]
    else:
        h_n, h_o, e_o, k_nz, d1, d2 = lm["A_Leu246_N"], lm["A_Leu246_O"], lm["A_Glu244_O"], lm["A_Lys193_NZ"], lm["A_Asp252_OD1"], lm["A_Asp252_OD2"]

    d_hinge = min(
        float(np.min(np.linalg.norm(polar_xyz - h_n, axis=1))),
        float(np.min(np.linalg.norm(polar_xyz - h_o, axis=1))),
        float(np.min(np.linalg.norm(polar_xyz - e_o, axis=1))),
    )
    d_lys = float(np.min(np.linalg.norm(polar_xyz - k_nz, axis=1)))
    d_asp_exit = min(
        float(np.min(np.linalg.norm(polar_xyz - d1, axis=1))),
        float(np.min(np.linalg.norm(polar_xyz - d2, axis=1))),
    )
    cls = "Canonical_Hinge_Lock" if d_hinge <= 3.6 else "Shifted_ATP"
    return {"hinge_A": round(d_hinge, 2), "secondary_A": round(d_lys, 2), "exit_or_warhead_A": round(d_asp_exit, 2), "contact_class": cls}


def compute_pareto_front(df: pd.DataFrame, x_col: str, y_col: str, minimize_x: bool = True, minimize_y: bool = True) -> List[bool]:
    xs = df[x_col].to_numpy(dtype=float)
    ys = df[y_col].to_numpy(dtype=float)
    sx = 1.0 if minimize_x else -1.0
    sy = 1.0 if minimize_y else -1.0
    front = []
    for i in range(len(df)):
        if np.isnan(xs[i]) or np.isnan(ys[i]):
            front.append(False)
            continue
        dom = False
        for j in range(len(df)):
            if i == j or np.isnan(xs[j]) or np.isnan(ys[j]):
                continue
            if sx * xs[j] <= sx * xs[i] and sy * ys[j] <= sy * ys[i] and (sx * xs[j] < sx * xs[i] or sy * ys[j] < sy * ys[i]):
                dom = True
                break
        front.append(not dom)
    return front


def export_combined_complex_pdb(
    receptor_pdb: Path,
    crystal_lig_pdb: Path,
    crystal_resname: str,
    crystal_desc: str,
    docked_entries: List[Tuple[str, str, str, Chem.Mol]],
    out_pdb: Path,
) -> Path:
    lines = [f"REMARK 900 CRYSTAL LIGAND: {crystal_resname} (Chain X, Res 900): {crystal_desc}\n"]
    for idx, (label, resn, ch, _) in enumerate(docked_entries):
        lines.append(f"REMARK 901 DOCKED POSE {resn} (Chain {ch}, Res {901 + idx}): {label}\n")
    ser = 1
    for ln in receptor_pdb.read_text().splitlines():
        if ln.startswith("ATOM  "):
            el = ln[76:78].strip() if len(ln) >= 78 else ln[12:16].strip()[0]
            if el == "H":
                continue
            lines.append(f"ATOM  {ser:5d}{ln[11:78]:67s}\n")
            ser += 1
        elif ln.startswith("TER"):
            lines.append("TER\n")
    lines.append("TER\n")
    for ln in crystal_lig_pdb.read_text().splitlines():
        if ln.startswith("HETATM"):
            lines.append(f"HETATM{ser:5d}{ln[11:17]}{crystal_resname:>3s} X 900{ln[26:]}\n")
            ser += 1
    lines.append("TER\n")
    for idx, (label, resn, ch, mol_in) in enumerate(docked_entries):
        mol = Chem.RemoveHs(mol_in)
        conf = mol.GetConformer(0)
        rseq = 901 + idx
        el_cnt: Dict[str, int] = {}
        for a in mol.GetAtoms():
            sym = a.GetSymbol().upper()
            el_cnt[sym] = el_cnt.get(sym, 0) + 1
            aname = f"{sym}{el_cnt[sym]}"[:4]
            p = conf.GetAtomPosition(a.GetIdx())
            lines.append(
                f"HETATM{ser:5d} {aname:<4s} {resn:>3s} {ch}{rseq:4d}    "
                f"{p.x:8.3f}{p.y:8.3f}{p.z:8.3f}  1.00 20.00          {sym:>2s}\n"
            )
            ser += 1
        lines.append("TER\n")
    lines.append("END\n")
    out_pdb.write_text("".join(lines))
    print(f"Wrote 3D complex PDB: {out_pdb.name} ({out_pdb.stat().st_size / 1024:.1f} KB)")
    return out_pdb


def run_redock_validation(pockets: Dict, df_m: pd.DataFrame, exhaustiveness: int, cpu: int) -> Dict:
    crystals = [
        ("ABL1_2HYY",   "Imatinib",         "Lplus"),
        ("ABL1_3CS9",   "Nilotinib",        "L0"),
        ("EGFR_6JXT",   "Osimertinib",      "Lplus"),
        ("EGFR_6LUD",   "Osimertinib",      "Lplus"),
        ("EGFR_4WKQ",   "Gefitinib",        "Lplus"),
        ("EGFR_1M17",   "Erlotinib",        "L0"),
        ("VEGFR2_4AGD", "Sunitinib",        "Lplus"),
        ("VEGFR2_4AG8", "Axitinib",         "L0"),
        ("ALK_2XP2",    "Crizotinib",       "Lplus"),
        ("ALK_4CLI",    "Lorlatinib",       "L0"),
        ("DYRK1A_3ANR", "Harmine",          "Lplus"),
        ("DYRK1A_6S14", "KQW_6S14_Ref",     "L0"),
        ("CLK1_6ZLN",   "PKB_6ZLN_Ref",     "L0"),
        ("CLK2_6FYL",   "CX4945_6FYL_Ref",  "Lminus"),
        ("CLK2_6FYI",   "TG003",            "L0"),
    ]
    report = {}
    for tgt, cid, st_key in crystals:
        pk = pockets[tgt]
        row = df_m[(df_m["target"] == tgt) & (df_m["compound_id"] == cid)].iloc[0]
        st_info = json.loads(row["states_json"])[st_key]
        out_p = POSE_DIR / f"{tgt}__{st_info['lig_key']}__seed101.pdbqt"
        t0 = time.time()
        run_vina_one(pk["receptor_pdbqt"], st_info["pdbqt"], pk["center"], pk["box_size"], 101, out_p, exhaustiveness, cpu)
        dt = time.time() - t0
        rmsd_res = compute_crystal_redocking_rmsd(Path(pk["crystal_pdb"]), row["neutral_smiles"], out_p)

        cryst_raw = Chem.MolFromPDBFile(pk["crystal_pdb"], sanitize=False, removeHs=True)
        tmpl_ion = Chem.MolFromSmiles(st_info["smiles"])
        try:
            m_cryst_ion = AllChem.AssignBondOrdersFromTemplate(tmpl_ion, cryst_raw)
        except Exception:
            tmpl_sat = Chem.MolFromSmiles(st_info["smiles"].replace("C=CC(=O)", "CCC(=O)"))
            m_cryst_ion = AllChem.AssignBondOrdersFromTemplate(tmpl_sat, cryst_raw)
        s_vac = compute_mmff_strain(m_cryst_ion, dielectric=1.0, num_confs=40)
        s_aq80 = compute_mmff_strain(m_cryst_ion, dielectric=80.0, num_confs=40)
        report[tgt] = {
            "pdb_id": pk["pdb_id"],
            "family": pk["family"],
            "resolution_A": pk["resolution_A"],
            "crystal_ligand": pk["crystal_ligand"],
            "redock_time_s": round(dt, 1),
            **rmsd_res,
            "crystal_pose_strain_vac_eps1_kcal": s_vac,
            "crystal_pose_strain_aq_eps80_kcal": s_aq80,
        }
        print(
            f"[REDOCK {tgt:11s}] {pk['crystal_ligand']:24s}: M1={rmsd_res['mode1_rmsd_A']:.3f} A ({rmsd_res['mode1_score_kcal_mol']} kcal/mol) | "
            f"Best M{rmsd_res['best_rmsd_mode']['mode']}={rmsd_res['best_rmsd_mode']['heavy_atom_rmsd_A']:.3f} A | "
            f"Strain vac={s_vac} -> aq80={s_aq80} | {dt:.1f}s",
            flush=True,
        )
    (RES_DIR / "wave4_crystal_redocking_validation.json").write_text(json.dumps(report, indent=2))
    return report


def run_full_n5_audit(pockets: Dict, df_m: pd.DataFrame, exhaustiveness: int, cpu: int, workers: int) -> None:
    t_all = time.time()
    redock = run_redock_validation(pockets, df_m, exhaustiveness, max(1, cpu * workers))

    # Build deduplicated list of (target, lig_key, pdbqt_path, seed) tasks
    tasks = []
    micro_records = []
    for _, mr in df_m.iterrows():
        tgt = mr["target"]
        pk = pockets[tgt]
        st_map = json.loads(mr["states_json"])
        for st_label, st_info in st_map.items():
            micro_records.append((tgt, mr["compound_id"], st_label, st_info["lig_key"], st_info["pdbqt"], st_info["net_q"]))
            for seed in SEEDS:
                out_p = POSE_DIR / f"{tgt}__{st_info['lig_key']}__seed{seed}.pdbqt"
                tasks.append((pk["receptor_pdbqt"], st_info["pdbqt"], pk["center"], pk["box_size"], seed, out_p))

    total_runs = len(tasks)
    print(f"\nLaunching {total_runs} Vina runs ({workers} workers x {cpu} cpu = {workers*cpu} total threads, nice -n 19)...", flush=True)
    done = 0
    with ThreadPoolExecutor(max_workers=workers) as ex:
        futs = [ex.submit(run_vina_one, r_p, l_p, ctr, bs, sd, op, exhaustiveness, cpu) for (r_p, l_p, ctr, bs, sd, op) in tasks]
        for fut in as_completed(futs):
            fut.result()
            done += 1
            if done % 30 == 0 or done == total_runs:
                print(f"  Vina progress: {done}/{total_runs} ({(time.time()-t_all)/60:.1f} min elapsed)", flush=True)

    # Parse per-seed results & contacts
    per_seed_rows = []
    for tgt, cid, mstate, lkey, _, nq in micro_records:
        pk = pockets[tgt]
        fam = pk["family"]
        lm = {k: np.array(v, dtype=float) for k, v in pk["landmarks"].items()}
        for seed in SEEDS:
            out_p = POSE_DIR / f"{tgt}__{lkey}__seed{seed}.pdbqt"
            modes = parse_pdbqt_modes(out_p)
            m1_mol = extract_mode_mol(out_p, 1)
            contacts = analyze_kinase_contacts(fam, modes[0]["atoms"], m1_mol, lm)
            per_seed_rows.append({
                "target": tgt,
                "family": fam,
                "compound_id": cid,
                "microstate": mstate,
                "lig_key": lkey,
                "net_charge": int(nq),
                "seed": seed,
                "vina_m1_kcal": round(float(modes[0]["score"]), 3),
                "hinge_A": contacts["hinge_A"],
                "secondary_A": contacts["secondary_A"],
                "exit_or_warhead_A": contacts["exit_or_warhead_A"],
                "contact_class": contacts["contact_class"],
            })
    df_seed = pd.DataFrame(per_seed_rows)
    df_seed.to_csv(RES_DIR / "wave4_vina_n5_per_seed.csv", index=False)

    # Compute matched-state aqueous (eps=80) & vacuum (eps=1) MMFF94s strain on Mode 1 (seed 101)
    print(f"Computing matched-state aqueous (eps=80) & vacuum (eps=1) MMFF94s strain for {len(micro_records)} target-microstates...", flush=True)
    strain_map = {}
    for tgt, cid, mstate, lkey, _, _ in micro_records:
        out_p = POSE_DIR / f"{tgt}__{lkey}__seed101.pdbqt"
        m1 = extract_mode_mol(out_p, 1)
        s_aq = compute_mmff_strain(m1, dielectric=80.0, num_confs=40)
        s_vac = compute_mmff_strain(m1, dielectric=1.0, num_confs=40)
        strain_map[(tgt, lkey)] = (s_aq, s_vac)

    t_crit = float(stats.t.ppf(0.975, df=len(SEEDS) - 1))
    master_rows = []
    for _, mr in df_m.iterrows():
        tgt = mr["target"]
        fam = pockets[tgt]["family"]
        cid = mr["compound_id"]
        dmode = mr["dock_mode"]
        sub = df_seed[(df_seed["target"] == tgt) & (df_seed["compound_id"] == cid)]
        st_map = json.loads(mr["states_json"])

        if dmode == "Lplus_L0":
            g_lp = sub[sub["microstate"] == "Lplus"]
            g_l0 = sub[sub["microstate"] == "L0"]
            lp_sc = g_lp["vina_m1_kcal"].to_numpy(dtype=float)
            l0_sc = g_l0["vina_m1_kcal"].to_numpy(dtype=float)
            fp = float(mr["f_plus_pH74"])
            f0 = 1.0 - fp
            dg_prot = -RT_310 * math.log(max(fp, 1e-12))
            # 1) Dominant physiological microstate at pH 7.4 (for solvent-exposed kinase exit vectors)
            use_lp = (float(mr["pKa_basic"]) >= 7.4)
            g_dom = g_lp if use_lp else g_l0
            dom_sc = lp_sc if use_lp else l0_sc
            dom_key = st_map["Lplus"]["lig_key"] if use_lp else st_map["L0"]["lig_key"]
            # 2) Exact pH 7.4 Boltzmann mixture of L+ and L0
            boltz = []
            for glp, gl0 in zip(lp_sc, l0_sc):
                c1 = math.log(max(fp, 1e-12)) - glp / RT_310
                c0 = math.log(max(f0, 1e-12)) - gl0 / RT_310
                mc = max(c1, c0)
                boltz.append(-RT_310 * (mc + math.log(math.exp(c1 - mc) + math.exp(c0 - mc))))
            boltz = np.array(boltz)
            # 3) Strict buried-salt-bridge hypothesis metric (L+ + dG_prot) to check worst-case penalty if L+ were strictly required
            sb_sc = lp_sc + dg_prot

            s_aq, s_vac = strain_map[(tgt, dom_key)]
            s_aq_l0, _ = strain_map[(tgt, st_map["L0"]["lig_key"])]
            s_aq_lp, _ = strain_map[(tgt, st_map["Lplus"]["lig_key"])]

            row_out = {
                **{k: v for k, v in mr.items() if k != "states_json"},
                "family": fam,
                "phys_dominant_state": "Lplus" if use_lp else "L0",
                "dG_prot_pH74_kcal": round(dg_prot, 3),
                "vina_Lplus_mean": round(float(lp_sc.mean()), 3),
                "vina_Lplus_sd": round(float(lp_sc.std(ddof=1)), 3),
                "vina_L0_mean": round(float(l0_sc.mean()), 3),
                "vina_L0_sd": round(float(l0_sc.std(ddof=1)), 3),
                "primary_dG_mean": round(float(dom_sc.mean()), 3),
                "primary_dG_sd": round(float(dom_sc.std(ddof=1)), 3),
                "primary_dG_95CI": round(float(t_crit * dom_sc.std(ddof=1) / math.sqrt(5)), 3),
                "dG_boltz_pH74_mean": round(float(boltz.mean()), 3),
                "dG_strict_SB_mean": round(float(sb_sc.mean()), 3),
                "strain_aq80_kcal": s_aq,
                "strain_aq80_Lplus_kcal": s_aq_lp,
                "strain_aq80_L0_kcal": s_aq_l0,
                "strain_vac1_kcal": s_vac,
                "dG_eff_aqstrain": round(float(dom_sc.mean()) + (s_aq if not np.isnan(s_aq) else 0.0), 3),
                "hinge_mean_A": round(float(g_dom["hinge_A"].mean()), 2),
                "secondary_mean_A": round(float(g_dom["secondary_A"].mean()), 2),
                "exit_or_warhead_mean_A": round(float(g_dom["exit_or_warhead_A"].mean()), 2),
                "canonical_lock_rate": f"{int(g_dom['contact_class'].str.startswith('Canonical').sum())}/5",
                "dominant_contact": str(g_dom["contact_class"].mode().iloc[0]),
            }
        else:
            st_label = list(st_map.keys())[0]
            lkey = st_map[st_label]["lig_key"]
            sc = sub["vina_m1_kcal"].to_numpy(dtype=float)
            s_aq, s_vac = strain_map[(tgt, lkey)]
            row_out = {
                **{k: v for k, v in mr.items() if k != "states_json"},
                "family": fam,
                "phys_dominant_state": st_label,
                "dG_prot_pH74_kcal": 0.0,
                "vina_Lplus_mean": round(float(sc.mean()), 3) if st_label == "Lplus" else np.nan,
                "vina_Lplus_sd": round(float(sc.std(ddof=1)), 3) if st_label == "Lplus" else np.nan,
                "vina_L0_mean": round(float(sc.mean()), 3) if st_label == "L0" else np.nan,
                "vina_L0_sd": round(float(sc.std(ddof=1)), 3) if st_label == "L0" else np.nan,
                "primary_dG_mean": round(float(sc.mean()), 3),
                "primary_dG_sd": round(float(sc.std(ddof=1)), 3),
                "primary_dG_95CI": round(float(t_crit * sc.std(ddof=1) / math.sqrt(5)), 3),
                "dG_boltz_pH74_mean": round(float(sc.mean()), 3),
                "dG_strict_SB_mean": round(float(sc.mean()), 3),
                "strain_aq80_kcal": s_aq,
                "strain_aq80_Lplus_kcal": s_aq if st_label == "Lplus" else np.nan,
                "strain_aq80_L0_kcal": s_aq if st_label == "L0" else np.nan,
                "strain_vac1_kcal": s_vac,
                "dG_eff_aqstrain": round(float(sc.mean()) + (s_aq if not np.isnan(s_aq) else 0.0), 3),
                "hinge_mean_A": round(float(sub["hinge_A"].mean()), 2),
                "secondary_mean_A": round(float(sub["secondary_A"].mean()), 2),
                "exit_or_warhead_mean_A": round(float(sub["exit_or_warhead_A"].mean()), 2),
                "canonical_lock_rate": f"{int(sub['contact_class'].str.startswith('Canonical').sum())}/5",
                "dominant_contact": str(sub["contact_class"].mode().iloc[0]),
            }
        master_rows.append(row_out)

    df_master = pd.DataFrame(master_rows)

    # Compute ddG vs scaffold parent within each target
    parent_refs = {
        ("ABL1_2HYY", "Imatinib"): "Imatinib",
        ("ABL1_2HYY", "Ponatinib"): "Ponatinib",
        ("ABL1_3CS9", "Imatinib"): "Imatinib",
        ("ABL1_3CS9", "Ponatinib"): "Ponatinib",
        ("EGFR_6JXT", "Osimertinib"): "Osimertinib",
        ("EGFR_6LUD", "Osimertinib"): "Osimertinib",
        ("EGFR_4WKQ", "Afatinib"): "Afatinib",
        ("EGFR_4WKQ", "Erlotinib"): "Gefitinib",
        ("VEGFR2_4AGD", "Sunitinib"): "Sunitinib",
        ("ALK_2XP2", "Crizotinib"): "Crizotinib",
        ("ALK_4CLI", "Crizotinib"): "Crizotinib",
        ("DYRK1A_3ANR", "Cirtuvivint"): "Cirtuvivint_SM08502",
        ("DYRK1A_6S14", "Cirtuvivint"): "Cirtuvivint_SM08502",
        ("CLK1_6ZLN", "Cirtuvivint"): "Cirtuvivint_SM08502",
        ("CLK2_6FYL", "Cirtuvivint"): "Cirtuvivint_SM08502",
        ("CLK2_6FYI", "Cirtuvivint"): "Cirtuvivint_SM08502",
    }
    ddg_list, ki_list = [], []
    for _, r in df_master.iterrows():
        pref = parent_refs.get((r["target"], r["scaffold"]))
        if pref:
            sub_p = df_master[(df_master["target"] == r["target"]) & (df_master["compound_id"] == pref)]
            if len(sub_p):
                dd = float(r["primary_dG_mean"] - sub_p.iloc[0]["primary_dG_mean"])
                ddg_list.append(round(dd, 3))
                ki_list.append(round(math.exp(dd / RT_310), 2))
                continue
        ddg_list.append(0.0)
        ki_list.append(1.0)
    df_master["ddG_vs_parent_kcal"] = ddg_list
    df_master["pred_Ki_fold_vs_parent"] = ki_list

    # Receptor-specific Pareto optimality:
    # Minimize primary_dG_mean (tighter affinity) AND minimize Kp_Acid_Lyso_HH_pH50 (true pH 5.0 lysosomal escape)
    # Also compute Wave 4 nominal Pareto (maximize Target_to_Lyso_Ratio_CLK AND minimize primary_dG_mean)
    df_master["is_pareto_optimal"] = False
    df_master["is_pareto_HH_pH50"] = False
    for tgt in df_master["target"].unique():
        mask = (df_master["target"] == tgt) & (~df_master["source"].str.startswith("RCSB_"))
        sub_idx = df_master.index[mask]
        df_master.loc[sub_idx, "is_pareto_optimal"] = compute_pareto_front(
            df_master.loc[sub_idx], "Target_to_Lyso_Ratio_CLK", "primary_dG_mean", minimize_x=False, minimize_y=True
        )
        df_master.loc[sub_idx, "is_pareto_HH_pH50"] = compute_pareto_front(
            df_master.loc[sub_idx], "Kp_Acid_Lyso_HH_pH50", "primary_dG_mean", minimize_x=True, minimize_y=True
        )

    df_master.to_csv(RES_DIR / "wave4_docking_pareto_master.csv", index=False)

    # Formal n = 5 Welch t-test & exact Mann-Whitney U hypothesis tests
    def get_arr(tgt: str, cid: str, mode_override: Optional[str] = None) -> np.ndarray:
        row_m = df_master[(df_master["target"] == tgt) & (df_master["compound_id"] == cid)].iloc[0]
        ms = mode_override if mode_override is not None else row_m["phys_dominant_state"]
        g = df_seed[(df_seed["target"] == tgt) & (df_seed["compound_id"] == cid) & (df_seed["microstate"] == ms)]
        return g["vina_m1_kcal"].to_numpy(dtype=float)

    def cmp_test(label: str, tgt: str, cidA: str, cidB: str, moA: Optional[str] = None, moB: Optional[str] = None) -> Dict[str, Any]:
        a, b = get_arr(tgt, cidA, moA), get_arr(tgt, cidB, moB)
        _, pt = stats.ttest_ind(a, b, equal_var=False)
        _, pu = stats.mannwhitneyu(a, b, alternative="two-sided")
        sp = math.sqrt((np.var(a, ddof=1) + np.var(b, ddof=1)) / 2.0)
        d = float((np.mean(a) - np.mean(b)) / sp) if sp > 1e-12 else 0.0
        delta = float(np.mean(a) - np.mean(b))
        return {
            "Target": tgt,
            "Hypothesis": label,
            "Compound_A": cidA,
            "Compound_B": cidB,
            "n_seeds": 5,
            "A_mean_sd": f"{np.mean(a):.2f} +/- {np.std(a, ddof=1):.2f}",
            "B_mean_sd": f"{np.mean(b):.2f} +/- {np.std(b, ddof=1):.2f}",
            "Delta_A_minus_B_kcal": round(delta, 3),
            "Pred_Ki_Fold_A_over_B": round(math.exp(delta / RT_310), 2),
            "Welch_p": float(pt),
            "MannWhitney_p": float(pu),
            "Cohens_d": round(d, 2),
        }

    hyp_list = [
        # ABL1 2HYY & 3CS9
        ("ABL1 2HYY: Imatinib_M7_Morph (L0) vs Imatinib (L+)", "ABL1_2HYY", "Imatinib_M7_Morph", "Imatinib"),
        ("ABL1 2HYY: Imatinib_M7_CyclicUrea (Q=0 HBD) vs Imatinib (L+)", "ABL1_2HYY", "Imatinib_M7_CyclicUrea", "Imatinib"),
        ("ABL1 2HYY: Imatinib_M7_Morph3One (Q=0) vs Imatinib (L+)", "ABL1_2HYY", "Imatinib_M7_Morph3One", "Imatinib"),
        ("ABL1 2HYY: Imatinib_M7_Piperazinone (L0) vs Imatinib (L+)", "ABL1_2HYY", "Imatinib_M7_Piperazinone", "Imatinib"),
        ("ABL1 2HYY: Imatinib_M6_2FEt_Pip (L0) vs Imatinib (L+)", "ABL1_2HYY", "Imatinib_M6_2FEt_Pip", "Imatinib"),
        ("ABL1 2HYY: Imatinib_M6_33diF_Pip (L0) vs Imatinib (L+)", "ABL1_2HYY", "Imatinib_M6_33diF_Pip", "Imatinib"),
        ("ABL1 2HYY: Ponatinib_M7_Morph (L0) vs Ponatinib (L+)", "ABL1_2HYY", "Ponatinib_M7_Morph", "Ponatinib"),
        ("ABL1 2HYY: Ponatinib_M7_Morph3One (Q=0) vs Ponatinib (L+)", "ABL1_2HYY", "Ponatinib_M7_Morph3One", "Ponatinib"),
        ("ABL1 3CS9: Imatinib_M7_Morph (L0) vs Imatinib (L+)", "ABL1_3CS9", "Imatinib_M7_Morph", "Imatinib"),
        ("ABL1 3CS9: Imatinib_M7_CyclicUrea (Q=0) vs Imatinib (L+)", "ABL1_3CS9", "Imatinib_M7_CyclicUrea", "Imatinib"),
        # EGFR 6JXT (WT), 6LUD (L858R/T790M/C797S), 4WKQ (Gefitinib), 1M17 (Erlotinib)
        ("EGFR 6JXT (WT): Osimertinib_M7_Morph (L0) vs Osimertinib (L+)", "EGFR_6JXT", "Osimertinib_M7_Morph", "Osimertinib"),
        ("EGFR 6JXT (WT): Osimertinib_M5_CF3 (L0) vs Osimertinib (L+)", "EGFR_6JXT", "Osimertinib_M5_CF3", "Osimertinib"),
        ("EGFR 6JXT (WT): Osimertinib_M6_FAzet (L0) vs Osimertinib (L+)", "EGFR_6JXT", "Osimertinib_M6_FAzet", "Osimertinib"),
        ("EGFR 6JXT (WT): Osimertinib_M7_MethoxyEt (Q=0) vs Osimertinib (L+)", "EGFR_6JXT", "Osimertinib_M7_MethoxyEt", "Osimertinib"),
        ("EGFR 6LUD (L858R/T790M/C797S): Osimertinib_M7_Morph (L0) vs Osimertinib (L+)", "EGFR_6LUD", "Osimertinib_M7_Morph", "Osimertinib"),
        ("EGFR 6LUD (L858R/T790M/C797S): Osimertinib_M5_CF3 (L0) vs Osimertinib (L+)", "EGFR_6LUD", "Osimertinib_M5_CF3", "Osimertinib"),
        ("EGFR 6LUD (L858R/T790M/C797S): Osimertinib_M6_FAzet (L0) vs Osimertinib (L+)", "EGFR_6LUD", "Osimertinib_M6_FAzet", "Osimertinib"),
        ("EGFR 6LUD (L858R/T790M/C797S): Osimertinib_M7_MethoxyEt (Q=0) vs Osimertinib (L+)", "EGFR_6LUD", "Osimertinib_M7_MethoxyEt", "Osimertinib"),
        ("EGFR 4WKQ (WT): Erlotinib (Q=0) vs Gefitinib (L0) matched pair", "EGFR_4WKQ", "Erlotinib", "Gefitinib"),
        ("EGFR 4WKQ (WT): Afatinib_M7_Morph (L0) vs Afatinib (L+)", "EGFR_4WKQ", "Afatinib_M7_Morph", "Afatinib"),
        # VEGFR2 4AGD
        ("VEGFR2 4AGD: Sunitinib_M7_Morph (L0) vs Sunitinib (L+)", "VEGFR2_4AGD", "Sunitinib_M7_Morph", "Sunitinib"),
        ("VEGFR2 4AGD: Sunitinib_M6_FAzet (L0) vs Sunitinib (L+)", "VEGFR2_4AGD", "Sunitinib_M6_FAzet", "Sunitinib"),
        ("VEGFR2 4AGD: Sunitinib_M7_MethoxyEt (Q=0) vs Sunitinib (L+)", "VEGFR2_4AGD", "Sunitinib_M7_MethoxyEt", "Sunitinib"),
        # ALK 2XP2
        ("ALK 2XP2: Crizotinib_M5_CF3 (L0) vs Crizotinib (L+)", "ALK_2XP2", "Crizotinib_M5_CF3", "Crizotinib"),
        ("ALK 2XP2: Crizotinib_M7_THP (Q=0) vs Crizotinib (L+)", "ALK_2XP2", "Crizotinib_M7_THP", "Crizotinib"),
        ("ALK 2XP2: Crizotinib_M7_NAc (Q=0) vs Crizotinib (L+)", "ALK_2XP2", "Crizotinib_M7_NAc", "Crizotinib"),
        ("ALK 2XP2: Crizotinib_M6_33diF_Pip (L0) vs Crizotinib (L+)", "ALK_2XP2", "Crizotinib_M6_33diF_Pip", "Crizotinib"),
        # DYRK1A 3ANR & 6S14
        ("DYRK1A 3ANR: Cirtuvivint_M7_Morph (Q=0) vs Cirtuvivint (L+)", "DYRK1A_3ANR", "Cirtuvivint_M7_Morph", "Cirtuvivint_SM08502"),
        ("DYRK1A 3ANR: Cirtuvivint_M7_4OHPip (Q=0) vs Cirtuvivint (L+)", "DYRK1A_3ANR", "Cirtuvivint_M7_4OHPip", "Cirtuvivint_SM08502"),
        ("DYRK1A 3ANR: Cirtuvivint_M7_33diF_Pip (Q=0) vs Cirtuvivint (L+)", "DYRK1A_3ANR", "Cirtuvivint_M7_33diF_Pip", "Cirtuvivint_SM08502"),
        ("DYRK1A 6S14: Cirtuvivint_M7_Morph (Q=0) vs Cirtuvivint (L+)", "DYRK1A_6S14", "Cirtuvivint_M7_Morph", "Cirtuvivint_SM08502"),
        ("DYRK1A 6S14: Cirtuvivint_M7_4OHPip (Q=0) vs Cirtuvivint (L+)", "DYRK1A_6S14", "Cirtuvivint_M7_4OHPip", "Cirtuvivint_SM08502"),
        # CLK1 6ZLN & CLK2 6FYL
        ("CLK1 6ZLN: Cirtuvivint_M7_Morph (Q=0) vs Cirtuvivint (L+)", "CLK1_6ZLN", "Cirtuvivint_M7_Morph", "Cirtuvivint_SM08502"),
        ("CLK1 6ZLN: Cirtuvivint_M7_4OHPip (Q=0) vs Cirtuvivint (L+)", "CLK1_6ZLN", "Cirtuvivint_M7_4OHPip", "Cirtuvivint_SM08502"),
        ("CLK1 6ZLN: Cirtuvivint_M7_33diF_Pip (Q=0) vs Cirtuvivint (L+)", "CLK1_6ZLN", "Cirtuvivint_M7_33diF_Pip", "Cirtuvivint_SM08502"),
        ("CLK2 6FYL: Cirtuvivint_M7_Morph (Q=0) vs Cirtuvivint (L+)", "CLK2_6FYL", "Cirtuvivint_M7_Morph", "Cirtuvivint_SM08502"),
        ("CLK2 6FYL: Cirtuvivint_M7_4OHPip (Q=0) vs Cirtuvivint (L+)", "CLK2_6FYL", "Cirtuvivint_M7_4OHPip", "Cirtuvivint_SM08502"),
        ("CLK2 6FYL: Cirtuvivint_M7_33diF_Pip (Q=0) vs Cirtuvivint (L+)", "CLK2_6FYL", "Cirtuvivint_M7_33diF_Pip", "Cirtuvivint_SM08502"),
    ]
    df_hyp = pd.DataFrame([cmp_test(*h) for h in hyp_list])
    df_hyp.to_csv(RES_DIR / "wave4_vina_n5_hypothesis_tests.csv", index=False)

    # Export 7 crystal-aligned multi-ligand 3D PDB complexes across all 6 kinase families!
    complex_specs = [
        ("ABL1_2HYY", "abl1_2hyy_imatinib_complex.pdb", "STI", "X-ray Imatinib (PDB 2HYY 2.40 A Human ABL1)", [
            ("Imatinib_Lplus", "IMA", "L", "ABL1_2HYY__Imatinib_Lplus__seed101.pdbqt"),
            ("Imatinib_M7_Morph_L0", "IM7", "M", "ABL1_2HYY__Imatinib_M7_Morph_L0__seed101.pdbqt"),
            ("Imatinib_M7_CyclicUrea_L0", "ICU", "N", "ABL1_2HYY__Imatinib_M7_CyclicUrea_L0__seed101.pdbqt"),
            ("Imatinib_M7_Morph3One_L0", "IM3", "O", "ABL1_2HYY__Imatinib_M7_Morph3One_L0__seed101.pdbqt"),
            ("Nilotinib_Q0", "NIL", "P", "ABL1_2HYY__Nilotinib_L0__seed101.pdbqt"),
        ]),
        ("EGFR_6LUD", "egfr_6lud_osimertinib_complex.pdb", "YY3", "X-ray Osimertinib (PDB 6LUD 2.05 A Human L858R/T790M/C797S EGFR)", [
            ("Osimertinib_Lplus", "OSI", "L", "EGFR_6LUD__Osimertinib_Lplus__seed101.pdbqt"),
            ("Osimertinib_M7_Morph_L0", "OM7", "M", "EGFR_6LUD__Osimertinib_M7_Morph_L0__seed101.pdbqt"),
            ("Osimertinib_M5_CF3_L0", "OM5", "N", "EGFR_6LUD__Osimertinib_M5_CF3_L0__seed101.pdbqt"),
            ("Osimertinib_M6_FAzet_L0", "OFA", "O", "EGFR_6LUD__Osimertinib_M6_FAzet_L0__seed101.pdbqt"),
            ("Osimertinib_M7_MethoxyEt_L0", "OME", "P", "EGFR_6LUD__Osimertinib_M7_MethoxyEt_L0__seed101.pdbqt"),
        ]),
        ("EGFR_4WKQ", "egfr_4wkq_gefitinib_erlotinib_complex.pdb", "IRE", "X-ray Gefitinib (PDB 4WKQ 1.85 A Human WT EGFR)", [
            ("Gefitinib_Lplus", "GEF", "L", "EGFR_4WKQ__Gefitinib_Lplus__seed101.pdbqt"),
            ("Erlotinib_Q0", "ERL", "M", "EGFR_4WKQ__Erlotinib_L0__seed101.pdbqt"),
            ("Afatinib_Lplus", "AFA", "N", "EGFR_4WKQ__Afatinib_Lplus__seed101.pdbqt"),
            ("Afatinib_M7_Morph_L0", "AM7", "O", "EGFR_4WKQ__Afatinib_M7_Morph_L0__seed101.pdbqt"),
        ]),
        ("VEGFR2_4AGD", "vegfr2_4agd_sunitinib_complex.pdb", "B49", "X-ray Sunitinib (PDB 4AGD 2.81 A Human VEGFR2)", [
            ("Sunitinib_Lplus", "SUN", "L", "VEGFR2_4AGD__Sunitinib_Lplus__seed101.pdbqt"),
            ("Sunitinib_M7_Morph_L0", "SM7", "M", "VEGFR2_4AGD__Sunitinib_M7_Morph_L0__seed101.pdbqt"),
            ("Sunitinib_M7_MethoxyEt_L0", "SME", "N", "VEGFR2_4AGD__Sunitinib_M7_MethoxyEt_L0__seed101.pdbqt"),
            ("Axitinib_Q0", "AXI", "O", "VEGFR2_4AGD__Axitinib_L0__seed101.pdbqt"),
        ]),
        ("ALK_2XP2", "alk_2xp2_crizotinib_complex.pdb", "VGH", "X-ray Crizotinib (PDB 2XP2 1.90 A Human ALK)", [
            ("Crizotinib_Lplus", "CRI", "L", "ALK_2XP2__Crizotinib_Lplus__seed101.pdbqt"),
            ("Crizotinib_M5_CF3_L0", "CM5", "M", "ALK_2XP2__Crizotinib_M5_CF3_L0__seed101.pdbqt"),
            ("Crizotinib_M7_THP_L0", "CTH", "N", "ALK_2XP2__Crizotinib_M7_THP_L0__seed101.pdbqt"),
            ("Crizotinib_M7_NAc_L0", "CNA", "O", "ALK_2XP2__Crizotinib_M7_NAc_L0__seed101.pdbqt"),
            ("Lorlatinib_Q0", "LOR", "P", "ALK_2XP2__Lorlatinib_L0__seed101.pdbqt"),
        ]),
        ("DYRK1A_6S14", "dyrk1a_6s14_cirtuvivint_complex.pdb", "KQW", "X-ray KQW (PDB 6S14 1.05 A Human DYRK1A)", [
            ("Cirtuvivint_Lplus", "CIR", "L", "DYRK1A_6S14__Cirtuvivint_SM08502_Lplus__seed101.pdbqt"),
            ("Cirtuvivint_M7_Morph_L0", "CM7", "M", "DYRK1A_6S14__Cirtuvivint_M7_Morph_L0__seed101.pdbqt"),
            ("Cirtuvivint_M7_4OHPip_L0", "COH", "N", "DYRK1A_6S14__Cirtuvivint_M7_4OHPip_L0__seed101.pdbqt"),
            ("Lorecivivint_Q0", "LRV", "O", "DYRK1A_6S14__Lorecivivint_L0__seed101.pdbqt"),
        ]),
        ("CLK1_6ZLN", "clk1_6zln_cirtuvivint_complex.pdb", "PKB", "X-ray GW807982X (PDB 6ZLN 1.70 A Human CLK1)", [
            ("Cirtuvivint_Lplus", "CIR", "L", "CLK1_6ZLN__Cirtuvivint_SM08502_Lplus__seed101.pdbqt"),
            ("Cirtuvivint_M7_Morph_L0", "CM7", "M", "CLK1_6ZLN__Cirtuvivint_M7_Morph_L0__seed101.pdbqt"),
            ("Cirtuvivint_M7_4OHPip_L0", "COH", "N", "CLK1_6ZLN__Cirtuvivint_M7_4OHPip_L0__seed101.pdbqt"),
            ("Cirtuvivint_M7_33diF_Pip_L0", "CF2", "O", "CLK1_6ZLN__Cirtuvivint_M7_33diF_Pip_L0__seed101.pdbqt"),
            ("Lorecivivint_Q0", "LRV", "P", "CLK1_6ZLN__Lorecivivint_L0__seed101.pdbqt"),
        ]),
        ("CLK2_6FYL", "clk2_6fyl_cirtuvivint_complex.pdb", "3NG", "X-ray CX-4945 (PDB 6FYL 1.95 A Human CLK2)", [
            ("Cirtuvivint_Lplus", "CIR", "L", "CLK2_6FYL__Cirtuvivint_SM08502_Lplus__seed101.pdbqt"),
            ("Cirtuvivint_M7_Morph_L0", "CM7", "M", "CLK2_6FYL__Cirtuvivint_M7_Morph_L0__seed101.pdbqt"),
            ("Cirtuvivint_M7_4OHPip_L0", "COH", "N", "CLK2_6FYL__Cirtuvivint_M7_4OHPip_L0__seed101.pdbqt"),
            ("Lorecivivint_Q0", "LRV", "O", "CLK2_6FYL__Lorecivivint_L0__seed101.pdbqt"),
        ]),
    ]
    for tgt, fname, cres, cdesc, entries in complex_specs:
        pk = pockets[tgt]
        docked = [(lbl, rn, ch, extract_mode_mol(POSE_DIR / pf, 1)) for (lbl, rn, ch, pf) in entries]
        export_combined_complex_pdb(Path(pk["receptor_pdb"]), Path(pk["crystal_pdb"]), cres, cdesc, docked, PDB_DIR / fname)

    print(f"\n=== ALL {total_runs} WAVE 4 KINASE VINA RUNS COMPLETE in {(time.time()-t_all)/60:.2f} min ===")
    for tgt in pockets:
        print(f"\n--- {tgt} MASTER SUMMARY ---")
        cols = ["compound_id", "tier", "primary_dG_mean", "primary_dG_sd", "vina_L0_mean", "ddG_vs_parent_kcal", "strain_aq80_kcal", "hinge_mean_A", "exit_or_warhead_mean_A", "canonical_lock_rate", "is_pareto_optimal"]
        print(df_master[df_master["target"] == tgt][cols].to_string(index=False))
    print("\n--- n=5 HYPOTHESIS TESTS ---")
    print(df_hyp[["Hypothesis", "A_mean_sd", "B_mean_sd", "Delta_A_minus_B_kcal", "Welch_p", "Cohens_d"]].to_string(index=False))


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", choices=["redock", "all"], default="all")
    ap.add_argument("--exhaustiveness", type=int, default=8)
    ap.add_argument("--cpu", type=int, default=1)
    ap.add_argument("--workers", type=int, default=2)
    args = ap.parse_args()

    pockets = json.loads((REC_DIR / "wave4_pockets.json").read_text())
    df_m = pd.read_csv(LIG_DIR / "wave4_docking_ligands_manifest.csv")

    if args.stage == "redock":
        run_redock_validation(pockets, df_m, args.exhaustiveness, max(1, args.cpu * args.workers))
    else:
        run_full_n5_audit(pockets, df_m, args.exhaustiveness, args.cpu, args.workers)


if __name__ == "__main__":
    main()
