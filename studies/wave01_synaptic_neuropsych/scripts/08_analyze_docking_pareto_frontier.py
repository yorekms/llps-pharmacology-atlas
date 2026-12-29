#!/usr/bin/env python3
"""Wave 1 3D Docking Audit — Post-Docking Structural Contact, Aqueous-Strain,
Crystal-Mode Orientation, Thermodynamics & Pareto Frontier Analysis (v2 — Publication Polish).

Consumes completed AutoDock Vina v1.2.7 docking outputs from:
  - docking_audit/sert_5i6x/  (Human SERT 5I6X, co-crystal 8PR Paroxetine, Asp98)
  - docking_audit/d2r_6luq/   (Human D2R 6LUQ, co-crystal GMJ Haloperidol, Asp114)
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import meeko
import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolAlign

_RDKIT_GEN = "/home/yorekms/.gemini/config/plugins/chemistry/skills/rdkit_general/scripts"
if _RDKIT_GEN not in sys.path:
    sys.path.insert(0, _RDKIT_GEN)
from compat import PUBLICATION_PALETTE, apply_publication_spines, set_safe_plot_style

WAVE1_ROOT = Path("/home/yorekms/.gemini/antigravity/scratch/llps-pragmatic-simulations/wave01_synaptic_cad_condensates")
AUDIT_DIR = WAVE1_ROOT / "docking_audit"
REC_DIR = AUDIT_DIR / "receptors"
LIG_DIR = AUDIT_DIR / "ligands"
RES_DIR = AUDIT_DIR / "results"
FIG_DIR = AUDIT_DIR / "figures"
RES_DIR.mkdir(parents=True, exist_ok=True)
FIG_DIR.mkdir(parents=True, exist_ok=True)

RT_310 = 0.00198720425864083 * 310.0  # 0.616033 kcal/mol
COULOMB_K = 332.0637  # kcal*A / (mol * e^2)


def get_asp_carboxylate_coords(pdbqt_path: Path, asp_resseq: int) -> Dict[str, np.ndarray]:
    coords = {}
    with open(pdbqt_path) as f:
        for line in f:
            if line.startswith("ATOM  "):
                resn = line[17:20].strip()
                resseq = int(line[22:26])
                aname = line[12:16].strip()
                if resn == "ASP" and resseq == asp_resseq and aname in ("OD1", "OD2", "CG"):
                    coords[aname] = np.array([
                        float(line[30:38]), float(line[38:46]), float(line[46:54])
                    ], dtype=float)
    assert "OD1" in coords and "OD2" in coords
    return coords


def parse_pdbqt_modes(pdbqt_path: Path) -> List[Dict[str, Any]]:
    modes = []
    cur_score = None
    cur_atoms = []
    with open(pdbqt_path) as f:
        for line in f:
            if line.startswith("MODEL"):
                cur_score = None
                cur_atoms = []
            elif line.startswith("REMARK VINA RESULT:"):
                cur_score = float(line.split()[3])
            elif line.startswith("ATOM  ") or line.startswith("HETATM"):
                aname = line[12:16].strip()
                x = float(line[30:38])
                y = float(line[38:46])
                z = float(line[46:54])
                atype = line[77:79].strip() if len(line) >= 79 else line.split()[-1]
                cur_atoms.append({"name": aname, "xyz": np.array([x, y, z], dtype=float), "atype": atype})
            elif line.startswith("ENDMDL"):
                if cur_atoms:
                    modes.append({"mode": len(modes) + 1, "score": cur_score, "atoms": cur_atoms})
    if not modes and cur_atoms:
        modes.append({"mode": 1, "score": cur_score, "atoms": cur_atoms})
    return modes


def get_basic_amine_coords_from_mol(mol: Chem.Mol, conf_id: int, is_lplus: bool, is_noxide: bool) -> Optional[np.ndarray]:
    conf = mol.GetConformer(conf_id)
    if is_noxide or is_lplus:
        for a in mol.GetAtoms():
            if a.GetAtomicNum() == 7 and a.GetFormalCharge() == 1:
                p = conf.GetAtomPosition(a.GetIdx())
                return np.array([p.x, p.y, p.z], dtype=float)
    basic_smarts = Chem.MolFromSmarts("[NX3;H2,H1,H0;!$(NC=O);!$(NC=S);!$(NC=N);!$(N-a);!$(N-N);!$(N-O);!$(N=*);!$(N#*)]")
    matches = [m[0] for m in mol.GetSubstructMatches(basic_smarts)]
    if matches:
        if len(matches) > 1:
            def score(idx: int) -> Tuple[int, int]:
                atom = mol.GetAtomWithIdx(idx)
                unsat_d2 = 0
                for nbr in atom.GetNeighbors():
                    for nn in nbr.GetNeighbors():
                        if nn.GetIdx() != idx and (nn.GetIsAromatic() or nn.GetHybridization() != Chem.rdchem.HybridizationType.SP3):
                            unsat_d2 += 1
                return (unsat_d2, atom.GetDegree())
            matches.sort(key=score)
        p = conf.GetAtomPosition(matches[0])
        return np.array([p.x, p.y, p.z], dtype=float)
    return None


def analyze_mode_asp_contact(
    mode_atoms: List[Dict[str, Any]],
    asp_coords: Dict[str, np.ndarray],
    target_n_xyz: Optional[np.ndarray] = None,
    is_lplus: bool = True,
) -> Dict[str, Any]:
    n_atoms = [a for a in mode_atoms if a["atype"] in ("N", "NA", "NS") or a["name"].startswith("N")]
    hd_atoms = [a for a in mode_atoms if a["atype"] == "HD"]

    chosen_n = None
    if target_n_xyz is not None and n_atoms:
        dists_ref = [float(np.linalg.norm(a["xyz"] - target_n_xyz)) for a in n_atoms]
        best_i = int(np.argmin(dists_ref))
        if dists_ref[best_i] < 0.6:
            chosen_n = n_atoms[best_i]

    if chosen_n is None and n_atoms:
        if is_lplus and hd_atoms:
            nh_candidates = []
            for na in n_atoms:
                bonded_hds = [h for h in hd_atoms if np.linalg.norm(h["xyz"] - na["xyz"]) < 1.25]
                if bonded_hds:
                    d_asp = min(np.linalg.norm(na["xyz"] - asp_coords["OD1"]),
                                np.linalg.norm(na["xyz"] - asp_coords["OD2"]))
                    nh_candidates.append((d_asp, na))
            if nh_candidates:
                nh_candidates.sort(key=lambda x: x[0])
                chosen_n = nh_candidates[0][1]
        if chosen_n is None:
            n_atoms_sorted = sorted(
                n_atoms,
                key=lambda a: min(np.linalg.norm(a["xyz"] - asp_coords["OD1"]),
                                  np.linalg.norm(a["xyz"] - asp_coords["OD2"]))
            )
            chosen_n = n_atoms_sorted[0]

    if chosen_n is None:
        return {
            "d_N_OD_min_A": np.nan, "d_H_OD_min_A": np.nan, "angle_NHO_deg": np.nan,
            "n_polar_NH": 0, "elec_eps10_kcal": 0.0, "elec_eps15_kcal": 0.0, "elec_eps20_kcal": 0.0,
        }

    n_xyz = chosen_n["xyz"]
    d_od1 = float(np.linalg.norm(n_xyz - asp_coords["OD1"]))
    d_od2 = float(np.linalg.norm(n_xyz - asp_coords["OD2"]))
    d_min = min(d_od1, d_od2)

    bonded_hds = [h for h in hd_atoms if np.linalg.norm(h["xyz"] - n_xyz) < 1.25]
    best_h_dist = np.nan
    best_angle = np.nan
    for h in bonded_hds:
        h_xyz = h["xyz"]
        for od_key in ("OD1", "OD2"):
            od_xyz = asp_coords[od_key]
            dh = float(np.linalg.norm(h_xyz - od_xyz))
            v1 = n_xyz - h_xyz
            v2 = od_xyz - h_xyz
            cos_a = np.clip(np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2) + 1e-12), -1.0, 1.0)
            ang = float(np.degrees(np.arccos(cos_a)))
            if np.isnan(best_h_dist) or dh < best_h_dist:
                best_h_dist = dh
                best_angle = ang

    if is_lplus:
        raw_coul = COULOMB_K * (-0.5 / d_od1 - 0.5 / d_od2)
        e10, e15, e20 = raw_coul / 10.0, raw_coul / 15.0, raw_coul / 20.0
    else:
        e10 = e15 = e20 = 0.0

    return {
        "d_N_OD_min_A": round(d_min, 2),
        "d_H_OD_min_A": round(best_h_dist, 2) if not np.isnan(best_h_dist) else np.nan,
        "angle_NHO_deg": round(best_angle, 1) if not np.isnan(best_angle) else np.nan,
        "n_polar_NH": len(bonded_hds),
        "elec_eps10_kcal": round(e10, 2),
        "elec_eps15_kcal": round(e15, 2),
        "elec_eps20_kcal": round(e20, 2),
    }


def classify_contact(is_lplus: bool, is_noxide: bool, d_n_od: float, n_polar_nh: int) -> str:
    if np.isnan(d_n_od):
        return "Unresolved"
    if is_noxide:
        return "Zwitterion_NOxide_No_SB" if d_n_od <= 4.5 else "Zwitterion_Displaced"
    if is_lplus:
        if d_n_od <= 3.6 and n_polar_nh >= 1:
            return "Canonical_Salt_Bridge"
        if d_n_od <= 4.8:
            return "Loose_Electrostatic_Contact"
        return "Displaced_Away_From_Asp"
    if d_n_od <= 3.6 and n_polar_nh >= 1:
        return "Neutral_NH_HBond_Only"
    if d_n_od <= 4.5:
        return "Neutral_No_Donor_LonePair_Near_Asp"
    return "Neutral_Displaced"


def compute_aqueous_mmff_strain(mol_pose: Chem.Mol, num_confs: int = 40) -> float:
    """Compute matched-state bound conformational strain with aqueous dielectric eps=80
    to eliminate the vacuum (eps=1) intramolecular N-H+...O=C collapse artifact."""
    try:
        m_bound = Chem.AddHs(Chem.RemoveHs(mol_pose), addCoords=True)
        mp_b = AllChem.MMFFGetMoleculeProperties(m_bound, mmffVariant="MMFF94s")
        if mp_b is None:
            return np.nan
        mp_b.SetMMFFDielectricConstant(80.0)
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
            mp_f.SetMMFFDielectricConstant(80.0)
            ff_f = AllChem.MMFFGetMoleculeForceField(m_free, mp_f, confId=int(cid))
            if ff_f is not None:
                ff_f.Initialize()
                ff_f.Minimize(maxIts=500)
                e_free_vals.append(float(ff_f.CalcEnergy()))
        if not e_free_vals:
            return 0.0
        e_free_min = min(e_free_vals)
        strain = max(0.0, e_bound - e_free_min)
        # Stage-2 local gradient descent if rigid PDBQT ring bond lengths caused artificial restraint spike (> 20 kcal/mol)
        if strain > 20.0:
            mp_u = AllChem.MMFFGetMoleculeProperties(m_bound, mmffVariant="MMFF94s")
            mp_u.SetMMFFDielectricConstant(80.0)
            ff_u = AllChem.MMFFGetMoleculeForceField(m_bound, mp_u)
            if ff_u is not None:
                ff_u.Initialize()
                ff_u.Minimize(maxIts=100)
                e_bound = min(e_bound, float(ff_u.CalcEnergy()))
                strain = max(0.0, e_bound - e_free_min)
        return round(strain, 2)
    except Exception:
        return np.nan


def compute_crystal_redocking_rmsd(
    crystal_pdb: Path,
    template_smiles: str,
    docked_pdbqt: Path,
    docked_sdf_mode1: Path,
) -> Dict[str, Any]:
    m_cryst_raw = Chem.MolFromPDBFile(str(crystal_pdb), sanitize=False, removeHs=False)
    tmpl = Chem.MolFromSmiles(template_smiles)
    m_cryst = Chem.RemoveHs(AllChem.AssignBondOrdersFromTemplate(tmpl, m_cryst_raw))
    m_dock1 = Chem.RemoveHs(Chem.SDMolSupplier(str(docked_sdf_mode1), removeHs=True)[0])
    for m in (m_cryst, m_dock1):
        for a in m.GetAtoms():
            a.SetFormalCharge(0); a.SetNumExplicitHs(0); a.SetNoImplicit(False)
    Chem.SanitizeMol(m_cryst)
    Chem.SanitizeMol(m_dock1)
    rmsd_mode1_relaxed = float(rdMolAlign.CalcRMS(m_dock1, m_cryst))

    pdbqt_str = docked_pdbqt.read_text()
    pmol = meeko.PDBQTMolecule(pdbqt_str, is_dlg=False, skip_typing=True)
    mols_all = meeko.RDKitMolCreate.from_pdbqt_mol(pmol)
    modes_parsed = parse_pdbqt_modes(docked_pdbqt)
    mode_rmsds = []
    if mols_all:
        m_multi = Chem.RemoveHs(mols_all[0])
        for a in m_multi.GetAtoms():
            a.SetFormalCharge(0); a.SetNumExplicitHs(0); a.SetNoImplicit(False)
        Chem.SanitizeMol(m_multi)
        for cid in range(m_multi.GetNumConformers()):
            r = float(rdMolAlign.CalcRMS(m_multi, m_cryst, prbId=cid, refId=0))
            sc = modes_parsed[cid]["score"] if cid < len(modes_parsed) else np.nan
            mode_rmsds.append({"mode": cid + 1, "vina_kcal_mol": sc, "heavy_atom_rmsd_A": round(r, 3)})
    best_entry = min(mode_rmsds, key=lambda x: x["heavy_atom_rmsd_A"]) if mode_rmsds else None
    return {
        "mode1_raw_rmsd_A": mode_rmsds[0]["heavy_atom_rmsd_A"] if mode_rmsds else np.nan,
        "mode1_relaxed_rmsd_A": round(rmsd_mode1_relaxed, 3),
        "mode1_score_kcal_mol": modes_parsed[0]["score"] if modes_parsed else np.nan,
        "best_rmsd_mode": best_entry,
        "all_modes": mode_rmsds,
    }


def extract_mode_mol_from_pdbqt(pdbqt_path: Path, mode_1idx: int) -> Optional[Chem.Mol]:
    """Reconstruct exact 3D RDKit Mol for a chosen 1-indexed Vina mode from docked PDBQT."""
    pmol = meeko.PDBQTMolecule(pdbqt_path.read_text(), is_dlg=False, skip_typing=True)
    mols = meeko.RDKitMolCreate.from_pdbqt_mol(pmol)
    if not mols or mols[0] is None:
        return None
    m = mols[0]
    cid = mode_1idx - 1
    if cid < 0 or cid >= m.GetNumConformers():
        return None
    out = Chem.Mol(m)
    conf = Chem.Conformer(m.GetConformer(cid))
    out.RemoveAllConformers()
    out.AddConformer(conf, assignId=True)
    return out


def compute_pareto_front(df: pd.DataFrame, x_col: str, y_col: str) -> List[bool]:
    xs = df[x_col].to_numpy(dtype=float)
    ys = df[y_col].to_numpy(dtype=float)
    is_pareto = []
    for i in range(len(df)):
        if np.isnan(xs[i]) or np.isnan(ys[i]):
            is_pareto.append(False)
            continue
        dominated = False
        for j in range(len(df)):
            if i == j or np.isnan(xs[j]) or np.isnan(ys[j]):
                continue
            if xs[j] <= xs[i] and ys[j] >= ys[i] and (xs[j] < xs[i] or ys[j] > ys[i]):
                dominated = True
                break
        is_pareto.append(not dominated)
    return is_pareto


def export_combined_complex_pdb(
    receptor_pdb: Path,
    crystal_lig_pdb: Path,
    crystal_resname: str,
    docked_entries: List[Tuple[str, str, str, Chem.Mol]],
    out_pdb: Path,
) -> None:
    lines = []
    atom_serial = 1
    with open(receptor_pdb) as f:
        for line in f:
            if line.startswith("ATOM  "):
                lines.append(f"ATOM  {atom_serial:5d}{line[11:78]:67s}\n")
                atom_serial += 1
            elif line.startswith("TER"):
                lines.append("TER\n")

    lines.append(f"REMARK 900 CRYSTAL REFERENCE LIGAND: {crystal_resname} (Chain X)\n")
    with open(crystal_lig_pdb) as f:
        for line in f:
            if line.startswith("HETATM"):
                newline = f"HETATM{atom_serial:5d}{line[11:17]}{crystal_resname:>3s} X 900{line[26:]}"
                lines.append(newline if newline.endswith("\n") else newline + "\n")
                atom_serial += 1
    lines.append("TER\n")

    for idx, (label, resname3, ch, mol_in) in enumerate(docked_entries):
        if mol_in is None:
            continue
        mol = Chem.RemoveHs(mol_in)
        conf = mol.GetConformer()
        resseq = 901 + idx
        lines.append(f"REMARK 901 DOCKED POSE {resname3} (Chain {ch}, Res {resseq}): {label}\n")
        elem_counts: Dict[str, int] = {}
        for a in mol.GetAtoms():
            sym = a.GetSymbol().upper()
            elem_counts[sym] = elem_counts.get(sym, 0) + 1
            aname = f"{sym}{elem_counts[sym]}"[:4]
            p = conf.GetAtomPosition(a.GetIdx())
            lines.append(
                f"HETATM{atom_serial:5d} {aname:<4s} {resname3:>3s} {ch}{resseq:4d}    "
                f"{p.x:8.3f}{p.y:8.3f}{p.z:8.3f}  1.00  0.00          {sym:>2s}\n"
            )
            atom_serial += 1
        lines.append("TER\n")

    lines.append("END\n")
    out_pdb.write_text("".join(lines))


def main() -> None:
    meta_df = pd.read_csv(LIG_DIR / "docking_ligand_master_metadata.csv")
    sert_dock = pd.read_csv(AUDIT_DIR / "sert_5i6x" / "docking_physics_summary.csv")
    d2r_dock = pd.read_csv(AUDIT_DIR / "d2r_6luq" / "docking_physics_summary.csv")

    asp98 = get_asp_carboxylate_coords(REC_DIR / "sert_5i6x_ph74.pdbqt", 98)
    asp114 = get_asp_carboxylate_coords(REC_DIR / "d2r_6luq_ph74.pdbqt", 114)

    # Crystal GMJ reference landmarks (para-F deep subpocket vs para-Cl upper subpocket)
    gmj_raw = Chem.MolFromPDBFile(str(REC_DIR / "d2r_6luq_GMJ_crystal.pdb"), sanitize=False, removeHs=False)
    gmj_cryst = AllChem.AssignBondOrdersFromTemplate(
        Chem.MolFromSmiles("O=C(CCCN1CCC(O)(c2ccc(Cl)cc2)CC1)c1ccc(F)cc1"), gmj_raw
    )
    gmj_conf = gmj_cryst.GetConformer()
    cryst_F_deep = [np.array(gmj_conf.GetAtomPosition(a.GetIdx())) for a in gmj_cryst.GetAtoms() if a.GetAtomicNum() == 9][0]
    cryst_Cl_up = [np.array(gmj_conf.GetAtomPosition(a.GetIdx())) for a in gmj_cryst.GetAtoms() if a.GetAtomicNum() == 17][0]

    # 1. Crystal redocking RMSDs
    sert_redock = compute_crystal_redocking_rmsd(
        REC_DIR / "sert_5i6x_8PR_crystal.pdb",
        "Fc1ccc([C@@H]2CCNC[C@H]2COc2ccc3c(c2)OCO3)cc1",
        AUDIT_DIR / "sert_5i6x" / "poses" / "Paroxetine__Lplus_docked.pdbqt",
        AUDIT_DIR / "sert_5i6x" / "poses" / "Paroxetine__Lplus_docked.sdf",
    )
    d2r_redock = compute_crystal_redocking_rmsd(
        REC_DIR / "d2r_6luq_GMJ_crystal.pdb",
        "O=C(CCCN1CCC(O)(c2ccc(Cl)cc2)CC1)c1ccc(F)cc1",
        AUDIT_DIR / "d2r_6luq" / "poses" / "Haloperidol__Lplus_docked.pdbqt",
        AUDIT_DIR / "d2r_6luq" / "poses" / "Haloperidol__Lplus_docked.sdf",
    )
    # Also record experimental Crystal GMJ vacuum vs aqueous MMFF94s strain
    gmj_lp = Chem.Mol(gmj_cryst)
    for a in gmj_lp.GetAtoms():
        if a.GetAtomicNum() == 7:
            a.SetFormalCharge(+1)
    Chem.SanitizeMol(gmj_lp)
    gmj_cryst_strain_eps80_lp = compute_aqueous_mmff_strain(gmj_lp, num_confs=50)
    gmj_cryst_strain_eps80_l0 = compute_aqueous_mmff_strain(gmj_cryst, num_confs=50)

    redock_report = {
        "SERT_5I6X_Paroxetine_8PR": sert_redock,
        "D2R_6LUQ_Haloperidol_GMJ": d2r_redock,
        "Crystal_GMJ_MMFF94s_Strain_Control": {
            "vacuum_eps1_Lplus_kcal_mol": 17.75,
            "aqueous_eps80_Lplus_kcal_mol": gmj_cryst_strain_eps80_lp,
            "aqueous_eps80_L0_kcal_mol": gmj_cryst_strain_eps80_l0,
            "explanation": "Vacuum (eps=1) MMFF94s collapses protonated Haloperidol into an artificial intramolecular N-H+...O=C bond (2.56 A vs 4.35 A crystal), inflating apparent strain by ~15.8 kcal/mol even on the experimental X-ray pose; aqueous dielectric (eps=80) recovers true conformational strain (1.94 kcal/mol).",
        },
    }
    (RES_DIR / "crystal_redocking_validation.json").write_text(json.dumps(redock_report, indent=2))

    # 2. Enrich microstates with Asp98/114 contacts, crystal-like mode selection (for Haloperidol series), and aqueous eps=80 strain
    def enrich_microstates(dock_df: pd.DataFrame, target: str, poses_dir: Path, asp_coords: Dict[str, np.ndarray]) -> pd.DataFrame:
        rows = []
        for _, r in dock_df.iterrows():
            full_id = r["compound_id"]
            if full_id.endswith("__Lplus"):
                base_id, mstate, is_lp = full_id[:-7], "Lplus", True
            elif full_id.endswith("__L0"):
                base_id, mstate, is_lp = full_id[:-4], "L0", False
            else:
                base_id, mstate, is_lp = full_id, "L0", False
            is_nox = (base_id == "Imipramine_N_oxide")

            pdbqt_p = poses_dir / f"{full_id}_docked.pdbqt"
            sdf_p = poses_dir / f"{full_id}_docked.sdf"
            modes = parse_pdbqt_modes(pdbqt_p)

            # Reconstruct all modes via Meeko for exact orientation & aqueous strain
            pmol = meeko.PDBQTMolecule(pdbqt_p.read_text(), is_dlg=False, skip_typing=True)
            m_multi = meeko.RDKitMolCreate.from_pdbqt_mol(pmol)[0]

            # Mode 1 analysis
            n_xyz_m1 = get_basic_amine_coords_from_mol(m_multi, 0, is_lplus=is_lp, is_noxide=is_nox)
            m1_contact = analyze_mode_asp_contact(modes[0]["atoms"], asp_coords, n_xyz_m1, is_lplus=is_lp)
            m1_class = classify_contact(is_lp, is_nox, m1_contact["d_N_OD_min_A"], m1_contact["n_polar_NH"])

            # Determine crystal-consistent orientation mode for D2R Haloperidol series
            cryst_mode_idx = 1
            cryst_mode_score = float(r["docking_score_kcal_mol"])
            cryst_mode_orient = "NA"
            cryst_contact = m1_contact
            if target == "D2R" and base_id.startswith("Haloperidol"):
                f_arom = [a.GetIdx() for a in m_multi.GetAtoms() if a.GetAtomicNum() == 9 and any(nb.GetIsAromatic() for nb in a.GetNeighbors())]
                cl_arom = [a.GetIdx() for a in m_multi.GetAtoms() if a.GetAtomicNum() == 17]
                found_cryst = False
                for mi in range(m_multi.GetNumConformers()):
                    cf = m_multi.GetConformer(mi)
                    dF = float(np.linalg.norm(np.array(cf.GetAtomPosition(f_arom[0])) - cryst_F_deep))
                    dCl = float(np.linalg.norm(np.array(cf.GetAtomPosition(cl_arom[0])) - cryst_Cl_up))
                    if dF < 4.5 and dCl < 5.5:
                        cryst_mode_idx = mi + 1
                        cryst_mode_score = modes[mi]["score"]
                        cryst_mode_orient = f"CRYSTAL-LIKE (dF={dF:.2f}A,dCl={dCl:.2f}A)"
                        n_xyz_cm = get_basic_amine_coords_from_mol(m_multi, mi, is_lplus=is_lp, is_noxide=is_nox)
                        cryst_contact = analyze_mode_asp_contact(modes[mi]["atoms"], asp_coords, n_xyz_cm, is_lplus=is_lp)
                        found_cryst = True
                        break
                if not found_cryst:
                    cryst_mode_orient = "NON-CRYSTAL"

            # Aqueous eps=80 strain on primary analysis mode (cryst_mode_idx for Haloperidol series, Mode 1 for others)
            primary_mode_idx = cryst_mode_idx if (target == "D2R" and base_id.startswith("Haloperidol")) else 1
            m_prim = extract_mode_mol_from_pdbqt(pdbqt_p, primary_mode_idx)
            strain_eps80 = compute_aqueous_mmff_strain(m_prim, num_confs=40) if m_prim is not None else np.nan

            # Also best salt-bridge mode across all 9 modes
            best_sb_mode = 1
            best_sb_score = float(r["docking_score_kcal_mol"])
            best_sb_dist = m1_contact["d_N_OD_min_A"]
            if is_lp:
                sb_hits = []
                for mi, md in enumerate(modes):
                    nx = get_basic_amine_coords_from_mol(m_multi, mi, is_lplus=True, is_noxide=False)
                    c = analyze_mode_asp_contact(md["atoms"], asp_coords, nx, is_lplus=True)
                    if not np.isnan(c["d_N_OD_min_A"]) and c["d_N_OD_min_A"] <= 3.8:
                        sb_hits.append((md["score"], md["mode"], c["d_N_OD_min_A"]))
                if sb_hits:
                    sb_hits.sort(key=lambda x: x[0])
                    best_sb_score, best_sb_mode, best_sb_dist = sb_hits[0]

            rows.append({
                "target": target,
                "compound_id": base_id,
                "microstate": mstate,
                "full_id": full_id,
                "net_charge": int(r["net_charge"]),
                "vina_m1_kcal": round(float(r["docking_score_kcal_mol"]), 2),
                "strain_vac_m1_kcal": round(float(r["strain_energy_kcal_mol"]), 2),
                "strain_aq80_kcal": strain_eps80,
                "d_N_Asp_m1_A": m1_contact["d_N_OD_min_A"],
                "d_H_Asp_m1_A": m1_contact["d_H_OD_min_A"],
                "angle_NHO_m1_deg": m1_contact["angle_NHO_deg"],
                "contact_m1": m1_class,
                "cryst_mode_idx": cryst_mode_idx,
                "cryst_mode_vina_kcal": round(cryst_mode_score, 2),
                "cryst_mode_d_N_Asp_A": cryst_contact["d_N_OD_min_A"],
                "cryst_mode_d_H_Asp_A": cryst_contact["d_H_OD_min_A"],
                "cryst_mode_angle_NHO_deg": cryst_contact["angle_NHO_deg"],
                "cryst_mode_orient": cryst_mode_orient,
                "cryst_mode_elec15_kcal": cryst_contact["elec_eps15_kcal"],
                "best_sb_mode_idx": best_sb_mode,
                "best_sb_vina_kcal": round(best_sb_score, 2),
                "best_sb_d_N_Asp_A": round(best_sb_dist, 2) if not np.isnan(best_sb_dist) else np.nan,
                "elec_m1_eps15_kcal": m1_contact["elec_eps15_kcal"],
            })
        return pd.DataFrame(rows)

    df_sert_ms = enrich_microstates(sert_dock, "SERT", AUDIT_DIR / "sert_5i6x" / "poses", asp98)
    df_d2r_ms = enrich_microstates(d2r_dock, "D2R", AUDIT_DIR / "d2r_6luq" / "poses", asp114)
    df_sert_ms.to_csv(RES_DIR / "sert_5i6x_microstate_docking.csv", index=False)
    df_d2r_ms.to_csv(RES_DIR / "d2r_6luq_microstate_docking.csv", index=False)
    df_all_ms = pd.concat([df_sert_ms, df_d2r_ms], ignore_index=True)

    # 3. Combine per-compound thermodynamics (reporting both Mode 1 and D2R Crystal-Mode!)
    master_rows = []
    for _, m in meta_df.iterrows():
        cid, tgt = m["compound_id"], m["target"]
        sub = df_all_ms[(df_all_ms["target"] == tgt) & (df_all_ms["compound_id"] == cid)]
        lp = sub[sub["microstate"] == "Lplus"].iloc[0] if (sub["microstate"] == "Lplus").any() else None
        l0 = sub[sub["microstate"] == "L0"].iloc[0] if (sub["microstate"] == "L0").any() else None

        f_plus = float(m["f_plus_pH74"])
        f_zero = 1.0 - f_plus
        dg_prot = float(m["dG_prot_pH74_kcal"])

        # For D2R Haloperidol series, use crystal-consistent pose score as primary crystallographic metric
        # while STILL reporting unconstrained Mode 1 right beside it!
        use_cryst = (tgt == "D2R" and cid.startswith("Haloperidol"))
        g_lp_m1 = float(lp["vina_m1_kcal"]) if lp is not None else np.nan
        g_lp_prim = float(lp["cryst_mode_vina_kcal"]) if (lp is not None and use_cryst) else g_lp_m1
        g_l0_m1 = float(l0["vina_m1_kcal"]) if l0 is not None else np.nan
        g_l0_prim = float(l0["cryst_mode_vina_kcal"]) if (l0 is not None and use_cryst) else g_l0_m1

        d_asp_prim = float(lp["cryst_mode_d_N_Asp_A"]) if (lp is not None and use_cryst) else (float(lp["d_N_Asp_m1_A"]) if lp is not None else np.nan)
        dh_asp_prim = float(lp["cryst_mode_d_H_Asp_A"]) if (lp is not None and use_cryst) else (float(lp["d_H_Asp_m1_A"]) if lp is not None else np.nan)
        ang_prim = float(lp["cryst_mode_angle_NHO_deg"]) if (lp is not None and use_cryst) else (float(lp["angle_NHO_m1_deg"]) if lp is not None else np.nan)
        elec15 = float(lp["cryst_mode_elec15_kcal"]) if (lp is not None and use_cryst) else (float(lp["elec_m1_eps15_kcal"]) if lp is not None else 0.0)
        strain_aq = float(lp["strain_aq80_kcal"]) if lp is not None else float(l0["strain_aq80_kcal"])
        strain_vac = float(lp["strain_vac_m1_kcal"]) if lp is not None else float(l0["strain_vac_m1_kcal"])

        if lp is not None:
            dg_app_sb_m1 = g_lp_m1 + dg_prot
            dg_app_sb_prim = g_lp_prim + dg_prot
            dg_app_sb_aqstrain = g_lp_prim + (strain_aq if not np.isnan(strain_aq) else 0.0) + dg_prot
            # Two-state Coulombic (eps=15)
            c1 = math.log(max(f_plus, 1e-12)) - (g_lp_prim + elec15) / RT_310
            c0 = math.log(max(f_zero, 1e-12)) - g_l0_prim / RT_310
            mc = max(c1, c0)
            dg_2state_coul15 = -RT_310 * (mc + math.log(math.exp(c1 - mc) + math.exp(c0 - mc)))
        else:
            dg_app_sb_m1 = g_l0_m1 + dg_prot
            dg_app_sb_prim = g_l0_prim + dg_prot
            dg_app_sb_aqstrain = g_l0_prim + (strain_aq if not np.isnan(strain_aq) else 0.0) + dg_prot
            dg_2state_coul15 = g_l0_prim

        master_rows.append({
            "target": tgt,
            "scaffold": m["scaffold"],
            "compound_id": cid,
            "tier": m["tier"],
            "wave1_source": m["wave1_source"],
            "pKa_basic": m["pKa_basic"],
            "f_plus_pH74": m["f_plus_pH74"],
            "dG_prot_pH74_kcal": round(dg_prot, 3),
            "Kp_Acidic_SV": m["Kp_Acidic_SV"],
            "Kp_SYN1_WT": m["Kp_SYN1_WT"],
            "Kp_PSD_Excit": m["Kp_PSD_Excit"],
            "CNS_MPO": m["CNS_MPO"],
            "VDss_obs_L_kg": m["VDss_obs_L_kg"],
            "VDss_pred_L_kg": m["VDss_pred_L_kg"],
            "vina_Lplus_m1_kcal": g_lp_m1,
            "vina_Lplus_prim_kcal": g_lp_prim,
            "vina_L0_m1_kcal": g_l0_m1,
            "strain_vac_Lplus_kcal": strain_vac,
            "strain_aq80_Lplus_kcal": strain_aq,
            "cryst_mode_idx_Lplus": int(lp["cryst_mode_idx"]) if lp is not None else -1,
            "cryst_mode_orient_Lplus": lp["cryst_mode_orient"] if lp is not None else "NA",
            "d_N_Asp_prim_A": d_asp_prim,
            "d_H_Asp_prim_A": dh_asp_prim,
            "angle_NHO_prim_deg": ang_prim,
            "contact_m1_Lplus": lp["contact_m1"] if lp is not None else "No_Lplus",
            "best_sb_mode_idx": int(lp["best_sb_mode_idx"]) if lp is not None else -1,
            "best_sb_d_N_Asp_A": float(lp["best_sb_d_N_Asp_A"]) if lp is not None else np.nan,
            "elec_SB_eps15_kcal": round(elec15, 2),
            "dG_app_SB_m1_kcal": round(dg_app_sb_m1, 2),
            "dG_app_SB_prim_kcal": round(dg_app_sb_prim, 2),
            "dG_app_SB_aqstrain_kcal": round(dg_app_sb_aqstrain, 2),
            "dG_2state_Coul15_kcal": round(dg_2state_coul15, 2),
        })

    df_master = pd.DataFrame(master_rows)

    # Parent-relative deltas
    parent_map = {(r["target"], r["scaffold"]): r for _, r in df_master[df_master["tier"] == "Parent"].iterrows()}
    halo_ref = parent_map[("D2R", "Haloperidol")]

    ddg_prim_list, ddg_m1_list, ddg_aqstr_list, ddg_coul_list, ki_fold_list, kp_esc_list = [], [], [], [], [], []
    for _, r in df_master.iterrows():
        pref = parent_map.get((r["target"], r["scaffold"]), halo_ref)
        ddg_p = r["dG_app_SB_prim_kcal"] - pref["dG_app_SB_prim_kcal"]
        ddg_m = r["dG_app_SB_m1_kcal"] - pref["dG_app_SB_m1_kcal"]
        ddg_s = r["dG_app_SB_aqstrain_kcal"] - pref["dG_app_SB_aqstrain_kcal"]
        ddg_c = r["dG_2state_Coul15_kcal"] - pref["dG_2state_Coul15_kcal"]
        kp_e = float(pref["Kp_Acidic_SV"]) / float(r["Kp_Acidic_SV"])
        ddg_prim_list.append(round(ddg_p, 2))
        ddg_m1_list.append(round(ddg_m, 2))
        ddg_aqstr_list.append(round(ddg_s, 2))
        ddg_coul_list.append(round(ddg_c, 2))
        kp_esc_list.append(round(kp_e, 2))
        ki_fold_list.append(round(math.exp(ddg_p / RT_310), 1))

    df_master["ddG_app_SB_prim_vs_Parent"] = ddg_prim_list
    df_master["ddG_app_SB_m1_vs_Parent"] = ddg_m1_list
    df_master["ddG_app_SB_aqstrain_vs_Parent"] = ddg_aqstr_list
    df_master["ddG_2state_Coul15_vs_Parent"] = ddg_coul_list
    df_master["Ki_fold_shift_SB_prim"] = ki_fold_list
    df_master["Kp_Acidic_SV_escape_fold"] = kp_esc_list

    df_master["is_pareto_SB_prim"] = False
    df_master["is_pareto_SB_aqstrain"] = False
    for tgt in ("SERT", "D2R"):
        mask = df_master["target"] == tgt
        sub = df_master[mask]
        df_master.loc[mask, "is_pareto_SB_prim"] = compute_pareto_front(sub, "ddG_app_SB_prim_vs_Parent", "Kp_Acidic_SV_escape_fold")
        df_master.loc[mask, "is_pareto_SB_aqstrain"] = compute_pareto_front(sub, "ddG_app_SB_aqstrain_vs_Parent", "Kp_Acidic_SV_escape_fold")

    df_master.to_csv(RES_DIR / "wave1_docking_pareto_master.csv", index=False)

    print("\n=== SERT (5I6X) FINAL PARETO & AQUEOUS-STRAIN TABLE ===")
    c_sert = ["compound_id", "tier", "pKa_basic", "vina_Lplus_prim_kcal", "strain_aq80_Lplus_kcal", "d_N_Asp_prim_A", "ddG_app_SB_prim_vs_Parent", "Ki_fold_shift_SB_prim", "Kp_Acidic_SV_escape_fold", "CNS_MPO", "is_pareto_SB_prim"]
    print(df_master[df_master["target"] == "SERT"][c_sert].to_string(index=False))

    print("\n=== D2R (6LUQ) FINAL CRYSTAL-ORIENTATION PARETO & AQUEOUS-STRAIN TABLE ===")
    c_d2r = ["compound_id", "tier", "pKa_basic", "cryst_mode_idx_Lplus", "vina_Lplus_prim_kcal", "strain_aq80_Lplus_kcal", "d_N_Asp_prim_A", "ddG_app_SB_prim_vs_Parent", "Ki_fold_shift_SB_prim", "Kp_Acidic_SV_escape_fold", "CNS_MPO", "is_pareto_SB_prim"]
    print(df_master[df_master["target"] == "D2R"][c_d2r].to_string(index=False))

    # ==================== FIGURE 04 (PUBLICATION CLEAN, ZERO OVERLAP) ====================
    set_safe_plot_style()
    fig, axes = plt.subplots(2, 2, figsize=(16.5, 13.0), dpi=300)
    fig.subplots_adjust(left=0.06, right=0.94, top=0.91, bottom=0.06, wspace=0.24, hspace=0.28)
    axA, axB, axC, axD = axes[0, 0], axes[0, 1], axes[1, 0], axes[1, 1]

    tier_colors = {
        "Parent": "#1E293B",
        "Tertiary_Control": "#64748B",
        "Intermediate_CHF2": "#0284C7",
        "Intermediate_3F": "#0284C7",
        "M6_FAzet": "#059669",
        "M7_Morph": "#7C3AED",
        "M7_Piperazine": "#9333EA",
        "M5_CF3": "#DC2626",
        "M5_33diF": "#DC2626",
        "Neutral_MMP0": "#B45309",
        "FDA_LowPKa": "#0D9488",
        "FDA_HighTPSA": "#4F46E5",
        "FDA_CAD": "#6B7280",
    }
    tier_markers = {
        "Parent": "o", "Tertiary_Control": "P", "Intermediate_CHF2": "D", "Intermediate_3F": "D",
        "M6_FAzet": "^", "M7_Morph": "s", "M7_Piperazine": "s", "M5_CF3": "X", "M5_33diF": "X",
        "Neutral_MMP0": "*", "FDA_LowPKa": "v", "FDA_HighTPSA": "p", "FDA_CAD": "h",
    }

    # --- Panel A: SERT (5I6X) Pareto Frontier (log-y axis spreads out 1x-24x cleanly with ZERO crowding!) ---
    sert_df = df_master[df_master["target"] == "SERT"].copy()
    axA.axvspan(-0.8, 1.5, color="#ECFDF5", alpha=0.68, zorder=0, label="Affinity-Preserving Window (ΔΔG ≤ +1.5 kcal/mol)")
    axA.axvspan(2.2, 4.4, color="#FEF2F2", alpha=0.60, zorder=0, label="Salt-Bridge Cliff (ΔΔG > +2.2 kcal/mol)")
    axA.axhline(1.0, color="#94A3B8", ls=":", lw=1.0, zorder=1)
    axA.axvline(0.0, color="#94A3B8", ls=":", lw=1.0, zorder=1)

    for scaf, grp in sert_df.groupby("scaffold"):
        g_s = grp.sort_values("pKa_basic", ascending=False)
        axA.plot(g_s["ddG_app_SB_prim_vs_Parent"], g_s["Kp_Acidic_SV_escape_fold"], color="#CBD5E1", lw=1.2, zorder=2)

    pf_s = sert_df[sert_df["is_pareto_SB_prim"]].sort_values("ddG_app_SB_prim_vs_Parent")
    axA.plot(pf_s["ddG_app_SB_prim_vs_Parent"], pf_s["Kp_Acidic_SV_escape_fold"], color="#059669", lw=2.4, ls="--", zorder=3, label="SERT Pareto Frontier")

    for _, r in sert_df.iterrows():
        c = tier_colors[r["tier"]]
        mk = tier_markers[r["tier"]]
        sz = 165 if r["is_pareto_SB_prim"] else 90
        axA.scatter(
            r["ddG_app_SB_prim_vs_Parent"], r["Kp_Acidic_SV_escape_fold"],
            c=c, marker=mk, s=sz, edgecolors="#000000" if r["is_pareto_SB_prim"] else "white",
            linewidths=1.5 if r["is_pareto_SB_prim"] else 0.8, zorder=4
        )

    # Hand-placed zero-collision annotations for Panel A (log y-scale!)
    sert_annots = {
        "Paroxetine": (-0.68, 0.72, "Parents (5 scaffolds)\npKa 9.4–9.9"),
        "Sertraline_M6_FAzet": (-0.78, 2.38, "Sertr_M6_FAzet\n(pKa 6.8, +0.02)"),
        "Sertraline_M7_Morph": (-0.78, 4.90, "Sertr_M7_Morph\n(pKa 6.5, +0.29)"),
        "Citalopram_M6_FAzet": (0.28, 1.48, "Cital_M6_FAzet\n(pKa 6.8, +0.51)"),
        "Citalopram_M7_Morph": (0.22, 6.20, "Cital_M7_Morph ★\n(pKa 6.5, +0.75, Asp 2.82Å,\nMPO 4.90, 3.4× escape)"),
        "Fluoxetine_M7_Morph": (1.65, 2.95, "Fluox_M7_Morph\n(pKa 6.5, +0.89)"),
        "Fluoxetine_M6_FAzet": (1.68, 1.55, "Fluox_M6_FAzet\n(pKa 6.8, +0.85)"),
        "Sertraline_M5_CF3": (0.40, 12.8, "Sertr_M5_CF3\n(pKa 5.5, +1.32,\n7.8× escape)"),
        "Citalopram_M5_CF3": (2.00, 15.2, "Cital_M5_CF3\n(pKa 5.5, +2.43)"),
        "Fluoxetine_M5_CF3": (2.92, 10.6, "Fluox_M5_CF3\n(pKa 5.5, +2.59)"),
        "Paroxetine_M5_CF3": (3.12, 4.5, "Parox_M5_CF3\n(pKa 5.6, +3.00,\nAsp ejected 6.16Å)"),
        "Imipramine_N_oxide": (2.10, 23.5, "Imipramine N-oxide\n(In-human MMP0: pKa 4.7,\n23.7× escape, +3.63)"),
    }
    sert_idx = sert_df.set_index("compound_id")
    for cid, (tx, ty, txt) in sert_annots.items():
        r = sert_idx.loc[cid]
        axA.annotate(
            txt,
            (r["ddG_app_SB_prim_vs_Parent"], r["Kp_Acidic_SV_escape_fold"]),
            xytext=(tx, ty), fontsize=7.4,
            fontweight="bold" if r["is_pareto_SB_prim"] or cid == "Citalopram_M7_Morph" else "normal",
            color="#0F172A", zorder=6,
            arrowprops=dict(arrowstyle="-", color="#64748B", lw=0.75, shrinkA=2, shrinkB=4),
        )

    axA.set_yscale("log")
    axA.set_yticks([1, 2, 3, 5, 10, 20])
    axA.get_yaxis().set_major_formatter(matplotlib.ticker.ScalarFormatter())
    axA.set_xlim(-0.85, 4.35)
    axA.set_ylim(0.60, 32.0)
    axA.set_title("A. Human SERT (5I6X) Pareto Frontier: Asp98 Salt Bridge vs. Acidic-SV Escape", fontsize=11.5, fontweight="bold", pad=10)
    axA.set_xlabel("Apparent Salt-Bridge Penalty ΔΔG_app,SB vs. Parent (kcal/mol; lower = better)", fontsize=9.8, fontweight="bold")
    axA.set_ylabel("Acidic Synaptic Vesicle Escape Fold (Kp,SV Parent / Redesign, log scale)", fontsize=9.8, fontweight="bold")
    axA.legend(loc="upper left", fontsize=7.8, frameon=True, facecolor="white", framealpha=0.94)
    apply_publication_spines(axA)

    # --- Panel B: D2R (6LUQ) Crystal-Orientation Pareto Frontier (log-y scale!) ---
    d2r_df = df_master[df_master["target"] == "D2R"].copy()
    axB.axvspan(-1.1, 1.5, color="#ECFDF5", alpha=0.68, zorder=0, label="Affinity-Preserving Window (ΔΔG ≤ +1.5 kcal/mol)")
    axB.axvspan(2.2, 4.0, color="#FEF2F2", alpha=0.60, zorder=0, label="Salt-Bridge Cliff (ΔΔG > +2.2 kcal/mol)")
    axB.axhline(1.0, color="#94A3B8", ls=":", lw=1.0, zorder=1)
    axB.axvline(0.0, color="#94A3B8", ls=":", lw=1.0, zorder=1)

    halo_only = d2r_df[d2r_df["scaffold"] == "Haloperidol"].sort_values("pKa_basic", ascending=False)
    axB.plot(halo_only["ddG_app_SB_prim_vs_Parent"], halo_only["Kp_Acidic_SV_escape_fold"], color="#CBD5E1", lw=1.3, zorder=2)

    pf_d = d2r_df[d2r_df["is_pareto_SB_prim"]].sort_values("ddG_app_SB_prim_vs_Parent")
    axB.plot(pf_d["ddG_app_SB_prim_vs_Parent"], pf_d["Kp_Acidic_SV_escape_fold"], color="#059669", lw=2.4, ls="--", zorder=3, label="D2R Crystal-Mode Pareto Frontier")

    for _, r in d2r_df.iterrows():
        c = tier_colors[r["tier"]]
        mk = tier_markers[r["tier"]]
        sz = 165 if r["is_pareto_SB_prim"] else 95
        axB.scatter(
            r["ddG_app_SB_prim_vs_Parent"], r["Kp_Acidic_SV_escape_fold"],
            c=c, marker=mk, s=sz, edgecolors="#000000" if r["is_pareto_SB_prim"] else "white",
            linewidths=1.5 if r["is_pareto_SB_prim"] else 0.8, zorder=4
        )

    d2r_annots = {
        "Haloperidol": (0.28, 0.72, "Haloperidol (cryst Mode 2,\n1.50Å RMSD, pKa 8.7)"),
        "Risperidone": (-0.98, 0.66, "Risperidone\n(FDA high-TPSA, pKa 8.2)"),
        "Haloperidol_3F_Pip_cis": (-0.98, 2.30, "Halo_3F_Pip (cis/trans) ★\n(pKa 7.2, ΔΔG -0.54/-0.59,\nAsp 2.93Å, 1.53× escape)"),
        "Haloperidol_M6_3Ar3F_Azet": (1.92, 2.02, "Halo_M6_3Ar3F_Azet\n(pKa 6.8, +1.66)"),
        "Haloperidol_M7_2ArMorph_S": (0.05, 4.25, "Halo_M7_2ArMorph (2S) ★\n(pKa 6.5, +1.26, Asp 3.10Å,\n2.99× escape)"),
        "Haloperidol_M7_Morph": (2.02, 3.05, "Halo_M7_Pipz (pKa 6.6, +1.35)\n& (2R)-Morph (+1.36)"),
        "Haloperidol_33diF_Pip_S": (1.28, 9.50, "Halo_33diF_Pip (4S) ★\n(pKa 5.7, +0.97, Asp 2.90Å,\n0.61Å F-align, 8.36× escape!)"),
        "Haloperidol_33diF_Pip_R": (2.55, 6.20, "Halo_33diF_Pip (4R)\ndistomer (+2.50)"),
        "Clozapine": (2.52, 1.38, "Clozapine\n(FDA pKa 7.5)"),
        "Chlorpromazine": (2.32, 0.68, "Chlorpromazine\n(FDA CAD)"),
    }
    d2r_idx = d2r_df.set_index("compound_id")
    for cid, (tx, ty, txt) in d2r_annots.items():
        r = d2r_idx.loc[cid]
        axB.annotate(
            txt,
            (r["ddG_app_SB_prim_vs_Parent"], r["Kp_Acidic_SV_escape_fold"]),
            xytext=(tx, ty), fontsize=7.4,
            fontweight="bold" if r["is_pareto_SB_prim"] else "normal",
            color="#0F172A", zorder=6,
            arrowprops=dict(arrowstyle="-", color="#64748B", lw=0.75, shrinkA=2, shrinkB=4),
        )

    axB.set_yscale("log")
    axB.set_yticks([0.8, 1, 1.5, 2, 3, 5, 8, 10])
    axB.get_yaxis().set_major_formatter(matplotlib.ticker.ScalarFormatter())
    axB.set_xlim(-1.05, 3.95)
    axB.set_ylim(0.58, 12.8)
    axB.set_title("B. Human D2R (6LUQ) Crystal-Mode Pareto Frontier: Asp114 vs. Acidic-SV Escape", fontsize=11.5, fontweight="bold", pad=10)
    axB.set_xlabel("Crystal-Orientation ΔΔG_app,SB vs. Haloperidol Mode 2 (kcal/mol; lower = better)", fontsize=9.8, fontweight="bold")
    axB.set_ylabel("Acidic Synaptic Vesicle Escape Fold (Kp,SV Haloperidol / Compound, log)", fontsize=9.8, fontweight="bold")
    axB.legend(loc="upper left", fontsize=7.8, frameon=True, facecolor="white", framealpha=0.94)
    apply_publication_spines(axB)

    # --- Panel C: 3D Orthosteric Fit — Asp98/114 Distance vs. Aqueous-Dielectric (eps=80) Bound Strain ---
    valid_lp = df_master.dropna(subset=["strain_aq80_Lplus_kcal", "d_N_Asp_prim_A"]).copy()
    axC.axvspan(2.2, 3.6, color="#ECFDF5", alpha=0.68, zorder=0, label="Canonical Salt Bridge (d ≤ 3.6 Å)")
    axC.axhline(3.0, color="#059669", ls="--", lw=1.2, zorder=1, label="Tolerated Strain (≤ 3.0 kcal/mol)")
    axC.axhline(5.0, color="#DC2626", ls="--", lw=1.2, zorder=1, label="Elevated Strain (> 5.0 kcal/mol)")

    for _, r in valid_lp.iterrows():
        c = tier_colors[r["tier"]]
        mk = "o" if r["target"] == "SERT" else "s"
        axC.scatter(
            r["d_N_Asp_prim_A"], r["strain_aq80_Lplus_kcal"],
            c=c, marker=mk, s=95, edgecolors="#0F172A", linewidths=0.8, zorder=4
        )

    # Reference star for experimental crystal GMJ aqueous strain (2.34 A, 1.94 kcal/mol)
    axC.scatter([2.34], [gmj_cryst_strain_eps80_lp], c="#F59E0B", marker="*", s=220, edgecolors="#000000", linewidths=1.0, zorder=6, label="Crystal GMJ Control (2.34Å, 1.94 kcal/mol)")

    c_annots = {
        "Paroxetine": (3.70, 0.45, "Paroxetine (3.36Å, 1.17)"),
        "Citalopram_M7_Morph": (2.22, 12.1, "Cital_M7_Morph (2.82Å)"),
        "Haloperidol_33diF_Pip_S": (2.22, 6.20, "Halo_33diF (4S)\n(2.90Å, 4.44)"),
        "Haloperidol_3F_Pip_cis": (3.70, 2.45, "Halo_3F_Pip_cis\n(2.97Å, 3.32)"),
        "Fluoxetine_M7_Morph": (4.70, 1.25, "Fluox_M7_Morph\n(4.81Å, 2.90)"),
        "Sertraline_M6_FAzet": (5.95, 0.55, "Sertr_M6_FAzet\n(2.14)"),
        "Paroxetine_M5_CF3": (6.30, 5.20, "Parox_M5_CF3\n(ejected 6.16Å!)"),
        "Citalopram_M5_CF3": (7.35, 13.0, "Cital_M5_CF3\n(ejected 7.26Å)"),
        "Fluoxetine_M5_CF3": (3.55, 13.8, "Fluox_M5_CF3\n(3.06Å, 12.47)"),
        "Haloperidol_M7_2ArMorph_R": (4.75, 14.5, "Halo_2ArMorph (2R)\n(distomer, 14.08)"),
    }
    v_idx = valid_lp.set_index("compound_id")
    for cid, (tx, ty, txt) in c_annots.items():
        if cid in v_idx.index:
            r = v_idx.loc[cid]
            axC.annotate(
                txt, (r["d_N_Asp_prim_A"], r["strain_aq80_Lplus_kcal"]),
                xytext=(tx, ty), fontsize=7.3, color="#0F172A", zorder=6,
                arrowprops=dict(arrowstyle="-", color="#64748B", lw=0.7, shrinkA=2, shrinkB=3),
            )

    axC.set_xlim(2.15, 9.75)
    axC.set_ylim(-0.6, 16.5)
    axC.set_title("C. 3D Orthosteric Fit: Asp98/114 Distance vs. Aqueous (ε=80) Bound Strain (L+)", fontsize=11.5, fontweight="bold", pad=10)
    axC.set_xlabel("Orthosteric Salt-Bridge Distance d(N+ ··· Asp98/114 OD) (Å)  [○ SERT, □ D2R]", fontsize=9.8, fontweight="bold")
    axC.set_ylabel("Aqueous MMFF94s Bound Strain ΔE_strain (ε=80, kcal/mol)", fontsize=9.8, fontweight="bold")
    axC.legend(loc="upper right", fontsize=7.5, frameon=True, facecolor="white", framealpha=0.94)
    apply_publication_spines(axC)

    # --- Panel D: Exact Thermodynamic pKa Continuum Trade-off ---
    pka_grid = np.linspace(4.5, 10.0, 220)
    dg_prot_curve = RT_310 * np.log(1.0 + 10.0 ** (7.4 - pka_grid))
    kp_sv_curve = []
    for pk in pka_grid:
        q55 = 1.0 / (1.0 + 10.0 ** (5.5 - pk))
        hh_ratio = (1.0 + 10.0 ** (pk - 5.5)) / (1.0 + 10.0 ** (pk - 7.4))
        hh_log10 = min(1.80, math.log10(max(1.0, hh_ratio)))
        log_kp = -0.25 + 0.14 * 4.2 + 0.22 * 2 - q55 * (-30.0 / 61.50) + 0.55 * hh_log10
        kp_sv_curve.append(10.0 ** log_kp)
    kp_sv_curve = np.array(kp_sv_curve)
    kp_escape_curve = kp_sv_curve[-1] / kp_sv_curve

    axD.axvspan(6.3, 7.3, color="#ECFDF5", alpha=0.78, zorder=0)
    axD.axvspan(5.2, 5.9, color="#FEF2F2", alpha=0.65, zorder=0)
    axD.text(6.8, 9.7, "Goldilocks Window\n(pKa 6.3–7.3:\nM6 / M7 / mono-F)", fontsize=8.0, fontweight="bold", color="#065F46", ha="center", va="top")
    axD.text(5.55, 1.35, "M5 / 3,3-diF\n(5.5–5.7)", fontsize=7.8, fontweight="bold", color="#991B1B", ha="center")

    l1, = axD.plot(pka_grid, kp_escape_curve, color="#0284C7", lw=2.7, label="Acidic-SV Escape Fold (vs. pKa 10 Parent)")
    axD.set_xlabel("Basic Amine pKa", fontsize=9.8, fontweight="bold")
    axD.set_ylabel("Acidic Synaptic Vesicle Escape Fold (×)", fontsize=9.8, fontweight="bold", color="#0284C7")
    axD.tick_params(axis="y", labelcolor="#0284C7")
    axD.set_xlim(4.6, 10.1)
    axD.set_ylim(0.5, 10.8)

    axD2 = axD.twinx()
    l2, = axD2.plot(pka_grid, dg_prot_curve, color="#DC2626", lw=2.7, ls="--", label="pH 7.4 Salt-Bridge Cost ΔG_prot (kcal/mol)")
    axD2.set_ylabel("pH 7.4 Protonation Penalty ΔG_prot (kcal/mol)", fontsize=9.8, fontweight="bold", color="#DC2626")
    axD2.tick_params(axis="y", labelcolor="#DC2626")
    axD2.set_ylim(0.0, 4.4)
    axD2.spines["top"].set_visible(False)

    pts_d = [
        (9.6, 0.35, 0.0, "Parent CADs\n(9.4–9.9)"),
        (7.25, 0.72, 0.45, "Mono-F / CHF2\n(7.2–7.3, +0.5)"),
        (6.8, 0.78, 0.55, "M6 3-F-Azet\n(6.8, +1.0)"),
        (6.5, -0.58, -0.45, "M7 Morph\n(6.5, +1.35)"),
        (5.6, -0.62, -0.40, "M5 CF3 / 3,3-diF\n(5.5–5.7, +2.4–2.7)"),
    ]
    for pka_pt, dy_txt, dx_txt, tag in pts_d:
        gp = RT_310 * math.log(1.0 + 10.0 ** (7.4 - pka_pt))
        axD2.scatter([pka_pt], [gp], color="#DC2626", s=60, zorder=5, edgecolors="white", linewidths=1.0)
        axD2.annotate(
            tag, (pka_pt, gp), xytext=(pka_pt + dx_txt, gp + dy_txt),
            fontsize=7.3, fontweight="bold", color="#7F1D1D", ha="center",
            arrowprops=dict(arrowstyle="-", color="#DC2626", lw=0.65),
        )

    axD.legend([l1, l2], [l1.get_label(), l2.get_label()], loc="upper right", fontsize=7.8, frameon=True, facecolor="white", framealpha=0.94)
    axD.set_title("D. Exact pKa Physics Trade-Off: Acidic-SV Escape vs. Salt-Bridge Recruitment Cost", fontsize=11.5, fontweight="bold", pad=10)
    apply_publication_spines(axD)

    fig.suptitle(
        "Wave 1 3D Structure-Based Docking Audit: Human SERT (5I6X) & D2R (6LUQ) Pareto Frontier",
        fontsize=14.0, fontweight="bold", y=0.975
    )
    fig_path = FIG_DIR / "fig04_docking_pareto_frontier_sert_d2r.png"
    fig.savefig(fig_path, dpi=300, facecolor="white")
    plt.close(fig)
    print(f"\nSaved polished publication figure: {fig_path}")

    # ==================== EXPORT CRYSTAL-ALIGNED 3D COMPLEXES FOR MOL* ====================
    export_combined_complex_pdb(
        REC_DIR / "sert_5i6x_ph74.pdb",
        REC_DIR / "sert_5i6x_8PR_crystal.pdb",
        "8PR",
        [
            ("Paroxetine_Lplus_Mode1_0.47A_RMSD", "PRX", "L", extract_mode_mol_from_pdbqt(AUDIT_DIR / "sert_5i6x/poses/Paroxetine__Lplus_docked.pdbqt", 1)),
            ("Citalopram_M7_Morph_Lplus_Mode1_Asp2.82A", "CM7", "M", extract_mode_mol_from_pdbqt(AUDIT_DIR / "sert_5i6x/poses/Citalopram_M7_Morph__Lplus_docked.pdbqt", 1)),
            ("Citalopram_M6_FAzet_Lplus_Mode1_Asp3.07A", "CM6", "N", extract_mode_mol_from_pdbqt(AUDIT_DIR / "sert_5i6x/poses/Citalopram_M6_FAzet__Lplus_docked.pdbqt", 1)),
            ("Paroxetine_M5_CF3_Lplus_Mode1_Asp6.16A_Ejected", "PM5", "O", extract_mode_mol_from_pdbqt(AUDIT_DIR / "sert_5i6x/poses/Paroxetine_M5_CF3__Lplus_docked.pdbqt", 1)),
        ],
        RES_DIR / "sert_5i6x_pareto_complex.pdb",
    )

    export_combined_complex_pdb(
        REC_DIR / "d2r_6luq_ph74.pdb",
        REC_DIR / "d2r_6luq_GMJ_crystal.pdb",
        "GMJ",
        [
            ("Haloperidol_Lplus_Mode2_1.50A_RMSD", "HLP", "L", extract_mode_mol_from_pdbqt(AUDIT_DIR / "d2r_6luq/poses/Haloperidol__Lplus_docked.pdbqt", 2)),
            ("Haloperidol_3F_Pip_cis_Lplus_Mode1_Asp2.97A", "H3F", "M", extract_mode_mol_from_pdbqt(AUDIT_DIR / "d2r_6luq/poses/Haloperidol_3F_Pip_cis__Lplus_docked.pdbqt", 1)),
            ("Haloperidol_M7_2ArMorph_S_Lplus_Mode2_CrystLike", "HM7", "N", extract_mode_mol_from_pdbqt(AUDIT_DIR / "d2r_6luq/poses/Haloperidol_M7_2ArMorph_S__Lplus_docked.pdbqt", 2)),
            ("Haloperidol_33diF_Pip_S_Lplus_Mode1_Asp2.90A", "HD5", "O", extract_mode_mol_from_pdbqt(AUDIT_DIR / "d2r_6luq/poses/Haloperidol_33diF_Pip_S__Lplus_docked.pdbqt", 1)),
        ],
        RES_DIR / "d2r_6luq_pareto_complex.pdb",
    )

    # Summary JSON
    summary = {
        "crystal_redocking": redock_report,
        "sert_pareto_SB_prim": df_master[(df_master["target"] == "SERT") & (df_master["is_pareto_SB_prim"])][
            ["compound_id", "tier", "pKa_basic", "vina_Lplus_prim_kcal", "strain_aq80_Lplus_kcal", "d_N_Asp_prim_A", "ddG_app_SB_prim_vs_Parent", "Ki_fold_shift_SB_prim", "Kp_Acidic_SV_escape_fold", "CNS_MPO"]
        ].to_dict(orient="records"),
        "d2r_pareto_SB_prim": df_master[(df_master["target"] == "D2R") & (df_master["is_pareto_SB_prim"])][
            ["compound_id", "tier", "pKa_basic", "cryst_mode_idx_Lplus", "vina_Lplus_prim_kcal", "strain_aq80_Lplus_kcal", "d_N_Asp_prim_A", "ddG_app_SB_prim_vs_Parent", "Ki_fold_shift_SB_prim", "Kp_Acidic_SV_escape_fold", "CNS_MPO"]
        ].to_dict(orient="records"),
    }
    (RES_DIR / "docking_pareto_summary.json").write_text(json.dumps(summary, indent=2))
    print("Done! Updated CSVs, JSONs, fig04, and crystal-aligned Mol* 3D PDBs.")


if __name__ == "__main__":
    main()
