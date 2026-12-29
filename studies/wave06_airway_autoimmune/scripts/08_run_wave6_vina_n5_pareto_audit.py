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
"""Wave 6 Downstream Deliverable #1 — 3D Structure-Based AutoDock Vina v1.2.7
n = 5 Pareto Audit across 14 Experimental Structures Spanning 6 Airway/Autoimmune Target Families:
  1. Human CysLT1R:       6RZ4 (2.70 A KNT Pranlukast), 6RZ5 (2.53 A XFEL ZLK Zafirlukast)
  2. Human DHFR & TYMS:   1U72 (1.90 A MTX + NADPH), 1JU6 (2.89 A LYA + dUMP), 5X66 (1.99 A MTX + dUMP)
  3. Human PDE4D:         1XOQ (1.83 A ROF + Zn/Mg), 7CBQ (1.59 A A9L + Zn/Mg)
  4. Innate Lupus Hubs:   TLR8 5WYZ (2.30 A CU-CPT9b antag), TLR8 3W3J (2.00 A CL097),
                          TLR7 5ZSF (2.10 A Imiquimod), cGAS 6MJW (2.41 A G150 + Zn)
  5. Human hERG Pore:     8ZYP (3.19 A cryo-EM E-4031 homotetramer counter-screen)
  6. Human H1R:           3RZE (3.10 A Doxepin), 8X64 (3.40 A Desloratadine, Lys191 resolved)

Optimizations preserving 100% physical fidelity:
  - Uses Vina v1.2.7 native `--batch` mode per (receptor, seed) so receptor affinity grid maps
    are computed ONCE per (receptor, seed) instead of once per ligand.
  - Ultra-flexible polyglutamates (RotBonds >= 14: MTX_Glu2/3/5, PMX_Glu3/5) keep 100% of
    torsions flexible with `--max_evals 150000` (1.2M evals/seed x 5 seeds = 6.0M evals),
    while all drug-like ligands (RotBonds < 14) run 100% default Vina MC steps (`exhaustiveness=8`).
  - Strictly lightweight (`nice -n 19`, 2 total threads by default: `--workers 2 --cpu 1`).
"""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import json
import math
import shutil
import subprocess
import tempfile
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolAlign
from scipy import stats

ROOT = Path("/home/yorekms/.gemini/antigravity/scratch/llps-pragmatic-simulations/wave06_airway_autoimmune")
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
        elif line.startswith(("ATOM  ", "HETATM")):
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


def pdbqt_to_rdkit_mols(pdbqt_path: Path) -> List[Chem.Mol]:
    from meeko import PDBQTMolecule, RDKitMolCreate
    pmol = PDBQTMolecule(pdbqt_path.read_text(), is_dlg=False, skip_typing=True)
    return RDKitMolCreate.from_pdbqt_mol(pmol)


def _neutralize_mol(mol: Chem.Mol) -> Chem.Mol:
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
    try:
        Chem.SanitizeMol(m)
    except Exception:
        pass
    return m


def calc_crystal_rmsd(crystal_pdb: Path, smiles_ref: str, docked_pdbqt: Path) -> Tuple[float, float, int]:
    crys_mol = Chem.MolFromPDBFile(str(crystal_pdb), removeHs=True, sanitize=False)
    ref_tmpl = Chem.MolFromSmiles(smiles_ref)
    assert crys_mol is not None and ref_tmpl is not None
    try:
        crys_assigned = _neutralize_mol(AllChem.AssignBondOrdersFromTemplate(ref_tmpl, crys_mol))
    except Exception:
        crys_assigned = _neutralize_mol(crys_mol)

    rd_mols = pdbqt_to_rdkit_mols(docked_pdbqt)
    dmol = _neutralize_mol(rd_mols[0])
    try:
        dmol_a = AllChem.AssignBondOrdersFromTemplate(ref_tmpl, dmol)
    except Exception:
        dmol_a = dmol

    rmsds = []
    for cid in range(dmol_a.GetNumConformers()):
        try:
            r = rdMolAlign.CalcRMS(dmol_a, crys_assigned, prbId=cid, refId=0)
        except Exception:
            p_pts = np.array([list(dmol_a.GetConformer(cid).GetAtomPosition(i)) for i in range(dmol_a.GetNumAtoms())])
            c_pts = np.array([list(crys_assigned.GetConformer(0).GetAtomPosition(i)) for i in range(crys_assigned.GetNumAtoms())])
            from scipy.optimize import linear_sum_assignment
            dmat = np.linalg.norm(p_pts[:, None, :] - c_pts[None, :, :], axis=-1)
            ri, ci = linear_sum_assignment(dmat)
            r = float(np.sqrt(np.mean(dmat[ri, ci] ** 2)))
        rmsds.append(float(r))
    m1 = round(rmsds[0], 3) if rmsds else float("nan")
    best_idx = int(np.argmin(rmsds)) if rmsds else 0
    return m1, (round(rmsds[best_idx], 3) if rmsds else float("nan")), best_idx + 1


def compute_free_min_energies(sdf_path: Path, n_confs: int = 25) -> Tuple[float, float]:
    mol = Chem.SDMolSupplier(str(sdf_path), removeHs=False)[0]
    if mol is None:
        return float("nan"), float("nan")
    m_ens = Chem.Mol(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = 20261226
    params.useRandomCoords = True
    cids = list(AllChem.EmbedMultipleConfs(m_ens, numConfs=n_confs, params=params))
    if not cids:
        cids = [0]
    e_aq_list, e_vac_list = [], []
    mp_aq = AllChem.MMFFGetMoleculeProperties(m_ens, mmffVariant="MMFF94s")
    if mp_aq is None:
        return float("nan"), float("nan")
    mp_aq.SetMMFFDielectricConstant(80.0)
    for cid in cids:
        m_c = Chem.Mol(m_ens)
        ff = AllChem.MMFFGetMoleculeForceField(m_c, mp_aq, confId=cid)
        if ff is not None:
            ff.Initialize()
            ff.Minimize(maxIts=400)
            e_aq_list.append(float(ff.CalcEnergy()))
    mp_vac = AllChem.MMFFGetMoleculeProperties(m_ens, mmffVariant="MMFF94s")
    mp_vac.SetMMFFDielectricConstant(1.0)
    for cid in cids:
        m_c = Chem.Mol(m_ens)
        ff = AllChem.MMFFGetMoleculeForceField(m_c, mp_vac, confId=cid)
        if ff is not None:
            ff.Initialize()
            ff.Minimize(maxIts=400)
            e_vac_list.append(float(ff.CalcEnergy()))
    return (min(e_aq_list) if e_aq_list else float("nan"),
            min(e_vac_list) if e_vac_list else float("nan"))


def compute_bound_strain(docked_pdbqt: Path, smiles_ion: str, e_free_aq: float, e_free_vac: float) -> Tuple[float, float]:
    if math.isnan(e_free_aq):
        return float("nan"), float("nan")
    try:
        rd_mols = pdbqt_to_rdkit_mols(docked_pdbqt)
        pose_no_h = Chem.RemoveHs(rd_mols[0])
        m1 = Chem.Mol(pose_no_h)
        for cid in range(m1.GetNumConformers() - 1, 0, -1):
            m1.RemoveConformer(cid)
        tmpl = Chem.MolFromSmiles(smiles_ion)
        m1 = AllChem.AssignBondOrdersFromTemplate(tmpl, m1)
        m1_h = Chem.AddHs(m1, addCoords=True)

        def eval_s(eps: float, ef: float) -> float:
            mc = Chem.Mol(m1_h)
            mp = AllChem.MMFFGetMoleculeProperties(mc, mmffVariant="MMFF94s")
            if mp is None:
                return float("nan")
            mp.SetMMFFDielectricConstant(eps)
            ff = AllChem.MMFFGetMoleculeForceField(mc, mp)
            if ff is None:
                return float("nan")
            for a in mc.GetAtoms():
                if a.GetAtomicNum() > 1:
                    ff.MMFFAddPositionConstraint(a.GetIdx(), 0.25, 10.0)
            ff.Initialize()
            ff.Minimize(maxIts=250)
            e_b = float(AllChem.MMFFGetMoleculeForceField(mc, mp).CalcEnergy())
            return round(max(0.0, e_b - ef), 2)

        return eval_s(80.0, e_free_aq), eval_s(1.0, e_free_vac)
    except Exception:
        return float("nan"), float("nan")


def compute_crystal_strain(crystal_pdb: Path, smiles_ion: str, e_free_aq: float, e_free_vac: float) -> Tuple[float, float]:
    if math.isnan(e_free_aq):
        return float("nan"), float("nan")
    try:
        cmol = Chem.MolFromPDBFile(str(crystal_pdb), removeHs=True, sanitize=False)
        tmpl = Chem.MolFromSmiles(smiles_ion)
        cmol = AllChem.AssignBondOrdersFromTemplate(tmpl, cmol)
        cmol_h = Chem.AddHs(cmol, addCoords=True)
        out = []
        for eps, ef in ((80.0, e_free_aq), (1.0, e_free_vac)):
            mc = Chem.Mol(cmol_h)
            mp = AllChem.MMFFGetMoleculeProperties(mc, mmffVariant="MMFF94s")
            mp.SetMMFFDielectricConstant(eps)
            ff = AllChem.MMFFGetMoleculeForceField(mc, mp)
            for a in mc.GetAtoms():
                if a.GetAtomicNum() > 1:
                    ff.MMFFAddPositionConstraint(a.GetIdx(), 0.25, 10.0)
            ff.Initialize()
            ff.Minimize(maxIts=250)
            e_b = float(AllChem.MMFFGetMoleculeForceField(mc, mp).CalcEnergy())
            out.append(round(max(0.0, e_b - ef), 2))
        return out[0], out[1]
    except Exception:
        return float("nan"), float("nan")


def min_dist_to_landmarks(atoms: List[Dict[str, Any]], lm_dict: Dict[str, List[float]], lm_keys: List[str], atype_filter: Optional[set] = None) -> float:
    pts = [a["xyz"] for a in atoms if not a["atype"].startswith("H") and (atype_filter is None or a["atype"] in atype_filter)]
    if not pts:
        pts = [a["xyz"] for a in atoms if not a["atype"].startswith("H")]
    ref_pts = [np.array(lm_dict[k], dtype=float) for k in lm_keys if k in lm_dict]
    if not pts or not ref_pts:
        return float("nan")
    p_arr = np.array(pts)
    r_arr = np.array(ref_pts)
    return round(float(np.min(np.linalg.norm(p_arr[:, None, :] - r_arr[None, :, :], axis=-1))), 2)


def analyze_pose_contacts(family: str, atoms: List[Dict[str, Any]], lm: Dict[str, List[float]]) -> Dict[str, Any]:
    polar = {"OA", "NA", "N", "O"}
    oxy = {"OA", "O"}
    nit = {"NA", "N"}
    if family == "CysLT1R":
        d_arg79 = min_dist_to_landmarks(atoms, lm, ["A_Arg79_NH1", "A_Arg79_NH2"], polar)
        d_arg253 = min_dist_to_landmarks(atoms, lm, ["A_Arg253_NH1", "A_Arg253_NH2"], polar)
        d_tyr = min_dist_to_landmarks(atoms, lm, ["A_Tyr104_OH", "A_Tyr249_OH"], polar)
        d_primary = min(d_arg79, d_arg253)
        return {"primary_name": "Arg79/253", "primary_dist_A": d_primary, "secondary_name": "Tyr104/249", "secondary_dist_A": d_tyr, "key_lock": (d_primary <= 4.2) or (d_tyr <= 3.5)}
    if family == "DHFR":
        d_glu30 = min_dist_to_landmarks(atoms, lm, ["A_Glu30_OE1", "A_Glu30_OE2"], nit)
        d_arg70 = min_dist_to_landmarks(atoms, lm, ["A_Arg70_NH1", "A_Arg70_NH2"], oxy)
        return {"primary_name": "Glu30", "primary_dist_A": d_glu30, "secondary_name": "Arg70", "secondary_dist_A": d_arg70, "key_lock": (d_glu30 <= 3.8) and (d_arg70 <= 4.2)}
    if family == "TYMS":
        d_asp218 = min_dist_to_landmarks(atoms, lm, ["A_Asp218_OD1", "A_Asp218_OD2"], polar)
        d_basic = min_dist_to_landmarks(atoms, lm, ["A_Lys77_NZ", "A_Arg78_NH1"], oxy)
        return {"primary_name": "Asp218", "primary_dist_A": d_asp218, "secondary_name": "Lys77/Arg78", "secondary_dist_A": d_basic, "key_lock": d_asp218 <= 3.8}
    if family == "PDE4D":
        d_gln = min_dist_to_landmarks(atoms, lm, ["A_Gln369_NE2", "A_Gln369_OE1"], polar)
        d_phe = min_dist_to_landmarks(atoms, lm, ["A_Phe372_CZ"], None)
        return {"primary_name": "Gln369", "primary_dist_A": d_gln, "secondary_name": "Phe372", "secondary_dist_A": d_phe, "key_lock": d_gln <= 3.8}
    if family == "TLR8_Antag":
        d_gly = min_dist_to_landmarks(atoms, lm, ["B_Gly351_O", "A_Val520_N"], polar)
        d_phe = min_dist_to_landmarks(atoms, lm, ["B_Phe405_CZ", "A_Phe495_CZ"], None)
        return {"primary_name": "Gly351/Val520", "primary_dist_A": d_gly, "secondary_name": "Phe405/495", "secondary_dist_A": d_phe, "key_lock": d_gly <= 3.8}
    if family == "TLR8_Imid":
        d_asp = min_dist_to_landmarks(atoms, lm, ["A_Asp543_OD1", "A_Asp543_OD2"], nit)
        d_thr = min_dist_to_landmarks(atoms, lm, ["A_Thr574_OG1"], polar)
        return {"primary_name": "Asp543", "primary_dist_A": d_asp, "secondary_name": "Thr574", "secondary_dist_A": d_thr, "key_lock": d_asp <= 3.8}
    if family == "TLR7":
        d_asp = min_dist_to_landmarks(atoms, lm, ["A_Asp555_OD1", "A_Asp555_OD2"], nit)
        d_thr = min_dist_to_landmarks(atoms, lm, ["A_Thr586_OG1"], polar)
        return {"primary_name": "Asp555", "primary_dist_A": d_asp, "secondary_name": "Thr586", "secondary_dist_A": d_thr, "key_lock": d_asp <= 3.8}
    if family == "cGAS":
        d_tyr = min_dist_to_landmarks(atoms, lm, ["A_Tyr436_OH", "A_Ser434_OG", "A_Asn482_OD1"], polar)
        d_arg = min_dist_to_landmarks(atoms, lm, ["A_Arg376_NH1", "A_Arg376_NH2"], polar)
        return {"primary_name": "Tyr436/Ser434", "primary_dist_A": d_tyr, "secondary_name": "Arg376", "secondary_dist_A": d_arg, "key_lock": d_tyr <= 3.8}
    if family == "hERG":
        y652_keys = [f"{ch}_Res652_{an}" for ch in ("A", "B", "C", "D") for an in ("OH", "CG")]
        s624_keys = [f"{ch}_Res624_OG" for ch in ("A", "B", "C", "D")]
        d_y652_n = min_dist_to_landmarks(atoms, lm, y652_keys, nit)
        d_y652_any = min_dist_to_landmarks(atoms, lm, y652_keys, None)
        d_s624 = min_dist_to_landmarks(atoms, lm, s624_keys, None)
        return {"primary_name": "Tyr652_N", "primary_dist_A": d_y652_n, "secondary_name": "Ser624_Pore", "secondary_dist_A": d_s624, "key_lock": d_y652_any <= 4.5}
    d_asp = min_dist_to_landmarks(atoms, lm, ["A_Asp107_OD1", "A_Asp107_OD2"], nit)
    d_lys = min_dist_to_landmarks(atoms, lm, ["A_Lys191_NZ"], oxy)
    return {"primary_name": "Asp107", "primary_dist_A": d_asp, "secondary_name": "Lys191", "secondary_dist_A": d_lys, "key_lock": d_asp <= 3.8}


def run_vina_batch_group(group: Dict[str, Any], cpu_per_job: int) -> List[Dict[str, Any]]:
    """Run all missing ligands for a single (target_key, seed, max_evals) in ONE Vina --batch call
    so receptor affinity grid maps are computed ONLY ONCE per (receptor, seed)!"""
    todo = [t for t in group["tasks"] if not (Path(t["out_pdbqt"]).exists() and Path(t["out_pdbqt"]).stat().st_size >= 100)]
    if todo:
        with tempfile.TemporaryDirectory(prefix="vina_batch_") as tmpd:
            cmd = [
                "nice", "-n", "19", VINA_BIN,
                "--receptor", group["receptor_pdbqt"],
                "--center_x", str(group["center"][0]),
                "--center_y", str(group["center"][1]),
                "--center_z", str(group["center"][2]),
                "--size_x", str(group["box_size"]),
                "--size_y", str(group["box_size"]),
                "--size_z", str(group["box_size"]),
                "--exhaustiveness", str(group["exhaustiveness"]),
                "--num_modes", "9",
                "--energy_range", "4",
                "--seed", str(group["seed"]),
                "--cpu", str(cpu_per_job),
                "--dir", tmpd,
            ]
            if group["max_evals"] > 0:
                cmd.extend(["--max_evals", str(group["max_evals"])])
            for t in todo:
                cmd.extend(["--batch", t["ligand_pdbqt"]])
            subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
            # Move outputs from tmpd (<stem>_out.pdbqt) to canonical out_pdbqt paths
            for t in todo:
                stem = Path(t["ligand_pdbqt"]).stem
                produced = Path(tmpd) / f"{stem}_out.pdbqt"
                assert produced.exists(), f"Missing Vina batch output {produced}"
                shutil.move(str(produced), t["out_pdbqt"])

    results = []
    for t in group["tasks"]:
        modes = parse_pdbqt_modes(Path(t["out_pdbqt"]))
        m1 = modes[0]
        contacts = analyze_pose_contacts(t["family"], m1["atoms"], t["landmarks"])
        results.append({
            "target_key": t["target_key"], "family": t["family"],
            "compound_id": t["compound_id"], "state": t["state"],
            "full_id": t["full_id"], "seed": t["seed"],
            "vina_kcal_mol": float(m1["score"]), "n_modes": len(modes),
            "primary_contact_name": contacts["primary_name"],
            "primary_dist_A": contacts["primary_dist_A"],
            "secondary_contact_name": contacts["secondary_name"],
            "secondary_dist_A": contacts["secondary_dist_A"],
            "key_lock": bool(contacts["key_lock"]),
            "out_pdbqt": t["out_pdbqt"],
        })
    return results


def cohens_d(a: np.ndarray, b: np.ndarray) -> float:
    sa, sb = np.var(a, ddof=1), np.var(b, ddof=1)
    sp = math.sqrt((sa + sb) / 2.0)
    if sp < 1e-12:
        return 0.0 if abs(np.mean(a) - np.mean(b)) < 1e-12 else float(np.sign(np.mean(a) - np.mean(b)) * 999.0)
    return float((np.mean(a) - np.mean(b)) / sp)


def write_complex_pdb(receptor_pdb: Path, crystal_pdb: Path, ligand_entries: List[Tuple[str, str, Path]], out_pdb: Path) -> None:
    lines = [ln for ln in receptor_pdb.read_text().splitlines() if not ln.startswith("END")]
    lines.append("TER")
    for ln in crystal_pdb.read_text().splitlines():
        if ln.startswith("HETATM"):
            lines.append(ln)
    lines.append("TER")
    chains = ["L", "M", "N", "O", "P", "Q"]
    for idx, (res3, label, pdbqt_p) in enumerate(ligand_entries):
        if not pdbqt_p.exists():
            continue
        ch = chains[idx % len(chains)]
        rnum = 901 + idx
        modes = parse_pdbqt_modes(pdbqt_p)
        if not modes:
            continue
        lines.append(f"REMARK   LIGAND {ch}:{res3} = {label} (Mode 1, Vina {modes[0]['score']:.3f} kcal/mol)")
        anum = 1
        for a in modes[0]["atoms"]:
            if a["atype"].startswith("H"):
                continue
            at_up = a["atype"].upper()
            el_map = {"CL": "Cl", "BR": "Br", "ZN": "Zn", "MG": "Mg", "A": "C"}
            el = el_map.get(at_up, a["atype"][0].upper())
            x, y, z = a["xyz"]
            lines.append(f"HETATM{anum:5d} {a['name']:<4s} {res3:<3s} {ch:1s}{rnum:4d}    {x:8.3f}{y:8.3f}{z:8.3f}  1.00 20.00          {el:>2s}")
            anum += 1
        lines.append("TER")
    lines.append("END")
    out_pdb.write_text("\n".join(lines) + "\n")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--cpu", type=int, default=1)
    ap.add_argument("--exhaustiveness", type=int, default=8)
    args = ap.parse_args()

    pockets = json.loads((REC_DIR / "wave6_pockets.json").read_text())
    ligs = json.loads((LIG_DIR / "wave6_ligands_manifest.json").read_text())
    lig_by_id = {x["id"]: x for x in ligs}

    # Explicit, curated 124-pair matrix across ALL 14 structures & ALL 50 PAINS-clean ligands (0 series downsampling)
    allowed_pairs: List[Tuple[str, str, str]] = [
        # 1. CysLT1R (6RZ5 XFEL primary = all 9; 6RZ4 Pranlukast = 6 core)
        *[("CysLT1R_6RZ5", c, "L-") for c in [
            "Pranlukast", "Zafirlukast", "Montelukast", "Montelukast_MOD1_Dechlor", "Montelukast_M5_PolarPy",
            "Montelukast_M6_AirwayPolar", "Montelukast_M6_MonoPyrim_Oxet", "Montelukast_M6_Pyrim_CycProp", "Montelukast_M6_AzaQuin_Oxet",
        ]],
        *[("CysLT1R_6RZ4", c, "L-") for c in [
            "Pranlukast", "Zafirlukast", "Montelukast", "Montelukast_M5_PolarPy", "Montelukast_M6_AirwayPolar", "Montelukast_M6_AzaQuin_Oxet",
        ]],
        # 2. DHFR 1U72 (11 pairs: MTX/MOD1 N1H+ & L2-/L-, Glu2/3/5, PMX/MOD1/Glu3, Pralatrexate)
        ("DHFR_1U72", "Methotrexate", "L1-_N1H"), ("DHFR_1U72", "Methotrexate", "L2-"),
        ("DHFR_1U72", "MTX_MOD1_MonoMe", "L0_N1H"), ("DHFR_1U72", "MTX_MOD1_MonoMe", "L-"),
        ("DHFR_1U72", "MTX_Glu2", "L3-"), ("DHFR_1U72", "MTX_Glu3", "L4-"), ("DHFR_1U72", "MTX_Glu5", "L6-"),
        ("DHFR_1U72", "Pemetrexed", "L2-"), ("DHFR_1U72", "PMX_MOD1_MonoMe", "L-"),
        ("DHFR_1U72", "PMX_Glu3", "L4-"), ("DHFR_1U72", "Pralatrexate", "L2-"),
        # 3. TYMS 1JU6 (Pemetrexed crystal = 8 pairs) & TYMS 5X66 (1.99 A MTX crystal = 6 pairs)
        ("TYMS_1JU6", "Pemetrexed", "L2-"), ("TYMS_1JU6", "PMX_MOD1_MonoMe", "L-"),
        ("TYMS_1JU6", "PMX_Glu3", "L4-"), ("TYMS_1JU6", "PMX_Glu5", "L6-"),
        ("TYMS_1JU6", "Methotrexate", "L2-"), ("TYMS_1JU6", "MTX_MOD1_MonoMe", "L-"),
        ("TYMS_1JU6", "MTX_Glu3", "L4-"), ("TYMS_1JU6", "Pralatrexate", "L2-"),
        ("TYMS_5X66", "Methotrexate", "L2-"), ("TYMS_5X66", "MTX_MOD1_MonoMe", "L-"),
        ("TYMS_5X66", "MTX_Glu3", "L4-"), ("TYMS_5X66", "Pemetrexed", "L2-"),
        ("TYMS_5X66", "PMX_Glu3", "L4-"), ("TYMS_5X66", "Pralatrexate", "L2-"),
        # 4. PDE4D (1XOQ = all 8; 7CBQ = 5 core)
        *[("PDE4D_1XOQ", c, s) for c, s in [
            ("Roflumilast", "L0"), ("Roflumilast_MOD5_PyrCH2", "L-"), ("Roflumilast_M4_ExitCOOH", "L-"),
            ("Apremilast", "L0"), ("Apremilast_M4_cMod", "L-"), ("Apremilast_M4_PhthalCOOH", "L-"),
            ("Theophylline", "L0"), ("Pentoxifylline", "L0"),
        ]],
        *[("PDE4D_7CBQ", c, s) for c, s in [
            ("Apremilast", "L0"), ("Apremilast_M4_cMod", "L-"), ("Apremilast_M4_PhthalCOOH", "L-"),
            ("Roflumilast", "L0"), ("Roflumilast_M4_ExitCOOH", "L-"),
        ]],
        # 5. Innate Lupus Targets (TLR8 5WYZ resting antag, cGAS 6MJW, TLR7 5ZSF, TLR8 3W3J)
        *[("TLR8_5WYZ", c, s) for c, s in [
            ("CU_CPT9b_7VF", "L0"), ("Hydroxychloroquine", "L2+"), ("Chloroquine", "L2+"),
            ("HCQ_M7_Morph", "L1q+"), ("HCQ_M5_CF3", "L1q+"),
            ("HCQ_M7_3F_Morph", "L0"), ("HCQ_M5_3F_Quin", "L0"),
            ("HCQ_M7_3F_Morph3One", "L0"), ("HCQ_M6_3F_33diFPip", "L0"),
        ]],
        *[("cGAS_6MJW", c, s) for c, s in [
            ("G150_JUJ", "L0"), ("Hydroxychloroquine", "L2+"), ("Chloroquine", "L2+"),
            ("HCQ_M7_Morph", "L1q+"), ("HCQ_M5_CF3", "L1q+"),
            ("HCQ_M7_3F_Morph", "L0"), ("HCQ_M5_3F_Quin", "L0"),
            ("HCQ_M7_3F_Morph3One", "L0"), ("HCQ_M6_3F_33diFPip", "L0"),
        ]],
        *[("TLR7_5ZSF", c, s) for c, s in [
            ("Imiquimod_6T0", "L+"), ("Hydroxychloroquine", "L2+"), ("Chloroquine", "L2+"),
            ("HCQ_M7_Morph", "L1q+"), ("HCQ_M5_CF3", "L1q+"),
            ("HCQ_M7_3F_Morph", "L1q+"), ("HCQ_M7_3F_Morph", "L0"),
            ("HCQ_M5_3F_Quin", "L1q+"), ("HCQ_M5_3F_Quin", "L0"),
            ("HCQ_M7_3F_Morph3One", "L1q+"), ("HCQ_M7_3F_Morph3One", "L0"),
            ("HCQ_M6_3F_33diFPip", "L1q+"),
        ]],
        *[("TLR8_3W3J", c, s) for c, s in [
            ("CL097_C09", "L+"), ("Hydroxychloroquine", "L2+"), ("HCQ_M5_CF3", "L1q+"),
            ("HCQ_M7_3F_Morph", "L1q+"), ("HCQ_M5_3F_Quin", "L1q+"),
            ("HCQ_M7_3F_Morph3One", "L1q+"), ("HCQ_M7_3F_Morph3One", "L0"),
            ("HCQ_M6_3F_33diFPip", "L1q+"),
        ]],
        # 6. hERG 8ZYP Counter-Screen (all 17: E-4031, Astemizole, 8 HCQ ladder at pH 7.4, 7 H1R mirror)
        *[("hERG_8ZYP", c, s) for c, s in [
            ("E4031_A1L2J", "L+"), ("Astemizole", "L+"),
            ("Hydroxychloroquine", "L2+"), ("Chloroquine", "L2+"),
            ("HCQ_M7_Morph", "L1q+"), ("HCQ_M5_CF3", "L1q+"),
            ("HCQ_M7_3F_Morph", "L0"), ("HCQ_M5_3F_Quin", "L0"),
            ("HCQ_M7_3F_Morph3One", "L0"), ("HCQ_M6_3F_33diFPip", "L0"),
            ("Azelastine", "L+"), ("Diphenhydramine", "L+"), ("Ketotifen", "L+"),
            ("Cetirizine", "Zwitt"), ("Fexofenadine", "Zwitt"),
            ("Carebastine", "Zwitt"), ("Azelastine_Zwitt_COOH", "Zwitt"),
        ]],
        # 7. H1R (8X64 Lys191 resolved = all 9; 3RZE Doxepin = 7 core)
        *[("H1R_8X64", c, s) for c, s in [
            ("Desloratadine_Y5R", "L+"), ("Doxepin_5EH", "L+"),
            ("Azelastine", "L+"), ("Diphenhydramine", "L+"), ("Ketotifen", "L+"),
            ("Cetirizine", "Zwitt"), ("Fexofenadine", "Zwitt"),
            ("Carebastine", "Zwitt"), ("Azelastine_Zwitt_COOH", "Zwitt"),
        ]],
        *[("H1R_3RZE", c, s) for c, s in [
            ("Doxepin_5EH", "L+"), ("Azelastine", "L+"), ("Diphenhydramine", "L+"),
            ("Cetirizine", "Zwitt"), ("Fexofenadine", "Zwitt"),
            ("Carebastine", "Zwitt"), ("Azelastine_Zwitt_COOH", "Zwitt"),
        ]],
    ]

    # Group tasks into Vina --batch calls by (target_key, seed, max_evals)
    groups: Dict[Tuple[str, int, int], Dict[str, Any]] = {}
    total_runs = 0
    for tkey, cid, st_name in allowed_pairs:
        pk = pockets[tkey]
        lig = lig_by_id[cid]
        st_info = lig["microstates"][st_name]
        # Ultra-flexible polyglutamates (RotBonds >= 14) get --max_evals 150000 (1.2M evals/seed); all drugs default (0)
        max_ev = 150000 if int(lig["RotBonds"]) >= 14 else 0
        for seed in SEEDS:
            total_runs += 1
            gk = (tkey, seed, max_ev)
            if gk not in groups:
                groups[gk] = {
                    "target_key": tkey, "seed": seed, "max_evals": max_ev,
                    "receptor_pdbqt": pk["receptor_pdbqt"],
                    "center": pk["center"], "box_size": pk["box_size"],
                    "exhaustiveness": args.exhaustiveness,
                    "tasks": [],
                }
            groups[gk]["tasks"].append({
                "target_key": tkey, "family": pk["family"],
                "compound_id": cid, "state": st_name, "full_id": st_info["full_id"],
                "ligand_pdbqt": st_info["pdbqt"], "landmarks": pk["landmarks"],
                "seed": seed,
                "out_pdbqt": str(POSE_DIR / f"{tkey}__{cid}__{st_name}__s{seed}.pdbqt"),
            })

    t0 = time.time()
    group_list = list(groups.values())
    already_done = sum(1 for g in group_list for t in g["tasks"] if Path(t["out_pdbqt"]).exists() and Path(t["out_pdbqt"]).stat().st_size >= 100)
    print(f"Launching Wave 6 n=5 Vina --batch Pareto Audit: {len(allowed_pairs)} pairs x 5 seeds = {total_runs} runs ({already_done} cached, {len(group_list)} grid-reused batch groups; workers={args.workers}, cpu={args.cpu}, nice=19)", flush=True)

    raw_rows: List[Dict[str, Any]] = []
    done_runs = 0
    with ThreadPoolExecutor(max_workers=args.workers) as ex:
        futs = [ex.submit(run_vina_batch_group, g, args.cpu) for g in group_list]
        for fut in as_completed(futs):
            res_list = fut.result()
            raw_rows.extend(res_list)
            done_runs += len(res_list)
            el = time.time() - t0
            print(f"  Batch done: {done_runs}/{total_runs} runs ({100.0*done_runs/total_runs:.1f}%) | elapsed {el/60:.1f} min", flush=True)

    df_raw = pd.DataFrame(raw_rows).sort_values(["target_key", "compound_id", "state", "seed"]).reset_index(drop=True)
    df_raw.to_csv(RES_DIR / "wave6_vina_n5_per_seed.csv", index=False)

    print("\nComputing matched-state aqueous (eps=80) vs vacuum (eps=1) MMFF94s free-conformer minima...", flush=True)
    free_cache: Dict[str, Tuple[float, float]] = {}
    used_fids = set(df_raw["full_id"].unique())
    for lig in ligs:
        for st_name, st_info in lig["microstates"].items():
            fid = st_info["full_id"]
            if fid in used_fids and fid not in free_cache:
                free_cache[fid] = compute_free_min_energies(Path(st_info["sdf"]), n_confs=25)

    print("Validating 14/14 experimental crystal redocking RMSDs & crystal strains...", flush=True)
    crys_map = {
        "CysLT1R_6RZ4": ("Pranlukast", "L-"),
        "CysLT1R_6RZ5": ("Zafirlukast", "L-"),
        "DHFR_1U72":    ("Methotrexate", "L1-_N1H"),
        "TYMS_1JU6":    ("Pemetrexed", "L2-"),
        "TYMS_5X66":    ("Methotrexate", "L2-"),
        "PDE4D_1XOQ":   ("Roflumilast", "L0"),
        "PDE4D_7CBQ":   ("Apremilast", "L0"),
        "TLR8_5WYZ":    ("CU_CPT9b_7VF", "L0"),
        "TLR8_3W3J":    ("CL097_C09", "L+"),
        "TLR7_5ZSF":    ("Imiquimod_6T0", "L+"),
        "cGAS_6MJW":    ("G150_JUJ", "L0"),
        "hERG_8ZYP":    ("E4031_A1L2J", "L+"),
        "H1R_3RZE":     ("Doxepin_5EH", "L+"),
        "H1R_8X64":     ("Desloratadine_Y5R", "L+"),
    }
    redock_report: Dict[str, Any] = {}
    for tkey, (cid, st_name) in crys_map.items():
        pk = pockets[tkey]
        st_info = lig_by_id[cid]["microstates"][st_name]
        sub = df_raw[(df_raw["target_key"] == tkey) & (df_raw["compound_id"] == cid) & (df_raw["state"] == st_name)]
        s101_p = Path(sub[sub["seed"] == 101].iloc[0]["out_pdbqt"])
        m1_r, best_r, best_m = calc_crystal_rmsd(Path(pk["crystal_pdb"]), lig_by_id[cid]["neutral_smiles"], s101_p)
        seed_m1s = [calc_crystal_rmsd(Path(pk["crystal_pdb"]), lig_by_id[cid]["neutral_smiles"], Path(rr["out_pdbqt"]))[0] for _, rr in sub.iterrows()]
        ef_aq, ef_vac = free_cache[st_info["full_id"]]
        c_str_aq, c_str_vac = compute_crystal_strain(Path(pk["crystal_pdb"]), st_info["smiles_ion"], ef_aq, ef_vac)
        redock_report[tkey] = {
            "pdb_id": pk["pdb_id"], "family": pk["family"], "resolution_A": pk["resolution_A"],
            "crystal_ligand": pk["crystal_ligand"], "compound_id": cid, "state": st_name,
            "seed101_mode1_rmsd_A": m1_r, "seed101_best_rmsd_A": best_r, "seed101_best_mode": best_m,
            "n5_mode1_rmsd_mean_A": round(float(np.mean(seed_m1s)), 3),
            "n5_mode1_rmsd_min_A": round(float(np.min(seed_m1s)), 3),
            "vina_mean_kcal_mol": round(float(sub["vina_kcal_mol"].mean()), 3),
            "crystal_strain_vac_kcal_mol": c_str_vac,
            "crystal_strain_aq80_kcal_mol": c_str_aq,
        }
        print(f"  {tkey:14s} ({cid:18s}): M1_RMSD={m1_r:.3f} A (best={best_r:.3f} A M{best_m}, min_n5={min(seed_m1s):.3f} A) | Vina={sub['vina_kcal_mol'].mean():.2f} | CrysStrain vac={c_str_vac} -> aq80={c_str_aq}")
    (RES_DIR / "wave6_crystal_redocking_validation.json").write_text(json.dumps(redock_report, indent=2))

    # Aggregate Master Table
    master_rows: List[Dict[str, Any]] = []
    for (tkey, cid, st_name), grp in df_raw.groupby(["target_key", "compound_id", "state"], sort=True):
        lig = lig_by_id[cid]
        pk = pockets[tkey]
        st_info = lig["microstates"][st_name]
        fid = st_info["full_id"]
        scores = grp["vina_kcal_mol"].to_numpy(dtype=float)
        best_row = grp.loc[grp["vina_kcal_mol"].idxmin()]
        ef_aq, ef_vac = free_cache[fid]
        str_aq, str_vac = compute_bound_strain(Path(best_row["out_pdbqt"]), st_info["smiles_ion"], ef_aq, ef_vac)

        herg_catpi_flag = ""
        if pk["family"] == "hERG":
            q74 = float(lig["Q_pH74"])
            d_y652 = float(grp["primary_dist_A"].mean())
            if q74 >= 0.80 and d_y652 <= 5.5:
                herg_catpi_flag = "HIGH_CATION_PI_RISK"
            elif q74 >= 0.50 and d_y652 <= 5.5:
                herg_catpi_flag = "MODERATE_CATION_PI"
            elif lig["ion_mode"] == "zwitterion":
                herg_catpi_flag = "ZWITTERION_ESCAPED"
            else:
                herg_catpi_flag = "LOW_NEUTRAL_AT_PH74"

        master_rows.append({
            "target_key": tkey, "pdb_id": pk["pdb_id"], "target_family": pk["family"],
            "compound_id": cid, "drug_family": lig["family"], "role": lig["role"],
            "state": st_name, "formal_charge": st_info["formal_charge"],
            "n_seeds": int(len(scores)),
            "vina_mean_kcal_mol": round(float(np.mean(scores)), 3),
            "vina_sd_kcal_mol": round(float(np.std(scores, ddof=1)), 3),
            "vina_best_kcal_mol": round(float(np.min(scores)), 3),
            "primary_contact_name": best_row["primary_contact_name"],
            "primary_dist_mean_A": round(float(grp["primary_dist_A"].mean()), 2),
            "secondary_contact_name": best_row["secondary_contact_name"],
            "secondary_dist_mean_A": round(float(grp["secondary_dist_A"].mean()), 2),
            "lock_count_of_5": int(grp["key_lock"].sum()),
            "strain_aq80_kcal_mol": str_aq, "strain_vac_kcal_mol": str_vac,
            "hERG_CationPi_Risk": herg_catpi_flag,
            "MW": lig["MW"], "cLogP": lig["cLogP"], "TPSA": lig["TPSA"],
            "AromRings": lig["AromRings"], "RotBonds": lig["RotBonds"],
            "Fsp3": lig["Fsp3"], "QED": lig["QED"], "PAINS": lig["PAINS"],
            "ion_mode": lig["ion_mode"], "pka1": lig["pka1"], "pka2": lig["pka2"],
            "Q_pH74": lig["Q_pH74"], "Q_pH64": lig["Q_pH64"], "Q_Lyso_pH48": lig["Q_Lyso_pH48"],
            "K_lyso_HH_RPE46": lig["K_lyso_HH_RPE46"], "Kp_Lyso_RPE46_Total": lig["Kp_Lyso_RPE46_Total"],
            "Retinal_t50_days": lig["Retinal_t50_days"], "Kp_SRRM2_Speckle_6B": lig["Kp_SRRM2_Speckle_6B"],
            "BBB_Permeation_Score": lig["BBB_Permeation_Score"],
            "Effective_CNS_Trap_Index": lig["Effective_CNS_Trap_Index"],
            "Airway_to_CNS_Safety_Index": lig["Airway_to_CNS_Safety_Index"],
            "MD_Kp_SRRM2_WT": lig["MD_Kp_SRRM2_WT"], "MD_Kp_SRRM2_CLK11pST": lig["MD_Kp_SRRM2_CLK11pST"],
            "MD_Kp_NPM1_WT": lig["MD_Kp_NPM1_WT"], "MD_Kp_LAT6pY_LCP2": lig["MD_Kp_LAT6pY_LCP2"],
            "MD_Kp_NR3C1_8pS": lig["MD_Kp_NR3C1_8pS"], "MD_Kp_MAVS_Human": lig["MD_Kp_MAVS_Human"],
        })

    df_master = pd.DataFrame(master_rows)
    df_master.to_csv(RES_DIR / "wave6_docking_pareto_master.csv", index=False)

    comparisons = [
        ("CysLT1R_6RZ4", "Montelukast_M6_AirwayPolar", "L-", "Montelukast", "L-", "M6_AirwayPolar vs Montelukast (6RZ4)"),
        ("CysLT1R_6RZ5", "Montelukast_M6_AirwayPolar", "L-", "Montelukast", "L-", "M6_AirwayPolar vs Montelukast (6RZ5)"),
        ("CysLT1R_6RZ4", "Montelukast_M5_PolarPy", "L-", "Montelukast", "L-", "M5_PolarPy vs Montelukast (6RZ4)"),
        ("CysLT1R_6RZ5", "Montelukast_M5_PolarPy", "L-", "Montelukast", "L-", "M5_PolarPy vs Montelukast (6RZ5)"),
        ("CysLT1R_6RZ5", "Montelukast_M6_MonoPyrim_Oxet", "L-", "Montelukast", "L-", "M6_MonoPyrim_Oxet vs Montelukast (6RZ5)"),
        ("CysLT1R_6RZ4", "Montelukast_M6_AzaQuin_Oxet", "L-", "Montelukast", "L-", "M6_AzaQuin_Oxet vs Montelukast (6RZ4)"),
        ("CysLT1R_6RZ5", "Montelukast_M6_AzaQuin_Oxet", "L-", "Montelukast", "L-", "M6_AzaQuin_Oxet vs Montelukast (6RZ5)"),
        ("CysLT1R_6RZ5", "Montelukast_M6_Pyrim_CycProp", "L-", "Montelukast", "L-", "M6_Pyrim_CycProp vs Montelukast (6RZ5)"),
        ("DHFR_1U72", "MTX_MOD1_MonoMe", "L0_N1H", "Methotrexate", "L1-_N1H", "MTX_MOD1_MonoMe vs MTX (DHFR 1U72 N1H+)"),
        ("DHFR_1U72", "MTX_Glu3", "L4-", "Methotrexate", "L2-", "MTX_Glu3 vs MTX_Glu1 (DHFR 1U72)"),
        ("DHFR_1U72", "MTX_Glu5", "L6-", "Methotrexate", "L2-", "MTX_Glu5 vs MTX_Glu1 (DHFR 1U72)"),
        ("TYMS_1JU6", "PMX_MOD1_MonoMe", "L-", "Pemetrexed", "L2-", "PMX_MOD1_MonoMe vs PMX_Glu1 (TYMS 1JU6)"),
        ("TYMS_1JU6", "PMX_Glu3", "L4-", "Pemetrexed", "L2-", "PMX_Glu3 vs PMX_Glu1 (TYMS 1JU6)"),
        ("TYMS_1JU6", "PMX_Glu5", "L6-", "Pemetrexed", "L2-", "PMX_Glu5 vs PMX_Glu1 (TYMS 1JU6)"),
        ("TYMS_5X66", "MTX_Glu3", "L4-", "Methotrexate", "L2-", "MTX_Glu3 vs MTX_Glu1 (TYMS 5X66)"),
        ("TYMS_5X66", "MTX_MOD1_MonoMe", "L-", "Methotrexate", "L2-", "MTX_MOD1_MonoMe vs MTX_Glu1 (TYMS 5X66)"),
        ("PDE4D_1XOQ", "Roflumilast_MOD5_PyrCH2", "L-", "Roflumilast", "L0", "Roflumilast_MOD5_PyrCH2 vs Roflumilast (1XOQ)"),
        ("PDE4D_1XOQ", "Roflumilast_M4_ExitCOOH", "L-", "Roflumilast", "L0", "Roflumilast_M4_ExitCOOH vs Roflumilast (1XOQ)"),
        ("PDE4D_7CBQ", "Apremilast_M4_cMod", "L-", "Apremilast", "L0", "Apremilast_M4_cMod vs Apremilast (7CBQ)"),
        ("PDE4D_7CBQ", "Apremilast_M4_PhthalCOOH", "L-", "Apremilast", "L0", "Apremilast_M4_PhthalCOOH vs Apremilast (7CBQ)"),
        ("TLR8_5WYZ", "HCQ_M5_3F_Quin", "L0", "Hydroxychloroquine", "L2+", "HCQ_M5_3F_Quin(L0) vs HCQ(L2+) (TLR8 5WYZ)"),
        ("TLR8_5WYZ", "HCQ_M7_3F_Morph", "L0", "Hydroxychloroquine", "L2+", "HCQ_M7_3F_Morph(L0) vs HCQ(L2+) (TLR8 5WYZ)"),
        ("TLR8_5WYZ", "HCQ_M7_3F_Morph3One", "L0", "Hydroxychloroquine", "L2+", "HCQ_M7_3F_Morph3One(L0) vs HCQ(L2+) (TLR8 5WYZ)"),
        ("TLR7_5ZSF", "HCQ_M5_3F_Quin", "L1q+", "Hydroxychloroquine", "L2+", "HCQ_M5_3F_Quin(pH5.5 L1q+) vs HCQ(L2+) (TLR7 5ZSF)"),
        ("TLR7_5ZSF", "HCQ_M7_3F_Morph", "L1q+", "Hydroxychloroquine", "L2+", "HCQ_M7_3F_Morph(pH5.5 L1q+) vs HCQ(L2+) (TLR7 5ZSF)"),
        ("TLR7_5ZSF", "HCQ_M7_3F_Morph3One", "L1q+", "Hydroxychloroquine", "L2+", "HCQ_M7_3F_Morph3One(pH5.5 L1q+) vs HCQ(L2+) (TLR7 5ZSF)"),
        ("TLR7_5ZSF", "HCQ_M7_3F_Morph3One", "L1q+", "HCQ_M7_3F_Morph3One", "L0", "HCQ_M7_3F_Morph3One pH5.5 L1q+ vs L0 (TLR7 5ZSF)"),
        ("TLR8_3W3J", "HCQ_M7_3F_Morph3One", "L1q+", "Hydroxychloroquine", "L2+", "HCQ_M7_3F_Morph3One(L1q+) vs HCQ(L2+) (TLR8 3W3J)"),
        ("cGAS_6MJW", "HCQ_M5_3F_Quin", "L0", "Hydroxychloroquine", "L2+", "HCQ_M5_3F_Quin(L0) vs HCQ(L2+) (cGAS 6MJW)"),
        ("cGAS_6MJW", "HCQ_M7_3F_Morph", "L0", "Hydroxychloroquine", "L2+", "HCQ_M7_3F_Morph(L0) vs HCQ(L2+) (cGAS 6MJW)"),
        ("cGAS_6MJW", "HCQ_M7_3F_Morph3One", "L0", "Hydroxychloroquine", "L2+", "HCQ_M7_3F_Morph3One(L0) vs HCQ(L2+) (cGAS 6MJW)"),
        ("hERG_8ZYP", "HCQ_M5_3F_Quin", "L0", "Hydroxychloroquine", "L2+", "HCQ_M5_3F_Quin(pH7.4 L0) vs HCQ(L2+) (hERG 8ZYP)"),
        ("hERG_8ZYP", "HCQ_M7_3F_Morph3One", "L0", "Hydroxychloroquine", "L2+", "HCQ_M7_3F_Morph3One(pH7.4 L0) vs HCQ(L2+) (hERG 8ZYP)"),
        ("hERG_8ZYP", "HCQ_M7_3F_Morph", "L0", "Hydroxychloroquine", "L2+", "HCQ_M7_3F_Morph(pH7.4 L0) vs HCQ(L2+) (hERG 8ZYP)"),
        ("H1R_8X64", "Cetirizine", "Zwitt", "Azelastine", "L+", "Cetirizine(Zwitt) vs Azelastine(L+) (H1R 8X64)"),
        ("H1R_8X64", "Carebastine", "Zwitt", "Azelastine", "L+", "Carebastine(Zwitt) vs Azelastine(L+) (H1R 8X64)"),
        ("H1R_8X64", "Fexofenadine", "Zwitt", "Azelastine", "L+", "Fexofenadine(Zwitt) vs Azelastine(L+) (H1R 8X64)"),
        ("H1R_8X64", "Azelastine_Zwitt_COOH", "Zwitt", "Azelastine", "L+", "Azelastine_Zwitt_COOH vs Azelastine (H1R 8X64)"),
        ("H1R_3RZE", "Carebastine", "Zwitt", "Azelastine", "L+", "Carebastine(Zwitt) vs Azelastine(L+) (H1R 3RZE)"),
        ("H1R_3RZE", "Azelastine_Zwitt_COOH", "Zwitt", "Azelastine", "L+", "Azelastine_Zwitt_COOH vs Azelastine (H1R 3RZE)"),
    ]

    ht_rows: List[Dict[str, Any]] = []
    for tkey, ca, sa, cb, sb, lbl in comparisons:
        a = df_raw[(df_raw["target_key"] == tkey) & (df_raw["compound_id"] == ca) & (df_raw["state"] == sa)]["vina_kcal_mol"].to_numpy()
        b = df_raw[(df_raw["target_key"] == tkey) & (df_raw["compound_id"] == cb) & (df_raw["state"] == sb)]["vina_kcal_mol"].to_numpy()
        if len(a) < 2 or len(b) < 2:
            continue
        ddg = float(np.mean(a) - np.mean(b))
        t_st, p_w = stats.ttest_ind(a, b, equal_var=False)
        _, p_mw = stats.mannwhitneyu(a, b, alternative="two-sided")
        ht_rows.append({
            "Comparison": lbl, "target_key": tkey,
            "Test_Compound": f"{ca} ({sa})", "Ref_Compound": f"{cb} ({sb})",
            "Mean_Test": round(float(np.mean(a)), 3), "SD_Test": round(float(np.std(a, ddof=1)), 3),
            "Mean_Ref": round(float(np.mean(b)), 3), "SD_Ref": round(float(np.std(b, ddof=1)), 3),
            "ddG_Test_minus_Ref": round(ddg, 3),
            "Implied_Ki_Ratio": round(math.exp(ddg / RT_310), 2),
            "Welch_t": round(float(t_st), 2) if math.isfinite(float(t_st)) else np.nan,
            "Welch_p": float(p_w) if math.isfinite(float(p_w)) else np.nan,
            "MannWhitney_p": float(p_mw),
            "Cohens_d": round(cohens_d(a, b), 2),
        })
    df_ht = pd.DataFrame(ht_rows)
    df_ht.to_csv(RES_DIR / "wave6_vina_n5_hypothesis_tests.csv", index=False)

    def best_pose(tkey: str, cid: str, st: str) -> Path:
        sub = df_raw[(df_raw["target_key"] == tkey) & (df_raw["compound_id"] == cid) & (df_raw["state"] == st)]
        return Path(sub.loc[sub["vina_kcal_mol"].idxmin()]["out_pdbqt"])

    complex_specs = [
        ("CysLT1R_6RZ5", "cyslt1r_6rz5_montelukast_complex.pdb", [
            ("MNT", "Montelukast", best_pose("CysLT1R_6RZ5", "Montelukast", "L-")),
            ("M6A", "Montelukast_M6_AirwayPolar", best_pose("CysLT1R_6RZ5", "Montelukast_M6_AirwayPolar", "L-")),
            ("M6B", "Montelukast_M6_AzaQuin_Oxet", best_pose("CysLT1R_6RZ5", "Montelukast_M6_AzaQuin_Oxet", "L-")),
        ]),
        ("DHFR_1U72", "dhfr_1u72_mtx_polyglu_complex.pdb", [
            ("MT1", "Methotrexate_N1H", best_pose("DHFR_1U72", "Methotrexate", "L1-_N1H")),
            ("MM1", "MTX_MOD1_MonoMe_N1H", best_pose("DHFR_1U72", "MTX_MOD1_MonoMe", "L0_N1H")),
            ("MG3", "MTX_Glu3", best_pose("DHFR_1U72", "MTX_Glu3", "L4-")),
        ]),
        ("TYMS_1JU6", "tyms_1ju6_pmx_polyglu_complex.pdb", [
            ("PM1", "Pemetrexed", best_pose("TYMS_1JU6", "Pemetrexed", "L2-")),
            ("PM3", "PMX_Glu3", best_pose("TYMS_1JU6", "PMX_Glu3", "L4-")),
            ("MT3", "MTX_Glu3", best_pose("TYMS_1JU6", "MTX_Glu3", "L4-")),
        ]),
        ("PDE4D_1XOQ", "pde4d_1xoq_roflumilast_complex.pdb", [
            ("ROF", "Roflumilast", best_pose("PDE4D_1XOQ", "Roflumilast", "L0")),
            ("RM5", "Roflumilast_MOD5_PyrCH2", best_pose("PDE4D_1XOQ", "Roflumilast_MOD5_PyrCH2", "L-")),
            ("RM4", "Roflumilast_M4_ExitCOOH", best_pose("PDE4D_1XOQ", "Roflumilast_M4_ExitCOOH", "L-")),
        ]),
        ("TLR8_5WYZ", "tlr8_5wyz_hcq_3f_complex.pdb", [
            ("HCQ", "Hydroxychloroquine_L2+", best_pose("TLR8_5WYZ", "Hydroxychloroquine", "L2+")),
            ("H5Q", "HCQ_M5_3F_Quin_L0", best_pose("TLR8_5WYZ", "HCQ_M5_3F_Quin", "L0")),
            ("H7O", "HCQ_M7_3F_Morph3One_L0", best_pose("TLR8_5WYZ", "HCQ_M7_3F_Morph3One", "L0")),
        ]),
        ("hERG_8ZYP", "herg_8zyp_hcq_h1r_complex.pdb", [
            ("HCQ", "Hydroxychloroquine_L2+", best_pose("hERG_8ZYP", "Hydroxychloroquine", "L2+")),
            ("H7O", "HCQ_M7_3F_Morph3One_L0", best_pose("hERG_8ZYP", "HCQ_M7_3F_Morph3One", "L0")),
            ("AZE", "Azelastine_L+", best_pose("hERG_8ZYP", "Azelastine", "L+")),
            ("CAR", "Carebastine_Zwitt", best_pose("hERG_8ZYP", "Carebastine", "Zwitt")),
        ]),
        ("H1R_8X64", "h1r_8x64_zwitterion_complex.pdb", [
            ("AZE", "Azelastine_L+", best_pose("H1R_8X64", "Azelastine", "L+")),
            ("CET", "Cetirizine_Zwitt", best_pose("H1R_8X64", "Cetirizine", "Zwitt")),
            ("CAR", "Carebastine_Zwitt", best_pose("H1R_8X64", "Carebastine", "Zwitt")),
            ("AZW", "Azelastine_Zwitt_COOH", best_pose("H1R_8X64", "Azelastine_Zwitt_COOH", "Zwitt")),
        ]),
    ]
    for tkey, fname, entries in complex_specs:
        pk = pockets[tkey]
        write_complex_pdb(Path(pk["receptor_pdb"]), Path(pk["crystal_pdb"]), entries, PDB_DIR / fname)
    print(f"\nExported {len(complex_specs)} crystal-aligned 3D PDB complexes -> {PDB_DIR}")

    print("\n=== HEADLINE n=5 HYPOTHESIS TESTS ===")
    print(df_ht[["Comparison", "Mean_Test", "Mean_Ref", "ddG_Test_minus_Ref", "Implied_Ki_Ratio", "Welch_p", "Cohens_d"]].to_string(index=False))
    print(f"\nWave 6 3D Docking Pareto Audit COMPLETE in {(time.time()-t0)/60:.1f} min! Master rows: {len(df_master)}, Per-seed runs: {len(df_raw)}")


if __name__ == "__main__":
    main()
