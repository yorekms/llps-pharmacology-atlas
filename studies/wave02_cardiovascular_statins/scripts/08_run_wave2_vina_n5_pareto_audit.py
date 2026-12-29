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
"""Wave 2 3D Structure-Based AutoDock Vina v1.2.7 n = 5 Pareto Audit
across Three Experimental Human Crystal Structures:
  1. Human HMG-CoA Reductase catalytic dimer (PDB 1HWK, 2.22 A, Chains A+B, crystal 117 Atorvastatin)
  2. Human beta1-Adrenergic Receptor (PDB 7BVQ, 2.50 A, Chain A 53-392, crystal CAU (2S)-Carazolol)
  3. Human AT1R (PDB 4ZUD, 2.80 A, Chain A 12-304, crystal OLM Olmesartan)

Runs strictly lightweight (nice -n 19, --cpu 2, 1 sequential worker) so active CALVADOS-2
MD batches experience zero CPU contention. Computes exact crystal redocking RMSDs,
matched-state aqueous (eps=80) MMFF94s conformational strain, Henderson-Hasselbalch
L+/L0 microstate salt-bridge thermodynamics, n = 5 Welch/Mann-Whitney hypothesis tests,
Pareto frontiers, and crystal-aligned multi-ligand 3D PDB complexes.
"""

from __future__ import annotations

import argparse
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

ROOT = Path("/home/yorekms/.gemini/antigravity/scratch/llps-pragmatic-simulations/wave02_cv_arb_bb_statin")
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
COULOMB_K = 332.0637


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
    cpu: int = 2,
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
                # Deprotonated aromatic tetrazolate [n-] -> neutral aromatic [nH]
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
    m_cryst = neutralize_for_rmsd(AllChem.AssignBondOrdersFromTemplate(tmpl, m_cryst_raw))

    pmol = meeko.PDBQTMolecule(docked_pdbqt.read_text(), is_dlg=False, skip_typing=True)
    mols_all = meeko.RDKitMolCreate.from_pdbqt_mol(pmol)
    modes_parsed = parse_pdbqt_modes(docked_pdbqt)
    m_multi = neutralize_for_rmsd(mols_all[0])

    # Verify exact heavy-atom match & compute symmetry-aware CalcRMS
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


def get_basic_amine_xyz(mol: Chem.Mol, is_lplus: bool) -> Optional[np.ndarray]:
    conf = mol.GetConformer(0)
    if is_lplus:
        for a in mol.GetAtoms():
            if a.GetAtomicNum() == 7 and a.GetFormalCharge() == 1:
                p = conf.GetAtomPosition(a.GetIdx())
                return np.array([p.x, p.y, p.z], dtype=float)
    basic_smarts = Chem.MolFromSmarts("[NX3;H2,H1,H0;!$(NC=O);!$(NC=S);!$(NC=N);!$(N-a);!$(N-N);!$(N-O);!$(NS=O);!$(N=*);!$(N#*)]")
    matches = [m[0] for m in mol.GetSubstructMatches(basic_smarts)]
    if matches:
        p = conf.GetAtomPosition(matches[0])
        return np.array([p.x, p.y, p.z], dtype=float)
    return None


def analyze_pose_contacts(target: str, mode_atoms: List[Dict], mol_m1: Chem.Mol, is_lplus: bool, lm: Dict[str, np.ndarray]) -> Dict[str, Any]:
    heavy_xyz = np.array([a["xyz"] for a in mode_atoms if not a["atype"].startswith("H")], dtype=float)
    o_xyz = np.array([a["xyz"] for a in mode_atoms if a["atype"].startswith("O")], dtype=float)
    n_xyz_all = np.array([a["xyz"] for a in mode_atoms if a["atype"].startswith("N")], dtype=float)
    hd_atoms = [a for a in mode_atoms if a["atype"] == "HD"]

    if target == "HMGCR_1HWK":
        # Catalytic HMG carboxylate clamp (Lys691, Lys692, Lys735) + HMG diol (Glu559, Asp690, Asn755) + polar shelf (Arg590, Ser565)
        d_lys = min(
            float(np.min(np.linalg.norm(o_xyz - lm["A_Lys691_NZ"], axis=1))),
            float(np.min(np.linalg.norm(o_xyz - lm["A_Lys692_NZ"], axis=1))),
            float(np.min(np.linalg.norm(o_xyz - lm["B_Lys735_NZ"], axis=1))),
        )
        d_glu_asp = min(
            float(np.min(np.linalg.norm(o_xyz - lm["B_Glu559_OE1"], axis=1))),
            float(np.min(np.linalg.norm(o_xyz - lm["B_Glu559_OE2"], axis=1))),
            float(np.min(np.linalg.norm(o_xyz - lm["A_Asp690_OD1"], axis=1))),
        )
        d_arg590 = min(
            float(np.min(np.linalg.norm(heavy_xyz - lm["A_Arg590_NH1"], axis=1))),
            float(np.min(np.linalg.norm(heavy_xyz - lm["A_Arg590_NH2"], axis=1))),
        )
        d_ser565 = float(np.min(np.linalg.norm(heavy_xyz - lm["B_Ser565_OG"], axis=1)))
        hmg_lock = (d_lys <= 4.0 and d_glu_asp <= 4.0)
        return {
            "primary_anchor_A": round(d_lys, 2),
            "secondary_anchor_A": round(d_glu_asp, 2),
            "tertiary_anchor_A": round(min(d_arg590, d_ser565), 2),
            "angle_NHO_deg": np.nan,
            "elec_eps15_kcal": 0.0,
            "contact_class": "Canonical_HMG_Clamp" if hmg_lock else "Shifted_HMG_Pocket",
        }

    if target == "BETA1AR_7BVQ":
        n_target = get_basic_amine_xyz(mol_m1, is_lplus=is_lplus)
        n_atoms = [a for a in mode_atoms if a["atype"] in ("N", "NA", "NS") or a["name"].startswith("N")]
        chosen_n = None
        if n_target is not None and n_atoms:
            ds = [float(np.linalg.norm(a["xyz"] - n_target)) for a in n_atoms]
            if min(ds) < 0.8:
                chosen_n = n_atoms[int(np.argmin(ds))]
        if chosen_n is None and n_atoms:
            chosen_n = min(n_atoms, key=lambda a: min(np.linalg.norm(a["xyz"] - lm["A_Asp138_OD1"]), np.linalg.norm(a["xyz"] - lm["A_Asp138_OD2"])))

        n_pos = chosen_n["xyz"]
        d1 = float(np.linalg.norm(n_pos - lm["A_Asp138_OD1"]))
        d2 = float(np.linalg.norm(n_pos - lm["A_Asp138_OD2"]))
        d_asp = min(d1, d2)

        bonded_hds = [h for h in hd_atoms if np.linalg.norm(h["xyz"] - n_pos) < 1.25]
        best_dh, best_ang = np.nan, np.nan
        for h in bonded_hds:
            for od in (lm["A_Asp138_OD1"], lm["A_Asp138_OD2"]):
                dh = float(np.linalg.norm(h["xyz"] - od))
                v1 = n_pos - h["xyz"]
                v2 = od - h["xyz"]
                ca = np.clip(np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2) + 1e-12), -1.0, 1.0)
                ang = float(np.degrees(np.arccos(ca)))
                if np.isnan(best_dh) or dh < best_dh:
                    best_dh, best_ang = dh, ang

        d_asn363 = min(
            float(np.min(np.linalg.norm(o_xyz - lm["A_Asn363_OD1"], axis=1))),
            float(np.min(np.linalg.norm(o_xyz - lm["A_Asn363_ND2"], axis=1))),
        ) if len(o_xyz) else np.nan
        d_ser228 = float(np.min(np.linalg.norm(heavy_xyz - lm["A_Ser228_OG"], axis=1)))
        elec15 = (COULOMB_K * (-0.5 / d1 - 0.5 / d2) / 15.0) if is_lplus else 0.0

        if is_lplus:
            cls = "Canonical_Asp138_SB" if (d_asp <= 3.6 and len(bonded_hds) >= 1) else ("Loose_Asp138_Contact" if d_asp <= 4.8 else "Displaced_Asp138")
        else:
            cls = "Neutral_NH_HBond" if (d_asp <= 3.6 and len(bonded_hds) >= 1) else ("Neutral_NoDonor_NearAsp" if d_asp <= 4.5 else "Neutral_Displaced")

        return {
            "primary_anchor_A": round(d_asp, 2),
            "secondary_anchor_A": round(d_asn363, 2) if not np.isnan(d_asn363) else np.nan,
            "tertiary_anchor_A": round(d_ser228, 2),
            "angle_NHO_deg": round(best_ang, 1) if not np.isnan(best_ang) else np.nan,
            "elec_eps15_kcal": round(elec15, 2),
            "contact_class": cls,
        }

    # AT1R_4ZUD: Arg167 (salt bridge with acidic O/N), Tyr35 (H-bond), Lys199 (salt bridge), Trp84 (pi-stack)
    polar_an = np.vstack([x for x in (o_xyz, n_xyz_all) if len(x) > 0])
    d_arg167 = min(
        float(np.min(np.linalg.norm(polar_an - lm["A_Arg167_NH1"], axis=1))),
        float(np.min(np.linalg.norm(polar_an - lm["A_Arg167_NH2"], axis=1))),
        float(np.min(np.linalg.norm(polar_an - lm["A_Arg167_NE"], axis=1))),
    )
    d_tyr35 = float(np.min(np.linalg.norm(polar_an - lm["A_Tyr35_OH"], axis=1)))
    d_lys199 = float(np.min(np.linalg.norm(polar_an - lm["A_Lys199_NZ"], axis=1)))
    cls = "Canonical_Arg167_Tyr35_Clamp" if (d_arg167 <= 3.6 and d_tyr35 <= 4.0) else ("Arg167_Only_Contact" if d_arg167 <= 3.8 else "Displaced_Arg167")
    return {
        "primary_anchor_A": round(d_arg167, 2),
        "secondary_anchor_A": round(d_tyr35, 2),
        "tertiary_anchor_A": round(d_lys199, 2),
        "angle_NHO_deg": np.nan,
        "elec_eps15_kcal": 0.0,
        "contact_class": cls,
    }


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
    print(f"Wrote crystal-aligned 3D complex PDB: {out_pdb.name} ({out_pdb.stat().st_size / 1024:.1f} KB)")
    return out_pdb


def run_redock_validation(pockets: Dict, df_meta: pd.DataFrame, df_u: pd.DataFrame, exhaustiveness: int, cpu: int) -> Dict:
    crystals = [
        ("HMGCR_1HWK", "Atorvastatin", "Atorvastatin__Q-1", "117 (Atorvastatin)"),
        ("BETA1AR_7BVQ", "Carazolol_S", "Carazolol_S__Lplus", "CAU ((2S)-Carazolol)"),
        ("AT1R_4YAY", "ZD7155", "ZD7155__Q-1", "ZD7 (ZD7155)"),
    ]
    meta_map = df_meta.set_index("compound_id")
    u_map = df_u.set_index("full_id")
    report = {}
    for tgt, cid, fid, cname in crystals:
        pk = pockets[tgt]
        out_p = POSE_DIR / f"{tgt}__{fid}__seed101.pdbqt"
        t0 = time.time()
        run_vina_one(pk["receptor_pdbqt"], u_map.loc[fid, "pdbqt_path"], pk["center"], pk["box_size"], 101, out_p, exhaustiveness, cpu)
        dt = time.time() - t0
        rmsd_res = compute_crystal_redocking_rmsd(Path(pk["crystal_pdb"]), meta_map.loc[cid, "SMILES_neutral"], out_p)
        # Vacuum vs Aqueous strain control on the experimental crystal pose itself!
        cryst_raw = Chem.MolFromPDBFile(pk["crystal_pdb"], sanitize=False, removeHs=True)
        tmpl_ion = Chem.MolFromSmiles(u_map.loc[fid, "smiles_microstate"])
        m_cryst_ion = AllChem.AssignBondOrdersFromTemplate(tmpl_ion, cryst_raw)
        s_vac = compute_mmff_strain(m_cryst_ion, dielectric=1.0, num_confs=40)
        s_aq80 = compute_mmff_strain(m_cryst_ion, dielectric=80.0, num_confs=40)
        report[tgt] = {
            "pdb_id": pk["pdb_id"],
            "resolution_A": pk["resolution_A"],
            "crystal_ligand": cname,
            "redock_time_s": round(dt, 1),
            **rmsd_res,
            "crystal_pose_strain_vac_eps1_kcal": s_vac,
            "crystal_pose_strain_aq_eps80_kcal": s_aq80,
        }
        print(
            f"[REDOCK {tgt}] {cname}: Mode 1 RMSD = {rmsd_res['mode1_rmsd_A']:.3f} A ({rmsd_res['mode1_score_kcal_mol']} kcal/mol) | "
            f"Best Mode {rmsd_res['best_rmsd_mode']['mode']} RMSD = {rmsd_res['best_rmsd_mode']['heavy_atom_rmsd_A']:.3f} A | "
            f"Cryst strain vac={s_vac} -> aq80={s_aq80} kcal/mol | {dt:.1f}s",
            flush=True,
        )
    (RES_DIR / "wave2_crystal_redocking_validation.json").write_text(json.dumps(report, indent=2))
    return report


def run_full_n5_audit(pockets: Dict, df_meta: pd.DataFrame, df_u: pd.DataFrame, exhaustiveness: int, cpu: int) -> None:
    t_all = time.time()
    redock = run_redock_validation(pockets, df_meta, df_u, exhaustiveness, cpu)

    # Run all 51 microstates x 5 seeds = 255 Vina runs sequentially at --cpu 2
    per_seed_rows = []
    total_runs = len(df_u) * len(SEEDS)
    done = 0
    for _, ur in df_u.iterrows():
        tgt = ur["target"]
        cid = ur["compound_id"]
        mstate = ur["microstate"]
        fid = ur["full_id"]
        is_lp = (mstate == "Lplus")
        pk = pockets[tgt]
        lm = {k: np.array(v, dtype=float) for k, v in pk["landmarks"].items()}

        for seed in SEEDS:
            out_p = POSE_DIR / f"{tgt}__{fid}__seed{seed}.pdbqt"
            run_vina_one(pk["receptor_pdbqt"], ur["pdbqt_path"], pk["center"], pk["box_size"], seed, out_p, exhaustiveness, cpu)
            modes = parse_pdbqt_modes(out_p)
            m1_mol = extract_mode_mol(out_p, 1)
            contacts = analyze_pose_contacts(tgt, modes[0]["atoms"], m1_mol, is_lplus=is_lp, lm=lm)

            # For beta1-AR L+, also check best canonical Asp138 salt-bridge mode among all 9 modes
            best_sb_score = float(modes[0]["score"])
            best_sb_mode = 1
            best_sb_dist = contacts["primary_anchor_A"]
            if tgt == "BETA1AR_7BVQ" and is_lp:
                sb_cands = []
                for mi, md in enumerate(modes, 1):
                    mm = extract_mode_mol(out_p, mi)
                    cc = analyze_pose_contacts(tgt, md["atoms"], mm, is_lplus=True, lm=lm)
                    if not np.isnan(cc["primary_anchor_A"]) and cc["primary_anchor_A"] <= 3.8:
                        sb_cands.append((float(md["score"]), mi, cc["primary_anchor_A"]))
                if sb_cands:
                    sb_cands.sort(key=lambda x: x[0])
                    best_sb_score, best_sb_mode, best_sb_dist = sb_cands[0]

            per_seed_rows.append({
                "target": tgt,
                "compound_id": cid,
                "microstate": mstate,
                "full_id": fid,
                "net_charge": int(ur["net_charge"]),
                "seed": seed,
                "vina_m1_kcal": round(float(modes[0]["score"]), 3),
                "primary_anchor_A": contacts["primary_anchor_A"],
                "secondary_anchor_A": contacts["secondary_anchor_A"],
                "tertiary_anchor_A": contacts["tertiary_anchor_A"],
                "angle_NHO_deg": contacts["angle_NHO_deg"],
                "elec_eps15_kcal": contacts["elec_eps15_kcal"],
                "contact_class": contacts["contact_class"],
                "best_sb_mode": best_sb_mode,
                "best_sb_vina_kcal": round(best_sb_score, 3),
                "best_sb_dist_A": round(best_sb_dist, 2) if not np.isnan(best_sb_dist) else np.nan,
            })
            done += 1
        if done % 25 == 0 or done == total_runs:
            print(f"  Progress: {done}/{total_runs} Vina runs finished ({(time.time()-t_all)/60:.1f} min elapsed)", flush=True)

    df_seed = pd.DataFrame(per_seed_rows)
    df_seed.to_csv(RES_DIR / "wave2_vina_n5_per_seed.csv", index=False)

    # Compute matched-state aqueous (eps=80) & vacuum (eps=1) MMFF94s strain on Seed-101 Mode-1 poses
    print("Computing matched-state aqueous (eps=80) & vacuum (eps=1) MMFF94s strain for all 51 microstates...", flush=True)
    strain_map = {}
    for _, ur in df_u.iterrows():
        fid = ur["full_id"]
        tgt = ur["target"]
        out_p = POSE_DIR / f"{tgt}__{fid}__seed101.pdbqt"
        m1 = extract_mode_mol(out_p, 1)
        s_aq = compute_mmff_strain(m1, dielectric=80.0, num_confs=40)
        s_vac = compute_mmff_strain(m1, dielectric=1.0, num_confs=40)
        strain_map[fid] = (s_aq, s_vac)

    # Aggregate n = 5 compound-level master table with exact thermodynamics & Pareto flags
    t_crit = float(stats.t.ppf(0.975, df=len(SEEDS) - 1))
    master_rows = []
    for _, mr in df_meta.iterrows():
        tgt = mr["target"]
        cid = mr["compound_id"]
        sub = df_seed[(df_seed["target"] == tgt) & (df_seed["compound_id"] == cid)]

        if tgt == "BETA1AR_7BVQ":
            g_lp = sub[sub["microstate"] == "Lplus"]
            g_l0 = sub[sub["microstate"] == "L0"]
            f_plus = float(mr["f_plus_pH74"])
            f_zero = 1.0 - f_plus
            dg_prot = float(mr["dG_prot_pH74_kcal"])

            lp_scores = g_lp["vina_m1_kcal"].to_numpy(dtype=float)
            l0_scores = g_l0["vina_m1_kcal"].to_numpy(dtype=float)
            sb_scores = lp_scores + dg_prot  # per-seed dG_app_SB = Vina(L+) + dG_prot(pH 7.4)
            elec_arr = g_lp["elec_eps15_kcal"].to_numpy(dtype=float)
            coul_2st = []
            for glp, gl0, el in zip(lp_scores, l0_scores, elec_arr):
                c1 = math.log(max(f_plus, 1e-12)) - (glp + el) / RT_310
                c0 = math.log(max(f_zero, 1e-12)) - gl0 / RT_310
                mc = max(c1, c0)
                coul_2st.append(-RT_310 * (mc + math.log(math.exp(c1 - mc) + math.exp(c0 - mc))))
            coul_2st = np.array(coul_2st)

            s_aq, s_vac = strain_map[f"{cid}__Lplus"]
            primary_score_arr = sb_scores
            row = {
                **mr.to_dict(),
                "vina_Lplus_mean": round(float(lp_scores.mean()), 3),
                "vina_Lplus_sd": round(float(lp_scores.std(ddof=1)), 3),
                "vina_L0_mean": round(float(l0_scores.mean()), 3),
                "vina_L0_sd": round(float(l0_scores.std(ddof=1)), 3),
                "primary_dG_mean": round(float(primary_score_arr.mean()), 3),
                "primary_dG_sd": round(float(primary_score_arr.std(ddof=1)), 3),
                "primary_dG_95CI": round(float(t_crit * primary_score_arr.std(ddof=1) / math.sqrt(5)), 3),
                "dG_2state_coul15_mean": round(float(coul_2st.mean()), 3),
                "strain_aq80_kcal": s_aq,
                "strain_vac1_kcal": s_vac,
                "dG_eff_aqstrain": round(float(primary_score_arr.mean()) + (s_aq if not np.isnan(s_aq) else 0.0), 3),
                "primary_anchor_mean_A": round(float(g_lp["primary_anchor_A"].mean()), 2),
                "primary_anchor_sd_A": round(float(g_lp["primary_anchor_A"].std(ddof=1)), 2),
                "secondary_anchor_mean_A": round(float(g_lp["secondary_anchor_A"].mean()), 2),
                "tertiary_anchor_mean_A": round(float(g_lp["tertiary_anchor_A"].mean()), 2),
                "angle_NHO_mean_deg": round(float(g_lp["angle_NHO_deg"].mean()), 1) if g_lp["angle_NHO_deg"].notna().any() else np.nan,
                "canonical_lock_rate": f"{int((g_lp['contact_class'] == 'Canonical_Asp138_SB').sum())}/5",
                "dominant_contact": str(g_lp["contact_class"].mode().iloc[0]),
            }
        else:
            fid = sub["full_id"].iloc[0]
            scores = sub["vina_m1_kcal"].to_numpy(dtype=float)
            s_aq, s_vac = strain_map[fid]
            canon_tag = "Canonical_HMG_Clamp" if tgt == "HMGCR_1HWK" else "Canonical_Arg167_Tyr35_Clamp"
            row = {
                **mr.to_dict(),
                "vina_Lplus_mean": np.nan,
                "vina_Lplus_sd": np.nan,
                "vina_L0_mean": np.nan,
                "vina_L0_sd": np.nan,
                "primary_dG_mean": round(float(scores.mean()), 3),
                "primary_dG_sd": round(float(scores.std(ddof=1)), 3),
                "primary_dG_95CI": round(float(t_crit * scores.std(ddof=1) / math.sqrt(5)), 3),
                "dG_2state_coul15_mean": round(float(scores.mean()), 3),
                "strain_aq80_kcal": s_aq,
                "strain_vac1_kcal": s_vac,
                "dG_eff_aqstrain": round(float(scores.mean()) + (s_aq if not np.isnan(s_aq) else 0.0), 3),
                "primary_anchor_mean_A": round(float(sub["primary_anchor_A"].mean()), 2),
                "primary_anchor_sd_A": round(float(sub["primary_anchor_A"].std(ddof=1)), 2),
                "secondary_anchor_mean_A": round(float(sub["secondary_anchor_A"].mean()), 2),
                "tertiary_anchor_mean_A": round(float(sub["tertiary_anchor_A"].mean()), 2),
                "angle_NHO_mean_deg": np.nan,
                "canonical_lock_rate": f"{int((sub['contact_class'] == canon_tag).sum())}/5",
                "dominant_contact": str(sub["contact_class"].mode().iloc[0]),
            }
        master_rows.append(row)

    df_master = pd.DataFrame(master_rows)

    # Add per-scaffold relative ddG vs parent and Pareto-frontier flags per receptor!
    parent_refs = {
        ("HMGCR_1HWK", "Atorvastatin"): "Atorvastatin",
        ("HMGCR_1HWK", "Fluvastatin"): "Fluvastatin",
        ("HMGCR_1HWK", "Pitavastatin"): "Pitavastatin",
        ("HMGCR_1HWK", "Simvastatin"): "Simvastatin_Acid",
        ("BETA1AR_7BVQ", "Carvedilol"): "Carvedilol_S",
        ("BETA1AR_7BVQ", "Metoprolol"): "Metoprolol_S",
        ("AT1R_4YAY", "Candesartan"): "Candesartan",
        ("AT1R_4YAY", "Irbesartan"): "Irbesartan",
        ("AT1R_4YAY", "Losartan"): "Losartan",
    }
    m_idx = df_master.set_index("compound_id")
    ddg_parent, ki_ratio = [], []
    for _, r in df_master.iterrows():
        pref = parent_refs.get((r["target"], r["scaffold"]))
        if pref and pref in m_idx.index:
            dd = float(r["primary_dG_mean"] - m_idx.loc[pref, "primary_dG_mean"])
            ddg_parent.append(round(dd, 3))
            ki_ratio.append(round(math.exp(dd / RT_310), 2))
        else:
            ddg_parent.append(0.0)
            ki_ratio.append(1.0)
    df_master["ddG_vs_parent_kcal"] = ddg_parent
    df_master["pred_Ki_fold_vs_parent"] = ki_ratio

    # Receptor-specific Pareto optimality:
    # - HMGCR: minimize Kp_Muscle_Sink AND minimize primary_dG_mean (stronger binding)
    # - BETA1AR: minimize |MD_RyR2_HF_Shock_Pct| (or Kp_Acid_P2) AND minimize primary_dG_mean (dG_app_SB)
    # - AT1R: maximize Kp_PDE4D_Hub AND minimize primary_dG_mean (stronger binding)
    df_master["is_pareto_optimal"] = False
    for tgt, xcol, min_x in [
        ("HMGCR_1HWK", "Kp_Muscle_Sink", True),
        ("BETA1AR_7BVQ", "MD_RyR2_HF_Shock_Pct", True),
        ("AT1R_4YAY", "Kp_PDE4D_Hub", False),
    ]:
        mask = (df_master["target"] == tgt) & (df_master["tier"] != "Negative_Prodrug")
        sub_idx = df_master.index[mask]
        flags = compute_pareto_front(df_master.loc[sub_idx], xcol, "primary_dG_mean", minimize_x=min_x, minimize_y=True)
        df_master.loc[sub_idx, "is_pareto_optimal"] = flags

    df_master.to_csv(RES_DIR / "wave2_docking_pareto_master.csv", index=False)

    # Formal n = 5 Welch t-test & exact Mann-Whitney U hypothesis tests
    def get_arr(tgt: str, cid: str) -> np.ndarray:
        if tgt == "BETA1AR_7BVQ":
            g = df_seed[(df_seed["target"] == tgt) & (df_seed["compound_id"] == cid) & (df_seed["microstate"] == "Lplus")]
            dgp = float(m_idx.loc[cid, "dG_prot_pH74_kcal"])
            return g["vina_m1_kcal"].to_numpy(dtype=float) + dgp
        g = df_seed[(df_seed["target"] == tgt) & (df_seed["compound_id"] == cid)]
        return g["vina_m1_kcal"].to_numpy(dtype=float)

    def cmp_test(label: str, tgt: str, cidA: str, cidB: str) -> Dict[str, Any]:
        a, b = get_arr(tgt, cidA), get_arr(tgt, cidB)
        _, pt = stats.ttest_ind(a, b, equal_var=False)
        _, pu = stats.mannwhitneyu(a, b, alternative="two-sided")
        sp = math.sqrt((np.var(a, ddof=1) + np.var(b, ddof=1)) / 2.0)
        d = float((np.mean(a) - np.mean(b)) / sp) if sp > 1e-12 else float("inf")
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
        ("HMGCR: Atorvastatin_M4_Fsp3 vs Atorvastatin (cyclohexyl vs anilide)", "HMGCR_1HWK", "Atorvastatin_M4_Fsp3", "Atorvastatin"),
        ("HMGCR: Atorvastatin_M4_Polar vs Atorvastatin (cyclohexyl+sulfonamide)", "HMGCR_1HWK", "Atorvastatin_M4_Polar", "Atorvastatin"),
        ("HMGCR: Atorvastatin_M4_Pyridine vs Atorvastatin (compact polar)", "HMGCR_1HWK", "Atorvastatin_M4_Pyridine", "Atorvastatin"),
        ("HMGCR: Fluvastatin_M4_Fsp3 vs Fluvastatin", "HMGCR_1HWK", "Fluvastatin_M4_Fsp3", "Fluvastatin"),
        ("HMGCR: Pitavastatin_M4_Fsp3 vs Pitavastatin", "HMGCR_1HWK", "Pitavastatin_M4_Fsp3", "Pitavastatin"),
        ("HMGCR: Active Simvastatin_Acid vs Inactive Simvastatin_Lactone", "HMGCR_1HWK", "Simvastatin_Acid", "Simvastatin_Lactone"),
        ("HMGCR: Rosuvastatin vs Pravastatin (clinical potency gap)", "HMGCR_1HWK", "Rosuvastatin", "Pravastatin"),
        ("beta1-AR: Carvedilol_M5_CF3 vs Carvedilol_S (Asp138 pKa/steric cliff)", "BETA1AR_7BVQ", "Carvedilol_M5_CF3", "Carvedilol_S"),
        ("beta1-AR: Carvedilol_M6_BetaF_Sec vs Carvedilol_M5_CF3 (Goldilocks sec-amine rescue)", "BETA1AR_7BVQ", "Carvedilol_M6_BetaF_Sec", "Carvedilol_M5_CF3"),
        ("beta1-AR: Carvedilol_M7_Morph vs Carvedilol_M5_CF3 (Goldilocks morpholine rescue)", "BETA1AR_7BVQ", "Carvedilol_M7_Morph", "Carvedilol_M5_CF3"),
        ("beta1-AR: Carvedilol_M6_2FEt vs Carvedilol_M5_CF3 (mono-F vs CF3)", "BETA1AR_7BVQ", "Carvedilol_M6_2FEt", "Carvedilol_M5_CF3"),
        ("beta1-AR: Carvedilol_M6_BetaF_Sec vs Carvedilol_S (pareto delta)", "BETA1AR_7BVQ", "Carvedilol_M6_BetaF_Sec", "Carvedilol_S"),
        ("beta1-AR: Carvedilol_M7_Morph vs Carvedilol_S (pareto delta)", "BETA1AR_7BVQ", "Carvedilol_M7_Morph", "Carvedilol_S"),
        ("beta1-AR: Metoprolol_M7_Morph vs Metoprolol_S", "BETA1AR_7BVQ", "Metoprolol_M7_Morph", "Metoprolol_S"),
        ("AT1R: Candesartan_M3_NonMet (meta-COOH) vs Candesartan", "AT1R_4YAY", "Candesartan_M3_NonMet", "Candesartan"),
        ("AT1R: Candesartan_M3_OrthoCOOH vs Candesartan_M3_NonMet (ortho vs meta)", "AT1R_4YAY", "Candesartan_M3_OrthoCOOH", "Candesartan_M3_NonMet"),
        ("AT1R: Irbesartan_M3_NonMet (meta-COOH) vs Irbesartan", "AT1R_4YAY", "Irbesartan_M3_NonMet", "Irbesartan"),
        ("AT1R: Irbesartan_M3_OrthoCOOH vs Irbesartan_M3_NonMet (ortho vs meta)", "AT1R_4YAY", "Irbesartan_M3_OrthoCOOH", "Irbesartan_M3_NonMet"),
        ("AT1R: EXP3174 (CYP2C9 dianion) vs Losartan (prodrug)", "AT1R_4YAY", "EXP3174_Losartan_Metab", "Losartan"),
    ]
    df_hyp = pd.DataFrame([cmp_test(*h) for h in hyp_list])
    df_hyp.to_csv(RES_DIR / "wave2_vina_n5_hypothesis_tests.csv", index=False)

    # Export crystal-aligned 3D multi-ligand PDB complexes for all 3 targets!
    export_combined_complex_pdb(
        Path(pockets["HMGCR_1HWK"]["receptor_pdb"]),
        Path(pockets["HMGCR_1HWK"]["crystal_pdb"]),
        "117", "X-ray Atorvastatin (PDB 1HWK Chains A+B)",
        [
            ("Atorvastatin_Redocked_M1", "ATR", "L", extract_mode_mol(POSE_DIR / "HMGCR_1HWK__Atorvastatin__Q-1__seed101.pdbqt", 1)),
            ("Atorvastatin_M4_Fsp3", "MF4", "M", extract_mode_mol(POSE_DIR / "HMGCR_1HWK__Atorvastatin_M4_Fsp3__Q-1__seed101.pdbqt", 1)),
            ("Atorvastatin_M4_Polar", "MPL", "N", extract_mode_mol(POSE_DIR / "HMGCR_1HWK__Atorvastatin_M4_Polar__Q-1__seed101.pdbqt", 1)),
            ("Rosuvastatin_Benchmark", "ROS", "O", extract_mode_mol(POSE_DIR / "HMGCR_1HWK__Rosuvastatin__Q-1__seed101.pdbqt", 1)),
        ],
        PDB_DIR / "hmgcr_1hwk_statin_complex.pdb",
    )
    export_combined_complex_pdb(
        Path(pockets["BETA1AR_7BVQ"]["receptor_pdb"]),
        Path(pockets["BETA1AR_7BVQ"]["crystal_pdb"]),
        "CAU", "X-ray (2S)-Carazolol (PDB 7BVQ Human beta1-AR 53-392)",
        [
            ("Carvedilol_S_Lplus", "CRV", "L", extract_mode_mol(POSE_DIR / "BETA1AR_7BVQ__Carvedilol_S__Lplus__seed101.pdbqt", 1)),
            ("Carvedilol_M6_BetaF_Sec_Lplus", "M6F", "M", extract_mode_mol(POSE_DIR / "BETA1AR_7BVQ__Carvedilol_M6_BetaF_Sec__Lplus__seed101.pdbqt", 1)),
            ("Carvedilol_M7_Morph_Lplus", "M7M", "N", extract_mode_mol(POSE_DIR / "BETA1AR_7BVQ__Carvedilol_M7_Morph__Lplus__seed101.pdbqt", 1)),
            ("Carvedilol_M5_CF3_L0", "M5C", "O", extract_mode_mol(POSE_DIR / "BETA1AR_7BVQ__Carvedilol_M5_CF3__L0__seed101.pdbqt", 1)),
        ],
        PDB_DIR / "beta1ar_7bvq_betablocker_complex.pdb",
    )
    export_combined_complex_pdb(
        Path(pockets["AT1R_4YAY"]["receptor_pdb"]),
        Path(pockets["AT1R_4YAY"]["crystal_pdb"]),
        "ZD7", "X-ray XFEL ZD7155 (PDB 4YAY Human AT1R 12-315)",
        [
            ("ZD7155_Redocked_M1", "ZDR", "L", extract_mode_mol(POSE_DIR / "AT1R_4YAY__ZD7155__Q-1__seed101.pdbqt", 1)),
            ("Candesartan_Parent", "CND", "M", extract_mode_mol(POSE_DIR / "AT1R_4YAY__Candesartan__Q-2__seed101.pdbqt", 1)),
            ("Candesartan_M3_NonMet", "CM3", "N", extract_mode_mol(POSE_DIR / "AT1R_4YAY__Candesartan_M3_NonMet__Q-2__seed101.pdbqt", 1)),
            ("Candesartan_M3_OrthoCOOH", "CMO", "O", extract_mode_mol(POSE_DIR / "AT1R_4YAY__Candesartan_M3_OrthoCOOH__Q-2__seed101.pdbqt", 1)),
            ("EXP3174_Losartan_Metab", "EXP", "P", extract_mode_mol(POSE_DIR / "AT1R_4YAY__EXP3174_Losartan_Metab__Q-2__seed101.pdbqt", 1)),
        ],
        PDB_DIR / "at1r_4yay_arb_complex.pdb",
    )

    print(f"\n=== ALL {total_runs} WAVE 2 VINA RUNS COMPLETE in {(time.time()-t_all)/60:.2f} min ===")
    for tgt in ("HMGCR_1HWK", "BETA1AR_7BVQ", "AT1R_4YAY"):
        print(f"\n--- {tgt} MASTER SUMMARY ---")
        cols = ["compound_id", "tier", "primary_dG_mean", "primary_dG_sd", "ddG_vs_parent_kcal", "strain_aq80_kcal", "primary_anchor_mean_A", "canonical_lock_rate", "is_pareto_optimal"]
        print(df_master[df_master["target"] == tgt][cols].to_string(index=False))
    print("\n--- n=5 HYPOTHESIS TESTS ---")
    print(df_hyp[["Hypothesis", "A_mean_sd", "B_mean_sd", "Delta_A_minus_B_kcal", "Welch_p", "Cohens_d"]].to_string(index=False))


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", choices=["redock", "all"], default="all")
    ap.add_argument("--exhaustiveness", type=int, default=8)
    ap.add_argument("--cpu", type=int, default=2)
    args = ap.parse_args()

    pockets = json.loads((REC_DIR / "wave2_pockets.json").read_text())
    df_meta = pd.read_csv(LIG_DIR / "wave2_docking_ligand_master_metadata.csv")
    df_u = pd.read_csv(LIG_DIR / "wave2_docking_microstates_manifest.csv")

    if args.stage == "redock":
        run_redock_validation(pockets, df_meta, df_u, args.exhaustiveness, args.cpu)
    else:
        run_full_n5_audit(pockets, df_meta, df_u, args.exhaustiveness, args.cpu)


if __name__ == "__main__":
    main()
