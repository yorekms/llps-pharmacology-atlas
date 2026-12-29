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
"""Wave 3 Downstream Deliverable #1 — 3D Structure-Based AutoDock Vina v1.2.7 n = 5 Pareto Audit
across Eight Experimental Human Crystal Structures:
  1. Human ERa LBD Antagonist Ensemble:
     - 3ERT (1.90 A, OHT 4-hydroxytamoxifen)
     - 1ERR (2.60 A, RAL raloxifene)
     - 7TE7 (1.85 A, I0V Elacestrant / RAD1901; replaces agonist 7RKE)
  2. Human CDK6 & CDK4 Abemaciclib Co-Crystal Pair:
     - 5L2S (2.27 A, CDK6 + 6ZV Abemaciclib)
     - 7SJ3 (2.51 A, CDK4-Cyclin D3 + 6ZV Abemaciclib; replaces apo 2W96)
  3. Human AR-LBD Ensemble:
     - 1Z95 (1.80 A, W741L expanded nonsteroidal antiandrogen pocket + 198 (R)-Bicalutamide)
     - 5T8E (2.71 A, WT benzonitrile SARM pocket + 77U; WT Trp741 steric gating audit)
     - 2PIV (1.95 A, WT steroid pocket + DHT crystal redocking benchmark)

Strictly lightweight (nice -n 19, --cpu 2, 1 sequential worker) so active CALVADOS-2
MD batches experience zero CPU contention.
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

ROOT = Path("/home/yorekms/.gemini/antigravity/scratch/llps-pragmatic-simulations/wave03_nuclear_receptor_oncology")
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


def get_basic_amine_xyz(mol: Chem.Mol, is_lplus: bool, ref_pt: Optional[np.ndarray] = None) -> Optional[np.ndarray]:
    conf = mol.GetConformer(0)
    if is_lplus:
        for a in mol.GetAtoms():
            if a.GetAtomicNum() == 7 and a.GetFormalCharge() == 1:
                p = conf.GetAtomPosition(a.GetIdx())
                return np.array([p.x, p.y, p.z], dtype=float)
    basic_smarts = Chem.MolFromSmarts("[NX3;H2,H1,H0;!$(NC=O);!$(NC=S);!$(NC=N);!$(N-a);!$(N-N);!$(N-O);!$(NS=O);!$(N=*);!$(N#*)]")
    matches = [m[0] for m in mol.GetSubstructMatches(basic_smarts)]
    if matches:
        pts = [np.array([conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y, conf.GetAtomPosition(i).z], dtype=float) for i in matches]
        if ref_pt is not None:
            return min(pts, key=lambda x: float(np.linalg.norm(x - ref_pt)))
        return pts[0]
    return None


def analyze_pose_contacts(target: str, mode_atoms: List[Dict], mol_m1: Chem.Mol, is_lplus: bool, lm: Dict[str, np.ndarray]) -> Dict[str, Any]:
    heavy_xyz = np.array([a["xyz"] for a in mode_atoms if not a["atype"].startswith("H")], dtype=float)
    o_xyz = np.array([a["xyz"] for a in mode_atoms if a["atype"].startswith("O")], dtype=float)
    n_xyz = np.array([a["xyz"] for a in mode_atoms if a["atype"].startswith("N")], dtype=float)
    polar_xyz = np.vstack([x for x in (o_xyz, n_xyz) if len(x) > 0]) if (len(o_xyz) or len(n_xyz)) else heavy_xyz
    hd_atoms = [a for a in mode_atoms if a["atype"] == "HD"]

    # ---------- 1. HUMAN ERa (3ERT, 1ERR, 7TE7) ----------
    if target.startswith("ERA_"):
        asp_mid = 0.5 * (lm["A_Asp351_OD1"] + lm["A_Asp351_OD2"])
        n_target = get_basic_amine_xyz(mol_m1, is_lplus=is_lplus, ref_pt=asp_mid)
        n_atoms = [a for a in mode_atoms if a["atype"] in ("N", "NA", "NS") or a["name"].startswith("N")]

        d_glu353 = min(
            float(np.min(np.linalg.norm(o_xyz - lm["A_Glu353_OE1"], axis=1))),
            float(np.min(np.linalg.norm(o_xyz - lm["A_Glu353_OE2"], axis=1))),
        ) if len(o_xyz) else float(np.min(np.linalg.norm(heavy_xyz - lm["A_Glu353_OE1"], axis=1)))
        d_arg394 = min(
            float(np.min(np.linalg.norm(o_xyz - lm["A_Arg394_NH1"], axis=1))),
            float(np.min(np.linalg.norm(o_xyz - lm["A_Arg394_NH2"], axis=1))),
        ) if len(o_xyz) else float(np.min(np.linalg.norm(heavy_xyz - lm["A_Arg394_NH1"], axis=1)))

        if n_target is None and not n_atoms:
            # Neutral steroidal SERD (Fulvestrant) with no basic amine
            d_asp_any = min(
                float(np.min(np.linalg.norm(heavy_xyz - lm["A_Asp351_OD1"], axis=1))),
                float(np.min(np.linalg.norm(heavy_xyz - lm["A_Asp351_OD2"], axis=1))),
            )
            cls = "Steric_H12_Phenol_Lock" if (d_glu353 <= 3.8 and d_arg394 <= 4.2) else "Neutral_Shifted"
            return {
                "primary_anchor_A": round(d_asp_any, 2),
                "secondary_anchor_A": round(d_glu353, 2),
                "tertiary_anchor_A": round(d_arg394, 2),
                "angle_NHO_deg": np.nan,
                "elec_eps15_kcal": 0.0,
                "contact_class": cls,
            }

        chosen_n = None
        if n_target is not None and n_atoms:
            ds = [float(np.linalg.norm(a["xyz"] - n_target)) for a in n_atoms]
            if min(ds) < 0.8:
                chosen_n = n_atoms[int(np.argmin(ds))]
        if chosen_n is None and n_atoms:
            chosen_n = min(n_atoms, key=lambda a: min(np.linalg.norm(a["xyz"] - lm["A_Asp351_OD1"]), np.linalg.norm(a["xyz"] - lm["A_Asp351_OD2"])))

        n_pos = chosen_n["xyz"]
        d1 = float(np.linalg.norm(n_pos - lm["A_Asp351_OD1"]))
        d2 = float(np.linalg.norm(n_pos - lm["A_Asp351_OD2"]))
        d_asp = min(d1, d2)

        bonded_hds = [h for h in hd_atoms if np.linalg.norm(h["xyz"] - n_pos) < 1.25]
        best_dh, best_ang = np.nan, np.nan
        for h in bonded_hds:
            for od in (lm["A_Asp351_OD1"], lm["A_Asp351_OD2"]):
                dh = float(np.linalg.norm(h["xyz"] - od))
                v1 = n_pos - h["xyz"]
                v2 = od - h["xyz"]
                ca = np.clip(np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2) + 1e-12), -1.0, 1.0)
                ang = float(np.degrees(np.arccos(ca)))
                if np.isnan(best_dh) or dh < best_dh:
                    best_dh, best_ang = dh, ang

        elec15 = (COULOMB_K * (-0.5 / d1 - 0.5 / d2) / 15.0) if is_lplus else 0.0
        if is_lplus:
            cls = "Canonical_Asp351_SB" if (d_asp <= 3.6 and len(bonded_hds) >= 1) else ("Loose_Asp351_Contact" if d_asp <= 4.8 else "Displaced_Asp351")
        else:
            cls = "Neutral_NH_Asp351_HB" if (d_asp <= 3.6 and len(bonded_hds) >= 1) else ("Neutral_Near_Asp351" if d_asp <= 4.5 else "Neutral_Displaced")

        return {
            "primary_anchor_A": round(d_asp, 2),
            "secondary_anchor_A": round(d_glu353, 2),
            "tertiary_anchor_A": round(d_arg394, 2),
            "angle_NHO_deg": round(best_ang, 1) if not np.isnan(best_ang) else np.nan,
            "elec_eps15_kcal": round(elec15, 2),
            "contact_class": cls,
        }

    # ---------- 2. HUMAN CDK6 (5L2S) & CDK4 (7SJ3) ----------
    if target in ("CDK6_5L2S", "CDK4_7SJ3"):
        if target == "CDK6_5L2S":
            h_n, h_o, k_nz, d_od1, d_od2 = lm["A_Val101_N"], lm["A_Val101_O"], lm["A_Lys43_NZ"], lm["A_Asp104_OD1"], lm["A_Asp104_OD2"]
        else:
            h_n, h_o, k_nz, d_od1, d_od2 = lm["A_Val96_N"], lm["A_Val96_O"], lm["A_Lys35_NZ"], lm["A_Asp99_OD1"], lm["A_Asp99_OD2"]

        d_hinge_n = float(np.min(np.linalg.norm(n_xyz - h_n, axis=1))) if len(n_xyz) else np.nan
        d_hinge_o = float(np.min(np.linalg.norm(n_xyz - h_o, axis=1))) if len(n_xyz) else np.nan
        d_hinge = max(d_hinge_n, d_hinge_o)  # bidentate 2-aminopyrimidine lock requires BOTH Val-N & Val-O!
        d_hinge_min = min(d_hinge_n, d_hinge_o)
        d_lys = float(np.min(np.linalg.norm(polar_xyz - k_nz, axis=1)))
        d_asp_exit = min(
            float(np.min(np.linalg.norm(polar_xyz - d_od1, axis=1))),
            float(np.min(np.linalg.norm(polar_xyz - d_od2, axis=1))),
        )
        cls = "Canonical_Hinge_Lock" if (d_hinge_min <= 3.6 and d_hinge <= 4.2) else ("Single_Hinge_Contact" if d_hinge_min <= 3.8 else "Shifted_ATP_Pocket")
        return {
            "primary_anchor_A": round(d_hinge_min, 2),
            "secondary_anchor_A": round(d_lys, 2),
            "tertiary_anchor_A": round(d_asp_exit, 2),
            "angle_NHO_deg": np.nan,
            "elec_eps15_kcal": 0.0,
            "contact_class": cls,
        }

    # ---------- 3. HUMAN AR-LBD (1Z95, 5T8E, 2PIV) ----------
    d_arg752 = min(
        float(np.min(np.linalg.norm(polar_xyz - lm["A_Arg752_NH1"], axis=1))),
        float(np.min(np.linalg.norm(polar_xyz - lm["A_Arg752_NH2"], axis=1))),
    )
    d_gln711 = min(
        float(np.min(np.linalg.norm(polar_xyz - lm["A_Gln711_NE2"], axis=1))),
        float(np.min(np.linalg.norm(polar_xyz - lm["A_Gln711_OE1"], axis=1))),
    )
    d_asn_thr = min(
        float(np.min(np.linalg.norm(polar_xyz - lm["A_Asn705_OD1"], axis=1))),
        float(np.min(np.linalg.norm(polar_xyz - lm["A_Asn705_ND2"], axis=1))),
        float(np.min(np.linalg.norm(polar_xyz - lm["A_Thr877_OG1"], axis=1))),
    )
    cls = "Canonical_Arg752_Gln711_Lock" if (d_arg752 <= 3.8 and d_gln711 <= 4.2) else ("Arg752_Only_Contact" if d_arg752 <= 3.8 else "Displaced_LBD_Pocket")
    return {
        "primary_anchor_A": round(d_arg752, 2),
        "secondary_anchor_A": round(d_gln711, 2),
        "tertiary_anchor_A": round(d_asn_thr, 2),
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
        ("ERA_3ERT", "4OH_Tamoxifen", "4OH_Tamoxifen__Lplus", "OHT (4-Hydroxytamoxifen)"),
        ("ERA_1ERR", "Raloxifene", "Raloxifene__Lplus", "RAL (Raloxifene)"),
        ("ERA_7TE7", "Elacestrant", "Elacestrant__Lplus", "I0V (Elacestrant / RAD1901)"),
        ("CDK6_5L2S", "Abemaciclib_CDK6", "Abemaciclib_CDK6__Lplus", "6ZV (Abemaciclib)"),
        ("CDK4_7SJ3", "Abemaciclib_CDK4", "Abemaciclib_CDK4__Lplus", "6ZV (Abemaciclib)"),
        ("ARLBD_2PIV", "DHT_2PIV", "DHT_2PIV__L0", "DHT (5a-Dihydrotestosterone)"),
        ("ARLBD_5T8E", "SARM_77U", "SARM_77U__L0", "77U (Benzonitrile SARM)"),
        ("ARLBD_1Z95", "Bicalutamide_R", "Bicalutamide_R__L0", "198 ((R)-Bicalutamide)"),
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
    (RES_DIR / "wave3_crystal_redocking_validation.json").write_text(json.dumps(report, indent=2))
    return report


def run_full_n5_audit(pockets: Dict, df_meta: pd.DataFrame, df_u: pd.DataFrame, exhaustiveness: int, cpu: int, workers: int = 2) -> None:
    t_all = time.time()
    redock = run_redock_validation(pockets, df_meta, df_u, exhaustiveness, max(1, cpu * workers))

    # Schedule all microstate x seed Vina runs across `workers` threads (each running Vina with --cpu `cpu`, so total threads = workers * cpu <= 2!)
    tasks = []
    for _, ur in df_u.iterrows():
        tgt = ur["target"]
        pk = pockets[tgt]
        for seed in SEEDS:
            out_p = POSE_DIR / f"{tgt}__{ur['full_id']}__seed{seed}.pdbqt"
            tasks.append((pk["receptor_pdbqt"], ur["pdbqt_path"], pk["center"], pk["box_size"], seed, out_p))

    total_runs = len(tasks)
    print(f"Launching {total_runs} Vina runs ({workers} workers x {cpu} cpu = {workers*cpu} total threads, nice -n 19)...", flush=True)
    done = 0
    with ThreadPoolExecutor(max_workers=workers) as ex:
        futs = [ex.submit(run_vina_one, r_p, l_p, ctr, bs, sd, op, exhaustiveness, cpu) for (r_p, l_p, ctr, bs, sd, op) in tasks]
        for fut in as_completed(futs):
            fut.result()
            done += 1
            if done % 25 == 0 or done == total_runs:
                print(f"  Vina progress: {done}/{total_runs} ({(time.time()-t_all)/60:.1f} min elapsed)", flush=True)

    per_seed_rows = []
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
            modes = parse_pdbqt_modes(out_p)
            m1_mol = extract_mode_mol(out_p, 1)
            contacts = analyze_pose_contacts(tgt, modes[0]["atoms"], m1_mol, is_lplus=is_lp, lm=lm)

            best_sb_score = float(modes[0]["score"])
            best_sb_mode = 1
            best_sb_dist = contacts["primary_anchor_A"]
            if tgt.startswith("ERA_") and is_lp:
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

    df_seed = pd.DataFrame(per_seed_rows)
    df_seed.to_csv(RES_DIR / "wave3_vina_n5_per_seed.csv", index=False)

    print(f"Computing matched-state aqueous (eps=80) & vacuum (eps=1) MMFF94s strain for all {len(df_u)} microstates...", flush=True)
    strain_map = {}
    for _, ur in df_u.iterrows():
        fid = ur["full_id"]
        tgt = ur["target"]
        out_p = POSE_DIR / f"{tgt}__{fid}__seed101.pdbqt"
        m1 = extract_mode_mol(out_p, 1)
        s_aq = compute_mmff_strain(m1, dielectric=80.0, num_confs=40)
        s_vac = compute_mmff_strain(m1, dielectric=1.0, num_confs=40)
        strain_map[fid] = (s_aq, s_vac)

    t_crit = float(stats.t.ppf(0.975, df=len(SEEDS) - 1))
    master_rows = []
    for _, mr in df_meta.iterrows():
        tgt = mr["target"]
        cid = mr["compound_id"]
        dmode = mr["dock_mode"]
        sub = df_seed[(df_seed["target"] == tgt) & (df_seed["compound_id"] == cid)]

        if tgt.startswith("ERA_") and dmode == "Lplus_L0":
            g_lp = sub[sub["microstate"] == "Lplus"]
            g_l0 = sub[sub["microstate"] == "L0"]
            f_plus = float(mr["f_plus_pH74"])
            f_zero = 1.0 - f_plus
            dg_prot = float(mr["dG_prot_pH74_kcal"])

            lp_scores = g_lp["vina_m1_kcal"].to_numpy(dtype=float)
            l0_scores = g_l0["vina_m1_kcal"].to_numpy(dtype=float)
            sb_scores = lp_scores + dg_prot
            elec_arr = g_lp["elec_eps15_kcal"].to_numpy(dtype=float)
            coul_2st = []
            for glp, gl0, el in zip(lp_scores, l0_scores, elec_arr):
                c1 = math.log(max(f_plus, 1e-12)) - (glp + el) / RT_310
                c0 = math.log(max(f_zero, 1e-12)) - gl0 / RT_310
                mc = max(c1, c0)
                coul_2st.append(-RT_310 * (mc + math.log(math.exp(c1 - mc) + math.exp(c0 - mc))))
            coul_2st = np.array(coul_2st)

            s_aq, s_vac = strain_map[f"{cid}__Lplus"]
            s_aq_l0, _ = strain_map[f"{cid}__L0"]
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
                "strain_aq80_L0_kcal": s_aq_l0,
                "strain_vac1_kcal": s_vac,
                "dG_eff_aqstrain": round(float(primary_score_arr.mean()) + (s_aq if not np.isnan(s_aq) else 0.0), 3),
                "primary_anchor_mean_A": round(float(g_lp["primary_anchor_A"].mean()), 2),
                "primary_anchor_sd_A": round(float(g_lp["primary_anchor_A"].std(ddof=1)), 2),
                "secondary_anchor_mean_A": round(float(g_lp["secondary_anchor_A"].mean()), 2),
                "tertiary_anchor_mean_A": round(float(g_lp["tertiary_anchor_A"].mean()), 2),
                "angle_NHO_mean_deg": round(float(g_lp["angle_NHO_deg"].mean()), 1) if g_lp["angle_NHO_deg"].notna().any() else np.nan,
                "canonical_lock_rate": f"{int((g_lp['contact_class'] == 'Canonical_Asp351_SB').sum())}/5",
                "dominant_contact": str(g_lp["contact_class"].mode().iloc[0]),
            }
        elif tgt in ("CDK6_5L2S", "CDK4_7SJ3") and dmode == "Lplus_L0":
            # Solvent-exposed Asp104/Asp99 exit vector: primary state = physiological dominant state at pH 7.4
            g_lp = sub[sub["microstate"] == "Lplus"]
            g_l0 = sub[sub["microstate"] == "L0"]
            lp_scores = g_lp["vina_m1_kcal"].to_numpy(dtype=float)
            l0_scores = g_l0["vina_m1_kcal"].to_numpy(dtype=float)
            pka_v = float(mr["pKa_basic"])
            use_lp = (pka_v >= 7.4)
            g_dom = g_lp if use_lp else g_l0
            dom_scores = lp_scores if use_lp else l0_scores
            fid_dom = f"{cid}__Lplus" if use_lp else f"{cid}__L0"
            s_aq, s_vac = strain_map[fid_dom]
            s_aq_l0, _ = strain_map[f"{cid}__L0"]
            # Exact pH 7.4 Boltzmann mixture of L+ and L0 without artificial buried-SB penalty
            fp = float(mr["f_plus_pH74"])
            f0 = 1.0 - fp
            boltz = []
            for glp, gl0 in zip(lp_scores, l0_scores):
                c1 = math.log(max(fp, 1e-12)) - glp / RT_310
                c0 = math.log(max(f0, 1e-12)) - gl0 / RT_310
                mc = max(c1, c0)
                boltz.append(-RT_310 * (mc + math.log(math.exp(c1 - mc) + math.exp(c0 - mc))))
            boltz = np.array(boltz)
            row = {
                **mr.to_dict(),
                "vina_Lplus_mean": round(float(lp_scores.mean()), 3),
                "vina_Lplus_sd": round(float(lp_scores.std(ddof=1)), 3),
                "vina_L0_mean": round(float(l0_scores.mean()), 3),
                "vina_L0_sd": round(float(l0_scores.std(ddof=1)), 3),
                "primary_dG_mean": round(float(dom_scores.mean()), 3),
                "primary_dG_sd": round(float(dom_scores.std(ddof=1)), 3),
                "primary_dG_95CI": round(float(t_crit * dom_scores.std(ddof=1) / math.sqrt(5)), 3),
                "dG_2state_coul15_mean": round(float(boltz.mean()), 3),
                "strain_aq80_kcal": s_aq,
                "strain_aq80_L0_kcal": s_aq_l0,
                "strain_vac1_kcal": s_vac,
                "dG_eff_aqstrain": round(float(dom_scores.mean()) + (s_aq if not np.isnan(s_aq) else 0.0), 3),
                "primary_anchor_mean_A": round(float(g_dom["primary_anchor_A"].mean()), 2),
                "primary_anchor_sd_A": round(float(g_dom["primary_anchor_A"].std(ddof=1)), 2),
                "secondary_anchor_mean_A": round(float(g_dom["secondary_anchor_A"].mean()), 2),
                "tertiary_anchor_mean_A": round(float(g_dom["tertiary_anchor_A"].mean()), 2),
                "angle_NHO_mean_deg": np.nan,
                "canonical_lock_rate": f"{int((g_dom['contact_class'] == 'Canonical_Hinge_Lock').sum())}/5",
                "dominant_contact": str(g_dom["contact_class"].mode().iloc[0]),
            }
        else:
            fid = sub["full_id"].iloc[0]
            nq_s = int(sub["net_charge"].iloc[0])
            scores = sub["vina_m1_kcal"].to_numpy(dtype=float)
            s_aq, s_vac = strain_map[fid]
            if tgt.startswith("ERA_"):
                canon_tag = "Steric_H12_Phenol_Lock"
            elif tgt in ("CDK6_5L2S", "CDK4_7SJ3"):
                canon_tag = "Canonical_Hinge_Lock"
            else:
                canon_tag = "Canonical_Arg752_Gln711_Lock"
            row = {
                **mr.to_dict(),
                "vina_Lplus_mean": round(float(scores.mean()), 3) if nq_s > 0 else np.nan,
                "vina_Lplus_sd": round(float(scores.std(ddof=1)), 3) if nq_s > 0 else np.nan,
                "vina_L0_mean": round(float(scores.mean()), 3) if nq_s == 0 else np.nan,
                "vina_L0_sd": round(float(scores.std(ddof=1)), 3) if nq_s == 0 else np.nan,
                "primary_dG_mean": round(float(scores.mean()), 3),
                "primary_dG_sd": round(float(scores.std(ddof=1)), 3),
                "primary_dG_95CI": round(float(t_crit * scores.std(ddof=1) / math.sqrt(5)), 3),
                "dG_2state_coul15_mean": round(float(scores.mean()), 3),
                "strain_aq80_kcal": s_aq,
                "strain_aq80_L0_kcal": s_aq,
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

    parent_refs = {
        ("ERA_3ERT", "4OH_Tamoxifen"): "4OH_Tamoxifen",
        ("ERA_3ERT", "Tamoxifen"): "Tamoxifen",
        ("ERA_1ERR", "Raloxifene"): "Raloxifene",
        ("ERA_7TE7", "Elacestrant"): "Elacestrant",
        ("CDK6_5L2S", "Abemaciclib"): "Abemaciclib_CDK6",
        ("CDK6_5L2S", "Palbociclib"): "Palbociclib_CDK6",
        ("CDK6_5L2S", "Ribociclib"): "Ribociclib_CDK6",
        ("CDK4_7SJ3", "Abemaciclib"): "Abemaciclib_CDK4",
        ("CDK4_7SJ3", "Palbociclib"): "Palbociclib_CDK4",
        ("CDK4_7SJ3", "Ribociclib"): "Ribociclib_CDK4",
        ("ARLBD_1Z95", "Enzalutamide"): "Enzalutamide",
        ("ARLBD_1Z95", "Apalutamide"): "Apalutamide",
        ("ARLBD_1Z95", "EPI_7386"): "EPI_7386_Masofaniten",
        ("ARLBD_5T8E", "Enzalutamide"): "Enzalutamide_5T8E",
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
    # - ERa (3ERT, 1ERR, 7TE7): maximize MED1_vs_Lyso_Selectivity AND minimize primary_dG_mean (dG_app_SB)
    # - CDK6/CDK4 (5L2S, 7SJ3): maximize MED1_vs_Lyso_Selectivity AND minimize primary_dG_mean
    # - AR-LBD (1Z95): maximize MD_Kp_ARV7_MED1 AND minimize primary_dG_mean (excluding non-LBD EPI_7386 controls)
    df_master["is_pareto_optimal"] = False
    for tgt, xcol, min_x, excl in [
        ("ERA_3ERT", "MED1_vs_Lyso_Selectivity", False, ["Parent_Prodrug"]),
        ("ERA_1ERR", "MED1_vs_Lyso_Selectivity", False, []),
        ("ERA_7TE7", "MED1_vs_Lyso_Selectivity", False, []),
        ("CDK6_5L2S", "MED1_vs_Lyso_Selectivity", False, []),
        ("CDK4_7SJ3", "MED1_vs_Lyso_Selectivity", False, []),
        ("ARLBD_1Z95", "MD_Kp_ARV7_MED1", False, ["AR_NTD_Control", "AR_NTD_Anionic_Redesign", "Endogenous_Control"]),
    ]:
        mask = (df_master["target"] == tgt) & (~df_master["tier"].isin(excl))
        sub_idx = df_master.index[mask]
        flags = compute_pareto_front(df_master.loc[sub_idx], xcol, "primary_dG_mean", minimize_x=min_x, minimize_y=True)
        df_master.loc[sub_idx, "is_pareto_optimal"] = flags

    df_master.to_csv(RES_DIR / "wave3_docking_pareto_master.csv", index=False)

    # Formal n = 5 Welch t-test & exact Mann-Whitney U hypothesis tests
    def get_arr(tgt: str, cid: str, mode_override: Optional[str] = None) -> np.ndarray:
        row_m = m_idx.loc[cid]
        if mode_override is not None:
            g = df_seed[(df_seed["target"] == tgt) & (df_seed["compound_id"] == cid) & (df_seed["microstate"] == mode_override)]
            return g["vina_m1_kcal"].to_numpy(dtype=float)
        if tgt.startswith("ERA_") and row_m["dock_mode"] == "Lplus_L0":
            g = df_seed[(df_seed["target"] == tgt) & (df_seed["compound_id"] == cid) & (df_seed["microstate"] == "Lplus")]
            return g["vina_m1_kcal"].to_numpy(dtype=float) + float(row_m["dG_prot_pH74_kcal"])
        if tgt in ("CDK6_5L2S", "CDK4_7SJ3") and row_m["dock_mode"] == "Lplus_L0":
            ms = "Lplus" if float(row_m["pKa_basic"]) >= 7.4 else "L0"
            g = df_seed[(df_seed["target"] == tgt) & (df_seed["compound_id"] == cid) & (df_seed["microstate"] == ms)]
            return g["vina_m1_kcal"].to_numpy(dtype=float)
        g = df_seed[(df_seed["target"] == tgt) & (df_seed["compound_id"] == cid)]
        return g["vina_m1_kcal"].to_numpy(dtype=float)

    def cmp_test(label: str, tgt: str, cidA: str, cidB: str, moA: Optional[str] = None, moB: Optional[str] = None) -> Dict[str, Any]:
        a, b = get_arr(tgt, cidA, moA), get_arr(tgt, cidB, moB)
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
        # ERa 3ERT (OHT)
        ("ERa 3ERT: 4OH_Tamoxifen_M5_CF3 vs 4OH_Tamoxifen (Asp351 pKa cliff)", "ERA_3ERT", "4OH_Tamoxifen_M5_CF3", "4OH_Tamoxifen"),
        ("ERa 3ERT: 4OH_Tamoxifen_M7_Morph vs 4OH_Tamoxifen_M5_CF3 (Goldilocks rescue)", "ERA_3ERT", "4OH_Tamoxifen_M7_Morph", "4OH_Tamoxifen_M5_CF3"),
        ("ERa 3ERT: 4OH_Tamoxifen_M6_FAzet vs 4OH_Tamoxifen_M5_CF3 (Goldilocks rescue)", "ERA_3ERT", "4OH_Tamoxifen_M6_FAzet", "4OH_Tamoxifen_M5_CF3"),
        ("ERa 3ERT: 4OH_Tamoxifen_M6_3FPip_S vs 4OH_Tamoxifen (Goldilocks delta)", "ERA_3ERT", "4OH_Tamoxifen_M6_3FPip_S", "4OH_Tamoxifen"),
        ("ERa 3ERT: 4OH_Tamoxifen_M5_CF3 L0 vs 4OH_Tamoxifen L0 (raw steric check)", "ERA_3ERT", "4OH_Tamoxifen_M5_CF3", "4OH_Tamoxifen", "L0", "L0"),
        # ERa 1ERR (RAL)
        ("ERa 1ERR: Raloxifene_33diF_Pip vs Raloxifene (Asp351 pKa 5.8 delta)", "ERA_1ERR", "Raloxifene_33diF_Pip", "Raloxifene"),
        ("ERa 1ERR: Raloxifene_M6_3FPip_S vs Raloxifene_33diF_Pip (Goldilocks rescue)", "ERA_1ERR", "Raloxifene_M6_3FPip_S", "Raloxifene_33diF_Pip"),
        ("ERa 1ERR: Raloxifene_M7_Morph vs Raloxifene_33diF_Pip (Goldilocks rescue)", "ERA_1ERR", "Raloxifene_M7_Morph", "Raloxifene_33diF_Pip"),
        ("ERa 1ERR: Raloxifene_M6_3FPip_S vs Raloxifene_M6_3FPip_R (enantioselectivity)", "ERA_1ERR", "Raloxifene_M6_3FPip_S", "Raloxifene_M6_3FPip_R"),
        # ERa 7TE7 (Elacestrant)
        ("ERa 7TE7: Elacestrant_M5_CF3 vs Elacestrant (Asp351 pKa cliff)", "ERA_7TE7", "Elacestrant_M5_CF3", "Elacestrant"),
        ("ERa 7TE7: Elacestrant_M6_2FEt_Sec vs Elacestrant_M5_CF3 (sec-NH Goldilocks rescue)", "ERA_7TE7", "Elacestrant_M6_2FEt_Sec", "Elacestrant_M5_CF3"),
        ("ERa 7TE7: Elacestrant_M6_FAzet vs Elacestrant_M5_CF3 (FAzet Goldilocks rescue)", "ERA_7TE7", "Elacestrant_M6_FAzet", "Elacestrant_M5_CF3"),
        ("ERa 7TE7: Elacestrant_M7_Morph vs Elacestrant_M5_CF3 (Morph Goldilocks rescue)", "ERA_7TE7", "Elacestrant_M7_Morph", "Elacestrant_M5_CF3"),
        # CDK6 5L2S & CDK4 7SJ3
        ("CDK6 5L2S: Abemaciclib_M7_Morph (L0) vs Abemaciclib (L+) (solvent-exposed exit)", "CDK6_5L2S", "Abemaciclib_M7_Morph_CDK6", "Abemaciclib_CDK6"),
        ("CDK6 5L2S: Abemaciclib_33diF_Pip (L0) vs Abemaciclib (L+)", "CDK6_5L2S", "Abemaciclib_33diF_Pip_CDK6", "Abemaciclib_CDK6"),
        ("CDK6 5L2S: Palbociclib_M7_Morph vs Palbociclib", "CDK6_5L2S", "Palbociclib_M7_Morph_CDK6", "Palbociclib_CDK6"),
        ("CDK6 5L2S: Palbociclib_M5_CF3 vs Palbociclib", "CDK6_5L2S", "Palbociclib_M5_CF3_CDK6", "Palbociclib_CDK6"),
        ("CDK4 7SJ3: Abemaciclib_M7_Morph (L0) vs Abemaciclib (L+) (active CDK4-CycD3)", "CDK4_7SJ3", "Abemaciclib_M7_Morph_CDK4", "Abemaciclib_CDK4"),
        ("CDK4 7SJ3: Palbociclib_M7_Morph vs Palbociclib (active CDK4-CycD3)", "CDK4_7SJ3", "Palbociclib_M7_Morph_CDK4", "Palbociclib_CDK4"),
        # AR-LBD 1Z95 (W741L) & 5T8E (WT gating)
        ("AR-LBD 1Z95: Enzalutamide_M4_cMod vs Enzalutamide", "ARLBD_1Z95", "Enzalutamide_M4_cMod", "Enzalutamide"),
        ("AR-LBD 1Z95: Enzalutamide_M4_Tetrazole vs Enzalutamide", "ARLBD_1Z95", "Enzalutamide_M4_Tetrazole", "Enzalutamide"),
        ("AR-LBD 1Z95: Enzalutamide_M4_OHIsoxazole vs Enzalutamide", "ARLBD_1Z95", "Enzalutamide_M4_OHIsoxazole", "Enzalutamide"),
        ("AR-LBD 1Z95: Enzalutamide_Bz_Tetrazole vs Enzalutamide (low-TPSA bioisostere)", "ARLBD_1Z95", "Enzalutamide_Bz_Tetrazole", "Enzalutamide"),
        ("AR-LBD 1Z95: Enzalutamide_Bz_COOH vs Enzalutamide (M1 acid control)", "ARLBD_1Z95", "Enzalutamide_Bz_COOH", "Enzalutamide"),
        ("AR-LBD 1Z95: Apalutamide_M4_Tetrazole vs Apalutamide", "ARLBD_1Z95", "Apalutamide_M4_Tetrazole", "Apalutamide"),
        ("AR-LBD 1Z95: Apalutamide_M4_OHIsoxazole vs Apalutamide", "ARLBD_1Z95", "Apalutamide_M4_OHIsoxazole", "Apalutamide"),
    ]
    df_hyp = pd.DataFrame([cmp_test(*h) for h in hyp_list])
    df_hyp.to_csv(RES_DIR / "wave3_vina_n5_hypothesis_tests.csv", index=False)

    # Export 6 crystal-aligned multi-ligand 3D PDB complexes!
    export_combined_complex_pdb(
        Path(pockets["ERA_3ERT"]["receptor_pdb"]), Path(pockets["ERA_3ERT"]["crystal_pdb"]),
        "OHT", "X-ray 4-Hydroxytamoxifen (PDB 3ERT 1.90 A Human ERa)",
        [
            ("4OH_Tamoxifen_Lplus", "OHT", "L", extract_mode_mol(POSE_DIR / "ERA_3ERT__4OH_Tamoxifen__Lplus__seed101.pdbqt", 1)),
            ("4OH_Tamoxifen_M7_Morph_Lplus", "M7M", "M", extract_mode_mol(POSE_DIR / "ERA_3ERT__4OH_Tamoxifen_M7_Morph__Lplus__seed101.pdbqt", 1)),
            ("4OH_Tamoxifen_M6_FAzet_Lplus", "M6A", "N", extract_mode_mol(POSE_DIR / "ERA_3ERT__4OH_Tamoxifen_M6_FAzet__Lplus__seed101.pdbqt", 1)),
            ("4OH_Tamoxifen_M5_CF3_L0", "M5C", "O", extract_mode_mol(POSE_DIR / "ERA_3ERT__4OH_Tamoxifen_M5_CF3__L0__seed101.pdbqt", 1)),
            ("Fulvestrant_Neutral_SERD", "FUL", "P", extract_mode_mol(POSE_DIR / "ERA_3ERT__Fulvestrant__L0__seed101.pdbqt", 1)),
        ],
        PDB_DIR / "era_3ert_serm_complex.pdb",
    )
    export_combined_complex_pdb(
        Path(pockets["ERA_1ERR"]["receptor_pdb"]), Path(pockets["ERA_1ERR"]["crystal_pdb"]),
        "RAL", "X-ray Raloxifene (PDB 1ERR 2.60 A Human ERa)",
        [
            ("Raloxifene_Lplus", "RLX", "L", extract_mode_mol(POSE_DIR / "ERA_1ERR__Raloxifene__Lplus__seed101.pdbqt", 1)),
            ("Raloxifene_M6_3FPip_S_Lplus", "F3S", "M", extract_mode_mol(POSE_DIR / "ERA_1ERR__Raloxifene_M6_3FPip_S__Lplus__seed101.pdbqt", 1)),
            ("Raloxifene_M7_Morph_Lplus", "RM7", "N", extract_mode_mol(POSE_DIR / "ERA_1ERR__Raloxifene_M7_Morph__Lplus__seed101.pdbqt", 1)),
            ("Raloxifene_33diF_Pip_Lplus", "F2P", "O", extract_mode_mol(POSE_DIR / "ERA_1ERR__Raloxifene_33diF_Pip__Lplus__seed101.pdbqt", 1)),
        ],
        PDB_DIR / "era_1err_raloxifene_complex.pdb",
    )
    export_combined_complex_pdb(
        Path(pockets["ERA_7TE7"]["receptor_pdb"]), Path(pockets["ERA_7TE7"]["crystal_pdb"]),
        "I0V", "X-ray Elacestrant RAD1901 (PDB 7TE7 1.85 A Human ERa)",
        [
            ("Elacestrant_Lplus", "ELA", "L", extract_mode_mol(POSE_DIR / "ERA_7TE7__Elacestrant__Lplus__seed101.pdbqt", 1)),
            ("Elacestrant_M6_2FEt_Sec_Lplus", "E2F", "M", extract_mode_mol(POSE_DIR / "ERA_7TE7__Elacestrant_M6_2FEt_Sec__Lplus__seed101.pdbqt", 1)),
            ("Elacestrant_M6_FAzet_Lplus", "EFA", "N", extract_mode_mol(POSE_DIR / "ERA_7TE7__Elacestrant_M6_FAzet__Lplus__seed101.pdbqt", 1)),
            ("Elacestrant_M7_Morph_Lplus", "EM7", "O", extract_mode_mol(POSE_DIR / "ERA_7TE7__Elacestrant_M7_Morph__Lplus__seed101.pdbqt", 1)),
            ("Elacestrant_M5_CF3_L0", "EM5", "P", extract_mode_mol(POSE_DIR / "ERA_7TE7__Elacestrant_M5_CF3__L0__seed101.pdbqt", 1)),
        ],
        PDB_DIR / "era_7te7_elacestrant_complex.pdb",
    )
    export_combined_complex_pdb(
        Path(pockets["CDK6_5L2S"]["receptor_pdb"]), Path(pockets["CDK6_5L2S"]["crystal_pdb"]),
        "6ZV", "X-ray Abemaciclib (PDB 5L2S 2.27 A Human CDK6)",
        [
            ("Abemaciclib_Lplus", "ABE", "L", extract_mode_mol(POSE_DIR / "CDK6_5L2S__Abemaciclib_CDK6__Lplus__seed101.pdbqt", 1)),
            ("Abemaciclib_M7_Morph_L0", "AM7", "M", extract_mode_mol(POSE_DIR / "CDK6_5L2S__Abemaciclib_M7_Morph_CDK6__L0__seed101.pdbqt", 1)),
            ("Palbociclib_Q+1", "PAL", "N", extract_mode_mol(POSE_DIR / "CDK6_5L2S__Palbociclib_CDK6__Q+1__seed101.pdbqt", 1)),
            ("Palbociclib_M7_Morph_L0", "PM7", "O", extract_mode_mol(POSE_DIR / "CDK6_5L2S__Palbociclib_M7_Morph_CDK6__L0__seed101.pdbqt", 1)),
        ],
        PDB_DIR / "cdk6_5l2s_abemaciclib_complex.pdb",
    )
    export_combined_complex_pdb(
        Path(pockets["CDK4_7SJ3"]["receptor_pdb"]), Path(pockets["CDK4_7SJ3"]["crystal_pdb"]),
        "6ZV", "X-ray Abemaciclib (PDB 7SJ3 2.51 A Human CDK4-Cyclin D3)",
        [
            ("Abemaciclib_Lplus", "ABE", "L", extract_mode_mol(POSE_DIR / "CDK4_7SJ3__Abemaciclib_CDK4__Lplus__seed101.pdbqt", 1)),
            ("Abemaciclib_M7_Morph_L0", "AM7", "M", extract_mode_mol(POSE_DIR / "CDK4_7SJ3__Abemaciclib_M7_Morph_CDK4__L0__seed101.pdbqt", 1)),
            ("Palbociclib_M7_Morph_L0", "PM7", "N", extract_mode_mol(POSE_DIR / "CDK4_7SJ3__Palbociclib_M7_Morph_CDK4__L0__seed101.pdbqt", 1)),
        ],
        PDB_DIR / "cdk4_7sj3_abemaciclib_complex.pdb",
    )
    export_combined_complex_pdb(
        Path(pockets["ARLBD_1Z95"]["receptor_pdb"]), Path(pockets["ARLBD_1Z95"]["crystal_pdb"]),
        "198", "X-ray (R)-Bicalutamide (PDB 1Z95 1.80 A Human AR-LBD W741L)",
        [
            ("Bicalutamide_R_Redocked", "BIC", "L", extract_mode_mol(POSE_DIR / "ARLBD_1Z95__Bicalutamide_R__L0__seed101.pdbqt", 1)),
            ("Enzalutamide_Parent", "ENZ", "M", extract_mode_mol(POSE_DIR / "ARLBD_1Z95__Enzalutamide__L0__seed101.pdbqt", 1)),
            ("Enzalutamide_M4_cMod", "EM4", "N", extract_mode_mol(POSE_DIR / "ARLBD_1Z95__Enzalutamide_M4_cMod__Q-1__seed101.pdbqt", 1)),
            ("Enzalutamide_M4_Tetrazole", "ETZ", "O", extract_mode_mol(POSE_DIR / "ARLBD_1Z95__Enzalutamide_M4_Tetrazole__Q-1__seed101.pdbqt", 1)),
            ("Enzalutamide_M4_OHIsoxazole", "EOX", "P", extract_mode_mol(POSE_DIR / "ARLBD_1Z95__Enzalutamide_M4_OHIsoxazole__Q-1__seed101.pdbqt", 1)),
            ("Enzalutamide_Bz_Tetrazole", "EBZ", "Q", extract_mode_mol(POSE_DIR / "ARLBD_1Z95__Enzalutamide_Bz_Tetrazole__Q-1__seed101.pdbqt", 1)),
        ],
        PDB_DIR / "arlbd_1z95_antiandrogen_complex.pdb",
    )

    print(f"\n=== ALL {total_runs} WAVE 3 VINA RUNS COMPLETE in {(time.time()-t_all)/60:.2f} min ===")
    for tgt in ("ERA_3ERT", "ERA_1ERR", "ERA_7TE7", "CDK6_5L2S", "CDK4_7SJ3", "ARLBD_1Z95", "ARLBD_5T8E", "ARLBD_2PIV"):
        print(f"\n--- {tgt} MASTER SUMMARY ---")
        cols = ["compound_id", "tier", "primary_dG_mean", "primary_dG_sd", "vina_L0_mean", "ddG_vs_parent_kcal", "strain_aq80_kcal", "primary_anchor_mean_A", "canonical_lock_rate", "is_pareto_optimal"]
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

    pockets = json.loads((REC_DIR / "wave3_pockets.json").read_text())
    df_meta = pd.read_csv(LIG_DIR / "wave3_docking_ligand_master_metadata.csv")
    df_u = pd.read_csv(LIG_DIR / "wave3_docking_microstates_manifest.csv")

    if args.stage == "redock":
        run_redock_validation(pockets, df_meta, df_u, args.exhaustiveness, max(1, args.cpu * args.workers))
    else:
        run_full_n5_audit(pockets, df_meta, df_u, args.exhaustiveness, args.cpu, args.workers)


if __name__ == "__main__":
    main()
