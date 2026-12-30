# /// script
# requires-python = ">=3.10"
# dependencies = [
#     "numpy",
#     "pandas",
#     "rdkit",
#     "scipy",
# ]
# ///
"""Stage C: Biophysical Reality-Check Engine for S1P vs. Controls on hNav1.6.
Computes on the top docked poses across all 8 functional sites:
  1. Matched-state MMFF94s Bound Conformational Strain (dE_strain = E_bound_local - E_free_global_min)
     using a 50-conformer ETKDGv3 free ensemble of the exact pH 7.4 stereoisomer.
  2. Rotational Entropy Penalty (-TdS_rot = +0.65 kcal/mol x RotB) & Ligand Efficiency (LE).
  3. Distance-Dependent Dielectric Electrostatic Energy (eps(r) = 4r, AutoDock4-style) between
     ligand formal/Gasteiger charges and receptor Arg/Lys/Asp/Glu sidechains — explicitly testing
     whether Vina's charge-agnostic scoring missed a phosphate-to-VSD-arginine salt-bridge attraction!
  4. AutoDock Vina v1.2.7 --scoring vinardo --score_only cross-scoring check.
  5. Pore Steric Occlusion Audit (does a Pore/S6-bound pose physically block hydrated Na+ permeation?).
"""
from __future__ import annotations

import json
import math
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import AllChem
from scipy.spatial import cKDTree

STUDY = Path(r"C:\Users\patel\.gemini\antigravity\scratch\SCN8A_Panel_Campaign\work\06-docking\s1p_study")
LIG_CSV = STUDY / "ligands" / "s1p_panel_15ligands_master.csv"
RAW_A = STUDY / "results" / "stageA_8site_wt_raw_480.csv"
OUT_DIR = STUDY / "results"

# Standard physiological formal charges on protein sidechain terminal heavy atoms
PROT_CHARGE_ATOMS = {
    ("ARG", "NH1"): +0.5, ("ARG", "NH2"): +0.5,
    ("LYS", "NZ"):  +1.0,
    ("ASP", "OD1"): -0.5, ("ASP", "OD2"): -0.5,
    ("GLU", "OE1"): -0.5, ("GLU", "OE2"): -0.5,
}
COULOMB_K = 332.0636  # kcal*A / (mol*e^2)


def load_charged_protein_atoms(pdb_path: Path) -> tuple[np.ndarray, np.ndarray, list[str]]:
    pts, qs, labels = [], [], []
    for line in pdb_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if not line.startswith("ATOM  "):
            continue
        rn = line[17:20].strip()
        an = line[12:16].strip()
        if (rn, an) in PROT_CHARGE_ATOMS:
            ri = int(line[22:26])
            pts.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
            qs.append(PROT_CHARGE_ATOMS[(rn, an)])
            labels.append(f"{rn}{ri}:{an}")
    return np.array(pts, dtype=float), np.array(qs, dtype=float), labels


def parse_pdbqt_model1_all(pdbqt_path: Path) -> tuple[np.ndarray, np.ndarray, list[str]]:
    """Return heavy-atom coordinates, PDBQT Gasteiger charges, and elements from MODEL 1."""
    pts, qs, els = [], [], []
    in_m1 = False
    for line in pdbqt_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if line.startswith("MODEL 1"):
            in_m1 = True
        elif line.startswith("ENDMDL") and in_m1:
            break
        elif in_m1 and line.startswith(("ATOM  ", "HETATM")):
            ad = line[77:79].strip().upper() if len(line) >= 78 else ""
            if ad in ("H", "HD"):
                continue
            pts.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
            try:
                q = float(line[70:76])
            except Exception:
                q = 0.0
            qs.append(q)
            els.append(ad)
    return np.array(pts, dtype=float), np.array(qs, dtype=float), els


def compute_free_min_mmff(smiles: str, n_confs: int = 35) -> tuple[float, Chem.Mol, str]:
    """Compute water-screened (eps=78.4) MMFF94s free-state global minimum so zwitterionic
    headgroups (S1P, FTY720-P, LPC) do not collapse into artificial gas-phase salt-bridge hairpins."""
    mol = Chem.MolFromSmiles(smiles)
    mol_h = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = 42
    params.useSmallRingTorsions = True
    params.useMacrocycleTorsions = True
    cids = list(AllChem.EmbedMultipleConfs(mol_h, numConfs=n_confs, params=params))
    if not cids:
        params.useRandomCoords = True
        cids = list(AllChem.EmbedMultipleConfs(mol_h, numConfs=n_confs, params=params))
    props = AllChem.MMFFGetMoleculeProperties(mol_h, mmffVariant="MMFF94s")
    if props is not None:
        props.SetMMFFDielectricConstant(78.4)
    ff_name = "MMFF94s_aq78" if props is not None else "UFF"
    best_e = float("inf")
    for cid in cids:
        ff = AllChem.MMFFGetMoleculeForceField(mol_h, props, confId=cid) if props is not None else AllChem.UFFGetMoleculeForceField(mol_h, confId=cid)
        ff.Minimize(maxIts=500)
        e = ff.CalcEnergy()
        if e < best_e:
            best_e = e
    return float(best_e), mol_h, ff_name


def compute_bound_strain_from_pdbqt(mol_template_h: Chem.Mol, pdbqt_path: Path, free_min_e: float) -> tuple[float, float]:
    """Map docked MODEL 1 heavy-atom coordinates onto the exact protonated RDKit graph via
    PDBQT connectivity/order or RDKit PDB block, relax hydrogens + gently restrain heavy atoms (10 kcal/mol/A^2),
    and compute dE_strain = E_bound_relaxed - E_free_min.
    """
    # Extract MODEL 1 lines as clean PDB (stripping ROOT/BRANCH/TORSDOF/charges) for RDKit bond-order assignment
    pdb_lines = []
    in_m1 = False
    for line in pdbqt_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if line.startswith("MODEL 1"):
            in_m1 = True
        elif line.startswith("ENDMDL") and in_m1:
            break
        elif in_m1 and line.startswith(("ATOM  ", "HETATM")):
            ad = line[77:79].strip().upper() if len(line) >= 78 else ""
            if ad in ("H", "HD"):
                continue
            el_map = {"OA": "O", "NA": "N", "SA": "S", "HD": "H", "A": "C", "BR": "Br", "CL": "Cl"}
            el = el_map.get(ad, ad[:1])
            pdb_lines.append(f"{line[:54]}  1.00  0.00          {el:>2s}")
    pdb_block = "\n".join(pdb_lines) + "\nEND\n"
    raw_pose = Chem.MolFromPDBBlock(pdb_block, sanitize=False, removeHs=True)
    if raw_pose is None:
        return np.nan, np.nan

    # Assign bond orders & formal charges from template
    tmpl_no_h = Chem.RemoveHs(mol_template_h)
    try:
        Chem.SanitizeMol(raw_pose, Chem.SanitizeFlags.SANITIZE_ALL ^ Chem.SanitizeFlags.SANITIZE_PROPERTIES)
    except Exception:
        pass
    try:
        pose_assigned = AllChem.AssignBondOrdersFromTemplate(tmpl_no_h, raw_pose)
        pose_h = Chem.AddHs(pose_assigned, addCoords=True)
    except Exception:
        # Fallback: direct coordinate copy if atom count matches template
        if raw_pose.GetNumAtoms() != tmpl_no_h.GetNumAtoms():
            return np.nan, np.nan
        pose_h = Chem.Mol(mol_template_h)
        conf_src = raw_pose.GetConformer()
        conf_dst = pose_h.GetConformer()
        for i in range(raw_pose.GetNumAtoms()):
            conf_dst.SetAtomPosition(i, conf_src.GetAtomPosition(i))

    props = AllChem.MMFFGetMoleculeProperties(pose_h, mmffVariant="MMFF94s")
    if props is not None:
        props.SetMMFFDielectricConstant(78.4)
    ff = AllChem.MMFFGetMoleculeForceField(pose_h, props) if props is not None else AllChem.UFFGetMoleculeForceField(pose_h)
    if ff is None:
        return np.nan, np.nan
    # Constrained local relaxation: tether heavy atoms (0.25 A flat bottom, 25 kcal/mol/A^2) so pose stays exact while resolving H/bond lengths
    for atom in pose_h.GetAtoms():
        if atom.GetAtomicNum() > 1:
            if props is not None:
                ff.MMFFAddPositionConstraint(atom.GetIdx(), 0.25, 25.0)
            else:
                ff.UFFAddPositionConstraint(atom.GetIdx(), 0.25, 25.0)
    ff.Minimize(maxIts=400)
    # Re-evaluate unrestrained internal energy at the relaxed bound geometry!
    ff_eval = AllChem.MMFFGetMoleculeForceField(pose_h, props) if props is not None else AllChem.UFFGetMoleculeForceField(pose_h)
    e_bound = float(ff_eval.CalcEnergy())
    strain = max(0.0, e_bound - free_min_e)
    return round(e_bound, 2), round(strain, 2)


def formal_ligand_charges(smiles: str, pdbqt_path: Path) -> tuple[np.ndarray, np.ndarray]:
    """Return formal-charge sites on docked ligand MODEL 1 heavy atoms (e.g., phosphate O-, NH3+)
    and also PDBQT Gasteiger charges for screened Coulomb evaluation."""
    pts, g_qs, ads = parse_pdbqt_model1_all(pdbqt_path)
    # Assign exact formal charges by element/topology for phosphate & protonated amine
    f_qs = np.zeros(len(pts), dtype=float)
    mol = Chem.MolFromSmiles(smiles)
    net_q = Chem.GetFormalCharge(mol)
    p_idxs = [i for i, a in enumerate(ads) if a == "P"]
    n_idxs = [i for i, a in enumerate(ads) if a in ("N", "NA")]
    if p_idxs:
        p_xyz = pts[p_idxs[0]]
        po_idxs = [i for i, a in enumerate(ads) if a in ("O", "OA") and np.linalg.norm(pts[i] - p_xyz) <= 1.85]
        # Total phosphate formal charge: -2 for S1P_dianion/FTY720_P/LPA_18_1, -1 for S1P_zwitterion/LPC_16_0
        has_pos_n = any(a.GetFormalCharge() > 0 for a in mol.GetAtoms() if a.GetAtomicNum() == 7)
        phos_q = net_q - (1.0 if has_pos_n else 0.0)
        if po_idxs:
            for i in po_idxs:
                f_qs[i] = phos_q / len(po_idxs)
        if has_pos_n and n_idxs:
            f_qs[n_idxs[0]] = +1.0
    elif net_q != 0 and n_idxs:
        for i in n_idxs:
            f_qs[i] = float(net_q) / len(n_idxs)
    return pts, f_qs


def compute_screened_coulomb(lig_pts: np.ndarray, lig_fq: np.ndarray,
                             prot_pts: np.ndarray, prot_q: np.ndarray, cutoff: float = 12.0) -> tuple[float, float, float]:
    """Screened distance-dependent dielectric eps(r) = 4*r Coulombic interaction energy (kcal/mol)
    between formal ligand charges and receptor Arg/Lys/Asp/Glu sidechains.
    Returns (E_total_elec, E_attractive_pos_res, E_repulsive_neg_res).
    """
    if np.all(np.abs(lig_fq) < 1e-6):
        return 0.0, 0.0, 0.0
    e_tot, e_pos, e_neg = 0.0, 0.0, 0.0
    for i in range(len(lig_pts)):
        qi = lig_fq[i]
        if abs(qi) < 1e-6:
            continue
        diff = prot_pts - lig_pts[i]
        dists = np.linalg.norm(diff, axis=1)
        mask = (dists > 1.5) & (dists <= cutoff)
        if not np.any(mask):
            continue
        r = np.maximum(dists[mask], 2.5)  # soft contact floor
        # eps(r) = 4*r => E = 332.0636 * qi * qj / (4 * r^2)
        e_pair = COULOMB_K * qi * prot_q[mask] / (4.0 * r * r)
        e_tot += float(np.sum(e_pair))
        e_pos += float(np.sum(e_pair[prot_q[mask] > 0]))
        e_neg += float(np.sum(e_pair[prot_q[mask] < 0]))
    return round(e_tot, 2), round(e_pos, 2), round(e_neg, 2)


def vinardo_rescore(rec_pdbqt: str, pose_pdbqt: Path) -> tuple[float, float, float]:
    """Extract MODEL 1 into a temp single-pose PDBQT and run Vina v1.2.7 --scoring vinardo --autobox --score_only.
    Returns (vinardo_total_kcal, vinardo_inter_kcal, vinardo_tors_kcal)."""
    lines = []
    in_m1 = False
    for ln in pose_pdbqt.read_text(encoding="utf-8", errors="ignore").splitlines():
        if ln.startswith("MODEL 1"):
            in_m1 = True
        elif ln.startswith("ENDMDL") and in_m1:
            break
        elif in_m1:
            lines.append(ln)
    tmp_p = pose_pdbqt.with_suffix(".m1.tmp.pdbqt")
    tmp_p.write_text("\n".join(lines) + "\n", encoding="utf-8")
    v_tot, v_inter, v_tors = np.nan, np.nan, np.nan
    try:
        r = subprocess.run(
            ["vina", "--receptor", rec_pdbqt, "--ligand", str(tmp_p), "--scoring", "vinardo", "--autobox", "--score_only", "--cpu", "1"],
            capture_output=True, text=True,
        )
        for ln in r.stdout.splitlines():
            if "Estimated Free Energy of Binding" in ln:
                v_tot = round(float(ln.split(":")[-1].strip().split()[0]), 3)
            elif "(1) Final Intermolecular Energy" in ln:
                v_inter = round(float(ln.split(":")[-1].strip().split()[0]), 3)
            elif "(3) Torsional Free Energy" in ln:
                v_tors = round(float(ln.split(":")[-1].strip().split()[0]), 3)
    finally:
        tmp_p.unlink(missing_ok=True)
    return v_tot, v_inter, v_tors


def main():
    lig_df = pd.read_csv(LIG_CSV).set_index("compound_id")
    raw_df = pd.read_csv(RAW_A)

    # Precompute 50-conformer MMFF94s global free minimum for all 15 ligands
    print("Computing 50-conformer ETKDGv3 + MMFF94s free-state global minima for all 15 ligands...", flush=True)
    free_cache = {}
    for cid, row in lig_df.iterrows():
        e_min, mol_h, ff_name = compute_free_min_mmff(str(row["protonated_smiles"]), n_confs=50)
        free_cache[cid] = (e_min, mol_h, ff_name)
        print(f"  {cid:16s} | q={int(row['net_charge_pH74']):+d} | RotB={int(row['RotB']):2d} | {ff_name} E_free_min={e_min:8.2f} kcal/mol", flush=True)

    # Preload receptor charged atoms
    prot_cache = {}
    for rec_pdb in raw_df["rec_pdb"].unique():
        prot_cache[rec_pdb] = load_charged_protein_atoms(Path(rec_pdb))

    # Evaluate on the BEST WT MD pose for every (site, compound_id) pair (8 sites x 15 ligands = 120 top complexes!)
    md_df = raw_df[raw_df["genotype"] == "WT"].copy()
    rows = []
    for (site, cid), grp in md_df.groupby(["site", "compound_id"]):
        best = grp.sort_values("vina_top1_kcal").iloc[0]
        pose_p = Path(best["out_pdbqt"])
        rec_pdb = str(best["rec_pdb"])
        rec_pdbqt = rec_pdb.replace(".pdb", ".pdbqt")
        e_free, mol_h, ff_name = free_cache[cid]
        smi_p = str(lig_df.loc[cid, "protonated_smiles"])
        rotb = int(lig_df.loc[cid, "RotB"])
        ha = int(lig_df.loc[cid, "HeavyAtoms"])

        e_bound, d_strain = compute_bound_strain_from_pdbqt(mol_h, pose_p, e_free)
        l_pts, l_fq = formal_ligand_charges(smi_p, pose_p)
        p_pts, p_q, _ = prot_cache[rec_pdb]
        e_elec, e_pos, e_neg = compute_screened_coulomb(l_pts, l_fq, p_pts, p_q)
        dg_vinardo, v_inter, v_tors = vinardo_rescore(rec_pdbqt, pose_p)

        dg_vina = float(best["vina_top1_kcal"])
        tds_rot = round(0.65 * rotb, 2)
        dg_strain_adj = round(dg_vina + d_strain, 2) if np.isfinite(d_strain) else np.nan
        # Pore occlusion verdict (only meaningful in Pore_Site2 / S6_Gate_SiteBIG)
        r_min = float(best["pose_r_min_axis"])
        f_lum = float(best["frac_atoms_in_lumen_r4A"])
        if site in ("Pore_Site2", "S6_Gate_SiteBIG"):
            occ = "PORE_OCCLUDING (blocks Na+)" if (r_min < 2.5 or f_lum >= 0.25) else ("PERIPHERAL_WEDGE (open lumen)" if r_min >= 3.5 else "PARTIAL_EDGE")
        else:
            occ = "EXTRA_PORE_ALLOSTERIC"

        rows.append({
            "site": site,
            "compound_id": cid,
            "ligand_class": str(lig_df.loc[cid, "ligand_class"]),
            "net_charge_pH74": int(lig_df.loc[cid, "net_charge_pH74"]),
            "RotB": rotb,
            "HeavyAtoms": ha,
            "best_snap": str(best["snap_id"]),
            "vina_kcal": round(dg_vina, 3),
            "vinardo_kcal": dg_vinardo,
            "vinardo_inter_kcal": v_inter,
            "vinardo_tors_kcal": v_tors,
            "LE_vina": round(-dg_vina / ha, 3),
            "dE_strain_kcal": d_strain,
            "TdS_rot_penalty_kcal": tds_rot,
            "dG_plus_strain_kcal": dg_strain_adj,
            "E_elec_formal_eps4r_kcal": e_elec,
            "E_elec_vs_ArgLys_kcal": e_pos,
            "E_elec_vs_AspGlu_kcal": e_neg,
            "pose_r_min_axis_A": r_min,
            "frac_atoms_lumen_r4A": f_lum,
            "pore_occlusion_class": occ,
            "phos_nearest_RK_res": str(best["phos_nearest_RK_res"]) if pd.notna(best["phos_nearest_RK_res"]) else "",
            "phos_nearest_RK_dist_A": best["phos_nearest_RK_dist_A"],
        })

    out_df = pd.DataFrame(rows)
    out_df.to_csv(OUT_DIR / "stageC_strain_electrostatics_vinardo_120.csv", index=False)

    print("\n=== STAGE C: S1P (DIANION & ZWITTERION) ACROSS ALL 8 NAV1.6 SITES ===")
    s1p_sub = out_df[out_df["compound_id"].isin(["S1P_dianion", "S1P_zwitterion"])].sort_values(["compound_id", "vina_kcal"])
    print(s1p_sub[["compound_id", "site", "vina_kcal", "vinardo_kcal", "vinardo_inter_kcal", "vinardo_tors_kcal", "LE_vina", "dE_strain_kcal", "E_elec_formal_eps4r_kcal", "phos_nearest_RK_res", "phos_nearest_RK_dist_A", "pore_occlusion_class"]].to_string(index=False))

    print("\n=== STAGE C: HEAD-TO-HEAD AT TOP S1P SITE vs ALL CONTROLS ===")
    best_site = out_df[out_df["compound_id"] == "S1P_dianion"].sort_values("vina_kcal").iloc[0]["site"]
    sub = out_df[out_df["site"] == best_site].sort_values("vina_kcal")
    print(f"Best site for S1P_dianion = {best_site}:")
    print(sub[["compound_id", "ligand_class", "net_charge_pH74", "RotB", "vina_kcal", "vinardo_kcal", "vinardo_tors_kcal", "LE_vina", "dE_strain_kcal", "E_elec_formal_eps4r_kcal", "pore_occlusion_class"]].to_string(index=False))


if __name__ == "__main__":
    main()
