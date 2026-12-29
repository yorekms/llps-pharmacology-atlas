#!/usr/bin/env python3
"""Stage 4 (Option F) CPU-Only Holo Complex Preparation:
Maps top docked clinical ASM poses (Carbamazepine in N1768D rep3 & Relutrigine/PRAX-562 in N1877S rep3)
from their OPM docking snapshot back into the exact pre-E-field unbiased MD endpoint
(03-production-unbiased/<geno>/rep3/latest.npz — the exact t=0 starting frame of the -300 mV Apo run!)
via rigid-body Kabsch alignment on unwrapped pore core CAs, reconstructs exact explicit-H 3D SDFs
preserving 100% of the Vina docked heavy-atom geometry & dihedral conformation, and verifies cavity placement.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import AllChem

WORK = Path(r"C:\Users\patel\.gemini\antigravity\scratch\SCN8A_Panel_Campaign\work")
RUNNER_DIR = Path(r"C:\Users\patel\.gemini\antigravity\scratch\SCN8A_Panel_Campaign\runner\scn8a_panel_runner")
DOCK_DIR = WORK / "06-docking"
STAGE4_DIR = DOCK_DIR / "stage4_holo_md"
STAGE4_DIR.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(RUNNER_DIR))

from panel_config import DEKA_RESIDUES, LIPID_RESNAMES, minimum_image  # noqa: E402
from run_production_hmr import circular_mean_z  # noqa: E402

CORE_RES = set(range(370, 415)) | set(range(936, 985)) | set(range(1413, 1468)) | set(range(1705, 1770))


def load_pdb_ca(pdb_path: Path) -> dict[int, np.ndarray]:
    ca: dict[int, np.ndarray] = {}
    for ln in pdb_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if ln.startswith("ATOM  ") and ln[12:16].strip() == "CA":
            ca[int(ln[22:26])] = np.array(
                [float(ln[30:38]), float(ln[38:46]), float(ln[46:54])], dtype=np.float64
            )
    return ca


def extract_model1_heavy_atoms(pdbqt_path: Path) -> list[tuple[str, str, np.ndarray]]:
    """Extract Model 1 heavy atoms (element != H) from AutoDock Vina output .pdbqt."""
    atoms: list[tuple[str, str, np.ndarray]] = []
    in_m1 = False
    el_map = {
        "OA": "O", "NA": "N", "SA": "S", "HD": "H", "A": "C",
        "CL": "Cl", "BR": "Br", "F": "F", "I": "I", "P": "P", "S": "S",
        "C": "C", "N": "N", "O": "O", "H": "H",
    }
    for ln in pdbqt_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if ln.startswith("MODEL 1"):
            in_m1 = True
        elif ln.startswith("ENDMDL") and in_m1:
            break
        elif in_m1 and ln.startswith(("ATOM  ", "HETATM")):
            an = ln[12:16].strip()
            ad = ln[77:79].strip().upper() if len(ln) >= 78 else "C"
            el = el_map.get(ad, ad[:2].capitalize())
            if el == "H":
                continue
            xyz = np.array([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])], dtype=np.float64)
            atoms.append((an, el, xyz))
    return atoms


def kabsch_transform(P: np.ndarray, Q: np.ndarray) -> tuple[np.ndarray, np.ndarray, float]:
    """Find R, t such that P @ R + t ~= Q (in Angstroms)."""
    pc, qc = P.mean(axis=0), Q.mean(axis=0)
    U, _, Vt = np.linalg.svd((P - pc).T @ (Q - qc))
    R = U @ Vt
    if np.linalg.det(R) < 0:
        Vt[-1, :] *= -1
        R = U @ Vt
    t = qc - pc @ R
    rmsd = float(np.sqrt(np.mean(np.sum((P @ R + t - Q) ** 2, axis=1))))
    return R, t, rmsd


def load_reference_mol(drug_name: str) -> Chem.Mol:
    """Locate pre-protonated pH 7.4 reference molecule from 17-drug or expanded-35 SDFs."""
    sdf_candidates = [
        DOCK_DIR / "ligands" / "scn8a_clinical_asm_ph74_final.sdf",
        DOCK_DIR / "ligands" / "expanded35" / "scn8a_expanded18_ph74_final.sdf",
    ]
    for sdf in sdf_candidates:
        if not sdf.is_file():
            continue
        for m in Chem.SDMolSupplier(str(sdf), removeHs=False):
            if m is not None and m.HasProp("_Name") and m.GetProp("_Name").strip() == drug_name:
                return Chem.Mol(m)
    raise FileNotFoundError(f"Could not find reference molecule '{drug_name}' in ligand SDFs")


def reconstruct_exact_docked_sdf(
    heavy_atoms_box: list[tuple[str, str, np.ndarray]],
    ref_mol_h: Chem.Mol,
    drug_name: str,
) -> Chem.Mol:
    """Build exact explicit-H RDKit Mol keeping 100% of docked Vina heavy-atom 3D coordinates."""
    pdb_lines = []
    for idx_a, (aname, elem, xyz) in enumerate(heavy_atoms_box, start=1):
        nm = f"{elem}{idx_a}"
        nm_f = f" {nm:<3s}" if len(nm) < 4 else nm[:4]
        pdb_lines.append(
            f"HETATM{idx_a:5d} {nm_f:4s} LIG L   1    {xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}  1.00  0.00          {elem:>2s}\n"
        )
    pdb_lines.append("END\n")
    docked_heavy = Chem.MolFromPDBBlock("".join(pdb_lines), sanitize=False, removeHs=True)
    if docked_heavy is None:
        raise RuntimeError(f"RDKit failed to parse docked heavy-atom PDB block for {drug_name}")

    ref_no_h = Chem.RemoveHs(Chem.Mol(ref_mol_h))
    matched = AllChem.AssignBondOrdersFromTemplate(ref_no_h, docked_heavy)
    Chem.SanitizeMol(matched)
    Chem.AssignStereochemistryFrom3D(matched)

    # Add explicit hydrogens with ideal 3D geometry and relax ONLY H atoms (heavy atoms strictly frozen!)
    mol_h = Chem.AddHs(matched, addCoords=True)
    mol_h.SetProp("_Name", drug_name)

    mmff_props = AllChem.MMFFGetMoleculeProperties(mol_h, mmffVariant="MMFF94s")
    if mmff_props is not None:
        ff = AllChem.MMFFGetMoleculeForceField(mol_h, mmff_props)
        if ff is not None:
            for a in mol_h.GetAtoms():
                if a.GetAtomicNum() > 1:
                    ff.MMFFAddPositionConstraint(a.GetIdx(), 0.0, 1e6)
            ff.Initialize()
            ff.Minimize(maxIts=500)

    # Double-check zero heavy-atom drift relative to Vina docked coordinates
    conf = mol_h.GetConformer()
    max_drift = 0.0
    for idx_a, (_, _, xyz_ref) in enumerate(heavy_atoms_box):
        p = conf.GetAtomPosition(idx_a)
        d = float(np.linalg.norm(np.array([p.x, p.y, p.z]) - xyz_ref))
        max_drift = max(max_drift, d)
    if max_drift > 0.02:
        raise RuntimeError(f"Heavy-atom drift too large ({max_drift:.4f} A) during H-relaxation for {drug_name}")

    # Assign unique PDB atom info so OpenMM Topology names are deterministic
    elem_counts: dict[str, int] = {}
    for a in mol_h.GetAtoms():
        sym = a.GetSymbol().upper()
        elem_counts[sym] = elem_counts.get(sym, 0) + 1
        aname = f"{sym}{elem_counts[sym]}"[:4]
        info = Chem.AtomPDBResidueInfo()
        info.SetName(f" {aname:<3s}" if len(aname) < 4 else aname)
        info.SetResidueName("LIG")
        info.SetResidueNumber(1)
        info.SetChainId("L")
        info.SetIsHeteroAtom(True)
        a.SetMonomerInfo(info)

    return mol_h


def main():
    raw_csv = DOCK_DIR / "expanded35" / "stage2_expanded35_raw_3367.csv"
    if not raw_csv.is_file():
        raw_csv = DOCK_DIR / "stage2_ensemble_docking_raw_1638.csv"
    raw = pd.read_csv(raw_csv)

    targets = [
        {"tag": "N1768D_rep3_Carbamazepine", "geno": "N1768D", "rep": 3, "drug": "Carbamazepine"},
        {"tag": "N1877S_rep3_Relutrigine",   "geno": "N1877S", "rep": 3, "drug": "Relutrigine"},
    ]

    manifest = []
    for spec in targets:
        g, rep, drug = spec["geno"], spec["rep"], spec["drug"]
        sub = raw[
            (raw["genotype"] == g)
            & (raw["replica"] == rep)
            & (raw["site"] == "Pore")
            & (raw["compound_id"] == drug)
        ]
        if sub.empty:
            raise RuntimeError(f"No docking rows found for {spec}")
        best = sub.sort_values("vina_top1_kcal").iloc[0]

        rec_ca = load_pdb_ca(Path(best["rec_pdb"]))

        # Use the exact pre-E-field unbiased endpoint (same t=0 frame as Apo -300 mV run!)
        start_npz = WORK / "03-production-unbiased" / g / f"rep{rep}" / "latest.npz"
        sub_meta = np.load(
            WORK / "04-production-efield" / "efield_-300mV" / g / f"rep{rep}" / "subset_atoms.npz",
            allow_pickle=False,
        )
        with np.load(start_npz, allow_pickle=False) as eq_npz:
            pos_nm = np.asarray(eq_npz["xyz_nm"], dtype=np.float64)
            box_nm = np.asarray(eq_npz["box_nm"], dtype=np.float64)

        L_nm = np.diag(box_nm)
        L_a = L_nm * 10.0

        full_idx = sub_meta["full_atom_indices"]
        an = sub_meta["atom_name"]
        ri = sub_meta["residue_id"]
        el = sub_meta["element"]
        rn = sub_meta["residue_name"]

        # Unwrap core CA atoms cleanly around DEKA residue 370 using exact box_nm!
        ca_raw: dict[int, np.ndarray] = {}
        for k in range(len(full_idx)):
            if str(an[k]).strip() == "CA" and str(rn[k]).strip() not in LIPID_RESNAMES:
                rid = int(ri[k])
                if rid in CORE_RES:
                    ca_raw[rid] = pos_nm[int(full_idx[k])] * 10.0
        ref_pos = ca_raw[370].copy()
        ca_box = {
            rid: ref_pos + minimum_image(p - ref_pos, L_a)
            for rid, p in ca_raw.items()
        }

        common = sorted(set(rec_ca.keys()) & set(ca_box.keys()))
        P = np.array([rec_ca[r] for r in common])
        Q = np.array([ca_box[r] for r in common])
        R, t, rmsd = kabsch_transform(P, Q)

        heavy_opm = extract_model1_heavy_atoms(Path(best["out_pdbqt"]))
        heavy_box = [(aname, elem, xyz_opm @ R + t) for aname, elem, xyz_opm in heavy_opm]

        ref_mol_h = load_reference_mol(drug)
        mol_box_h = reconstruct_exact_docked_sdf(heavy_box, ref_mol_h, drug)

        out_sdf = STAGE4_DIR / f"holo_{spec['tag']}_box.sdf"
        out_pdb = STAGE4_DIR / f"holo_{spec['tag']}_box.pdb"
        w = Chem.SDWriter(str(out_sdf))
        w.write(mol_box_h)
        w.close()
        Chem.MolToPDBFile(mol_box_h, str(out_pdb))

        # Verify cavity placement (z_rel vs DEKA center & F1754, r_xy vs DEKA axis, min protein & F1754 distances)
        lig_heavy = np.array([xyz for _, _, xyz in heavy_box], dtype=np.float64)
        lc_nm = lig_heavy.mean(axis=0) * 0.1

        # Note: in OPM/packed membrane convention bilayer midplane sits at z_mid ~ 0 nm (DEKA at +0.89 nm)
        deka_pts_nm = np.array([ca_box[r] * 0.1 for r in DEKA_RESIDUES], dtype=np.float64)
        pore_xy_nm = deka_pts_nm[:, :2].mean(axis=0)
        deka_z_nm = float(deka_pts_nm[:, 2].mean())
        lig_xy_rel_nm = minimum_image(lc_nm[:2] - pore_xy_nm, L_nm[:2])
        lig_r_xy_a = float(np.hypot(lig_xy_rel_nm[0], lig_xy_rel_nm[1]) * 10.0)
        lig_z_below_deka_a = float(minimum_image(np.array([lc_nm[2] - deka_z_nm]), np.array([L_nm[2]]))[0] * 10.0)
        lig_z_rel_a = lig_z_below_deka_a + 9.0  # approximate bilayer-midplane z_rel (DEKA sits at +9.0 A)

        prot_heavy_idx = [
            int(full_idx[k])
            for k in range(len(full_idx))
            if str(el[k]).strip() not in ("H", "Na", "Cl") and str(rn[k]).strip() not in LIPID_RESNAMES
        ]
        f1754_heavy_idx = [
            int(full_idx[k])
            for k in range(len(full_idx))
            if int(ri[k]) == 1754 and str(el[k]).strip() != "H" and str(rn[k]).strip() not in LIPID_RESNAMES
        ]

        prot_pts = pos_nm[prot_heavy_idx] * 10.0
        lc_a = lig_heavy.mean(axis=0)
        prot_unw = lc_a + minimum_image(prot_pts - lc_a, L_a)
        near_p = prot_unw[np.linalg.norm(prot_unw - lc_a, axis=1) < 15.0]
        min_prot_dist = float(np.linalg.norm(lig_heavy[:, None, :] - near_p[None, :, :], axis=2).min())

        f1754_pts = pos_nm[f1754_heavy_idx] * 10.0
        f1754_unw = lc_a + minimum_image(f1754_pts - lc_a, L_a)
        f1754_min_dist = float(np.linalg.norm(lig_heavy[:, None, :] - f1754_unw[None, :, :], axis=2).min())

        rec = {
            "tag": spec["tag"],
            "genotype": g,
            "replica": rep,
            "drug": drug,
            "formal_charge": int(Chem.GetFormalCharge(mol_box_h)),
            "num_atoms": int(mol_box_h.GetNumAtoms()),
            "num_heavy_atoms": int(mol_box_h.GetNumHeavyAtoms()),
            "source_snap": str(best["snap_id"]),
            "source_vina_kcal": float(best["vina_top1_kcal"]),
            "core_ca_fit_rmsd_A": round(rmsd, 2),
            "min_prot_heavy_dist_A": round(min_prot_dist, 2),
            "f1754_min_dist_A": round(f1754_min_dist, 2),
            "lig_z_rel_A": round(lig_z_rel_a, 2),
            "lig_r_xy_A": round(lig_r_xy_a, 2),
            "holo_ligand_box_sdf": str(out_sdf),
            "holo_ligand_box_pdb": str(out_pdb),
            "start_npz": str(start_npz),
            "packed_dir": str(WORK / "01-assembled" / g),
            "status": "READY_FOR_GPU_HOLO_MD",
        }
        manifest.append(rec)
        print(
            f"Prepared {spec['tag']:26s} | Vina={best['vina_top1_kcal']:6.2f} | "
            f"CA-RMSD={rmsd:.2f} A | z_rel={lig_z_rel_a:+.1f} A | r_xy={lig_r_xy_a:.1f} A | "
            f"F1754={f1754_min_dist:.2f} A | minProt={min_prot_dist:.2f} A -> {out_sdf.name}",
            flush=True,
        )

    (STAGE4_DIR / "stage4_holo_prep_manifest.json").write_text(
        json.dumps(manifest, indent=2) + "\n", encoding="utf-8"
    )
    print(f"DONE Stage 4 CPU prep -> {STAGE4_DIR}", flush=True)


if __name__ == "__main__":
    main()
