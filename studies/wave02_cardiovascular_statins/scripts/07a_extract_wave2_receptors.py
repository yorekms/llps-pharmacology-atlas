#!/usr/bin/env python3
# /// script
# requires-python = ">=3.10"
# dependencies = [
#     "gemmi",
#     "numpy",
# ]
# ///
"""Step 1 of Wave 2 3D Docking Audit: Extract clean human crystal structures,
strip fusion proteins (T4L in 7BVQ, bRIL in 4ZUD), preserve catalytic dimer (Chains A+B in 1HWK),
export crystal reference ligands (117, FBI, CAU, OLM), and record exact pocket centers & landmarks.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Dict, List, Tuple

import gemmi
import numpy as np

ROOT = Path("/home/yorekms/.gemini/antigravity/scratch/llps-pragmatic-simulations/wave02_cv_arb_bb_statin")
REC_DIR = ROOT / "docking_audit/receptors"
REC_DIR.mkdir(parents=True, exist_ok=True)


def write_clean_polymer_pdb(
    cif_path: Path,
    chain_rules: List[Tuple[str, int, int, int]],  # (chain_id, min_res, max_res, res_offset)
    out_pdb: Path,
) -> None:
    st = gemmi.read_structure(str(cif_path))
    m = st[0]
    st_new = gemmi.Structure()
    st_new.cell = st.cell
    st_new.spacegroup_hm = st.spacegroup_hm
    m_new = gemmi.Model("1")
    total_res = 0
    for cid, rmin, rmax, offset in chain_rules:
        ch_src = m[cid]
        ch_dst = gemmi.Chain(cid)
        for res in ch_src.get_polymer():
            rnum = res.seqid.num
            if rnum < rmin or rnum > rmax:
                continue
            rc = gemmi.Residue()
            rc.name = res.name
            rc.seqid = gemmi.SeqId(rnum + offset, " ")
            seen = set()
            for a in res:
                if a.element.name == "H" or a.name in seen:
                    continue
                seen.add(a.name)
                ac = a.clone()
                ac.altloc = "\0"
                rc.add_atom(ac)
            if len(rc) > 0:
                ch_dst.add_residue(rc)
                total_res += 1
        m_new.add_chain(ch_dst)
    st_new.add_model(m_new)
    st_new.write_pdb(str(out_pdb))
    print(f"Wrote {out_pdb.name}: {total_res} polymer residues across {[c[0] for c in chain_rules]}")


def extract_ligand(cif_path: Path, chain_id: str, resname: str, out_pdb: Path) -> Tuple[List[Dict], List[float]]:
    st = gemmi.read_structure(str(cif_path))
    lig = [r for r in st[0][chain_id].get_ligands() if r.name == resname][0]
    atoms = []
    lines = []
    for idx, a in enumerate([x for x in lig if x.element.name != "H"], 1):
        atoms.append({"name": a.name, "elem": a.element.name, "xyz": [round(a.pos.x, 3), round(a.pos.y, 3), round(a.pos.z, 3)]})
        lines.append(
            f"HETATM{idx:5d} {a.name:<4s} {resname:3s} X 900    {a.pos.x:8.3f}{a.pos.y:8.3f}{a.pos.z:8.3f}  1.00 20.00          {a.element.name:>2s}"
        )
    out_pdb.write_text("\n".join(lines) + "\nEND\n")
    ctr = [round(float(x), 3) for x in np.mean([a["xyz"] for a in atoms], axis=0)]
    print(f"Extracted crystal {resname} ({len(atoms)} heavy atoms, center={ctr}) -> {out_pdb.name}")
    return atoms, ctr


def atom_xyz(pdb_path: Path, chain_id: str, resseq: int, aname: str) -> List[float]:
    st = gemmi.read_structure(str(pdb_path))
    for res in st[0][chain_id].get_polymer():
        if res.seqid.num == resseq:
            a = res.find_atom(aname, "*")
            if a:
                return [round(a.pos.x, 3), round(a.pos.y, 3), round(a.pos.z, 3)]
    raise ValueError(f"Missing {pdb_path.name} {chain_id}:{resseq}:{aname}")


def main() -> None:
    # 1. Human HMGCR catalytic dimer (1HWK Chains A+B; Atorvastatin 117 at A:2)
    hmg_raw = REC_DIR / "hmgcr_1hwk_AB_raw.pdb"
    write_clean_polymer_pdb(REC_DIR / "pdb_00001hwk.cif", [("A", 442, 861, 0), ("B", 463, 860, 0)], hmg_raw)
    _, hmg_ctr = extract_ligand(REC_DIR / "pdb_00001hwk.cif", "A", "117", REC_DIR / "crystal_117_atorvastatin.pdb")
    _, fbi_ctr = extract_ligand(REC_DIR / "pdb_00001hwl.cif", "A", "FBI", REC_DIR / "crystal_fbi_rosuvastatin.pdb")

    # 2. Human beta1-AR (7BVQ Chain A; strip N-term FLAG-T4L 884..1052, renumber -1000 -> canonical P08588 53..392)
    b1_raw = REC_DIR / "beta1ar_7bvq_A_raw.pdb"
    write_clean_polymer_pdb(REC_DIR / "pdb_00007bvq.cif", [("A", 1053, 1392, -1000)], b1_raw)
    _, b1_ctr = extract_ligand(REC_DIR / "pdb_00007bvq.cif", "A", "CAU", REC_DIR / "crystal_cau_carazolol.pdb")

    # 3. Human AT1R (4ZUD Chain A; strip N-term bRIL 1002..1106, keep canonical P30556 12..304)
    at1_raw = REC_DIR / "at1r_4zud_A_raw.pdb"
    write_clean_polymer_pdb(REC_DIR / "pdb_00004zud.cif", [("A", 12, 304, 0)], at1_raw)
    _, at1_ctr = extract_ligand(REC_DIR / "pdb_00004zud.cif", "A", "OLM", REC_DIR / "crystal_olm_olmesartan.pdb")

    pockets = {
        "HMGCR_1HWK": {
            "pdb_id": "1HWK",
            "resolution_A": 2.22,
            "organism": "Homo sapiens",
            "chains": ["A", "B"],
            "crystal_ligand": "117 (Atorvastatin)",
            "center": hmg_ctr,
            "box_size": 24.0,
            "landmarks": {
                "A_Arg590_NH1": atom_xyz(hmg_raw, "A", 590, "NH1"),
                "A_Arg590_NH2": atom_xyz(hmg_raw, "A", 590, "NH2"),
                "A_Ser684_OG": atom_xyz(hmg_raw, "A", 684, "OG"),
                "A_Asp690_OD1": atom_xyz(hmg_raw, "A", 690, "OD1"),
                "A_Lys691_NZ": atom_xyz(hmg_raw, "A", 691, "NZ"),
                "A_Lys692_NZ": atom_xyz(hmg_raw, "A", 692, "NZ"),
                "B_Glu559_OE1": atom_xyz(hmg_raw, "B", 559, "OE1"),
                "B_Glu559_OE2": atom_xyz(hmg_raw, "B", 559, "OE2"),
                "B_Ser565_OG": atom_xyz(hmg_raw, "B", 565, "OG"),
                "B_Lys735_NZ": atom_xyz(hmg_raw, "B", 735, "NZ"),
                "B_Asn755_ND2": atom_xyz(hmg_raw, "B", 755, "ND2"),
                "B_Leu853_CD1": atom_xyz(hmg_raw, "B", 853, "CD1"),
            },
            "rosuvastatin_1hwl_center_ref": fbi_ctr,
        },
        "BETA1AR_7BVQ": {
            "pdb_id": "7BVQ",
            "resolution_A": 2.50,
            "organism": "Homo sapiens (P08588, canonical numbering)",
            "chains": ["A"],
            "crystal_ligand": "CAU ((2S)-Carazolol)",
            "center": b1_ctr,
            "box_size": 24.0,
            "landmarks": {
                "A_Asp138_OD1": atom_xyz(b1_raw, "A", 138, "OD1"),
                "A_Asp138_OD2": atom_xyz(b1_raw, "A", 138, "OD2"),
                "A_Asp138_CG": atom_xyz(b1_raw, "A", 138, "CG"),
                "A_Ser228_OG": atom_xyz(b1_raw, "A", 228, "OG"),
                "A_Ser229_OG": atom_xyz(b1_raw, "A", 229, "OG"),
                "A_Ser232_OG": atom_xyz(b1_raw, "A", 232, "OG"),
                "A_Phe218_CZ": atom_xyz(b1_raw, "A", 218, "CZ"),
                "A_Trp337_CH2": atom_xyz(b1_raw, "A", 337, "CH2"),
                "A_Asn363_OD1": atom_xyz(b1_raw, "A", 363, "OD1"),
                "A_Asn363_ND2": atom_xyz(b1_raw, "A", 363, "ND2"),
                "A_Tyr367_OH": atom_xyz(b1_raw, "A", 367, "OH"),
            },
        },
        "AT1R_4ZUD": {
            "pdb_id": "4ZUD",
            "resolution_A": 2.80,
            "organism": "Homo sapiens (P30556, canonical numbering)",
            "chains": ["A"],
            "crystal_ligand": "OLM (Olmesartan)",
            "center": at1_ctr,
            "box_size": 24.0,
            "landmarks": {
                "A_Tyr35_OH": atom_xyz(at1_raw, "A", 35, "OH"),
                "A_Trp84_NE1": atom_xyz(at1_raw, "A", 84, "NE1"),
                "A_Trp84_CZ2": atom_xyz(at1_raw, "A", 84, "CZ2"),
                "A_Arg167_NH1": atom_xyz(at1_raw, "A", 167, "NH1"),
                "A_Arg167_NH2": atom_xyz(at1_raw, "A", 167, "NH2"),
                "A_Arg167_NE": atom_xyz(at1_raw, "A", 167, "NE"),
                "A_Lys199_NZ": atom_xyz(at1_raw, "A", 199, "NZ"),
                "A_Phe182_CZ": atom_xyz(at1_raw, "A", 182, "CZ"),
                "A_Ile288_CD1": atom_xyz(at1_raw, "A", 288, "CD1"),
                "A_Tyr292_OH": atom_xyz(at1_raw, "A", 292, "OH"),
            },
        },
    }
    (REC_DIR / "wave2_pockets.json").write_text(json.dumps(pockets, indent=2))
    print(f"Saved exact pocket definitions & landmarks -> {REC_DIR / 'wave2_pockets.json'}")


if __name__ == "__main__":
    main()
