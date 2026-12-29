#!/usr/bin/env python3
# /// script
# requires-python = ">=3.10"
# dependencies = [
#     "gemmi",
#     "numpy",
# ]
# ///
"""Step 1 of Wave 3 3D Docking Pareto Audit:
Extract clean human crystal receptor polymers and co-crystal ligands across all three
nuclear-receptor oncology target families:
  1. Human ERa LBD Antagonist Ensemble:
     - 3ERT (1.90 A, WT, OHT 4-hydroxytamoxifen)
     - 1ERR (2.60 A, WT, RAL raloxifene; CCS381 -> canonical CYS)
     - 7TE7 (1.85 A, ERa L536S, I0V Elacestrant / RAD1901; replaces agonist 7RKE)
  2. Human CDK6 & CDK4 Abemaciclib Co-Crystal Pair:
     - 5L2S (2.27 A, WT CDK6, 6ZV Abemaciclib)
     - 7SJ3 (2.51 A, WT CDK4-Cyclin D3, 6ZV Abemaciclib; TPO172 -> THR, ACE1 stripped; replaces apo 2W96)
  3. Human AR-LBD WT + Expanded Nonsteroidal Antiandrogen Ensemble:
     - 2PIV (1.95 A, WT AR-LBD, DHT)
     - 5T8E (2.71 A, WT AR-LBD, 77U nonsteroidal benzonitrile SARM)
     - 1Z95 (1.80 A, W741L AR-LBD, 198 (R)-Bicalutamide expanded antiandrogen pocket)
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Dict, List, Tuple

import gemmi
import numpy as np

ROOT = Path("/home/yorekms/.gemini/antigravity/scratch/llps-pragmatic-simulations/wave03_nuclear_receptor_oncology")
REC_DIR = ROOT / "docking_audit/receptors"
REC_DIR.mkdir(parents=True, exist_ok=True)

NONSTD_MAP = {
    "CCS": ("CYS", {"N", "CA", "C", "O", "CB", "SG"}),
    "TPO": ("THR", {"N", "CA", "C", "O", "CB", "OG1", "CG2"}),
}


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
            rname = res.name
            allowed_atoms = None
            if rname == "ACE":
                continue
            if rname in NONSTD_MAP:
                rname, allowed_atoms = NONSTD_MAP[rname]
            rc = gemmi.Residue()
            rc.name = rname
            rc.seqid = gemmi.SeqId(rnum + offset, " ")
            seen = set()
            for a in res:
                if a.element.name == "H" or a.name in seen:
                    continue
                if allowed_atoms is not None and a.name not in allowed_atoms:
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


def extract_ligand(cif_path: Path, chain_id: str, resname: str, out_pdb: Path) -> Tuple[List[Dict], List[float], float]:
    st = gemmi.read_structure(str(cif_path))
    lig = [r for r in st[0][chain_id].get_ligands() if r.name == resname][0]
    atoms = []
    lines = []
    seen = set()
    idx = 0
    for a in lig:
        if a.element.name == "H" or a.name in seen:
            continue
        seen.add(a.name)
        idx += 1
        atoms.append({"name": a.name, "elem": a.element.name, "xyz": [round(a.pos.x, 3), round(a.pos.y, 3), round(a.pos.z, 3)]})
        lines.append(
            f"HETATM{idx:5d} {a.name:<4s} {resname:3s} X 900    {a.pos.x:8.3f}{a.pos.y:8.3f}{a.pos.z:8.3f}  1.00 20.00          {a.element.name:>2s}"
        )
    out_pdb.write_text("\n".join(lines) + "\nEND\n")
    pts = np.array([a["xyz"] for a in atoms], dtype=float)
    ctr = [round(float(x), 3) for x in pts.mean(axis=0)]
    span = float(np.max(np.linalg.norm(pts[:, None, :] - pts[None, :, :], axis=-1)))
    print(f"Extracted crystal {resname} ({len(atoms)} heavy, span={span:.2f} A, ctr={ctr}) -> {out_pdb.name}")
    return atoms, ctr, round(span, 2)


def atom_xyz(pdb_path: Path, chain_id: str, resseq: int, aname: str) -> List[float]:
    st = gemmi.read_structure(str(pdb_path))
    for res in st[0][chain_id]:
        if res.seqid.num == resseq:
            a = res.find_atom(aname, "*")
            if a:
                return [round(a.pos.x, 3), round(a.pos.y, 3), round(a.pos.z, 3)]
    raise ValueError(f"Missing {pdb_path.name} {chain_id}:{resseq}:{aname}")


def main() -> None:
    specs = [
        ("ERA_3ERT", "pdb_00003ert.cif", [("A", 306, 552, 0)], "A", "OHT", "era_3ert_A_raw.pdb", "crystal_oht_3ert.pdb", 1.90, "3ERT", "Homo sapiens WT ERa LBD (antagonist H12)", "OHT (4-Hydroxytamoxifen)"),
        ("ERA_1ERR", "pdb_00001err.cif", [("A", 307, 547, 0)], "A", "RAL", "era_1err_A_raw.pdb", "crystal_ral_1err.pdb", 2.60, "1ERR", "Homo sapiens WT ERa LBD (antagonist H12)", "RAL (Raloxifene)"),
        ("ERA_7TE7", "pdb_00007te7.cif", [("A", 310, 550, 0)], "A", "I0V", "era_7te7_A_raw.pdb", "crystal_i0v_7te7.pdb", 1.85, "7TE7", "Homo sapiens ERa LBD L536S (antagonist H12; replaces agonist 7RKE)", "I0V (Elacestrant / RAD1901)"),
        ("CDK6_5L2S", "pdb_00005l2s.cif", [("A", 11, 301, 0)], "A", "6ZV", "cdk6_5l2s_A_raw.pdb", "crystal_6zv_5l2s.pdb", 2.27, "5L2S", "Homo sapiens WT CDK6", "6ZV (Abemaciclib)"),
        ("CDK4_7SJ3", "pdb_00007sj3.cif", [("A", 2, 295, 0), ("B", 11, 255, 0)], "A", "6ZV", "cdk4_7sj3_AB_raw.pdb", "crystal_6zv_7sj3.pdb", 2.51, "7SJ3", "Homo sapiens WT CDK4-Cyclin D3 (replaces apo 2W96)", "6ZV (Abemaciclib)"),
        ("ARLBD_2PIV", "pdb_00002piv.cif", [("A", 670, 918, 0)], "A", "DHT", "arlbd_2piv_A_raw.pdb", "crystal_dht_2piv.pdb", 1.95, "2PIV", "Homo sapiens WT AR-LBD (steroid agonist pocket)", "DHT (5a-Dihydrotestosterone)"),
        ("ARLBD_5T8E", "pdb_00005t8e.cif", [("A", 671, 919, 0)], "A", "77U", "arlbd_5t8e_A_raw.pdb", "crystal_77u_5t8e.pdb", 2.71, "5T8E", "Homo sapiens WT AR-LBD (nonsteroidal benzonitrile SARM pocket)", "77U (Benzonitrile SARM)"),
        ("ARLBD_1Z95", "pdb_00001z95.cif", [("A", 672, 917, 0)], "A", "198", "arlbd_1z95_A_raw.pdb", "crystal_198_1z95.pdb", 1.80, "1Z95", "Homo sapiens AR-LBD W741L (expanded nonsteroidal antiandrogen pocket)", "198 ((R)-Bicalutamide)"),
    ]

    pockets: Dict[str, Dict] = {}
    for key, cif, rules, lch, lres, raw_name, crys_name, res_a, pdb_id, org, cdesc in specs:
        raw_p = REC_DIR / raw_name
        crys_p = REC_DIR / crys_name
        write_clean_polymer_pdb(REC_DIR / cif, rules, raw_p)
        _, ctr, span = extract_ligand(REC_DIR / cif, lch, lres, crys_p)

        if key.startswith("ERA_"):
            lm = {
                "A_Asp351_OD1": atom_xyz(raw_p, "A", 351, "OD1"),
                "A_Asp351_OD2": atom_xyz(raw_p, "A", 351, "OD2"),
                "A_Asp351_CG": atom_xyz(raw_p, "A", 351, "CG"),
                "A_Glu353_OE1": atom_xyz(raw_p, "A", 353, "OE1"),
                "A_Glu353_OE2": atom_xyz(raw_p, "A", 353, "OE2"),
                "A_Arg394_NH1": atom_xyz(raw_p, "A", 394, "NH1"),
                "A_Arg394_NH2": atom_xyz(raw_p, "A", 394, "NH2"),
                "A_Phe404_CZ": atom_xyz(raw_p, "A", 404, "CZ"),
                "A_His524_NE2": atom_xyz(raw_p, "A", 524, "NE2"),
                "A_His524_ND1": atom_xyz(raw_p, "A", 524, "ND1"),
            }
        elif key == "CDK6_5L2S":
            lm = {
                "A_Val101_N": atom_xyz(raw_p, "A", 101, "N"),
                "A_Val101_O": atom_xyz(raw_p, "A", 101, "O"),
                "A_Lys43_NZ": atom_xyz(raw_p, "A", 43, "NZ"),
                "A_Asp104_OD1": atom_xyz(raw_p, "A", 104, "OD1"),
                "A_Asp104_OD2": atom_xyz(raw_p, "A", 104, "OD2"),
                "A_Asp163_OD1": atom_xyz(raw_p, "A", 163, "OD1"),
                "A_Asp163_OD2": atom_xyz(raw_p, "A", 163, "OD2"),
                "A_Glu99_O": atom_xyz(raw_p, "A", 99, "O"),
            }
        elif key == "CDK4_7SJ3":
            lm = {
                "A_Val96_N": atom_xyz(raw_p, "A", 96, "N"),
                "A_Val96_O": atom_xyz(raw_p, "A", 96, "O"),
                "A_Lys35_NZ": atom_xyz(raw_p, "A", 35, "NZ"),
                "A_Asp99_OD1": atom_xyz(raw_p, "A", 99, "OD1"),
                "A_Asp99_OD2": atom_xyz(raw_p, "A", 99, "OD2"),
                "A_Asp158_OD1": atom_xyz(raw_p, "A", 158, "OD1"),
                "A_Asp158_OD2": atom_xyz(raw_p, "A", 158, "OD2"),
                "A_Glu94_O": atom_xyz(raw_p, "A", 94, "O"),
            }
        else:
            lm = {
                "A_Arg752_NH1": atom_xyz(raw_p, "A", 752, "NH1"),
                "A_Arg752_NH2": atom_xyz(raw_p, "A", 752, "NH2"),
                "A_Gln711_OE1": atom_xyz(raw_p, "A", 711, "OE1"),
                "A_Gln711_NE2": atom_xyz(raw_p, "A", 711, "NE2"),
                "A_Asn705_OD1": atom_xyz(raw_p, "A", 705, "OD1"),
                "A_Asn705_ND2": atom_xyz(raw_p, "A", 705, "ND2"),
                "A_Thr877_OG1": atom_xyz(raw_p, "A", 877, "OG1"),
                "A_Met745_SD": atom_xyz(raw_p, "A", 745, "SD"),
                "A_Phe764_CZ": atom_xyz(raw_p, "A", 764, "CZ"),
            }
            if key == "ARLBD_1Z95":
                lm["A_Leu741_CD1"] = atom_xyz(raw_p, "A", 741, "CD1")
            else:
                lm["A_Trp741_CH2"] = atom_xyz(raw_p, "A", 741, "CH2")

        pockets[key] = {
            "pdb_id": pdb_id,
            "resolution_A": res_a,
            "organism": org,
            "chains": [c[0] for c in rules],
            "crystal_resname": lres,
            "crystal_ligand": cdesc,
            "crystal_span_A": span,
            "raw_pdb": str(raw_p),
            "crystal_pdb": str(crys_p),
            "receptor_pdb": str(REC_DIR / f"{key.lower()}_ph74.pdb"),
            "receptor_pdbqt": str(REC_DIR / f"{key.lower()}_ph74.pdbqt"),
            "center": ctr,
            "box_size": 22.0,
            "landmarks": lm,
        }

    (REC_DIR / "wave3_pockets.json").write_text(json.dumps(pockets, indent=2))
    print(f"Saved {len(pockets)} receptor pockets -> {REC_DIR / 'wave3_pockets.json'}")


if __name__ == "__main__":
    main()
