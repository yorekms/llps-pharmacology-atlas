#!/usr/bin/env python3
# /// script
# requires-python = ">=3.10"
# dependencies = [
#     "gemmi",
#     "numpy",
# ]
# ///
"""Step 1 of Wave 4 3D Kinase Docking Pareto Audit:
Extract clean human kinase crystal polymer structures and co-crystal ligands across all
6 oncology TKI & His-rich CMGC splicing-kinase target families (15 experimental Homo sapiens
X-ray crystal structures):
  1. Human BCR-ABL1 (P00519, DFG-out CML):
     - 2HYY (2.40 A, Chain B lowest B-factor, STI Imatinib; Ile360:O/His361:O carbonyl anchor)
     - 3CS9 (2.21 A, Chain A intact A-loop, NIL Nilotinib; clinical neutral Q=0 benchmark)
  2. Human EGFR (P00533, NSCLC WT + T790M):
     - 4ZAU (2.80 A, WT, non-covalent pre-attack YY3 Osimertinib; Cys797:SG=3.35 A)
     - 6JX0 (2.53 A, T790M, 0 gaps, YY3 Osimertinib seqid 1101; Asp800:OD1=3.27 A)
     - 4WKQ (1.85 A, WT, IRE Gefitinib; CSX797 -> CYS; resolution upgrade over 2ITY 3.42 A)
     - 1M17 (2.60 A, WT, AQ4 Erlotinib; renumbered +24 to canonical P00533; 29.9x matched pair)
  3. Human VEGFR2 / KDR (P35968, RCC):
     - 4AGD (2.81 A, B49 Sunitinib; solvent-exposed exit vector)
     - 4AG8 (1.95 A, AXI Axitinib; clinical neutral Q=0 2nd-gen RCC benchmark)
  4. Human ALK (Q9UM73, NSCLC):
     - 2XP2 (1.90 A, VGH Crizotinib; piperidine exit vector)
     - 4CLI (2.05 A, 5P8 Lorlatinib; neutral 3rd-gen macrocyclic clinical benchmark)
  5. Human DYRK1A (Q13627, CMGC 13-His Warburg Splicing Kinase):
     - 3ANR (2.60 A, Chain A, HRM Harmine; PTR321 -> TYR)
     - 6S14 (1.05 A, KQW inhibitor; PTR321 -> TYR; upgrades 7A4O partial ANP fragment)
  6. Human CLK1 (P49759) & CLK2 (P49760) (CMGC His-Rich Splicing Kinases):
     - 6ZLN (1.70 A, CLK1, 0 gaps, PKB GW807982X altloc A; upgrades 6Q8P 3.00 A)
     - 6FYL (1.95 A, CLK2, 0 gaps, 3NG CX-4945)
     - 6FYI (2.60 A, CLK2, 0 gaps, EAE TG003 — direct Wave 4 compound co-crystal)
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import gemmi
import numpy as np

ROOT = Path("/home/yorekms/.gemini/antigravity/scratch/llps-pragmatic-simulations/wave04_tki_sponge_cmgc_ph")
REC_DIR = ROOT / "docking_audit/receptors"
REC_DIR.mkdir(parents=True, exist_ok=True)

NONSTD_MAP = {
    "CSX": ("CYS", {"N", "CA", "C", "O", "CB", "SG"}),
    "CCS": ("CYS", {"N", "CA", "C", "O", "CB", "SG"}),
    "PTR": ("TYR", {"N", "CA", "C", "O", "CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ", "OH"}),
    "TPO": ("THR", {"N", "CA", "C", "O", "CB", "OG1", "CG2"}),
    "SEP": ("SER", {"N", "CA", "C", "O", "CB", "OG"}),
}


def write_clean_polymer_pdb(
    cif_path: Path,
    src_chain: str,
    dst_chain: str,
    rmin: int,
    rmax: int,
    res_offset: int,
    out_pdb: Path,
) -> int:
    st = gemmi.read_structure(str(cif_path))
    ch_src = st[0][src_chain]
    st_new = gemmi.Structure()
    st_new.cell = st.cell
    st_new.spacegroup_hm = st.spacegroup_hm
    m_new = gemmi.Model("1")
    ch_dst = gemmi.Chain(dst_chain)
    total_res = 0
    for res in ch_src.get_polymer():
        rnum = res.seqid.num
        if rnum < rmin or rnum > rmax:
            continue
        rname = res.name
        if rname in ("ACE", "NME"):
            continue
        allowed_atoms = None
        if rname in NONSTD_MAP:
            rname, allowed_atoms = NONSTD_MAP[rname]
        rc = gemmi.Residue()
        rc.name = rname
        rc.seqid = gemmi.SeqId(rnum + res_offset, " ")
        seen = set()
        for a in res:
            if a.element.name == "H" or a.name in seen:
                continue
            if allowed_atoms is not None and a.name not in allowed_atoms:
                continue
            # Prefer blank or 'A' altloc
            if a.altloc not in ("\0", " ", "A"):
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
    print(f"Wrote {out_pdb.name}: {total_res} polymer residues (src {src_chain} -> {dst_chain}, offset {res_offset:+d})")
    return total_res


def extract_ligand(
    cif_path: Path,
    src_chain: str,
    resname: str,
    out_pdb: Path,
    target_seqid: Optional[int] = None,
) -> Tuple[List[Dict], List[float], float]:
    st = gemmi.read_structure(str(cif_path))
    ligs = [r for r in st[0][src_chain].get_ligands() if r.name == resname]
    if target_seqid is not None:
        ligs = [r for r in ligs if r.seqid.num == target_seqid]
    assert ligs, f"Ligand {resname} (seqid={target_seqid}) not found in {cif_path.name} chain {src_chain}"
    lig = ligs[0]
    atoms = []
    lines = []
    seen = set()
    idx = 0
    for a in lig:
        if a.element.name == "H" or a.name in seen:
            continue
        if a.altloc not in ("\0", " ", "A"):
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
    # (key, cif, src_ch, rmin, rmax, offset, lres, lseqid, raw_pdb, crys_pdb, res_A, pdb_id, family, org, cdesc)
    specs = [
        ("ABL1_2HYY",   "pdb_00002hyy.cif.gz", "B",  233,  498,  0, "STI", None, "abl1_2hyy_B_raw.pdb",   "crystal_sti_2hyy.pdb",  2.40, "2HYY", "ABL1",   "Homo sapiens WT ABL1 kinase (DFG-out, Chain B)", "STI (Imatinib)"),
        ("ABL1_3CS9",   "pdb_00003cs9.cif.gz", "A",  233,  500,  0, "NIL", None, "abl1_3cs9_A_raw.pdb",   "crystal_nil_3cs9.pdb",  2.21, "3CS9", "ABL1",   "Homo sapiens WT ABL1 kinase (DFG-out, Chain A)", "NIL (Nilotinib)"),
        ("EGFR_6JXT",   "pdb_00006jxt.cif.gz", "A",  697,  984,  0, "YY3", 1101, "egfr_6jxt_A_raw.pdb",   "crystal_yy3_6jxt.pdb",  2.31, "6JXT", "EGFR",   "Homo sapiens WT EGFR kinase (intact Phe723; upgrades 4ZAU 2.80 A)", "YY3 (Osimertinib)"),
        ("EGFR_6LUD",   "pdb_00006lud.cif.gz", "A",  696, 1018,  0, "YY3", 1101, "egfr_6lud_A_raw.pdb",   "crystal_yy3_6lud.pdb",  2.05, "6LUD", "EGFR",   "Homo sapiens L858R/T790M/C797S EGFR (non-covalent 2.05 A Osimertinib)", "YY3 (Osimertinib)"),
        ("EGFR_4WKQ",   "pdb_00004wkq.cif.gz", "A",  694, 1020,  0, "IRE", None, "egfr_4wkq_A_raw.pdb",   "crystal_ire_4wkq.pdb",  1.85, "4WKQ", "EGFR",   "Homo sapiens WT EGFR kinase (CSX797->CYS; upgrades 2ITY 3.42 A)", "IRE (Gefitinib)"),
        ("EGFR_1M17",   "pdb_00001m17.cif.gz", "A",  672,  995, 24, "AQ4", None, "egfr_1m17_A_raw.pdb",   "crystal_aq4_1m17.pdb",  2.60, "1M17", "EGFR",   "Homo sapiens WT EGFR kinase (canonical P00533 +24 numbering)", "AQ4 (Erlotinib)"),
        ("VEGFR2_4AGD", "pdb_00004agd.cif.gz", "A",  802, 1169,  0, "B49", None, "vegfr2_4agd_A_raw.pdb", "crystal_b49_4agd.pdb",  2.81, "4AGD", "VEGFR2", "Homo sapiens VEGFR2/KDR kinase (juxtamembrane+KD)", "B49 (Sunitinib)"),
        ("VEGFR2_4AG8", "pdb_00004ag8.cif.gz", "A",  816, 1168,  0, "AXI", None, "vegfr2_4ag8_A_raw.pdb", "crystal_axi_4ag8.pdb",  1.95, "4AG8", "VEGFR2", "Homo sapiens VEGFR2/KDR kinase (DFG-out)", "AXI (Axitinib)"),
        ("ALK_2XP2",    "pdb_00002xp2.cif.gz", "A", 1093, 1401,  0, "VGH", None, "alk_2xp2_A_raw.pdb",    "crystal_vgh_2xp2.pdb",  1.90, "2XP2", "ALK",    "Homo sapiens WT ALK kinase", "VGH (Crizotinib)"),
        ("ALK_4CLI",    "pdb_00004cli.cif.gz", "A", 1093, 1401,  0, "5P8", None, "alk_4cli_A_raw.pdb",    "crystal_5p8_4cli.pdb",  2.05, "4CLI", "ALK",    "Homo sapiens WT ALK kinase", "5P8 (Lorlatinib)"),
        ("DYRK1A_3ANR", "pdb_00003anr.cif.gz", "A",  134,  481,  0, "HRM", None, "dyrk1a_3anr_A_raw.pdb", "crystal_hrm_3anr.pdb",  2.60, "3ANR", "DYRK1A", "Homo sapiens WT DYRK1A kinase (PTR321->TYR)", "HRM (Harmine)"),
        ("DYRK1A_6S14", "pdb_00006s14.cif.gz", "A",  135,  481,  0, "KQW", None, "dyrk1a_6s14_A_raw.pdb", "crystal_kqw_6s14.pdb",  1.05, "6S14", "DYRK1A", "Homo sapiens WT DYRK1A kinase (1.05 A, PTR321->TYR; upgrades 7A4O ANP)", "KQW (Pyrazolopyridazine)"),
        ("CLK1_6ZLN",   "pdb_00006zln.cif.gz", "A",  147,  484,  0, "PKB", None, "clk1_6zln_A_raw.pdb",   "crystal_pkb_6zln.pdb",  1.70, "6ZLN", "CLK1",   "Homo sapiens WT CLK1 kinase (0 gaps; upgrades 6Q8P 3.00 A)", "PKB (GW807982X)"),
        ("CLK2_6FYL",   "pdb_00006fyl.cif.gz", "A",  144,  483,  0, "3NG", None, "clk2_6fyl_A_raw.pdb",   "crystal_3ng_6fyl.pdb",  1.95, "6FYL", "CLK2",   "Homo sapiens WT CLK2 kinase (0 gaps)", "3NG (CX-4945)"),
        ("CLK2_6FYI",   "pdb_00006fyi.cif.gz", "A",  148,  483,  0, "EAE", None, "clk2_6fyi_A_raw.pdb",   "crystal_eae_6fyi.pdb",  2.60, "6FYI", "CLK2",   "Homo sapiens WT CLK2 kinase (0 gaps)", "EAE (TG003)"),
    ]

    pockets: Dict[str, Dict] = {}
    for key, cif, src_ch, rmin, rmax, offset, lres, lseqid, raw_name, crys_name, res_a, pdb_id, fam, org, cdesc in specs:
        raw_p = REC_DIR / raw_name
        crys_p = REC_DIR / crys_name
        n_res = write_clean_polymer_pdb(REC_DIR / cif, src_ch, "A", rmin, rmax, offset, raw_p)
        _, ctr, span = extract_ligand(REC_DIR / cif, src_ch, lres, crys_p, target_seqid=lseqid)

        if fam == "ABL1":
            lm = {
                "A_Met318_N":   atom_xyz(raw_p, "A", 318, "N"),
                "A_Met318_O":   atom_xyz(raw_p, "A", 318, "O"),
                "A_Thr315_OG1": atom_xyz(raw_p, "A", 315, "OG1"),
                "A_Glu286_OE1": atom_xyz(raw_p, "A", 286, "OE1"),
                "A_Glu286_OE2": atom_xyz(raw_p, "A", 286, "OE2"),
                "A_Asp381_N":   atom_xyz(raw_p, "A", 381, "N"),
                "A_Asp381_OD1": atom_xyz(raw_p, "A", 381, "OD1"),
                "A_Asp381_OD2": atom_xyz(raw_p, "A", 381, "OD2"),
                "A_Ile360_O":   atom_xyz(raw_p, "A", 360, "O"),
                "A_His361_O":   atom_xyz(raw_p, "A", 361, "O"),
                "A_Lys271_NZ":  atom_xyz(raw_p, "A", 271, "NZ"),
            }
        elif fam == "EGFR":
            c797_key = "A_Ser797_OG" if key == "EGFR_6LUD" else "A_Cys797_SG"
            c797_atom = "OG" if key == "EGFR_6LUD" else "SG"
            lm = {
                "A_Met793_N":   atom_xyz(raw_p, "A", 793, "N"),
                "A_Met793_O":   atom_xyz(raw_p, "A", 793, "O"),
                c797_key:       atom_xyz(raw_p, "A", 797, c797_atom),
                "A_Asp800_OD1": atom_xyz(raw_p, "A", 800, "OD1"),
                "A_Asp800_OD2": atom_xyz(raw_p, "A", 800, "OD2"),
                "A_Lys745_NZ":  atom_xyz(raw_p, "A", 745, "NZ"),
                "A_Glu762_OE2": atom_xyz(raw_p, "A", 762, "OE2"),
                "A_Asp855_OD2": atom_xyz(raw_p, "A", 855, "OD2"),
            }
        elif fam == "VEGFR2":
            lm = {
                "A_Cys919_N":    atom_xyz(raw_p, "A", 919, "N"),
                "A_Cys919_O":    atom_xyz(raw_p, "A", 919, "O"),
                "A_Glu917_O":    atom_xyz(raw_p, "A", 917, "O"),
                "A_Lys868_NZ":   atom_xyz(raw_p, "A", 868, "NZ"),
                "A_Glu885_OE1":  atom_xyz(raw_p, "A", 885, "OE1"),
                "A_Glu885_OE2":  atom_xyz(raw_p, "A", 885, "OE2"),
                "A_Asp1046_N":   atom_xyz(raw_p, "A", 1046, "N"),
                "A_Asp1046_OD2": atom_xyz(raw_p, "A", 1046, "OD2"),
            }
        elif fam == "ALK":
            lm = {
                "A_Met1199_N":   atom_xyz(raw_p, "A", 1199, "N"),
                "A_Met1199_O":   atom_xyz(raw_p, "A", 1199, "O"),
                "A_Glu1197_O":   atom_xyz(raw_p, "A", 1197, "O"),
                "A_Lys1150_NZ":  atom_xyz(raw_p, "A", 1150, "NZ"),
                "A_Asp1203_OD1": atom_xyz(raw_p, "A", 1203, "OD1"),
                "A_Asp1203_OD2": atom_xyz(raw_p, "A", 1203, "OD2"),
                "A_Glu1210_OE1": atom_xyz(raw_p, "A", 1210, "OE1"),
                "A_Glu1210_OE2": atom_xyz(raw_p, "A", 1210, "OE2"),
                "A_Asp1270_N":   atom_xyz(raw_p, "A", 1270, "N"),
            }
        elif fam == "DYRK1A":
            lm = {
                "A_Leu241_N":   atom_xyz(raw_p, "A", 241, "N"),
                "A_Leu241_O":   atom_xyz(raw_p, "A", 241, "O"),
                "A_Glu239_O":   atom_xyz(raw_p, "A", 239, "O"),
                "A_Lys188_NZ":  atom_xyz(raw_p, "A", 188, "NZ"),
                "A_Glu203_OE2": atom_xyz(raw_p, "A", 203, "OE2"),
                "A_Asp247_OD1": atom_xyz(raw_p, "A", 247, "OD1"),
                "A_Asp247_OD2": atom_xyz(raw_p, "A", 247, "OD2"),
                "A_Asp307_OD1": atom_xyz(raw_p, "A", 307, "OD1"),
                "A_Asp307_OD2": atom_xyz(raw_p, "A", 307, "OD2"),
            }
        elif fam == "CLK1":
            lm = {
                "A_Leu244_N":   atom_xyz(raw_p, "A", 244, "N"),
                "A_Leu244_O":   atom_xyz(raw_p, "A", 244, "O"),
                "A_Glu242_O":   atom_xyz(raw_p, "A", 242, "O"),
                "A_Lys191_NZ":  atom_xyz(raw_p, "A", 191, "NZ"),
                "A_Glu206_OE2": atom_xyz(raw_p, "A", 206, "OE2"),
                "A_Asp250_OD1": atom_xyz(raw_p, "A", 250, "OD1"),
                "A_Asp250_OD2": atom_xyz(raw_p, "A", 250, "OD2"),
                "A_Asp325_OD1": atom_xyz(raw_p, "A", 325, "OD1"),
                "A_Asp325_OD2": atom_xyz(raw_p, "A", 325, "OD2"),
            }
        else:  # CLK2
            lm = {
                "A_Leu246_N":   atom_xyz(raw_p, "A", 246, "N"),
                "A_Leu246_O":   atom_xyz(raw_p, "A", 246, "O"),
                "A_Glu244_O":   atom_xyz(raw_p, "A", 244, "O"),
                "A_Lys193_NZ":  atom_xyz(raw_p, "A", 193, "NZ"),
                "A_Glu208_OE2": atom_xyz(raw_p, "A", 208, "OE2"),
                "A_Asp252_OD1": atom_xyz(raw_p, "A", 252, "OD1"),
                "A_Asp252_OD2": atom_xyz(raw_p, "A", 252, "OD2"),
                "A_Asp327_OD1": atom_xyz(raw_p, "A", 327, "OD1"),
                "A_Asp327_OD2": atom_xyz(raw_p, "A", 327, "OD2"),
            }

        pockets[key] = {
            "pdb_id": pdb_id,
            "family": fam,
            "resolution_A": res_a,
            "organism": org,
            "src_chain": src_ch,
            "n_residues": n_res,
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

    (REC_DIR / "wave4_pockets.json").write_text(json.dumps(pockets, indent=2))
    print(f"Saved {len(pockets)} receptor pockets -> {REC_DIR / 'wave4_pockets.json'}")


if __name__ == "__main__":
    main()
