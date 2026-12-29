#!/usr/bin/env python3
# /// script
# requires-python = ">=3.10"
# dependencies = [
#     "gemmi",
#     "numpy",
#     "openbabel-wheel",
# ]
# ///
"""Step 1 of Wave 6 3D Airway, Mast-Cell & Autoimmune Docking Pareto Audit:
Extract clean experimental polymer structures, co-crystal ligands, and essential
catalytic cofactors (NADPH `NDP`, dUMP `UMP`, `ZN`, `MG`) across all 14
experimental crystal/cryo-EM structures spanning 6 target families:
  1. Human CysLT1R (Q9Y271 — Montelukast / M6_AirwayPolar / Zafirlukast / Pranlukast):
     - 6RZ4 (2.70 A X-ray, WT, BRIL 1000-1106 stripped, KNT Pranlukast)
     - 6RZ5 (2.53 A XFEL, WT, BRIL 1000-1106 stripped, ZLK Zafirlukast)
  2. Human DHFR (P00374) & TYMS (P04818 — MTX-Glu1..5 / PMX-Glu1..5 / MOD1_MonoMe):
     - 1U72 (1.90 A X-ray, WT DHFR + NADPH NDP:187 + MTX:188)
     - 1JU6 (2.89 A X-ray, TYMS obligate dimer A+B + dUMP UMP:314 + LYA Pemetrexed)
     - 5X66 (1.99 A X-ray, TYMS obligate dimer A+D + dUMP UMP:401 + MTX:402; +0.90 A upgrade)
  3. Human PDE4D (Q08499 — Roflumilast / MOD5_PyrCH2 / Apremilast / M4_cMod):
     - 1XOQ (1.83 A X-ray, WT PDE4D + ZN/MG + ROF Roflumilast)
     - 7CBQ (1.59 A X-ray, WT PDE4D + ZN/MG + A9L Apremilast)
  4. Innate Lupus Nucleic-Acid Targets (TLR8, TLR7, cGAS — HCQ / 3F-Quin / 3F-Morph):
     - 5WYZ (2.30 A X-ray, Human WT TLR8 resting dimer A+B, 7VF CU-CPT9b antagonist)
     - 3W3J (2.00 A X-ray, Human WT TLR8 dimer A+B, C09 CL097 imidazoquinoline)
     - 5ZSF (2.10 A X-ray, M. mulatta TLR7 dimer A+B [100% conserved human pocket], 6T0 Imiquimod)
     - 6MJW (2.405 A X-ray, Human cGAS catalytic domain + ZN, JUJ G150 inhibitor)
  5. Human hERG / KCNH2 (Q12809 — QT-Prolongation Counter-Screen for HCQ & H1Rs):
     - 8ZYP (3.19 A cryo-EM, Human WT hERG homotetramer A+B+C+D pore 540-665, A1L2J E-4031;
             +0.51 A resolution & completeness upgrade over 7CN1 3.70 A)
  6. Human H1R / HRH1 (P35367 — Azelastine / Diphenhydramine vs Zwitterionic Cetirizine / Fexofenadine / Carebastine):
     - 3RZE (3.10 A X-ray, Human H1R inactive state, T4L 1002-1161 stripped, 5EH Doxepin)
     - 8X64 (3.40 A cryo-EM, Human H1R inactive state, BRIL-free, Y5R Desloratadine, Lys191 resolved)
"""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import gemmi
import numpy as np
from openbabel import openbabel as ob

ROOT = Path("/home/yorekms/.gemini/antigravity/scratch/llps-pragmatic-simulations/wave06_airway_autoimmune")
REC_DIR = ROOT / "docking_audit/receptors"
REC_DIR.mkdir(parents=True, exist_ok=True)

PROTONATE_SCRIPT = Path("/home/yorekms/.gemini/config/plugins/chemistry/skills/cheminformatics_physics/scripts/protonate_receptor.py")

NONSTD_MAP = {
    "CSX": ("CYS", {"N", "CA", "C", "O", "CB", "SG"}),
    "CCS": ("CYS", {"N", "CA", "C", "O", "CB", "SG"}),
    "CME": ("CYS", {"N", "CA", "C", "O", "CB", "SG"}),
    "MSE": ("MET", {"N", "CA", "C", "O", "CB", "CG", "SD", "CE"}),
    "PTR": ("TYR", {"N", "CA", "C", "O", "CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ", "OH"}),
    "TPO": ("THR", {"N", "CA", "C", "O", "CB", "OG1", "CG2"}),
    "SEP": ("SER", {"N", "CA", "C", "O", "CB", "OG"}),
}


def write_clean_polymer_pdb(
    cif_path: Path,
    chain_specs: List[Tuple[str, str, int, int, int]],  # (src_ch, dst_ch, rmin, rmax, offset)
    out_pdb: Path,
) -> int:
    st = gemmi.read_structure(str(cif_path))
    st_new = gemmi.Structure()
    st_new.cell = st.cell
    st_new.spacegroup_hm = st.spacegroup_hm
    m_new = gemmi.Model("1")
    total_res = 0
    for src_ch, dst_ch, rmin, rmax, offset in chain_specs:
        ch_src = st[0][src_ch]
        ch_dst = gemmi.Chain(dst_ch)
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
            rc.seqid = gemmi.SeqId(rnum + offset, " ")
            seen = set()
            for a in res:
                if a.element.name == "H" or a.name in seen:
                    continue
                if a.altloc not in ("\0", " ", "A"):
                    continue
                aname = "SD" if (res.name == "MSE" and a.name == "SE") else a.name
                if allowed_atoms is not None and aname not in allowed_atoms:
                    continue
                seen.add(aname)
                ac = a.clone()
                ac.name = aname
                if res.name == "MSE" and a.name == "SE":
                    ac.element = gemmi.Element("S")
                ac.altloc = "\0"
                rc.add_atom(ac)
            if len(rc) > 0:
                ch_dst.add_residue(rc)
                total_res += 1
        m_new.add_chain(ch_dst)
    st_new.add_model(m_new)
    st_new.write_pdb(str(out_pdb))
    print(f"Wrote {out_pdb.name}: {total_res} polymer residues across {len(chain_specs)} chain(s)")
    return total_res


def extract_ligand_or_cofactor(
    cif_path: Path,
    src_chain: str,
    resname: str,
    out_pdb: Path,
    target_seqid: Optional[int] = None,
    out_chain: str = "X",
    out_seqid: int = 900,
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
        el = a.element.name
        atoms.append({"name": a.name, "elem": el, "xyz": [round(a.pos.x, 3), round(a.pos.y, 3), round(a.pos.z, 3)]})
        r3 = resname[:3]
        lines.append(
            f"HETATM{idx:5d} {a.name:<4s} {r3:3s} {out_chain:1s}{out_seqid:4d}    {a.pos.x:8.3f}{a.pos.y:8.3f}{a.pos.z:8.3f}  1.00 20.00          {el:>2s}"
        )
    out_pdb.write_text("\n".join(lines) + "\nEND\n")
    pts = np.array([a["xyz"] for a in atoms], dtype=float)
    ctr = [round(float(x), 3) for x in pts.mean(axis=0)]
    span = float(np.max(np.linalg.norm(pts[:, None, :] - pts[None, :, :], axis=-1))) if len(pts) > 1 else 0.0
    print(f"Extracted {resname} ({len(atoms)} heavy, span={span:.2f} A, ctr={ctr}) -> {out_pdb.name}")
    return atoms, ctr, round(span, 2)


def cofactor_pdb_to_rigid_pdbqt_lines(cof_pdb: Path, resname: str, chain_id: str, seqid: int) -> List[str]:
    """Convert an organic cofactor (NDP/UMP) or catalytic metal (ZN/MG) PDB to rigid receptor PDBQT lines."""
    if resname in ("ZN", "MG"):
        out_lines = []
        atype = "Zn" if resname == "ZN" else "Mg"
        q = 2.000
        for ln in cof_pdb.read_text().splitlines():
            if ln.startswith("HETATM"):
                x = float(ln[30:38])
                y = float(ln[38:46])
                z = float(ln[46:54])
                out_lines.append(
                    f"HETATM99991  {resname:<3s} {resname:<3s} {chain_id:1s}{seqid:4d}    {x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00    {q:6.3f} {atype:<2s}"
                )
        return out_lines

    # Organic cofactor (NDP, UMP): protonate at pH 7.4 via Open Babel and write rigid pdbqt atoms (no torsions)
    conv = ob.OBConversion()
    conv.SetInAndOutFormats("pdb", "pdbqt")
    conv.AddOption("r", ob.OBConversion.OUTOPTIONS)  # rigid (no ROOT/BRANCH)
    conv.AddOption("h", ob.OBConversion.OUTOPTIONS)
    mol = ob.OBMol()
    conv.ReadFile(mol, str(cof_pdb))
    mol.AddHydrogens(False, True, 7.4)
    pdbqt_str = conv.WriteString(mol)
    out_lines = []
    for ln in pdbqt_str.splitlines():
        if ln.startswith(("ATOM  ", "HETATM")):
            # Normalize residue name and chain
            ln_fixed = "HETATM" + ln[6:17] + f"{resname[:3]:<3s} {chain_id:1s}{seqid:4d}" + ln[26:]
            out_lines.append(ln_fixed)
    return out_lines


def atom_xyz(pdb_path: Path, chain_id: str, resseq: int, aname: str) -> List[float]:
    st = gemmi.read_structure(str(pdb_path))
    for res in st[0][chain_id]:
        if res.seqid.num == resseq:
            a = res.find_atom(aname, "*")
            if a:
                return [round(a.pos.x, 3), round(a.pos.y, 3), round(a.pos.z, 3)]
    raise ValueError(f"Missing {pdb_path.name} {chain_id}:{resseq}:{aname}")


def try_atom_xyz(pdb_path: Path, chain_id: str, resseq: int, aname: str) -> Optional[List[float]]:
    try:
        return atom_xyz(pdb_path, chain_id, resseq, aname)
    except ValueError:
        return None


def main() -> None:
    specs = [
        # (key, cif, chain_specs, lig_ch, lig_res, lig_seq, cofactors[(ch,res,seq)], res_A, pdb_id, fam, org, cdesc, box_size)
        ("CysLT1R_6RZ4", "pdb_00006rz4.cif.gz", [("A", "A", 1, 350, 0)], "A", "KNT", 2001, [],
         2.70, "6RZ4", "CysLT1R", "Homo sapiens WT CysLT1R (BRIL 1000-1106 stripped)", "KNT (Pranlukast)", 22.0),
        ("CysLT1R_6RZ5", "pdb_00006rz5.cif.gz", [("A", "A", 1, 350, 0)], "A", "ZLK", 2001, [],
         2.53, "6RZ5", "CysLT1R", "Homo sapiens WT CysLT1R XFEL (BRIL 1000-1106 stripped)", "ZLK (Zafirlukast)", 22.0),
        ("DHFR_1U72", "pdb_00001u72.cif.gz", [("A", "A", 1, 186, 0)], "A", "MTX", 188, [("A", "NDP", 187)],
         1.90, "1U72", "DHFR", "Homo sapiens WT DHFR + cofactor NADPH (NDP)", "MTX (Methotrexate)", 24.0),
        ("TYMS_1JU6", "pdb_00001ju6.cif.gz", [("A", "A", 1, 313, 0), ("B", "B", 1, 313, 0)], "A", "LYA", 317, [("A", "UMP", 314)],
         2.89, "1JU6", "TYMS", "Homo sapiens TYMS homodimer A+B + cofactor dUMP (UMP)", "LYA (Pemetrexed)", 24.0),
        ("TYMS_5X66", "pdb_00005x66.cif.gz", [("A", "A", 1, 313, 0), ("D", "B", 1, 313, 0)], "A", "MTX", 402, [("A", "UMP", 401)],
         1.99, "5X66", "TYMS", "Homo sapiens TYMS homodimer A+D + cofactor dUMP (+0.90 A upgrade)", "MTX (Methotrexate)", 24.0),
        ("PDE4D_1XOQ", "pdb_00001xoq.cif.gz", [("A", "A", 86, 411, 0)], "A", "ROF", 502, [("A", "ZN", 1001), ("A", "MG", 1002)],
         1.83, "1XOQ", "PDE4D", "Homo sapiens WT PDE4D catalytic domain + Zn2+/Mg2+", "ROF (Roflumilast)", 22.0),
        ("PDE4D_7CBQ", "pdb_00007cbq.cif.gz", [("A", "A", 86, 411, 0)], "A", "A9L", 511, [("A", "ZN", 502), ("A", "MG", 501)],
         1.59, "7CBQ", "PDE4D", "Homo sapiens WT PDE4D catalytic domain + Zn2+/Mg2+", "A9L (Apremilast)", 22.0),
        ("TLR8_5WYZ", "pdb_00005wyz.cif.gz", [("A", "A", 32, 818, 0), ("B", "B", 32, 818, 0)], "A", "7VF", 901, [],
         2.30, "5WYZ", "TLR8_Antag", "Homo sapiens WT TLR8 resting dimer A+B (small-mol antagonist site)", "7VF (CU-CPT9b)", 22.0),
        ("TLR8_3W3J", "pdb_00003w3j.cif.gz", [("A", "A", 31, 817, 0), ("B", "B", 31, 817, 0)], "A", "C09", 1014, [],
         2.00, "3W3J", "TLR8_Imid", "Homo sapiens WT TLR8 dimer A+B (imidazoquinoline site)", "C09 (CL097)", 22.0),
        ("TLR7_5ZSF", "pdb_00005zsf.cif.gz", [("A", "A", 27, 835, 0), ("B", "B", 27, 835, 0)], "A", "6T0", 910, [],
         2.10, "5ZSF", "TLR7", "Macaca mulatta TLR7 dimer A+B (100% conserved human binding site)", "6T0 (Imiquimod)", 22.0),
        ("cGAS_6MJW", "pdb_00006mjw.cif.gz", [("A", "A", 162, 520, 0)], "A", "JUJ", 602, [("A", "ZN", 601)],
         2.41, "6MJW", "cGAS", "Homo sapiens cGAS catalytic domain + structural Zn2+", "JUJ (G150)", 22.0),
        ("hERG_8ZYP", "pdb_00008zyp.cif.gz",
         [("A", "A", 540, 665, 0), ("B", "B", 540, 665, 0), ("C", "C", 540, 665, 0), ("D", "D", 540, 665, 0)],
         "C", "A1L2J", 1101, [],
         3.19, "8ZYP", "hERG", "Homo sapiens WT hERG homotetramer pore (S5-P-S6, +0.51 A upgrade over 7CN1)", "A1L2J (E-4031)", 22.0),
        ("H1R_3RZE", "pdb_00003rze.cif.gz", [("A", "A", 1, 500, 0)], "A", "5EH", 1200, [],
         3.10, "3RZE", "H1R", "Homo sapiens H1R inactive antagonist state (T4L 1002-1161 stripped)", "5EH (Doxepin)", 22.0),
        ("H1R_8X64", "pdb_00008x64.cif.gz", [("B", "A", 1, 500, 0)], "B", "Y5R", 601, [],
         3.40, "8X64", "H1R", "Homo sapiens H1R inactive antagonist state (BRIL-free, Lys191 resolved)", "Y5R (Desloratadine)", 22.0),
    ]

    pockets: Dict[str, Dict] = {}
    for key, cif, ch_specs, lch, lres, lseq, cofs, res_a, pdb_id, fam, org, cdesc, box_sz in specs:
        raw_p = REC_DIR / f"{key.lower()}_raw.pdb"
        crys_p = REC_DIR / f"crystal_{lres.lower()}_{pdb_id.lower()}.pdb"
        prot_pdb = REC_DIR / f"{key.lower()}_ph74.pdb"
        prot_pdbqt = REC_DIR / f"{key.lower()}_ph74.pdbqt"
        sum_json = REC_DIR / f"{key.lower()}_ph74_summary.json"

        n_res = write_clean_polymer_pdb(REC_DIR / cif, ch_specs, raw_p)
        _, ctr, span = extract_ligand_or_cofactor(REC_DIR / cif, lch, lres, crys_p, target_seqid=lseq)

        # Protonate protein polymer at pH 7.4 via OpenMM Modeller + PDBFixer
        if not prot_pdbqt.exists() or not prot_pdb.exists():
            cmd = [
                "uv", "run", str(PROTONATE_SCRIPT),
                "--receptor", str(raw_p),
                "--ph", "7.4",
                "--output-pdb", str(prot_pdb),
                "--output-pdbqt", str(prot_pdbqt),
                "--summary-json", str(sum_json),
            ]
            print(f"Protonating {key} at pH 7.4 via OpenMM/PDBFixer...")
            subprocess.run(cmd, check=True)

            # Append essential cofactors (NDP, UMP, ZN, MG) cleanly into receptor PDB and PDBQT
            if cofs:
                extra_pdbqt: List[str] = []
                extra_pdb: List[str] = []
                for c_idx, (c_ch, c_res, c_seq) in enumerate(cofs, start=1):
                    cof_p = REC_DIR / f"cofactor_{key.lower()}_{c_res.lower()}.pdb"
                    extract_ligand_or_cofactor(
                        REC_DIR / cif, c_ch, c_res, cof_p, target_seqid=c_seq, out_chain="Z", out_seqid=950 + c_idx
                    )
                    extra_pdbqt.extend(cofactor_pdb_to_rigid_pdbqt_lines(cof_p, c_res, "Z", 950 + c_idx))
                    extra_pdb.extend([ln for ln in cof_p.read_text().splitlines() if ln.startswith("HETATM")])
                # Append to pdbqt
                base_qt = prot_pdbqt.read_text().rstrip("\n")
                prot_pdbqt.write_text(base_qt + "\n" + "\n".join(extra_pdbqt) + "\n")
                # Append to pdb before END
                base_pdb_lines = [ln for ln in prot_pdb.read_text().splitlines() if not ln.startswith("END")]
                prot_pdb.write_text("\n".join(base_pdb_lines + extra_pdb + ["END"]) + "\n")
                print(f"  Appended {len(extra_pdbqt)} cofactor PDBQT atoms ({[c[1] for c in cofs]}) to {prot_pdbqt.name}")

        # Collect verified pocket landmark coordinates directly on pH 7.4 protonated receptor
        lm: Dict[str, List[float]] = {}
        if fam == "CysLT1R":
            for lbl, ch, r, an in [
                ("A_Arg79_NH1", "A", 79, "NH1"), ("A_Arg79_NH2", "A", 79, "NH2"),
                ("A_Arg253_NH1", "A", 253, "NH1"), ("A_Arg253_NH2", "A", 253, "NH2"),
                ("A_Tyr104_OH", "A", 104, "OH"), ("A_Tyr249_OH", "A", 249, "OH"),
                ("A_Ser193_OG", "A", 193, "OG"), ("A_His256_NE2", "A", 256, "NE2"),
                ("A_Phe158_CZ", "A", 158, "CZ"),
            ]:
                v = try_atom_xyz(prot_pdb, ch, r, an)
                if v: lm[lbl] = v
        elif fam == "DHFR":
            for lbl, ch, r, an in [
                ("A_Glu30_OE1", "A", 30, "OE1"), ("A_Glu30_OE2", "A", 30, "OE2"),
                ("A_Ile7_O", "A", 7, "O"), ("A_Val115_O", "A", 115, "O"),
                ("A_Arg70_NH1", "A", 70, "NH1"), ("A_Arg70_NH2", "A", 70, "NH2"),
                ("A_Asn64_ND2", "A", 64, "ND2"), ("A_Phe31_CZ", "A", 31, "CZ"),
            ]:
                v = try_atom_xyz(prot_pdb, ch, r, an)
                if v: lm[lbl] = v
        elif fam == "TYMS":
            for lbl, ch, r, an in [
                ("A_Asp218_OD1", "A", 218, "OD1"), ("A_Asp218_OD2", "A", 218, "OD2"),
                ("A_Asn112_ND2", "A", 112, "ND2"), ("A_Lys77_NZ", "A", 77, "NZ"),
                ("A_Arg78_NH1", "A", 78, "NH1"), ("A_Phe225_CZ", "A", 225, "CZ"),
                ("A_Ala312_O", "A", 312, "O"),
            ]:
                v = try_atom_xyz(prot_pdb, ch, r, an)
                if v: lm[lbl] = v
        elif fam == "PDE4D":
            for lbl, ch, r, an in [
                ("A_Gln369_NE2", "A", 369, "NE2"), ("A_Gln369_OE1", "A", 369, "OE1"),
                ("A_Phe372_CZ", "A", 372, "CZ"), ("A_Ile336_CD1", "A", 336, "CD1"),
                ("A_His160_NE2", "A", 160, "NE2"), ("A_Asp318_OD2", "A", 318, "OD2"),
            ]:
                v = try_atom_xyz(prot_pdb, ch, r, an)
                if v: lm[lbl] = v
        elif fam == "TLR8_Antag":
            for lbl, ch, r, an in [
                ("B_Gly351_O", "B", 351, "O"), ("B_Tyr348_OH", "B", 348, "OH"),
                ("B_Phe405_CZ", "B", 405, "CZ"), ("A_Val520_N", "A", 520, "N"),
                ("A_Phe495_CZ", "A", 495, "CZ"), ("A_Tyr567_OH", "A", 567, "OH"),
            ]:
                v = try_atom_xyz(prot_pdb, ch, r, an)
                if v: lm[lbl] = v
        elif fam == "TLR8_Imid":
            for lbl, ch, r, an in [
                ("A_Asp543_OD1", "A", 543, "OD1"), ("A_Asp543_OD2", "A", 543, "OD2"),
                ("A_Thr574_OG1", "A", 574, "OG1"), ("B_Phe405_CZ", "B", 405, "CZ"),
                ("B_Tyr348_OH", "B", 348, "OH"),
            ]:
                v = try_atom_xyz(prot_pdb, ch, r, an)
                if v: lm[lbl] = v
        elif fam == "TLR7":
            for lbl, ch, r, an in [
                ("A_Asp555_OD1", "A", 555, "OD1"), ("A_Asp555_OD2", "A", 555, "OD2"),
                ("A_Thr586_OG1", "A", 586, "OG1"), ("B_Phe408_CZ", "B", 408, "CZ"),
                ("B_Tyr356_OH", "B", 356, "OH"),
            ]:
                v = try_atom_xyz(prot_pdb, ch, r, an)
                if v: lm[lbl] = v
        elif fam == "cGAS":
            for lbl, ch, r, an in [
                ("A_Tyr436_OH", "A", 436, "OH"), ("A_Arg376_NH1", "A", 376, "NH1"),
                ("A_Arg376_NH2", "A", 376, "NH2"), ("A_Ser434_OG", "A", 434, "OG"),
                ("A_Asn482_OD1", "A", 482, "OD1"), ("A_Tyr248_OH", "A", 248, "OH"),
            ]:
                v = try_atom_xyz(prot_pdb, ch, r, an)
                if v: lm[lbl] = v
        elif fam == "hERG":
            for ch_h in ("A", "B", "C", "D"):
                for r, an in [(652, "OH"), (652, "CG"), (656, "CG"), (624, "OG"), (623, "OG1")]:
                    v = try_atom_xyz(prot_pdb, ch_h, r, an)
                    if v: lm[f"{ch_h}_Res{r}_{an}"] = v
        elif fam == "H1R":
            for lbl, ch, r, an in [
                ("A_Asp107_OD1", "A", 107, "OD1"), ("A_Asp107_OD2", "A", 107, "OD2"),
                ("A_Lys191_NZ", "A", 191, "NZ"), ("A_Lys179_NZ", "A", 179, "NZ"),
                ("A_Trp428_NE1", "A", 428, "NE1"), ("A_Tyr431_OH", "A", 431, "OH"),
                ("A_Asn198_OD1", "A", 198, "OD1"), ("A_Ser111_OG", "A", 111, "OG"),
            ]:
                v = try_atom_xyz(prot_pdb, ch, r, an)
                if v: lm[lbl] = v

        sdata = json.loads(sum_json.read_text()) if sum_json.exists() else {}
        pockets[key] = {
            "pdb_id": pdb_id,
            "family": fam,
            "resolution_A": res_a,
            "organism": org,
            "n_residues": n_res,
            "crystal_resname": lres,
            "crystal_ligand": cdesc,
            "crystal_span_A": span,
            "cofactors": [c[1] for c in cofs],
            "raw_pdb": str(raw_p),
            "crystal_pdb": str(crys_p),
            "receptor_pdb": str(prot_pdb),
            "receptor_pdbqt": str(prot_pdbqt),
            "polar_hd_donors": sdata.get("polar_hd_donors"),
            "backend": sdata.get("backend"),
            "center": ctr,
            "box_size": box_sz,
            "landmarks": lm,
        }

    (REC_DIR / "wave6_pockets.json").write_text(json.dumps(pockets, indent=2))
    print(f"\nSaved {len(pockets)} pH 7.4 protonated Wave 6 receptors -> {REC_DIR / 'wave6_pockets.json'}")
    for k, v in pockets.items():
        print(f"  {k:14s} | {v['resolution_A']:.2f} A | HD={v['polar_hd_donors']} | cofs={v['cofactors']} | landmarks={len(v['landmarks'])} | {v['backend']}")


if __name__ == "__main__":
    main()
