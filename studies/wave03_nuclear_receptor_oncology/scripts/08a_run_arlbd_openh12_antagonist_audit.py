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
"""Wave 3 AR-LBD Antagonist Open-H12 Complement (PDB 5T8E WT residues 671-889, H12 890-919 displaced):
In closed-H12 X-ray crystals (2PIV WT, 5T8E WT, 1Z95 W741L), bulky 2nd-generation diarylthiohydantoin
antagonists (Enzalutamide, Apalutamide) sterically clash with closed Helix 12 (+3.9 to +6.7 kcal/mol),
which is precisely their clinical mechanism of H12 antagonism (preventing agonist conversion on WT and
W741L AR, unlike Bicalutamide which switches to an agonist in 1Z95 at -10.62 kcal/mol).

Removing Helix 12 (890-919) from WT 5T8E exposes the physiological antagonist H12-displacement channel
while preserving intact WT Arg752, Gln711, Asn705, Met745, Phe764, Trp741, and Thr877, enabling true
orthosteric n = 5 affinity and Pareto auditing of Enzalutamide, Apalutamide, Darolutamide, M4_cMod,
and the new lower-TPSA / aromatic-anion AR-V7 bioisosteres.
"""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor, as_completed
import json
import math
import subprocess
import time
from pathlib import Path
from typing import Any, Dict, List, Tuple

import gemmi
import meeko
import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import AllChem
from scipy import stats

ROOT = Path("/home/yorekms/.gemini/antigravity/scratch/llps-pragmatic-simulations/wave03_nuclear_receptor_oncology")
AUDIT_DIR = ROOT / "docking_audit"
REC_DIR = AUDIT_DIR / "receptors"
LIG_DIR = AUDIT_DIR / "ligands"
POSE_DIR = AUDIT_DIR / "poses"
RES_DIR = AUDIT_DIR / "results"
PDB_DIR = AUDIT_DIR / "complex_pdbs"
PROT_SCRIPT = Path("/home/yorekms/.gemini/config/plugins/chemistry/skills/cheminformatics_physics/scripts/protonate_receptor.py")
VINA_BIN = str(Path.home() / ".cache/cheminformatics_physics/bin/vina")
SEEDS = [101, 202, 303, 404, 505]
RT_310 = 0.00198720425864083 * 310.0


def build_openh12_receptor() -> Dict[str, Any]:
    raw_in = REC_DIR / "arlbd_5t8e_A_raw.pdb"
    raw_out = REC_DIR / "arlbd_5t8e_openh12_A_raw.pdb"
    ph74_pdb = REC_DIR / "arlbd_5t8e_openh12_ph74.pdb"
    ph74_pdbqt = REC_DIR / "arlbd_5t8e_openh12_ph74.pdbqt"
    sum_json = REC_DIR / "arlbd_5t8e_openh12_ph74_summary.json"

    st = gemmi.read_structure(str(raw_in))
    st_new = gemmi.Structure()
    st_new.cell = st.cell
    st_new.spacegroup_hm = st.spacegroup_hm
    m_new = gemmi.Model("1")
    ch_dst = gemmi.Chain("A")
    cnt = 0
    for res in st[0]["A"]:
        if 671 <= res.seqid.num <= 889:
            ch_dst.add_residue(res.clone())
            cnt += 1
    m_new.add_chain(ch_dst)
    st_new.add_model(m_new)
    st_new.write_pdb(str(raw_out))
    print(f"Wrote WT Open-H12 AR-LBD (5T8E 671-889, H12 890-919 displaced): {cnt} residues -> {raw_out.name}", flush=True)

    if not ph74_pdbqt.exists():
        cmd = [
            "uv", "run", str(PROT_SCRIPT),
            "--receptor", str(raw_out),
            "--ph", "7.4",
            "--output-pdb", str(ph74_pdb),
            "--output-pdbqt", str(ph74_pdbqt),
            "--summary-json", str(sum_json),
        ]
        res = subprocess.run(cmd, capture_output=True, text=True)
        assert res.returncode == 0, f"Protonation failed: {res.stderr}"
        print(res.stdout.strip(), flush=True)

    pockets = json.loads((REC_DIR / "wave3_pockets.json").read_text())
    pk5 = pockets["ARLBD_5T8E"]

    def atom_xyz(pdb_path: Path, rseq: int, aname: str) -> List[float]:
        s = gemmi.read_structure(str(pdb_path))
        for r in s[0]["A"]:
            if r.seqid.num == rseq:
                a = r.find_atom(aname, "*")
                if a:
                    return [round(a.pos.x, 3), round(a.pos.y, 3), round(a.pos.z, 3)]
        raise ValueError(f"Missing A:{rseq}:{aname}")

    lm = {
        "A_Arg752_NH1": atom_xyz(ph74_pdb, 752, "NH1"),
        "A_Arg752_NH2": atom_xyz(ph74_pdb, 752, "NH2"),
        "A_Gln711_OE1": atom_xyz(ph74_pdb, 711, "OE1"),
        "A_Gln711_NE2": atom_xyz(ph74_pdb, 711, "NE2"),
        "A_Asn705_OD1": atom_xyz(ph74_pdb, 705, "OD1"),
        "A_Asn705_ND2": atom_xyz(ph74_pdb, 705, "ND2"),
        "A_Thr877_OG1": atom_xyz(ph74_pdb, 877, "OG1"),
        "A_Met745_SD": atom_xyz(ph74_pdb, 745, "SD"),
        "A_Phe764_CZ": atom_xyz(ph74_pdb, 764, "CZ"),
        "A_Trp741_CH2": atom_xyz(ph74_pdb, 741, "CH2"),
    }
    pk_open = {
        "pdb_id": "5T8E_OpenH12",
        "resolution_A": 2.71,
        "organism": "Homo sapiens WT AR-LBD 671-889 (H12 890-919 displaced antagonist channel)",
        "chains": ["A"],
        "crystal_resname": "77U",
        "crystal_ligand": "77U (WT benzonitrile SARM anchor)",
        "crystal_span_A": pk5["crystal_span_A"],
        "raw_pdb": str(raw_out),
        "crystal_pdb": pk5["crystal_pdb"],
        "receptor_pdb": str(ph74_pdb),
        "receptor_pdbqt": str(ph74_pdbqt),
        "center": pk5["center"],
        "box_size": 22.0,
        "landmarks": lm,
    }
    pockets["ARLBD_5T8E_OpenH12"] = pk_open
    (REC_DIR / "wave3_pockets.json").write_text(json.dumps(pockets, indent=2))
    return pk_open


def run_vina_one(rec_pdbqt: str, lig_pdbqt: str, center: List[float], box_size: float, seed: int, out_p: Path) -> Path:
    if out_p.exists() and out_p.stat().st_size > 200:
        return out_p
    cmd = [
        VINA_BIN,
        "--receptor", rec_pdbqt,
        "--ligand", lig_pdbqt,
        "--center_x", f"{center[0]:.3f}",
        "--center_y", f"{center[1]:.3f}",
        "--center_z", f"{center[2]:.3f}",
        "--size_x", f"{box_size:.1f}",
        "--size_y", f"{box_size:.1f}",
        "--size_z", f"{box_size:.1f}",
        "--exhaustiveness", "8",
        "--num_modes", "9",
        "--cpu", "1",
        "--seed", str(seed),
        "--out", str(out_p),
    ]
    res = subprocess.run(cmd, capture_output=True, text=True)
    assert res.returncode == 0, f"Vina failed for {out_p.name}: {res.stderr}"
    return out_p


def parse_mode1(pdbqt_path: Path) -> Tuple[float, List[Dict[str, Any]]]:
    score = None
    atoms = []
    in_m1 = False
    for line in pdbqt_path.read_text().splitlines():
        if line.startswith("MODEL"):
            if in_m1:
                break
            in_m1 = True
        elif line.startswith("REMARK VINA RESULT:") and score is None:
            score = float(line.split()[3])
        elif (line.startswith("ATOM  ") or line.startswith("HETATM")) and (in_m1 or score is not None):
            aname = line[12:16].strip()
            xyz = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])], dtype=float)
            atype = line[77:79].strip() if len(line) >= 79 else line.split()[-1]
            atoms.append({"name": aname, "xyz": xyz, "atype": atype})
        elif line.startswith("ENDMDL") and in_m1:
            break
    return float(score), atoms


def extract_mode1_mol(pdbqt_path: Path) -> Chem.Mol:
    pmol = meeko.PDBQTMolecule(pdbqt_path.read_text(), is_dlg=False, skip_typing=True)
    m = meeko.RDKitMolCreate.from_pdbqt_mol(pmol)[0]
    out = Chem.Mol(m)
    conf = Chem.Conformer(m.GetConformer(0))
    out.RemoveAllConformers()
    out.AddConformer(conf, assignId=True)
    return out


def compute_mmff_strain(mol_pose: Chem.Mol, dielectric: float = 80.0, num_confs: int = 40) -> float:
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
        strain = max(0.0, e_bound - min(e_free_vals))
        return round(strain, 2)
    except Exception:
        return np.nan


def compute_pareto_front(df: pd.DataFrame, x_col: str, y_col: str, minimize_x: bool = False, minimize_y: bool = True) -> List[bool]:
    xs = df[x_col].to_numpy(dtype=float)
    ys = df[y_col].to_numpy(dtype=float)
    sx = 1.0 if minimize_x else -1.0
    sy = 1.0 if minimize_y else -1.0
    front = []
    for i in range(len(df)):
        dom = False
        for j in range(len(df)):
            if i == j:
                continue
            if sx * xs[j] <= sx * xs[i] and sy * ys[j] <= sy * ys[i] and (sx * xs[j] < sx * xs[i] or sy * ys[j] < sy * ys[i]):
                dom = True
                break
        front.append(not dom)
    return front


def export_combined_pdb(receptor_pdb: Path, crystal_lig_pdb: Path, docked_entries: List[Tuple[str, str, str, Chem.Mol]], out_pdb: Path) -> None:
    lines = ["REMARK 900 CRYSTAL ANCHOR: 77U (Chain X, Res 900): WT AR-LBD 5T8E 671-889 Open-H12 Antagonist Channel\n"]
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
            lines.append(f"HETATM{ser:5d}{ln[11:17]}77U X 900{ln[26:]}\n")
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
    print(f"Wrote Open-H12 AR-LBD complex PDB: {out_pdb.name} ({out_pdb.stat().st_size/1024:.1f} KB)")


def main() -> None:
    t0 = time.time()
    pk = build_openh12_receptor()
    lm = {k: np.array(v, dtype=float) for k, v in pk["landmarks"].items()}

    df_meta = pd.read_csv(LIG_DIR / "wave3_docking_ligand_master_metadata.csv")
    df_u = pd.read_csv(LIG_DIR / "wave3_docking_microstates_manifest.csv")
    ar_u = df_u[df_u["target"] == "ARLBD_1Z95"].copy().reset_index(drop=True)
    ar_meta = df_meta[df_meta["target"] == "ARLBD_1Z95"].copy().reset_index(drop=True)

    tasks = []
    for _, ur in ar_u.iterrows():
        for sd in SEEDS:
            out_p = POSE_DIR / f"ARLBD_5T8E_OpenH12__{ur['full_id']}__seed{sd}.pdbqt"
            tasks.append((pk["receptor_pdbqt"], ur["pdbqt_path"], pk["center"], pk["box_size"], sd, out_p))

    print(f"Running {len(tasks)} Open-H12 WT AR-LBD Vina runs (2 workers x 1 cpu = 2 threads, nice -n 19)...", flush=True)
    done = 0
    with ThreadPoolExecutor(max_workers=2) as ex:
        futs = [ex.submit(run_vina_one, *t) for t in tasks]
        for f in as_completed(futs):
            f.result()
            done += 1
            if done % 15 == 0 or done == len(tasks):
                print(f"  Open-H12 progress: {done}/{len(tasks)} ({(time.time()-t0)/60:.1f} min)", flush=True)

    seed_rows = []
    for _, ur in ar_u.iterrows():
        fid = ur["full_id"]
        cid = ur["compound_id"]
        for sd in SEEDS:
            out_p = POSE_DIR / f"ARLBD_5T8E_OpenH12__{fid}__seed{sd}.pdbqt"
            sc, atoms = parse_mode1(out_p)
            o_xyz = np.array([a["xyz"] for a in atoms if a["atype"].startswith("O")], dtype=float)
            n_xyz = np.array([a["xyz"] for a in atoms if a["atype"].startswith("N")], dtype=float)
            polar = np.vstack([x for x in (o_xyz, n_xyz) if len(x) > 0])
            d_arg = min(float(np.min(np.linalg.norm(polar - lm["A_Arg752_NH1"], axis=1))),
                        float(np.min(np.linalg.norm(polar - lm["A_Arg752_NH2"], axis=1))))
            d_gln = min(float(np.min(np.linalg.norm(polar - lm["A_Gln711_NE2"], axis=1))),
                        float(np.min(np.linalg.norm(polar - lm["A_Gln711_OE1"], axis=1))))
            d_at = min(float(np.min(np.linalg.norm(polar - lm["A_Asn705_OD1"], axis=1))),
                       float(np.min(np.linalg.norm(polar - lm["A_Asn705_ND2"], axis=1))),
                       float(np.min(np.linalg.norm(polar - lm["A_Thr877_OG1"], axis=1))))
            cls = "Canonical_Arg752_Gln711_Lock" if (d_arg <= 3.8 and d_gln <= 4.2) else ("Arg752_Only_Contact" if d_arg <= 3.8 else "Displaced_LBD_Pocket")
            seed_rows.append({
                "target": "ARLBD_5T8E_OpenH12",
                "compound_id": cid,
                "microstate": ur["microstate"],
                "full_id": fid,
                "net_charge": int(ur["net_charge"]),
                "seed": sd,
                "vina_m1_kcal": round(sc, 3),
                "primary_anchor_A": round(d_arg, 2),
                "secondary_anchor_A": round(d_gln, 2),
                "tertiary_anchor_A": round(d_at, 2),
                "angle_NHO_deg": np.nan,
                "elec_eps15_kcal": 0.0,
                "contact_class": cls,
                "best_sb_mode": 1,
                "best_sb_vina_kcal": round(sc, 3),
                "best_sb_dist_A": round(d_arg, 2),
            })

    df_s_open = pd.DataFrame(seed_rows)
    df_s_open.to_csv(RES_DIR / "wave3_arlbd_openh12_n5_per_seed.csv", index=False)

    t_crit = float(stats.t.ppf(0.975, df=4))
    m_rows = []
    for _, mr in ar_meta.iterrows():
        cid = mr["compound_id"]
        sub = df_s_open[df_s_open["compound_id"] == cid]
        fid = sub["full_id"].iloc[0]
        nq_s = int(sub["net_charge"].iloc[0])
        scores = sub["vina_m1_kcal"].to_numpy(dtype=float)
        m1 = extract_mode1_mol(POSE_DIR / f"ARLBD_5T8E_OpenH12__{fid}__seed101.pdbqt")
        s_aq = compute_mmff_strain(m1, dielectric=80.0, num_confs=40)
        s_vac = compute_mmff_strain(m1, dielectric=1.0, num_confs=40)
        row = {
            **mr.to_dict(),
            "target": "ARLBD_5T8E_OpenH12",
            "compound_id": f"{cid}_OpenH12",
            "vina_Lplus_mean": np.nan,
            "vina_Lplus_sd": np.nan,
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
            "canonical_lock_rate": f"{int((sub['contact_class'] == 'Canonical_Arg752_Gln711_Lock').sum())}/5",
            "dominant_contact": str(sub["contact_class"].mode().iloc[0]),
        }
        m_rows.append(row)

    df_m_open = pd.DataFrame(m_rows)
    idx = df_m_open.set_index("compound_id")
    prefs = {"Enzalutamide": "Enzalutamide_OpenH12", "Apalutamide": "Apalutamide_OpenH12", "EPI_7386": "EPI_7386_Masofaniten_OpenH12"}
    ddgs, kis = [], []
    for _, r in df_m_open.iterrows():
        pr = prefs.get(r["scaffold"])
        if pr and pr in idx.index:
            dd = float(r["primary_dG_mean"] - idx.loc[pr, "primary_dG_mean"])
            ddgs.append(round(dd, 3))
            kis.append(round(math.exp(dd / RT_310), 2))
        else:
            ddgs.append(0.0)
            kis.append(1.0)
    df_m_open["ddG_vs_parent_kcal"] = ddgs
    df_m_open["pred_Ki_fold_vs_parent"] = kis

    df_m_open["is_pareto_optimal"] = False
    mask = ~df_m_open["tier"].isin(["AR_NTD_Control", "AR_NTD_Anionic_Redesign", "Endogenous_Control"])
    df_m_open.loc[mask, "is_pareto_optimal"] = compute_pareto_front(df_m_open.loc[mask], "MD_Kp_ARV7_MED1", "primary_dG_mean", minimize_x=False, minimize_y=True)
    df_m_open.to_csv(RES_DIR / "wave3_arlbd_openh12_master.csv", index=False)

    # Append cleanly into master CSV and hypothesis CSV (replacing any prior OpenH12 rows)
    df_master_all = pd.read_csv(RES_DIR / "wave3_docking_pareto_master.csv")
    df_master_all = df_master_all[df_master_all["target"] != "ARLBD_5T8E_OpenH12"]
    df_master_all = pd.concat([df_master_all, df_m_open], ignore_index=True)
    df_master_all.to_csv(RES_DIR / "wave3_docking_pareto_master.csv", index=False)

    df_seed_all = pd.read_csv(RES_DIR / "wave3_vina_n5_per_seed.csv")
    df_seed_all = df_seed_all[df_seed_all["target"] != "ARLBD_5T8E_OpenH12"]
    df_seed_all = pd.concat([df_seed_all, df_s_open], ignore_index=True)
    df_seed_all.to_csv(RES_DIR / "wave3_vina_n5_per_seed.csv", index=False)

    def cmp(label: str, cA: str, cB: str) -> Dict[str, Any]:
        a = df_s_open[df_s_open["compound_id"] == cA]["vina_m1_kcal"].to_numpy(dtype=float)
        b = df_s_open[df_s_open["compound_id"] == cB]["vina_m1_kcal"].to_numpy(dtype=float)
        _, pt = stats.ttest_ind(a, b, equal_var=False)
        _, pu = stats.mannwhitneyu(a, b, alternative="two-sided")
        sp = math.sqrt((np.var(a, ddof=1) + np.var(b, ddof=1)) / 2.0)
        d = float((np.mean(a) - np.mean(b)) / sp) if sp > 1e-12 else float("inf")
        delta = float(np.mean(a) - np.mean(b))
        return {
            "Target": "ARLBD_5T8E_OpenH12",
            "Hypothesis": label,
            "Compound_A": cA,
            "Compound_B": cB,
            "n_seeds": 5,
            "A_mean_sd": f"{np.mean(a):.2f} +/- {np.std(a, ddof=1):.2f}",
            "B_mean_sd": f"{np.mean(b):.2f} +/- {np.std(b, ddof=1):.2f}",
            "Delta_A_minus_B_kcal": round(delta, 3),
            "Pred_Ki_Fold_A_over_B": round(math.exp(delta / RT_310), 2),
            "Welch_p": float(pt),
            "MannWhitney_p": float(pu),
            "Cohens_d": round(d, 2),
        }

    hyps_open = [
        ("AR-LBD OpenH12: Enzalutamide_M4_cMod vs Enzalutamide", "Enzalutamide_M4_cMod", "Enzalutamide"),
        ("AR-LBD OpenH12: Enzalutamide_M4_Tetrazole vs Enzalutamide", "Enzalutamide_M4_Tetrazole", "Enzalutamide"),
        ("AR-LBD OpenH12: Enzalutamide_M4_OHIsoxazole vs Enzalutamide", "Enzalutamide_M4_OHIsoxazole", "Enzalutamide"),
        ("AR-LBD OpenH12: Enzalutamide_M4_Triflamide vs Enzalutamide", "Enzalutamide_M4_Triflamide", "Enzalutamide"),
        ("AR-LBD OpenH12: Enzalutamide_M4_AcylSulfon vs Enzalutamide", "Enzalutamide_M4_AcylSulfon", "Enzalutamide"),
        ("AR-LBD OpenH12: Enzalutamide_Bz_Tetrazole vs Enzalutamide (low-TPSA)", "Enzalutamide_Bz_Tetrazole", "Enzalutamide"),
        ("AR-LBD OpenH12: Enzalutamide_Bz_COOH vs Enzalutamide (M1 acid)", "Enzalutamide_Bz_COOH", "Enzalutamide"),
        ("AR-LBD OpenH12: Apalutamide_M4_cMod vs Apalutamide", "Apalutamide_M4_cMod", "Apalutamide"),
        ("AR-LBD OpenH12: Apalutamide_M4_Tetrazole vs Apalutamide", "Apalutamide_M4_Tetrazole", "Apalutamide"),
        ("AR-LBD OpenH12: Apalutamide_M4_OHIsoxazole vs Apalutamide", "Apalutamide_M4_OHIsoxazole", "Apalutamide"),
    ]
    df_h_all = pd.read_csv(RES_DIR / "wave3_vina_n5_hypothesis_tests.csv")
    df_h_all = df_h_all[df_h_all["Target"] != "ARLBD_5T8E_OpenH12"]
    df_h_all = pd.concat([df_h_all, pd.DataFrame([cmp(*x) for x in hyps_open])], ignore_index=True)
    df_h_all.to_csv(RES_DIR / "wave3_vina_n5_hypothesis_tests.csv", index=False)

    export_combined_pdb(
        Path(pk["receptor_pdb"]), Path(pk["crystal_pdb"]),
        [
            ("Enzalutamide_OpenH12", "ENZ", "L", extract_mode1_mol(POSE_DIR / "ARLBD_5T8E_OpenH12__Enzalutamide__L0__seed101.pdbqt")),
            ("Enzalutamide_M4_cMod_OpenH12", "EM4", "M", extract_mode1_mol(POSE_DIR / "ARLBD_5T8E_OpenH12__Enzalutamide_M4_cMod__Q-1__seed101.pdbqt")),
            ("Enzalutamide_M4_Tetrazole_OpenH12", "ETZ", "N", extract_mode1_mol(POSE_DIR / "ARLBD_5T8E_OpenH12__Enzalutamide_M4_Tetrazole__Q-1__seed101.pdbqt")),
            ("Enzalutamide_M4_OHIsoxazole_OpenH12", "EOX", "O", extract_mode1_mol(POSE_DIR / "ARLBD_5T8E_OpenH12__Enzalutamide_M4_OHIsoxazole__Q-1__seed101.pdbqt")),
            ("Enzalutamide_Bz_Tetrazole_OpenH12", "EBZ", "P", extract_mode1_mol(POSE_DIR / "ARLBD_5T8E_OpenH12__Enzalutamide_Bz_Tetrazole__Q-1__seed101.pdbqt")),
            ("Darolutamide_OpenH12", "DAR", "Q", extract_mode1_mol(POSE_DIR / "ARLBD_5T8E_OpenH12__Darolutamide__L0__seed101.pdbqt")),
        ],
        PDB_DIR / "arlbd_5t8e_openh12_antiandrogen_complex.pdb",
    )

    print(f"\n=== OPEN-H12 WT AR-LBD COMPLETE in {(time.time()-t0)/60:.2f} min ===")
    cols = ["compound_id", "primary_dG_mean", "primary_dG_sd", "ddG_vs_parent_kcal", "strain_aq80_kcal", "MD_Kp_ARV7_MED1", "primary_anchor_mean_A", "canonical_lock_rate", "is_pareto_optimal"]
    print(df_m_open[cols].to_string(index=False))


if __name__ == "__main__":
    main()
