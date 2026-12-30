# /// script
# requires-python = ">=3.10"
# dependencies = [
#     "numpy",
#     "pandas",
#     "scipy",
# ]
# ///
"""Stage A: Comprehensive 8-Site Whole-Channel AutoDock Vina v1.2.7 Scan on hNav1.6 (WT).
Tests Sphingosine-1-phosphate (S1P_dianion q=-1 & S1P_zwitterion q=0) head-to-head against:
  - Matched lipid/sphingolipid specificity controls (Sphingosine, FTY720_P, LPA_18_1, LPC_16_0)
  - Canonical direct Nav channel OPENERS / POTENTIATORS (Veratridine, Batrachotoxin, Deltamethrin, Aconitine)
  - Verified Nav1.6 blockers & VSD4 gating modifiers (Relutrigine, Carbamazepine, NBI-921352)
  - Verified non-Nav clinical negative controls (Levetiracetam, Ethosuximide)
across ALL 8 canonical Nav1.6 functional sites on static cryo-EM 8FHD + n=3 independent WT MD replicas
(WT_rep1/2/3 at t=9.5 ns under -300 mV) = 480 AutoDock Vina v1.2.7 dockings (20 CPU workers, 0% GPU).
"""
from __future__ import annotations

import concurrent.futures
import json
import math
import subprocess
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from scipy.spatial import cKDTree

WORK = Path(r"C:\Users\patel\.gemini\antigravity\scratch\SCN8A_Panel_Campaign\work")
DOCK_DIR = WORK / "06-docking"
REC_DIR = DOCK_DIR / "receptors"
MAN_CSV = REC_DIR / "md_receptor_ensemble_manifest.csv"
RAW_8FHD = Path(r"C:\Users\patel\.gemini\antigravity\scratch\SCN8A_Panel_Campaign\runner\scn8a_panel_runner\reference\8fhd_opm_rigid.pdb")

STUDY = DOCK_DIR / "s1p_study"
LIG_CSV = STUDY / "ligands" / "s1p_panel_15ligands_master.csv"
POSE_DIR = STUDY / "poses_8site"
OUT_DIR = STUDY / "results"
OUT_DIR.mkdir(parents=True, exist_ok=True)

RT_310 = 0.001987204259 * 310.15  # 0.6163 kcal/mol
MAX_WORKERS = 10  # 10 workers x (--cpu 2) = 20/28 logical CPU cores (leaves 8 cores free for OS + RTX 4070 CUDA); 0% GPU

# Dynamically anchored pocket definitions (exact hNav1.6 8FHD residue numbering)
SITE_DEFS = {
    "Pore_Site2":         {"res": [399, 403, 964, 968, 1456, 1460, 1754, 1761], "box": (22, 22, 24),
                           "label": "Central Pore / Site-2 (BTX / Veratridine / F1754)"},
    "Fen_DII_DIII_Pyr":   {"res": [871, 872, 875, 879, 882, 930, 965, 968, 971, 1452, 1456], "box": (22, 22, 22),
                           "label": "DII-DIII Fenestration / Pyrethroid & Cryo-EM POPE"},
    "IFM_Inact_Collar":   {"res": [1325, 1327, 1329, 1478, 1479, 1480, 1481, 1651, 1655, 1659, 1765, 1768], "box": (22, 22, 22),
                           "label": "IFM Fast-Inactivation Receptor Collar (DIII-DIV)"},
    "VSD1_Activation":    {"res": [140, 144, 160, 164, 196, 200, 220, 223, 226], "box": (22, 22, 22),
                           "label": "VSD-I Activation Cleft (R220/R223/R226)"},
    "VSD2_Activation":    {"res": [767, 772, 795, 799, 822, 826, 844, 847, 850], "box": (22, 22, 22),
                           "label": "VSD-II Primary Activation Cleft (Site 4 / R844-R850)"},
    "VSD3_Coupling":      {"res": [1216, 1220, 1245, 1250, 1278, 1282, 1296, 1299, 1302], "box": (22, 22, 22),
                           "label": "VSD-III Coupling Cleft (Cryo-EM LPE 2010/2011)"},
    "VSD4_Inactivation":  {"res": [1545, 1551, 1555, 1556, 1595, 1617, 1620, 1623], "box": (22, 22, 22),
                           "label": "VSD-IV Fast-Inactivation Sensor (Site 3 / R1617-R1623)"},
    "S6_Gate_SiteBIG":    {"res": [407, 409, 411, 972, 974, 976, 1460, 1463, 1464, 1761, 1764, 1768], "box": (22, 22, 22),
                           "label": "Intracellular S6 Activation Gate / Site-BIG (N1768)"},
}

# Functional residue sets for interaction fingerprinting
VSD_GATING_RK = {
    220, 223, 226, 229,           # VSD-I S4
    844, 847, 850, 853, 856,      # VSD-II S4
    1296, 1299, 1302, 1305, 1309, # VSD-III S4
    1617, 1620, 1623, 1626, 1629, 1632, 1635, 1638,  # VSD-IV S4 & collar
}
IFM_MOTIF = {1479, 1480, 1481}
DEKA_MOTIF = {370, 936, 1413, 1705}
S6_GATE_RES = {407, 409, 410, 411, 971, 972, 974, 975, 976, 1460, 1463, 1464, 1764, 1767, 1768}
PYR_RES = {871, 872, 875, 878, 879, 882, 886, 965, 968, 971, 1452, 1455, 1456}
LA_RES = {1754, 1761}


def load_ca_and_axis(pdb_path: Path) -> tuple[dict[int, np.ndarray], np.ndarray]:
    ca = {}
    for line in pdb_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if line.startswith("ATOM  ") and line[12:16].strip() == "CA":
            ch = line[21]
            if ch in (" ", "A"):
                ri = int(line[22:26])
                ca[ri] = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])], dtype=float)
    # Pore axis XY center from DEKA + S6 gate
    axis_res = [370, 936, 1413, 1705, 409, 974, 1463, 1767]
    axis_xy = np.mean([ca[r][:2] for r in axis_res if r in ca], axis=0)
    return ca, axis_xy


def load_receptor_heavy(pdb_path: Path) -> tuple[np.ndarray, list[tuple[int, str, str, str]]]:
    pts, meta = [], []
    for line in pdb_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if not line.startswith("ATOM  "):
            continue
        el = line[76:78].strip().upper()
        if el == "H":
            continue
        pts.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
        meta.append((int(line[22:26]), line[17:20].strip(), line[12:16].strip(), el))
    return np.array(pts, dtype=float), meta


def load_8fhd_cryo_lipids() -> list[tuple[str, np.ndarray]]:
    lipids: dict[str, list[list[float]]] = {}
    for line in RAW_8FHD.read_text(encoding="utf-8", errors="ignore").splitlines():
        if line.startswith("HETATM") and line[21] == "A":
            rn = line[17:20].strip()
            if rn == "NAG":
                continue
            ri = line[22:26].strip()
            lipids.setdefault(f"{rn}_{ri}", []).append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
    return [(k, np.array(v, dtype=float)) for k, v in sorted(lipids.items())]


def parse_pose(pdbqt_text: str) -> tuple[list[float], np.ndarray, list[str], list[str]]:
    scores, pts, ad_types, atom_names = [], [], [], []
    in_m1 = False
    for line in pdbqt_text.splitlines():
        if line.startswith("MODEL 1"):
            in_m1 = True
        elif line.startswith("ENDMDL") and in_m1:
            in_m1 = False
        elif line.startswith("REMARK VINA RESULT:"):
            p = line.split()
            if len(p) >= 4:
                scores.append(float(p[3]))
        elif in_m1 and line.startswith(("ATOM  ", "HETATM")):
            ad = line[77:79].strip().upper() if len(line) >= 78 else ""
            if ad in ("H", "HD"):
                continue
            pts.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
            ad_types.append(ad)
            atom_names.append(line[12:16].strip())
    return scores, (np.array(pts, dtype=float) if pts else np.zeros((0, 3))), ad_types, atom_names


def run_one_job(task: dict) -> dict:
    out_qt = Path(task["out_pdbqt"])
    if not out_qt.exists() or out_qt.stat().st_size < 100:
        out_qt.parent.mkdir(parents=True, exist_ok=True)
        cmd = [
            "vina",
            "--receptor", task["rec_pdbqt"],
            "--ligand", task["lig_pdbqt"],
            "--center_x", f"{task['cx']:.3f}",
            "--center_y", f"{task['cy']:.3f}",
            "--center_z", f"{task['cz']:.3f}",
            "--size_x", str(task["sx"]),
            "--size_y", str(task["sy"]),
            "--size_z", str(task["sz"]),
            "--exhaustiveness", "8",
            "--num_modes", "9",
            "--cpu", "2",
            "--seed", "42",
            "--out", str(out_qt),
        ]
        if task.get("rotb", 0) >= 12 or task.get("heavy_atoms", 0) >= 35:
            cmd.extend(["--max_evals", "250000"])
        r = subprocess.run(cmd, capture_output=True, text=True)
        if r.returncode != 0 or not out_qt.exists():
            return {**task, "ok": False, "err": r.stderr.strip()[:240]}

    scores, pts, ad_types, _ = parse_pose(out_qt.read_text(encoding="utf-8", errors="ignore"))
    if not scores:
        return {**task, "ok": False, "err": "no Vina scores parsed"}

    arr = np.array(scores, dtype=float)
    smin = float(arr.min())
    w = np.exp(-(arr - smin) / RT_310)
    dg_bmean = float(np.sum(w * arr) / np.sum(w))
    cent = pts.mean(axis=0)
    rel_xy = pts[:, :2] - np.array([task["axis_x"], task["axis_y"]])
    r_atoms = np.hypot(rel_xy[:, 0], rel_xy[:, 1])
    r_cent = float(np.hypot(cent[0] - task["axis_x"], cent[1] - task["axis_y"]))
    r_min = float(r_atoms.min())
    n_lumen_atoms = int(np.sum((r_atoms < 4.0) & (pts[:, 2] > -16.0) & (pts[:, 2] < 10.0)))
    frac_lumen = round(n_lumen_atoms / max(1, len(pts)), 3)

    # Phosphate P atom coordinates if present (identifies where polar headgroup sits!)
    p_idxs = [i for i, a in enumerate(ad_types) if a == "P"]
    if p_idxs:
        p_xyz = pts[p_idxs[0]]
        p_r_axis = round(float(np.hypot(p_xyz[0] - task["axis_x"], p_xyz[1] - task["axis_y"])), 2)
        p_z = round(float(p_xyz[2]), 2)
    else:
        p_r_axis, p_z = np.nan, np.nan

    return {
        "ok": True,
        "site": task["site"],
        "compound_id": task["compound_id"],
        "ligand_class": task["ligand_class"],
        "genotype": task["genotype"],
        "replica": task["replica"],
        "t_ns": task["t_ns"],
        "snap_id": task["snap_id"],
        "vina_top1_kcal": round(float(scores[0]), 3),
        "vina_bmean_kcal": round(dg_bmean, 3),
        "n_modes": len(scores),
        "pose_cx": round(float(cent[0]), 2),
        "pose_cy": round(float(cent[1]), 2),
        "pose_cz": round(float(cent[2]), 2),
        "pose_r_axis": round(r_cent, 2),
        "pose_r_min_axis": round(r_min, 2),
        "frac_atoms_in_lumen_r4A": frac_lumen,
        "phosphorus_r_axis": p_r_axis,
        "phosphorus_z": p_z,
        "out_pdbqt": str(out_qt),
        "rec_pdb": task["rec_pdb"],
    }


def enrich_contacts_and_lipids(df: pd.DataFrame) -> pd.DataFrame:
    cryo_lipids = load_8fhd_cryo_lipids()
    # Precompute receptor coordinates for every receptor PDB
    extra_cols = [
        "n_contacts_4p2A", "n_hbond_proxy_3p5A", "n_saltbridge_RK_4p0A",
        "n_phos_RK_saltbridge_4p5A", "phos_nearest_RK_dist_A", "phos_nearest_RK_res",
        "c_F1754", "c_Y1761", "c_S6Gate", "c_Pyrethroid", "c_IFM", "c_DEKA", "c_VSD_GatingRK",
        "nearest_cryo_lipid", "min_dist_cryo_lipid_A", "top_contact_residues",
    ]
    for c in extra_cols:
        df[c] = "" if c in ("phos_nearest_RK_res", "nearest_cryo_lipid", "top_contact_residues") else 0.0

    for rec_pdb_str, grp in df.groupby("rec_pdb"):
        rec_pts, rec_meta = load_receptor_heavy(Path(rec_pdb_str))
        tree = cKDTree(rec_pts)
        # Identify basic N atoms on ARG/LYS (NZ, NH1, NH2, NE)
        rk_idx = [i for i, (ri, rn, an, el) in enumerate(rec_meta)
                  if rn in ("ARG", "LYS") and an in ("NZ", "NH1", "NH2", "NE")]
        rk_pts = rec_pts[rk_idx]
        rk_meta = [rec_meta[i] for i in rk_idx]
        rk_tree = cKDTree(rk_pts)

        is_static_8fhd = ("8FHD_static_WT" in rec_pdb_str)

        for idx, row in grp.iterrows():
            _, lig_pts, lig_ad, _ = parse_pose(Path(row["out_pdbqt"]).read_text(encoding="utf-8", errors="ignore"))
            if len(lig_pts) == 0:
                continue
            hits = tree.query_ball_point(lig_pts, r=4.2)
            res_counts: dict[str, int] = {}
            res_ids_hit: set[int] = set()
            hb_pairs = set()
            sb_pairs = set()
            total_c = 0

            # Identify phosphate atoms (P and any OA/O within 1.8 A of P)
            p_idxs = [i for i, a in enumerate(lig_ad) if a == "P"]
            phos_o_idxs = []
            if p_idxs:
                p_coord = lig_pts[p_idxs[0]]
                for i, a in enumerate(lig_ad):
                    if a in ("O", "OA") and float(np.linalg.norm(lig_pts[i] - p_coord)) <= 1.85:
                        phos_o_idxs.append(i)

            for li, nbrs in enumerate(hits):
                is_pol = lig_ad[li] in ("N", "NA", "OA", "O", "SA", "F", "P")
                is_anionic_o = (li in phos_o_idxs)
                for ni in nbrs:
                    total_c += 1
                    ri, rn, an, rel = rec_meta[ni]
                    res_ids_hit.add(ri)
                    key = f"{rn}{ri}"
                    res_counts[key] = res_counts.get(key, 0) + 1
                    d = float(np.linalg.norm(lig_pts[li] - rec_pts[ni]))
                    if is_pol and rel in ("N", "O", "S") and d <= 3.5:
                        hb_pairs.add((li, ri))
                    if is_anionic_o and rn in ("ARG", "LYS") and an in ("NZ", "NH1", "NH2", "NE") and d <= 4.0:
                        sb_pairs.add((li, ri))

            # Nearest ARG/LYS basic N to phosphate oxygens (or ligand polar atoms if no P)
            n_phos_rk = 0
            min_rk_d = np.nan
            min_rk_res = ""
            if phos_o_idxs:
                po_pts = lig_pts[phos_o_idxs]
                dists, inds = rk_tree.query(po_pts, k=1)
                best_k = int(np.argmin(dists))
                min_rk_d = round(float(dists[best_k]), 2)
                m_ri, m_rn, m_an, _ = rk_meta[int(inds[best_k])]
                min_rk_res = f"{m_rn}{m_ri}:{m_an}"
                # Count distinct ARG/LYS basic residues within 4.5 A of any phosphate oxygen
                rk_near = set()
                for nbr_list in rk_tree.query_ball_point(po_pts, r=4.5):
                    for k_i in nbr_list:
                        rk_near.add(rk_meta[k_i][0])
                n_phos_rk = len(rk_near)

            # On static 8FHD, check overlap with experimental cryo-EM co-resolved lipids!
            near_lip, near_lip_d = "", np.nan
            if is_static_8fhd:
                best_ld = 999.0
                for lname, lpts in cryo_lipids:
                    lt = cKDTree(lpts)
                    d_arr, _ = lt.query(lig_pts, k=1)
                    d_med = float(np.median(d_arr))
                    if d_med < best_ld:
                        best_ld = d_med
                        near_lip = lname
                near_lip_d = round(best_ld, 2)

            df.at[idx, "n_contacts_4p2A"] = total_c
            df.at[idx, "n_hbond_proxy_3p5A"] = len(hb_pairs)
            df.at[idx, "n_saltbridge_RK_4p0A"] = len(sb_pairs)
            df.at[idx, "n_phos_RK_saltbridge_4p5A"] = n_phos_rk
            df.at[idx, "phos_nearest_RK_dist_A"] = min_rk_d
            df.at[idx, "phos_nearest_RK_res"] = min_rk_res
            df.at[idx, "c_F1754"] = int(1754 in res_ids_hit)
            df.at[idx, "c_Y1761"] = int(1761 in res_ids_hit)
            df.at[idx, "c_S6Gate"] = int(bool(res_ids_hit & S6_GATE_RES))
            df.at[idx, "c_Pyrethroid"] = int(bool(res_ids_hit & PYR_RES))
            df.at[idx, "c_IFM"] = int(bool(res_ids_hit & IFM_MOTIF))
            df.at[idx, "c_DEKA"] = int(bool(res_ids_hit & DEKA_MOTIF))
            df.at[idx, "c_VSD_GatingRK"] = int(bool(res_ids_hit & VSD_GATING_RK))
            df.at[idx, "nearest_cryo_lipid"] = near_lip
            df.at[idx, "min_dist_cryo_lipid_A"] = near_lip_d
            top_r = sorted(res_counts.items(), key=lambda x: -x[1])[:6]
            df.at[idx, "top_contact_residues"] = ";".join(f"{k}({v})" for k, v in top_r)
    return df


def main():
    t0 = time.time()
    lig_df = pd.read_csv(LIG_CSV)
    man = pd.read_csv(MAN_CSV)
    # Use all 3 independent biological WT MD replicas at equilibrated -300 mV (t=9.5 ns) + static cryo-EM 8FHD
    wt_recs = man[(man["genotype"] == "WT") & (man["t_ns"] == 9.5)].to_dict("records")
    wt_recs.append({
        "snap_id": "8FHD_static_WT", "genotype": "8FHD_static", "replica": 0, "t_ns": 0.0,
        "pdb": str(REC_DIR / "8FHD_static_WT_ph74.pdb"),
        "pdbqt": str(REC_DIR / "8FHD_static_WT_ph74.pdbqt"),
    })

    # Precompute dynamic pocket centers on all 4 WT receptors and schedule slowest (high-RotB) ligands first!
    tasks = []
    for rec in wt_recs:
        ca, axis_xy = load_ca_and_axis(Path(rec["pdb"]))
        for sname, sdef in SITE_DEFS.items():
            pts = np.array([ca[r] for r in sdef["res"] if r in ca], dtype=float)
            ctr = pts.mean(axis=0)
            sx, sy, sz = sdef["box"]
            for _, lrow in lig_df.iterrows():
                cid = str(lrow["compound_id"])
                tasks.append({
                    "site": sname,
                    "compound_id": cid,
                    "ligand_class": str(lrow["ligand_class"]),
                    "rotb": int(lrow["RotB"]),
                    "heavy_atoms": int(lrow["HeavyAtoms"]),
                    "rotb_prio": int(lrow["RotB"]) + int(lrow["HeavyAtoms"]) // 3,
                    "genotype": str(rec["genotype"]),
                    "replica": int(rec["replica"]),
                    "t_ns": float(rec["t_ns"]),
                    "snap_id": str(rec["snap_id"]),
                    "rec_pdb": str(rec["pdb"]),
                    "rec_pdbqt": str(rec["pdbqt"]),
                    "lig_pdbqt": str(lrow["pdbqt_path"]),
                    "cx": float(ctr[0]), "cy": float(ctr[1]), "cz": float(ctr[2]),
                    "sx": sx, "sy": sy, "sz": sz,
                    "axis_x": float(axis_xy[0]), "axis_y": float(axis_xy[1]),
                    "out_pdbqt": str(POSE_DIR / sname / cid / f"{rec['snap_id']}.pdbqt"),
                })

    tasks.sort(key=lambda t: -t["rotb_prio"])
    n_cached = sum(1 for t in tasks if Path(t["out_pdbqt"]).exists() and Path(t["out_pdbqt"]).stat().st_size >= 100)
    print(f"Launching Stage A: {len(tasks)} Vina v1.2.7 jobs ({n_cached} cached + {len(tasks)-n_cached} new, exhaustiveness=8) "
          f"across {MAX_WORKERS} CPU workers (0% GPU)...", flush=True)

    results = []
    n_done = 0
    with concurrent.futures.ThreadPoolExecutor(max_workers=MAX_WORKERS) as ex:
        futs = [ex.submit(run_one_job, t) for t in tasks]
        for fut in concurrent.futures.as_completed(futs):
            results.append(fut.result())
            n_done += 1
            if n_done % 40 == 0 or n_done == len(tasks):
                n_ok = sum(1 for r in results if r.get("ok"))
                print(f"  Progress: {n_done}/{len(tasks)} ({n_ok} ok, {time.time()-t0:.1f}s)", flush=True)

    ok_rows = [r for r in results if r.get("ok")]
    err_rows = [r for r in results if not r.get("ok")]
    if err_rows:
        print(f"[WARN] {len(err_rows)} failed:", err_rows[:3], flush=True)
    assert len(ok_rows) == len(tasks), f"Expected {len(tasks)}, got {len(ok_rows)}"

    df = pd.DataFrame(ok_rows)
    print("Computing atomic contacts, phosphate-Arg/Lys salt bridges, pore lumen occlusion & cryo-EM lipid overlaps...", flush=True)
    df = enrich_contacts_and_lipids(df)
    df.to_csv(OUT_DIR / "stageA_8site_wt_raw_480.csv", index=False)

    # Summarize per (site, compound_id): Static 8FHD + WT MD n=3 Boltzmann mean +/- SD + Ligand Efficiency + Contacts!
    meta_map = lig_df.set_index("compound_id")
    md_df = df[df["genotype"] == "WT"].copy()
    st_df = df[df["genotype"] == "8FHD_static"].copy()

    sum_rows = []
    for (site, cid), g in md_df.groupby(["site", "compound_id"]):
        # Per-replica Boltzmann free energy over 3 snapshots
        rep_b = []
        for _, gr in g.groupby("replica"):
            ea = gr["vina_top1_kcal"].to_numpy(dtype=float)
            em = float(ea.min())
            rep_b.append(float(em - RT_310 * math.log(float(np.mean(np.exp(-(ea - em) / RT_310))))))
        rep_b = np.array(rep_b, dtype=float)
        st_sub = st_df[(st_df["site"] == site) & (st_df["compound_id"] == cid)]
        st_v = float(st_sub["vina_top1_kcal"].iloc[0]) if len(st_sub) else np.nan
        st_lip = str(st_sub["nearest_cryo_lipid"].iloc[0]) if len(st_sub) else ""
        st_lip_d = float(st_sub["min_dist_cryo_lipid_A"].iloc[0]) if len(st_sub) else np.nan

        ha = float(meta_map.loc[cid, "HeavyAtoms"])
        rotb = int(meta_map.loc[cid, "RotB"])
        dg_m = float(rep_b.mean())
        sum_rows.append({
            "site": site,
            "compound_id": cid,
            "ligand_class": str(meta_map.loc[cid, "ligand_class"]),
            "net_charge_pH74": int(meta_map.loc[cid, "net_charge_pH74"]),
            "HeavyAtoms": int(ha),
            "RotB": rotb,
            "static_8FHD_kcal": round(st_v, 3),
            "wt_md_boltz_mean": round(dg_m, 3),
            "wt_md_boltz_sd": round(float(rep_b.std(ddof=1)), 3),
            "wt_md_best_kcal": round(float(g["vina_top1_kcal"].min()), 3),
            "LE_wt_md": round(-dg_m / ha, 3),
            "mean_hbonds": round(float(g["n_hbond_proxy_3p5A"].mean()), 2),
            "mean_phos_RK_sb": round(float(g["n_phos_RK_saltbridge_4p5A"].mean()), 2),
            "min_phos_RK_dist_A": round(float(g["phos_nearest_RK_dist_A"].min()), 2) if g["phos_nearest_RK_dist_A"].notna().any() else np.nan,
            "mean_r_axis_A": round(float(g["pose_r_axis"].mean()), 2),
            "min_r_axis_A": round(float(g["pose_r_min_axis"].min()), 2),
            "mean_frac_lumen": round(float(g["frac_atoms_in_lumen_r4A"].mean()), 3),
            "frac_F1754": round(float(g["c_F1754"].mean()), 2),
            "frac_S6Gate": round(float(g["c_S6Gate"].mean()), 2),
            "frac_Pyrethroid": round(float(g["c_Pyrethroid"].mean()), 2),
            "frac_IFM": round(float(g["c_IFM"].mean()), 2),
            "frac_VSD_RK": round(float(g["c_VSD_GatingRK"].mean()), 2),
            "nearest_8FHD_lipid": st_lip,
            "dist_8FHD_lipid_A": round(st_lip_d, 2) if np.isfinite(st_lip_d) else np.nan,
        })

    sum_df = pd.DataFrame(sum_rows)
    sum_df.to_csv(OUT_DIR / "stageA_8site_wt_summary.csv", index=False)

    piv = sum_df.pivot(index="compound_id", columns="site", values="wt_md_boltz_mean")
    site_order = list(SITE_DEFS.keys())
    lig_order = list(lig_df["compound_id"])
    piv = piv.reindex(index=lig_order, columns=site_order)
    print("\n=== STAGE A: WT MD ENSEMBLE BOLTZMANN dG (kcal/mol) ACROSS ALL 8 NAV1.6 SITES ===")
    print(piv.round(2).to_string())

    piv_le = sum_df.pivot(index="compound_id", columns="site", values="LE_wt_md").reindex(index=lig_order, columns=site_order)
    print("\n=== STAGE A: LIGAND EFFICIENCY (LE = -dG / HeavyAtoms) ACROSS ALL 8 NAV1.6 SITES ===")
    print(piv_le.round(3).to_string())
    print(f"\nStage A complete in {time.time()-t0:.1f}s -> {OUT_DIR}", flush=True)


if __name__ == "__main__":
    main()
