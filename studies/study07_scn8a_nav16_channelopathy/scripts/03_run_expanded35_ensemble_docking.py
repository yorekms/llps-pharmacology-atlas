# /// script
# requires-python = ">=3.10"
# dependencies = [
#     "gemmi",
#     "meeko",
#     "numpy",
#     "pandas",
#     "rdkit",
#     "scipy",
#     "scikit-learn",
# ]
# ///
"""Expanded 35-Drug Clinical ASM & Nav Blocker MD-Ensemble Docking Engine (AutoDock Vina v1.2.7).
Reuses all 1,638 cached poses from the original 17-drug panel verbatim and runs 1,729 new dockings
for 18 newly curated clinical ASMs, active metabolites, Class I antiarrhythmics, next-gen Nav
blockers & multi-class negative controls across all 91 receptors (10 genotypes x n=3 x 3 frames +
static cryo-EM 8FHD) -> 3,367 total Vina v1.2.7 dockings!

Strictly CPU-only (18 workers x --cpu 1 = 18/28 logical cores, 0% GPU load) & non-destructive:
all merged 35-drug tables saved under work/06-docking/expanded35/.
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
from sklearn.metrics import roc_auc_score

WORK = Path(r"C:\Users\patel\.gemini\antigravity\scratch\SCN8A_Panel_Campaign\work")
DOCK_DIR = WORK / "06-docking"
REC_DIR = DOCK_DIR / "receptors"
MAN_CSV = REC_DIR / "md_receptor_ensemble_manifest.csv"
LIG_QT_DIR = DOCK_DIR / "ligands" / "pdbqt"
EXP_LIG_DIR = DOCK_DIR / "ligands" / "expanded35"
OUT_POSES = DOCK_DIR / "poses"
OUT_EXP = DOCK_DIR / "expanded35"
OUT_EXP.mkdir(parents=True, exist_ok=True)

RT_310 = 0.001987204259 * 310.15  # 0.6163 kcal/mol at 310.15 K
GENOS = ["WT", "N1768D", "R1872W", "R1617Q", "I1327V", "T767I", "R850Q", "N984K", "N1466K", "N1877S"]
MUTS = [g for g in GENOS if g != "WT"]

MAX_VINA_WORKERS = 18  # 18 x (--cpu 1) = 18/28 logical CPU cores; leaves 10 cores completely free!

# Exact original 15 Pore + 17 New Pore = 32 Pore drugs
PORE_DRUGS = [
    # Original 9 Common Clinical ASMs
    "Carbamazepine", "Oxcarbazepine", "Eslicarbazepine", "Phenytoin",
    "Lacosamide", "Lamotrigine", "Cenobamate", "Rufinamide", "Cannabidiol",
    # New Clinical ASMs, Active Metabolite & Adjuncts (5)
    "CBZ-10,11-Epoxide", "Topiramate", "Zonisamide", "Clobazam", "Fenfluramine",
    # Original Selective I_NaP & Pore Probe (5)
    "Relutrigine", "GS-967", "Ranolazine", "Riluzole", "Lidocaine",
    # New Repurposed Class I Antiarrhythmics & Pore Blockers (6)
    "Mexiletine", "Flecainide", "Quinidine", "Propafenone", "Amitriptyline", "Bupivacaine",
    # New Next-Gen Clinical / Investigational Nav Blockers (4)
    "Eleclazine", "Vixotrigine", "Funapide", "Suzetrigine",
    # Multi-Class Non-Nav Clinical Negative Controls (3)
    "Levetiracetam", "Ethosuximide", "Gabapentin",
]

# Original 3 VSD-IV + 2 New VSD-IV (PF-05089771 + Ethosuximide neg ctrl) = 5 VSD-IV drugs
VSD4_DRUGS = ["NBI-921352", "ICA-121431", "PF-05089771", "Levetiracetam", "Ethosuximide"]


def load_receptor_heavy_atoms(pdb_path: Path) -> tuple[np.ndarray, list[tuple[int, str, str]]]:
    pts, meta = [], []
    for line in pdb_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if not line.startswith("ATOM  "):
            continue
        el = line[76:78].strip().upper()
        if el == "H":
            continue
        pts.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
        meta.append((int(line[22:26]), line[17:20].strip(), el))
    return np.array(pts, dtype=float), meta


def parse_top_pose_coords_and_scores(pdbqt_text: str) -> tuple[list[float], np.ndarray, list[str]]:
    scores, pts, elems = [], [], []
    in_m1 = False
    for line in pdbqt_text.splitlines():
        if line.startswith("MODEL 1"):
            in_m1 = True
        elif line.startswith("ENDMDL") and in_m1:
            in_m1 = False
        elif line.startswith("REMARK VINA RESULT:"):
            parts = line.split()
            if len(parts) >= 4:
                scores.append(float(parts[3]))
        elif in_m1 and line.startswith(("ATOM  ", "HETATM")):
            ad = line[77:79].strip().upper() if len(line) >= 78 else ""
            if ad in ("H", "HD"):
                continue
            pts.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
            elems.append(ad)
    return scores, np.array(pts, dtype=float) if pts else np.zeros((0, 3)), elems


def dock_single_job(task: dict) -> dict:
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
            "--exhaustiveness", "10",
            "--num_modes", "9",
            "--cpu", "1",
            "--seed", "42",
            "--out", str(out_qt),
        ]
        r = subprocess.run(cmd, capture_output=True, text=True)
        if r.returncode != 0 or not out_qt.exists():
            return {**task, "ok": False, "err": r.stderr.strip()[:200]}

    scores, pts, _ = parse_top_pose_coords_and_scores(out_qt.read_text(encoding="utf-8", errors="ignore"))
    if not scores:
        return {**task, "ok": False, "err": "no Vina scores"}

    dg_top1 = float(scores[0])
    arr = np.array(scores, dtype=float)
    smin = float(arr.min())
    w = np.exp(-(arr - smin) / RT_310)
    dg_bmean = float(np.sum(w * arr) / np.sum(w))

    cent = pts.mean(axis=0) if len(pts) else np.array([np.nan, np.nan, np.nan])
    r_ax = float(np.hypot(cent[0], cent[1])) if np.isfinite(cent[0]) else np.nan
    z_ax = float(cent[2]) if np.isfinite(cent[2]) else np.nan

    if task["site"] == "Pore":
        if z_ax < -10.0:
            subpocket = "Site_BIG_S6Gate"
        elif r_ax > 6.5:
            subpocket = "Fenestration"
        else:
            subpocket = "Central_Cavity"
    else:
        subpocket = "VSD4_Cleft"

    return {
        "ok": True,
        "site": task["site"],
        "compound_id": task["compound_id"],
        "genotype": task["genotype"],
        "replica": task["replica"],
        "t_ns": task["t_ns"],
        "snap_id": task["snap_id"],
        "vina_top1_kcal": round(dg_top1, 3),
        "vina_bmean_kcal": round(dg_bmean, 3),
        "n_modes": len(scores),
        "pose_cx": round(float(cent[0]), 2),
        "pose_cy": round(float(cent[1]), 2),
        "pose_cz": round(float(cent[2]), 2),
        "pose_r_axis": round(r_ax, 2),
        "subpocket": subpocket,
        "out_pdbqt": str(out_qt),
        "rec_pdb": task["rec_pdb"],
    }


def enrich_contacts(df: pd.DataFrame) -> pd.DataFrame:
    contact_cols = [
        "c_F1754", "c_Y1761", "c_res1768", "c_F1769", "c_res1327", "c_res984", "c_res1466", "c_IFM",
        "c_DEKA", "c_Y1555_W1556", "c_res1617", "c_R1623_R1626", "n_hbond_proxy", "top_contact_residues",
    ]
    for c in contact_cols:
        df[c] = 0 if c != "top_contact_residues" else ""

    for rec_pdb_str, grp in df.groupby("rec_pdb"):
        rec_pts, rec_meta = load_receptor_heavy_atoms(Path(rec_pdb_str))
        tree = cKDTree(rec_pts)
        for idx, row in grp.iterrows():
            _, lig_pts, lig_el = parse_top_pose_coords_and_scores(Path(row["out_pdbqt"]).read_text(encoding="utf-8", errors="ignore"))
            if len(lig_pts) == 0:
                continue
            hits = tree.query_ball_point(lig_pts, r=4.2)
            res_counts: dict[str, int] = {}
            res_ids_hit: set[int] = set()
            hb_pairs = set()
            for li, nbrs in enumerate(hits):
                is_lig_pol = lig_el[li] in ("N", "NA", "OA", "O", "SA", "F")
                for ni in nbrs:
                    ri, rn, rel = rec_meta[ni]
                    res_ids_hit.add(ri)
                    key = f"{rn}{ri}"
                    res_counts[key] = res_counts.get(key, 0) + 1
                    if is_lig_pol and rel in ("N", "O", "S"):
                        if float(np.linalg.norm(lig_pts[li] - rec_pts[ni])) <= 3.5:
                            hb_pairs.add((li, ri))

            df.at[idx, "c_F1754"] = int(1754 in res_ids_hit)
            df.at[idx, "c_Y1761"] = int(1761 in res_ids_hit)
            df.at[idx, "c_res1768"] = int(1768 in res_ids_hit)
            df.at[idx, "c_F1769"] = int(1769 in res_ids_hit)
            df.at[idx, "c_res1327"] = int(1327 in res_ids_hit)
            df.at[idx, "c_res984"] = int(984 in res_ids_hit)
            df.at[idx, "c_res1466"] = int(1466 in res_ids_hit)
            df.at[idx, "c_IFM"] = int(bool(res_ids_hit & {1479, 1480, 1481}))
            df.at[idx, "c_DEKA"] = int(bool(res_ids_hit & {370, 936, 1413, 1705}))
            df.at[idx, "c_Y1555_W1556"] = int(bool(res_ids_hit & {1555, 1556}))
            df.at[idx, "c_res1617"] = int(1617 in res_ids_hit)
            df.at[idx, "c_R1623_R1626"] = int(bool(res_ids_hit & {1620, 1623, 1626}))
            df.at[idx, "n_hbond_proxy"] = len(hb_pairs)
            top_r = sorted(res_counts.items(), key=lambda x: -x[1])[:6]
            df.at[idx, "top_contact_residues"] = ";".join(f"{k}({v})" for k, v in top_r)
    return df


def compute_n3_statistics(df: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    md_df = df[df["genotype"] != "8FHD_static"].copy()
    rep_rows = []
    for (site, cid, geno, rep), g in md_df.groupby(["site", "compound_id", "genotype", "replica"]):
        e_arr = g["vina_top1_kcal"].to_numpy(dtype=float)
        emin = float(e_arr.min())
        dg_ens_boltz = float(emin - RT_310 * math.log(float(np.mean(np.exp(-(e_arr - emin) / RT_310)))))
        rep_rows.append({
            "site": site, "compound_id": cid, "genotype": geno, "replica": int(rep),
            "dg_boltz_kcal": round(dg_ens_boltz, 3),
            "dg_mean_kcal": round(float(np.mean(e_arr)), 3),
            "dg_best_kcal": round(emin, 3),
            "frac_F1754": round(float(g["c_F1754"].mean()), 3),
            "frac_Y1761": round(float(g["c_Y1761"].mean()), 3),
            "frac_res1768": round(float(g["c_res1768"].mean()), 3),
            "frac_res1327": round(float(g["c_res1327"].mean()), 3),
            "frac_res984": round(float(g["c_res984"].mean()), 3),
            "frac_res1466": round(float(g["c_res1466"].mean()), 3),
            "frac_YW1555": round(float(g["c_Y1555_W1556"].mean()), 3),
            "frac_res1617": round(float(g["c_res1617"].mean()), 3),
            "frac_R1623_26": round(float(g["c_R1623_R1626"].mean()), 3),
            "frac_cavity": round(float((g["subpocket"] == "Central_Cavity").mean()), 3),
            "frac_fenestration": round(float((g["subpocket"] == "Fenestration").mean()), 3),
            "frac_site_big": round(float((g["subpocket"] == "Site_BIG_S6Gate").mean()), 3),
            "mean_hbonds": round(float(g["n_hbond_proxy"].mean()), 2),
        })
    rep_df = pd.DataFrame(rep_rows)

    stat_rows = []
    static_df = df[df["genotype"] == "8FHD_static"]
    for (site, cid), g_drug in rep_df.groupby(["site", "compound_id"]):
        wt_vals = g_drug[g_drug["genotype"] == "WT"]["dg_boltz_kcal"].to_numpy(dtype=float)
        wt_mean = float(np.mean(wt_vals))
        wt_sd = float(np.std(wt_vals, ddof=1))
        st_sub = static_df[(static_df["site"] == site) & (static_df["compound_id"] == cid)]
        st_val = float(st_sub["vina_top1_kcal"].iloc[0]) if len(st_sub) else np.nan

        for geno in GENOS:
            gv = g_drug[g_drug["genotype"] == geno]
            vals = gv["dg_boltz_kcal"].to_numpy(dtype=float)
            m = float(np.mean(vals))
            sd = float(np.std(vals, ddof=1))
            ddg = m - wt_mean
            ki_ratio = float(math.exp(ddg / RT_310))
            if geno == "WT":
                p_2s, cohen_d = 1.0, 0.0
            else:
                _, p_2s = stats.ttest_ind(vals, wt_vals, equal_var=False)
                pooled = math.sqrt(0.5 * (sd ** 2 + wt_sd ** 2))
                cohen_d = ddg / pooled if pooled > 1e-9 else 0.0
            stat_rows.append({
                "site": site, "compound_id": cid, "genotype": geno,
                "static_8fhd_kcal": round(st_val, 3) if np.isfinite(st_val) else np.nan,
                "dg_boltz_mean": round(m, 3),
                "dg_boltz_sd": round(sd, 3),
                "dg_boltz_sem": round(sd / math.sqrt(len(vals)), 3),
                "dg_mean_3snap": round(float(gv["dg_mean_kcal"].mean()), 3),
                "ddg_vs_wt_kcal": round(ddg, 3),
                "ki_fold_vs_wt": round(ki_ratio, 2),
                "cohen_d": round(float(cohen_d), 2),
                "p_welch_2s": round(float(p_2s), 4),
                "rep_vals": ";".join(f"{v:.2f}" for v in vals),
                "frac_F1754": round(float(gv["frac_F1754"].mean()), 2),
                "frac_Y1761": round(float(gv["frac_Y1761"].mean()), 2),
                "frac_res1768": round(float(gv["frac_res1768"].mean()), 2),
                "frac_res1327": round(float(gv["frac_res1327"].mean()), 2),
                "frac_res984": round(float(gv["frac_res984"].mean()), 2),
                "frac_res1466": round(float(gv["frac_res1466"].mean()), 2),
                "frac_YW1555": round(float(gv["frac_YW1555"].mean()), 2),
                "frac_res1617": round(float(gv["frac_res1617"].mean()), 2),
                "frac_R1623_26": round(float(gv["frac_R1623_26"].mean()), 2),
                "frac_cavity": round(float(gv["frac_cavity"].mean()), 2),
                "frac_fenestration": round(float(gv["frac_fenestration"].mean()), 2),
                "frac_site_big": round(float(gv["frac_site_big"].mean()), 2),
                "mean_hbonds": round(float(gv["mean_hbonds"].mean()), 2),
            })
    return rep_df, pd.DataFrame(stat_rows)


def build_master_and_paired(df: pd.DataFrame, st: pd.DataFrame):
    desc = pd.read_csv(EXP_LIG_DIR / "scn8a_expanded35_descriptors.csv")
    ph74 = pd.read_csv(EXP_LIG_DIR / "scn8a_expanded35_ph74_final.csv")
    q_map = ph74.set_index("compound_id")["net_charge"].to_dict()

    piv_m = st.pivot_table(index=["site", "compound_id"], columns="genotype", values="dg_boltz_mean").reset_index()
    piv_d = st.pivot_table(index=["site", "compound_id"], columns="genotype", values="ddg_vs_wt_kcal").reset_index()
    piv_s = st.pivot_table(index=["site", "compound_id"], columns="genotype", values="static_8fhd_kcal").reset_index()
    md_raw = df[df["genotype"] != "8FHD_static"]

    master_rows = []
    for _, r in desc.iterrows():
        cid = r["compound_id"]
        site = r["target_site"]
        rm = piv_m[(piv_m["site"] == site) & (piv_m["compound_id"] == cid)].iloc[0]
        rd = piv_d[(piv_d["site"] == site) & (piv_d["compound_id"] == cid)].iloc[0]
        rs = piv_s[(piv_s["site"] == site) & (piv_s["compound_id"] == cid)].iloc[0]
        best_pose = md_raw[(md_raw["compound_id"] == cid) & (md_raw["site"] == site)].sort_values("vina_top1_kcal").iloc[0]

        wt_dg = float(rm["WT"])
        le_wt = -wt_dg / float(r["HeavyAtoms"])
        mut_dgs = {g: float(rm[g]) for g in MUTS}
        mut_ddgs = {g: float(rd[g]) for g in MUTS}
        best_mut_g = min(MUTS, key=lambda g: mut_dgs[g])

        row_d = {
            "compound_id": cid, "CID": int(r["CID"]), "SMILES": r["SMILES"],
            "drug_class": r["drug_class"], "target_site": site, "clinical_note": r["clinical_note"],
            "net_charge_pH74": int(q_map[cid]),
            "MW": round(float(r["MW"]), 1), "cLogP": round(float(r["cLogP"]), 2),
            "TPSA": round(float(r["TPSA"]), 1), "RotB": int(r["RotB"]),
            "HeavyAtoms": int(r["HeavyAtoms"]), "CNS_MPO": round(float(r["CNS_MPO"]), 2),
            "Static_8FHD_kcal": round(float(rs["WT"]), 2),
            "WT_dG_kcal": round(wt_dg, 2),
        }
        for g in MUTS:
            row_d[f"{g}_dG_kcal"] = round(mut_dgs[g], 2)
        for g in MUTS:
            row_d[f"ddG_{g}"] = round(mut_ddgs[g], 2)
        row_d.update({
            "Mean_All9_dG_kcal": round(float(np.mean(list(mut_dgs.values()))), 2),
            "Mean_All9_ddG": round(float(np.mean(list(mut_ddgs.values()))), 2),
            "Best_Mut_Genotype": best_mut_g,
            "Best_Mut_dG_kcal": round(mut_dgs[best_mut_g], 2),
            "Best_Mut_ddG": round(min(mut_ddgs.values()), 2),
            "LE_WT": round(le_wt, 3),
            "champion_snap": str(best_pose["snap_id"]),
            "champion_vina_kcal": round(float(best_pose["vina_top1_kcal"]), 2),
            "champion_pdbqt": str(best_pose["out_pdbqt"]),
            "champion_rec_pdb": str(best_pose["rec_pdb"]),
        })
        master_rows.append(row_d)

    master_df = pd.DataFrame(master_rows)
    master_df.to_csv(OUT_EXP / "scn8a_expanded35_master_pharmacology_summary.csv", index=False)

    # Paired stats across key drug classes + Multi-Control ROC-AUC (3 non-Nav negative controls vs Active Nav Pore blockers!)
    summary = {}
    groups = [
        ("Common_ASM_9",     master_df[master_df["drug_class"] == "Common_ASM"]),
        ("ClassI_Nav_6",     master_df[master_df["drug_class"] == "ClassI_Nav"]),
        ("NextGen_INaP_8",   master_df[master_df["drug_class"].isin(["Selective_INaP", "NextGen_Nav"])]),
        ("All_Active_Nav_27",master_df[(master_df["target_site"] == "Pore") & (~master_df["drug_class"].isin(["Neg_Control_ASM", "Adjunct_ASM"]))]),
    ]
    for label, sub in groups:
        wt_v = sub["WT_dG_kcal"].to_numpy()
        summary[label] = {}
        for g in MUTS:
            mv = sub[f"{g}_dG_kcal"].to_numpy()
            diff = mv - wt_v
            _, p_t = stats.ttest_rel(mv, wt_v)
            try:
                _, p_w = stats.wilcoxon(diff)
            except Exception:
                p_w = np.nan
            summary[label][g] = {
                "mean_ddg": round(float(np.mean(diff)), 3),
                "n_tighter": f"{int(np.sum(diff < 0))}/{len(diff)}",
                "paired_t_p": round(float(p_t), 5),
                "wilcoxon_p": round(float(p_w), 5) if np.isfinite(p_w) else None,
            }

    # Multi-Control ROC-AUC (27 Active Nav Pore Blockers vs 3 Non-Nav Clinical ASMs: Levetiracetam, Ethosuximide, Gabapentin)
    act_df = master_df[(master_df["target_site"] == "Pore") & (~master_df["drug_class"].isin(["Neg_Control_ASM", "Adjunct_ASM"]))]
    neg_df = master_df[master_df["drug_class"] == "Neg_Control_ASM"]
    roc_all10 = {}
    for g in GENOS:
        col = f"{g}_dG_kcal"
        y_true = [1] * len(act_df) + [0] * len(neg_df)
        y_score = list(-act_df[col].to_numpy()) + list(-neg_df[col].to_numpy())
        auc = float(roc_auc_score(y_true, y_score))
        roc_all10[g] = {
            "roc_auc": round(auc, 4),
            "active_mean": round(float(act_df[col].mean()), 2),
            "neg_mean": round(float(neg_df[col].mean()), 2),
            "neg_best": round(float(neg_df[col].min()), 2),
            "gap_means": round(float(neg_df[col].mean() - act_df[col].mean()), 2),
        }
    summary["MultiControl_ROC_AUC_All10"] = roc_all10
    (OUT_EXP / "stage2_expanded35_paired_stats.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print("Multi-Control ROC-AUC across 10 genotypes:", {g: v["roc_auc"] for g, v in roc_all10.items()}, flush=True)


def main():
    t0 = time.time()
    man = pd.read_csv(MAN_CSV)
    receptors = man.to_dict("records")
    receptors.append({
        "snap_id": "8FHD_static_WT", "genotype": "8FHD_static", "replica": 0, "t_ns": 0.0,
        "pdb": str(REC_DIR / "8FHD_static_WT_ph74.pdb"),
        "pdbqt": str(REC_DIR / "8FHD_static_WT_ph74.pdbqt"),
        "pore_cx": 0.0, "pore_cy": 0.0, "pore_cz": -7.5,
        "vsd4_cx": -3.8, "vsd4_cy": 35.2, "vsd4_cz": 8.0,
    })

    tasks = []
    for rec in receptors:
        sid = rec["snap_id"]
        for cid in PORE_DRUGS:
            tasks.append({
                "site": "Pore", "compound_id": cid, "genotype": rec["genotype"],
                "replica": int(rec["replica"]), "t_ns": float(rec["t_ns"]), "snap_id": sid,
                "rec_pdb": rec["pdb"], "rec_pdbqt": rec["pdbqt"],
                "lig_pdbqt": str(LIG_QT_DIR / f"{cid}.pdbqt"),
                "cx": float(rec["pore_cx"]), "cy": float(rec["pore_cy"]), "cz": float(rec["pore_cz"]),
                "sx": 22, "sy": 22, "sz": 26,
                "out_pdbqt": str(OUT_POSES / "Pore" / cid / f"{sid}.pdbqt"),
            })
        for cid in VSD4_DRUGS:
            tasks.append({
                "site": "VSD4", "compound_id": cid, "genotype": rec["genotype"],
                "replica": int(rec["replica"]), "t_ns": float(rec["t_ns"]), "snap_id": sid,
                "rec_pdb": rec["pdb"], "rec_pdbqt": rec["pdbqt"],
                "lig_pdbqt": str(LIG_QT_DIR / f"{cid}.pdbqt"),
                "cx": float(rec["vsd4_cx"]), "cy": float(rec["vsd4_cy"]), "cz": float(rec["vsd4_cz"]),
                "sx": 22, "sy": 22, "sz": 22,
                "out_pdbqt": str(OUT_POSES / "VSD4" / cid / f"{sid}.pdbqt"),
            })

    n_cached = sum(1 for t in tasks if Path(t["out_pdbqt"]).exists() and Path(t["out_pdbqt"]).stat().st_size >= 100)
    print(
        f"Launching {len(tasks)} AutoDock Vina v1.2.7 jobs ({n_cached} cached + {len(tasks) - n_cached} new) "
        f"across {MAX_VINA_WORKERS} CPU workers x 1 thread (18/28 cores, 0% GPU)...",
        flush=True,
    )

    results = []
    n_done = 0
    with concurrent.futures.ThreadPoolExecutor(max_workers=MAX_VINA_WORKERS) as ex:
        futs = [ex.submit(dock_single_job, t) for t in tasks]
        for fut in concurrent.futures.as_completed(futs):
            results.append(fut.result())
            n_done += 1
            if n_done % 200 == 0 or n_done == len(tasks):
                n_ok = sum(1 for r in results if r.get("ok"))
                print(f"  Progress: {n_done}/{len(tasks)} ({n_ok} ok, {time.time() - t0:.1f}s)", flush=True)

    ok_rows = [r for r in results if r.get("ok")]
    err_rows = [r for r in results if not r.get("ok")]
    if err_rows:
        print(f"[WARN] {len(err_rows)} failed jobs! Sample:", err_rows[:3], flush=True)
    assert len(ok_rows) == len(tasks), f"Expected 100% ({len(tasks)}), got {len(ok_rows)}"

    df = pd.DataFrame(ok_rows)
    print(f"Computing receptor-ligand atomic contact fingerprints across all {len(df)} poses...", flush=True)
    df = enrich_contacts(df)
    df.to_csv(OUT_EXP / "stage2_expanded35_raw_3367.csv", index=False)

    rep_df, stat_df = compute_n3_statistics(df)
    rep_df.to_csv(OUT_EXP / "stage2_expanded35_replica_boltzmann.csv", index=False)
    stat_df.to_csv(OUT_EXP / "stage2_expanded35_genotype_n3_stats.csv", index=False)

    build_master_and_paired(df, stat_df)
    print(f"\nDONE! 100% ({len(df)}/{len(tasks)}) Expanded 35-Drug Vina dockings in {time.time() - t0:.1f}s -> {OUT_EXP}", flush=True)


if __name__ == "__main__":
    main()
