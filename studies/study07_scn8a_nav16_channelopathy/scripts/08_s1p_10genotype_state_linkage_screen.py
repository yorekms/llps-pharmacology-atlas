# /// script
# requires-python = ">=3.10"
# dependencies = [
#     "numpy",
#     "pandas",
#     "scipy",
# ]
# ///
"""Stage B: Full 10-Genotype (n=3 Independent MD Replicas + 8FHD = 31 Receptors) State-Dependent
& Allosteric Linkage Screen for S1P vs. Phosphate-Null Sphingosine vs. Canonical Nav Openers/Blocker.

Tests the thermodynamic linkage prediction of direct channel potentiation:
  If S1P directly promotes Nav1.6 opening, then by microscopic reversibility it MUST bind tighter
  to dilated/leaky/activated GoF conformations (ddG_mut_vs_WT < 0, negative r vs S6 gate diameter,
  cavity hydration, IFM loosening, and Na+ conductance) AND/OR show mutation-specific loss of affinity
  at gating-charge mutants (R850Q in VSD-II, R1617Q in VSD-IV, N1768D/N1877S/I1327V at S6/IFM).

Reuses cached WT & 8FHD poses from Stage A verbatim. 100% CPU-only (20 workers, 0% GPU).
"""
from __future__ import annotations

import argparse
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
REP_MD_CSV = Path(r"C:\Users\patel\.gemini\antigravity\scratch\llps-pharmacology-atlas\studies\study07_scn8a_nav16_channelopathy\data\replica_metrics_60runs.csv")

STUDY = DOCK_DIR / "s1p_study"
LIG_CSV = STUDY / "ligands" / "s1p_panel_15ligands_master.csv"
POSE_A = STUDY / "poses_8site"
POSE_B = STUDY / "poses_10geno"
OUT_DIR = STUDY / "results"
OUT_DIR.mkdir(parents=True, exist_ok=True)

RT_310 = 0.001987204259 * 310.15
MAX_WORKERS = 10  # 10 workers x --cpu 2 = 20/28 logical CPU cores; 0% GPU
GENOS = ["WT", "N1768D", "R1872W", "R1617Q", "I1327V", "T767I", "R850Q", "N984K", "N1466K", "N1877S"]
MUTS = [g for g in GENOS if g != "WT"]

SITE_DEFS = {
    "Pore_Site2":         {"res": [399, 403, 964, 968, 1456, 1460, 1754, 1761], "box": (22, 22, 24)},
    "Fen_DII_DIII_Pyr":   {"res": [871, 872, 875, 879, 882, 930, 965, 968, 971, 1452, 1456], "box": (22, 22, 22)},
    "IFM_Inact_Collar":   {"res": [1325, 1327, 1329, 1478, 1479, 1480, 1481, 1651, 1655, 1659, 1765, 1768], "box": (22, 22, 22)},
    "VSD1_Activation":    {"res": [140, 144, 160, 164, 196, 200, 220, 223, 226], "box": (22, 22, 22)},
    "VSD2_Activation":    {"res": [767, 772, 795, 799, 822, 826, 844, 847, 850], "box": (22, 22, 22)},
    "VSD3_Coupling":      {"res": [1216, 1220, 1245, 1250, 1278, 1282, 1296, 1299, 1302], "box": (22, 22, 22)},
    "VSD4_Inactivation":  {"res": [1545, 1551, 1555, 1556, 1595, 1617, 1620, 1623], "box": (22, 22, 22)},
    "S6_Gate_SiteBIG":    {"res": [407, 409, 411, 972, 974, 976, 1460, 1463, 1464, 1761, 1764, 1768], "box": (22, 22, 22)},
}

STAGEB_LIGANDS = ["S1P_dianion", "S1P_zwitterion", "Sphingosine", "Veratridine", "Deltamethrin", "Relutrigine"]


def load_ca_and_geom(pdb_path: Path) -> tuple[dict[int, np.ndarray], dict[str, float]]:
    ca = {}
    for line in pdb_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if line.startswith("ATOM  ") and line[12:16].strip() == "CA":
            ch = line[21]
            if ch in (" ", "A"):
                ca[int(line[22:26])] = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])], dtype=float)
    axis_res = [370, 936, 1413, 1705, 409, 974, 1463, 1767]
    axis_xy = np.mean([ca[r][:2] for r in axis_res if r in ca], axis=0)
    # Snapshot-specific conformational opening metrics
    d_s6_13 = float(np.linalg.norm(ca[409] - ca[1463]))
    d_s6_24 = float(np.linalg.norm(ca[974] - ca[1767]))
    d_fen_23 = float(np.linalg.norm(ca[879] - ca[1456]))
    d_fen_34 = float(np.linalg.norm(ca[1456] - ca[1754]))
    d_ifm_latch = float(np.linalg.norm(ca[1480] - ca[1327]))
    vsd2_z = float(np.mean([ca[r][2] for r in [844, 847, 850] if r in ca]))
    vsd4_z = float(np.mean([ca[r][2] for r in [1617, 1620, 1623] if r in ca]))
    geom = {
        "axis_x": float(axis_xy[0]), "axis_y": float(axis_xy[1]),
        "snap_s6_mean_diag_A": round(0.5 * (d_s6_13 + d_s6_24), 3),
        "snap_fen_DII_DIII_A": round(d_fen_23, 3),
        "snap_fen_DIII_DIV_A": round(d_fen_34, 3),
        "snap_ifm_F1480_I1327_A": round(d_ifm_latch, 3),
        "snap_vsd2_S4_z_A": round(vsd2_z, 3),
        "snap_vsd4_S4_z_A": round(vsd4_z, 3),
    }
    return ca, geom


def parse_pose(pdbqt_text: str) -> tuple[list[float], np.ndarray, list[str]]:
    scores, pts, ad_types = [], [], []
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
    return scores, (np.array(pts, dtype=float) if pts else np.zeros((0, 3))), ad_types


def run_job(task: dict) -> dict:
    # Reuse Stage A cache if present!
    cache_a = Path(task["cache_a_pdbqt"])
    out_qt = Path(task["out_pdbqt"])
    use_qt = cache_a if (cache_a.exists() and cache_a.stat().st_size >= 100) else out_qt

    if not use_qt.exists() or use_qt.stat().st_size < 100:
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
        if task.get("rotb", 0) >= 6 or task.get("heavy_atoms", 0) >= 24:
            cmd.extend(["--max_evals", "250000"])
        r = subprocess.run(cmd, capture_output=True, text=True)
        if r.returncode != 0 or not out_qt.exists():
            return {**task, "ok": False, "err": r.stderr.strip()[:240]}
        use_qt = out_qt

    scores, pts, ad_types = parse_pose(use_qt.read_text(encoding="utf-8", errors="ignore"))
    if not scores:
        return {**task, "ok": False, "err": "no Vina scores"}

    arr = np.array(scores, dtype=float)
    smin = float(arr.min())
    w = np.exp(-(arr - smin) / RT_310)
    dg_bmean = float(np.sum(w * arr) / np.sum(w))
    cent = pts.mean(axis=0)
    rel_xy = pts[:, :2] - np.array([task["axis_x"], task["axis_y"]])
    r_atoms = np.hypot(rel_xy[:, 0], rel_xy[:, 1])
    n_lumen = int(np.sum((r_atoms < 4.0) & (pts[:, 2] > -16.0) & (pts[:, 2] < 10.0)))

    return {
        "ok": True,
        "site": task["site"],
        "compound_id": task["compound_id"],
        "ligand_class": task["ligand_class"],
        "genotype": task["genotype"],
        "replica": task["replica"],
        "snap_id": task["snap_id"],
        "vina_top1_kcal": round(float(scores[0]), 3),
        "vina_bmean_kcal": round(dg_bmean, 3),
        "pose_r_axis": round(float(np.hypot(cent[0] - task["axis_x"], cent[1] - task["axis_y"])), 2),
        "pose_r_min_axis": round(float(r_atoms.min()), 2),
        "pose_cz": round(float(cent[2]), 2),
        "frac_atoms_in_lumen_r4A": round(n_lumen / max(1, len(pts)), 3),
        "snap_s6_mean_diag_A": task["snap_s6_mean_diag_A"],
        "snap_fen_DII_DIII_A": task["snap_fen_DII_DIII_A"],
        "snap_fen_DIII_DIV_A": task["snap_fen_DIII_DIV_A"],
        "snap_ifm_F1480_I1327_A": task["snap_ifm_F1480_I1327_A"],
        "snap_vsd2_S4_z_A": task["snap_vsd2_S4_z_A"],
        "snap_vsd4_S4_z_A": task["snap_vsd4_S4_z_A"],
        "out_pdbqt": str(use_qt),
        "rec_pdb": task["rec_pdb"],
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sites", nargs="+", default=["Fen_DII_DIII_Pyr", "Pore_Site2", "IFM_Inact_Collar", "VSD2_Activation"])
    args = ap.parse_args()

    t0 = time.time()
    lig_df = pd.read_csv(LIG_CSV).set_index("compound_id")
    man = pd.read_csv(MAN_CSV)
    # All 10 genotypes x n=3 independent biological replicas at t=9.5 ns (-300 mV) + 8FHD static
    recs = man[man["t_ns"] == 9.5].to_dict("records")
    recs.append({
        "snap_id": "8FHD_static_WT", "genotype": "8FHD_static", "replica": 0, "t_ns": 0.0,
        "pdb": str(REC_DIR / "8FHD_static_WT_ph74.pdb"),
        "pdbqt": str(REC_DIR / "8FHD_static_WT_ph74.pdbqt"),
    })

    tasks = []
    for rec in recs:
        ca, geom = load_ca_and_geom(Path(rec["pdb"]))
        for sname in args.sites:
            sdef = SITE_DEFS[sname]
            pts = np.array([ca[r] for r in sdef["res"] if r in ca], dtype=float)
            ctr = pts.mean(axis=0)
            sx, sy, sz = sdef["box"]
            for cid in STAGEB_LIGANDS:
                lrow = lig_df.loc[cid]
                tasks.append({
                    "site": sname,
                    "compound_id": cid,
                    "ligand_class": str(lrow["ligand_class"]),
                    "rotb": int(lrow["RotB"]),
                    "heavy_atoms": int(lrow["HeavyAtoms"]),
                    "rotb_prio": int(lrow["RotB"]) + int(lrow["HeavyAtoms"]) // 3,
                    "genotype": str(rec["genotype"]),
                    "replica": int(rec["replica"]),
                    "snap_id": str(rec["snap_id"]),
                    "rec_pdb": str(rec["pdb"]),
                    "rec_pdbqt": str(rec["pdbqt"]),
                    "lig_pdbqt": str(lrow["pdbqt_path"]),
                    "cx": float(ctr[0]), "cy": float(ctr[1]), "cz": float(ctr[2]),
                    "sx": sx, "sy": sy, "sz": sz,
                    **geom,
                    "cache_a_pdbqt": str(POSE_A / sname / cid / f"{rec['snap_id']}.pdbqt"),
                    "out_pdbqt": str(POSE_B / sname / cid / f"{rec['snap_id']}.pdbqt"),
                })

    tasks.sort(key=lambda t: -t["rotb_prio"])
    n_cached = sum(1 for t in tasks if (Path(t["cache_a_pdbqt"]).exists() and Path(t["cache_a_pdbqt"]).stat().st_size >= 100)
                   or (Path(t["out_pdbqt"]).exists() and Path(t["out_pdbqt"]).stat().st_size >= 100))
    print(f"Launching Stage B: {len(tasks)} Vina jobs across {len(args.sites)} sites x 31 receptors x 6 ligands "
          f"({n_cached} cached + {len(tasks)-n_cached} new, 20 CPU workers, 0% GPU)...", flush=True)

    results = []
    n_done = 0
    with concurrent.futures.ThreadPoolExecutor(max_workers=MAX_WORKERS) as ex:
        futs = [ex.submit(run_job, t) for t in tasks]
        for fut in concurrent.futures.as_completed(futs):
            results.append(fut.result())
            n_done += 1
            if n_done % 60 == 0 or n_done == len(tasks):
                n_ok = sum(1 for r in results if r.get("ok"))
                print(f"  Progress: {n_done}/{len(tasks)} ({n_ok} ok, {time.time()-t0:.1f}s)", flush=True)

    ok_rows = [r for r in results if r.get("ok")]
    assert len(ok_rows) == len(tasks), f"Expected {len(tasks)}, got {len(ok_rows)}"
    df = pd.DataFrame(ok_rows)

    # Merge replica-level MD conductance & hydration metrics (-300 mV efield)
    md_rep = pd.read_csv(REP_MD_CSV)
    ef = md_rep[md_rep["mode"] == "efield"][[
        "genotype", "replica", "S6_gate_min_clearance_A", "IFM_displacement_from_8FHD_A",
        "water_cavity", "water_gate", "gate_water_wire_frac", "na_cavity", "est_conductance_pS",
    ]].copy()
    df = df.merge(ef, on=["genotype", "replica"], how="left")
    df.to_csv(OUT_DIR / "stageB_10genotype_state_screen_raw.csv", index=False)

    # Genotype-level n=3 statistics vs WT + Allosteric Linkage Correlations across 30 MD trajectories!
    md_only = df[df["genotype"] != "8FHD_static"].copy()
    stat_rows = []
    linkage_rows = []

    for (site, cid), g in md_only.groupby(["site", "compound_id"]):
        wt_v = g[g["genotype"] == "WT"]["vina_top1_kcal"].to_numpy(dtype=float)
        wt_m = float(wt_v.mean())
        wt_sd = float(wt_v.std(ddof=1))
        for geno in GENOS:
            gv = g[g["genotype"] == geno]["vina_top1_kcal"].to_numpy(dtype=float)
            m = float(gv.mean())
            sd = float(gv.std(ddof=1))
            ddg = m - wt_m
            if geno == "WT":
                p_w, d_cohen = 1.0, 0.0
            else:
                _, p_w = stats.ttest_ind(gv, wt_v, equal_var=False)
                pool = math.sqrt(0.5 * (sd ** 2 + wt_sd ** 2))
                d_cohen = ddg / pool if pool > 1e-9 else 0.0
            stat_rows.append({
                "site": site, "compound_id": cid, "genotype": geno,
                "dg_mean_n3": round(m, 3), "dg_sd_n3": round(sd, 3),
                "ddg_vs_wt": round(ddg, 3), "p_welch": round(float(p_w), 4),
                "cohen_d": round(float(d_cohen), 2),
                "mean_frac_lumen": round(float(g[g["genotype"] == geno]["frac_atoms_in_lumen_r4A"].mean()), 3),
            })

        # Thermodynamic Allosteric Linkage Tests across all 30 independent MD replicas!
        # Negative correlation (r < 0) means tighter binding (more negative dG) as channel opens/dilates/conducts!
        y = g["vina_top1_kcal"].to_numpy(dtype=float)
        mut_mean = float(g[g["genotype"] != "WT"]["vina_top1_kcal"].mean())
        all9_ddg = mut_mean - wt_m
        _, p_mut_vs_wt = stats.ttest_ind(g[g["genotype"] != "WT"]["vina_top1_kcal"], wt_v, equal_var=False)

        lrow = {
            "site": site, "compound_id": cid,
            "WT_dG": round(wt_m, 3), "All9_GoF_dG": round(mut_mean, 3),
            "ddG_All9_vs_WT": round(all9_ddg, 3), "p_All9_vs_WT": round(float(p_mut_vs_wt), 4),
        }
        for col, short in [
            ("snap_s6_mean_diag_A", "S6_diag"),
            ("S6_gate_min_clearance_A", "S6_clear"),
            ("snap_fen_DII_DIII_A", "Fen23_w"),
            ("IFM_displacement_from_8FHD_A", "IFM_disp"),
            ("water_cavity", "H2O_cav"),
            ("gate_water_wire_frac", "Wire_frac"),
            ("est_conductance_pS", "Cond_pS"),
        ]:
            x = g[col].to_numpy(dtype=float)
            mask = np.isfinite(x) & np.isfinite(y)
            if mask.sum() >= 6 and np.std(x[mask]) > 1e-9:
                r_p, p_p = stats.pearsonr(x[mask], y[mask])
                r_s, p_s = stats.spearmanr(x[mask], y[mask])
            else:
                r_p, p_p, r_s, p_s = np.nan, np.nan, np.nan, np.nan
            lrow[f"r_{short}"] = round(float(r_p), 3) if np.isfinite(r_p) else np.nan
            lrow[f"p_{short}"] = round(float(p_p), 4) if np.isfinite(p_p) else np.nan
            lrow[f"rho_{short}"] = round(float(r_s), 3) if np.isfinite(r_s) else np.nan
        linkage_rows.append(lrow)

    stat_df = pd.DataFrame(stat_rows)
    link_df = pd.DataFrame(linkage_rows)
    stat_df.to_csv(OUT_DIR / "stageB_10genotype_n3_stats.csv", index=False)
    link_df.to_csv(OUT_DIR / "stageB_thermodynamic_linkage_summary.csv", index=False)

    print("\n=== STAGE B: THERMODYNAMIC LINKAGE (r < 0 = Prefers Open/Leaky GoF Channel State) ===")
    cols_show = ["site", "compound_id", "WT_dG", "All9_GoF_dG", "ddG_All9_vs_WT", "p_All9_vs_WT",
                 "r_S6_diag", "r_H2O_cav", "r_IFM_disp", "r_Cond_pS", "p_Cond_pS"]
    print(link_df[cols_show].to_string(index=False))
    print(f"\nStage B complete in {time.time()-t0:.1f}s -> {OUT_DIR}", flush=True)


if __name__ == "__main__":
    main()
