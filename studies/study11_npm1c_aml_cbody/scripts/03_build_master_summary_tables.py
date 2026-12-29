#!/usr/bin/env python3
"""
Build unified Master Summary Tables for Sim_P14 (all 36 jobs) including:
  - Scaffold-masked Kp & dG for all P14C drugs and 3-component P14A systems
    (resolving bimodal/core-shell geometry alongside exact box-center runner metrics)
  - Unified 36-job campaign audit table (MASTER_SIM_P14_36JOBS_AUDIT.csv)
  - Clinical genetics & FDA 60-drug oncology alignment table
  - Executive JSON metrics snapshot for reproducible figure & slide annotation

STRICTLY CPU-ONLY. Zero GPU calls.
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

CAMPAIGN_ROOT = Path(r"Z:\Matt\Sim_P14_NPM1c_AML_CBody_and_Oncology_DrugSponge")
RESULTS_DIR = CAMPAIGN_ROOT / "results"
MANIFEST_PATH = CAMPAIGN_ROOT / "p14_manifest.json"
LIVE_CSV = CAMPAIGN_ROOT / "LIVE_SIM_P14_NPM1C_SUMMARY.csv"
OUT_TABLES = CAMPAIGN_ROOT / "01_COMPLETE_ANALYSIS_AND_FIGURES" / "03_Master_Tables_and_Statistics"
OUT_CACHE = OUT_TABLES / "cache"

CLINICAL_GENETICS_CSV = Path(r"C:\Users\patel\.gemini\antigravity\scratch\contact-site-idr-llps\results\clinical_condensate_genetics_tier1.csv")
FDA_60_CSV = Path(r"C:\Users\patel\.gemini\antigravity\scratch\contact-site-idr-llps\results\atlas_60_fda_drugs_condensate_reassessment.csv")

RT_KCAL = 8.314462618e-3 * 310.15 / 4.184  # 0.61633 kcal/mol


def hedges_g(a: np.ndarray, b: np.ndarray) -> float:
    na, nb = len(a), len(b)
    va, vb = np.var(a, ddof=1), np.var(b, ddof=1)
    sp = math.sqrt(((na - 1) * va + (nb - 1) * vb) / max(1, na + nb - 2))
    if sp < 1e-12:
        return float("nan")
    return float(((np.mean(a) - np.mean(b)) / sp) * (1.0 - 3.0 / max(1.0, 4.0 * (na + nb) - 9.0)))


def main() -> None:
    manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    profiles = json.loads((OUT_CACHE / "p14_cg_profiles.json").read_text(encoding="utf-8"))
    df_t4 = pd.read_csv(OUT_TABLES / "Table4_P14C_Oncology_DrugSponge_and_IMAT_MOD1_Escape.csv")
    df_t1 = pd.read_csv(OUT_TABLES / "Table1_Master_CG_Condensate_and_DrugSponge_Summary.csv")
    df_t6 = pd.read_csv(OUT_TABLES / "Table6_P14B_ExplicitWater_MD_AllReplicates.csv")

    # Compute block-averaged scaffold-masked Kp for all P14C drugs
    scaf_blocks: dict[str, dict[str, list[float]]] = {}
    scaf_rows = []
    for _, row in df_t4.iterrows():
        jid = row["job_id"]
        drug = row["drug"]
        npz = np.load(RESULTS_DIR / jid / "species_z_profiles.npz", allow_pickle=True)
        scaf_arr = np.asarray(npz["NPM1c_W288fs"], dtype=float)
        drug_arr = np.asarray(npz[drug], dtype=float)
        eq_scaf = scaf_arr[len(scaf_arr) // 2 :]
        eq_drug = drug_arr[len(drug_arr) // 2 :]

        mean_scaf = eq_scaf.mean(axis=0)
        mean_drug = eq_drug.mean(axis=0)
        dense_mask = mean_scaf >= 0.50 * np.max(mean_scaf)
        dil_mask = mean_scaf <= 0.05 * np.max(mean_scaf)

        c_den_scaf = float(np.mean(mean_drug[dense_mask]))
        c_dil_scaf = float(np.mean(mean_drug[dil_mask]))
        kp_scaf = c_den_scaf / max(0.02, c_dil_scaf)
        dg_scaf = -RT_KCAL * math.log(max(1e-6, kp_scaf))

        # 5 equilibrium blocks
        b_scaf_kp = []
        b_scaf_dg = []
        for blk_s, blk_d in zip(np.array_split(eq_scaf, 5), np.array_split(eq_drug, 5)):
            ms = blk_s.mean(axis=0)
            md = blk_d.mean(axis=0)
            dm = ms >= 0.50 * np.max(ms)
            dl = ms <= 0.05 * np.max(ms)
            if not np.any(dl):
                dl = dil_mask
            kpb = float(np.mean(md[dm])) / max(0.02, float(np.mean(md[dl])))
            b_scaf_kp.append(kpb)
            b_scaf_dg.append(-RT_KCAL * math.log(max(1e-6, kpb)))
        scaf_blocks[drug] = {"Kp_scaf": b_scaf_kp, "dG_scaf": b_scaf_dg}
        kp_scaf_sem = float(np.std(b_scaf_kp, ddof=1) / math.sqrt(5))
        t_vs1, p_vs1 = stats.ttest_1samp(b_scaf_kp, 1.0)
        scaf_rows.append({
            "job_id": jid,
            "c_drug_in_scaf_dense": round(c_den_scaf, 4),
            "c_drug_in_scaf_dil": round(c_dil_scaf, 4),
            "Kp_scaf_masked": round(kp_scaf, 3),
            "Kp_scaf_masked_SEM": round(kp_scaf_sem, 3),
            "Kp_scaf_p_vs_1": round(float(p_vs1), 5),
            "dG_scaf_kcal_mol": round(dg_scaf, 3),
        })

    df_scaf = pd.DataFrame(scaf_rows)
    df_t4_enh = df_t4.merge(df_scaf, on="job_id")
    df_t4_enh.to_csv(OUT_TABLES / "Table4_P14C_Oncology_DrugSponge_and_IMAT_MOD1_Escape.csv", index=False)

    # Scaffold-masked pairwise tests vs IMAT_MOD1_Neutral
    scaf_stat_rows = []
    ref_kp = np.asarray(scaf_blocks["IMAT_MOD1_Neutral"]["Kp_scaf"])
    ref_dg = np.asarray(scaf_blocks["IMAT_MOD1_Neutral"]["dG_scaf"])
    for drug in ["Imatinib_Cat2", "Venetoclax_Cat1", "Revumenib_Cat1", "Doxorubicin_Cat1", "Cromolyn_Dianion"]:
        a_kp = np.asarray(scaf_blocks[drug]["Kp_scaf"])
        a_dg = np.asarray(scaf_blocks[drug]["dG_scaf"])
        t_k, p_k = stats.ttest_ind(a_kp, ref_kp, equal_var=False)
        t_d, p_d = stats.ttest_ind(a_dg, ref_dg, equal_var=False)
        scaf_stat_rows.append({
            "comparison": f"{drug} vs IMAT_MOD1_Neutral (Scaffold-Masked)",
            "Kp_A": round(float(np.mean(a_kp)), 3),
            "Kp_B_IMAT_MOD1": round(float(np.mean(ref_kp)), 3),
            "Kp_fold_ratio": round(float(np.mean(a_kp) / np.mean(ref_kp)), 3),
            "Kp_welch_p": round(float(p_k), 5),
            "Kp_hedges_g": round(hedges_g(a_kp, ref_kp), 3),
            "ddG_kcal_mol": round(float(np.mean(a_dg) - np.mean(ref_dg)), 3),
            "dG_welch_p": round(float(p_d), 5),
        })
    df_scaf_stats = pd.DataFrame(scaf_stat_rows)
    df_scaf_stats.to_csv(OUT_TABLES / "Table4B_P14C_ScaffoldMasked_Escape_Tests.csv", index=False)

    # Unified 36-job campaign audit table
    live_df = pd.read_csv(LIVE_CSV)
    total_gpu_min = float(live_df["elapsed_min"].sum())
    total_gpu_hr = total_gpu_min / 60.0
    worker_counts = live_df["worker_id"].value_counts().to_dict()

    # Merge key columns into unified master audit
    t1_sub = df_t1[["job_id", "debye_verified", "c_dense_focal_mg_mL", "dG_focal_kcal_mol", "r_coloc_focal_vs_scaffold", "r_coloc_focal_vs_KMT2A"]]
    t6_sub = df_t6[["job_id", "system", "condition", "rg_eq_A", "d_H2_H3_eq_A", "Q_native_H3", "mll1_peptide_rmsd_A", "interface_contacts_8A", "pocket_width_322_326_A"]]
    master = live_df.merge(t1_sub, on="job_id", how="left").merge(t6_sub, on="job_id", how="left")
    master = master.merge(df_scaf[["job_id", "Kp_scaf_masked", "Kp_scaf_masked_SEM", "dG_scaf_kcal_mol"]], on="job_id", how="left")
    master.to_csv(OUT_TABLES / "MASTER_SIM_P14_36JOBS_ALL_METRICS.csv", index=False)

    # Extract clinical alignment subset (oncology drugs in P14C + AML NPM1c+ in Tier-1 clinical genetics)
    if FDA_60_CSV.exists():
        fda = pd.read_csv(FDA_60_CSV)
        onco = fda[fda["Drug"].isin(["Venetoclax", "Imatinib", "Doxorubicin", "Cromolyn", "Tamoxifen", "Daunorubicin", "Abemaciclib", "Palbociclib", "Ibrutinib", "Vemurafenib"])]
        onco.to_csv(OUT_TABLES / "TableS5_Clinical_FDA_Oncology_Condensate_Alignment.csv", index=False)

    # Save executive metrics snapshot
    summary_snap = {
        "total_jobs": len(live_df),
        "completed_jobs": int((live_df["status"] == "COMPLETED").sum()),
        "failed_jobs": int((live_df["status"] != "COMPLETED").sum()),
        "total_gpu_minutes": round(total_gpu_min, 2),
        "total_gpu_hours": round(total_gpu_hr, 2),
        "workers": worker_counts,
        "debye_150mM_nm": 0.7785,
        "debye_300mM_nm": 0.5505,
        "p14c_scaf_masked_summary": df_t4_enh[["drug", "Kp", "Kp_SEM", "Kp_scaf_masked", "Kp_scaf_masked_SEM", "f_core40", "r_drug_vs_NPM1c", "r_drug_vs_KMT2A"]].to_dict(orient="records"),
        "p14c_scaf_escape_tests": scaf_stat_rows,
    }
    (OUT_CACHE / "p14_executive_snapshot.json").write_text(json.dumps(summary_snap, indent=2), encoding="utf-8")

    print("=== UNIFIED 36-JOB MASTER AUDIT COMPLETE ===")
    print(f"Total jobs: {len(live_df)}/36 completed | Total GPU time: {total_gpu_hr:.2f} hrs ({total_gpu_min:.1f} min)")
    print("Workers:", worker_counts)
    print("\n--- P14C Enhanced Table (Box-Center vs Scaffold-Masked Kp) ---")
    print(df_t4_enh[["drug", "Kp", "Kp_SEM", "Kp_scaf_masked", "Kp_scaf_masked_SEM", "f_core40", "r_drug_vs_NPM1c", "r_drug_vs_KMT2A"]].to_string(index=False))
    print("\n--- P14C Scaffold-Masked Escape Tests vs IMAT_MOD1 ---")
    print(df_scaf_stats.to_string(index=False))


if __name__ == "__main__":
    main()
