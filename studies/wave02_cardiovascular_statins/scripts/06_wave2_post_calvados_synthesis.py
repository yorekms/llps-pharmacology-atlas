#!/usr/bin/env python3
"""Wave 2 / Post-CALVADOS Synthesis: Couple Explicit OpenMM CALVADOS-2 Cardiac
& HMGCR Slab Donnan Potentials psi(z) and Densities Back into ARB / Beta-Blocker
/ Statin Partitioning (`results/calvados2_wave2_md_coupled_drug_partitioning.csv`)."""

from __future__ import annotations

from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path("/home/yorekms/.gemini/antigravity/scratch/llps-pragmatic-simulations/wave02_cv_arb_bb_statin")
RES_DIR = ROOT / "results"


def main() -> None:
    sum_csv = RES_DIR / "calvados2_wave2_summary.csv"
    if not sum_csv.exists():
        print("No calvados2_wave2_summary.csv yet.")
        return
    df_slabs = pd.read_csv(sum_csv)
    df_drugs = pd.read_csv(RES_DIR / "cv_drug_partitioning_and_redesigns.csv").set_index("Drug")

    key_drugs = [
        "Candesartan", "Candesartan_M3_NonMet", "Telmisartan", "Valsartan",
        "Losartan", "EXP3174_Losartan_Metab", "Irbesartan", "Irbesartan_M3_NonMet",
        "Carvedilol", "Carvedilol_M5_CF3", "Metoprolol", "Atenolol",
        "Atorvastatin", "Atorvastatin_M4_Fsp3", "Atorvastatin_M4_Polar", "Rosuvastatin", "Pravastatin",
    ]
    k_mv = 61.50
    rows = []
    for _, s in df_slabs.iterrows():
        tag = s["job_tag"]
        psi_core = float(s["psi_Donnan_core_mV"])
        c_dense = float(s["c_dense_mg_mL"])
        dens_scale = np.clip(c_dense / 150.0, 0.25, 2.5)
        for dname in key_drugs:
            d = df_drugs.loc[dname]
            q = float(d["Q_pH74"])
            clogp = float(d["cLogP"])
            arom = int(d["AromRings"])
            tpsa = float(d["TPSA"])
            base = (-0.34 + 0.09 * clogp + 0.25 * arom - 0.0014 * max(0.0, tpsa - 60.0)) * (0.5 + 0.5 * dens_scale)
            log10_kp = base - q * (psi_core / k_mv)
            rows.append({
                "Slab_Job": tag,
                "Suite": s["suite"],
                "c_dense_mg_mL": round(c_dense, 1),
                "MD_psi_core_mV": round(psi_core, 2),
                "Drug": dname,
                "Class": d["Class"],
                "Q_pH74": q,
                "MD_Coupled_log10_Kp": round(float(log10_kp), 3),
                "MD_Coupled_Kp_fold": round(float(10.0 ** log10_kp), 2),
            })

    out_df = pd.DataFrame(rows)
    out_df.to_csv(RES_DIR / "calvados2_wave2_md_coupled_drug_partitioning.csv", index=False)
    print(f"Wrote {len(out_df)} MD-coupled Wave 2 slab-drug rows.")


if __name__ == "__main__":
    main()
