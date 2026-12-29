#!/usr/bin/env python3
"""Wave 3 / Post-CALVADOS Synthesis: Couples Explicit OpenMM CALVADOS-2 Slab
Donnan Potential (psi_core) & Dense Phase Concentration (c_dense) to the 18
Key Nuclear-Receptor Oncology Drugs & Phase-Steering Redesigns.
"""

from __future__ import annotations

import math
from pathlib import Path

import pandas as pd

ROOT = Path("/home/yorekms/.gemini/antigravity/scratch/llps-pragmatic-simulations/wave03_nuclear_receptor_oncology")
RES_DIR = ROOT / "results"


def main() -> None:
    sum_csv = RES_DIR / "calvados2_wave3_summary.csv"
    drug_csv = RES_DIR / "nr_drug_partitioning_and_redesigns.csv"
    if not sum_csv.exists() or not drug_csv.exists():
        return

    df_slabs = pd.read_csv(sum_csv)
    df_drugs = pd.read_csv(drug_csv)
    focus_drugs = [
        "Tamoxifen", "Tamoxifen_M5_CF3", "4OH_Tamoxifen", "4OH_Tamoxifen_M5_CF3",
        "Raloxifene", "Raloxifene_33diF_Pip", "Elacestrant", "Elacestrant_M5_CF3", "Fulvestrant",
        "Abemaciclib", "Abemaciclib_M7_Morph", "Palbociclib", "Palbociclib_M5_CF3",
        "Enzalutamide", "Enzalutamide_M4_cMod", "Apalutamide", "Apalutamide_M4_cMod", "EPI_7386_Masofaniten",
    ]
    df_d = df_drugs[df_drugs["Drug"].isin(focus_drugs)].copy()

    k_mv = 61.50
    rows = []
    for _, sr in df_slabs.iterrows():
        c_den = max(10.0, float(sr["c_dense_mg_mL"]))
        psi = float(sr["psi_Donnan_core_mV"])
        density_scale = min(1.5, c_den / 200.0)
        for _, dr in df_d.iterrows():
            q = float(dr["Q_pH74"])
            clogp = float(dr["cLogP"])
            arom = int(dr["AromRings"])
            tpsa = float(dr["TPSA"])
            log_kp_md = (
                (-0.30 + 0.10 * clogp + 0.26 * arom - 0.0015 * max(0.0, tpsa - 55.0)) * density_scale
                - q * (psi / k_mv)
            )
            rows.append({
                "Slab_Job": sr["job_tag"],
                "Suite": sr["suite"],
                "c_dense_mg_mL": round(c_den, 1),
                "MD_psi_core_mV": round(psi, 2),
                "Drug": dr["Drug"],
                "Class": dr["Class"],
                "Q_pH74": q,
                "MD_Coupled_log10_Kp": round(log_kp_md, 3),
                "MD_Coupled_Kp_fold": round(10.0 ** log_kp_md, 2),
            })

    out = pd.DataFrame(rows)
    out.to_csv(RES_DIR / "calvados2_wave3_md_coupled_drug_partitioning.csv", index=False)
    print(f"Wrote {len(out)} MD-coupled oncology slab-drug pairs.")


if __name__ == "__main__":
    main()
