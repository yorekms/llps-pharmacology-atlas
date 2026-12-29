#!/usr/bin/env python3
"""Wave 1 / Post-CALVADOS Synthesis: Couple Explicit OpenMM CALVADOS-2 Slab
Donnan Potentials psi(z) and Coexistence Densities Back into CNS Drug Partitioning.

Runs automatically at completion of Module 1D (or on any subset of completed slabs)
to produce `results/calvados2_md_coupled_drug_partitioning.csv`, quantifying how
each simulated synaptic niche, pH shift, CaMKII/PLK2 phospho state, human gnomAD
variant, and cross-species ortholog alters local enrichment Kp for:
  - Fluoxetine (Parent Q=+1) vs Fluoxetine_M5_CF3 (Q=0)
  - Haloperidol (Parent Q=+1) vs Haloperidol_33diF_Pip (Q=0)
  - Imipramine (Q=+1) vs Imipramine_N_oxide (Q=0)
  - Propofol (Q=0) vs Ketamine (pKa 7.5)
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path("/home/yorekms/.gemini/antigravity/scratch/llps-pragmatic-simulations/wave01_synaptic_cad_condensates")
RES_DIR = ROOT / "results"
SLAB_DIR = RES_DIR / "calvados2_slabs"


def main() -> None:
    sum_csv = RES_DIR / "calvados2_wave1_summary.csv"
    if not sum_csv.exists():
        print("No calvados2_wave1_summary.csv yet.")
        return
    df_slabs = pd.read_csv(sum_csv)
    df_drugs = pd.read_csv(RES_DIR / "synaptic_drug_partitioning_and_redesigns.csv").set_index("Drug")

    key_drugs = [
        "Fluoxetine", "Fluoxetine_M5_CF3",
        "Sertraline", "Sertraline_M5_CF3",
        "Citalopram", "Citalopram_M7_Morph",
        "Imipramine", "Imipramine_N_oxide",
        "Haloperidol", "Haloperidol_33diF_Pip",
        "Propofol", "Ketamine",
    ]
    k_mv = 61.50  # 2.303 RT / F at 310 K
    rows = []
    for _, s in df_slabs.iterrows():
        tag = s["job_tag"]
        psi_core = float(s["psi_Donnan_core_mV"])
        c_dense = float(s["c_dense_mg_mL"])
        # Non-electrostatic solvation density scaling (relative to 150 mg/mL reference dense phase)
        dens_scale = np.clip(c_dense / 150.0, 0.25, 2.5)
        is_psd = "S2_" in tag
        is_gphn = "S3_" in tag
        for dname in key_drugs:
            d = df_drugs.loc[dname]
            q_eff = float(d["Q_eff_pH74"])
            clogp = float(d["cLogP"])
            arom = int(d["AromRings"])
            tpsa = float(d["TPSA"])
            if is_psd:
                base = (-0.32 + 0.10 * clogp + 0.30 * arom - 0.0015 * max(0.0, tpsa - 50.0)) * (0.5 + 0.5 * dens_scale)
            elif is_gphn:
                base = (-0.42 + 0.05 * clogp + 0.08 * arom - 0.001 * max(0.0, tpsa - 60.0)) * (0.5 + 0.5 * dens_scale)
            else:  # Presynaptic SYN1
                base = (-0.30 + 0.12 * clogp + 0.14 * arom - 0.002 * tpsa) * (0.5 + 0.5 * dens_scale)
            log10_kp = base - q_eff * (psi_core / k_mv)
            rows.append({
                "Slab_Job": tag,
                "Suite": s["suite"],
                "c_dense_mg_mL": round(c_dense, 1),
                "MD_psi_core_mV": round(psi_core, 2),
                "Drug": dname,
                "Q_eff_pH74": q_eff,
                "MD_Coupled_log10_Kp": round(float(log10_kp), 3),
                "MD_Coupled_Kp_fold": round(float(10.0 ** log10_kp), 2),
            })

    out_df = pd.DataFrame(rows)
    out_df.to_csv(RES_DIR / "calvados2_md_coupled_drug_partitioning.csv", index=False)
    print(f"Wrote {len(out_df)} MD-coupled slab-drug rows to calvados2_md_coupled_drug_partitioning.csv")


if __name__ == "__main__":
    main()
