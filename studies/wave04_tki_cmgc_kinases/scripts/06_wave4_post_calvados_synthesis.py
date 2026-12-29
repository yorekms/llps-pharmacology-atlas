#!/usr/bin/env python3
"""Wave 4 / Post-CALVADOS Synthesis: Couples Explicit OpenMM CALVADOS-2 Slab
Donnan Potential (psi_core) & Dense Core Concentration (c_dense) to the 18
Key Oncology TKIs & CMGC Splicing-Kinase Inhibitors + Phase-Steering Redesigns.
"""

from __future__ import annotations

from pathlib import Path
import pandas as pd

ROOT = Path("/home/yorekms/.gemini/antigravity/scratch/llps-pragmatic-simulations/wave04_tki_sponge_cmgc_ph")
RES_DIR = ROOT / "results"


def main() -> None:
    sum_csv = RES_DIR / "calvados2_wave4_summary.csv"
    drug_csv = RES_DIR / "tki_cmgc_drug_partitioning_and_redesigns.csv"
    if not sum_csv.exists() or not drug_csv.exists():
        return

    df_slabs = pd.read_csv(sum_csv)
    df_drugs = pd.read_csv(drug_csv)
    focus_drugs = [
        "Imatinib", "Imatinib_M7_Morph", "Nilotinib", "Dasatinib",
        "Gefitinib", "Erlotinib", "Osimertinib", "Osimertinib_M7_Morph", "Osimertinib_M5_CF3",
        "Sunitinib", "Sunitinib_M7_Morph", "Axitinib", "Crizotinib", "Crizotinib_M5_CF3", "Lorlatinib",
        "Cirtuvivint_SM08502", "Cirtuvivint_M7_Morph", "Lorecivivint", "Harmine", "TG003",
    ]
    df_d = df_drugs[df_drugs["Drug"].isin(focus_drugs)].copy()

    k_mv = 61.50
    rows = []
    for _, sr in df_slabs.iterrows():
        c_den = max(10.0, float(sr["c_dense_mg_mL"]))
        psi = float(sr["psi_Donnan_core_mV"])
        ph = float(sr["pH"])
        density_scale = min(1.5, c_den / 200.0)
        for _, dr in df_d.iterrows():
            q = float(dr["Q_pH74"])
            if dr["Drug"] == "Harmine":
                q = 1.0 / (1.0 + 10.0 ** (ph - 7.6))
            elif ph <= 6.5 and dr["Q_Lyso_pH50"] > q:
                q = min(float(dr["Q_Lyso_pH50"]), q + 0.35)
            clogp = float(dr["cLogP"])
            arom = int(dr["AromRings"])
            tpsa = float(dr["TPSA"])
            log_kp_md = (
                (-0.30 + 0.09 * clogp + 0.27 * arom - 0.0013 * max(0.0, tpsa - 60.0)) * density_scale
                - q * (psi / k_mv)
            )
            rows.append({
                "Slab_Job": sr["job_tag"],
                "Suite": sr["suite"],
                "pH": ph,
                "c_dense_mg_mL": round(c_den, 1),
                "MD_psi_core_mV": round(psi, 2),
                "Drug": dr["Drug"],
                "Class": dr["Class"],
                "Q_eff": round(q, 2),
                "MD_Coupled_log10_Kp": round(log_kp_md, 3),
                "MD_Coupled_Kp_fold": round(10.0 ** log_kp_md, 2),
            })

    out = pd.DataFrame(rows)
    out.to_csv(RES_DIR / "calvados2_wave4_md_coupled_drug_partitioning.csv", index=False)
    print(f"Wrote {len(out)} MD-coupled Wave 4 TKI/CMGC slab-drug pairs.")


if __name__ == "__main__":
    main()
