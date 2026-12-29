#!/usr/bin/env python3
"""Wave 5 / Post-CALVADOS Synthesis: Couples Explicit OpenMM CALVADOS-2 Slab
Donnan Potential (psi_core) & Dense Core Concentration (c_dense) to 22 Core
Antiarrhythmic, Antiseizure, and CFTR Channelome Drugs & Phase-Steering Redesigns.
"""

from __future__ import annotations

import math
from pathlib import Path
import pandas as pd

ROOT = Path("/home/yorekms/.gemini/antigravity/scratch/llps-pragmatic-simulations/wave05_channelome_phospho_llps")
RES_DIR = ROOT / "results"


def hh_charge(imode: str, pka: float | None, ph: float) -> float:
    if imode == "neutral" or pka is None or (isinstance(pka, float) and math.isnan(pka)):
        return 0.0
    if imode == "base":
        return 1.0 / (1.0 + 10.0 ** (ph - pka))
    if imode == "acid":
        return -1.0 / (1.0 + 10.0 ** (pka - ph))
    if imode == "diacid":
        return -2.0 / (1.0 + 10.0 ** (pka - ph))
    return 0.0


def main() -> None:
    sum_csv = RES_DIR / "calvados2_wave5_summary.csv"
    drug_csv = RES_DIR / "channelome_drug_partitioning_and_redesigns.csv"
    if not sum_csv.exists() or not drug_csv.exists():
        return

    df_slabs = pd.read_csv(sum_csv)
    df_drugs = pd.read_csv(drug_csv)
    focus_drugs = [
        "Amiodarone", "Amiodarone_M7_Morph", "Amiodarone_33diF_Pip", "Amiodarone_M5_CF3", "Amiodarone_M7_Polar",
        "Dronedarone", "Dronedarone_M5_CF3",
        "Flecainide", "Flecainide_M7_Morph", "Flecainide_55diF_Pip",
        "Sotalol", "Dofetilide", "Dofetilide_M5_CF3", "Ranolazine", "Ranolazine_33diF", "Lidocaine",
        "Ivabradine", "Ivabradine_M5_CF3",
        "Carbamazepine", "Lamotrigine", "Lacosamide", "Cenobamate",
        "Lumacaftor", "Lumacaftor_MOD1_Amide", "Elexacaftor", "Tezacaftor", "Ivacaftor",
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
            imode = str(dr["IonMode"])
            pka = None if pd.isna(dr["pKa"]) else float(dr["pKa"])
            q = hh_charge(imode, pka, ph)
            clogp = float(dr["cLogP"])
            arom = int(dr["AromRings"])
            tpsa = float(dr["TPSA"])
            log_kp_md = (
                (-0.30 + 0.09 * clogp + 0.26 * arom - 0.0013 * max(0.0, tpsa - 60.0)) * density_scale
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
                "Q_eff": round(q, 3),
                "MD_Coupled_log10_Kp": round(log_kp_md, 3),
                "MD_Coupled_Kp_fold": round(10.0 ** log_kp_md, 2),
            })

    out = pd.DataFrame(rows)
    out.to_csv(RES_DIR / "calvados2_wave5_md_coupled_drug_partitioning.csv", index=False)
    print(f"Wrote {len(out)} MD-coupled Wave 5 channelome slab-drug pairs.")


if __name__ == "__main__":
    main()
