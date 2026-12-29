#!/usr/bin/env python3
"""Wave 6 / Post-CALVADOS Synthesis: Couples Explicit OpenMM CALVADOS-2 Slab
Donnan Potential (psi_core) & Dense Core Concentration (c_dense) across all 18
Airway, Mast-Cell & Autoimmune Slabs to 28 Core Drugs, Polyglutamates & Redesigns
(504 MD-coupled slab-drug pairs).
"""

from __future__ import annotations

import math
from pathlib import Path
import pandas as pd

ROOT = Path("/home/yorekms/.gemini/antigravity/scratch/llps-pragmatic-simulations/wave06_airway_autoimmune")
RES_DIR = ROOT / "results"


def hh_charge(imode: str, pka1: float | None, pka2: float | None, ph: float) -> float:
    if imode == "neutral" or pka1 is None or (isinstance(pka1, float) and math.isnan(pka1)):
        return 0.0
    if imode == "base":
        return 1.0 / (1.0 + 10.0 ** (ph - pka1))
    if imode == "dibase":
        p2 = pka2 if (pka2 is not None and not (isinstance(pka2, float) and math.isnan(pka2))) else (pka1 - 1.5)
        return 1.0 / (1.0 + 10.0 ** (ph - pka1)) + 1.0 / (1.0 + 10.0 ** (ph - p2))
    if imode == "zwitterion":
        p_b = pka2 if (pka2 is not None and not (isinstance(pka2, float) and math.isnan(pka2))) else 8.3
        return 1.0 / (1.0 + 10.0 ** (ph - p_b)) - 1.0 / (1.0 + 10.0 ** (pka1 - ph))
    if imode == "acid":
        return -1.0 / (1.0 + 10.0 ** (pka1 - ph))
    if imode.startswith("polyacid_"):
        n_ac = int(imode.split("_")[1])
        p2 = pka2 if (pka2 is not None and not (isinstance(pka2, float) and math.isnan(pka2))) else 4.5
        return -(1.0 / (1.0 + 10.0 ** (pka1 - ph)) + (n_ac - 1) / (1.0 + 10.0 ** (p2 - ph)))
    return 0.0


def main() -> None:
    sum_csv = RES_DIR / "calvados2_wave6_summary.csv"
    drug_csv = RES_DIR / "airway_autoimmune_drug_partitioning_and_redesigns.csv"
    if not sum_csv.exists() or not drug_csv.exists():
        return

    df_slabs = pd.read_csv(sum_csv)
    df_drugs = pd.read_csv(drug_csv)
    focus_drugs = [
        "Montelukast", "Montelukast_MOD1_Dechlor", "Montelukast_M5_PolarPy", "Montelukast_M6_AirwayPolar",
        "Zafirlukast", "Pranlukast", "Zileuton",
        "Cromolyn", "Cromolyn_MOD3_Mono", "Cromolyn_MOD4_MonoEt", "Nedocromil",
        "Ketotifen", "Azelastine", "Diphenhydramine", "Cetirizine",
        "Methotrexate", "MTX_MOD1_MonoMe", "MTX_Glu2", "MTX_Glu3", "MTX_Glu5",
        "Pemetrexed", "PMX_Glu3", "PMX_Glu5",
        "Hydroxychloroquine", "HCQ_M7_Morph", "HCQ_M5_CF3", "HCQ_M7_3F_Morph", "HCQ_M5_3F_Quin",
        "Roflumilast", "Roflumilast_MOD5_PyrCH2", "Budesonide", "Dexamethasone", "Tofacitinib",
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
            pka1 = None if pd.isna(dr["pKa1"]) else float(dr["pKa1"])
            pka2 = None if pd.isna(dr["pKa2"]) else float(dr["pKa2"])
            q = hh_charge(imode, pka1, pka2, ph)
            eff_lp = max(-2.5, min(float(dr["cLogP"]), 7.5))
            arom = int(dr["AromRings"])
            tpsa = float(dr["TPSA"])
            # Apply 0.65 steric Donnan screening for polyanions (|q|>2) in dense slabs
            q_eff_coup = 0.65 * q if abs(q) > 2.0 else q
            log_kp_md = (
                (-0.30 + 0.08 * eff_lp + 0.26 * arom - 0.0012 * max(0.0, tpsa - 60.0)) * density_scale
                - q_eff_coup * (psi / k_mv)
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
                "MD_Coupled_Kp_fold": round(10.0 ** min(6.0, log_kp_md), 2),
            })

    out = pd.DataFrame(rows)
    out.to_csv(RES_DIR / "calvados2_wave6_md_coupled_drug_partitioning.csv", index=False)
    print(f"Wrote {len(out)} MD-coupled Wave 6 airway/autoimmune slab-drug pairs.")


if __name__ == "__main__":
    main()
