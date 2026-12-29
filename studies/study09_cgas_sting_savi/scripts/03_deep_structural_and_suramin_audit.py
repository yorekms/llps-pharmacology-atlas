#!/usr/bin/env python3
"""Deep structural & interfacial audit: per-residue dRMSF hotspots, Suramin rim vs core profile, and NLRP3 vs cGAS charge comparison."""
import json
import os
from pathlib import Path

os.environ["CUDA_VISIBLE_DEVICES"] = ""

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(r"Z:\Matt\Sim_P12_cGAS_STING_dsDNA_Condensate_Switch")
OUT_ROOT = ROOT / "01_COMPLETE_ANALYSIS_AND_FIGURES"
TAB_DIR = OUT_ROOT / "03_Master_Tables_and_Statistics"
CACHE_DIR = TAB_DIR / "cached_arrays"

cg = np.load(CACHE_DIR / "p12_cg_profiles_and_kinetics.npz")
md = np.load(CACHE_DIR / "p12b_clean_md_traces.npz")
df_cross = pd.read_csv(TAB_DIR / "Table_S7_CrossCondensate_NLRP3_vs_cGAS_Drug_Inversion.csv")

print("=== 1. CROSS-CONDENSATE HOST CHARGES & SHARED DRUGS ===")
print(df_cross[["condensate", "condensate_Q_host_e", "host_charge_breakdown", "drug_name", "drug_charge_e", "Kp", "Kp_SEM", "f_core40", "dG_transfer_kcal_mol", "p_vs_neutral"]].to_string(index=False))

print("\n=== 2. P12C SPATIAL PROFILE ANATOMY (CORE vs INTERFACE/RIM vs DILUTE) ===")
p12c_jobs = [
    ("P12C_01_DrugPart_RU521_Neutral_cGAS_50bp", "RU.521 (0)"),
    ("P12C_02_DrugPart_H151_Neutral_cGAS_50bp", "H-151 (0)"),
    ("P12C_03_DrugPart_Cromolyn_Dianion_cGAS_50bp", "Cromolyn (-2)"),
    ("P12C_04_DrugPart_Atorvastatin_Anion_cGAS_50bp", "Atorvastatin (-1)"),
    ("P12C_05_DrugPart_Suramin_Polyanion_cGAS_50bp", "Suramin (-6)"),
    ("P12C_06_DrugPart_HCQ_Cation_cGAS_50bp", "HCQ (+1)"),
]
for jid, lbl in p12c_jobs:
    fp = cg[f"{jid}__focal_profile"]
    cp = cg[f"{jid}__cgas_profile"]
    dp = cg[f"{jid}__dna_profile"]
    L = float(cg[f"{jid}__axis_len"][0])
    nb = len(fp)
    z = (np.arange(nb) + 0.5) * (L / nb)
    # Identify core (top 50% of DNA), rim (bins where cGAS > 5 mg/mL & < 50% peak DNA, or flanking bins), dilute (< 18% / > 82%)
    core_m = np.zeros(nb, dtype=bool); core_m[int(nb*0.38):int(nb*0.62)] = True
    dil_m = np.zeros(nb, dtype=bool); dil_m[:int(nb*0.18)] = True; dil_m[int(nb*0.82):] = True
    # Peak bin of drug
    pk_i = int(np.argmax(fp))
    mn_i = int(np.argmin(fp))
    # Interface zone: |z - L/2| between 9 nm and 18 nm
    rim_m = (np.abs(z - 0.5*L) >= 9.0) & (np.abs(z - 0.5*L) <= 18.0)
    # Inner core: |z - L/2| <= 8 nm
    inner_m = np.abs(z - 0.5*L) <= 8.0
    cdil = float(np.mean(fp[dil_m]))
    print(f"  {lbl:18s} | inner(|dz|<=8nm)/dil={np.mean(fp[inner_m])/cdil:.3f} | rim(9-18nm)/dil={np.mean(fp[rim_m])/cdil:.3f} | "
          f"max={fp[pk_i]:.3f} @ z={z[pk_i]:.1f}nm (dz={abs(z[pk_i]-L/2):.1f}nm) | min={fp[mn_i]:.3f} @ dz={abs(z[mn_i]-L/2):.1f}nm")

print("\n=== 3. P12A SLAB GEOMETRY & 300 mM / K187N_L195R / 2D-ER DETAILS ===")
df_a = pd.read_csv(TAB_DIR / "Table_S1_P12A_CALVADOS_Thermodynamics.csv")
print(df_a[["job_id", "dna_bp", "ionic_M", "eps_scale", "c_dense_mg_mL", "c_dil_raw_mg_mL", "Kp_clipped", "f_core40", "slab_thickness_nm", "interface_width_nm", "r_cGAS_dsDNA"]].to_string(index=False))

print("\n=== 4. P12B PER-RESIDUE dRMSF TOP HOTSPOTS ===")
# 6CT9 cGAS
rids_cgas = md["P12B_01_6CT9_cGAS_WT_rep1__ca_rids"]
rmsf_cgas_wt = np.mean([md[f"P12B_0{i}_6CT9_cGAS_WT_rep{i}__rmsf_res"] for i in [1,2,3]], axis=0)
rmsf_cgas_mu = np.mean([md[f"P12B_0{i+3}_6CT9_cGAS_K187N_L195R_rep{i}__rmsf_res"] for i in [1,2,3]], axis=0)
dr_cgas = rmsf_cgas_mu - rmsf_cgas_wt
top_up_c = np.argsort(dr_cgas)[-8:][::-1]
top_dn_c = np.argsort(dr_cgas)[:8]
print("  6CT9 cGAS (K187N/L195R - WT) Top +dRMSF:", [(int(rids_cgas[i]), round(float(dr_cgas[i]),3)) for i in top_up_c])
print("  6CT9 cGAS (K187N/L195R - WT) Top -dRMSF:", [(int(rids_cgas[i]), round(float(dr_cgas[i]),3)) for i in top_dn_c])

# 4KSY STING
rids_sting = md["P12B_07_4KSY_STING_WT_rep1__ca_rids"]
rmsf_st_wt = np.mean([md[f"P12B_0{i}_4KSY_STING_WT_rep{i-6}__rmsf_res"] for i in [7,8]], axis=0)
rmsf_st_v155 = np.mean([md[f"P12B_{i:02d}_4KSY_STING_SAVI_V155M_rep{i-8}__rmsf_res"] for i in [9,10]], axis=0)
rmsf_st_n154 = np.mean([md[f"P12B_{i:02d}_4KSY_STING_SAVI_N154S_rep{i-10}__rmsf_res"] for i in [11,12]], axis=0)
for name, arr in [("SAVI V155M - WT", rmsf_st_v155 - rmsf_st_wt), ("SAVI N154S - WT", rmsf_st_n154 - rmsf_st_wt)]:
    tu = np.argsort(arr)[-8:][::-1]
    td = np.argsort(arr)[:8]
    print(f"  4KSY STING ({name}) Top +dRMSF:", [(int(rids_sting[i]), round(float(arr[i]),3)) for i in tu])
    print(f"  4KSY STING ({name}) Top -dRMSF:", [(int(rids_sting[i]), round(float(arr[i]),3)) for i in td])

# 5-block sub-trajectory pooled statistics for 4KSY STING key metrics (to complement n=2 replicate Welch t-test)
print("\n=== 5. 4KSY STING BLOCK-LEVEL (10 blocks = 2 reps x 5 blocks) ROBUSTNESS CHECK ===")
def get_blocks(jids, key):
    out = []
    for jid in jids:
        arr = md[f"{jid}__{key}"]
        eq = arr[len(arr)//4:]
        for b in np.array_split(eq, 5):
            out.append(float(np.mean(b)))
    return np.array(out)

wt_l2 = get_blocks(["P12B_07_4KSY_STING_WT_rep1", "P12B_08_4KSY_STING_WT_rep2"], "l2_t")
n154_l2 = get_blocks(["P12B_11_4KSY_STING_SAVI_N154S_rep1", "P12B_12_4KSY_STING_SAVI_N154S_rep2"], "l2_t")
v155_l2 = get_blocks(["P12B_09_4KSY_STING_SAVI_V155M_rep1", "P12B_10_4KSY_STING_SAVI_V155M_rep2"], "l2_t")
t1, p1 = stats.ttest_ind(n154_l2, wt_l2, equal_var=False)
u1, pu1 = stats.mannwhitneyu(n154_l2, wt_l2)
t2, p2 = stats.ttest_ind(n154_l2, v155_l2, equal_var=False)
print(f"  STING L2 (238-260) block-pooled (n=10 blocks/cond): WT={np.mean(wt_l2):.2f}+-{np.std(wt_l2,ddof=1):.2f} A, "
      f"N154S={np.mean(n154_l2):.2f}+-{np.std(n154_l2,ddof=1):.2f} A (Welch p={p1:.4g}, MWU p={pu1:.4g}), "
      f"V155M={np.mean(v155_l2):.2f}+-{np.std(v155_l2,ddof=1):.2f} A (N154S vs V155M p={p2:.4g})")

# Also check L2 <= 10 A and <= 11 A occupancy
for lbl, jids in [
    ("STING WT", ["P12B_07_4KSY_STING_WT_rep1", "P12B_08_4KSY_STING_WT_rep2"]),
    ("SAVI V155M", ["P12B_09_4KSY_STING_SAVI_V155M_rep1", "P12B_10_4KSY_STING_SAVI_V155M_rep2"]),
    ("SAVI N154S", ["P12B_11_4KSY_STING_SAVI_N154S_rep1", "P12B_12_4KSY_STING_SAVI_N154S_rep2"]),
]:
    all_eq = np.concatenate([md[f"{j}__l2_t"][150:] for j in jids])
    print(f"  {lbl:12s} L2 eq: mean={np.mean(all_eq):.2f} A, median={np.median(all_eq):.2f} A, IQR=[{np.percentile(all_eq,25):.2f}, {np.percentile(all_eq,75):.2f}], "
          f"P(<=10A)={100*np.mean(all_eq<=10):.1f}%, P(<=11A)={100*np.mean(all_eq<=11):.1f}%")
