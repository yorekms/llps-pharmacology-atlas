#!/usr/bin/env python3
"""
Export Verified Master Summary CSVs & Statistical Tables for Sim_P20.
Strictly CPU-only.
Outputs to Z:\Matt\Sim_P20_Anesthetics_Analysis_Results\tables\
"""
import os
os.environ["CUDA_VISIBLE_DEVICES"] = ""

import json
import math
from pathlib import Path
import numpy as np
import pandas as pd

DATA_ROOT = Path(r"Z:\Matt\Sim_P20_Anesthetics_Synaptic_Condensates_gnomAD")
OUT_ROOT = Path(r"Z:\Matt\Sim_P20_Anesthetics_Analysis_Results")
OUT_TABLES = OUT_ROOT / "tables"
OUT_CACHE = OUT_ROOT / "cache"
OUT_TABLES.mkdir(parents=True, exist_ok=True)

R_KJ = 8.314462618e-3
KCAL_PER_KJ = 1.0 / 4.184
TEMP_K = 310.15
RT_KJ = R_KJ * TEMP_K

# gnomAD ancestry & clinical metadata (verified from campaign design)
GNOMAD_META = {
    "P20A_03_SYN1_AFR_T567A_slab": {
        "gene": "SYN1", "domain": "C-IDR (416-705)", "synapse_compartment": "Presynaptic SV cluster",
        "variant_canonical": "p.T567A", "variant_gnomad_isoform": "p.T567A",
        "ancestry": "AFR", "allele_freq_pct": 4.74, "alphamissense_note": "IDR / AlphaMissense-blind",
        "delta_lambda": +0.070, "delta_charge_e": 0.000,
    },
    "P20A_04_SYN1_ASJ_H433Y_slab": {
        "gene": "SYN1", "domain": "C-IDR (416-705)", "synapse_compartment": "Presynaptic SV cluster",
        "variant_canonical": "p.H433Y", "variant_gnomad_isoform": "p.H433Y",
        "ancestry": "ASJ", "allele_freq_pct": 1.37, "alphamissense_note": "IDR / AlphaMissense-blind",
        "delta_lambda": +0.542, "delta_charge_e": -0.112,
    },
    "P20A_10_PSD95_SynGAP1_EAS_A1045G_I1115T_slab": {
        "gene": "SYNGAP1", "domain": "C-IDR/CC (990-1290)", "synapse_compartment": "Excitatory PSD",
        "variant_canonical": "p.A1045G / p.I1115T", "variant_gnomad_isoform": "p.A1045G / p.I1115T",
        "ancestry": "EAS", "allele_freq_pct": "2.70 / 2.54", "alphamissense_note": "IDR / AlphaMissense-blind",
        "delta_lambda": +0.123, "delta_charge_e": 0.000,
    },
    "P20A_11_PSD95_ASJ_H267R_SynGAP1_slab": {
        "gene": "DLG4 (PSD-95)", "domain": "PDZ2-PDZ3 linker/PDZ3 (240-430)", "synapse_compartment": "Excitatory PSD",
        "variant_canonical": "p.H267R", "variant_gnomad_isoform": "p.H270R",
        "ancestry": "ASJ", "allele_freq_pct": 0.69, "alphamissense_note": "IDR / AlphaMissense-blind",
        "delta_lambda": +0.321, "delta_charge_e": +0.888,
    },
    "P20A_16_GPHN_AMR_N298S_GABRA1_slab": {
        "gene": "GPHN (Gephyrin)", "domain": "C-linker (180-340)", "synapse_compartment": "Inhibitory PSD",
        "variant_canonical": "p.N298S", "variant_gnomad_isoform": "p.N280S",
        "ancestry": "AMR", "allele_freq_pct": 1.10, "alphamissense_note": "IDR / AlphaMissense-blind",
        "delta_lambda": +0.076, "delta_charge_e": 0.000,
    },
}

DRUG_META = {
    "Propofol": {"bead_code": "ff", "charge_e": 0.0, "lambda": 0.86, "sigma_nm": 0.56, "MW_Da": 178.2, "class": "IV General Anesthetic (Phenolic)"},
    "Isoflurane": {"bead_code": "ii", "charge_e": 0.0, "lambda": 0.68, "sigma_nm": 0.54, "MW_Da": 184.4, "class": "Volatile Halogenated Ether"},
    "Sevoflurane": {"bead_code": "vv", "charge_e": 0.0, "lambda": 0.65, "sigma_nm": 0.55, "MW_Da": 200.0, "class": "Volatile Fluorinated Ether"},
    "Ketamine": {"bead_code": "kk", "charge_e": +1.0, "lambda": 0.66, "sigma_nm": 0.57, "MW_Da": 237.8, "class": "IV Dissociative Anesthetic (Cationic)"},
    "Etomidate": {"bead_code": "ee", "charge_e": 0.0, "lambda": 0.78, "sigma_nm": 0.58, "MW_Da": 244.2, "class": "IV General Anesthetic (Imidazole)"},
    "Lidocaine": {"bead_code": "ll", "charge_e": +1.0, "lambda": 0.54, "sigma_nm": 0.57, "MW_Da": 234.4, "class": "Local Anesthetic Control (Cationic)"},
}


def main():
    live_df = pd.read_csv(DATA_ROOT / "LIVE_SIM_P20_ANESTHETICS_SUMMARY.csv")
    c1 = np.load(OUT_CACHE / "p20_extracted_cache.npz", allow_pickle=True)
    c2 = np.load(OUT_CACHE / "p20_deep_cache.npz", allow_pickle=True)

    cg_records = json.loads(str(c1["cg_json"]))
    md_records = json.loads(str(c1["md_json"]))
    md_stats = json.loads(str(c1["md_stats_json"]))
    seq_df = pd.DataFrame(json.loads(str(c1["seq_json"])))
    extra_cg = json.loads(str(c2["extra_cg_json"]))
    comp_rows = json.loads(str(c2["comp_json"]))

    cg_by_id = {r["job_id"]: r for r in cg_records}

    # ------------------------------------------------------------
    # Table 1: Verified Master 36-Job Campaign Audit CSV
    # ------------------------------------------------------------
    master_rows = []
    md_by_id = {r["job_id"]: r for r in md_records}
    for _, row in live_df.iterrows():
        jid = row["job_id"]
        out = dict(row)
        if jid in cg_by_id:
            r = cg_by_id[jid]
            ex = extra_cg[jid]
            out["lz_nm"] = ex["lz_nm"]
            out["fwhm_nm"] = ex["fwhm_nm"]
            out["Kp_scaffold"] = r["Kp_scaffold"]
            out["Kp_scaffold_SEM"] = r["Kp_scaffold_SEM"]
            out["c_dil_scaffold_mg_mL"] = r["c_dil_scaffold"]
            out["Kp_client"] = r.get("Kp_client", np.nan)
            out["Kp_client_SEM"] = r.get("Kp_client_SEM", np.nan)
            out["c_dil_client_mg_mL"] = r.get("c_dil_client", np.nan)
            out["Kp_client_own_peak"] = r.get("Kp_client_own_peak", np.nan)
            out["r_prot_prot_verified"] = r.get("r_prot_prot", np.nan)
            out["sep_scaf_client_nm"] = ex["sep_eq_nm"]
            out["drug_species"] = r["drug"]
            out["n_drug_molecules"] = r["n_drug"]
            out["Kp_drug_core"] = r.get("Kp_drug_core", np.nan)
            out["Kp_drug_core_pk"] = r.get("Kp_drug_core_pk", np.nan)
            out["Kp_drug_iface_pk"] = r.get("Kp_drug_iface_pk", np.nan)
            out["r_drug_totprot"] = r.get("r_drug_totprot", np.nan)
            out["dG_focal_kJ_mol"] = r["dG_focal_kJ"]
            out["verified_match_live_csv"] = abs(float(row["Kp_focal"]) - r["Kp_focal"]) < 0.002
        elif jid in md_by_id:
            m = md_by_id[jid]
            out["n_ca_atoms"] = m["n_ca"]
            out["n_segments"] = m["n_segs"]
            out["max_com_jump_A"] = m["max_com_jump_A"]
            out["pbc_artifact_free"] = m["max_com_jump_A"] < 5.0
            out["rg_eq_A"] = m["rg_eq_A"]
            out["q_native_eq"] = m["q_native_eq"]
            out["rmsf_all_mean_A"] = m["rmsf_all_mean_A"]
            out["verified_match_live_csv"] = abs(float(row["unwrapped_rmsd_eq_A"]) - m["rmsd_eq_A"]) < 0.002
        master_rows.append(out)
    t1 = pd.DataFrame(master_rows)
    t1.to_csv(OUT_TABLES / "Table1_Master_36_Jobs_Verified_Audit.csv", index=False)

    # ------------------------------------------------------------
    # Table 2: E/I Differential Anesthetic Melting & Dose-Response
    # ------------------------------------------------------------
    ei_jobs = [
        ("Excitatory PSD (PSD95+SynGAP1)", "WT Control (0 mol)", "P20A_08_PSD95_SynGAP1_WT_slab", "SynGAP1"),
        ("Excitatory PSD (PSD95+SynGAP1)", "+Propofol 60 mol (0e)", "P20C_01_PSD95_SynGAP1_Propofol_0e", "SynGAP1"),
        ("Excitatory PSD (PSD95+SynGAP1)", "+Propofol 180 mol (0e)", "P20A_12_PSD95_SynGAP1_plus_Propofol_slab", "SynGAP1"),
        ("Excitatory PSD (PSD95+SynGAP1)", "+Isoflurane 60 mol (0e)", "P20C_02_PSD95_SynGAP1_Isoflurane_0e", "SynGAP1"),
        ("Excitatory PSD (PSD95+SynGAP1)", "+Sevoflurane 60 mol (0e)", "P20C_03_PSD95_SynGAP1_Sevoflurane_0e", "SynGAP1"),
        ("Excitatory PSD (PSD95+SynGAP1)", "+Sevoflurane 180 mol (0e)", "P20A_13_PSD95_SynGAP1_plus_Sevoflurane_slab", "SynGAP1"),
        ("Excitatory PSD (PSD95+SynGAP1)", "+Ketamine 60 mol (+1e)", "P20C_04_PSD95_SynGAP1_Ketamine_plus1e", "SynGAP1"),
        ("Inhibitory PSD (GPHN+GABRA1)", "WT Control (0 mol)", "P20A_14_GPHN_GABRA1_WT_slab", "GABRA1"),
        ("Inhibitory PSD (GPHN+GABRA1)", "+Propofol 180 mol (0e)", "P20A_17_GPHN_GABRA1_plus_Propofol_slab", "GABRA1"),
        ("Inhibitory PSD (GPHN+GABRA1)", "+Etomidate 60 mol (0e)", "P20C_05_GPHN_GABRA1_Etomidate_0e", "GABRA1"),
        ("Inhibitory PSD (GPHN+GABRA1)", "+Etomidate 180 mol (0e)", "P20A_18_GPHN_GABRA1_plus_Etomidate_slab", "GABRA1"),
        ("Presynaptic SV (SYN1 WT)", "WT Control (0 mol)", "P20A_01_SYN1_WT_slab", "SYN1"),
        ("Presynaptic SV (SYN1 WT)", "+Propofol 180 mol (0e)", "P20A_05_SYN1_WT_plus_Propofol_slab", "SYN1"),
        ("Presynaptic SV (SYN1 WT)", "+Isoflurane 180 mol (0e)", "P20A_07_SYN1_WT_plus_Isoflurane_slab", "SYN1"),
        ("Presynaptic SV (SYN1 WT)", "+Lidocaine 60 mol (+1e)", "P20C_06_SYN1_Lidocaine_plus1e", "SYN1"),
        ("Presynaptic SV (SYN1 AFR T567A)", "AFR T567A Control (0 mol)", "P20A_03_SYN1_AFR_T567A_slab", "SYN1_T567A"),
        ("Presynaptic SV (SYN1 AFR T567A)", "AFR T567A +Propofol 180 mol", "P20A_06_SYN1_AFR_T567A_plus_Propofol_slab", "SYN1_T567A"),
    ]
    comp_lookup = {(c["ref_job"], c["test_job"]): c for c in comp_rows}
    ref_map = {
        "Excitatory PSD (PSD95+SynGAP1)": "P20A_08_PSD95_SynGAP1_WT_slab",
        "Inhibitory PSD (GPHN+GABRA1)": "P20A_14_GPHN_GABRA1_WT_slab",
        "Presynaptic SV (SYN1 WT)": "P20A_01_SYN1_WT_slab",
        "Presynaptic SV (SYN1 AFR T567A)": "P20A_03_SYN1_AFR_T567A_slab",
    }
    t2_rows = []
    for sys_lbl, cond_lbl, jid, client_sp in ei_jobs:
        r = cg_by_id[jid]
        ex = extra_cg[jid]
        scaf_sp = r["scaffold"]
        sd_scaf = r["species_detail"][scaf_sp]
        sd_cl = r["species_detail"][client_sp]
        ref_id = ref_map[sys_lbl]
        cmp = comp_lookup.get((ref_id, jid))
        t2_rows.append({
            "synaptic_system": sys_lbl,
            "condition": cond_lbl,
            "job_id": jid,
            "lz_nm": ex["lz_nm"],
            "n_drug": r["n_drug"],
            "scaffold_species": scaf_sp,
            "Kp_scaffold": sd_scaf["Kp"],
            "Kp_scaffold_SEM": sd_scaf["Kp_SEM"],
            "c_dil_scaffold_mg_mL": sd_scaf["c_dil"],
            "client_or_focal": client_sp,
            "Kp_client_at_scaf": sd_cl["Kp"],
            "Kp_client_SEM": sd_cl["Kp_SEM"],
            "Kp_client_own_peak": sd_cl["Kp_own_peak"],
            "c_dil_client_mg_mL": sd_cl["c_dil"],
            "f_core40_client": sd_cl["f_core40"],
            "dG_client_kJ_mol": sd_cl["dG_core_kJ"],
            "r_prot_prot": r.get("r_prot_prot", np.nan),
            "r_prot_prot_block_SEM": r.get("r_prot_prot_block_SEM", np.nan),
            "sep_scaf_client_nm": ex["sep_eq_nm"],
            "donnan_Vm_mV": r["donnan_mV"],
            "Kp_fold_vs_ctrl": cmp["Kp_fold"] if cmp else 1.0,
            "ddG_kJ_mol_vs_ctrl": cmp["ddG_kJ_mol"] if cmp else 0.0,
            "ddG_kcal_mol_vs_ctrl": cmp["ddG_kcal_mol"] if cmp else 0.0,
            "block_Welch_p_Kp": cmp["block_Welch_p_Kp"] if cmp else np.nan,
            "block_Welch_p_cdil": cmp["block_Welch_p_cdil"] if cmp else np.nan,
            "block_Hedges_g_Kp": cmp["block_g_Kp"] if cmp else np.nan,
        })
    t2 = pd.DataFrame(t2_rows)
    t2.to_csv(OUT_TABLES / "Table2_EI_Differential_Anesthetic_Melting_Stats.csv", index=False)

    # ------------------------------------------------------------
    # Table 3: gnomAD Ancestry Pharmacogenomics Summary Table
    # ------------------------------------------------------------
    gnomad_pairs = [
        ("P20A_01_SYN1_WT_slab", "P20A_03_SYN1_AFR_T567A_slab", "SYN1_T567A"),
        ("P20A_01_SYN1_WT_slab", "P20A_04_SYN1_ASJ_H433Y_slab", "SYN1_H433Y"),
        ("P20A_08_PSD95_SynGAP1_WT_slab", "P20A_10_PSD95_SynGAP1_EAS_A1045G_I1115T_slab", "SynGAP1_EAS"),
        ("P20A_08_PSD95_SynGAP1_WT_slab", "P20A_11_PSD95_ASJ_H267R_SynGAP1_slab", "SynGAP1"),
        ("P20A_14_GPHN_GABRA1_WT_slab", "P20A_16_GPHN_AMR_N298S_GABRA1_slab", "GABRA1"),
    ]
    t3_rows = []
    for ref_id, var_id, sp_var in gnomad_pairs:
        meta = GNOMAD_META[var_id]
        r_wt, r_v = cg_by_id[ref_id], cg_by_id[var_id]
        cmp = comp_lookup[(ref_id, var_id)]
        t3_rows.append({
            **meta,
            "wt_job_id": ref_id,
            "variant_job_id": var_id,
            "Kp_WT": cmp["Kp_ref"], "Kp_WT_SEM": cmp["Kp_ref_SEM"],
            "Kp_variant": cmp["Kp_test"], "Kp_variant_SEM": cmp["Kp_test_SEM"],
            "Kp_fold_change": cmp["Kp_fold"],
            "Kp_scaffold_WT": r_wt["Kp_scaffold"], "Kp_scaffold_variant": r_v["Kp_scaffold"],
            "c_dil_WT_mg_mL": cmp["cdil_ref"], "c_dil_variant_mg_mL": cmp["cdil_test"],
            "delta_c_dil_mg_mL": cmp["cdil_diff"],
            "r_coloc_WT": cmp["r_ref"], "r_coloc_variant": cmp["r_test"], "delta_r_coloc": cmp["dr"],
            "sep_WT_nm": extra_cg[ref_id]["sep_eq_nm"], "sep_variant_nm": extra_cg[var_id]["sep_eq_nm"],
            "ddG_kJ_mol": cmp["ddG_kJ_mol"], "ddG_kcal_mol": cmp["ddG_kcal_mol"],
            "block_Welch_p_Kp": cmp["block_Welch_p_Kp"],
            "block_Welch_p_cdil": cmp["block_Welch_p_cdil"],
            "block_Welch_p_r": cmp["block_Welch_p_r"],
            "block_Hedges_g_Kp": cmp["block_g_Kp"],
        })
    # Add PGx interaction row (AFR T567A + Propofol vs WT + Propofol)
    t3 = pd.DataFrame(t3_rows)
    t3.to_csv(OUT_TABLES / "Table3_gnomAD_Ancestry_Pharmacogenomics.csv", index=False)

    # ------------------------------------------------------------
    # Table 4: Suite P20C + High-Dose P20A Anesthetic Partitioning & Interfacial vs Core DeltaG
    # ------------------------------------------------------------
    drug_jobs = [r["job_id"] for r in cg_records if r["n_drug"] > 0]
    t4_rows = []
    for jid in drug_jobs:
        r = cg_by_id[jid]
        ex = extra_cg[jid]
        dn = r["drug"]
        dm = DRUG_META[dn]
        sd = r["species_detail"][dn]
        t4_rows.append({
            "job_id": jid,
            "suite": r["suite"],
            "condensate": r["proteins"],
            "anesthetic": dn,
            "drug_class": dm["class"],
            "charge_e": dm["charge_e"],
            "lambda_bead": dm["lambda"],
            "sigma_nm": dm["sigma_nm"],
            "MW_Da": dm["MW_Da"],
            "n_drug_molecules": r["n_drug"],
            "c_dil_drug_mg_mL": sd["c_dil"],
            "Kp_core_scaf": sd["Kp"],
            "Kp_core_scaf_SEM": sd["Kp_SEM"],
            "Kp_core_peak_centered": sd["Kp_core_pk"],
            "Kp_core_pk_SEM": sd["Kp_core_pk_SEM"],
            "Kp_interface_pk": sd["Kp_iface_pk"],
            "Kp_iface_pk_SEM": sd["Kp_iface_pk_SEM"],
            "Kp_core_adaptive": sd["Kp_core_ad"],
            "Kp_interface_adaptive": sd["Kp_iface_ad"],
            "iface_to_core_ratio_pk": sd["iface_to_core_pk"],
            "iface_to_core_ratio_ad": sd["iface_to_core_ad"],
            "core_excess_pct": ex["drug_core_exc_pct"],
            "interface_excess_pct": ex["drug_iface_exc_pct"],
            "gibbs_surface_excess_ug_m2": ex["gamma_ug_m2"],
            "dG_core_scaf_kJ_mol": sd["dG_core_kJ"],
            "dG_core_scaf_kcal_mol": sd["dG_core_kcal"],
            "dG_core_pk_kJ_mol": sd["dG_core_pk_kJ"],
            "dG_core_pk_kcal_mol": sd["dG_core_pk_kcal"],
            "dG_iface_pk_kJ_mol": sd["dG_iface_pk_kJ"],
            "dG_iface_pk_kcal_mol": sd["dG_iface_pk_kcal"],
            "r_drug_scaffold": r["r_drug_scaf"],
            "r_drug_total_protein": r["r_drug_totprot"],
            "r_drug_client": r.get("r_drug_client", np.nan),
            "r_drug_protein_gradient": r["r_drug_gradprot"],
            "r_prot_prot_host": r.get("r_prot_prot", np.nan),
            "donnan_Vm_core_mV": r["donnan_mV"],
            "partitioning_mode": (
                "Core-enriched (electrostatic)" if (sd["Kp_core_pk"] > 1.04 and sd["iface_to_core_pk"] < 0.96)
                else ("Interfacial surfactant / core-excluded" if (sd["iface_to_core_pk"] > 1.04)
                      else ("Interfacial + mild core" if sd["Kp_iface_pk"] > 1.03 else "Near-uniform cosolvent"))
            ),
        })
    t4 = pd.DataFrame(t4_rows)
    t4.to_csv(OUT_TABLES / "Table4_Anesthetic_Partitioning_Core_vs_Interface_DeltaG.csv", index=False)

    # ------------------------------------------------------------
    # Table 5 & Table 6: Suite P20B All-Atom MD Replicate & Uniform n=3 Stats
    # ------------------------------------------------------------
    t5 = pd.DataFrame(md_records)
    t5.to_csv(OUT_TABLES / "Table5_P20B_AllAtom_MD_PerReplicate_Audit.csv", index=False)

    t6 = pd.DataFrame(md_stats)
    t6.to_csv(OUT_TABLES / "Table6_P20B_AllAtom_MD_Uniform_n3_Statistics.csv", index=False)

    # ------------------------------------------------------------
    # Table 7: Sequence & Pharmacophore Biophysics Reference Table
    # ------------------------------------------------------------
    seq_df.to_csv(OUT_TABLES / "Table7_Sequence_and_Pharmacophore_Biophysics.csv", index=False)

    # ------------------------------------------------------------
    # Table 8: Slab vs Dispersed Convergence Verification Table
    # ------------------------------------------------------------
    conv_pairs = [
        ("Presynaptic SYN1 WT", "P20A_01_SYN1_WT_slab", "P20A_02_SYN1_WT_disp"),
        ("Excitatory PSD95+SynGAP1 WT", "P20A_08_PSD95_SynGAP1_WT_slab", "P20A_09_PSD95_SynGAP1_WT_disp"),
        ("Inhibitory GPHN+GABRA1 WT", "P20A_14_GPHN_GABRA1_WT_slab", "P20A_15_GPHN_GABRA1_WT_disp"),
    ]
    t8_rows = []
    for nm, s_id, d_id in conv_pairs:
        rs, rd = cg_by_id[s_id], cg_by_id[d_id]
        t8_rows.append({
            "system": nm, "slab_job": s_id, "disp_job": d_id,
            "Kp_scaffold_slab": rs["Kp_scaffold"], "Kp_scaffold_disp": rd["Kp_scaffold"],
            "Kp_focal_slab": rs["Kp_focal"], "Kp_focal_disp": rd["Kp_focal"],
            "Kp_client_ownPk_slab": rs.get("Kp_client_own_peak", rs["Kp_focal"]),
            "Kp_client_ownPk_disp": rd.get("Kp_client_own_peak", rd["Kp_focal"]),
            "c_dil_focal_slab": rs["c_dil_focal"], "c_dil_focal_disp": rd["c_dil_focal"],
            "c_dil_rel_diff_pct": round(100.0 * abs(rd["c_dil_focal"] - rs["c_dil_focal"]) / rs["c_dil_focal"], 2),
            "r_prot_prot_slab": rs.get("r_prot_prot", np.nan), "r_prot_prot_disp": rd.get("r_prot_prot", np.nan),
            "sep_slab_nm": extra_cg[s_id]["sep_eq_nm"], "sep_disp_nm": extra_cg[d_id]["sep_eq_nm"],
        })
    t8 = pd.DataFrame(t8_rows)
    t8.to_csv(OUT_TABLES / "Table8_Slab_vs_Dispersed_Convergence_Audit.csv", index=False)

    print("Exported 8 verified CSV tables to:", OUT_TABLES)
    for f in sorted(OUT_TABLES.glob("*.csv")):
        df_chk = pd.read_csv(f)
        print(f"  {f.name:<58} ({len(df_chk):2d} rows x {len(df_chk.columns):2d} cols)")
    print("\nAll live-CSV verification checks passed:", bool(t1["verified_match_live_csv"].all()))


if __name__ == "__main__":
    main()
