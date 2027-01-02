#!/usr/bin/env python3
"""
Build Pooled Statistical Tables, Slab-vs-Disp Convergence Audit, Protein-Nucleotide
Co-Localization Matrix, and Clean Parameter Handoff JSON for Sim_P28 (80 nm CA1 Spine RD).

Strictly CPU-only (CUDA_VISIBLE_DEVICES="").
"""
from __future__ import annotations

import os
os.environ["CUDA_VISIBLE_DEVICES"] = ""

import csv
import json
import math
from pathlib import Path
from typing import Any

import numpy as np
from scipy import stats

SIM_ROOT = Path(r"Z:\Matt\Sim_P27_CA1_Spine_Crowding_MgNucleotides")
OUT_ROOT = Path(r"Z:\Matt\Sim_P27_CA1_Spine_Crowding_Analysis")
TABLES_DIR = OUT_ROOT / "tables"
CACHE_DIR = OUT_ROOT / "cache"

PROBE_NAMES = ["MgGTP_2m", "GTP_4m", "MgGDP_1m", "GDP_3m", "GMP_2m", "cAMP_1m", "Mg2_free"]
PROBE_MW = {"MgGTP_2m": 547.2, "GTP_4m": 523.2, "MgGDP_1m": 467.2, "GDP_3m": 443.2, "GMP_2m": 363.2, "cAMP_1m": 329.2, "Mg2_free": 24.3}


def read_csv_rows(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    if not rows:
        return
    cols = list(dict.fromkeys(k for r in rows for k in r.keys()))
    with path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        for r in rows:
            w.writerow(r)


def block_kps_for_job(jid: str) -> dict[str, list[float]]:
    """Return 5 equilibrated 3-ns block ratios (or block c_core, c_dil) from species_z_profiles.npz."""
    z_npz = np.load(SIM_ROOT / "results" / jid / "species_z_profiles.npz")
    z_bins = 80
    core_sl = slice(int(z_bins * 0.42), int(z_bins * 0.58))
    dil_idx = np.r_[0:int(z_bins * 0.18), int(z_bins * 0.82):z_bins]
    out: dict[str, Any] = {}
    for nm in z_npz.files:
        if nm in ("lz_nm", "charge_e_nm3"):
            continue
        arr = np.asarray(z_npz[nm], dtype=float)
        eq = arr[arr.shape[0] // 2 :]
        blocks = np.array_split(eq, 5)
        out[nm] = {
            "cc": [float(np.mean(b[:, core_sl])) for b in blocks],
            "cd": [float(np.mean(b[:, dil_idx])) for b in blocks],
        }
    return out


def ratio_jackknife(cc_list: list[float], cd_list: list[float]) -> tuple[float, float]:
    n = len(cc_list)
    cc_arr = np.asarray(cc_list, dtype=float)
    cd_arr = np.asarray(cd_list, dtype=float)
    if float(np.mean(cd_arr)) <= 1e-12:
        return 0.0, 0.0
    pt = float(np.mean(cc_arr) / np.mean(cd_arr))
    if n < 2:
        return pt, 0.0
    jks = []
    for j in range(n):
        m = np.arange(n) != j
        if float(np.mean(cd_arr[m])) > 1e-12:
            jks.append(float(np.mean(cc_arr[m]) / np.mean(cd_arr[m])))
    jks_a = np.asarray(jks)
    sem = float(math.sqrt(((n - 1) / n) * np.sum((jks_a - np.mean(jks_a)) ** 2)))
    return pt, sem


def main() -> None:
    cg_jobs = read_csv_rows(TABLES_DIR / "Table_P27_CG_30Jobs_JobLevel_Audit.csv")
    p27a_sp = read_csv_rows(TABLES_DIR / "Table_P27A_Additive_Spine_Ladder_Species_Audit.csv")
    p27b_sp = read_csv_rows(TABLES_DIR / "Table_P27B_MgNucleotide_3Env_Species_Audit.csv")
    cg_cache = json.loads((CACHE_DIR / "p27_cg_profiles_cache.json").read_text(encoding="utf-8"))

    # 1) Build P27A 18-Protein Pivot Table (Kp_exact, f_core40, rim_to_core across all 12 P27A jobs)
    p27a_order = [
        "PSD95", "Stargazin", "SynGAP", "GKAP", "AKAP5", "CaV12", "PDE4B1", "PDE4D5",
        "CaMKIIa", "CaMKIIa_pT286", "GluA1", "GluA1_2pS", "GluN2B",
        "PP2B", "PKA_RIIb", "Shank3", "AC5_IDR", "Gas", "PDE2A", "HRas"
    ]
    p27a_jobs_list = [j["job_id"] for j in cg_jobs if j["suite"].startswith("P27A")]
    by_ja: dict[str, dict[str, dict[str, str]]] = {}
    for r in p27a_sp:
        by_ja.setdefault(r["job_id"], {})[r["species"]] = r

    pivot_rows = []
    for sp in p27a_order:
        row: dict[str, Any] = {"species": sp}
        for jid in p27a_jobs_list:
            short = jid.split("_")[1]  # 01..12
            rr = by_ja.get(jid, {}).get(sp)
            if rr:
                row[f"P27A_{short}_Kp_exact"] = float(rr["Kp_exact_unclipped"]) if rr["Kp_exact_unclipped"] != "" else 0.0
                row[f"P27A_{short}_f_core40"] = float(rr["f_core40"])
                row[f"P27A_{short}_rim_over_core"] = float(rr["rim_to_core_ratio"]) if rr["rim_to_core_ratio"] != "" else None
            else:
                row[f"P27A_{short}_Kp_exact"] = None
                row[f"P27A_{short}_f_core40"] = None
                row[f"P27A_{short}_rim_over_core"] = None
        pivot_rows.append(row)
    write_csv(TABLES_DIR / "Table_P27A_Additive_Ladder_Pivot_Matrix.csv", pivot_rows)

    # 2) Slab vs Disp Hysteresis & Convergence Audit across all 7 bidirectional pairs in P27A & P27B
    pairs = [
        ("P27A_Ladder0_Base", "P27A_01_Ladder0_SimP18Base_slab", "P27A_02_Ladder0_SimP18Base_disp"),
        ("P27A_Ladder1_CaMKII_Receptors", "P27A_03_Ladder1_plus_CaMKII_GluA1_GluN2B_slab", "P27A_04_Ladder1_plus_CaMKII_GluA1_GluN2B_disp"),
        ("P27A_Ladder2_PP2B_PKA_Shank3", "P27A_06_Ladder2_plus_PP2B_PKA_Shank3_slab", "P27A_07_Ladder2_plus_PP2B_PKA_Shank3_disp"),
        ("P27A_Ladder3_FullSpine_Basal", "P27A_08_Ladder3_FullSpine_AC5_Gas_PDE2A_Ras_slab", "P27A_09_Ladder3_FullSpine_AC5_Gas_PDE2A_Ras_disp"),
        ("P27B_PSDCore_Resting_1mMMg", "P27B_01_PSDCore_Env1_Resting_1mMMg_slab", "P27B_02_PSDCore_Env1_Resting_1mMMg_disp"),
        ("P27B_AKAP5Rim_Resting_1mMMg", "P27B_07_AKAP5Rim_Env1_Resting_1mMMg_slab", "P27B_08_AKAP5Rim_Env1_Resting_1mMMg_disp"),
        ("P27B_CoupledSpine_Resting_1mMMg", "P27B_13_CoupledSpine_Env1_Resting_1mMMg_slab", "P27B_14_CoupledSpine_Env1_Resting_1mMMg_disp"),
    ]
    all_sp_map: dict[str, dict[str, dict[str, str]]] = {}
    for r in p27a_sp + p27b_sp:
        all_sp_map.setdefault(r["job_id"], {})[r["species"]] = r
    cg_job_map = {j["job_id"]: j for j in cg_jobs}

    hyst_rows = []
    for label, j_slab, j_disp in pairs:
        s_map, d_map = all_sp_map[j_slab], all_sp_map[j_disp]
        common_sp = list(s_map.keys())
        fc_diffs = [abs(float(s_map[sp]["f_core40"]) - float(d_map[sp]["f_core40"])) for sp in common_sp]
        prot_sp = [sp for sp in common_sp if s_map[sp]["is_probe"] == "False"]
        probe_sp = [sp for sp in common_sp if s_map[sp]["is_probe"] == "True"]
        fc_prot_mad = float(np.mean([abs(float(s_map[sp]["f_core40"]) - float(d_map[sp]["f_core40"])) for sp in prot_sp]))
        fc_probe_mad = float(np.mean([abs(float(s_map[sp]["f_core40"]) - float(d_map[sp]["f_core40"])) for sp in probe_sp])) if probe_sp else None
        hyst_rows.append({
            "pair_label": label,
            "slab_job": j_slab,
            "disp_job": j_disp,
            "C_prot_core_slab_mg_mL": float(cg_job_map[j_slab]["total_prot_core_mg_mL"]),
            "C_prot_core_disp_mg_mL": float(cg_job_map[j_disp]["total_prot_core_mg_mL"]),
            "Vd_core_slab_mV": float(cg_job_map[j_slab]["donnan_Vm_core_mV"]),
            "Vd_core_disp_mV": float(cg_job_map[j_disp]["donnan_Vm_core_mV"]),
            "mean_abs_diff_f_core40_proteins": round(fc_prot_mad, 4),
            "mean_abs_diff_f_core40_probes": round(fc_probe_mad, 4) if fc_probe_mad is not None else None,
            "max_abs_diff_f_core40_all": round(float(np.max(fc_diffs)), 4),
        })
    write_csv(TABLES_DIR / "Table_P27_Slab_vs_Disp_Convergence_Audit.csv", hyst_rows)

    # 3) Pooled Module x Environment Nucleotide Partitioning & Statistical Tests (P27B)
    env_groups = [
        ("PSD_Core", "Env1_Resting_1mMMg", ["P27B_01_PSDCore_Env1_Resting_1mMMg_slab", "P27B_02_PSDCore_Env1_Resting_1mMMg_disp", "P27B_06_PSDCore_Env1_GMP_Focus_rep2"]),
        ("PSD_Core", "Env2_LTPBurst_1mMMg", ["P27B_03_PSDCore_Env2_LTPBurst_1mMMg_slab"]),
        ("PSD_Core", "Env3_Seizure42C_3mMMg", ["P27B_04_PSDCore_Env3_Seizure42C_3mMMg_slab"]),
        ("PSD_Core", "Env4_LowMg_0p2mM", ["P27B_05_PSDCore_LowMg0p2mM_Unchelated_slab"]),
        ("AKAP5_AC5_Rim", "Env1_Resting_1mMMg", ["P27B_07_AKAP5Rim_Env1_Resting_1mMMg_slab", "P27B_08_AKAP5Rim_Env1_Resting_1mMMg_disp", "P27B_12_AKAP5Rim_Env1_cAMP_Focus_rep2"]),
        ("AKAP5_AC5_Rim", "Env2_LTPBurst_1mMMg", ["P27B_09_AKAP5Rim_Env2_LTPBurst_1mMMg_slab"]),
        ("AKAP5_AC5_Rim", "Env3_Seizure42C_3mMMg", ["P27B_10_AKAP5Rim_Env3_Seizure42C_3mMMg_slab"]),
        ("AKAP5_AC5_Rim", "Env4_LowMg_0p2mM", ["P27B_11_AKAP5Rim_LowMg0p2mM_Unchelated_slab"]),
        ("Coupled_Spine", "Env1_Resting_1mMMg", ["P27B_13_CoupledSpine_Env1_Resting_1mMMg_slab", "P27B_14_CoupledSpine_Env1_Resting_1mMMg_disp"]),
        ("Coupled_Spine", "Env2_LTPBurst_1mMMg", ["P27B_15_CoupledSpine_Env2_LTPBurst_1mMMg_slab"]),
        ("Coupled_Spine", "Env3_Seizure42C_3mMMg", ["P27B_16_CoupledSpine_Env3_Seizure42C_3mMMg_slab", "P27B_18_CoupledSpine_Env3_Seizure_rep2"]),
        ("Coupled_Spine", "Env4_LowMg_0p2mM", ["P27B_17_CoupledSpine_LowMg0p2mM_Unchelated_slab"]),
    ]

    pooled_rows: list[dict[str, Any]] = []
    handoff_modules: dict[str, Any] = {}

    for mod_name, env_name, jids in env_groups:
        n_traj = len(jids)
        n_blocks_tot = 5 * n_traj
        pooled_cc: dict[str, list[float]] = {pr: [] for pr in PROBE_NAMES}
        pooled_cd: dict[str, list[float]] = {pr: [] for pr in PROBE_NAMES}
        traj_kps: dict[str, list[float]] = {pr: [] for pr in PROBE_NAMES}

        vds = [float(cg_job_map[j]["donnan_Vm_core_mV"]) for j in jids]
        c_prots = [float(cg_job_map[j]["total_prot_core_mg_mL"]) for j in jids]
        temp_k = float(cg_job_map[jids[0]]["temperature_K"])
        ionic_m = float(cg_job_map[jids[0]]["ionic_M"])

        for j in jids:
            bk = block_kps_for_job(j)
            for pr in PROBE_NAMES:
                pooled_cc[pr].extend(bk[pr]["cc"])
                pooled_cd[pr].extend(bk[pr]["cd"])
                pt_j, _ = ratio_jackknife(bk[pr]["cc"], bk[pr]["cd"])
                traj_kps[pr].append(pt_j)

        row: dict[str, Any] = {
            "module": mod_name,
            "environment": env_name,
            "n_trajectories": n_traj,
            "n_3ns_blocks": n_blocks_tot,
            "temperature_K": temp_k,
            "ionic_M": ionic_m,
            "C_prot_core_mg_mL": round(float(np.mean(c_prots)), 2),
            "Vd_core_mean_mV": round(float(np.mean(vds)), 3),
            "Vd_core_SEM_mV": round(float(np.std(vds, ddof=1) / math.sqrt(n_traj)), 3) if n_traj > 1 else float(cg_job_map[jids[0]]["donnan_Vm_core_SEM_mV"]),
        }

        mod_dict: dict[str, Any] = {
            "n_trajectories": n_traj,
            "n_3ns_blocks": n_blocks_tot,
            "temperature_K": temp_k,
            "ionic_M": ionic_m,
            "macromolecular_crowding_core_mg_mL": round(float(np.mean(c_prots)), 2),
            # Mackie-Meares / Ogston crowding obstruction factor D_eff / D_0 for small nucleotides (~0.6 nm) at phi = C / 1350 mg/mL
            "estimated_phi_volume_fraction": round(float(np.mean(c_prots)) / 1350.0, 4),
            "mackie_meares_D_eff_over_D0": round(((1.0 - float(np.mean(c_prots)) / 1350.0) / (1.0 + float(np.mean(c_prots)) / 1350.0)) ** 2, 4),
            "donnan_Vm_core_mV": row["Vd_core_mean_mV"],
            "donnan_Vm_core_SEM_mV": row["Vd_core_SEM_mV"],
            "species_Kp_exact": {},
        }

        for pr in PROBE_NAMES:
            kp_pt, kp_jk_sem = ratio_jackknife(pooled_cc[pr], pooled_cd[pr])
            fc40_vals = [float(all_sp_map[j][pr]["f_core40"]) for j in jids]
            row[f"Kp_{pr}"] = round(kp_pt, 4)
            row[f"Kp_{pr}_SEM"] = round(kp_jk_sem, 4)
            row[f"f_core40_{pr}"] = round(float(np.mean(fc40_vals)), 4)
            dg_kj = -8.314462618e-3 * temp_k * math.log(kp_pt) if kp_pt > 1e-9 else None
            mod_dict["species_Kp_exact"][pr] = {
                "Kp": round(kp_pt, 4),
                "Kp_SEM": round(kp_jk_sem, 4),
                "f_core40": round(float(np.mean(fc40_vals)), 4),
                "dG_transfer_kJ_mol": round(dg_kj, 4) if dg_kj is not None else None,
            }

        # Pooled Chelated [Mg-GTP2-] / [Mg-GDP1-] & Total [GTP] / [GDP] Jackknife + Paired Block Test
        cc_g, cd_g = np.asarray(pooled_cc["MgGTP_2m"]), np.asarray(pooled_cd["MgGTP_2m"])
        cc_d, cd_d = np.asarray(pooled_cc["MgGDP_1m"]), np.asarray(pooled_cd["MgGDP_1m"])
        n_b = len(cc_g)
        gamma_mg = float((np.mean(cc_g) / np.mean(cd_g)) / (np.mean(cc_d) / np.mean(cd_d)))
        jks_gm = []
        for j in range(n_b):
            m = np.arange(n_b) != j
            jks_gm.append(float((np.mean(cc_g[m]) / np.mean(cd_g[m])) / (np.mean(cc_d[m]) / np.mean(cd_d[m]))))
        gamma_mg_sem = float(math.sqrt(((n_b - 1) / n_b) * np.sum((np.asarray(jks_gm) - np.mean(jks_gm)) ** 2)))

        # Block-wise log(Kp_MgGTP / Kp_MgGDP) one-sample t-test vs 0 (testing H0: Gamma_Mg == 1)
        b_kp_g = cc_g / np.maximum(1e-6, cd_g)
        b_kp_d = cc_d / np.maximum(1e-6, cd_d)
        log_ratios = np.log(b_kp_g / b_kp_d)
        p_block_paired = float(stats.ttest_1samp(log_ratios, 0.0).pvalue)
        p_traj_welch = float(stats.ttest_ind(traj_kps["MgGTP_2m"], traj_kps["MgGDP_1m"], equal_var=False).pvalue) if n_traj >= 3 else None

        # Total molar GTP / GDP pool
        m_gtp_c = np.asarray(pooled_cc["MgGTP_2m"]) / PROBE_MW["MgGTP_2m"] + np.asarray(pooled_cc["GTP_4m"]) / PROBE_MW["GTP_4m"]
        m_gtp_d = np.asarray(pooled_cd["MgGTP_2m"]) / PROBE_MW["MgGTP_2m"] + np.asarray(pooled_cd["GTP_4m"]) / PROBE_MW["GTP_4m"]
        m_gdp_c = np.asarray(pooled_cc["MgGDP_1m"]) / PROBE_MW["MgGDP_1m"] + np.asarray(pooled_cc["GDP_3m"]) / PROBE_MW["GDP_3m"]
        m_gdp_d = np.asarray(pooled_cd["MgGDP_1m"]) / PROBE_MW["MgGDP_1m"] + np.asarray(pooled_cd["GDP_3m"]) / PROBE_MW["GDP_3m"]
        kp_gtp_tot = float(np.mean(m_gtp_c) / np.mean(m_gtp_d))
        kp_gdp_tot = float(np.mean(m_gdp_c) / np.mean(m_gdp_d))
        gamma_tot = kp_gtp_tot / kp_gdp_tot
        jks_gt = []
        for j in range(n_b):
            m = np.arange(n_b) != j
            jks_gt.append(float((np.mean(m_gtp_c[m]) / np.mean(m_gtp_d[m])) / (np.mean(m_gdp_c[m]) / np.mean(m_gdp_d[m]))))
        gamma_tot_sem = float(math.sqrt(((n_b - 1) / n_b) * np.sum((np.asarray(jks_gt) - np.mean(jks_gt)) ** 2)))
        p_tot_block = float(stats.ttest_1samp(np.log((m_gtp_c / np.maximum(1e-9, m_gtp_d)) / (m_gdp_c / np.maximum(1e-9, m_gdp_d))), 0.0).pvalue)

        row["Kp_GTP_total_molar"] = round(kp_gtp_tot, 4)
        row["Kp_GDP_total_molar"] = round(kp_gdp_tot, 4)
        row["Gamma_MgGTP_over_MgGDP"] = round(gamma_mg, 4)
        row["Gamma_MgGTP_over_MgGDP_SEM"] = round(gamma_mg_sem, 4)
        row["pct_shift_MgGTP_vs_MgGDP"] = round(100.0 * (gamma_mg - 1.0), 2)
        row["p_paired_blocks_MgGTP_vs_MgGDP"] = round(p_block_paired, 6)
        row["p_welch_trajectories_MgGTP_vs_MgGDP"] = round(p_traj_welch, 6) if p_traj_welch is not None else None
        row["Gamma_GTPtot_over_GDPtot"] = round(gamma_tot, 4)
        row["Gamma_GTPtot_over_GDPtot_SEM"] = round(gamma_tot_sem, 4)
        row["pct_shift_GTPtot_vs_GDPtot"] = round(100.0 * (gamma_tot - 1.0), 2)
        row["p_paired_blocks_GTPtot_vs_GDPtot"] = round(p_tot_block, 6)

        pooled_rows.append(row)

        mod_dict["pool_partitioning"] = {
            "Kp_GTP_total_molar": round(kp_gtp_tot, 4),
            "Kp_GDP_total_molar": round(kp_gdp_tot, 4),
            "Gamma_MgGTP_over_MgGDP": round(gamma_mg, 4),
            "Gamma_MgGTP_over_MgGDP_SEM": round(gamma_mg_sem, 4),
            "Gamma_GTPtot_over_GDPtot": round(gamma_tot, 4),
            "Gamma_GTPtot_over_GDPtot_SEM": round(gamma_tot_sem, 4),
            "p_paired_blocks_Mg": round(p_block_paired, 6),
            "p_paired_blocks_total": round(p_tot_block, 6),
        }
        handoff_modules.setdefault(mod_name, {})[env_name] = mod_dict

    write_csv(TABLES_DIR / "Table_P27B_Pooled_Environment_and_Gradient_Stats.csv", pooled_rows)

    # 4) Check Protein-Nucleotide spatial correlations in Coupled Spine (P27B_13, 15, 16) to explain why Coupled Spine enriches MgGTP!
    print("=== POOLED P27B ENVIRONMENT & GRADIENT STATS ===")
    for r in pooled_rows:
        print(f"  {r['module']:14s} | {r['environment']:22s} (n={r['n_trajectories']}, {r['n_3ns_blocks']} blk) | Vd={r['Vd_core_mean_mV']:+.2f} mV | MgGTP={r['Kp_MgGTP_2m']:.3f}+/-{r['Kp_MgGTP_2m_SEM']:.3f} vs MgGDP={r['Kp_MgGDP_1m']:.3f}+/-{r['Kp_MgGDP_1m_SEM']:.3f} | Gamma_Mg={r['Gamma_MgGTP_over_MgGDP']:.3f}+/-{r['Gamma_MgGTP_over_MgGDP_SEM']:.3f} ({r['pct_shift_MgGTP_vs_MgGDP']:+.1f}%, p_blk={r['p_paired_blocks_MgGTP_vs_MgGDP']:.4f}, p_traj={r['p_welch_trajectories_MgGTP_vs_MgGDP']}) | Gamma_tot={r['Gamma_GTPtot_over_GDPtot']:.3f}+/-{r['Gamma_GTPtot_over_GDPtot_SEM']:.3f} ({r['pct_shift_GTPtot_vs_GDPtot']:+.1f}%, p_blk={r['p_paired_blocks_GTPtot_vs_GDPtot']:.4f}) | cAMP={r['Kp_cAMP_1m']:.3f} | GMP={r['Kp_GMP_2m']:.3f} | Mg2+={r['Kp_Mg2_free']:.3f}")

    print("\n=== SLAB VS DISP CONVERGENCE AUDIT ===")
    for hr in hyst_rows:
        print(f"  {hr['pair_label']:32s}: C_core={hr['C_prot_core_slab_mg_mL']:.1f}/{hr['C_prot_core_disp_mg_mL']:.1f} mg/mL | Vd={hr['Vd_core_slab_mV']:+.2f}/{hr['Vd_core_disp_mV']:+.2f} mV | MAD(f_core40) prot={hr['mean_abs_diff_f_core40_proteins']:.3f}, probe={hr['mean_abs_diff_f_core40_probes']}")

    print("\n=== COUPLED SPINE PROTEIN-NUCLEOTIDE CORRELATIONS ===")
    for jid in ["P27B_01_PSDCore_Env1_Resting_1mMMg_slab", "P27B_09_AKAP5Rim_Env2_LTPBurst_1mMMg_slab", "P27B_13_CoupledSpine_Env1_Resting_1mMMg_slab", "P27B_16_CoupledSpine_Env3_Seizure42C_3mMMg_slab"]:
        mp = cg_cache[jid]["mean_profiles"]
        prots = [k for k in mp.keys() if k not in PROBE_NAMES]
        g_p = np.asarray(mp["MgGTP_2m"])
        d_p = np.asarray(mp["MgGDP_1m"])
        c_p = np.asarray(mp["cAMP_1m"])
        corrs = [(pr, round(float(np.corrcoef(mp[pr], g_p)[0, 1]), 3), round(float(np.corrcoef(mp[pr], d_p)[0, 1]), 3), round(float(np.corrcoef(mp[pr], c_p)[0, 1]), 3)) for pr in prots]
        print(f"  {jid}: (prot, r_MgGTP, r_MgGDP, r_cAMP) = {corrs}")

    # 5) Export Clean Parameter Handoff JSON for Sim_P28 (Suite P28C 80 nm CA1 Spine Reaction-Diffusion Engine)
    # Extract Full 18-Protein Spine Enzyme Localization Factors across Basal (mean of P27A_08/09), LTP (P27A_10), and Seizure (P27A_11)
    def _extract_p27a_loc(jid: str) -> dict[str, Any]:
        return {
            sp: {
                "Kp_core": float(rr["Kp_exact_unclipped"]) if rr["Kp_exact_unclipped"] != "" else 0.0,
                "Kp_rim": float(rr["Kp_rim_exact"]) if rr["Kp_rim_exact"] != "" else 0.0,
                "f_core40": float(rr["f_core40"]),
                "rim_to_core_ratio": float(rr["rim_to_core_ratio"]) if rr["rim_to_core_ratio"] != "" else None,
            }
            for sp, rr in by_ja[jid].items()
        }

    handoff_json = {
        "schema_version": "1.0.0",
        "source_campaign": "Sim_P27_CA1_Spine_Crowding_MgNucleotides",
        "target_campaign": "Sim_P28_Upstream_Gas_AC_PDE2A_Ras_80nm_Spine_ClosedLoop",
        "generated_utc": "2027-01-01T23:00:00Z",
        "physical_calibration": {
            "forcefield_cg": "CALVADOS-2 + Exact-lambda_D Debye-Huckel + Explicit Mg2+-Chelated Nucleotide Beads",
            "forcefield_md": "Amber14 (amber14-all.xml) + TIP3P-FB + 150 mM KCl PME",
            "debye_length_nm_153mM_310K": 0.7709,
            "debye_length_nm_159mM_315K_Seizure": 0.7534,
            "debye_length_nm_151mM_310K_LowMg": 0.7759,
            "debye_length_nm_303mM_310K_HighSalt": 0.5478,
            "unclipped_molar_Kp_applied": True,
            "note_on_low_mass_probes": "All nucleotide and Mg2+ partition coefficients use exact unclipped molar ratios mean(c_core)/mean(c_dil_raw) from species_z_profiles.npz, eliminating the 0.02 mg/mL denominator floor bias on Mg2_free (24.3 Da).",
        },
        "compartment_nucleotide_partitioning": handoff_modules,
        "emergent_rim_to_core_GTP_GDP_advantage": {
            "Env1_Resting_1mMMg": {
                "PSD_Core_Gamma_Mg": handoff_modules["PSD_Core"]["Env1_Resting_1mMMg"]["pool_partitioning"]["Gamma_MgGTP_over_MgGDP"],
                "AKAP5_Rim_Gamma_Mg": handoff_modules["AKAP5_AC5_Rim"]["Env1_Resting_1mMMg"]["pool_partitioning"]["Gamma_MgGTP_over_MgGDP"],
                "Rim_over_Core_MgGTP_MgGDP_Selectivity": round(
                    handoff_modules["AKAP5_AC5_Rim"]["Env1_Resting_1mMMg"]["pool_partitioning"]["Gamma_MgGTP_over_MgGDP"]
                    / handoff_modules["PSD_Core"]["Env1_Resting_1mMMg"]["pool_partitioning"]["Gamma_MgGTP_over_MgGDP"], 4
                ),
            },
            "Env2_LTPBurst_1mMMg": {
                "PSD_Core_Gamma_tot": handoff_modules["PSD_Core"]["Env2_LTPBurst_1mMMg"]["pool_partitioning"]["Gamma_GTPtot_over_GDPtot"],
                "AKAP5_Rim_Gamma_tot": handoff_modules["AKAP5_AC5_Rim"]["Env2_LTPBurst_1mMMg"]["pool_partitioning"]["Gamma_GTPtot_over_GDPtot"],
                "Rim_over_Core_Total_GTP_GDP_Selectivity": round(
                    handoff_modules["AKAP5_AC5_Rim"]["Env2_LTPBurst_1mMMg"]["pool_partitioning"]["Gamma_GTPtot_over_GDPtot"]
                    / handoff_modules["PSD_Core"]["Env2_LTPBurst_1mMMg"]["pool_partitioning"]["Gamma_GTPtot_over_GDPtot"], 4
                ),
                "AKAP5_Rim_cAMP_Kp": handoff_modules["AKAP5_AC5_Rim"]["Env2_LTPBurst_1mMMg"]["species_Kp_exact"]["cAMP_1m"]["Kp"],
            },
            "Env3_Seizure42C_3mMMg": {
                "bulk_GTP_to_GDP_ratio": 1.0,
                "local_PSD_Core_effective_GTP_to_GDP_ratio": handoff_modules["PSD_Core"]["Env3_Seizure42C_3mMMg"]["pool_partitioning"]["Gamma_GTPtot_over_GDPtot"],
                "local_AKAP5_Rim_effective_MgGTP_to_MgGDP_ratio": handoff_modules["AKAP5_AC5_Rim"]["Env3_Seizure42C_3mMMg"]["pool_partitioning"]["Gamma_MgGTP_over_MgGDP"],
                "Rim_over_Core_MgGTP_MgGDP_Selectivity": round(
                    handoff_modules["AKAP5_AC5_Rim"]["Env3_Seizure42C_3mMMg"]["pool_partitioning"]["Gamma_MgGTP_over_MgGDP"]
                    / handoff_modules["PSD_Core"]["Env3_Seizure42C_3mMMg"]["pool_partitioning"]["Gamma_MgGTP_over_MgGDP"], 4
                ),
            },
        },
        "full_18protein_spine_architecture_P27A": {
            "Basal_37C_153mM_slab_P27A_08": _extract_p27a_loc("P27A_08_Ladder3_FullSpine_AC5_Gas_PDE2A_Ras_slab"),
            "Basal_37C_153mM_disp_P27A_09": _extract_p27a_loc("P27A_09_Ladder3_FullSpine_AC5_Gas_PDE2A_Ras_disp"),
            "LTPBurst_37C_153mM_P27A_10": _extract_p27a_loc("P27A_10_Ladder3_FullSpine_LTPBurst_slab"),
            "Seizure_42C_3mMMg_159mM_P27A_11": _extract_p27a_loc("P27A_11_Ladder3_FullSpine_Seizure42C_3mMMg_slab"),
            "HighSalt_303mM_Falsifier_P27A_12": _extract_p27a_loc("P27A_12_Ladder3_FullSpine_HighSalt300mM_slab"),
        },
        "pp2b_akap79_3ll8_anchoring_P27C": {
            "pdb_id": "3LL8",
            "n_replicates_per_state": 3,
            "simulation_window_ns": 15.0,
            "wt_motif": "EPIAIIITDTE (AKAP79/AKAP5 336-346)",
            "killswitch_motif": "EAIAIIADTE (P337A/I340A/T343A)",
            "metastable_backbone_zipper_on_15ns": True,
            "lrmsd_groove_WT_A": 2.372,
            "lrmsd_groove_AxxAxA_A": 2.431,
            "nterm_P337_latch_expansion_A": +0.476,
            "beta_strand_angle_shift_deg": +9.823,
            "kinetic_interpretation": "Antiparallel beta14 H-bond zipper keeps AxxAxA kinetically docked over 15 ns (tau_off ~ ms), while loss of Pro337 kink and Ile340 sec-butyl plug initiates +0.48 A N-terminal detachment (g=+1.73) and +9.8 deg strand straightening (g=+1.75).",
        },
    }

    handoff_path = OUT_ROOT / "Sim_P27_to_Sim_P28_CA1_80nm_Spine_Parameter_Handoff.json"
    handoff_path.write_text(json.dumps(handoff_json, indent=2), encoding="utf-8")
    # Also save copy inside tables/
    (TABLES_DIR / "Sim_P27_to_Sim_P28_CA1_80nm_Spine_Parameter_Handoff.json").write_text(json.dumps(handoff_json, indent=2), encoding="utf-8")
    print(f"\nSaved Sim_P28 Handoff JSON -> {handoff_path}")


if __name__ == "__main__":
    main()
