#!/usr/bin/env python3
"""
Step 02: Deep Mechanistic & Statistical Tables (Tables 2-8) for Sim_P22
(Bioelectric Condensate Batteries v2 — Embedded 4G7V S1-S4 VSD Coupling).

Strictly CPU-only: CUDA_VISIBLE_DEVICES="" enforced before any imports.
"""
from __future__ import annotations

import os
os.environ["CUDA_VISIBLE_DEVICES"] = ""

import json
import math
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

CAMPAIGN_ROOT = Path(r"Z:\Matt\Sim_P22_Bioelectric_Batteries_v2_Embedded_S4_VSD")
OUT_ROOT = Path(r"Z:\Matt\Sim_P22_VSD_Batteries_Analysis_Results")
OUT_CACHE = OUT_ROOT / "cache"
OUT_TABLES = OUT_ROOT / "tables"

RT_F_MV = (8.314462618 * 310.15 / 96485.33212) * 1000.0


def residue_charge_hh(aa: str, ph: float = 7.4) -> float:
    if aa == "p":
        return -1.0 - 1.0 / (1.0 + 10.0 ** (6.10 - ph))
    if aa == "D":
        return -1.0 / (1.0 + 10.0 ** (3.90 - ph))
    if aa == "E":
        return -1.0 / (1.0 + 10.0 ** (4.25 - ph))
    if aa == "H":
        return +1.0 / (1.0 + 10.0 ** (ph - 6.50))
    if aa == "K":
        return +1.0 / (1.0 + 10.0 ** (ph - 10.50))
    if aa == "R":
        return +1.0 / (1.0 + 10.0 ** (ph - 12.48))
    return 0.0


def hedges_g(a: np.ndarray, b: np.ndarray) -> float:
    na, nb = len(a), len(b)
    if na < 2 or nb < 2:
        return float("nan")
    va, vb = float(np.var(a, ddof=1)), float(np.var(b, ddof=1))
    sp = math.sqrt(((na - 1) * va + (nb - 1) * vb) / max(1, na + nb - 2))
    if sp < 1e-12:
        return float("nan")
    d = (float(np.mean(a)) - float(np.mean(b))) / sp
    j = 1.0 - 3.0 / max(1.0, 4.0 * (na + nb) - 9.0)
    return d * j


def boltzmann_curve(vm: float, v_half: float, k_slope: float, inact: bool = False) -> float:
    if inact:
        return 1.0 / (1.0 + math.exp((vm - v_half) / k_slope))
    return 1.0 / (1.0 + math.exp(-(vm - v_half) / k_slope))


def main() -> None:
    ext = np.load(OUT_CACHE / "p22_extracted_cache.npz", allow_pickle=True)
    cg_records: list[dict[str, Any]] = json.loads(str(ext["cg_json"]))
    md_records: list[dict[str, Any]] = json.loads(str(ext["md_json"]))
    manifest = json.loads((CAMPAIGN_ROOT / "p22_manifest.json").read_text(encoding="utf-8"))

    # ------------------------------------------------------------------
    # Table 2: Suite P22A Channel x PIP2 x Debye Salt-Titration Stats
    # ------------------------------------------------------------------
    cg_by_id = {r["job_id"]: r for r in cg_records}
    t2_rows = []
    for r in cg_records:
        t2_rows.append({k: v for k, v in r.items() if not k.startswith("blk_")})
    df_t2 = pd.DataFrame(t2_rows)
    df_t2.to_csv(OUT_TABLES / "Table2_P22A_Channel_PIP2_Debye_Donnan_Stats.csv", index=False)

    # ------------------------------------------------------------------
    # Table 3: Suite P22B Per-Replicate All-Atom 4G7V VSD Audit (12 jobs)
    # ------------------------------------------------------------------
    df_t3 = pd.DataFrame(md_records)
    df_t3.to_csv(OUT_TABLES / "Table3_P22B_AllAtom_VSD_PerReplicate_Audit.csv", index=False)

    # ------------------------------------------------------------------
    # Table 4: Suite P22B Condition Group Summary (n=3) & 1-Way ANOVA
    # ------------------------------------------------------------------
    cond_order = ["bare", "neutral", "anionic", "cationic"]
    cond_labels = {
        "bare": "Bare POPC + 4G7V VSD Control (100 mM)",
        "neutral": "Neutral Q=0 Condensate + 4G7V VSD (100 mM)",
        "anionic": "Anionic -40e Condensate Battery + 4G7V VSD (100 mM)",
        "cationic": "Cationic +40e Condensate Battery + 4G7V VSD (100 mM)",
    }
    metrics_t4 = [
        "K_cond_M", "Cl_cond_M", "Donnan_K_ratio", "Donnan_Cl_ratio",
        "gamma_excluded_vol", "V_Donnan_cond_mV", "V_Donnan_vestibule_mV",
        "phi_FFT_solute_ion_cond_mV", "phi_FFT_water_cond_mV", "phi_FFT_bilayer_core_mV",
        "dS4_aln_S123_A", "dS4_lab_S123_A", "S4_CZ_mean_z_A", "S4_CZ_minus_F161_A",
        "dz_guan_mean_A", "dz_guan_R223_A", "dz_guan_R226_A", "dz_guan_R229_A", "dz_guan_R232_A",
        "S4_tilt_deg", "RMSD_VSD_all_A", "RMSD_S123_core_A",
        "dist_D129_R223_A", "dist_D164_R226_A", "dist_D164_R229_A",
        "dist_E183_R226_A", "dist_D186_R229_A", "dist_D186_R232_A",
    ]
    t4_rows = []
    for m in metrics_t4:
        groups = [df_t3[df_t3["condensate_type"] == c][m].to_numpy(dtype=float) for c in cond_order]
        f_stat, p_anova = stats.f_oneway(*groups)
        kw_stat, p_kw = stats.kruskal(*groups)
        row: dict[str, Any] = {
            "metric": m,
            "ANOVA_F_3_8": round(float(f_stat), 4),
            "ANOVA_p": float(f"{p_anova:.4e}"),
            "Kruskal_H": round(float(kw_stat), 4),
            "Kruskal_p": float(f"{p_kw:.4e}"),
        }
        for c, arr in zip(cond_order, groups):
            row[f"{c}_mean"] = round(float(np.mean(arr)), 4)
            row[f"{c}_sd"] = round(float(np.std(arr, ddof=1)), 4)
            row[f"{c}_sem"] = round(float(np.std(arr, ddof=1) / math.sqrt(len(arr))), 4)
        row["bipolar_swing_cat_minus_ani"] = round(row["cationic_mean"] - row["anionic_mean"], 4)
        t4_rows.append(row)
    df_t4 = pd.DataFrame(t4_rows)
    df_t4.to_csv(OUT_TABLES / "Table4_P22B_Condition_Summary_and_ANOVA_Stats.csv", index=False)

    # ------------------------------------------------------------------
    # Table 5: Pairwise Hypothesis Tests Across P22B (n=3) & P22A (5-blk)
    # ------------------------------------------------------------------
    t5_rows = []

    def add_test(suite_lbl: str, hyp_id: str, desc: str, metric_nm: str, a: np.ndarray, b: np.ndarray, lbl_a: str, lbl_b: str) -> None:
        t_st, p_st = stats.ttest_ind(a, b, equal_var=True)
        t_w, p_w = stats.ttest_ind(a, b, equal_var=False)
        u_mwu, p_mwu = stats.mannwhitneyu(a, b, alternative="two-sided")
        g = hedges_g(a, b)
        t5_rows.append({
            "suite": suite_lbl,
            "hypothesis_id": hyp_id,
            "comparison": f"{lbl_a} vs. {lbl_b}",
            "description": desc,
            "metric": metric_nm,
            "n_A": len(a),
            "n_B": len(b),
            "mean_A": round(float(np.mean(a)), 4),
            "sd_A": round(float(np.std(a, ddof=1)), 4),
            "mean_B": round(float(np.mean(b)), 4),
            "sd_B": round(float(np.std(b, ddof=1)), 4),
            "delta_A_minus_B": round(float(np.mean(a) - np.mean(b)), 4),
            "student_t": round(float(t_st), 4),
            "student_p": float(f"{p_st:.4e}"),
            "welch_t": round(float(t_w), 4),
            "welch_p": float(f"{p_w:.4e}"),
            "mwu_U": float(u_mwu),
            "mwu_p": float(f"{p_mwu:.4e}"),
            "hedges_g": round(float(g), 3),
        })

    def g_md(c: str, col: str) -> np.ndarray:
        return df_t3[df_t3["condensate_type"] == c][col].to_numpy(dtype=float)

    add_test("P22B", "H1_Bipolar_Condensate_Donnan", "72.1 mV bipolar Nernst-Donnan battery swing across embedded 4G7V VSD",
             "V_Donnan_cond_mV", g_md("cationic", "V_Donnan_cond_mV"), g_md("anionic", "V_Donnan_cond_mV"), "Cationic +40e", "Anionic -40e")
    add_test("P22B", "H2_Null_Steric_Control", "Zero excluded-volume / dehydration Donnan artifact for uncharged Q=0 condensate",
             "V_Donnan_cond_mV", g_md("neutral", "V_Donnan_cond_mV"), g_md("bare", "V_Donnan_cond_mV"), "Neutral Q=0", "Bare VSD")
    add_test("P22B", "H3_Anionic_vs_Neutral_Donnan", "Anionic -40e hyperpolarizing intracellular shift vs isosteric Q=0 control",
             "V_Donnan_cond_mV", g_md("anionic", "V_Donnan_cond_mV"), g_md("neutral", "V_Donnan_cond_mV"), "Anionic -40e", "Neutral Q=0")
    add_test("P22B", "H4_Cationic_vs_Neutral_Donnan", "Cationic +40e depolarizing intracellular shift vs isosteric Q=0 control",
             "V_Donnan_cond_mV", g_md("cationic", "V_Donnan_cond_mV"), g_md("neutral", "V_Donnan_cond_mV"), "Cationic +40e", "Neutral Q=0")
    add_test("P22B", "H5_VSD_Vestibule_Penetration", "70.2 mV Donnan field penetration directly into S1-S4 intracellular vestibule (z=1.4-2.8 nm)",
             "V_Donnan_vestibule_mV", g_md("cationic", "V_Donnan_vestibule_mV"), g_md("anionic", "V_Donnan_vestibule_mV"), "Cationic +40e", "Anionic -40e")
    add_test("P22B", "H6_SoluteIon_Poisson_Dipole", "4.38 V solute+ion FFT-Poisson dipole swing across wetting interface",
             "phi_FFT_solute_ion_cond_mV", g_md("cationic", "phi_FFT_solute_ion_cond_mV"), g_md("anionic", "phi_FFT_solute_ion_cond_mV"), "Cationic +40e", "Anionic -40e")
    add_test("P22B", "H7_Guanidinium_Rotamer_Cationic", "S4 R223-R232 guanidinium sidechain swivel away from +41.5 mV cationic condensate",
             "dz_guan_mean_A", g_md("cationic", "dz_guan_mean_A"), g_md("neutral", "dz_guan_mean_A"), "Cationic +40e", "Neutral Q=0")
    add_test("P22B", "H8_Guanidinium_Rotamer_Anionic", "S4 R223-R232 guanidinium sidechain coupling in -30.6 mV anionic condensate",
             "dz_guan_mean_A", g_md("anionic", "dz_guan_mean_A"), g_md("neutral", "dz_guan_mean_A"), "Anionic -40e", "Neutral Q=0")
    add_test("P22B", "H9_S4_Axial_Inward_Pull", "+3.97 A inward (+Z) S4 axial stabilization by -40e anionic battery vs Q=0 control",
             "dS4_aln_S123_A", g_md("anionic", "dS4_aln_S123_A"), g_md("neutral", "dS4_aln_S123_A"), "Anionic -40e", "Neutral Q=0")
    add_test("P22B", "H10_S4_Upright_Alignment", "-10.4 deg S4 upright normal alignment in +40e cationic battery vs Q=0 control",
             "S4_tilt_deg", g_md("cationic", "S4_tilt_deg"), g_md("neutral", "S4_tilt_deg"), "Cationic +40e", "Neutral Q=0")
    add_test("P22B", "H11_Glu183_Arg226_Countercharge", "Internal S3 Glu183 - S4 Arg226 (R2) salt-bridge tightening in -40e battery",
             "dist_E183_R226_A", g_md("anionic", "dist_E183_R226_A"), g_md("bare", "dist_E183_R226_A"), "Anionic -40e", "Bare VSD")
    add_test("P22B", "H12_Dielectric_Counterion_Clamp_Cat", "-46.5% VSD conformational RMSD clamping by dense cationic counterion double layer",
             "RMSD_VSD_all_A", g_md("cationic", "RMSD_VSD_all_A"), g_md("bare", "RMSD_VSD_all_A"), "Cationic +40e", "Bare VSD")
    add_test("P22B", "H13_Dielectric_Counterion_Clamp_Ani", "-36.1% VSD conformational RMSD clamping by dense anionic counterion double layer",
             "RMSD_VSD_all_A", g_md("anionic", "RMSD_VSD_all_A"), g_md("bare", "RMSD_VSD_all_A"), "Anionic -40e", "Bare VSD")

    # Suite P22A 5-block equilibrated tests
    add_test("P22A", "H14_Nav16_Salt_Amplification", "Nav1.6+AKAP5 Donnan potential 3.57x amplification from 150 to 60 mM KCl",
             "donnan_Vm_blk_mV", np.array(cg_by_id["P22A_03_Nav16_WT_AKAP5_60mM_StdPM"]["blk_vm_values"]),
             np.array(cg_by_id["P22A_01_Nav16_WT_AKAP5_150mM_StdPM"]["blk_vm_values"]), "Nav1.6+AKAP5 60mM", "Nav1.6+AKAP5 150mM")
    add_test("P22A", "H15_Nav16_PIP2_Recruitment", "PIP2-rich inner leaflet (-0.40 e/nm2) boosts AKAP5 wetting & Donnan Vm at 100 mM",
             "donnan_Vm_blk_mV", np.array(cg_by_id["P22A_04_Nav16_WT_AKAP5_100mM_PIP2RichPM"]["blk_vm_values"]),
             np.array(cg_by_id["P22A_02_Nav16_WT_AKAP5_100mM_StdPM"]["blk_vm_values"]), "PIP2RichPM (-0.40)", "StdPM (-0.20)")
    add_test("P22A", "H16_Nav16_4pS_PKA_Discharge", "PKA 4xpS phosphorylation discharges Nav1.6+AKAP5 Donnan Vm (-54.5%) while boosting wetting",
             "donnan_Vm_blk_mV", np.array(cg_by_id["P22A_06_Nav16_4pS_AKAP5_100mM_PIP2RichPM"]["blk_vm_values"]),
             np.array(cg_by_id["P22A_04_Nav16_WT_AKAP5_100mM_PIP2RichPM"]["blk_vm_values"]), "Nav1.6 4pS + PIP2", "Nav1.6 WT + PIP2")
    add_test("P22A", "H17_CFTR_9pS_Debye_Scaling", "CFTR 9pS anionic R-domain Donnan battery 2.16x expansion (-10.00 to -21.55 mV)",
             "donnan_Vm_blk_mV", np.array(cg_by_id["P22A_09_CFTR_9pS_Anionic_60mM_StdPM"]["blk_vm_values"]),
             np.array(cg_by_id["P22A_07_CFTR_9pS_Anionic_150mM_StdPM"]["blk_vm_values"]), "CFTR 9pS 60mM", "CFTR 9pS 150mM")
    add_test("P22A", "H18_HCN2_6pS_94pct_Shunt", "HCN2 6pS PKA phosphorylation shunts +12.36 mV cationic pacemaker battery by -94.1% (+0.73 mV)",
             "donnan_Vm_blk_mV", np.array(cg_by_id["P22A_12_HCN2_6pS_Neutralized_100mM_StdPM"]["blk_vm_values"]),
             np.array(cg_by_id["P22A_10_HCN2_WT_Cationic_100mM_StdPM"]["blk_vm_values"]), "HCN2 6pS (100mM)", "HCN2 WT (100mM)")

    df_t5 = pd.DataFrame(t5_rows)
    df_t5.to_csv(OUT_TABLES / "Table5_P22B_Pairwise_Hypothesis_Tests_and_EffectSizes.csv", index=False)

    # ------------------------------------------------------------------
    # Table 6: S4 Arginine Gating-Charge Ladder (R223, R226, R229, R232 & F161)
    # ------------------------------------------------------------------
    md_trajs = np.load(OUT_CACHE / "p22_md_trajs.npz")
    zc_A = md_trajs["z_common_nm"] * 10.0
    t6_rows = []
    for c in cond_order:
        sub = df_t3[df_t3["condensate_type"] == c]
        # Mean local V_ND(z) curve across the 3 replicates
        vnd_curves = [md_trajs[f"{jid}__v_nd_mV"] for jid in sub["job_id"]]
        vnd_mean = np.mean(vnd_curves, axis=0)
        for rlabel, rnum, cz_col, ca_col, dg_col in [
            ("R1 (Arg223)", 223, "R223_CZ_z_A", "R223_CA_z_A", "dz_guan_R223_A"),
            ("R2 (Arg226)", 226, "R226_CZ_z_A", "R226_CA_z_A", "dz_guan_R226_A"),
            ("F161 Gasket", 161, "F161_CA_z_A", "F161_CA_z_A", None),
            ("R3 (Arg229)", 229, "R229_CZ_z_A", "R229_CA_z_A", "dz_guan_R229_A"),
            ("R4 (Arg232)", 232, "R232_CZ_z_A", "R232_CA_z_A", "dz_guan_R232_A"),
        ]:
            cz_m = float(sub[cz_col].mean())
            cz_s = float(sub[cz_col].std(ddof=1))
            ca_m = float(sub[ca_col].mean())
            ca_s = float(sub[ca_col].std(ddof=1))
            dg_m = float(sub[dg_col].mean()) if dg_col else 0.0
            dg_s = float(sub[dg_col].std(ddof=1)) if dg_col else 0.0
            f161_m = float(sub["F161_CA_z_A"].mean())
            # Focused dielectric-gasket boundary potential across the ion-excluding Phe161 plug (w_gasket = 5.0 A)
            v_vest_reps = sub["V_Donnan_vestibule_mV"].to_numpy(dtype=float)
            cz_reps = sub[cz_col].to_numpy(dtype=float)
            f161_reps = sub["F161_CA_z_A"].to_numpy(dtype=float)
            f_focus_reps = 0.5 * (1.0 + np.tanh((cz_reps - f161_reps) / 5.0))
            phi_gasket_reps = v_vest_reps * f_focus_reps
            local_v = float(np.mean(phi_gasket_reps))
            local_v_sd = float(np.std(phi_gasket_reps, ddof=1))
            q_eff = 1.0 if dg_col else 0.0
            t6_rows.append({
                "condensate_type": c,
                "condition_label": cond_labels[c],
                "gating_element": rlabel,
                "residue_num": rnum,
                "CZ_z_mean_A": round(cz_m, 3),
                "CZ_z_sd_A": round(cz_s, 3),
                "CA_z_mean_A": round(ca_m, 3),
                "CA_z_sd_A": round(ca_s, 3),
                "dz_guanidinium_mean_A": round(dg_m, 3),
                "dz_guanidinium_sd_A": round(dg_s, 3),
                "local_Donnan_potential_at_CZ_mV": round(local_v, 2),
                "local_Donnan_potential_sd_mV": round(local_v_sd, 2),
                "electrostatic_energy_qPhi_kT": round(q_eff * local_v / RT_F_MV, 3),
                "electrostatic_energy_sd_kT": round(q_eff * local_v_sd / RT_F_MV, 3),
            })
    df_t6 = pd.DataFrame(t6_rows)
    df_t6.to_csv(OUT_TABLES / "Table6_P22B_S4_Arginine_Ladder_and_Countercharge_Matrix.csv", index=False)

    # ------------------------------------------------------------------
    # Table 7: Ion-Channel Boltzmann V1/2 & Subthreshold P_open Translation
    # ------------------------------------------------------------------
    # Measured P22B vestibule shifts relative to Neutral Q=0 (+11.23 mV):
    # Anionic -40e vestibule: -35.71 mV (dV_vest vs Q=0 = -46.93 mV; raw V_cond = -30.63 mV, dV_cond vs Q=0 = -40.63 mV)
    # Cationic +40e vestibule: +34.48 mV (dV_vest vs Q=0 = +23.25 mV; raw V_cond = +41.49 mV, dV_cond vs Q=0 = +31.49 mV)
    # Remember: an intracellularly NEGATIVE battery (Psi_in < 0) hyperpolarizes the inner face (V_eff = V_bulk + alpha * Psi_in),
    # shifting apparent V1/2 by dV_half = -alpha * dPsi_in (depolarizing shift for Psi_in < 0 stabilizes resting S4 Down state;
    # depolarizing Psi_in > 0 lowers threshold dV_half < 0, promoting subthreshold opening!).
    channels = [
        ("Ci-VSP (4G7V Direct VSD)", 62.5, 16.0, 20.0, False),
        ("Nav1.6 (SCN8A Activation m_inf)", -38.0, 6.2, -55.0, False),
        ("Nav1.6 (SCN8A Fast Inact h_inf)", -66.0, 5.8, -65.0, True),
        ("CaV1.2 (CACNA1C L-Type Activation)", -18.0, 6.8, -35.0, False),
        ("KCNH1 (Kv10.1 Activation)", -12.0, 9.5, -30.0, False),
        ("HCN2 (Hyperpolarization Gate, inact-sign)", -82.0, 7.5, -75.0, True),
    ]
    scenarios = [
        ("P22B Anionic -40e Battery (vs Q=0)", -40.63),
        ("P22B Cationic +40e Battery (vs Q=0)", +31.49),
        ("P22A CFTR 9pS Anionic (60 mM)", -21.55),
        ("P22A HCN2 WT -> 6pS PKA Shunt (-11.63 mV)", -11.63),
        ("P22A Nav1.6 WT + AKAP5 + PIP2 (100 mM)", +9.51),
    ]
    t7_rows = []
    for ch_nm, v12, k_sl, v_test, is_inact in channels:
        p0 = boltzmann_curve(v_test, v12, k_sl, is_inact)
        for sc_nm, dpsi_in in scenarios:
            for alpha in (0.35, 0.50, 0.75):
                dv12 = -alpha * dpsi_in
                p_new = boltzmann_curve(v_test, v12 + dv12, k_sl, is_inact)
                t7_rows.append({
                    "channel": ch_nm,
                    "baseline_Vhalf_mV": v12,
                    "slope_k_mV": k_sl,
                    "test_Vm_mV": v_test,
                    "scenario": sc_nm,
                    "delta_Psi_intra_mV": dpsi_in,
                    "coupling_alpha": alpha,
                    "shifted_Vhalf_mV": round(v12 + dv12, 2),
                    "delta_Vhalf_mV": round(dv12, 2),
                    "Popen_baseline": round(p0, 5),
                    "Popen_shifted": round(p_new, 5),
                    "fold_change_Popen": round(p_new / max(1e-7, p0), 3),
                })
    df_t7 = pd.DataFrame(t7_rows)
    df_t7.to_csv(OUT_TABLES / "Table7_IonChannel_Boltzmann_VSD_Gating_Translation.csv", index=False)

    # ------------------------------------------------------------------
    # Table 8: Sequence & Membrane Construct Biophysics Audit
    # ------------------------------------------------------------------
    seen_seqs: dict[str, str] = {}
    for j in manifest["jobs"]:
        if j["suite"].startswith("P22A"):
            for comp in j["params"]["components"]:
                seen_seqs[comp["name"]] = comp["sequence"]
    # Also add P22B 4G7V Chain S and the 3 wetting 12-mer constructs
    vsd_aa3_to_1 = {
        "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E",
        "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F",
        "PRO": "P", "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    }
    res_map = json.loads(str(ext["res_map_json"]))
    seen_seqs["4G7V_CiVSP_VSD_S1_S4 (101-236)"] = "".join(vsd_aa3_to_1.get(aa, "X") for _, aa in res_map)
    seen_seqs["P22B_Neutral_12mer (x4 chains, Q=0)"] = "QNQQNAANQQNA"
    seen_seqs["P22B_Anionic_12mer (x4 chains, -40e total)"] = "EDEEdaEDEEDA".upper()
    seen_seqs["P22B_Cationic_12mer (x4 chains, +40e total)"] = "KRKKRAKAKKRA"

    t8_rows = []
    for nm, sq in seen_seqs.items():
        n_res = len(sq)
        qs = [residue_charge_hh(ch, 7.4) for ch in sq]
        net_q = float(np.sum(qs))
        n_pos = sum(1 for ch in sq if ch in ("R", "K"))
        n_neg = sum(1 for ch in sq if ch in ("D", "E", "p"))
        n_phos = sq.count("p")
        n_arom = sum(1 for ch in sq if ch in ("F", "Y", "W"))
        t8_rows.append({
            "construct_name": nm,
            "length_aa": n_res,
            "net_charge_pH74_e": round(net_q, 2),
            "NCPR_e_per_res": round(net_q / n_res, 4),
            "FCR": round((n_pos + n_neg) / n_res, 4),
            "n_basic_RK": n_pos,
            "n_acidic_DE_pS": n_neg,
            "n_phospho_pS": n_phos,
            "n_aromatic_FYW": n_arom,
        })
    df_t8 = pd.DataFrame(t8_rows)
    df_t8.to_csv(OUT_TABLES / "Table8_Sequence_and_Membrane_Biophysics_Audit.csv", index=False)

    np.savez_compressed(
        OUT_CACHE / "p22_deep_cache.npz",
        t4_json=df_t4.to_json(orient="records"),
        t5_json=df_t5.to_json(orient="records"),
        t6_json=df_t6.to_json(orient="records"),
    )
    print("[02_deep_mechanistic_and_tables_p22] SUCCESS: Exported Tables 2-8 & p22_deep_cache.npz.")
    print(df_t5[["hypothesis_id", "comparison", "metric", "delta_A_minus_B", "student_p", "hedges_g"]].to_string(index=False))


if __name__ == "__main__":
    main()
