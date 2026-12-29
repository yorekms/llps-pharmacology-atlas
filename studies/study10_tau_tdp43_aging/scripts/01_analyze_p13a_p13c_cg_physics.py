#!/usr/bin/env python3
"""
Sim_P13 CPU-Only Analysis Script 01:
Complete CALVADOS-2 Coarse-Grained Condensate Physics, Bidirectional Hysteresis,
Sequence-Property Analysis, and c-Mod Drug Partitioning Audit (Suites P13A & P13C).
100% CPU-ONLY (CUDA_VISIBLE_DEVICES="").
"""
from __future__ import annotations

import json
import math
import os
from pathlib import Path
from typing import Any

os.environ["CUDA_VISIBLE_DEVICES"] = ""

import numpy as np
import pandas as pd
from scipy import optimize, stats

ROOT = Path(r"Z:\Matt\Sim_P13_Tau_TDP43_Aging_and_cMod_Rescue")
OUT_ROOT = ROOT / "01_COMPLETE_ANALYSIS_AND_FIGURES"
TAB_DIR = OUT_ROOT / "03_Master_Tables_and_Statistics"
CACHE_DIR = TAB_DIR / "cached_arrays"
TAB_DIR.mkdir(parents=True, exist_ok=True)
CACHE_DIR.mkdir(parents=True, exist_ok=True)

MANIFEST_PATH = ROOT / "p13_manifest.json"
RESULTS_DIR = ROOT / "results"

# Exact CALVADOS-2 residue table from run_p13_tau_tdp43_campaign.py
CALVADOS2_AA: dict[str, tuple[float, float, float, float | None]] = {
    "A": (0.504, 0.337, 71.08, None),
    "R": (0.656, 0.730, 156.19, None),
    "N": (0.568, 0.371, 114.10, None),
    "D": (0.558, 0.092, 115.09, None),
    "C": (0.548, 0.562, 103.14, None),
    "Q": (0.602, 0.393, 128.13, None),
    "E": (0.592, 0.071, 129.12, None),
    "G": (0.450, 0.706, 57.05, None),
    "H": (0.608, 0.409, 137.14, None),
    "I": (0.618, 0.513, 113.16, None),
    "L": (0.618, 0.555, 113.16, None),
    "K": (0.636, 0.138, 128.17, None),
    "M": (0.618, 0.517, 131.20, None),
    "F": (0.636, 0.891, 147.18, None),
    "P": (0.556, 0.347, 97.12, None),
    "S": (0.518, 0.447, 87.08, None),
    "T": (0.562, 0.267, 101.11, None),
    "W": (0.678, 0.993, 186.21, None),
    "Y": (0.646, 0.951, 163.18, None),
    "V": (0.586, 0.293, 99.13, None),
    "p": (0.560, 0.200, 167.08, None),
    "u": (0.590, 0.250, 306.20, -1.0),
    "e": (0.595, 0.840, 152.8, 0.0),
    "m": (0.590, 0.800, 142.2, +0.5),
    "r": (0.585, 0.780, 117.1, -0.5),
    "f": (0.575, 0.730, 125.1, -0.5),
    "v": (0.615, 0.860, 139.6, -0.25),
}

R_KJ = 8.314462618e-3  # kJ / (mol K)
KCAL_PER_KJ = 1.0 / 4.184


def residue_charge_hh(aa: str, ph: float) -> float:
    entry = CALVADOS2_AA.get(aa)
    if entry is not None and entry[3] is not None:
        return float(entry[3])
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


def compute_physical_k_dh(temp_k: float, ionic_m: float) -> tuple[float, float, float, float, float]:
    eps_r = 5321.0 / temp_k + 233.76 - 0.9297 * temp_k + 0.001417 * temp_k**2 - 8.292e-7 * temp_k**3
    bjerrum = 1.602176634e-19**2 / (4.0 * math.pi * 8.8541878128e-12 * eps_r * 1.380649e-23 * temp_k) * 1e9
    k_dh = math.sqrt(8.0 * math.pi * bjerrum * ionic_m * 6.02214076e23 * 1e-24)
    felec = 138.935458 / eps_r
    return k_dh, felec, 1.0 / k_dh, eps_r, bjerrum


def seq_properties(seq: str, ph: float = 7.2) -> dict[str, float]:
    is_rna = all(ch == "u" for ch in seq)
    is_prot = (len(seq) >= 10) and (not is_rna)
    qs = []
    lams = []
    masses = []
    for i, aa in enumerate(seq):
        _, lam, m, _ = CALVADOS2_AA.get(aa, CALVADOS2_AA["S"])
        q = residue_charge_hh(aa, ph)
        if is_prot and i == 0:
            q += 0.5
        if is_prot and i == len(seq) - 1:
            q -= 0.5
        qs.append(q)
        lams.append(lam)
        masses.append(m)
    n = len(seq)
    q_net = float(np.sum(qs))
    n_pos = sum(1 for q in qs if q > 0.25)
    n_neg = sum(1 for q in qs if q < -0.25)
    n_aro = sum(1 for ch in seq if ch in ("W", "Y", "F"))
    n_pho = sum(1 for ch in seq if ch == "p")
    return {
        "length": n,
        "mw_kda": float(np.sum(masses)) / 1000.0,
        "q_net_e": q_net,
        "ncpr": q_net / n,
        "fcr": (n_pos + n_neg) / n,
        "n_aro": n_aro,
        "f_aro": n_aro / n,
        "n_phospho": n_pho,
        "mean_lambda": float(np.mean(lams)),
    }


def fit_tanh_slab(z_nm: np.ndarray, rho: np.ndarray, axis_len: float) -> tuple[float, float, float, float, float]:
    """Fit symmetric slab profile rho(z) = 0.5*(cd+cl) - 0.5*(cd-cl)*tanh((|z-z0|-w/2)/d)."""
    z0 = 0.5 * axis_len
    r_dist = np.abs(z_nm - z0)
    c_hi = float(np.max(rho))
    c_lo = float(np.min(rho))
    if c_hi - c_lo < 2.0:
        return math.nan, math.nan, math.nan, math.nan, math.nan

    def model(x: np.ndarray, cd: float, cl: float, half_w: float, width_d: float) -> np.ndarray:
        return 0.5 * (cd + cl) - 0.5 * (cd - cl) * np.tanh((x - half_w) / width_d)

    try:
        popt, _ = optimize.curve_fit(
            model,
            r_dist,
            rho,
            p0=[c_hi, max(0.01, c_lo), 0.18 * axis_len, 2.5],
            bounds=([0.0, 0.0, 2.0, 0.3], [c_hi * 2.0 + 10.0, c_hi, 0.45 * axis_len, 25.0]),
            maxfev=10000,
        )
        pred = model(r_dist, *popt)
        ss_res = float(np.sum((rho - pred) ** 2))
        ss_tot = float(np.sum((rho - np.mean(rho)) ** 2))
        r2 = 1.0 - ss_res / max(1e-12, ss_tot)
        cd, cl, half_w, width_d = popt
        return float(cd), float(cl), float(2.0 * half_w), float(width_d), float(r2)
    except Exception:
        return math.nan, math.nan, math.nan, math.nan, math.nan


def block_bootstrap_ci(
    blocks_dense: np.ndarray,
    blocks_dil: np.ndarray,
    blocks_f40: np.ndarray,
    n_boot: int = 5000,
    seed: int = 2026,
) -> dict[str, float]:
    """Block bootstrap (resampling the 5 independent equilibrium blocks) for ratio-of-means Kp, dG, c_dense, f_core40."""
    rng = np.random.default_rng(seed)
    nb = len(blocks_dense)
    idx = rng.integers(0, nb, size=(n_boot, nb))
    b_cd = np.mean(blocks_dense[idx], axis=1)
    b_cl = np.mean(blocks_dil[idx], axis=1)
    b_f40 = np.mean(blocks_f40[idx], axis=1)
    b_kp = b_cd / np.maximum(1e-6, b_cl)
    b_dg = -R_KJ * 310.15 * np.log(np.maximum(1e-6, b_kp))
    return {
        "kp_boot_lo": float(np.percentile(b_kp, 2.5)),
        "kp_boot_hi": float(np.percentile(b_kp, 97.5)),
        "dg_boot_lo": float(np.percentile(b_dg, 2.5)),
        "dg_boot_hi": float(np.percentile(b_dg, 97.5)),
        "cd_boot_lo": float(np.percentile(b_cd, 2.5)),
        "cd_boot_hi": float(np.percentile(b_cd, 97.5)),
        "f40_boot_lo": float(np.percentile(b_f40, 2.5)),
        "f40_boot_hi": float(np.percentile(b_f40, 97.5)),
    }


def hedges_g(a: np.ndarray, b: np.ndarray) -> float:
    na, nb = len(a), len(b)
    if na < 2 or nb < 2:
        return math.nan
    va, vb = float(np.var(a, ddof=1)), float(np.var(b, ddof=1))
    sp = math.sqrt(((na - 1) * va + (nb - 1) * vb) / (na + nb - 2))
    if sp < 1e-12:
        return math.nan
    d = (float(np.mean(a)) - float(np.mean(b))) / sp
    j = 1.0 - 3.0 / (4.0 * (na + nb - 2) - 1.0)
    return d * j


def main() -> None:
    manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    k_dh, felec, lam_d, eps_r, bjerrum = compute_physical_k_dh(310.15, 0.15)
    print(f"=== Debye-Huckel Exact Calibration (310.15 K, 0.15 M) ===")
    print(f"  eps_r={eps_r:.4f}, l_B={bjerrum:.5f} nm, kappa={k_dh:.5f} nm^-1, lambda_D={lam_d:.5f} nm, felec={felec:.5f}")

    n_bins = 80
    core_sl = slice(int(n_bins * 0.38), int(n_bins * 0.62))  # 30:49 -> 19 bins (23.75%)
    dil_idx = np.r_[0 : int(n_bins * 0.18), int(n_bins * 0.82) : n_bins]  # 0:14, 65:80 -> 29 bins (36.25%)
    f40_sl = slice(int(n_bins * 0.30), int(n_bins * 0.70))  # 24:56 -> 32 bins (40.0%)

    p13a_rows = []
    p13c_rows = []
    master_cg_rows = []
    cached: dict[str, np.ndarray] = {}

    # Also build per-species block store for downstream comparisons
    block_store: dict[str, dict[str, np.ndarray]] = {}

    for job in manifest["jobs"]:
        if job["engine"] != "p13_calvados_tau_tdp43":
            continue
        jid = job["job_id"]
        suite = job["suite"]
        params = job["params"]
        jdir = RESULTS_DIR / jid
        res = json.loads((jdir / "result_summary.json").read_text(encoding="utf-8"))
        npz = np.load(jdir / "species_profiles.npz")
        axis_len = float(npz["axis_len_nm"])
        z_centers = (np.arange(n_bins) + 0.5) * (axis_len / n_bins)
        focal = params["focal_species"]
        temp_k = float(params["temperature_K"])
        ph = float(params["pH"])
        eps_scale = float(params["eps_scale"])
        init_geom = params["init_geometry"]

        # Total system electrostatic & mass inventory
        sys_q_total = 0.0
        comp_props = {}
        for comp in params["components"]:
            sp_p = seq_properties(comp["sequence"], ph=ph)
            sp_p["n_molecules"] = int(comp["n_molecules"])
            sp_p["total_q_e"] = sp_p["q_net_e"] * sp_p["n_molecules"]
            sys_q_total += sp_p["total_q_e"]
            comp_props[comp["name"]] = sp_p

        # Save z_centers
        cached[f"{jid}__z_nm"] = z_centers.astype(np.float32)

        for comp in params["components"]:
            nm = comp["name"]
            arr = np.asarray(npz[nm], dtype=np.float64)  # shape (100, 80)
            n_frames = arr.shape[0]
            # Time series metrics across all frames (0.3 ns/frame -> 0.3..30.0 ns)
            t_ns = (np.arange(1, n_frames + 1) * (params["save_every"] * 0.01 / 1000.0))  # dt=0.01 ps -> 30000*0.01/1000=0.3 ns
            cd_t = np.mean(arr[:, core_sl], axis=1)
            cl_t = np.mean(arr[:, dil_idx], axis=1)
            f40_t = np.sum(arr[:, f40_sl], axis=1) / np.maximum(1e-9, np.sum(arr, axis=1))
            kp_t = cd_t / np.maximum(0.02, cl_t)

            # Equilibrium second half [50:100] -> 15.3..30.0 ns
            eq = arr[n_frames // 2 :]
            mp = np.mean(eq, axis=0)
            blocks = np.array_split(eq, 5)
            b_profiles = np.array([np.mean(b, axis=0) for b in blocks])
            mp_sem = np.std(b_profiles, axis=0, ddof=1) / math.sqrt(5)

            b_cd = np.array([float(np.mean(b[:, core_sl])) for b in blocks])
            b_cl_raw = np.array([float(np.mean(b[:, dil_idx])) for b in blocks])
            b_f40 = np.array([float(np.sum(np.mean(b, axis=0)[f40_sl]) / max(1e-9, np.sum(np.mean(b, axis=0)))) for b in blocks])
            b_kp_runner = np.array([float(np.mean(b[:, core_sl])) / max(0.02, float(np.mean(b[:, dil_idx]))) for b in blocks])
            b_kp_unclip = np.array([float(np.mean(b[:, core_sl])) / max(1e-6, float(np.mean(b[:, dil_idx]))) for b in blocks])

            c_dense = float(np.mean(mp[core_sl]))
            c_dense_sem = float(np.std(b_cd, ddof=1) / math.sqrt(5))
            c_dil_raw = float(np.mean(mp[dil_idx]))
            c_dil_sem = float(np.std(b_cl_raw, ddof=1) / math.sqrt(5))
            f_core40 = float(np.sum(mp[f40_sl]) / max(1e-9, np.sum(mp)))
            f_core40_sem = float(np.std(b_f40, ddof=1) / math.sqrt(5))

            # Ratio-of-means Kp (exact unclipped, and runner clipped)
            kp_unclipped = c_dense / max(1e-6, c_dil_raw)
            kp_runner = c_dense / max(0.02, c_dil_raw)
            kp_runner_sem = float(np.std(b_kp_runner, ddof=1) / math.sqrt(5))
            # Delta-method SEM on ratio-of-means Kp = c_dense / c_dil_raw
            cov_cd_cl = float(np.cov(b_cd, b_cl_raw, ddof=1)[0, 1]) / 5.0
            var_cd = c_dense_sem**2
            var_cl = c_dil_sem**2
            kp_delta_sem = kp_unclipped * math.sqrt(
                max(0.0, var_cd / max(1e-12, c_dense**2) + var_cl / max(1e-12, c_dil_raw**2) - 2.0 * cov_cd_cl / max(1e-12, c_dense * c_dil_raw))
            )

            dg_kj = -R_KJ * temp_k * math.log(max(1e-6, kp_unclipped))
            dg_kcal = dg_kj * KCAL_PER_KJ
            dg_delta_sem_kj = R_KJ * temp_k * (kp_delta_sem / max(1e-6, kp_unclipped))

            boot = block_bootstrap_ci(b_cd, b_cl_raw, b_f40, n_boot=5000, seed=params["seed"])

            # Convergence check: Q3 (frames 50..74) vs Q4 (frames 75..99)
            q3 = arr[n_frames // 2 : (3 * n_frames) // 4]
            q4 = arr[(3 * n_frames) // 4 :]
            q3_cd = float(np.mean(q3[:, core_sl]))
            q4_cd = float(np.mean(q4[:, core_sl]))
            q3_f40 = float(np.sum(np.mean(q3, axis=0)[f40_sl]) / max(1e-9, np.sum(np.mean(q3, axis=0))))
            q4_f40 = float(np.sum(np.mean(q4, axis=0)[f40_sl]) / max(1e-9, np.sum(np.mean(q4, axis=0))))
            drift_cd_pct = 100.0 * (q4_cd - q3_cd) / max(1e-6, 0.5 * (q3_cd + q4_cd))

            # Tanh slab fit for macromolecule focal species
            fit_cd, fit_cl, slab_w_nm, iface_d_nm, tanh_r2 = fit_tanh_slab(z_centers, mp, axis_len)

            # Save cached arrays
            cached[f"{jid}__{nm}__profile_mean"] = mp.astype(np.float32)
            cached[f"{jid}__{nm}__profile_sem"] = mp_sem.astype(np.float32)
            cached[f"{jid}__{nm}__t_ns"] = t_ns.astype(np.float32)
            cached[f"{jid}__{nm}__cd_t"] = cd_t.astype(np.float32)
            cached[f"{jid}__{nm}__cl_t"] = cl_t.astype(np.float32)
            cached[f"{jid}__{nm}__f40_t"] = f40_t.astype(np.float32)
            cached[f"{jid}__{nm}__kp_t"] = kp_t.astype(np.float32)
            cached[f"{jid}__{nm}__blocks_cd"] = b_cd.astype(np.float64)
            cached[f"{jid}__{nm}__blocks_cl"] = b_cl_raw.astype(np.float64)
            cached[f"{jid}__{nm}__blocks_f40"] = b_f40.astype(np.float64)

            block_store[f"{jid}__{nm}"] = {
                "b_cd": b_cd,
                "b_cl": b_cl_raw,
                "b_f40": b_f40,
                "b_kp_unclip": b_kp_unclip,
            }

            sp_p = comp_props[nm]
            row = {
                "job_id": jid,
                "suite": suite,
                "title": job["title"],
                "species": nm,
                "is_focal": nm == focal,
                "init_geometry": init_geom,
                "eps_scale": eps_scale,
                "ionic_M": params["ionic_M"],
                "debye_length_nm": res["debye_length_nm"],
                "box_z_nm": axis_len,
                "n_molecules": sp_p["n_molecules"],
                "seq_len": sp_p["length"],
                "mw_kda": round(sp_p["mw_kda"], 3),
                "q_net_per_mol_e": round(sp_p["q_net_e"], 3),
                "total_species_q_e": round(sp_p["total_q_e"], 2),
                "total_system_q_e": round(sys_q_total, 2),
                "f_aro": round(sp_p["f_aro"], 4),
                "mean_lambda": round(sp_p["mean_lambda"], 4),
                "c_dense_mg_mL": round(c_dense, 3),
                "c_dense_SEM": round(c_dense_sem, 3),
                "c_dil_raw_mg_mL": round(c_dil_raw, 4),
                "c_dil_raw_SEM": round(c_dil_sem, 4),
                "Kp_ratio_of_means": round(kp_unclipped, 3),
                "Kp_runner": round(kp_runner, 3),
                "Kp_runner_SEM": round(kp_runner_sem, 3),
                "Kp_delta_SEM": round(kp_delta_sem, 3),
                "Kp_boot95_lo": round(boot["kp_boot_lo"], 3),
                "Kp_boot95_hi": round(boot["kp_boot_hi"], 3),
                "dG_transfer_kJ_mol": round(dg_kj, 3),
                "dG_transfer_SEM_kJ": round(dg_delta_sem_kj, 3),
                "dG_transfer_kcal_mol": round(dg_kcal, 3),
                "dG_boot95_lo_kJ": round(boot["dg_boot_lo"], 3),
                "dG_boot95_hi_kJ": round(boot["dg_boot_hi"], 3),
                "f_core40": round(f_core40, 4),
                "f_core40_SEM": round(f_core40_sem, 4),
                "f_core40_boot95_lo": round(boot["f40_boot_lo"], 4),
                "f_core40_boot95_hi": round(boot["f40_boot_hi"], 4),
                "peak_rho_mg_mL": round(float(np.max(mp)), 2),
                "slab_width_nm": round(slab_w_nm, 2) if math.isfinite(slab_w_nm) else math.nan,
                "iface_width_nm": round(iface_d_nm, 2) if math.isfinite(iface_d_nm) else math.nan,
                "tanh_fit_R2": round(tanh_r2, 4) if math.isfinite(tanh_r2) else math.nan,
                "q3_c_dense": round(q3_cd, 2),
                "q4_c_dense": round(q4_cd, 2),
                "q3_to_q4_cd_drift_pct": round(drift_cd_pct, 2),
                "q3_f_core40": round(q3_f40, 4),
                "q4_f_core40": round(q4_f40, 4),
                "elapsed_min": res["elapsed_min"],
                "worker_id": res["worker_id"],
            }
            master_cg_rows.append(row)
            if suite.startswith("P13A"):
                p13a_rows.append(row)
            else:
                p13c_rows.append(row)

    df_p13a = pd.DataFrame(p13a_rows)
    df_p13c = pd.DataFrame(p13c_rows)
    df_p13a.to_csv(TAB_DIR / "Table_S1_P13A_CALVADOS_Thermodynamics.csv", index=False)

    # =========================================================================
    # Table S2: P13A Bidirectional Hysteresis (9 slab vs dispersed pairs)
    # =========================================================================
    pairs = [
        ("Tau_K18_WT_RNA", "Tau Axis", "P13A_01_TauK18_WT_polyU_RNA_slab", "P13A_02_TauK18_WT_polyU_RNA_disp", "Tau_K18"),
        ("Tau_AT8_4pST_Self", "Tau Axis", "P13A_03_Tau151_378_AT8_4pST_SelfLLPS_slab", "P13A_04_Tau151_378_AT8_4pST_SelfLLPS_disp", "Tau_AT8"),
        ("Tau_K18_P301L_Aging", "Tau Axis", "P13A_05_TauK18_FTLD_P301L_Aging_slab", "P13A_06_TauK18_FTLD_P301L_Aging_disp", "Tau_K18"),
        ("Tau_K18_I277P_I308P", "Tau Axis", "P13A_07_TauK18_KillSwitch_I277P_I308P_slab", "P13A_08_TauK18_KillSwitch_I277P_I308P_disp", "Tau_K18"),
        ("TDP43_LCD_WT", "TDP-43 Axis", "P13A_09_TDP43_LCD_WT_150mM_slab", "P13A_10_TDP43_LCD_WT_150mM_disp", "TDP43_LCD"),
        ("TDP43_ALS_M337V", "TDP-43 Axis", "P13A_11_TDP43_LCD_ALS_M337V_slab", "P13A_12_TDP43_LCD_ALS_M337V_disp", "TDP43_LCD"),
        ("TDP43_ALS_A315T_Q331K", "TDP-43 Axis", "P13A_13_TDP43_LCD_ALS_A315T_Q331K_slab", "P13A_14_TDP43_LCD_ALS_A315T_Q331K_disp", "TDP43_LCD"),
        ("TDP43_CK1_pS409_pS410", "TDP-43 Axis", "P13A_15_TDP43_LCD_CK1_pS409_pS410_slab", "P13A_16_TDP43_LCD_CK1_pS409_pS410_disp", "TDP43_LCD"),
        ("TDP43_KillSwitch_6AroA", "TDP-43 Axis", "P13A_17_TDP43_LCD_KillSwitch_6AroA_slab", "P13A_18_TDP43_LCD_KillSwitch_6AroA_disp", "TDP43_LCD"),
    ]
    hyst_rows = []
    for cond, axis, j_slab, j_disp, sp in pairs:
        rs = df_p13a[(df_p13a["job_id"] == j_slab) & (df_p13a["species"] == sp)].iloc[0]
        rd = df_p13a[(df_p13a["job_id"] == j_disp) & (df_p13a["species"] == sp)].iloc[0]
        bs = block_store[f"{j_slab}__{sp}"]
        bd = block_store[f"{j_disp}__{sp}"]
        t_cd, p_cd = stats.ttest_ind(bs["b_cd"], bd["b_cd"], equal_var=False)
        t_f40, p_f40 = stats.ttest_ind(bs["b_f40"], bd["b_f40"], equal_var=False)
        u_f40, pu_f40 = stats.mannwhitneyu(bs["b_f40"], bd["b_f40"], alternative="two-sided")

        hyst_rows.append({
            "condition": cond,
            "axis": axis,
            "focal_species": sp,
            "eps_scale": rs["eps_scale"],
            "Kp_slab": rs["Kp_ratio_of_means"],
            "Kp_disp": rd["Kp_ratio_of_means"],
            "Kp_mean_bidir": round(0.5 * (rs["Kp_ratio_of_means"] + rd["Kp_ratio_of_means"]), 3),
            "c_dense_slab_mg_mL": rs["c_dense_mg_mL"],
            "c_dense_disp_mg_mL": rd["c_dense_mg_mL"],
            "c_dense_mean_bidir": round(0.5 * (rs["c_dense_mg_mL"] + rd["c_dense_mg_mL"]), 2),
            "delta_c_dense_slab_minus_disp": round(rs["c_dense_mg_mL"] - rd["c_dense_mg_mL"], 2),
            "c_dense_ratio_slab_over_disp": round(rs["c_dense_mg_mL"] / max(1e-6, rd["c_dense_mg_mL"]), 3),
            "f_core40_slab": rs["f_core40"],
            "f_core40_disp": rd["f_core40"],
            "f_core40_mean_bidir": round(0.5 * (rs["f_core40"] + rd["f_core40"]), 4),
            "delta_f_core40_slab_minus_disp": round(rs["f_core40"] - rd["f_core40"], 4),
            "dG_slab_kJ_mol": rs["dG_transfer_kJ_mol"],
            "dG_disp_kJ_mol": rd["dG_transfer_kJ_mol"],
            "ddG_hysteresis_kJ_mol": round(rs["dG_transfer_kJ_mol"] - rd["dG_transfer_kJ_mol"], 3),
            "welch_p_c_dense": round(float(p_cd), 5),
            "welch_p_f_core40": round(float(p_f40), 5),
            "mw_u_p_f_core40": round(float(pu_f40), 5),
            "hedges_g_c_dense": round(hedges_g(bs["b_cd"], bd["b_cd"]), 3),
            "convergence_grade": (
                "EXACT_CONVERGED" if abs(rs["f_core40"] - rd["f_core40"]) < 0.035 else
                ("MODEST_NUCLEATION_LAG" if abs(rs["f_core40"] - rd["f_core40"]) < 0.08 else "SLOW_NUCLEATION_HYSTERESIS")
            ),
        })
    df_hyst = pd.DataFrame(hyst_rows)
    df_hyst.to_csv(TAB_DIR / "Table_S2_P13A_Bidirectional_Hysteresis.csv", index=False)

    # =========================================================================
    # Table S2B: P13A Pairwise Mutant/PTM Contrasts vs WT (Pooled 10 blocks: 5 slab + 5 disp)
    # =========================================================================
    contrasts = [
        ("Tau: P301L Aging vs WT", "P13A_05_TauK18_FTLD_P301L_Aging_slab", "P13A_06_TauK18_FTLD_P301L_Aging_disp", "Tau_K18",
         "P13A_01_TauK18_WT_polyU_RNA_slab", "P13A_02_TauK18_WT_polyU_RNA_disp", "Tau_K18"),
        ("Tau: I277P/I308P vs WT", "P13A_07_TauK18_KillSwitch_I277P_I308P_slab", "P13A_08_TauK18_KillSwitch_I277P_I308P_disp", "Tau_K18",
         "P13A_01_TauK18_WT_polyU_RNA_slab", "P13A_02_TauK18_WT_polyU_RNA_disp", "Tau_K18"),
        ("Tau: P301L vs I277P/I308P", "P13A_05_TauK18_FTLD_P301L_Aging_slab", "P13A_06_TauK18_FTLD_P301L_Aging_disp", "Tau_K18",
         "P13A_07_TauK18_KillSwitch_I277P_I308P_slab", "P13A_08_TauK18_KillSwitch_I277P_I308P_disp", "Tau_K18"),
        ("Tau: AT8 4pST Self-LLPS vs WT+RNA", "P13A_03_Tau151_378_AT8_4pST_SelfLLPS_slab", "P13A_04_Tau151_378_AT8_4pST_SelfLLPS_disp", "Tau_AT8",
         "P13A_01_TauK18_WT_polyU_RNA_slab", "P13A_02_TauK18_WT_polyU_RNA_disp", "Tau_K18"),
        ("TDP-43: ALS M337V vs WT", "P13A_11_TDP43_LCD_ALS_M337V_slab", "P13A_12_TDP43_LCD_ALS_M337V_disp", "TDP43_LCD",
         "P13A_09_TDP43_LCD_WT_150mM_slab", "P13A_10_TDP43_LCD_WT_150mM_disp", "TDP43_LCD"),
        ("TDP-43: ALS A315T/Q331K vs WT", "P13A_13_TDP43_LCD_ALS_A315T_Q331K_slab", "P13A_14_TDP43_LCD_ALS_A315T_Q331K_disp", "TDP43_LCD",
         "P13A_09_TDP43_LCD_WT_150mM_slab", "P13A_10_TDP43_LCD_WT_150mM_disp", "TDP43_LCD"),
        ("TDP-43: ALS A315T/Q331K vs M337V", "P13A_13_TDP43_LCD_ALS_A315T_Q331K_slab", "P13A_14_TDP43_LCD_ALS_A315T_Q331K_disp", "TDP43_LCD",
         "P13A_11_TDP43_LCD_ALS_M337V_slab", "P13A_12_TDP43_LCD_ALS_M337V_disp", "TDP43_LCD"),
        ("TDP-43: CK1 pS409/pS410 vs WT", "P13A_15_TDP43_LCD_CK1_pS409_pS410_slab", "P13A_16_TDP43_LCD_CK1_pS409_pS410_disp", "TDP43_LCD",
         "P13A_09_TDP43_LCD_WT_150mM_slab", "P13A_10_TDP43_LCD_WT_150mM_disp", "TDP43_LCD"),
        ("TDP-43: CK1 pS409/pS410 vs A315T/Q331K", "P13A_15_TDP43_LCD_CK1_pS409_pS410_slab", "P13A_16_TDP43_LCD_CK1_pS409_pS410_disp", "TDP43_LCD",
         "P13A_13_TDP43_LCD_ALS_A315T_Q331K_slab", "P13A_14_TDP43_LCD_ALS_A315T_Q331K_disp", "TDP43_LCD"),
        ("TDP-43: 6AroA Kill-Switch vs WT", "P13A_17_TDP43_LCD_KillSwitch_6AroA_slab", "P13A_18_TDP43_LCD_KillSwitch_6AroA_disp", "TDP43_LCD",
         "P13A_09_TDP43_LCD_WT_150mM_slab", "P13A_10_TDP43_LCD_WT_150mM_disp", "TDP43_LCD"),
        ("TDP-43: 6AroA Kill-Switch vs M337V", "P13A_17_TDP43_LCD_KillSwitch_6AroA_slab", "P13A_18_TDP43_LCD_KillSwitch_6AroA_disp", "TDP43_LCD",
         "P13A_11_TDP43_LCD_ALS_M337V_slab", "P13A_12_TDP43_LCD_ALS_M337V_disp", "TDP43_LCD"),
    ]
    c_rows = []
    for label, a_s, a_d, sp_a, b_s, b_d, sp_b in contrasts:
        cd_a = np.concatenate([block_store[f"{a_s}__{sp_a}"]["b_cd"], block_store[f"{a_d}__{sp_a}"]["b_cd"]])
        cd_b = np.concatenate([block_store[f"{b_s}__{sp_b}"]["b_cd"], block_store[f"{b_d}__{sp_b}"]["b_cd"]])
        f40_a = np.concatenate([block_store[f"{a_s}__{sp_a}"]["b_f40"], block_store[f"{a_d}__{sp_a}"]["b_f40"]])
        f40_b = np.concatenate([block_store[f"{b_s}__{sp_b}"]["b_f40"], block_store[f"{b_d}__{sp_b}"]["b_f40"]])
        # Also slab-only Welch t-test (n=5 blocks vs 5 blocks)
        _, p_cd_slab = stats.ttest_ind(block_store[f"{a_s}__{sp_a}"]["b_cd"], block_store[f"{b_s}__{sp_b}"]["b_cd"], equal_var=False)
        _, p_cd_pool = stats.ttest_ind(cd_a, cd_b, equal_var=False)
        _, pu_cd_pool = stats.mannwhitneyu(cd_a, cd_b, alternative="two-sided")
        _, p_f40_pool = stats.ttest_ind(f40_a, f40_b, equal_var=False)
        _, pu_f40_pool = stats.mannwhitneyu(f40_a, f40_b, alternative="two-sided")
        c_rows.append({
            "contrast": label,
            "mean_cd_A": round(float(np.mean(cd_a)), 2),
            "mean_cd_B": round(float(np.mean(cd_b)), 2),
            "delta_cd_mg_mL": round(float(np.mean(cd_a) - np.mean(cd_b)), 2),
            "fold_cd": round(float(np.mean(cd_a) / max(1e-6, np.mean(cd_b))), 3),
            "hedges_g_cd": round(hedges_g(cd_a, cd_b), 3),
            "welch_p_cd_slab": round(float(p_cd_slab), 6),
            "welch_p_cd_pooled10": round(float(p_cd_pool), 6),
            "mwu_p_cd_pooled10": round(float(pu_cd_pool), 6),
            "mean_f40_A": round(float(np.mean(f40_a)), 4),
            "mean_f40_B": round(float(np.mean(f40_b)), 4),
            "delta_f40": round(float(np.mean(f40_a) - np.mean(f40_b)), 4),
            "hedges_g_f40": round(hedges_g(f40_a, f40_b), 3),
            "welch_p_f40_pooled10": round(float(p_f40_pool), 6),
            "mwu_p_f40_pooled10": round(float(pu_f40_pool), 6),
        })
    df_contrasts = pd.DataFrame(c_rows)
    df_contrasts.to_csv(TAB_DIR / "Table_S2B_P13A_Statistical_Contrasts.csv", index=False)

    # =========================================================================
    # Table S6: P13C c-Mod Drug Partitioning & Host Perturbation Audit
    # =========================================================================
    p13c_focal_rows = []
    # Reference host drug-free slabs
    ref_tau_prot = df_p13a[(df_p13a["job_id"] == "P13A_01_TauK18_WT_polyU_RNA_slab") & (df_p13a["species"] == "Tau_K18")].iloc[0]
    ref_tau_rna = df_p13a[(df_p13a["job_id"] == "P13A_01_TauK18_WT_polyU_RNA_slab") & (df_p13a["species"] == "polyU_RNA40")].iloc[0]
    ref_tdp = df_p13a[(df_p13a["job_id"] == "P13A_09_TDP43_LCD_WT_150mM_slab") & (df_p13a["species"] == "TDP43_LCD")].iloc[0]

    for job in manifest["jobs"]:
        if not job["suite"].startswith("P13C"):
            continue
        jid = job["job_id"]
        drug_sp = job["params"]["focal_species"]
        sub = df_p13c[df_p13c["job_id"] == jid]
        dr = sub[sub["species"] == drug_sp].iloc[0]
        is_tau = "TauRNA" in jid
        host_name = "Tau_K18 + polyU-RNA" if is_tau else "TDP-43 LCD"
        host_sp = "Tau_K18" if is_tau else "TDP43_LCD"
        hr = sub[sub["species"] == host_sp].iloc[0]
        ref_h = ref_tau_prot if is_tau else ref_tdp

        # One-sample test of drug f_core40 vs 0.40 (uniform distribution) and log(Kp) vs 0
        b_f40 = block_store[f"{jid}__{drug_sp}"]["b_f40"]
        b_logkp = np.log(np.maximum(1e-6, block_store[f"{jid}__{drug_sp}"]["b_kp_unclip"]))
        t_f40_u, p_f40_u = stats.ttest_1samp(b_f40, 0.40)
        t_lkp_u, p_lkp_u = stats.ttest_1samp(b_logkp, 0.0)

        # Host perturbation test vs drug-free slab
        b_h_cd = block_store[f"{jid}__{host_sp}"]["b_cd"]
        ref_jid = "P13A_01_TauK18_WT_polyU_RNA_slab" if is_tau else "P13A_09_TDP43_LCD_WT_150mM_slab"
        b_ref_cd = block_store[f"{ref_jid}__{host_sp}"]["b_cd"]
        _, p_host_pert = stats.ttest_ind(b_h_cd, b_ref_cd, equal_var=False)

        row_c = {
            "job_id": jid,
            "host_condensate": host_name,
            "host_net_charge_e": round(float(dr["total_system_q_e"] - dr["total_species_q_e"]), 1),
            "drug_name": drug_sp,
            "drug_charge_e": dr["q_net_per_mol_e"],
            "drug_mw_da": round(dr["mw_kda"] * 1000.0, 1),
            "drug_mean_lambda": dr["mean_lambda"],
            "Kp_drug": dr["Kp_ratio_of_means"],
            "Kp_drug_runner_SEM": dr["Kp_runner_SEM"],
            "Kp_drug_delta_SEM": dr["Kp_delta_SEM"],
            "Kp_boot95_lo": dr["Kp_boot95_lo"],
            "Kp_boot95_hi": dr["Kp_boot95_hi"],
            "dG_transfer_kJ_mol": dr["dG_transfer_kJ_mol"],
            "dG_transfer_SEM_kJ": dr["dG_transfer_SEM_kJ"],
            "dG_transfer_kcal_mol": dr["dG_transfer_kcal_mol"],
            "f_core40_drug": dr["f_core40"],
            "f_core40_drug_SEM": dr["f_core40_SEM"],
            "excess_f_core40_vs_0p40": round(dr["f_core40"] - 0.40, 4),
            "p_1samp_f40_vs_0p40": round(float(p_f40_u), 5),
            "p_1samp_logKp_vs_0": round(float(p_lkp_u), 5),
            "c_dense_drug_mg_mL": dr["c_dense_mg_mL"],
            "c_dil_drug_mg_mL": dr["c_dil_raw_mg_mL"],
            "host_Kp_with_drug": hr["Kp_ratio_of_means"],
            "host_Kp_drug_free": ref_h["Kp_ratio_of_means"],
            "host_c_dense_with_drug": hr["c_dense_mg_mL"],
            "host_c_dense_drug_free": ref_h["c_dense_mg_mL"],
            "host_c_dense_delta_pct": round(100.0 * (hr["c_dense_mg_mL"] - ref_h["c_dense_mg_mL"]) / ref_h["c_dense_mg_mL"], 2),
            "p_host_c_dense_perturbation": round(float(p_host_pert), 5),
            "rna_Kp_with_drug": (
                round(float(sub[sub["species"] == "polyU_RNA40"].iloc[0]["Kp_ratio_of_means"]), 3) if is_tau else math.nan
            ),
            "rna_c_dense_with_drug": (
                round(float(sub[sub["species"] == "polyU_RNA40"].iloc[0]["c_dense_mg_mL"]), 3) if is_tau else math.nan
            ),
        }
        p13c_focal_rows.append(row_c)

    df_p13c_out = pd.DataFrame(p13c_focal_rows)
    df_p13c_out.to_csv(TAB_DIR / "Table_S6_P13C_Drug_Partitioning_and_Host_Perturbation.csv", index=False)
    df_p13c.to_csv(TAB_DIR / "Table_S6B_P13C_All_Species_Profiles.csv", index=False)

    # Save cached arrays
    np.savez_compressed(CACHE_DIR / "p13_cg_profiles_and_kinetics.npz", **cached)

    # Print clear summary for verification
    print("\n=== P13A BIDIRECTIONAL SUMMARY ===")
    print(df_hyst[["condition", "eps_scale", "Kp_slab", "Kp_disp", "c_dense_slab_mg_mL", "c_dense_disp_mg_mL", "f_core40_slab", "f_core40_disp", "convergence_grade"]].to_string(index=False))

    print("\n=== P13A KEY CONTRASTS ===")
    print(df_contrasts[["contrast", "delta_cd_mg_mL", "fold_cd", "hedges_g_cd", "welch_p_cd_pooled10", "delta_f40", "welch_p_f40_pooled10"]].to_string(index=False))

    print("\n=== P13C c-MOD DRUG PARTITIONING ===")
    print(df_p13c_out[["host_condensate", "host_net_charge_e", "drug_name", "drug_charge_e", "Kp_drug", "Kp_drug_runner_SEM", "dG_transfer_kJ_mol", "f_core40_drug", "p_1samp_f40_vs_0p40", "host_c_dense_delta_pct"]].to_string(index=False))

    # Also check specific pairwise P13C drug comparisons (MB vs EGCG in Tau; Atorvastatin vs EGCG in TDP-43)
    print("\n=== P13C HEAD-TO-HEAD DRUG COMPARISONS ===")
    for lbl, j1, s1, j2, s2 in [
        ("Tau+RNA: MethyleneBlue(+1) vs EGCG(0)", "P13C_02_DrugPart_MethyleneBlue_Cation_in_TauRNA", "MethyleneBlue_Cation",
         "P13C_01_DrugPart_EGCG_Neutral_in_TauRNA", "EGCG_Polyphenol"),
        ("Tau+RNA: MethyleneBlue(+1) vs Cromolyn(-2)", "P13C_02_DrugPart_MethyleneBlue_Cation_in_TauRNA", "MethyleneBlue_Cation",
         "P13C_03_DrugPart_Cromolyn_Dianion_in_TauRNA", "Cromolyn_Dianion"),
        ("Tau+RNA: MethyleneBlue(+1) vs Diflunisal(-1)", "P13C_02_DrugPart_MethyleneBlue_Cation_in_TauRNA", "MethyleneBlue_Cation",
         "P13C_04_DrugPart_Diflunisal_Anion_in_TauRNA", "Diflunisal_Anion"),
        ("TDP-43: Atorvastatin(-1) vs EGCG(0)", "P13C_06_DrugPart_Atorvastatin_Anion_in_TDP43", "Atorvastatin_Anion",
         "P13C_05_DrugPart_EGCG_Neutral_in_TDP43", "EGCG_Polyphenol"),
    ]:
        f1, f2 = block_store[f"{j1}__{s1}"]["b_f40"], block_store[f"{j2}__{s2}"]["b_f40"]
        k1, k2 = np.log(block_store[f"{j1}__{s1}"]["b_kp_unclip"]), np.log(block_store[f"{j2}__{s2}"]["b_kp_unclip"])
        _, pf = stats.ttest_ind(f1, f2, equal_var=False)
        _, pk = stats.ttest_ind(k1, k2, equal_var=False)
        gf = hedges_g(f1, f2)
        gk = hedges_g(k1, k2)
        print(f"  {lbl:46s} | df40={np.mean(f1)-np.mean(f2):+.4f} (p={pf:.4f}, g={gf:.2f}) | dlogKp={np.mean(k1)-np.mean(k2):+.3f} (p={pk:.4f}, g={gk:.2f})")

    # Inspect the exact block breakdown of P13A_13 (why SEM was 1675.501)
    b13 = block_store["P13A_13_TDP43_LCD_ALS_A315T_Q331K_slab__TDP43_LCD"]
    print("\n=== DIAGNOSTIC AUDIT: P13A_13_TDP43_LCD_ALS_A315T_Q331K_slab 5-block breakdown ===")
    for i in range(5):
        print(f"  Block {i+1}: c_dense={b13['b_cd'][i]:.2f} mg/mL | c_dil_raw={b13['b_cl'][i]:.4f} mg/mL | Kp_runner={b13['b_cd'][i]/max(0.02, b13['b_cl'][i]):.2f} | f_core40={b13['b_f40'][i]:.4f}")


if __name__ == "__main__":
    main()
