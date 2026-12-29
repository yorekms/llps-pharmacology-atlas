#!/usr/bin/env python3
r"""CPU-Only Comprehensive Thermodynamic, Structural & Pharmacological Analysis for Sim_P10:
Human NLRP3 Inflammasome Phase-Separation Ignition, K+-Efflux FISNA-IDR Switching,
CAPS R262W/D305N, PKA pSer295 Braking, & MCC950/FDA c-Mod Partitioning (36/36 GPU Jobs).

STRICTLY CPU-ONLY: CUDA_VISIBLE_DEVICES="" enforced; zero OpenMM/PyTorch/CUDA imports.
Reads raw completed GPU artifacts from Z:\Matt\Sim_P10_NLRP3_Inflammasome_LLPS\
and writes processed metrics, cached arrays, and master tables to:
  Z:\Matt\Sim_P10_NLRP3_Inflammasome_Analysis\03_Master_Tables_and_Statistics\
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
from scipy import optimize, stats
from scipy.spatial.distance import cdist

SIM_ROOT = Path(r"Z:\Matt\Sim_P10_NLRP3_Inflammasome_LLPS")
OUT_ROOT = Path(r"Z:\Matt\Sim_P10_NLRP3_Inflammasome_Analysis")
TABLES_DIR = OUT_ROOT / "03_Master_Tables_and_Statistics"
CACHE_DIR = TABLES_DIR / "cached_arrays"

T_K = 310.15
RT_KCAL = 1.98720425864083e-3 * T_K  # 0.61633 kcal/mol at 310.15 K
RT_KJ = 8.314462618e-3 * T_K         # 2.57873 kJ/mol at 310.15 K

# Drug bead metadata from run_p10_nlrp3_campaign.py
DRUG_META: dict[str, dict[str, Any]] = {
    "Cromolyn_Dianion": {
        "short": "Cromolyn", "charge": -2.0, "n_beads": 4, "mw_da": 468.4,
        "lambda_bead": 0.780, "sigma_nm": 0.585, "class": "FDA Dianionic c-Mod (Mast-cell/NLRP3)",
    },
    "Atorvastatin_Anion": {
        "short": "Atorvastatin", "charge": -1.0, "n_beads": 4, "mw_da": 558.6,
        "lambda_bead": 0.860, "sigma_nm": 0.615, "class": "FDA Lipophilic Anionic Statin",
    },
    "Diflunisal_Anion": {
        "short": "Diflunisal", "charge": -1.0, "n_beads": 2, "mw_da": 250.2,
        "lambda_bead": 0.730, "sigma_nm": 0.575, "class": "FDA 2-Ring Anionic NSAID c-Mod",
    },
    "MCC950_Anion": {
        "short": "MCC950", "charge": -1.0, "n_beads": 3, "mw_da": 404.5,
        "lambda_bead": 0.760, "sigma_nm": 0.590, "class": "Clinical NLRP3 Sulfonylurea Inhibitor",
    },
    "Colchicine_Neutral": {
        "short": "Colchicine", "charge": 0.0, "n_beads": 3, "mw_da": 399.4,
        "lambda_bead": 0.640, "sigma_nm": 0.590, "class": "Clinical Neutral Gout Standard",
    },
    "HCQ_Cation_Ctrl": {
        "short": "Hydroxychloroquine", "charge": +1.0, "n_beads": 2, "mw_da": 335.9,
        "lambda_bead": 0.710, "sigma_nm": 0.595, "class": "Cationic CAD Negative Control",
    },
}


def residue_charge_hh(aa: str, ph: float = 7.2) -> float:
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


def debye_length_phys_nm(ionic_m: float, temp_k: float = 310.15) -> float:
    """Exact physical Debye screening length in nm (1 L = 1e24 nm^3)."""
    eps_r = 5321.0 / temp_k + 233.76 - 0.9297 * temp_k + 0.001417 * temp_k**2 - 8.292e-7 * temp_k**3
    bjerrum = 1.602176634e-19**2 / (4.0 * math.pi * 8.8541878128e-12 * eps_r * 1.380649e-23 * temp_k) * 1e9
    k_dh = math.sqrt(8.0 * math.pi * bjerrum * ionic_m * 6.02214076e23 * 1e-24)
    return 1.0 / k_dh


def debye_length_sim_nm(ionic_m: float, temp_k: float = 310.15) -> float:
    """Actual effective Debye length used by run_p10_nlrp3_campaign.py line 338 (extra /1000 factor -> sqrt(1000)x)."""
    return debye_length_phys_nm(ionic_m, temp_k) * math.sqrt(1000.0)


def compute_fwhm_nm(profile: np.ndarray, axis_len_nm: float) -> float:
    if profile.size < 4 or np.max(profile) <= 0:
        return math.nan
    half_max = 0.5 * (float(np.max(profile)) + float(np.min(profile)))
    above = profile >= half_max
    dx = axis_len_nm / len(profile)
    return float(np.sum(above) * dx)


def fit_tanh_slab(profile: np.ndarray, axis_len_nm: float) -> tuple[float, float, float, float]:
    """Fit symmetric tanh coexistence profile to extract (rho_dense, rho_dilute, width_nm, interface_nm)."""
    n_b = len(profile)
    z = (np.arange(n_b) + 0.5) * (axis_len_nm / n_b)
    r = np.abs(z - 0.5 * axis_len_nm)

    def model(rv: np.ndarray, rho_d: float, rho_l: float, w_half: float, d_int: float) -> np.ndarray:
        return 0.5 * (rho_d + rho_l) - 0.5 * (rho_d - rho_l) * np.tanh((rv - w_half) / np.maximum(d_int, 0.15))

    p0 = [float(np.percentile(profile, 92)), float(np.percentile(profile, 10)), 0.15 * axis_len_nm, 2.0]
    bounds = ([0.0, 0.0, 1.0, 0.2], [500.0, 200.0, 0.45 * axis_len_nm, 20.0])
    try:
        popt, _ = optimize.curve_fit(model, r, profile, p0=p0, bounds=bounds, maxfev=4000)
        return float(popt[0]), float(popt[1]), float(2.0 * popt[2]), float(popt[3])
    except Exception:
        return math.nan, math.nan, math.nan, math.nan


def hedges_g(a: np.ndarray, b: np.ndarray) -> float:
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    n1, n2 = len(a), len(b)
    if n1 < 2 or n2 < 2:
        return math.nan
    v1, v2 = np.var(a, ddof=1), np.var(b, ddof=1)
    sp = math.sqrt(((n1 - 1) * v1 + (n2 - 1) * v2) / max(1, (n1 + n2 - 2)))
    if sp < 1e-12:
        return math.nan
    d = (float(np.mean(a)) - float(np.mean(b))) / sp
    j_corr = 1.0 - 3.0 / max(1.0, (4.0 * (n1 + n2) - 9.0))
    return float(d * j_corr)


def parse_pdb_coords_nm(pdb_path: Path) -> np.ndarray:
    coords = []
    with pdb_path.open("r", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith(("ATOM  ", "HETATM")):
                x = float(line[30:38]) / 10.0
                y = float(line[38:46]) / 10.0
                z = float(line[46:54]) / 10.0
                coords.append((x, y, z))
    return np.asarray(coords, dtype=np.float64)


def parse_pdb_residue_atom_map(pdb_path: Path) -> tuple[dict[int, str], dict[int, list[int]], dict[int, int]]:
    resnames: dict[int, str] = {}
    heavy_by_rid: dict[int, list[int]] = {}
    ca_by_rid: dict[int, int] = {}
    idx = 0
    with pdb_path.open("r", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith(("ATOM  ", "HETATM")):
                aname = line[12:16].strip()
                rname = line[17:20].strip()
                rid = int(line[22:26].strip())
                elem = line[76:78].strip() if len(line) >= 78 else aname[0]
                resnames[rid] = rname
                if aname == "CA":
                    ca_by_rid[rid] = idx
                if not elem.upper().startswith("H") and not aname.startswith("H"):
                    heavy_by_rid.setdefault(rid, []).append(idx)
                idx += 1
    return resnames, heavy_by_rid, ca_by_rid


def unwrap_triclinic_against_ref(xyz_raw: np.ndarray, box_raw: np.ndarray, ref_nm: np.ndarray) -> np.ndarray:
    out = xyz_raw.astype(np.float64).copy()
    b0 = box_raw[0].astype(np.float64)
    b0_inv = np.linalg.inv(b0)
    drift = np.median(out[0] - ref_nm, axis=0)
    out[0] -= np.round(((out[0] - drift) - ref_nm) @ b0_inv) @ b0
    for f in range(1, out.shape[0]):
        bm = box_raw[f].astype(np.float64)
        bi = np.linalg.inv(bm)
        out[f] -= np.round((out[f] - out[f - 1]) @ bi) @ bm
    return out


# =============================================================================
# 1. SUITE P10A & P10C ANALYSIS (CALVADOS-2 Coacervate & Drug Slabs)
# =============================================================================
def analyze_calvados_suites(manifest: dict[str, Any]) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, dict[str, Any]]:
    p10a_rows: list[dict[str, Any]] = []
    p10c_rows: list[dict[str, Any]] = []
    cg_cache: dict[str, Any] = {}

    for job in manifest["jobs"]:
        if job["engine"] != "p10_calvados_coacervate":
            continue
        jid = job["job_id"]
        suite = job["suite"]
        params = job["params"]
        jdir = SIM_ROOT / "results" / jid
        rs = json.loads((jdir / "result_summary.json").read_text(encoding="utf-8"))
        zdata = np.load(jdir / "species_profiles.npz")
        axis_len = float(zdata["axis_len_nm"])
        focal = params["focal_species"]
        ionic_m = float(params["ionic_M"])
        lam_d_phys = debye_length_phys_nm(ionic_m)
        lam_d_sim = debye_length_sim_nm(ionic_m)

        # Sequence net charge of NLRP3_FISNA construct
        nlrp3_comp = next(c for c in params["components"] if c["name"] == "NLRP3_FISNA")
        nlrp3_seq = nlrp3_comp["sequence"]
        q_nlrp3 = sum(residue_charge_hh(a, 7.2) for a in nlrp3_seq)
        n_aro = sum(1 for a in nlrp3_seq if a in "FWY")
        n_phos = nlrp3_seq.count("p")

        n_arr = zdata["NLRP3_FISNA"].astype(np.float64)
        a_arr = zdata["ASC_PYCARD"].astype(np.float64)
        k_arr = zdata["NEK7"].astype(np.float64)
        n_t, n_b = n_arr.shape
        t_ns = np.arange(1, n_t + 1, dtype=np.float64) * 0.30  # 30,000 steps * 0.01 ps = 0.3 ns/frame
        core_sl = slice(int(n_b * 0.38), int(n_b * 0.62))
        mid40_sl = slice(int(n_b * 0.30), int(n_b * 0.70))
        dil_idx = np.r_[0 : int(n_b * 0.18), int(n_b * 0.82) : n_b]

        eq_sl = slice(n_t // 2, n_t)          # 15 - 30 ns
        q3_sl = slice(n_t // 2, 3 * n_t // 4) # 15 - 22.5 ns
        q4_sl = slice(3 * n_t // 4, n_t)      # 22.5 - 30 ns

        # Save compact profiles & time series in cache
        cg_cache[f"{jid}__axis_len"] = np.array(axis_len)
        cg_cache[f"{jid}__t_ns"] = t_ns
        for sp_nm in [c["name"] for c in params["components"]]:
            arr = zdata[sp_nm].astype(np.float64)
            cg_cache[f"{jid}__{sp_nm}__mean_eq"] = arr[eq_sl].mean(axis=0)
            cg_cache[f"{jid}__{sp_nm}__std_eq"] = arr[eq_sl].std(axis=0, ddof=1)
            cg_cache[f"{jid}__{sp_nm}__c_core_t"] = arr[:, core_sl].mean(axis=1)
            cg_cache[f"{jid}__{sp_nm}__c_dil_t"] = arr[:, dil_idx].mean(axis=1)
            cg_cache[f"{jid}__{sp_nm}__fmid_t"] = arr[:, mid40_sl].sum(axis=1) / np.maximum(1e-12, arr.sum(axis=1))
            if suite.startswith("P10A") and sp_nm == "NLRP3_FISNA":
                cg_cache[f"{jid}__NLRP3_heatmap"] = arr.astype(np.float32)

        def sp_stats(arr: np.ndarray) -> dict[str, float]:
            eq = arr[eq_sl]
            mp = eq.mean(axis=0)
            c_core = float(mp[core_sl].mean())
            c_dil = float(mp[dil_idx].mean())
            c_peak = float(mp.max())
            f_mid = float(mp[mid40_sl].sum() / max(1e-12, mp.sum()))
            # 5-block stats on equilibrated half
            blocks = np.array_split(eq, 5)
            b_core = np.array([b[:, core_sl].mean() for b in blocks])
            b_dil = np.array([b[:, dil_idx].mean() for b in blocks])
            b_fmid = np.array([b[:, mid40_sl].sum() / max(1e-12, b.sum()) for b in blocks])
            b_kp_clip = b_core / np.maximum(0.02, b_dil)
            c_core_sem = float(b_core.std(ddof=1) / math.sqrt(5))
            c_dil_sem = float(b_dil.std(ddof=1) / math.sqrt(5))
            f_mid_sem = float(b_fmid.std(ddof=1) / math.sqrt(5))
            kp_clip = c_core / max(0.02, c_dil)
            kp_clip_sem = float(b_kp_clip.std(ddof=1) / math.sqrt(5))
            # Q3 vs Q4 convergence drift
            c_q3 = float(arr[q3_sl, core_sl].mean())
            c_q4 = float(arr[q4_sl, core_sl].mean())
            drift_pct = 100.0 * (c_q4 - c_q3) / max(1e-6, 0.5 * (c_q3 + c_q4))
            # Unclipped Kp & dG if c_dil > 0.05 mg/mL (reliable dilute sampling)
            if c_dil >= 0.05:
                kp_raw = c_core / c_dil
                b_kp_raw = b_core / np.maximum(1e-6, b_dil)
                kp_raw_sem = float(b_kp_raw.std(ddof=1) / math.sqrt(5))
                dg_kcal = -RT_KCAL * math.log(kp_raw)
                dg_sem = RT_KCAL * (kp_raw_sem / max(1e-6, kp_raw))
            else:
                kp_raw = math.nan
                kp_raw_sem = math.nan
                dg_kcal = math.nan
                dg_sem = math.nan
            return {
                "c_core": c_core, "c_core_sem": c_core_sem,
                "c_dil": c_dil, "c_dil_sem": c_dil_sem,
                "c_peak": c_peak,
                "f_mid": f_mid, "f_mid_sem": f_mid_sem,
                "kp_clip": kp_clip, "kp_clip_sem": kp_clip_sem,
                "kp_raw": kp_raw, "kp_raw_sem": kp_raw_sem,
                "dg_kcal": dg_kcal, "dg_sem": dg_sem,
                "c_q3": c_q3, "c_q4": c_q4, "q3_q4_drift_pct": drift_pct,
                "fwhm_nm": compute_fwhm_nm(mp, axis_len),
            }

        ns = sp_stats(n_arr)
        as_ = sp_stats(a_arr)
        ks = sp_stats(k_arr)

        # Total dense protein density
        tot_eq = (n_arr + a_arr + k_arr)[eq_sl]
        tot_mp = tot_eq.mean(axis=0)
        tot_core = float(tot_mp[core_sl].mean())
        tot_dil = float(tot_mp[dil_idx].mean())
        tanh_d, tanh_l, tanh_w, tanh_int = fit_tanh_slab(n_arr[eq_sl].mean(axis=0), axis_len)

        # Time-resolved spatial correlation r_NLRP3_ASC(t) and r_NLRP3_NEK7(t)
        r_na_t = np.array([
            float(np.corrcoef(n_arr[i], a_arr[i])[0, 1]) if (n_arr[i].std() > 1e-6 and a_arr[i].std() > 1e-6) else 0.0
            for i in range(n_t)
        ])
        r_nk_t = np.array([
            float(np.corrcoef(n_arr[i], k_arr[i])[0, 1]) if (n_arr[i].std() > 1e-6 and k_arr[i].std() > 1e-6) else 0.0
            for i in range(n_t)
        ])
        cg_cache[f"{jid}__r_NA_t"] = r_na_t
        cg_cache[f"{jid}__r_NK_t"] = r_nk_t

        mp_n = n_arr[eq_sl].mean(axis=0)
        mp_a = a_arr[eq_sl].mean(axis=0)
        mp_k = k_arr[eq_sl].mean(axis=0)
        r_na_eq = float(np.corrcoef(mp_n, mp_a)[0, 1])
        r_nk_eq = float(np.corrcoef(mp_n, mp_k)[0, 1])
        r_na_q3 = float(np.corrcoef(n_arr[q3_sl].mean(axis=0), a_arr[q3_sl].mean(axis=0))[0, 1])
        r_na_q4 = float(np.corrcoef(n_arr[q4_sl].mean(axis=0), a_arr[q4_sl].mean(axis=0))[0, 1])

        # Block SEM on r_NA
        b_rna = []
        for bi in range(5):
            s0 = n_t // 2 + bi * (n_t // 10)
            s1 = n_t // 2 + (bi + 1) * (n_t // 10)
            b_rna.append(float(np.corrcoef(n_arr[s0:s1].mean(axis=0), a_arr[s0:s1].mean(axis=0))[0, 1]))
        r_na_sem = float(np.std(b_rna, ddof=1) / math.sqrt(5))

        base_row = {
            "job_id": jid,
            "suite": suite,
            "title": job["title"],
            "ionic_M": ionic_m,
            "debye_phys_nm": round(lam_d_phys, 3),
            "debye_sim_effective_nm": round(lam_d_sim, 3),
            "init_geometry": params["init_geometry"],
            "tether_2d_dtgn": bool(params["tether_2d_dtgn"]),
            "axis_len_nm": round(axis_len, 2),
            "nlrp3_len": len(nlrp3_seq),
            "nlrp3_Q_pH72": round(q_nlrp3, 2),
            "nlrp3_n_FWY": n_aro,
            "nlrp3_n_pSer": n_phos,
            "elapsed_min": rs.get("elapsed_min", math.nan),
            "final_Ep_kJ_mol": rs.get("final_potential_kJ_mol", math.nan),
            "NLRP3_c_dense_mg_mL": round(ns["c_core"], 2),
            "NLRP3_c_dense_SEM": round(ns["c_core_sem"], 2),
            "NLRP3_c_dil_mg_mL": round(ns["c_dil"], 4),
            "NLRP3_c_dil_SEM": round(ns["c_dil_sem"], 4),
            "NLRP3_c_peak_mg_mL": round(ns["c_peak"], 2),
            "NLRP3_f_core40": round(ns["f_mid"], 4),
            "NLRP3_f_core40_SEM": round(ns["f_mid_sem"], 4),
            "NLRP3_FWHM_nm": round(ns["fwhm_nm"], 2),
            "NLRP3_tanh_width_nm": round(tanh_w, 2) if math.isfinite(tanh_w) else math.nan,
            "NLRP3_tanh_int_nm": round(tanh_int, 2) if math.isfinite(tanh_int) else math.nan,
            "NLRP3_Kp_live_clipped": round(ns["kp_clip"], 3),
            "NLRP3_Kp_live_SEM": round(ns["kp_clip_sem"], 3),
            "NLRP3_Q3_Q4_drift_pct": round(ns["q3_q4_drift_pct"], 2),
            "ASC_c_dense_mg_mL": round(as_["c_core"], 2),
            "ASC_c_dil_mg_mL": round(as_["c_dil"], 4),
            "ASC_f_core40": round(as_["f_mid"], 4),
            "ASC_Kp_live_clipped": round(as_["kp_clip"], 2),
            "NEK7_c_dense_mg_mL": round(ks["c_core"], 2),
            "NEK7_c_dil_mg_mL": round(ks["c_dil"], 4),
            "NEK7_f_core40": round(ks["f_mid"], 4),
            "NEK7_Kp_live_clipped": round(ks["kp_clip"], 2),
            "Total_Prot_c_dense_mg_mL": round(tot_core, 2),
            "Total_Prot_c_dil_mg_mL": round(tot_dil, 4),
            "r_NLRP3_ASC": round(r_na_eq, 4),
            "r_NLRP3_ASC_SEM": round(r_na_sem, 4),
            "r_NLRP3_ASC_Q3": round(r_na_q3, 4),
            "r_NLRP3_ASC_Q4": round(r_na_q4, 4),
            "r_NLRP3_NEK7": round(r_nk_eq, 4),
        }

        if suite.startswith("P10A"):
            p10a_rows.append(base_row)
        else:
            d_arr = zdata[focal].astype(np.float64)
            ds = sp_stats(d_arr)
            mp_d = d_arr[eq_sl].mean(axis=0)
            r_dn = float(np.corrcoef(mp_d, mp_n)[0, 1])
            r_da = float(np.corrcoef(mp_d, mp_a)[0, 1])
            r_dk = float(np.corrcoef(mp_d, mp_k)[0, 1])
            # Kinetic influx fit on f_core40(t)
            f_t = d_arr[:, mid40_sl].sum(axis=1) / np.maximum(1e-12, d_arr.sum(axis=1))
            kp_t = d_arr[:, core_sl].mean(axis=1) / np.maximum(0.05, d_arr[:, dil_idx].mean(axis=1))
            cg_cache[f"{jid}__drug_kp_t"] = kp_t
            cg_cache[f"{jid}__drug_fmid_t"] = f_t
            tau_ns = math.nan
            try:
                def exp_rel(tv: np.ndarray, f_inf: float, amp: float, tau: float) -> np.ndarray:
                    return f_inf - amp * np.exp(-tv / np.maximum(tau, 0.05))
                popt, _ = optimize.curve_fit(
                    exp_rel, t_ns, f_t,
                    p0=[float(f_t[-20:].mean()), float(f_t[-20:].mean() - f_t[0]), 4.0],
                    bounds=([0.0, -1.0, 0.1], [1.0, 1.0, 30.0]),
                    maxfev=3000,
                )
                tau_ns = float(popt[2])
            except Exception:
                pass

            dmeta = DRUG_META[focal]
            kp_peak = float(ds["c_peak"] / max(1e-6, ds["c_dil"]))
            p10c_rows.append({
                "job_id": jid,
                "drug_species": focal,
                "drug_name": dmeta["short"],
                "drug_class": dmeta["class"],
                "charge_Q": dmeta["charge"],
                "n_beads": dmeta["n_beads"],
                "mw_da": dmeta["mw_da"],
                "lambda_bead": dmeta["lambda_bead"],
                "c_core_mg_mL": round(ds["c_core"], 4),
                "c_core_SEM": round(ds["c_core_sem"], 4),
                "c_dil_mg_mL": round(ds["c_dil"], 4),
                "c_dil_SEM": round(ds["c_dil_sem"], 4),
                "c_peak_mg_mL": round(ds["c_peak"], 4),
                "Kp_mean": round(ds["kp_raw"], 3),
                "Kp_SEM": round(ds["kp_raw_sem"], 3),
                "Kp_peak": round(kp_peak, 3),
                "dG_tr_kcal_mol": round(ds["dg_kcal"], 4),
                "dG_tr_SEM": round(ds["dg_sem"], 4),
                "dG_tr_kJ_mol": round(ds["dg_kcal"] * 4.184, 3),
                "f_drug_core40": round(ds["f_mid"], 4),
                "f_drug_core40_SEM": round(ds["f_mid_sem"], 4),
                "drug_Q3_Q4_drift_pct": round(ds["q3_q4_drift_pct"], 2),
                "tau_influx_ns": round(tau_ns, 2) if math.isfinite(tau_ns) else math.nan,
                "r_Drug_NLRP3": round(r_dn, 4),
                "r_Drug_ASC": round(r_da, 4),
                "r_Drug_NEK7": round(r_dk, 4),
                "NLRP3_c_dense_mg_mL": round(ns["c_core"], 2),
                "ASC_c_dense_mg_mL": round(as_["c_core"], 2),
                "ASC_c_dil_mg_mL": round(as_["c_dil"], 4),
                "r_NLRP3_ASC": round(r_na_eq, 4),
                "NLRP3_FWHM_nm": round(ns["fwhm_nm"], 2),
            })

    df_p10a = pd.DataFrame(p10a_rows)
    df_p10c = pd.DataFrame(p10c_rows).sort_values("Kp_mean", ascending=False).reset_index(drop=True)

    # Add selectivity ratios relative to Colchicine (neutral) & HCQ (cation)
    kp_colch = float(df_p10c.loc[df_p10c["drug_name"] == "Colchicine", "Kp_mean"].iloc[0])
    kp_hcq = float(df_p10c.loc[df_p10c["drug_name"] == "Hydroxychloroquine", "Kp_mean"].iloc[0])
    dg_colch = float(df_p10c.loc[df_p10c["drug_name"] == "Colchicine", "dG_tr_kcal_mol"].iloc[0])
    dg_hcq = float(df_p10c.loc[df_p10c["drug_name"] == "Hydroxychloroquine", "dG_tr_kcal_mol"].iloc[0])
    df_p10c["fold_vs_Colchicine"] = (df_p10c["Kp_mean"] / kp_colch).round(2)
    df_p10c["fold_vs_HCQ"] = (df_p10c["Kp_mean"] / kp_hcq).round(2)
    df_p10c["ddG_vs_Colchicine_kcal"] = (df_p10c["dG_tr_kcal_mol"] - dg_colch).round(3)
    df_p10c["ddG_vs_HCQ_kcal"] = (df_p10c["dG_tr_kcal_mol"] - dg_hcq).round(3)

    # Bidirectional slab-vs-dispersed hysteresis table (all 7 matched pairs!)
    pair_defs = [
        ("3D WT Rest (150 mM K+)", "P10A_01_NLRP3_ASC_NEK7_Rest150mM_slab", "P10A_02_NLRP3_ASC_NEK7_Rest150mM_disp"),
        ("3D WT Mid (100 mM K+)", "P10A_03_NLRP3_ASC_NEK7_Mid100mM_slab", "P10A_04_NLRP3_ASC_NEK7_Mid100mM_disp"),
        ("3D WT K+-Efflux (60 mM K+)", "P10A_05_NLRP3_ASC_NEK7_KEfflux60mM_slab", "P10A_06_NLRP3_ASC_NEK7_KEfflux60mM_disp"),
        ("2D-dTGN Palmitoyl Rest (150 mM)", "P10A_07_2DdTGN_Palmitoyl_NLRP3_Rest150mM_slab", "P10A_08_2DdTGN_Palmitoyl_NLRP3_Rest150mM_disp"),
        ("2D-dTGN Palmitoyl K+-Efflux (60 mM)", "P10A_09_2DdTGN_Palmitoyl_NLRP3_KEfflux60mM_slab", "P10A_10_2DdTGN_Palmitoyl_NLRP3_KEfflux60mM_disp"),
        ("3D Polybasic 10Q Kill-Switch (60 mM)", "P10A_11_KillSwitch_Polybasic10Q_KEfflux60mM_slab", "P10A_12_KillSwitch_Polybasic10Q_KEfflux60mM_disp"),
        ("3D CAPS R262W/D305N (1-320, 150 mM)", "P10A_17_NLRP3_1_320_CAPS_R262W_D305N_Rest150mM_slab", "P10A_18_NLRP3_1_320_CAPS_R262W_D305N_Rest150mM_disp"),
    ]
    hyst_rows = []
    idx_a = df_p10a.set_index("job_id")
    for label, js, jd in pair_defs:
        rs_ = idx_a.loc[js]
        rd_ = idx_a.loc[jd]
        cd_s, cd_d = float(rs_["NLRP3_c_dense_mg_mL"]), float(rd_["NLRP3_c_dense_mg_mL"])
        fm_s, fm_d = float(rs_["NLRP3_f_core40"]), float(rd_["NLRP3_f_core40"])
        rn_s, rn_d = float(rs_["r_NLRP3_ASC"]), float(rd_["r_NLRP3_ASC"])
        fw_s, fw_d = float(rs_["NLRP3_FWHM_nm"]), float(rd_["NLRP3_FWHM_nm"])
        kp_s, kp_d = float(rs_["NLRP3_Kp_live_clipped"]), float(rd_["NLRP3_Kp_live_clipped"])
        h_cd = 100.0 * abs(cd_s - cd_d) / max(1e-6, 0.5 * (cd_s + cd_d))
        h_fm = 100.0 * abs(fm_s - fm_d) / max(1e-6, 0.5 * (fm_s + fm_d))
        h_rn = 100.0 * abs(rn_s - rn_d) / max(1e-6, 0.5 * (rn_s + rn_d))
        h_fw = 100.0 * abs(fw_s - fw_d) / max(1e-6, 0.5 * (fw_s + fw_d))
        h_kp = 100.0 * abs(kp_s - kp_d) / max(1e-6, 0.5 * (kp_s + kp_d))
        hyst_rows.append({
            "condition_pair": label,
            "slab_job": js,
            "disp_job": jd,
            "ionic_M": float(rs_["ionic_M"]),
            "tether_2d": bool(rs_["tether_2d_dtgn"]),
            "c_dense_slab": cd_s,
            "c_dense_disp": cd_d,
            "hyst_c_dense_pct": round(h_cd, 2),
            "f_core40_slab": fm_s,
            "f_core40_disp": fm_d,
            "hyst_f_core40_pct": round(h_fm, 2),
            "r_NA_slab": rn_s,
            "r_NA_disp": rn_d,
            "hyst_r_NA_pct": round(h_rn, 2),
            "FWHM_slab_nm": fw_s,
            "FWHM_disp_nm": fw_d,
            "hyst_FWHM_pct": round(h_fw, 2),
            "Kp_live_slab": kp_s,
            "Kp_live_disp": kp_d,
            "hyst_Kp_live_pct": round(h_kp, 2),
            "c_dil_slab": float(rs_["NLRP3_c_dil_mg_mL"]),
            "c_dil_disp": float(rd_["NLRP3_c_dil_mg_mL"]),
            "converged_lt15pct_cdense": bool(h_cd < 15.0),
        })
    df_hyst = pd.DataFrame(hyst_rows)
    return df_p10a, df_hyst, df_p10c, cg_cache


# =============================================================================
# 2. SUITE P10B ANALYSIS (12 x 15 ns Explicit-Water Human 7ALV MD)
# =============================================================================
COND_MAP = {
    "P10B_01": "WT_Rest_150mM",
    "P10B_02": "WT_Rest_150mM",
    "P10B_03": "WT_Rest_150mM",
    "P10B_04": "WT_KEfflux_60mM",
    "P10B_05": "WT_KEfflux_60mM",
    "P10B_06": "WT_KEfflux_60mM",
    "P10B_07": "CAPS_R262W_150mM",
    "P10B_08": "CAPS_R262W_150mM",
    "P10B_09": "CAPS_D305N_150mM",
    "P10B_10": "CAPS_D305N_150mM",
    "P10B_11": "PKA_S295E_60mM",
    "P10B_12": "PKA_S295E_60mM",
}
COND_ORDER = [
    "WT_Rest_150mM",
    "WT_KEfflux_60mM",
    "CAPS_R262W_150mM",
    "CAPS_D305N_150mM",
    "PKA_S295E_60mM",
]
DOMAINS = [
    ("FISNA", 134, 219),
    ("NBD", 220, 389),
    ("HD1", 390, 439),
    ("WHD", 440, 536),
    ("HD2", 537, 676),
    ("WHD_HD2_ge510", 510, 676),
]


def analyze_explicit_md_suite(
    manifest: dict[str, Any],
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame, dict[str, Any]]:
    per_job_rows: list[dict[str, Any]] = []
    block_rows: list[dict[str, Any]] = []
    md_cache: dict[str, Any] = {}

    rmsf_by_job: dict[str, np.ndarray] = {}
    ca_rids_ref: np.ndarray | None = None
    resnames_ref: dict[int, str] = {}

    for job in manifest["jobs"]:
        if job["engine"] != "p10_explicit_nlrp3_md":
            continue
        jid = job["job_id"]
        cond = COND_MAP[jid[:7]]
        jdir = SIM_ROOT / "results" / jid
        meta = json.loads((jdir / "atom_indices.json").read_text(encoding="utf-8"))
        rs = json.loads((jdir / "result_summary.json").read_text(encoding="utf-8"))
        ref_nm = parse_pdb_coords_nm(jdir / "protein_init.pdb")
        resnames, heavy_by_rid, ca_by_rid = parse_pdb_residue_atom_map(jdir / "protein_init.pdb")
        if not resnames_ref:
            resnames_ref = resnames

        z = np.load(jdir / "protein_frames_nm.npz")
        xyz_raw = z["xyz_nm"]
        box_raw = z["box_vecs_nm"]
        n_f = xyz_raw.shape[0]
        t_ns = np.arange(1, n_f + 1, dtype=np.float64) * 0.025  # 25 ps/frame -> 15.0 ns

        xyz_u = unwrap_triclinic_against_ref(xyz_raw, box_raw, ref_nm)
        ca_idx = np.asarray(meta["ca_idx"], dtype=int)
        ca_rids = np.asarray(meta["ca_rids"], dtype=int)
        if ca_rids_ref is None:
            ca_rids_ref = ca_rids.copy()

        ca_A = xyz_u[:, ca_idx, :] * 10.0
        ref0 = ca_A[0] - np.mean(ca_A[0], axis=0, keepdims=True)
        rmsd_t = np.zeros(n_f, dtype=np.float64)
        rg_t = np.zeros(n_f, dtype=np.float64)
        aln_traj = np.zeros_like(ca_A)

        for f in range(n_f):
            mob = ca_A[f] - np.mean(ca_A[f], axis=0, keepdims=True)
            rg_t[f] = math.sqrt(float(np.mean(np.sum(mob**2, axis=-1))))
            u_m, _, vt_m = np.linalg.svd(mob.T @ ref0)
            d_s = np.sign(np.linalg.det(u_m @ vt_m))
            aln = mob @ (u_m @ np.diag([1.0, 1.0, d_s]) @ vt_m)
            aln_traj[f] = aln
            rmsd_t[f] = math.sqrt(float(np.mean(np.sum((aln - ref0) ** 2, axis=-1))))

        eq_start = n_f // 4  # 3.75 ns (frame 150)
        eq_sl = slice(eq_start, n_f)
        eq_mean_pos = np.mean(aln_traj[eq_sl], axis=0, keepdims=True)
        rmsf_res = np.sqrt(np.mean(np.sum((aln_traj[eq_sl] - eq_mean_pos) ** 2, axis=-1), axis=0))
        rmsf_by_job[jid] = rmsf_res

        # Domain-specific RMSD (aligned globally) & inter-domain COM distances
        fisna_m = (ca_rids >= 134) & (ca_rids <= 219)
        nbd_m = (ca_rids >= 220) & (ca_rids <= 389)
        hd1_m = (ca_rids >= 390) & (ca_rids <= 439)
        whd_m = (ca_rids >= 440) & (ca_rids <= 536)
        hd2_m = (ca_rids >= 537) & (ca_rids <= 676)
        whd_hd2_m = ca_rids >= 510

        rmsd_fisna_t = np.sqrt(np.mean(np.sum((aln_traj[:, fisna_m] - ref0[fisna_m]) ** 2, axis=-1), axis=-1))
        com_fisna = aln_traj[:, fisna_m].mean(axis=1)
        com_nbd = aln_traj[:, nbd_m].mean(axis=1)
        com_whd = aln_traj[:, whd_m].mean(axis=1)
        com_hd2 = aln_traj[:, hd2_m].mean(axis=1)
        d_nbd_hd2_t = np.linalg.norm(com_nbd - com_hd2, axis=-1)
        d_nbd_whd_t = np.linalg.norm(com_nbd - com_whd, axis=-1)
        d_fisna_nbd_t = np.linalg.norm(com_fisna - com_nbd, axis=-1)

        # Cleft-latch minimum heavy-atom distances across ALL 600 frames!
        xyz_A = xyz_u * 10.0
        p1_a, p1_b = np.asarray(meta["p1_a"], dtype=int), np.asarray(meta["p1_b"], dtype=int)
        p2_a, p2_b = np.asarray(meta["p2_a"], dtype=int), np.asarray(meta["p2_b"], dtype=int)
        d_r351_e629_t = np.array([float(np.min(cdist(xyz_A[f, p1_a], xyz_A[f, p1_b]))) for f in range(n_f)])
        d_a228_f575_t = np.array([float(np.min(cdist(xyz_A[f, p2_a], xyz_A[f, p2_b]))) for f in range(n_f)])

        # C-alpha distances for the two cleft latches
        ca_351 = ca_by_rid[351]
        ca_629 = ca_by_rid[629]
        ca_228 = ca_by_rid[228]
        ca_575 = ca_by_rid[575]
        ca_r351_e629_t = np.linalg.norm(xyz_A[:, ca_351] - xyz_A[:, ca_629], axis=-1)
        ca_a228_f575_t = np.linalg.norm(xyz_A[:, ca_228] - xyz_A[:, ca_575], axis=-1)

        # Additional MCC950 pocket gate: Arg578 - Glu629 (or Walker-A 226-234 to HD2 575/629)
        wa_m = (ca_rids >= 226) & (ca_rids <= 234)
        pock_hd2_m = (ca_rids >= 573) & (ca_rids <= 632)
        d_wa_hd2_t = np.linalg.norm(aln_traj[:, wa_m].mean(axis=1) - aln_traj[:, pock_hd2_m].mean(axis=1), axis=-1)

        # Convergence Q2 (3.75-7.5), Q3 (7.5-11.25), Q4 (11.25-15.0)
        q2_sl, q3_sl, q4_sl = slice(150, 300), slice(300, 450), slice(450, 600)

        # 5 non-overlapping 2.25-ns blocks over equilibrated 3.75-15.0 ns (90 frames each)
        eq_len = n_f - eq_start
        b_size = eq_len // 5
        b_rmsd, b_r351, b_a228, b_occ2, b_nbd_hd2, b_fisna_rmsf = [], [], [], [], [], []
        for bi in range(5):
            bs = slice(eq_start + bi * b_size, eq_start + (bi + 1) * b_size)
            bm_pos = np.mean(aln_traj[bs], axis=0, keepdims=True)
            b_rmsf = np.sqrt(np.mean(np.sum((aln_traj[bs] - bm_pos) ** 2, axis=-1), axis=0))
            val_rmsd = float(np.mean(rmsd_t[bs]))
            val_r351 = float(np.mean(d_r351_e629_t[bs]))
            val_a228 = float(np.mean(d_a228_f575_t[bs]))
            val_occ2 = float(100.0 * np.mean(d_a228_f575_t[bs] <= 4.0))
            val_nh = float(np.mean(d_nbd_hd2_t[bs]))
            val_fr = float(np.mean(b_rmsf[fisna_m]))
            b_rmsd.append(val_rmsd)
            b_r351.append(val_r351)
            b_a228.append(val_a228)
            b_occ2.append(val_occ2)
            b_nbd_hd2.append(val_nh)
            b_fisna_rmsf.append(val_fr)
            block_rows.append({
                "job_id": jid, "condition": cond, "block_idx": bi + 1,
                "t_start_ns": round((eq_start + bi * b_size) * 0.025, 2),
                "t_end_ns": round((eq_start + (bi + 1) * b_size) * 0.025, 2),
                "rmsd_A": round(val_rmsd, 3),
                "rmsf_fisna_A": round(val_fr, 3),
                "R351_E629_A": round(val_r351, 3),
                "A228_F575_A": round(val_a228, 3),
                "occ_A228_F575_le4A_pct": round(val_occ2, 2),
                "d_NBD_HD2_A": round(val_nh, 3),
            })

        # Store time series in cache
        md_cache[f"{jid}__t_ns"] = t_ns
        md_cache[f"{jid}__rmsd_t"] = rmsd_t.astype(np.float32)
        md_cache[f"{jid}__rmsd_fisna_t"] = rmsd_fisna_t.astype(np.float32)
        md_cache[f"{jid}__rg_t"] = rg_t.astype(np.float32)
        md_cache[f"{jid}__R351_E629_t"] = d_r351_e629_t.astype(np.float32)
        md_cache[f"{jid}__A228_F575_t"] = d_a228_f575_t.astype(np.float32)
        md_cache[f"{jid}__d_NBD_HD2_t"] = d_nbd_hd2_t.astype(np.float32)
        md_cache[f"{jid}__d_WA_HD2_t"] = d_wa_hd2_t.astype(np.float32)
        md_cache[f"{jid}__rmsf_res"] = rmsf_res.astype(np.float32)

        d1_eq = d_r351_e629_t[eq_sl]
        d2_eq = d_a228_f575_t[eq_sl]

        row = {
            "job_id": jid,
            "condition": cond,
            "ionic_M": float(job["params"]["ionic_M"]),
            "mutations": ",".join(job["params"].get("mutations", {}).get("A", [])) or "WT",
            "n_solvated_atoms": int(meta["n_solvated_atoms"]),
            "elapsed_min": rs.get("elapsed_min", math.nan),
            "rmsd_eq_A": round(float(np.mean(rmsd_t[eq_sl])), 3),
            "rmsd_block_SEM": round(float(np.std(b_rmsd, ddof=1) / math.sqrt(5)), 3),
            "rmsd_Q3_A": round(float(np.mean(rmsd_t[q3_sl])), 3),
            "rmsd_Q4_A": round(float(np.mean(rmsd_t[q4_sl])), 3),
            "rmsd_Q3_Q4_delta_A": round(float(np.mean(rmsd_t[q4_sl]) - np.mean(rmsd_t[q3_sl])), 3),
            "rmsd_fisna_eq_A": round(float(np.mean(rmsd_fisna_t[eq_sl])), 3),
            "rg_eq_A": round(float(np.mean(rg_t[eq_sl])), 3),
            "rmsf_all_A": round(float(np.mean(rmsf_res)), 3),
            "rmsf_FISNA_A": round(float(np.mean(rmsf_res[fisna_m])), 3),
            "rmsf_FISNA_max_A": round(float(np.max(rmsf_res[fisna_m])), 3),
            "rmsf_NBD_A": round(float(np.mean(rmsf_res[nbd_m])), 3),
            "rmsf_HD1_A": round(float(np.mean(rmsf_res[hd1_m])), 3),
            "rmsf_WHD_A": round(float(np.mean(rmsf_res[whd_m])), 3),
            "rmsf_HD2_A": round(float(np.mean(rmsf_res[hd2_m])), 3),
            "rmsf_WHD_HD2_ge510_A": round(float(np.mean(rmsf_res[whd_hd2_m])), 3),
            "R351_E629_mean_A": round(float(np.mean(d1_eq)), 3),
            "R351_E629_SD_A": round(float(np.std(d1_eq, ddof=1)), 3),
            "R351_E629_block_SEM": round(float(np.std(b_r351, ddof=1) / math.sqrt(5)), 3),
            "R351_E629_median_A": round(float(np.median(d1_eq)), 3),
            "R351_E629_p95_A": round(float(np.percentile(d1_eq, 95)), 3),
            "R351_E629_CA_A": round(float(np.mean(ca_r351_e629_t[eq_sl])), 3),
            "occ_R351_E629_le7p5A_pct": round(float(100.0 * np.mean(d1_eq <= 7.5)), 2),
            "occ_R351_E629_ge9A_pct": round(float(100.0 * np.mean(d1_eq >= 9.0)), 2),
            "A228_F575_mean_A": round(float(np.mean(d2_eq)), 3),
            "A228_F575_SD_A": round(float(np.std(d2_eq, ddof=1)), 3),
            "A228_F575_block_SEM": round(float(np.std(b_a228, ddof=1) / math.sqrt(5)), 3),
            "A228_F575_median_A": round(float(np.median(d2_eq)), 3),
            "A228_F575_p95_A": round(float(np.percentile(d2_eq, 95)), 3),
            "A228_F575_CA_A": round(float(np.mean(ca_a228_f575_t[eq_sl])), 3),
            "occ_A228_F575_le4A_pct": round(float(100.0 * np.mean(d2_eq <= 4.0)), 2),
            "occ_A228_F575_ge4p5A_pct": round(float(100.0 * np.mean(d2_eq >= 4.5)), 2),
            "d_NBD_HD2_COM_A": round(float(np.mean(d_nbd_hd2_t[eq_sl])), 3),
            "d_NBD_WHD_COM_A": round(float(np.mean(d_nbd_whd_t[eq_sl])), 3),
            "d_FISNA_NBD_COM_A": round(float(np.mean(d_fisna_nbd_t[eq_sl])), 3),
            "d_WalkerA_HD2_A": round(float(np.mean(d_wa_hd2_t[eq_sl])), 3),
            "live_rmsd_check_diff": round(abs(float(np.mean(rmsd_t[eq_sl])) - float(rs["unwrapped_rmsd_eq_A"])), 4),
        }
        per_job_rows.append(row)
        print(f"  [P10B] {jid:48s} RMSD={row['rmsd_eq_A']:.3f}A | FISNA={row['rmsf_FISNA_A']:.3f}A | R351-E629={row['R351_E629_mean_A']:.3f}A | A228-F575={row['A228_F575_mean_A']:.3f}A ({row['occ_A228_F575_le4A_pct']:.1f}%)")

    df_jobs = pd.DataFrame(per_job_rows)
    df_blocks = pd.DataFrame(block_rows)

    # Condition-level summary table
    metric_cols = [
        "rmsd_eq_A", "rmsd_fisna_eq_A", "rg_eq_A",
        "rmsf_all_A", "rmsf_FISNA_A", "rmsf_NBD_A", "rmsf_HD1_A", "rmsf_WHD_A", "rmsf_HD2_A", "rmsf_WHD_HD2_ge510_A",
        "R351_E629_mean_A", "occ_R351_E629_le7p5A_pct", "occ_R351_E629_ge9A_pct",
        "A228_F575_mean_A", "occ_A228_F575_le4A_pct", "occ_A228_F575_ge4p5A_pct",
        "d_NBD_HD2_COM_A", "d_FISNA_NBD_COM_A", "d_WalkerA_HD2_A",
    ]
    cond_rows = []
    for cond in COND_ORDER:
        sub = df_jobs[df_jobs["condition"] == cond]
        n_rep = len(sub)
        crow: dict[str, Any] = {"condition": cond, "n_replicates": n_rep, "ionic_M": float(sub["ionic_M"].iloc[0])}
        for mc in metric_cols:
            vals = sub[mc].to_numpy(dtype=float)
            crow[f"{mc}_mean"] = round(float(np.mean(vals)), 3)
            crow[f"{mc}_SD"] = round(float(np.std(vals, ddof=1)), 3) if n_rep > 1 else 0.0
            crow[f"{mc}_SEM"] = round(float(np.std(vals, ddof=1) / math.sqrt(n_rep)), 3) if n_rep > 1 else 0.0
        cond_rows.append(crow)
    df_cond = pd.DataFrame(cond_rows)

    # Pairwise inferential statistics (replicate-level Welch t + Hedges' g, AND 2.25-ns block-level Welch t & Mann-Whitney U)
    comparisons = [
        ("WT_KEfflux_60mM", "WT_Rest_150mM", "K+-Efflux Effect (60 vs 150 mM WT)"),
        ("CAPS_R262W_150mM", "WT_Rest_150mM", "CAPS R262W vs WT Rest (150 mM)"),
        ("CAPS_D305N_150mM", "WT_Rest_150mM", "CAPS D305N vs WT Rest (150 mM)"),
        ("PKA_S295E_60mM", "WT_KEfflux_60mM", "PKA S295E Brake vs WT K+-Efflux (60 mM)"),
        ("PKA_S295E_60mM", "WT_Rest_150mM", "PKA S295E (60 mM) vs WT Rest (150 mM)"),
    ]
    stat_metrics = [
        ("rmsd_eq_A", "rmsd_A", "Global C-alpha RMSD (A)"),
        ("rmsf_FISNA_A", "rmsf_fisna_A", "FISNA (134-219) Mean RMSF (A)"),
        ("R351_E629_mean_A", "R351_E629_A", "Cleft Latch Arg351-Glu629 (A)"),
        ("A228_F575_mean_A", "A228_F575_A", "Cleft Latch Ala228-Phe575 (A)"),
        ("occ_A228_F575_le4A_pct", "occ_A228_F575_le4A_pct", "Ala228-Phe575 Closed <=4A (%)"),
        ("d_NBD_HD2_COM_A", "d_NBD_HD2_A", "NBD-HD2 Hinge Distance (A)"),
    ]
    stat_rows = []
    for c_a, c_b, comp_label in comparisons:
        ja = df_jobs[df_jobs["condition"] == c_a]
        jb = df_jobs[df_jobs["condition"] == c_b]
        ba = df_blocks[df_blocks["condition"] == c_a]
        bb = df_blocks[df_blocks["condition"] == c_b]
        for jcol, bcol, mlabel in stat_metrics:
            va = ja[jcol].to_numpy(dtype=float)
            vb = jb[jcol].to_numpy(dtype=float)
            delta = float(np.mean(va) - np.mean(vb))
            pct_chg = 100.0 * delta / max(1e-6, abs(float(np.mean(vb))))
            t_rep, p_rep = stats.ttest_ind(va, vb, equal_var=False)
            g_rep = hedges_g(va, vb)

            bva = ba[bcol].to_numpy(dtype=float)
            bvb = bb[bcol].to_numpy(dtype=float)
            t_blk, p_blk = stats.ttest_ind(bva, bvb, equal_var=False)
            u_blk, p_mwu = stats.mannwhitneyu(bva, bvb, alternative="two-sided")
            g_blk = hedges_g(bva, bvb)

            stat_rows.append({
                "comparison": comp_label,
                "group_A": c_a,
                "group_B": c_b,
                "metric": mlabel,
                "mean_A": round(float(np.mean(va)), 3),
                "SEM_A": round(float(np.std(va, ddof=1) / math.sqrt(len(va))), 3),
                "mean_B": round(float(np.mean(vb)), 3),
                "SEM_B": round(float(np.std(vb, ddof=1) / math.sqrt(len(vb))), 3),
                "delta_A_minus_B": round(delta, 3),
                "pct_change": round(pct_chg, 2),
                "rep_hedges_g": round(g_rep, 3) if math.isfinite(g_rep) else math.nan,
                "rep_welch_p": round(float(p_rep), 4) if math.isfinite(p_rep) else math.nan,
                "block_nA_nB": f"{len(bva)}v{len(bvb)}",
                "block_hedges_g": round(g_blk, 3) if math.isfinite(g_blk) else math.nan,
                "block_welch_p": round(float(p_blk), 5) if math.isfinite(p_blk) else math.nan,
                "block_MWU_p": round(float(p_mwu), 5) if math.isfinite(p_mwu) else math.nan,
            })
    df_stats = pd.DataFrame(stat_rows)

    # Per-residue RMSF table across all 472 residues
    assert ca_rids_ref is not None
    md_cache["ca_rids"] = ca_rids_ref
    res_df_dict: dict[str, Any] = {
        "resid": ca_rids_ref,
        "resname": [resnames_ref.get(int(r), "UNK") for r in ca_rids_ref],
        "domain": [
            "FISNA" if 134 <= r <= 219 else
            "NBD" if 220 <= r <= 389 else
            "HD1" if 390 <= r <= 439 else
            "WHD" if 440 <= r <= 536 else
            "HD2"
            for r in ca_rids_ref
        ],
    }
    for cond in COND_ORDER:
        jids = df_jobs[df_jobs["condition"] == cond]["job_id"].tolist()
        mat = np.vstack([rmsf_by_job[j] for j in jids])
        res_df_dict[f"{cond}_mean_A"] = np.round(mat.mean(axis=0), 4)
        res_df_dict[f"{cond}_SEM_A"] = np.round(mat.std(axis=0, ddof=1) / math.sqrt(len(jids)), 4)
        md_cache[f"rmsf_cond__{cond}__mean"] = mat.mean(axis=0).astype(np.float32)
        md_cache[f"rmsf_cond__{cond}__sem"] = (mat.std(axis=0, ddof=1) / math.sqrt(len(jids))).astype(np.float32)

    df_rmsf = pd.DataFrame(res_df_dict)
    df_rmsf["dRMSF_KEfflux_minus_WT150"] = (df_rmsf["WT_KEfflux_60mM_mean_A"] - df_rmsf["WT_Rest_150mM_mean_A"]).round(4)
    df_rmsf["dRMSF_R262W_minus_WT150"] = (df_rmsf["CAPS_R262W_150mM_mean_A"] - df_rmsf["WT_Rest_150mM_mean_A"]).round(4)
    df_rmsf["dRMSF_D305N_minus_WT150"] = (df_rmsf["CAPS_D305N_150mM_mean_A"] - df_rmsf["WT_Rest_150mM_mean_A"]).round(4)
    df_rmsf["dRMSF_PKA_minus_KEfflux"] = (df_rmsf["PKA_S295E_60mM_mean_A"] - df_rmsf["WT_KEfflux_60mM_mean_A"]).round(4)

    return df_jobs, df_cond, df_stats, df_rmsf, df_blocks, md_cache


def main() -> None:
    for sub in [
        "01_Executive_Report",
        "02_Publication_Figures_350DPI",
        "03_Master_Tables_and_Statistics",
        "03_Master_Tables_and_Statistics/cached_arrays",
        "04_Analysis_Scripts_CPU_Only",
    ]:
        (OUT_ROOT / sub).mkdir(parents=True, exist_ok=True)

    manifest = json.loads((SIM_ROOT / "p10_manifest.json").read_text(encoding="utf-8"))
    print(f"=== Sim_P10 CPU-Only Analysis Engine (36/36 Jobs) ===")
    print("[1/3] Analyzing Suites P10A (18 CG jobs) & P10C (6 Drug Partitioning jobs)...")
    df_p10a, df_hyst, df_p10c, cg_cache = analyze_calvados_suites(manifest)

    print("[2/3] Analyzing Suite P10B (12 x 15 ns Explicit-Water Human 7ALV MD trajectories)...")
    df_p10b_jobs, df_p10b_cond, df_p10b_stats, df_rmsf, df_p10b_blocks, md_cache = analyze_explicit_md_suite(manifest)

    print("[3/3] Saving master CSV tables, JSON summaries, and cached arrays...")
    df_p10a.to_csv(TABLES_DIR / "Table_S1_P10A_CALVADOS_Thermodynamics_Convergence.csv", index=False)
    df_hyst.to_csv(TABLES_DIR / "Table_S2_P10A_Slab_vs_Dispersed_Hysteresis.csv", index=False)
    df_p10b_jobs.to_csv(TABLES_DIR / "Table_S3_P10B_ExplicitMD_PerJob_Metrics.csv", index=False)
    df_p10b_cond.to_csv(TABLES_DIR / "Table_S4_P10B_ExplicitMD_Condition_Summary.csv", index=False)
    df_p10b_stats.to_csv(TABLES_DIR / "Table_S5_P10B_ExplicitMD_Inferential_Stats.csv", index=False)
    df_rmsf.to_csv(TABLES_DIR / "Table_S6_P10B_PerResidue_RMSF_472res.csv", index=False)
    df_p10b_blocks.to_csv(TABLES_DIR / "Table_S7_P10B_2p25ns_Block_Metrics.csv", index=False)
    df_p10c.to_csv(TABLES_DIR / "Table_S8_P10C_Drug_Partitioning_Thermodynamics.csv", index=False)

    # Master unified 36-job table
    live_df = pd.read_csv(SIM_ROOT / "LIVE_SIM_P10_NLRP3_SUMMARY.csv")
    live_df.to_csv(TABLES_DIR / "Table_S0_Master_36Job_Campaign_Audit.csv", index=False)

    np.savez_compressed(CACHE_DIR / "p10_cg_analysis_cache.npz", **cg_cache)
    np.savez_compressed(CACHE_DIR / "p10_md_analysis_cache.npz", **md_cache)

    # Print crisp executive digest to stdout
    print("\n--- HYSTERESIS SUMMARY (7 Matched Slab-vs-Dispersed Pairs) ---")
    print(df_hyst[["condition_pair", "c_dense_slab", "c_dense_disp", "hyst_c_dense_pct", "r_NA_slab", "r_NA_disp", "hyst_r_NA_pct", "c_dil_disp"]].to_string(index=False))

    print("\n--- P10B CONDITION SUMMARY ---")
    print(df_p10b_cond[["condition", "n_replicates", "rmsd_eq_A_mean", "rmsd_eq_A_SEM", "rmsf_FISNA_A_mean", "rmsf_FISNA_A_SEM", "R351_E629_mean_A_mean", "R351_E629_mean_A_SEM", "A228_F575_mean_A_mean", "occ_A228_F575_le4A_pct_mean"]].to_string(index=False))

    print("\n--- P10B KEY INFERENTIAL COMPARISONS ---")
    print(df_p10b_stats[["comparison", "metric", "delta_A_minus_B", "rep_hedges_g", "rep_welch_p", "block_hedges_g", "block_MWU_p"]].to_string(index=False))

    print("\n--- P10C DRUG PARTITIONING THERMODYNAMICS ---")
    print(df_p10c[["drug_name", "charge_Q", "Kp_mean", "Kp_SEM", "dG_tr_kcal_mol", "dG_tr_SEM", "f_drug_core40", "tau_influx_ns", "r_Drug_NLRP3", "fold_vs_HCQ"]].to_string(index=False))

    print("\n--- TOP 12 MOST MOBILIZED RESIDUES IN FISNA+NACHT (CAPS R262W vs WT 150mM) ---")
    top_rw = df_rmsf.sort_values("dRMSF_R262W_minus_WT150", ascending=False).head(12)
    print(top_rw[["resid", "resname", "domain", "WT_Rest_150mM_mean_A", "WT_KEfflux_60mM_mean_A", "CAPS_R262W_150mM_mean_A", "PKA_S295E_60mM_mean_A", "dRMSF_R262W_minus_WT150"]].to_string(index=False))

    print("\n=== ALL CPU-ONLY ANALYSES & MASTER TABLES SAVED SUCCESSFULLY ===")


if __name__ == "__main__":
    main()
