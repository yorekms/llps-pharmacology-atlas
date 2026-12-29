#!/usr/bin/env python3
"""
Sim_P15 CPU-Only Deep Analysis Script 01:
Complete CALVADOS-2 CG Condensate Physics, Bidirectional Convergence, PolyQ c_sat Ladder,
PRKAR1A/FLC Dissolution, Drug-Partitioning & Statistical Inference (24 CG Jobs: P15A + P15C).

STRICTLY 100% CPU-ONLY (NumPy / SciPy / Pandas). Zero GPU usage.
"""
from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import optimize, stats

ROOT = Path(r"Z:\Matt\Sim_P15_PRKAR1A_PKA_and_AR_PolyQ_Clinical_Atlas")
MANIFEST_PATH = ROOT / "p15_manifest.json"
RESULTS_DIR = ROOT / "results"
OUT_BASE = ROOT / "01_COMPLETE_ANALYSIS_AND_FIGURES"
OUT_TABLES = OUT_BASE / "03_Master_Tables_and_Statistics"
OUT_TABLES.mkdir(parents=True, exist_ok=True)

# Exact CALVADOS-2 parameters from run_p15_prkar1a_ar_campaign.py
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
    "e": (0.610, 0.760, 232.2, 0.0),
    "u": (0.600, 0.710, 197.7, 0.0),
    "t": (0.600, 0.790, 185.8, +0.5),
    "a": (0.560, 0.320, 172.6, -0.5),
    "z": (0.590, 0.740, 223.2, -0.5),
    "h": (0.610, 0.730, 223.2, +0.5),
}

RT_KCAL = 1.987204259e-3 * 310.15  # 0.616331 kcal/mol at 310.15 K


def compute_physical_debye(temp_k: float = 310.15, ionic_m: float = 0.15) -> dict[str, float]:
    eps_r = 5321.0 / temp_k + 233.76 - 0.9297 * temp_k + 0.001417 * temp_k**2 - 8.292e-7 * temp_k**3
    bjerrum_nm = (
        1.602176634e-19**2
        / (4.0 * math.pi * 8.8541878128e-12 * eps_r * 1.380649e-23 * temp_k)
        * 1e9
    )
    k_dh_nm_inv = math.sqrt(8.0 * math.pi * bjerrum_nm * ionic_m * 6.02214076e23 * 1e-24)
    return {
        "temperature_K": temp_k,
        "ionic_M": ionic_m,
        "eps_r": round(eps_r, 4),
        "bjerrum_nm": round(bjerrum_nm, 4),
        "kappa_dh_nm_inv": round(k_dh_nm_inv, 4),
        "lambda_D_nm": round(1.0 / k_dh_nm_inv, 4),
    }


def residue_charge_hh(aa: str, ph: float = 7.4) -> float:
    entry = CALVADOS2_AA.get(aa, CALVADOS2_AA["S"])
    if entry[3] is not None:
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


def sequence_biophysics(name: str, seq: str, valency: int = 1, ph: float = 7.4) -> dict[str, Any]:
    L = len(seq)
    qs = np.array([residue_charge_hh(c, ph) for c in seq], dtype=float)
    lams = np.array([CALVADOS2_AA.get(c, CALVADOS2_AA["S"])[1] for c in seq], dtype=float)
    sigs = np.array([CALVADOS2_AA.get(c, CALVADOS2_AA["S"])[0] for c in seq], dtype=float)
    masses = np.array([CALVADOS2_AA.get(c, CALVADOS2_AA["S"])[2] for c in seq], dtype=float)
    is_prot = L >= 10
    if is_prot:
        if valency == 1:
            qs[0] += 0.5
        qs[-1] -= 0.5
    q_net_arm = float(np.sum(qs))
    q_net_mol = q_net_arm * valency
    f_pos = float(np.sum(qs > 0.25) / L) if is_prot else float(np.sum(qs > 0) / L)
    f_neg = float(np.sum(qs < -0.25) / L) if is_prot else float(np.sum(qs < 0) / L)
    fcr = f_pos + f_neg
    ncpr = q_net_arm / L
    n_aro = sum(1 for c in seq if c in "FYW")
    n_Q = sum(1 for c in seq if c == "Q")
    n_R = sum(1 for c in seq if c == "R")
    n_K = sum(1 for c in seq if c == "K")
    n_DE = sum(1 for c in seq if c in "DE")
    # Sequence Charge Decoration (SCD, Sawle & Ghosh 2015)
    scd = 0.0
    if is_prot and L > 1:
        idx = np.arange(L)
        diff = np.abs(idx[:, None] - idx[None, :])
        triu = np.triu_indices(L, k=1)
        scd = float(np.sum(qs[triu[0]] * qs[triu[1]] * np.sqrt(diff[triu])) / L)
    return {
        "species": name,
        "is_protein": is_prot,
        "length_arm": L,
        "valency": valency,
        "mw_kDa_mol": round(float(np.sum(masses) * valency + (420.0 * valency if valency > 1 else 0.0)) / 1000.0, 3),
        "Q_net_arm": round(q_net_arm, 3),
        "Q_net_mol": round(q_net_mol, 3),
        "NCPR": round(ncpr, 4),
        "FCR": round(fcr, 4),
        "f_pos": round(f_pos, 4),
        "f_neg": round(f_neg, 4),
        "n_FYW": n_aro,
        "f_aro": round(n_aro / L, 4),
        "n_Q": n_Q,
        "f_Q": round(n_Q / L, 4),
        "n_R": n_R,
        "n_K": n_K,
        "n_DE": n_DE,
        "mean_lambda": round(float(np.mean(lams)), 4),
        "mean_sigma_nm": round(float(np.mean(sigs)), 4),
        "SCD": round(scd, 4),
    }


def fit_tanh_profile(z_nm: np.ndarray, rho: np.ndarray, lz_nm: float) -> dict[str, float]:
    """Symmetric slab hyperbolic tangent fit: rho(z) = c_dil + 0.5*(c_den-c_dil)*(1 - tanh((|z-z0|-R)/w))."""
    z_sym = np.abs(z_nm - 0.5 * lz_nm)

    def model(zs: np.ndarray, c_dil: float, c_den: float, r_half: float, w: float) -> np.ndarray:
        return c_dil + 0.5 * (c_den - c_dil) * (1.0 - np.tanh((zs - r_half) / max(0.5, w)))

    c_dil0 = max(0.1, float(np.percentile(rho, 15)))
    c_den0 = max(c_dil0 + 1.0, float(np.percentile(rho, 90)))
    try:
        popt, _ = optimize.curve_fit(
            model,
            z_sym,
            rho,
            p0=[c_dil0, c_den0, 0.22 * lz_nm, 4.0],
            bounds=([0.0, 0.0, 2.0, 0.5], [1000.0, 1000.0, 0.45 * lz_nm, 30.0]),
            maxfev=8000,
        )
        pred = model(z_sym, *popt)
        ss_res = float(np.sum((rho - pred) ** 2))
        ss_tot = float(np.sum((rho - np.mean(rho)) ** 2))
        r2 = 1.0 - ss_res / max(1e-12, ss_tot)
        return {
            "tanh_c_dil": round(float(popt[0]), 3),
            "tanh_c_den": round(float(popt[1]), 3),
            "tanh_halfwidth_nm": round(float(popt[2]), 2),
            "tanh_width_nm": round(float(popt[3]), 2),
            "tanh_R2": round(r2, 4),
        }
    except Exception:
        return {
            "tanh_c_dil": np.nan,
            "tanh_c_den": np.nan,
            "tanh_halfwidth_nm": np.nan,
            "tanh_width_nm": np.nan,
            "tanh_R2": np.nan,
        }


def hedges_g(x: np.ndarray, y: np.ndarray) -> float:
    nx, ny = len(x), len(y)
    if nx < 2 or ny < 2:
        return float("nan")
    vx = float(np.var(x, ddof=1))
    vy = float(np.var(y, ddof=1))
    sp = math.sqrt(((nx - 1) * vx + (ny - 1) * vy) / max(1, nx + ny - 2))
    if sp < 1e-12:
        return 0.0
    d = (float(np.mean(x)) - float(np.mean(y))) / sp
    df = nx + ny - 2
    J = 1.0 - 3.0 / max(1.0, 4.0 * df - 1.0)
    return float(d * J)


def block_stats_for_species(arr: np.ndarray, scaffold_mean: np.ndarray, z_bins: int = 80) -> dict[str, Any]:
    """Compute equilibrated (second half, frames 50..99) box-centered AND scaffold-masked metrics + 5-block arrays."""
    n_frames = arr.shape[0]
    eq = arr[max(0, n_frames // 2) :]  # 50 frames (1.5M-3.0M steps)
    mean_p = np.mean(eq, axis=0)
    sem_p = np.std(eq, axis=0, ddof=1) / math.sqrt(len(eq))

    core_sl = slice(int(z_bins * 0.42), int(z_bins * 0.58))
    core40_sl = slice(int(z_bins * 0.30), int(z_bins * 0.70))
    dil_idx = np.r_[0 : int(z_bins * 0.18), int(z_bins * 0.82) : z_bins]
    rim_idx = np.r_[int(z_bins * 0.24) : int(z_bins * 0.38), int(z_bins * 0.62) : int(z_bins * 0.76)]

    c_core = float(np.mean(mean_p[core_sl]))
    c_dil_raw = float(np.mean(mean_p[dil_idx]))
    c_rim = float(np.mean(mean_p[rim_idx]))
    c_dil = max(0.02, c_dil_raw)
    kp_box = c_core / c_dil
    f_core40 = float(np.sum(mean_p[core40_sl]) / max(1e-8, np.sum(mean_p)))
    rim_to_core = c_rim / max(1e-6, c_core)
    dg_box = -RT_KCAL * math.log(max(1e-6, kp_box))

    # Scaffold-masked top-20% vs bottom-35% z-bins (invariant to slight off-center slab drift or broad slabs)
    order = np.argsort(scaffold_mean)
    n_dil_m = int(round(0.35 * z_bins))
    n_den_m = int(round(0.20 * z_bins))
    scaf_dil_idx = order[:n_dil_m]
    scaf_den_idx = order[-n_den_m:]

    c_den_scaf = float(np.mean(mean_p[scaf_den_idx]))
    c_dil_scaf = float(np.mean(mean_p[scaf_dil_idx]))
    kp_scaf = c_den_scaf / max(0.02, c_dil_scaf)
    dg_scaf = -RT_KCAL * math.log(max(1e-6, kp_scaf))

    # 5-block statistics (10 frames per block = 300k steps per block)
    blocks = np.array_split(eq, 5)
    b_kp_box = np.array([float(np.mean(b[:, core_sl])) / max(0.02, float(np.mean(b[:, dil_idx]))) for b in blocks])
    b_cdil_raw = np.array([float(np.mean(b[:, dil_idx])) for b in blocks])
    b_f40 = np.array([float(np.sum(np.mean(b, axis=0)[core40_sl]) / max(1e-8, np.sum(np.mean(b, axis=0)))) for b in blocks])
    b_kp_scaf = np.array([float(np.mean(b[:, scaf_den_idx])) / max(0.02, float(np.mean(b[:, scaf_dil_idx]))) for b in blocks])
    b_dg_box = -RT_KCAL * np.log(np.maximum(1e-6, b_kp_box))
    b_dg_scaf = -RT_KCAL * np.log(np.maximum(1e-6, b_kp_scaf))

    # Full time-series (100 frames) for kinetics
    ts_kp = np.array([float(np.mean(arr[i, core_sl])) / max(0.02, float(np.mean(arr[i, dil_idx]))) for i in range(n_frames)])
    ts_f40 = np.array([float(np.sum(arr[i, core40_sl]) / max(1e-8, np.sum(arr[i]))) for i in range(n_frames)])
    ts_cdil = np.array([float(np.mean(arr[i, dil_idx])) for i in range(n_frames)])

    # Slab order parameter O = (c_max - c_min) / (c_max + c_min) using core vs dil
    slab_O = (c_core - c_dil_raw) / max(1e-8, c_core + c_dil_raw)

    return {
        "c_dense": round(c_core, 3),
        "c_dil_raw": round(c_dil_raw, 4),
        "c_dil_raw_SEM": round(float(np.std(b_cdil_raw, ddof=1) / math.sqrt(len(b_cdil_raw))), 4),
        "c_rim": round(c_rim, 3),
        "RimToCore": round(rim_to_core, 3),
        "Kp_box": round(kp_box, 3),
        "Kp_box_SEM": round(float(np.std(b_kp_box, ddof=1) / math.sqrt(len(b_kp_box))), 3),
        "dG_box_kcal_mol": round(dg_box, 4),
        "dG_box_SEM": round(float(np.std(b_dg_box, ddof=1) / math.sqrt(len(b_dg_box))), 4),
        "f_core40": round(f_core40, 4),
        "f_core40_SEM": round(float(np.std(b_f40, ddof=1) / math.sqrt(len(b_f40))), 4),
        "c_den_scaf": round(c_den_scaf, 3),
        "c_dil_scaf": round(c_dil_scaf, 4),
        "Kp_scaf": round(kp_scaf, 3),
        "Kp_scaf_SEM": round(float(np.std(b_kp_scaf, ddof=1) / math.sqrt(len(b_kp_scaf))), 3),
        "dG_scaf_kcal_mol": round(dg_scaf, 4),
        "dG_scaf_SEM": round(float(np.std(b_dg_scaf, ddof=1) / math.sqrt(len(b_dg_scaf))), 4),
        "slab_order_O": round(slab_O, 4),
        "mean_profile": mean_p,
        "sem_profile": sem_p,
        "b_kp_box": b_kp_box,
        "b_cdil_raw": b_cdil_raw,
        "b_f40": b_f40,
        "b_kp_scaf": b_kp_scaf,
        "b_dg_box": b_dg_box,
        "b_dg_scaf": b_dg_scaf,
        "ts_kp": ts_kp,
        "ts_f40": ts_f40,
        "ts_cdil": ts_cdil,
    }


def main() -> None:
    manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    debye_check = compute_physical_debye(310.15, 0.15)
    print("=" * 80)
    print("SIM_P15 CPU-ONLY CG CONDENSATE ANALYSIS (24 JOBS: P15A + P15C)")
    print("Debye-Huckel Audit:", debye_check)
    print("=" * 80)

    # 1. Sequence & probe biophysics catalog
    seen_sp: dict[str, dict[str, Any]] = {}
    for job in manifest["jobs"]:
        if "calvados" not in job["engine"]:
            continue
        for c in job["params"]["components"]:
            key = f"{c['name']}_v{c.get('oligomer_valency', 1)}"
            if key not in seen_sp:
                seen_sp[key] = sequence_biophysics(c["name"], c["sequence"], int(c.get("oligomer_valency", 1)), float(job["params"].get("pH", 7.4)))
    df_seq = pd.DataFrame(list(seen_sp.values()))
    df_seq.to_csv(OUT_TABLES / "TableS1_Sequence_and_Probe_Biophysics.csv", index=False)

    # 2. Analyze every CG job & every species
    job_rows: list[dict[str, Any]] = []
    all_species_rows: list[dict[str, Any]] = []
    block_store: dict[str, dict[str, dict[str, np.ndarray]]] = {}
    profile_store: dict[str, Any] = {}

    for job in manifest["jobs"]:
        if "calvados" not in job["engine"]:
            continue
        jid = job["job_id"]
        suite = job["suite"]
        params = job["params"]
        jdir = RESULTS_DIR / jid
        res = json.loads((jdir / "result_summary.json").read_text(encoding="utf-8"))
        npz = np.load(jdir / "species_z_profiles.npz")
        lz_nm = float(npz["lz_nm"])
        z_bins = 80
        z_nm = (np.arange(z_bins) + 0.5) * (lz_nm / z_bins)

        comp_names = [c["name"] for c in params["components"]]
        focal = params["focal_species"]
        scaffold = params["scaffold_species"]

        # Precompute mean scaffold profile for scaffold-masked metrics
        scaf_arr = np.asarray(npz[scaffold], dtype=float)
        scaf_mean = np.mean(scaf_arr[len(scaf_arr) // 2 :], axis=0)

        sp_stats: dict[str, dict[str, Any]] = {}
        block_store[jid] = {}
        profile_store[jid] = {"lz_nm": lz_nm, "z_nm": z_nm.tolist(), "species": {}}

        for comp in params["components"]:
            nm = comp["name"]
            arr = np.asarray(npz[nm], dtype=float)
            st = block_stats_for_species(arr, scaf_mean, z_bins=z_bins)
            tf = fit_tanh_profile(z_nm, st["mean_profile"], lz_nm)
            sp_stats[nm] = {**st, **tf}
            block_store[jid][nm] = {
                "b_kp_box": st["b_kp_box"],
                "b_cdil_raw": st["b_cdil_raw"],
                "b_f40": st["b_f40"],
                "b_kp_scaf": st["b_kp_scaf"],
                "b_dg_box": st["b_dg_box"],
                "b_dg_scaf": st["b_dg_scaf"],
            }
            profile_store[jid]["species"][nm] = {
                "mean": np.round(st["mean_profile"], 4).tolist(),
                "sem": np.round(st["sem_profile"], 4).tolist(),
                "ts_kp": np.round(st["ts_kp"], 4).tolist(),
                "ts_f40": np.round(st["ts_f40"], 4).tolist(),
                "ts_cdil": np.round(st["ts_cdil"], 4).tolist(),
            }
            all_species_rows.append({
                "job_id": jid,
                "suite": suite,
                "init_geometry": params["init_geometry"],
                "species": nm,
                "is_focal": nm == focal,
                "is_scaffold": nm == scaffold,
                "n_molecules": comp["n_molecules"],
                "valency": comp.get("oligomer_valency", 1),
                "c_dense_mg_mL": st["c_dense"],
                "c_dil_raw_mg_mL": st["c_dil_raw"],
                "c_dil_raw_SEM": st["c_dil_raw_SEM"],
                "Kp_box": st["Kp_box"],
                "Kp_box_SEM": st["Kp_box_SEM"],
                "dG_box_kcal_mol": st["dG_box_kcal_mol"],
                "dG_box_SEM": st["dG_box_SEM"],
                "f_core40": st["f_core40"],
                "f_core40_SEM": st["f_core40_SEM"],
                "RimToCore": st["RimToCore"],
                "Kp_scaf": st["Kp_scaf"],
                "Kp_scaf_SEM": st["Kp_scaf_SEM"],
                "dG_scaf_kcal_mol": st["dG_scaf_kcal_mol"],
                "dG_scaf_SEM": st["dG_scaf_SEM"],
                "slab_order_O": st["slab_order_O"],
                **tf,
            })

        # Pairwise spatial correlations across all species
        r_pairs: dict[str, float] = {}
        for i in range(len(comp_names)):
            for j in range(i + 1, len(comp_names)):
                p0 = sp_stats[comp_names[i]]["mean_profile"]
                p1 = sp_stats[comp_names[j]]["mean_profile"]
                r_val = float(np.corrcoef(p0, p1)[0, 1]) if (np.std(p0) > 1e-9 and np.std(p1) > 1e-9) else np.nan
                r_pairs[f"{comp_names[i]}_vs_{comp_names[j]}"] = round(r_val, 4)

        r_focal_scaf = np.nan
        if focal != scaffold:
            p0, p1 = sp_stats[focal]["mean_profile"], sp_stats[scaffold]["mean_profile"]
            r_focal_scaf = round(float(np.corrcoef(p0, p1)[0, 1]), 4)

        r_focal_partner = np.nan
        partner_name = ""
        if len(comp_names) >= 3:
            # P15C: [scaffold, partner, drug]
            partner_name = comp_names[1]
            p0, p1 = sp_stats[focal]["mean_profile"], sp_stats[partner_name]["mean_profile"]
            r_focal_partner = round(float(np.corrcoef(p0, p1)[0, 1]), 4)
        elif len(comp_names) == 2:
            other = [c for c in comp_names if c != focal][0]
            partner_name = other
            p0, p1 = sp_stats[focal]["mean_profile"], sp_stats[other]["mean_profile"]
            r_focal_partner = round(float(np.corrcoef(p0, p1)[0, 1]), 4)

        f_st = sp_stats[focal]
        s_st = sp_stats[scaffold]

        # Sanity verification against runner result_summary.json
        assert abs(f_st["Kp_box"] - float(res["Kp_focal"])) < 0.01, f"Kp mismatch in {jid}: {f_st['Kp_box']} vs {res['Kp_focal']}"
        assert abs(float(res["debye_length_nm"]) - 0.7785) < 0.001, f"Debye mismatch in {jid}"

        job_rows.append({
            "job_id": jid,
            "suite": suite,
            "init_geometry": params["init_geometry"],
            "particle_count": res["particle_count"],
            "ionic_M": res["ionic_M"],
            "debye_length_nm": res["debye_length_nm"],
            "elapsed_min": res["elapsed_min"],
            "scaffold_species": scaffold,
            "focal_species": focal,
            "partner_species": partner_name,
            "Kp_focal": f_st["Kp_box"],
            "Kp_focal_SEM": f_st["Kp_box_SEM"],
            "dG_focal_kcal_mol": f_st["dG_box_kcal_mol"],
            "dG_focal_SEM": f_st["dG_box_SEM"],
            "c_dense_focal_mg_mL": f_st["c_dense"],
            "c_dil_raw_focal_mg_mL": f_st["c_dil_raw"],
            "c_dil_raw_focal_SEM": f_st["c_dil_raw_SEM"],
            "f_core40_focal": f_st["f_core40"],
            "f_core40_focal_SEM": f_st["f_core40_SEM"],
            "Kp_focal_scaf": f_st["Kp_scaf"],
            "Kp_focal_scaf_SEM": f_st["Kp_scaf_SEM"],
            "dG_focal_scaf_kcal_mol": f_st["dG_scaf_kcal_mol"],
            "RimToCore_focal": f_st["RimToCore"],
            "Kp_scaffold": s_st["Kp_box"],
            "Kp_scaffold_SEM": s_st["Kp_box_SEM"],
            "c_dil_raw_scaffold_mg_mL": s_st["c_dil_raw"],
            "f_core40_scaffold": s_st["f_core40"],
            "r_coloc_runner_sp0_sp1": res.get("r_coloc", np.nan),
            "r_focal_scaffold": r_focal_scaf,
            "r_focal_partner": r_focal_partner,
            "r_all_pairs_json": json.dumps(r_pairs),
            "worker_id": res.get("worker_id", ""),
        })

    df_cg = pd.DataFrame(job_rows)
    df_all_sp = pd.DataFrame(all_species_rows)
    df_cg.to_csv(OUT_TABLES / "Table1_Master_CG_Condensate_and_DrugPart_Summary.csv", index=False)
    df_all_sp.to_csv(OUT_TABLES / "TableS2_AllSpecies_Interface_and_Tanh_Fits.csv", index=False)

    # 3. Table 2: Bidirectional Slab vs Dispersed Convergence (9 P15A conditions)
    p15a_pairs = [
        ("PRKAR1A WT + PKA-Ca (RIa)", "P15A_01_PRKAR1A_RIa_PKACa_WT_slab", "P15A_02_PRKAR1A_RIa_PKACa_WT_disp", "PRKAR1A_RIa"),
        ("PRKAR1A cAMP-Activated + PKA-Ca", "P15A_03_PRKAR1A_cAMP_Activated_slab", "P15A_04_PRKAR1A_cAMP_Activated_disp", "PRKAR1A_cAMP"),
        ("FLC Oncofusion: DNAJB1-PRKACA (focal)", "P15A_05_PRKAR1A_DNAJB1_PRKACA_FLC_slab", "P15A_06_PRKAR1A_DNAJB1_PRKACA_FLC_disp", "DNAJB1_PRKACA"),
        ("FLC Oncofusion: PRKAR1A RIa (scaffold)", "P15A_05_PRKAR1A_DNAJB1_PRKACA_FLC_slab", "P15A_06_PRKAR1A_DNAJB1_PRKACA_FLC_disp", "PRKAR1A_RIa"),
        ("PRKAR1A Carney Monomer + PKA-Ca", "P15A_07_PRKAR1A_Carney_Monomer_slab", "P15A_08_PRKAR1A_Carney_Monomer_disp", "PRKAR1A_Carney"),
        ("AR NTD 19Q (AFR Ancestry)", "P15A_09_AR_NTD_19Q_AFR_slab", "P15A_10_AR_NTD_19Q_AFR_disp", "AR_NTD_19Q"),
        ("AR NTD 24Q (EAS Ancestry)", "P15A_11_AR_NTD_24Q_EAS_slab", "P15A_12_AR_NTD_24Q_EAS_disp", "AR_NTD_24Q"),
        ("AR NTD 46Q (SBMA Pathogenic)", "P15A_13_AR_NTD_46Q_SBMA_slab", "P15A_14_AR_NTD_46Q_SBMA_disp", "AR_NTD_46Q"),
        ("AR 24Q + MED1 IDR (MED1 focal)", "P15A_15_AR_24Q_MED1_CoCond_slab", "P15A_16_AR_24Q_MED1_CoCond_disp", "MED1_IDR"),
        ("AR 24Q + MED1 IDR (AR 24Q scaffold)", "P15A_15_AR_24Q_MED1_CoCond_slab", "P15A_16_AR_24Q_MED1_CoCond_disp", "AR_NTD_24Q"),
        ("Kill-Switch AR 46Q Aro2A", "P15A_17_KillSwitch_AR_46Q_Aro2A_slab", "P15A_18_KillSwitch_AR_46Q_Aro2A_disp", "AR_NTD_46Q_Aro2A"),
    ]
    conv_rows = []
    sp_idx = df_all_sp.set_index(["job_id", "species"])
    for label, j_sl, j_dp, sp in p15a_pairs:
        rs = sp_idx.loc[(j_sl, sp)]
        rd = sp_idx.loc[(j_dp, sp)]
        ddg_hyst = abs(float(rs["dG_box_kcal_mol"]) - float(rd["dG_box_kcal_mol"]))
        cdil_ratio = float(rs["c_dil_raw_mg_mL"]) / max(1e-6, float(rd["c_dil_raw_mg_mL"]))
        conv_rows.append({
            "condition": label,
            "species": sp,
            "slab_job": j_sl,
            "disp_job": j_dp,
            "Kp_slab": rs["Kp_box"],
            "Kp_slab_SEM": rs["Kp_box_SEM"],
            "Kp_disp": rd["Kp_box"],
            "Kp_disp_SEM": rd["Kp_box_SEM"],
            "Kp_bidirectional_mean": round(0.5 * (float(rs["Kp_box"]) + float(rd["Kp_box"])), 3),
            "c_dil_slab_mg_mL": rs["c_dil_raw_mg_mL"],
            "c_dil_disp_mg_mL": rd["c_dil_raw_mg_mL"],
            "c_dil_bidirectional_mean": round(0.5 * (float(rs["c_dil_raw_mg_mL"]) + float(rd["c_dil_raw_mg_mL"])), 3),
            "c_dil_slab_to_disp_ratio": round(cdil_ratio, 3),
            "f_core40_slab": rs["f_core40"],
            "f_core40_disp": rd["f_core40"],
            "dG_slab_kcal_mol": rs["dG_box_kcal_mol"],
            "dG_disp_kcal_mol": rd["dG_box_kcal_mol"],
            "abs_ddG_hysteresis_kcal_mol": round(ddg_hyst, 4),
            "converged_within_0p35_kcal": ddg_hyst <= 0.35,
        })
    df_conv = pd.DataFrame(conv_rows)
    df_conv.to_csv(OUT_TABLES / "Table2_P15A_Slab_vs_Dispersed_Convergence.csv", index=False)

    # 4. Table 3: Block-level CG Hypothesis Tests & Effect Sizes (n=5 blocks each, or pooled slab+disp n=10 blocks)
    def run_cg_test(name: str, j1: str, s1: str, j2: str, s2: str, metric_key: str, label_metric: str, pooled_pair: tuple[str, str] | None = None) -> dict[str, Any]:
        x = block_store[j1][s1][metric_key]
        y = block_store[j2][s2][metric_key]
        if pooled_pair is not None:
            j1b, j2b = pooled_pair
            x = np.concatenate([x, block_store[j1b][s1][metric_key]])
            y = np.concatenate([y, block_store[j2b][s2][metric_key]])
        t_stat, p_welch = stats.ttest_ind(x, y, equal_var=False)
        u_stat, p_mwu = stats.mannwhitneyu(x, y, alternative="two-sided")
        g = hedges_g(x, y)
        return {
            "contrast": name,
            "metric": label_metric,
            "n_blocks_A": len(x),
            "n_blocks_B": len(y),
            "mean_A": round(float(np.mean(x)), 4),
            "sd_A": round(float(np.std(x, ddof=1)), 4),
            "mean_B": round(float(np.mean(y)), 4),
            "sd_B": round(float(np.std(y, ddof=1)), 4),
            "delta_A_minus_B": round(float(np.mean(x) - np.mean(y)), 4),
            "ratio_A_over_B": round(float(np.mean(x) / max(1e-9, np.mean(y))), 4),
            "welch_t": round(float(t_stat), 3),
            "p_welch_block": float(f"{p_welch:.3e}"),
            "p_mwu_block": float(f"{p_mwu:.3e}"),
            "hedges_g": round(g, 3),
        }

    cg_tests = [
        # PRKAR1A / FLC / Carney axis
        run_cg_test("RIa WT vs FLC (DNAJB1-PRKACA focal) [Slab]", "P15A_01_PRKAR1A_RIa_PKACa_WT_slab", "PRKAR1A_RIa", "P15A_05_PRKAR1A_DNAJB1_PRKACA_FLC_slab", "DNAJB1_PRKACA", "b_kp_box", "Kp_box"),
        run_cg_test("RIa WT vs FLC (DNAJB1-PRKACA focal) [Disp]", "P15A_02_PRKAR1A_RIa_PKACa_WT_disp", "PRKAR1A_RIa", "P15A_06_PRKAR1A_DNAJB1_PRKACA_FLC_disp", "DNAJB1_PRKACA", "b_kp_box", "Kp_box"),
        run_cg_test("RIa WT vs FLC (RIa scaffold itself) [Slab]", "P15A_01_PRKAR1A_RIa_PKACa_WT_slab", "PRKAR1A_RIa", "P15A_05_PRKAR1A_DNAJB1_PRKACA_FLC_slab", "PRKAR1A_RIa", "b_kp_box", "Kp_box"),
        run_cg_test("RIa WT vs FLC (RIa scaffold itself) [Pooled Slab+Disp]", "P15A_01_PRKAR1A_RIa_PKACa_WT_slab", "PRKAR1A_RIa", "P15A_05_PRKAR1A_DNAJB1_PRKACA_FLC_slab", "PRKAR1A_RIa", "b_kp_box", "Kp_box", ("P15A_02_PRKAR1A_RIa_PKACa_WT_disp", "P15A_06_PRKAR1A_DNAJB1_PRKACA_FLC_disp")),
        run_cg_test("RIa WT vs FLC (f_core40 focal) [Pooled Slab+Disp]", "P15A_01_PRKAR1A_RIa_PKACa_WT_slab", "PRKAR1A_RIa", "P15A_05_PRKAR1A_DNAJB1_PRKACA_FLC_slab", "DNAJB1_PRKACA", "b_f40", "f_core40", ("P15A_02_PRKAR1A_RIa_PKACa_WT_disp", "P15A_06_PRKAR1A_DNAJB1_PRKACA_FLC_disp")),
        run_cg_test("RIa WT vs Carney Monomer [Disp]", "P15A_02_PRKAR1A_RIa_PKACa_WT_disp", "PRKAR1A_RIa", "P15A_08_PRKAR1A_Carney_Monomer_disp", "PRKAR1A_Carney", "b_kp_box", "Kp_box"),
        run_cg_test("RIa WT vs Carney Monomer [Pooled Slab+Disp]", "P15A_01_PRKAR1A_RIa_PKACa_WT_slab", "PRKAR1A_RIa", "P15A_07_PRKAR1A_Carney_Monomer_slab", "PRKAR1A_Carney", "b_kp_box", "Kp_box", ("P15A_02_PRKAR1A_RIa_PKACa_WT_disp", "P15A_08_PRKAR1A_Carney_Monomer_disp")),
        run_cg_test("RIa WT vs cAMP-Activated [Slab]", "P15A_01_PRKAR1A_RIa_PKACa_WT_slab", "PRKAR1A_RIa", "P15A_03_PRKAR1A_cAMP_Activated_slab", "PRKAR1A_cAMP", "b_kp_box", "Kp_box"),
        run_cg_test("PKA-Ca WT vs DNAJB1-PRKACA FLC partner recruitment [Slab]", "P15A_05_PRKAR1A_DNAJB1_PRKACA_FLC_slab", "DNAJB1_PRKACA", "P15A_01_PRKAR1A_RIa_PKACa_WT_slab", "PRKACA_WT", "b_kp_box", "Kp_box"),
        # AR PolyQ ladder & Aro2A kill-switch
        run_cg_test("AR 24Q (EAS) vs 19Q (AFR) [Slab Kp]", "P15A_11_AR_NTD_24Q_EAS_slab", "AR_NTD_24Q", "P15A_09_AR_NTD_19Q_AFR_slab", "AR_NTD_19Q", "b_kp_box", "Kp_box"),
        run_cg_test("AR 46Q (SBMA) vs 19Q (AFR) [Pooled Slab+Disp Kp]", "P15A_13_AR_NTD_46Q_SBMA_slab", "AR_NTD_46Q", "P15A_09_AR_NTD_19Q_AFR_slab", "AR_NTD_19Q", "b_kp_box", "Kp_box", ("P15A_14_AR_NTD_46Q_SBMA_disp", "P15A_10_AR_NTD_19Q_AFR_disp")),
        run_cg_test("AR 46Q (SBMA) vs 19Q (AFR) [Slab c_dil_raw]", "P15A_13_AR_NTD_46Q_SBMA_slab", "AR_NTD_46Q", "P15A_09_AR_NTD_19Q_AFR_slab", "AR_NTD_19Q", "b_cdil_raw", "c_dil_raw_mg_mL"),
        run_cg_test("AR 46Q (SBMA) vs 19Q (AFR) [Disp c_dil_raw]", "P15A_14_AR_NTD_46Q_SBMA_disp", "AR_NTD_46Q", "P15A_10_AR_NTD_19Q_AFR_disp", "AR_NTD_19Q", "b_cdil_raw", "c_dil_raw_mg_mL"),
        run_cg_test("AR 46Q (SBMA) vs 19Q (AFR) [Pooled Slab+Disp c_dil_raw]", "P15A_13_AR_NTD_46Q_SBMA_slab", "AR_NTD_46Q", "P15A_09_AR_NTD_19Q_AFR_slab", "AR_NTD_19Q", "b_cdil_raw", "c_dil_raw_mg_mL", ("P15A_14_AR_NTD_46Q_SBMA_disp", "P15A_10_AR_NTD_19Q_AFR_disp")),
        run_cg_test("AR 46Q vs Aro2A Kill-Switch [Slab Kp]", "P15A_13_AR_NTD_46Q_SBMA_slab", "AR_NTD_46Q", "P15A_17_KillSwitch_AR_46Q_Aro2A_slab", "AR_NTD_46Q_Aro2A", "b_kp_box", "Kp_box"),
        run_cg_test("AR 46Q vs Aro2A Kill-Switch [Slab c_dil_raw]", "P15A_13_AR_NTD_46Q_SBMA_slab", "AR_NTD_46Q", "P15A_17_KillSwitch_AR_46Q_Aro2A_slab", "AR_NTD_46Q_Aro2A", "b_cdil_raw", "c_dil_raw_mg_mL"),
        run_cg_test("AR 46Q vs Aro2A Kill-Switch [Pooled Slab+Disp c_dil_raw]", "P15A_13_AR_NTD_46Q_SBMA_slab", "AR_NTD_46Q", "P15A_17_KillSwitch_AR_46Q_Aro2A_slab", "AR_NTD_46Q_Aro2A", "b_cdil_raw", "c_dil_raw_mg_mL", ("P15A_14_AR_NTD_46Q_SBMA_disp", "P15A_18_KillSwitch_AR_46Q_Aro2A_disp")),
        # P15C Drug partitioning contrasts
        run_cg_test("P15C AR/MED1: Tamoxifen (+1) vs Enzalutamide (0) [Kp_box]", "P15C_03_DrugPart_Tamoxifen_Cat1_in_AR_MED1", "Tamoxifen_Cat1", "P15C_01_DrugPart_Enzalutamide_in_AR_MED1", "Enzalutamide_Q0", "b_kp_box", "Kp_box"),
        run_cg_test("P15C AR/MED1: EPI-001 (0) vs Enzalutamide (0) [Kp_box]", "P15C_02_DrugPart_EPI001_in_AR_MED1", "EPI001_Q0", "P15C_01_DrugPart_Enzalutamide_in_AR_MED1", "Enzalutamide_Q0", "b_kp_box", "Kp_box"),
        run_cg_test("P15C AR/MED1: Tamoxifen (+1) vs Enzalutamide (0) [Kp_scaf]", "P15C_03_DrugPart_Tamoxifen_Cat1_in_AR_MED1", "Tamoxifen_Cat1", "P15C_01_DrugPart_Enzalutamide_in_AR_MED1", "Enzalutamide_Q0", "b_kp_scaf", "Kp_scaf"),
        run_cg_test("P15C PRKAR1A: H-89 (+1) vs Rp-cAMPS (-1) [Kp_box]", "P15C_06_DrugPart_H89_Cat1_in_PRKAR1A", "H89_Cat1", "P15C_04_DrugPart_RpcAMPS_Anion_in_PRKAR1A", "RpcAMPS_Anion", "b_kp_box", "Kp_box"),
        run_cg_test("P15C PRKAR1A: H-89 (+1) vs Rp-cAMPS (-1) [Kp_scaf]", "P15C_06_DrugPart_H89_Cat1_in_PRKAR1A", "H89_Cat1", "P15C_04_DrugPart_RpcAMPS_Anion_in_PRKAR1A", "RpcAMPS_Anion", "b_kp_scaf", "Kp_scaf"),
        run_cg_test("P15C PRKAR1A: Zatolmilast (-1) vs Rp-cAMPS (-1) [Kp_box]", "P15C_05_DrugPart_Zatolmilast_Anion_in_PRKAR1A", "Zatolmilast_Anion", "P15C_04_DrugPart_RpcAMPS_Anion_in_PRKAR1A", "RpcAMPS_Anion", "b_kp_box", "Kp_box"),
    ]
    df_tests = pd.DataFrame(cg_tests)
    df_tests.to_csv(OUT_TABLES / "Table3_CG_Hypothesis_Tests_and_EffectSizes.csv", index=False)

    # 5. Monotonic PolyQ trend regression (19Q -> 24Q -> 46Q across 30 blocks = 3 lengths x 2 geom x 5 blocks)
    q_vals_all, cdil_all, kp_all, f40_all, dg_all, geom_all = [], [], [], [], [], []
    for q_len, j_sl, j_dp, sp in [
        (19, "P15A_09_AR_NTD_19Q_AFR_slab", "P15A_10_AR_NTD_19Q_AFR_disp", "AR_NTD_19Q"),
        (24, "P15A_11_AR_NTD_24Q_EAS_slab", "P15A_12_AR_NTD_24Q_EAS_disp", "AR_NTD_24Q"),
        (46, "P15A_13_AR_NTD_46Q_SBMA_slab", "P15A_14_AR_NTD_46Q_SBMA_disp", "AR_NTD_46Q"),
    ]:
        for g_lbl, jj in [("slab", j_sl), ("disp", j_dp)]:
            bs = block_store[jj][sp]
            for k in range(len(bs["b_cdil_raw"])):
                q_vals_all.append(q_len)
                cdil_all.append(bs["b_cdil_raw"][k])
                kp_all.append(bs["b_kp_box"][k])
                f40_all.append(bs["b_f40"][k])
                dg_all.append(bs["b_dg_box"][k])
                geom_all.append(g_lbl)
    q_arr = np.array(q_vals_all, dtype=float)
    cdil_arr = np.array(cdil_all, dtype=float)
    kp_arr = np.array(kp_all, dtype=float)
    dg_arr = np.array(dg_all, dtype=float)
    sl_cdil = stats.linregress(q_arr, cdil_arr)
    rho_cdil, p_rho_cdil = stats.spearmanr(q_arr, cdil_arr)
    sl_kp = stats.linregress(q_arr, kp_arr)
    rho_kp, p_rho_kp = stats.spearmanr(q_arr, kp_arr)
    sl_dg = stats.linregress(q_arr, dg_arr)
    polyq_trend = {
        "n_blocks_total": int(len(q_arr)),
        "c_dil_slope_mg_mL_per_Q": round(float(sl_cdil.slope), 4),
        "c_dil_intercept_mg_mL": round(float(sl_cdil.intercept), 3),
        "c_dil_linreg_r": round(float(sl_cdil.rvalue), 4),
        "c_dil_linreg_p": float(f"{sl_cdil.pvalue:.3e}"),
        "c_dil_spearman_rho": round(float(rho_cdil), 4),
        "c_dil_spearman_p": float(f"{p_rho_cdil:.3e}"),
        "Kp_slope_per_Q": round(float(sl_kp.slope), 4),
        "Kp_linreg_r": round(float(sl_kp.rvalue), 4),
        "Kp_linreg_p": float(f"{sl_kp.pvalue:.3e}"),
        "Kp_spearman_rho": round(float(rho_kp), 4),
        "Kp_spearman_p": float(f"{p_rho_kp:.3e}"),
        "dG_slope_kcal_per_Q": round(float(sl_dg.slope), 5),
        "dG_linreg_p": float(f"{sl_dg.pvalue:.3e}"),
    }
    print("\n--- POLYQ MONOTONIC TREND (19Q -> 24Q -> 46Q, 30 pooled blocks) ---")
    print(json.dumps(polyq_trend, indent=2))

    # 6. Table 4: P15C Drug-Partitioning Summary with Scaffold-Masked & Pairwise Correlations
    p15c_df = df_cg[df_cg["suite"].str.startswith("P15C")].copy()
    drug_meta = {
        "Enzalutamide_Q0": ("AR_24Q + MED1_IDR", 0, 464.4, 0.76, "AR LBD antagonist (neutral)"),
        "EPI001_Q0": ("AR_24Q + MED1_IDR", 0, 395.3, 0.71, "AR NTD IDR binder (ralaniten)"),
        "Tamoxifen_Cat1": ("AR_24Q + MED1_IDR", +1, 371.5, 0.79, "SERM amine (cationic)"),
        "RpcAMPS_Anion": ("PRKAR1A_RIa + PKA-Ca", -1, 345.3, 0.32, "cAMP antagonist (polar anion)"),
        "Zatolmilast_Anion": ("PRKAR1A_RIa + PKA-Ca", -1, 446.5, 0.74, "PDE4D allosteric modulator (anion)"),
        "H89_Cat1": ("PRKAR1A_RIa + PKA-Ca", +1, 446.4, 0.73, "PKA catalytic inhibitor (cation)"),
    }
    p15c_df["condensate_host"] = p15c_df["focal_species"].map(lambda s: drug_meta[s][0])
    p15c_df["drug_charge_Q"] = p15c_df["focal_species"].map(lambda s: drug_meta[s][1])
    p15c_df["drug_MW_Da"] = p15c_df["focal_species"].map(lambda s: drug_meta[s][2])
    p15c_df["drug_lambda"] = p15c_df["focal_species"].map(lambda s: drug_meta[s][3])
    p15c_df["clinical_class"] = p15c_df["focal_species"].map(lambda s: drug_meta[s][4])
    p15c_df.to_csv(OUT_TABLES / "Table4_P15C_Condensate_Pharmacology_Summary.csv", index=False)

    # Save structured JSON cache for figure & report scripts
    cache = {
        "debye_audit": debye_check,
        "polyq_trend": polyq_trend,
        "profiles": profile_store,
    }
    (OUT_TABLES / "_cg_profiles_and_stats_cache.json").write_text(json.dumps(cache), encoding="utf-8")

    print("\n--- TABLE 1 SUMMARY (FOCAL & SCAFFOLD) ---")
    cols_show = ["job_id", "init_geometry", "focal_species", "Kp_focal", "Kp_focal_SEM", "c_dil_raw_focal_mg_mL", "f_core40_focal", "Kp_scaffold", "r_coloc_runner_sp0_sp1", "r_focal_scaffold", "r_focal_partner"]
    print(df_cg[cols_show].to_string(index=False))

    print("\n--- TABLE 2 CONVERGENCE ---")
    print(df_conv[["condition", "Kp_slab", "Kp_disp", "c_dil_slab_mg_mL", "c_dil_disp_mg_mL", "abs_ddG_hysteresis_kcal_mol"]].to_string(index=False))

    print("\n--- TABLE 3 KEY CG TESTS ---")
    print(df_tests[["contrast", "metric", "mean_A", "mean_B", "p_welch_block", "hedges_g"]].to_string(index=False))


if __name__ == "__main__":
    main()
