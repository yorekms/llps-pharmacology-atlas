#!/usr/bin/env python3
"""Full CPU-only quantitative re-integration and statistical audit of Suite P17A (20 CALVADOS-2 CG jobs)."""
import os
os.environ["CUDA_VISIBLE_DEVICES"] = ""

import json
import math
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(r"Z:\Matt\Sim_P17_LARP1_MATOs_and_OMM_ContactSites")
RES = ROOT / "results"
OUT_ROOT = Path(r"Z:\Matt\Sim_P17_LARP1_MATOs_Analysis_Results")
TABLES_DIR = OUT_ROOT / "tables"
TABLES_DIR.mkdir(parents=True, exist_ok=True)

MANIFEST = json.loads((ROOT / "p17_manifest.json").read_text(encoding="utf-8"))

R_KCAL = 1.98720425864083e-3  # kcal / (mol * K)
R_KJ = 8.314462618e-3         # kJ / (mol * K)
T_K = 310.15
RT_KCAL = R_KCAL * T_K
RT_KJ = R_KJ * T_K

def residue_charge_hh(aa: str, ph: float = 7.4) -> float:
    if aa == "u": return -1.0
    if aa == "r": return 0.0
    if aa == "m": return +1.0
    if aa == "p": return -1.0 - 1.0 / (1.0 + 10.0 ** (6.10 - ph))
    if aa == "D": return -1.0 / (1.0 + 10.0 ** (3.90 - ph))
    if aa == "E": return -1.0 / (1.0 + 10.0 ** (4.25 - ph))
    if aa == "H": return +1.0 / (1.0 + 10.0 ** (ph - 6.50))
    if aa == "K": return +1.0 / (1.0 + 10.0 ** (ph - 10.50))
    if aa == "R": return +1.0 / (1.0 + 10.0 ** (ph - 12.48))
    return 0.0

def seq_charge(seq: str, is_prot: bool, is_omm: bool, ph: float = 7.4) -> float:
    q = sum(residue_charge_hh(a, ph) for a in seq)
    if is_omm:
        q -= 0.5  # C-terminus only (N-terminus anchored)
    elif is_prot:
        q += 0.0  # +0.5 N-term and -0.5 C-term cancel
    return q

def block_kp_stats(eq_frames: np.ndarray, dense_mask: np.ndarray, dilute_mask: np.ndarray, floor: float = 0.02, n_blocks: int = 5):
    mean_p = eq_frames.mean(axis=0)
    c_dense = float(mean_p[dense_mask].mean())
    c_dil_raw = float(mean_p[dilute_mask].mean())
    kp = c_dense / max(floor, c_dil_raw)
    blocks = np.array_split(eq_frames, min(n_blocks, len(eq_frames)))
    b_kps = np.array([float(b[:, dense_mask].mean()) / max(floor, float(b[:, dilute_mask].mean())) for b in blocks], dtype=float)
    b_dil = np.array([float(b[:, dilute_mask].mean()) for b in blocks], dtype=float)
    b_den = np.array([float(b[:, dense_mask].mean()) for b in blocks], dtype=float)
    sem_kp = float(np.std(b_kps, ddof=1) / math.sqrt(len(b_kps))) if len(b_kps) > 1 else 0.0
    sem_dil = float(np.std(b_dil, ddof=1) / math.sqrt(len(b_dil))) if len(b_dil) > 1 else 0.0
    sem_den = float(np.std(b_den, ddof=1) / math.sqrt(len(b_den))) if len(b_den) > 1 else 0.0
    return c_dense, c_dil_raw, kp, sem_kp, sem_den, sem_dil, b_kps

def compute_p17a():
    master_rows = []
    omm_rows = []
    drug_rows = []
    profiles_cache = {}

    for job in MANIFEST["jobs"]:
        jid = job["job_id"]
        if not jid.startswith("P17A"):
            continue
        params = job["params"]
        d = RES / jid
        rs = json.loads((d / "result_summary.json").read_text(encoding="utf-8"))
        z = np.load(d / "species_z_profiles.npz")
        lz = float(z["lz_nm"])
        sp_keys = [k for k in z.files if k != "lz_nm"]
        n_fr, n_bins = z[sp_keys[0]].shape
        dz_bin = lz / n_bins
        zc = (np.arange(n_bins) + 0.5) * dz_bin
        eq_sl = slice(n_fr // 2, n_fr)
        early_sl = slice(n_fr // 2, (3 * n_fr) // 4)
        late_sl = slice((3 * n_fr) // 4, n_fr)

        tether = bool(params.get("tether_2d_omm", False))
        focal = params["focal_species"]
        scaffold = params["scaffold_species"]
        ionic_m = float(params["ionic_M"])
        geom = params["init_geometry"]

        # System net charge
        q_sys = 0.0
        comp_desc = []
        for c in params["components"]:
            is_omm_c = bool(c.get("omm_anchored", False)) and tether
            is_prot_c = len(c["sequence"]) >= 10 and ("u" not in c["sequence"])
            qc = seq_charge(c["sequence"], is_prot_c, is_omm_c, params.get("pH", 7.4))
            q_sys += qc * int(c["n_molecules"])
            comp_desc.append(f"{c['name']}x{c['n_molecules']}(Q={qc:+.1f})")

        # Standard runner windows
        core_mask = np.zeros(n_bins, dtype=bool)
        if tether:
            core_mask[int(n_bins * 0.42):int(n_bins * 0.62)] = True
        else:
            core_mask[int(n_bins * 0.42):int(n_bins * 0.58)] = True
        core40_mask = np.zeros(n_bins, dtype=bool)
        core40_mask[int(n_bins * 0.30):int(n_bins * 0.70)] = True
        dil_mask = np.zeros(n_bins, dtype=bool)
        dil_mask[0:int(n_bins * 0.18)] = True
        dil_mask[int(n_bins * 0.82):n_bins] = True

        # Per-species equilibrated profiles & time-series
        sp_eq = {}
        sp_mean = {}
        sp_sem_prof = {}
        for k in sp_keys:
            arr = z[k].astype(float)
            eq = arr[eq_sl]
            sp_eq[k] = eq
            sp_mean[k] = eq.mean(axis=0)
            blocks = np.array_split(eq, 5)
            sp_sem_prof[k] = np.std([b.mean(axis=0) for b in blocks], axis=0, ddof=1) / math.sqrt(5)

        # Focal species metrics (exact re-computation + early/late drift check)
        c_den_f, c_dil_f, kp_f, kp_f_sem, c_den_sem, c_dil_sem, b_kps_f = block_kp_stats(sp_eq[focal], core_mask, dil_mask)
        f_core40_f = float(sp_mean[focal][core40_mask].sum() / max(1e-8, sp_mean[focal].sum()))

        # Early (15-22.5 ns) vs Late (22.5-30 ns) Kp for stationarity check
        kp_early = float(z[focal][early_sl][:, core_mask].mean()) / max(0.02, float(z[focal][early_sl][:, dil_mask].mean()))
        kp_late = float(z[focal][late_sl][:, core_mask].mean()) / max(0.02, float(z[focal][late_sl][:, dil_mask].mean()))
        drift_pct = 100.0 * (kp_late - kp_early) / max(1e-6, 0.5 * (kp_late + kp_early))

        # Per-frame Kp time series (all 100 frames, 0.3 to 30.0 ns)
        kp_ts = [float(z[focal][f, core_mask].mean()) / max(0.02, float(z[focal][f, dil_mask].mean())) for f in range(n_fr)]

        # True LARP1 vs 5TOP_mRNA colocalization whenever both exist
        larp_key = next((k for k in sp_keys if k.startswith("LARP1")), None)
        mrna_key = "5TOP_mRNA" if "5TOP_mRNA" in sp_keys else None
        r_larp_mrna = float(np.corrcoef(sp_mean[larp_key], sp_mean[mrna_key])[0, 1]) if (larp_key and mrna_key) else np.nan
        r_sp0_sp1 = float(np.corrcoef(sp_mean[sp_keys[0]], sp_mean[sp_keys[1]])[0, 1]) if len(sp_keys) >= 2 else np.nan

        # Also compute LARP1 Kp specifically for every job with LARP1
        if larp_key:
            _, c_dil_l, kp_l, kp_l_sem, _, _, _ = block_kp_stats(sp_eq[larp_key], core_mask, dil_mask)
        else:
            c_dil_l, kp_l, kp_l_sem = np.nan, np.nan, np.nan

        # Peak-centered Kp for non-tethered systems (immune to slight COM shift)
        if not tether:
            ref_k = larp_key if larp_key else focal
            pk_z = zc[int(np.argmax(sp_mean[ref_k]))]
            dz_pk = np.abs(((zc - pk_z + 0.5 * lz) % lz) - 0.5 * lz)
            pk_core_m = dz_pk <= 8.0
            pk_dil_m = dz_pk >= 22.0
            _, _, kp_f_pk, kp_f_pk_sem, _, _, _ = block_kp_stats(sp_eq[focal], pk_core_m, pk_dil_m)
        else:
            kp_f_pk, kp_f_pk_sem = np.nan, np.nan

        master_rows.append({
            "job_id": jid,
            "init_geometry": geom,
            "ionic_M": ionic_m,
            "debye_length_nm": rs["debye_length_nm"],
            "tether_2d_omm": tether,
            "particle_count": rs["particle_count"],
            "system_net_charge_e": round(q_sys, 2),
            "focal_species": focal,
            "scaffold_species": scaffold,
            "c_core_focal_mg_mL": round(c_den_f, 3),
            "c_dil_raw_focal_mg_mL": round(c_dil_f, 4),
            "c_dil_SEM_mg_mL": round(c_dil_sem, 4),
            "Kp_focal_center": round(kp_f, 3),
            "Kp_focal_SEM": round(kp_f_sem, 3),
            "Kp_focal_peak8nm": round(kp_f_pk, 3) if not math.isnan(kp_f_pk) else np.nan,
            "f_core40_focal": round(f_core40_f, 4),
            "Kp_early_15_22.5ns": round(kp_early, 3),
            "Kp_late_22.5_30ns": round(kp_late, 3),
            "Kp_drift_pct": round(drift_pct, 1),
            "Kp_LARP1_center": round(kp_l, 3) if not math.isnan(kp_l) else np.nan,
            "r_coloc_live_sp0_sp1": round(r_sp0_sp1, 4) if not math.isnan(r_sp0_sp1) else np.nan,
            "r_coloc_LARP1_mRNA": round(r_larp_mrna, 4) if not math.isnan(r_larp_mrna) else np.nan,
            "elapsed_min": rs["elapsed_min"],
            "components": "; ".join(comp_desc),
        })

        # Store profiles for plotting
        profiles_cache[jid] = {
            "lz_nm": lz,
            "zc_nm": zc.tolist(),
            "tether_2d_omm": tether,
            "init_geometry": geom,
            "ionic_M": ionic_m,
            "focal_species": focal,
            "species_mean": {k: sp_mean[k].tolist() for k in sp_keys},
            "species_sem": {k: sp_sem_prof[k].tolist() for k in sp_keys},
            "kp_ts_ns": ((np.arange(n_fr) + 1) * 0.3).tolist(),
            "kp_ts": kp_ts,
        }

        # --- CRITICAL REQUIREMENT 1A: 2D-OMM Wetting Re-integration ---
        if tether:
            z_wall = 0.5 * lz
            dz_wall = np.abs(zc - z_wall)
            m_brush = dz_wall <= 5.0                     # dense tethered brush core (0-5 nm from OMM wall)
            m_p15 = dz_wall <= 15.0                      # membrane-proximal <=15 nm
            m_p20 = dz_wall <= 20.0                      # membrane-proximal <=20 nm
            m_corona = (dz_wall > 5.0) & (dz_wall <= 20.0)  # OMM wetting corona (5-20 nm from wall, abutting brush)
            m_bulk = dz_wall >= 24.0                     # far cytosolic bulk (>=24 nm from wall)
            omm_key = sp_keys[0]                         # AKAP1_OMM / MFF_WT_OMM / MFF_AMPK_2pS

            for k in sp_keys:
                p = sp_mean[k]
                eq = sp_eq[k]
                c_brush = float(p[m_brush].mean())
                c_p15, c_bulk, e15, e15_sem, _, c_bulk_sem, _ = block_kp_stats(eq, m_p15, m_bulk)
                c_p20, _, e20, e20_sem, _, _, _ = block_kp_stats(eq, m_p20, m_bulk)
                c_cor, _, ecor, ecor_sem, _, _, _ = block_kp_stats(eq, m_corona, m_bulk)

                # Gibbs surface excess over |z - z_wall| <= 20 nm: Gamma = integral (rho(z) - rho_bulk) dz
                # Unit: (mg/mL) * nm = (1e6 mg/m^3) * (1e-9 m) = 1e-3 mg/m^2 = 1.0 ug/m^2
                # Also compute corona-only surface excess (5-20 nm)
                gamma_20_ug_m2 = float(np.sum((p[m_p20] - c_bulk) * dz_bin))      # ug / m^2
                gamma_cor_ug_m2 = float(np.sum((p[m_corona] - c_bulk) * dz_bin))  # ug / m^2
                blocks = np.array_split(eq, 5)
                b_g20 = [float(np.sum((b.mean(axis=0)[m_p20] - b.mean(axis=0)[m_bulk].mean()) * dz_bin)) for b in blocks]
                b_gcor = [float(np.sum((b.mean(axis=0)[m_corona] - b.mean(axis=0)[m_bulk].mean()) * dz_bin)) for b in blocks]
                g20_sem = float(np.std(b_g20, ddof=1) / math.sqrt(5))
                gcor_sem = float(np.std(b_gcor, ddof=1) / math.sqrt(5))

                # Fraction of total mass within <=20 nm and within 5-20 nm corona
                f_mass_20 = float(p[m_p20].sum() / max(1e-8, p.sum()))
                f_mass_cor = float(p[m_corona].sum() / max(1e-8, p.sum()))

                # Correlations with OMM anchor (full & outside 5nm brush) and with LARP1/mRNA
                r_omm_full = float(np.corrcoef(p, sp_mean[omm_key])[0, 1]) if k != omm_key else 1.0
                r_omm_out = float(np.corrcoef(p[~m_brush], sp_mean[omm_key][~m_brush])[0, 1]) if k != omm_key else 1.0
                r_larp = float(np.corrcoef(p, sp_mean[larp_key])[0, 1]) if (larp_key and k != larp_key) else (1.0 if k == larp_key else np.nan)
                r_mrna = float(np.corrcoef(p, sp_mean[mrna_key])[0, 1]) if (mrna_key and k != mrna_key) else (1.0 if k == mrna_key else np.nan)

                omm_rows.append({
                    "job_id": jid,
                    "condition_group": jid.rsplit("_", 1)[0],
                    "init_geometry": geom,
                    "omm_anchor": omm_key,
                    "species": k,
                    "is_omm_anchored": (k == omm_key),
                    "z_wall_nm": z_wall,
                    "c_brush_0_5nm_mg_mL": round(c_brush, 3),
                    "c_prox_15nm_mg_mL": round(c_p15, 3),
                    "c_prox_20nm_mg_mL": round(c_p20, 3),
                    "c_corona_5_20nm_mg_mL": round(c_cor, 3),
                    "c_bulk_ge24nm_mg_mL": round(c_bulk, 3),
                    "E_wet_15nm": round(e15, 3),
                    "E_wet_15nm_SEM": round(e15_sem, 3),
                    "E_wet_20nm": round(e20, 3),
                    "E_wet_20nm_SEM": round(e20_sem, 3),
                    "E_corona_5_20nm": round(ecor, 3),
                    "E_corona_5_20nm_SEM": round(ecor_sem, 3),
                    "Gamma_20nm_ug_m2": round(gamma_20_ug_m2, 2),
                    "Gamma_20nm_SEM_ug_m2": round(g20_sem, 2),
                    "Gamma_corona_ug_m2": round(gamma_cor_ug_m2, 2),
                    "Gamma_corona_SEM_ug_m2": round(gcor_sem, 2),
                    "f_mass_le20nm": round(f_mass_20, 4),
                    "f_mass_corona_5_20nm": round(f_mass_cor, 4),
                    "r_with_OMM_full": round(r_omm_full, 4),
                    "r_with_OMM_outside5nm": round(r_omm_out, 4),
                    "r_with_LARP1": round(r_larp, 4) if not math.isnan(r_larp) else np.nan,
                    "r_with_5TOP_mRNA": round(r_mrna, 4) if not math.isnan(r_mrna) else np.nan,
                })

        # --- CRITICAL REQUIREMENT 1B: Drug Partitioning (P17A_19 & P17A_20) ---
        if "DrugPart" in jid:
            drug_k = focal
            larp_p = sp_mean["LARP1_NIDR"]
            mrna_p = sp_mean["5TOP_mRNA"]
            drug_p = sp_mean[drug_k]
            mato_tot = larp_p + mrna_p
            pk_z = zc[int(np.argmax(larp_p))]
            dz_pk = np.abs(((zc - pk_z + 0.5 * lz) % lz) - 0.5 * lz)

            # Evaluate multiple rigorous definitions of MATO dense core vs dilute bulk
            defs = [
                ("Peak_centered_pm6nm_vs_ge22nm", dz_pk <= 6.0, dz_pk >= 22.0),
                ("Peak_centered_pm8nm_vs_ge22nm", dz_pk <= 8.0, dz_pk >= 22.0),
                ("Peak_centered_pm10nm_vs_ge24nm", dz_pk <= 10.0, dz_pk >= 24.0),
                ("MATO_dense_top20pct_vs_bot30pct", mato_tot >= np.percentile(mato_tot, 80), mato_tot <= np.percentile(mato_tot, 30)),
                ("Runner_fixed_42_58pct_vs_outer36pct", core_mask, dil_mask),
            ]
            # Also per-frame peak-centered (re-centering each frame on instantaneous LARP1 peak)
            larp_eq = sp_eq["LARP1_NIDR"]
            drug_eq = sp_eq[drug_k]
            pf_kps = []
            for fi in range(len(larp_eq)):
                # smooth slightly with 3-bin circular average to avoid noisy single-bin peak
                sm = (np.roll(larp_eq[fi], -1) + larp_eq[fi] + np.roll(larp_eq[fi], 1)) / 3.0
                pk_f = zc[int(np.argmax(sm))]
                dz_f = np.abs(((zc - pk_f + 0.5 * lz) % lz) - 0.5 * lz)
                pf_kps.append(float(drug_eq[fi, dz_f <= 8.0].mean()) / max(0.02, float(drug_eq[fi, dz_f >= 22.0].mean())))
            pf_blocks = [float(np.mean(b)) for b in np.array_split(pf_kps, 5)]
            pf_kp_mean = float(np.mean(pf_kps))
            pf_kp_sem = float(np.std(pf_blocks, ddof=1) / math.sqrt(5))
            pf_dg_kcal = -RT_KCAL * math.log(pf_kp_mean)
            pf_dg_kcal_sem = RT_KCAL * (pf_kp_sem / pf_kp_mean)
            t_pf, p_pf = stats.ttest_1samp(pf_blocks, 1.0)

            for def_name, cm, dm in defs:
                cd, cdil, kp_d, kp_sem, _, _, b_kps = block_kp_stats(drug_eq, cm, dm)
                _, _, kp_l_d, _, _, _, _ = block_kp_stats(larp_eq, cm, dm)
                _, _, kp_m_d, _, _, _, _ = block_kp_stats(sp_eq["5TOP_mRNA"], cm, dm)
                dg_kcal = -RT_KCAL * math.log(kp_d)
                dg_kcal_sem = RT_KCAL * (kp_sem / kp_d)
                dg_kj = -RT_KJ * math.log(kp_d)
                dg_kj_sem = RT_KJ * (kp_sem / kp_d)
                t_val, p_val = stats.ttest_1samp(b_kps, 1.0)
                drug_rows.append({
                    "job_id": jid,
                    "drug_species": drug_k,
                    "drug_charge_e": 0 if "Rapamycin" in drug_k else +1,
                    "definition": def_name,
                    "c_drug_core_mg_mL": round(cd, 4),
                    "c_drug_dilute_mg_mL": round(cdil, 4),
                    "Kp_drug": round(kp_d, 4),
                    "Kp_drug_SEM": round(kp_sem, 4),
                    "DeltaG_kcal_mol": round(dg_kcal, 4),
                    "DeltaG_SEM_kcal_mol": round(dg_kcal_sem, 4),
                    "DeltaG_kJ_mol": round(dg_kj, 4),
                    "DeltaG_SEM_kJ_mol": round(dg_kj_sem, 4),
                    "p_vs_Kp1_block5": round(float(p_val), 4),
                    "Kp_LARP1_same_window": round(kp_l_d, 3),
                    "Kp_mRNA_same_window": round(kp_m_d, 3),
                    "r_drug_LARP1": round(float(np.corrcoef(drug_p, larp_p)[0, 1]), 4),
                    "r_drug_mRNA": round(float(np.corrcoef(drug_p, mrna_p)[0, 1]), 4),
                    "r_LARP1_mRNA_live_bug": round(float(np.corrcoef(larp_p, mrna_p)[0, 1]), 4),
                })

            drug_rows.append({
                "job_id": jid,
                "drug_species": drug_k,
                "drug_charge_e": 0 if "Rapamycin" in drug_k else +1,
                "definition": "PerFrame_PeakCentered_pm8nm_vs_ge22nm",
                "c_drug_core_mg_mL": np.nan,
                "c_drug_dilute_mg_mL": np.nan,
                "Kp_drug": round(pf_kp_mean, 4),
                "Kp_drug_SEM": round(pf_kp_sem, 4),
                "DeltaG_kcal_mol": round(pf_dg_kcal, 4),
                "DeltaG_SEM_kcal_mol": round(pf_dg_kcal_sem, 4),
                "DeltaG_kJ_mol": round(-RT_KJ * math.log(pf_kp_mean), 4),
                "DeltaG_SEM_kJ_mol": round(RT_KJ * (pf_kp_sem / pf_kp_mean), 4),
                "p_vs_Kp1_block5": round(float(p_pf), 4),
                "Kp_LARP1_same_window": np.nan,
                "Kp_mRNA_same_window": np.nan,
                "r_drug_LARP1": round(float(np.corrcoef(drug_p, larp_p)[0, 1]), 4),
                "r_drug_mRNA": round(float(np.corrcoef(drug_p, mrna_p)[0, 1]), 4),
                "r_LARP1_mRNA_live_bug": round(float(np.corrcoef(larp_p, mrna_p)[0, 1]), 4),
            })

    df_master = pd.DataFrame(master_rows)
    df_omm = pd.DataFrame(omm_rows)
    df_drug = pd.DataFrame(drug_rows)

    # --- Bidirectional Slab vs Dispersed Convergence Table (9 pairs: P17A_01..18) ---
    pairs = [
        ("1_LARP1_NIDR_Apo_150mM", "P17A_01_LARP1_NIDR_Apo_slab", "P17A_02_LARP1_NIDR_Apo_disp"),
        ("2_LARP1_5TOPmRNA_MATO_150mM", "P17A_03_LARP1_5TOPmRNA_MATO_slab", "P17A_04_LARP1_5TOPmRNA_MATO_disp"),
        ("3_LARP1_mTOR_6pS_mRNA_150mM", "P17A_05_LARP1_mTOR_6pS_5TOPmRNA_slab", "P17A_06_LARP1_mTOR_6pS_5TOPmRNA_disp"),
        ("4_KillSwitch_RG2Q_mRNA_150mM", "P17A_07_KillSwitch_LARP1_RG2Q_mRNA_slab", "P17A_08_KillSwitch_LARP1_RG2Q_mRNA_disp"),
        ("5_2DOMM_AKAP1_MATO", "P17A_09_2DOMM_AKAP1_LARP1_MATO_slab", "P17A_10_2DOMM_AKAP1_LARP1_MATO_disp"),
        ("6_2DOMM_AKAP1_MATO_DRP1_pS637", "P17A_11_2DOMM_AKAP1_MATO_DRP1_pS637_slab", "P17A_12_2DOMM_AKAP1_MATO_DRP1_pS637_disp"),
        ("7_2DOMM_MFF_WT_DRP1_WT_MATO", "P17A_13_2DOMM_MFF_WT_DRP1_WT_MATO_slab", "P17A_14_2DOMM_MFF_WT_DRP1_WT_MATO_disp"),
        ("8_2DOMM_MFF_AMPK_DRP1_pS616_MATO", "P17A_15_2DOMM_MFF_AMPK_DRP1_pS616_MATO_slab", "P17A_16_2DOMM_MFF_AMPK_DRP1_pS616_MATO_disp"),
        ("9_LARP1_MATO_HighSalt_300mM", "P17A_17_LARP1_MATO_HighSalt300mM_slab", "P17A_18_LARP1_MATO_HighSalt300mM_disp"),
    ]
    conv_rows = []
    m_idx = df_master.set_index("job_id")
    for pname, s_id, d_id in pairs:
        rs_row = m_idx.loc[s_id]
        rd_row = m_idx.loc[d_id]
        tether = bool(rs_row["tether_2d_omm"])
        if not tether:
            v_s, sem_s = float(rs_row["Kp_focal_center"]), float(rs_row["Kp_focal_SEM"])
            v_d, sem_d = float(rd_row["Kp_focal_center"]), float(rd_row["Kp_focal_SEM"])
            metric_nm = "Kp_focal_center"
        else:
            # Use OMM corona enrichment (5-20 nm) of focal species!
            focal = rs_row["focal_species"]
            os_row = df_omm[(df_omm["job_id"] == s_id) & (df_omm["species"] == focal)].iloc[0]
            od_row = df_omm[(df_omm["job_id"] == d_id) & (df_omm["species"] == focal)].iloc[0]
            v_s, sem_s = float(os_row["E_corona_5_20nm"]), float(os_row["E_corona_5_20nm_SEM"])
            v_d, sem_d = float(od_row["E_corona_5_20nm"]), float(od_row["E_corona_5_20nm_SEM"])
            metric_nm = "E_corona_5_20nm_focal"

        mean_v = 0.5 * (v_s + v_d)
        rel_diff_pct = 100.0 * abs(v_s - v_d) / max(1e-6, mean_v)
        z_diff = abs(v_s - v_d) / max(1e-6, math.sqrt(sem_s**2 + sem_d**2))
        ratio_min_max = min(v_s, v_d) / max(1e-6, max(v_s, v_d))

        cdil_s, cdil_d = float(rs_row["c_dil_raw_focal_mg_mL"]), float(rd_row["c_dil_raw_focal_mg_mL"])
        cdil_mean = 0.5 * (cdil_s + cdil_d)
        cdil_rel_diff = 100.0 * abs(cdil_s - cdil_d) / max(1e-6, cdil_mean)

        if rel_diff_pct <= 15.0 and z_diff < 2.0:
            verdict = "CONVERGED"
        elif rel_diff_pct <= 30.0 or z_diff < 2.0:
            verdict = "MODERATE_CONVERGENCE"
        else:
            verdict = "HYSTERESIS_OR_METASTABLE"

        conv_rows.append({
            "pair_name": pname,
            "slab_job": s_id,
            "disp_job": d_id,
            "tether_2d_omm": tether,
            "ionic_M": float(rs_row["ionic_M"]),
            "focal_species": rs_row["focal_species"],
            "metric_used": metric_nm,
            "slab_val": round(v_s, 3),
            "slab_SEM": round(sem_s, 3),
            "disp_val": round(v_d, 3),
            "disp_SEM": round(sem_d, 3),
            "pooled_mean": round(mean_v, 3),
            "rel_diff_pct": round(rel_diff_pct, 1),
            "min_max_ratio": round(ratio_min_max, 3),
            "welch_z_slab_vs_disp": round(z_diff, 2),
            "c_dil_slab_mg_mL": round(cdil_s, 3),
            "c_dil_disp_mg_mL": round(cdil_d, 3),
            "c_dil_mean_mg_mL": round(cdil_mean, 3),
            "c_dil_rel_diff_pct": round(cdil_rel_diff, 1),
            "r_LARP1_mRNA_slab": rs_row["r_coloc_LARP1_mRNA"],
            "r_LARP1_mRNA_disp": rd_row["r_coloc_LARP1_mRNA"],
            "convergence_verdict": verdict,
        })
    df_conv = pd.DataFrame(conv_rows)

    df_master.to_csv(TABLES_DIR / "Table1_P17A_CG_Master_All20.csv", index=False)
    df_conv.to_csv(TABLES_DIR / "Table2_P17A_Bidirectional_Convergence_Audit.csv", index=False)
    df_omm.to_csv(TABLES_DIR / "Table3_P17A_2DOMM_Wetting_Reintegration.csv", index=False)
    df_drug.to_csv(TABLES_DIR / "Table4_P17A_Drug_Partitioning_DeltaG.csv", index=False)

    cache_path = TABLES_DIR / "p17a_profiles_cache.json"
    cache_path.write_text(json.dumps(profiles_cache), encoding="utf-8")

    print("=== TABLE 2: BIDIRECTIONAL CONVERGENCE AUDIT ===")
    print(df_conv[["pair_name", "metric_used", "slab_val", "disp_val", "pooled_mean", "rel_diff_pct", "welch_z_slab_vs_disp", "c_dil_mean_mg_mL", "convergence_verdict"]].to_string(index=False))

    print("\n=== TABLE 3: 2D-OMM WETTING SUMMARY (CYTOSOLIC SPECIES AVERAGED OVER SLAB+DISP) ===")
    omm_cyto = df_omm[~df_omm["is_omm_anchored"]].groupby(["condition_group", "species"], as_index=False).agg(
        E15_mean=("E_wet_15nm", "mean"),
        E20_mean=("E_wet_20nm", "mean"),
        Ecor_mean=("E_corona_5_20nm", "mean"),
        Gamma20_ug_m2=("Gamma_20nm_ug_m2", "mean"),
        GammaCor_ug_m2=("Gamma_corona_ug_m2", "mean"),
        r_OMM_out=("r_with_OMM_outside5nm", "mean"),
        r_LARP1=("r_with_LARP1", "mean"),
    )
    print(omm_cyto.round(3).to_string(index=False))

    print("\n=== TABLE 4: DRUG PARTITIONING & DELTA G ===")
    print(df_drug[["drug_species", "definition", "Kp_drug", "Kp_drug_SEM", "DeltaG_kcal_mol", "DeltaG_SEM_kcal_mol", "p_vs_Kp1_block5", "r_drug_LARP1", "r_LARP1_mRNA_live_bug"]].to_string(index=False))

if __name__ == "__main__":
    compute_p17a()
