#!/usr/bin/env python3
"""
CPU-Only Comprehensive Audit & Raw Trajectory Extraction for Sim_P21
(FUS ALS Type 6 & G3BP1 Stress-Granule Hardening, KapB2 Rescue & Lipoamide Pharmacology — 36 GPU Simulations)
Strictly CPU-only: CUDA_VISIBLE_DEVICES="" enforced before any imports.
"""
import os
os.environ["CUDA_VISIBLE_DEVICES"] = ""

import json
import math
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

DATA_ROOT = Path(r"Z:\Matt\Sim_P21_FUS_ALS_and_G3BP1_StressGranule_Rescue")
RESULTS_DIR = DATA_ROOT / "results"
MANIFEST_PATH = DATA_ROOT / "p21_manifest.json"
LIVE_CSV_PATH = DATA_ROOT / "LIVE_SIM_P21_FUS_G3BP1_SUMMARY.csv"

OUT_ROOT = Path(r"Z:\Matt\Sim_P21_FUS_G3BP1_Analysis_Results")
OUT_TABLES = OUT_ROOT / "tables"
OUT_CACHE = OUT_ROOT / "cache"
OUT_FIGS = OUT_ROOT / "figures"
OUT_SCRIPTS = OUT_ROOT / "scripts"
for _d in (OUT_ROOT, OUT_TABLES, OUT_CACHE, OUT_FIGS, OUT_SCRIPTS):
    _d.mkdir(parents=True, exist_ok=True)

R_KJ = 8.314462618e-3  # kJ/(mol*K)
KCAL_PER_KJ = 1.0 / 4.184
TEMP_K = 310.15
RT_KJ = R_KJ * TEMP_K
RT_KCAL = RT_KJ * KCAL_PER_KJ

CALVADOS2_AA = {
    "A": (0.504, 0.337, 71.08, None), "R": (0.656, 0.730, 156.19, None), "N": (0.568, 0.371, 114.10, None),
    "D": (0.558, 0.092, 115.09, None), "C": (0.548, 0.562, 103.14, None), "Q": (0.602, 0.393, 128.13, None),
    "E": (0.592, 0.071, 129.12, None), "G": (0.450, 0.706, 57.05, None), "H": (0.608, 0.409, 137.14, None),
    "I": (0.618, 0.513, 113.16, None), "L": (0.618, 0.555, 113.16, None), "K": (0.636, 0.138, 128.17, None),
    "M": (0.618, 0.517, 131.20, None), "F": (0.636, 0.891, 147.18, None), "P": (0.556, 0.347, 97.12, None),
    "S": (0.518, 0.447, 87.08, None), "T": (0.562, 0.267, 101.11, None), "W": (0.678, 0.993, 186.21, None),
    "Y": (0.646, 0.951, 163.18, None), "V": (0.586, 0.293, 99.13, None), "p": (0.560, 0.200, 167.08, None),
    "u": (0.560, 0.300, 329.2, -1.0),   # RNA nucleotide bead (Q=-1 per nt, MW 329.2 Da)
    "c": (0.520, 0.720, 150.0, 0.0),    # Cisplatin (cc -> Q=0, MW 300.0)
    "m": (0.620, 0.800, 222.2, +1.0),   # Mitoxantrone (mm -> Q=+2, MW 444.4)
    "o": (0.560, 0.740, 102.7, 0.0),    # Lipoamide (oo -> Q=0, MW 205.4)
    "g": (0.620, 0.840, 229.2, 0.0),    # EGCG (gg -> Q=0, MW 458.4)
    "r": (0.610, 0.620, 234.2, -1.0),   # Cromolyn (rr -> Q=-2, MW 468.4)
    "h": (0.600, 0.640, 167.9, +0.5),   # Hydroxychloroquine / HCQ (hh -> Q=+1, MW 335.8)
}


def compute_physical_k_dh(temp_k: float, ionic_m: float) -> tuple[float, float, float]:
    eps_r = 5321.0 / temp_k + 233.76 - 0.9297 * temp_k + 0.001417 * temp_k**2 - 8.292e-7 * temp_k**3
    bjerrum = 1.602176634e-19**2 / (4.0 * math.pi * 8.8541878128e-12 * eps_r * 1.380649e-23 * temp_k) * 1e9
    k_dh = math.sqrt(8.0 * math.pi * bjerrum * ionic_m * 6.02214076e23 * 1e-24)
    felec = 138.935458 / eps_r
    return k_dh, felec, 1.0 / k_dh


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


def seq_biophysics(seq: str, ph: float = 7.4) -> dict:
    n = len(seq)
    qs = np.array([residue_charge_hh(a, ph) for a in seq], dtype=float)
    lams = np.array([CALVADOS2_AA[a][1] for a in seq], dtype=float)
    sigs = np.array([CALVADOS2_AA[a][0] for a in seq], dtype=float)
    mw = sum(CALVADOS2_AA[a][2] for a in seq)
    net_q = float(np.sum(qs))
    fcr = float(np.mean(np.abs(qs)))
    ncpr = net_q / n
    arom = sum(a in "FWY" for a in seq) / n
    n_arg = sum(a == "R" for a in seq)
    n_lys = sum(a == "K" for a in seq)
    n_tyr = sum(a == "Y" for a in seq)
    n_phe = sum(a == "F" for a in seq)
    pos_f = sum(a in "KR" for a in seq) / n
    neg_f = sum(a in "DEp" for a in seq) / n
    return {
        "len": n,
        "MW_Da": round(mw, 2),
        "net_Q_pH74": round(net_q, 3),
        "NCPR": round(ncpr, 4),
        "FCR": round(fcr, 4),
        "f_arom": round(arom, 4),
        "n_Arg": n_arg,
        "n_Lys": n_lys,
        "n_Tyr": n_tyr,
        "n_Phe": n_phe,
        "f_pos": round(pos_f, 4),
        "f_neg": round(neg_f, 4),
        "mean_lambda": round(float(np.mean(lams)), 4),
        "sum_lambda": round(float(np.sum(lams)), 3),
        "mean_sigma_nm": round(float(np.mean(sigs)), 4),
    }


def _unwrap_segmentwise(xyz_raw: np.ndarray, box_raw: np.ndarray, seg_ids: np.ndarray) -> np.ndarray:
    out = xyz_raw.astype(np.float64).copy()
    n_frames = out.shape[0]
    segs = list(dict.fromkeys(seg_ids.tolist()))
    for sg in segs:
        idx = np.where(seg_ids == sg)[0]
        if idx.size == 0:
            continue
        for f in range(1, n_frames):
            b = box_raw[f].astype(np.float64)
            inv_b = np.linalg.inv(b)
            d_com = np.mean(out[f, idx], axis=0) - np.mean(out[f - 1, idx], axis=0)
            out[f, idx] -= np.round(d_com @ inv_b) @ b
    if len(segs) > 1:
        idx0 = np.where(seg_ids == segs[0])[0]
        for sg in segs[1:]:
            idx = np.where(seg_ids == sg)[0]
            for f in range(n_frames):
                b = box_raw[f].astype(np.float64)
                inv_b = np.linalg.inv(b)
                d_com = np.mean(out[f, idx], axis=0) - np.mean(out[f, idx0], axis=0)
                out[f, idx] -= np.round(d_com @ inv_b) @ b
    return out


def _kabsch_rmsd(P: np.ndarray, Q: np.ndarray) -> tuple[float, np.ndarray]:
    Pc, Qc = P - P.mean(axis=0), Q - Q.mean(axis=0)
    U, _, Vt = np.linalg.svd(Pc.T @ Qc)
    d = np.linalg.det(Vt.T @ U.T)
    R = Vt.T @ np.diag([1.0, 1.0, 1.0 if d >= 0 else -1.0]) @ U.T
    P_rot = Pc @ R.T
    return float(np.sqrt(np.mean(np.sum((P_rot - Qc) ** 2, axis=1)))), P_rot


def circ_com_nm(profile: np.ndarray, lz: float) -> float:
    z_bins = len(profile)
    z = (np.arange(z_bins) + 0.5) * (lz / z_bins)
    ang = 2.0 * np.pi * z / lz
    s = float(np.sum(profile * np.sin(ang)))
    c = float(np.sum(profile * np.cos(ang)))
    return (math.atan2(s, c) % (2.0 * math.pi)) * lz / (2.0 * math.pi)


def circ_dist_nm(z1: float, z2: float, lz: float) -> float:
    d = abs(z1 - z2) % lz
    return min(d, lz - d)


def main():
    manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    live_df = pd.read_csv(LIVE_CSV_PATH).set_index("job_id")
    print(f"Manifest jobs: {len(manifest['jobs'])} | Live CSV rows: {len(live_df)}")
    print(f"Statuses: {live_df['status'].value_counts().to_dict()}")
    print(f"Workers: {live_df['worker_id'].value_counts().to_dict()}")
    print(f"Total GPU compute wall-minutes: {live_df['elapsed_min'].sum():.2f} min ({live_df['elapsed_min'].sum()/60.0:.2f} GPU-hours)")

    _, _, ld_150 = compute_physical_k_dh(310.15, 0.15)
    _, _, ld_060 = compute_physical_k_dh(310.15, 0.06)
    print(f"Debye verification @ 310.15K: 150 mM -> {ld_150:.4f} nm | 60 mM -> {ld_060:.4f} nm")

    # 1. Sequence & Pharmacophore Biophysics Audit
    print("\n=== 1. SEQUENCE & PHARMACOPHORE BIOPHYSICS ===")
    seen_comp = {}
    for j in manifest["jobs"]:
        if j["engine"] == "calvados2_slab_cg":
            for c in j["params"]["components"]:
                key = (c["name"], c["sequence"])
                if key not in seen_comp:
                    seen_comp[key] = seq_biophysics(c["sequence"], j["params"].get("pH", 7.4))
    seq_rows = []
    for (nm, sq), props in seen_comp.items():
        seq_rows.append({"species": nm, **props, "seq_preview": sq[:32] + ("..." if len(sq) > 32 else "")})
    seq_df = pd.DataFrame(seq_rows)
    print(seq_df.drop(columns=["seq_preview"]).to_string(index=False))

    # Exact sequence mutation checks
    print("\n=== EXACT SEQUENCE DIFFS ===")
    seqs_by_name = {nm: sq for (nm, sq) in seen_comp}
    for base_nm, mut_nm in [("FUS_WT", "FUS_R521C"), ("FUS_WT", "FUS_P525L"), ("FUS_WT", "FUS_RK"),
                            ("G3BP1", "G3BP1_pS149"), ("G3BP1", "G3BP1_2pS")]:
        s1, s2 = seqs_by_name[base_nm], seqs_by_name[mut_nm]
        diffs = [(i + 1, a, b) for i, (a, b) in enumerate(zip(s1, s2)) if a != b]
        print(f"  {base_nm} -> {mut_nm} (len {len(s1)} vs {len(s2)}): {len(diffs)} substitutions; sample={diffs[:8]}")

    # 2. Deep audit of ALL 24 CG jobs (P21A + P21C)
    print("\n=== 2. DEEP CG PROFILE AUDIT (24 JOBS: P21A + P21C) ===")
    cg_records = []
    cg_profiles_npz = {}
    master_audit_rows = []

    for j in manifest["jobs"]:
        jid = j["job_id"]
        suite = j["suite"]
        engine = j["engine"]
        d = RESULTS_DIR / jid
        rs = json.loads((d / "result_summary.json").read_text(encoding="utf-8"))
        live_row = live_df.loc[jid]

        if engine == "calvados2_slab_cg":
            npz = np.load(d / "species_z_profiles.npz")
            pmeta = json.loads((d / "particles.json").read_text(encoding="utf-8"))
            box_nm = [float(x) for x in pmeta["box_nm"]]
            lz = float(npz["lz_nm"])
            lx, ly = box_nm[0], box_nm[1]
            comps = j["params"]["components"]
            sp_names = [c["name"] for c in comps]
            scaf = j["params"]["scaffold_species"]
            focal = j["params"]["focal_species"]
            ionic_m = float(j["params"].get("ionic_M", 0.15))
            temp_k = float(j["params"].get("temperature_K", 310.15))

            n_frames, z_bins = npz[sp_names[0]].shape
            eq_start = n_frames // 2
            dz = lz / z_bins
            z_centers = (np.arange(z_bins) + 0.5) * dz - 0.5 * lz

            core_sl = slice(int(z_bins * 0.42), int(z_bins * 0.58))     # bins 33..46 (14 bins, central 17.5%)
            core40_sl = slice(int(z_bins * 0.30), int(z_bins * 0.70))   # bins 24..56 (32 bins, central 40%)
            iface_idx = np.r_[int(z_bins * 0.26):int(z_bins * 0.42), int(z_bins * 0.58):int(z_bins * 0.74)]
            dil_idx = np.r_[0:int(z_bins * 0.18), int(z_bins * 0.82):z_bins]

            macro_names = [c["name"] for c in comps if len(c["sequence"]) >= 10]
            drug_names = [c["name"] for c in comps if len(c["sequence"]) < 10]

            eq_prof = {nm: npz[nm][eq_start:].astype(float) for nm in sp_names}
            mean_prof = {nm: eq_prof[nm].mean(axis=0) for nm in sp_names}
            sem_prof = {nm: eq_prof[nm].std(axis=0, ddof=1) / math.sqrt(len(eq_prof[nm])) for nm in sp_names}

            # Recompute exact runner metrics for verification
            q_eq = npz["charge_e_nm3"][eq_start:].astype(float).mean(axis=0)
            rho_q_core_M = float(np.mean(q_eq[core_sl])) / 0.602214076
            donnan_mv = (8.314462618 * temp_k / 96485.33212) * 1000.0 * math.asinh(rho_q_core_M / (2.0 * ionic_m))

            # Peak-align each frame individually AND mean-profile peak alignment (controls against slab drift in disp/P525L)
            tot_macro_eq = sum(eq_prof[nm] for nm in macro_names)
            tot_macro_mean = tot_macro_eq.mean(axis=0)
            pk_macro = int(np.argmax(tot_macro_mean))
            sh_mean = (z_bins // 2) - pk_macro

            # Frame-by-frame circular alignment to scaffold COM
            scaf_frames = eq_prof[scaf]
            aligned_eq = {nm: np.zeros_like(eq_prof[nm]) for nm in sp_names}
            aligned_q_eq = np.zeros_like(npz["charge_e_nm3"][eq_start:].astype(float))
            for fi in range(scaf_frames.shape[0]):
                z_c = circ_com_nm(scaf_frames[fi], lz)
                bin_c = int(round(z_c / dz - 0.5)) % z_bins
                sh_f = (z_bins // 2) - bin_c
                for nm in sp_names:
                    aligned_eq[nm][fi] = np.roll(eq_prof[nm][fi], sh_f)
                aligned_q_eq[fi] = np.roll(npz["charge_e_nm3"][eq_start + fi].astype(float), sh_f)

            # Also compute fixed-nanometer core mass fraction (|z| <= 18.4 nm, matching 40% of 92 nm box) and fixed-nm dense/outer concentration
            z_al = (np.arange(z_bins) + 0.5) * dz - 0.5 * lz
            fixed18_mask = np.abs(z_al) <= 18.4
            fixed7_mask = np.abs(z_al) <= 7.36
            fixed_outer_mask = np.abs(z_al) >= 30.0

            # Per-species raw and frame-aligned block metrics (5 x 3 ns blocks across 15-30 ns)
            sp_metrics = {}
            for nm in sp_names:
                mp = mean_prof[nm]
                c_core = float(np.mean(mp[core_sl]))
                c_dil = float(np.mean(mp[dil_idx]))
                c_iface = float(np.mean(mp[iface_idx]))
                kp = c_core / max(0.02, c_dil)
                f40 = float(np.sum(mp[core40_sl]) / max(1e-8, np.sum(mp)))
                blocks = np.array_split(eq_prof[nm], 5)
                b_kps = [float(np.mean(b[:, core_sl])) / max(0.02, float(np.mean(b[:, dil_idx]))) for b in blocks]
                b_cdils = [float(np.mean(b[:, dil_idx])) for b in blocks]
                b_cdenses = [float(np.mean(b[:, core_sl])) for b in blocks]
                b_f40s = [float(np.sum(b.mean(axis=0)[core40_sl]) / max(1e-8, np.sum(b.mean(axis=0)))) for b in blocks]
                b_ifaces = [float(np.mean(b[:, iface_idx])) / max(0.02, float(np.mean(b[:, dil_idx]))) for b in blocks]
                kp_sem = float(np.std(b_kps, ddof=1) / math.sqrt(len(b_kps)))

                # Peak-aligned (frame-by-frame COM-centered) metrics
                mp_al = aligned_eq[nm].mean(axis=0)
                c_core_al = float(np.mean(mp_al[core_sl]))
                c_dil_al = float(np.mean(mp_al[dil_idx]))
                c_iface_al = float(np.mean(mp_al[iface_idx]))
                kp_al = c_core_al / max(0.02, c_dil_al)
                kp_iface_al = c_iface_al / max(0.02, c_dil_al)
                f_fixed18nm = float(np.sum(mp_al[fixed18_mask]) / max(1e-8, np.sum(mp_al)))
                c_core_fixed7nm = float(np.mean(mp_al[fixed7_mask]))
                c_outer_30nm = float(np.mean(mp_al[fixed_outer_mask]))
                blocks_al = np.array_split(aligned_eq[nm], 5)
                b_kps_al = [float(np.mean(b[:, core_sl])) / max(0.02, float(np.mean(b[:, dil_idx]))) for b in blocks_al]
                b_kps_if_al = [float(np.mean(b[:, iface_idx])) / max(0.02, float(np.mean(b[:, dil_idx]))) for b in blocks_al]
                b_f_fixed18 = [float(np.sum(b.mean(axis=0)[fixed18_mask]) / max(1e-8, np.sum(b.mean(axis=0)))) for b in blocks_al]

                sp_metrics[nm] = {
                    "c_dense": c_core,
                    "c_dil_raw": c_dil,
                    "c_iface": c_iface,
                    "Kp": kp,
                    "Kp_SEM": kp_sem,
                    "f_core40": f40,
                    "f_fixed18nm": f_fixed18nm,
                    "c_core_fixed7nm": c_core_fixed7nm,
                    "c_outer_30nm": c_outer_30nm,
                    "block_Kps": b_kps,
                    "block_cdils": b_cdils,
                    "block_cdenses": b_cdenses,
                    "block_f40s": b_f40s,
                    "block_f_fixed18": b_f_fixed18,
                    "block_Kp_ifaces": b_ifaces,
                    "c_dense_aligned": c_core_al,
                    "c_dil_aligned": c_dil_al,
                    "c_iface_aligned": c_iface_al,
                    "Kp_aligned": kp_al,
                    "Kp_iface_aligned": kp_iface_al,
                    "block_Kps_aligned": b_kps_al,
                    "block_Kp_ifaces_aligned": b_kps_if_al,
                }
                cg_profiles_npz[f"{jid}__mean__{nm}"] = mp
                cg_profiles_npz[f"{jid}__sem__{nm}"] = sem_prof[nm]
                cg_profiles_npz[f"{jid}__aligned_mean__{nm}"] = mp_al

            cg_profiles_npz[f"{jid}__z_nm"] = z_centers
            cg_profiles_npz[f"{jid}__q_mean"] = q_eq
            cg_profiles_npz[f"{jid}__q_aligned"] = aligned_q_eq.mean(axis=0)

            # Correlations: runner r_coloc = corr(sp0, sp1); also compute drug-scaffold & drug-total_macro correlations
            r_sp0_sp1 = None
            if len(sp_names) >= 2:
                p0, p1 = mean_prof[sp_names[0]], mean_prof[sp_names[1]]
                if np.std(p0) > 1e-9 and np.std(p1) > 1e-9:
                    r_sp0_sp1 = float(np.corrcoef(p0, p1)[0, 1])

            r_drug_scaf, r_drug_totmacro = None, None
            if drug_names:
                dn = drug_names[0]
                dp = mean_prof[dn]
                if np.std(dp) > 1e-9 and np.std(mean_prof[scaf]) > 1e-9:
                    r_drug_scaf = float(np.corrcoef(dp, mean_prof[scaf])[0, 1])
                if np.std(dp) > 1e-9 and np.std(tot_macro_mean) > 1e-9:
                    r_drug_totmacro = float(np.corrcoef(dp, tot_macro_mean)[0, 1])

            # Slab FWHM (nm)
            p_dil_tot = float(np.mean(tot_macro_mean[dil_idx]))
            p_max_tot = float(np.max(tot_macro_mean))
            fwhm_nm = float(np.sum(tot_macro_mean >= p_dil_tot + 0.5 * (p_max_tot - p_dil_tot)) * dz)

            # Verify match with LIVE_SIM_P21_FUS_G3BP1_SUMMARY.csv
            foc_m = sp_metrics[focal]
            kp_diff = abs(foc_m["Kp"] - float(live_row["Kp_focal"]))
            vm_diff = abs(round(donnan_mv, 2) - float(live_row["donnan_Vm_core_mV"]))
            f40_diff = abs(round(foc_m["f_core40"], 4) - float(live_row["f_core40_focal"]))
            verified_ok = (kp_diff < 0.01) and (vm_diff <= 0.02) and (f40_diff <= 0.0005)

            rec = {
                "job_id": jid,
                "suite": suite,
                "init_geometry": j["params"]["init_geometry"],
                "ionic_M": ionic_m,
                "box_nm": [lx, ly, round(lz, 3)],
                "lz_nm": round(lz, 3),
                "particle_count": rs["particle_count"],
                "focal_species": focal,
                "scaffold_species": scaf,
                "species_names": sp_names,
                "macro_names": macro_names,
                "drug_names": drug_names,
                "donnan_Vm_core_mV": round(donnan_mv, 3),
                "fwhm_nm": round(fwhm_nm, 2),
                "r_coloc_runner": round(r_sp0_sp1, 4) if r_sp0_sp1 is not None else None,
                "r_drug_scaf": round(r_drug_scaf, 4) if r_drug_scaf is not None else None,
                "r_drug_totmacro": round(r_drug_totmacro, 4) if r_drug_totmacro is not None else None,
                "sp_metrics": sp_metrics,
                "verified_match": verified_ok,
            }
            cg_records.append(rec)
            master_audit_rows.append({
                "job_id": jid,
                "suite": suite,
                "engine": engine,
                "status": rs["status"],
                "worker_id": rs["worker_id"],
                "ionic_M": ionic_m,
                "debye_length_nm": rs["debye_length_nm"],
                "init_geometry": j["params"]["init_geometry"],
                "lz_nm": round(lz, 2),
                "particles_or_atoms": rs["particle_count"],
                "focal_species": focal,
                "Kp_focal_live": float(live_row["Kp_focal"]),
                "Kp_focal_cpu_audit": round(foc_m["Kp"], 3),
                "Kp_focal_SEM": round(foc_m["Kp_SEM"], 3),
                "c_dense_focal_mg_mL": round(foc_m["c_dense"], 3),
                "c_dil_focal_mg_mL": round(foc_m["c_dil_raw"], 4),
                "f_core40_focal": round(foc_m["f_core40"], 4),
                "donnan_Vm_core_mV": round(donnan_mv, 2),
                "r_coloc_runner": round(r_sp0_sp1, 4) if r_sp0_sp1 is not None else np.nan,
                "unwrapped_rmsd_eq_A": np.nan,
                "latch1_dist_A": np.nan,
                "latch2_dist_A": np.nan,
                "elapsed_min": rs["elapsed_min"],
                "verified_match_live_csv": verified_ok,
            })
            print(f"  {jid:<48} | Lz={lz:5.1f} | foc={focal:<12} | Kp={foc_m['Kp']:9.3f}±{foc_m['Kp_SEM']:7.2f} (al={foc_m['Kp_aligned']:8.2f}) | c_dense={foc_m['c_dense']:6.1f} | c_dil={foc_m['c_dil_raw']:6.3f} | f40={foc_m['f_core40']:.4f} | Vm={donnan_mv:+6.2f}mV | match={verified_ok}")

    # 3. Deep audit of ALL 12 Explicit-Water All-Atom MD jobs (P21B)
    print("\n=== 3. DEEP EXPLICIT-WATER ALL-ATOM MD AUDIT (12 JOBS: P21B) ===")
    md_records = []
    md_npz_dict = {}

    for j in manifest["jobs"]:
        if j["engine"] != "amber14_explicit_md":
            continue
        jid = j["job_id"]
        d = RESULTS_DIR / jid
        rs = json.loads((d / "result_summary.json").read_text(encoding="utf-8"))
        live_row = live_df.loc[jid]
        cmeta = json.loads((d / "ca_meta.json").read_text(encoding="utf-8"))
        npz = np.load(d / "ca_trajectory.npz")

        ca_nm = npz["ca_nm"].astype(np.float64)
        box_nm = npz["box_nm"].astype(np.float64)
        ca_res = npz["ca_res"].astype(int)
        ca_ch = np.asarray(npz["ca_ch"])
        ca_seg = npz["ca_seg"].astype(int)

        xyz_u = _unwrap_segmentwise(ca_nm, box_nm, ca_seg)
        n_frames = len(xyz_u)
        eq_start = max(1, n_frames // 2)  # frames 75..150 (7.5 to 15.0 ns)

        # Check max frame-to-frame COM jump across segments (PBC artifact audit, in Angstrom)
        max_com_jump_A = 0.0
        for sg in np.unique(ca_seg):
            sidx = np.where(ca_seg == sg)[0]
            coms = xyz_u[:, sidx, :].mean(axis=1) * 10.0
            jumps = np.linalg.norm(np.diff(coms, axis=0), axis=1)
            max_com_jump_A = max(max_com_jump_A, float(np.max(jumps)))

        # Full trajectory RMSD & Rg (in Angstrom)
        rmsd_ts_A = np.zeros(n_frames)
        rg_ts_A = np.zeros(n_frames)
        aligned_all = np.zeros_like(xyz_u)
        for f in range(n_frames):
            r_nm, p_rot = _kabsch_rmsd(xyz_u[f], xyz_u[0])
            rmsd_ts_A[f] = r_nm * 10.0
            aligned_all[f] = p_rot * 10.0  # store in Angstrom
            c_f = xyz_u[f] - xyz_u[f].mean(axis=0)
            rg_ts_A[f] = float(np.sqrt(np.mean(np.sum(c_f**2, axis=1)))) * 10.0

        eq_aligned_A = aligned_all[eq_start:]
        rmsf_A = np.sqrt(np.mean(np.sum((eq_aligned_A - np.mean(eq_aligned_A, axis=0)) ** 2, axis=2), axis=0))
        rmsd_eq_A = float(np.mean(rmsd_ts_A[eq_start:]))
        rg_eq_A = float(np.mean(rg_ts_A[eq_start:]))

        params = j["params"]
        keep_chains = list(params.get("keep_chains", ["A"]))
        r1_lo, r1_hi = params.get("region1_res", [495, 565])
        r2_lo, r2_hi = params.get("region2_res", [540, 565])
        m1_runner = (ca_ch == keep_chains[0]) & (ca_res >= r1_lo) & (ca_res <= r1_hi)
        m2_runner = (ca_ch == keep_chains[0]) & (ca_res >= r2_lo) & (ca_res <= r2_hi)
        rmsf_r1_runner = float(np.mean(rmsf_A[m1_runner]))
        rmsf_r2_runner = float(np.mean(rmsf_A[m2_runner]))

        def pair_ts_A(pair):
            (c1, r1), (c2, r2) = pair
            i1 = np.where((ca_ch == c1) & (ca_res == r1))[0][0]
            i2 = np.where((ca_ch == c2) & (ca_res == r2))[0][0]
            return np.linalg.norm(xyz_u[:, i1, :] - xyz_u[:, i2, :], axis=1) * 10.0

        l1_ts_A = pair_ts_A(params["latch1_pair"])
        l2_ts_A = pair_ts_A(params["latch2_pair"])
        l1_eq_A = float(np.mean(l1_ts_A[eq_start:]))
        l2_eq_A = float(np.mean(l2_ts_A[eq_start:]))

        # Native C-alpha contact fraction Q_native (< 8.0 A, |i-j| >= 4 or inter-chain)
        d0 = np.linalg.norm(xyz_u[0, :, None, :] - xyz_u[0, None, :, :], axis=-1) * 10.0
        idx_grid = np.abs(np.arange(len(ca_res))[:, None] - np.arange(len(ca_res))[None, :])
        same_ch = ca_ch[:, None] == ca_ch[None, :]
        nat_mask = np.triu((d0 < 8.0) & ((~same_ch) | (idx_grid >= 4)), k=1)
        n_nat = int(np.sum(nat_mask))
        q_nat_eq = []
        for f in range(eq_start, n_frames):
            df = np.linalg.norm(xyz_u[f, :, None, :] - xyz_u[f, None, :, :], axis=-1) * 10.0
            q_nat_eq.append(float(np.sum(df[nat_mask] < 9.6)) / max(1, n_nat))  # 1.2x soft cutoff
        q_native_mean = float(np.mean(q_nat_eq))

        # System-specific deep structural observables
        extra_md = {}
        if params["pdb_file"] == "4FDD.pdb":
            # Chain A: KapB2 (371-890); Chain B: FUS PY-NLS (507-526)
            m_pynls = (ca_ch == "B") & (ca_res >= 507) & (ca_res <= 526)
            m_pynls_ep1 = (ca_ch == "B") & (ca_res >= 507) & (ca_res <= 514)  # N-term hydrophobic/basic segment
            m_pynls_rgg = (ca_ch == "B") & (ca_res >= 515) & (ca_res <= 522)  # Epitope 2 (Arg514-Arg522 incl R521)
            m_pynls_py = (ca_ch == "B") & (ca_res >= 523) & (ca_res <= 526)   # Epitope 3 (R524-P525-Y526 PY motif)
            m_kap = (ca_ch == "A")

            # Align strictly on KapB2 Chain A to measure FUS PY-NLS peptide pose drift & per-residue RMSF in KapB2 frame!
            kap_idx = np.where(m_kap)[0]
            pep_idx = np.where(m_pynls)[0]
            pep_in_kap_frame = []
            pep_pose_rmsd_A = []
            inter_contacts_8A = []
            inter_contacts_ep2 = []
            inter_contacts_ep3 = []
            min_dist_521_A = []
            min_dist_525_A = []
            min_dist_526_A = []

            # Ref frame 0 aligned on KapB2
            kap0_c = xyz_u[0, kap_idx].mean(axis=0)
            kap0 = xyz_u[0, kap_idx] - kap0_c
            pep0_in_kap = (xyz_u[0, pep_idx] - kap0_c) * 10.0

            i_521 = np.where((ca_ch == "B") & (ca_res == 521))[0][0]
            i_525 = np.where((ca_ch == "B") & (ca_res == 525))[0][0]
            i_526 = np.where((ca_ch == "B") & (ca_res == 526))[0][0]
            ep2_idx = np.where(m_pynls_rgg)[0]
            ep3_idx = np.where(m_pynls_py)[0]

            pep_pose_rmsd_ts = np.zeros(n_frames)
            inter_contacts_ts = np.zeros(n_frames)
            for f in range(n_frames):
                kf_c = xyz_u[f, kap_idx].mean(axis=0)
                Pc = xyz_u[f, kap_idx] - kf_c
                U, _, Vt = np.linalg.svd(Pc.T @ kap0)
                det = np.linalg.det(Vt.T @ U.T)
                R = Vt.T @ np.diag([1.0, 1.0, 1.0 if det >= 0 else -1.0]) @ U.T
                pep_rot_A = ((xyz_u[f, pep_idx] - kf_c) @ R.T) * 10.0
                pose_rmsd = float(np.sqrt(np.mean(np.sum((pep_rot_A - pep0_in_kap) ** 2, axis=1))))
                pep_pose_rmsd_ts[f] = pose_rmsd

                d_ab = np.linalg.norm(xyz_u[f, kap_idx][:, None, :] - xyz_u[f, pep_idx][None, :, :], axis=-1) * 10.0
                inter_contacts_ts[f] = float(np.sum(d_ab < 8.0))

                if f >= eq_start:
                    pep_in_kap_frame.append(pep_rot_A)
                    pep_pose_rmsd_A.append(pose_rmsd)
                    inter_contacts_8A.append(float(np.sum(d_ab < 8.0)))
                    d_ep2 = np.linalg.norm(xyz_u[f, kap_idx][:, None, :] - xyz_u[f, ep2_idx][None, :, :], axis=-1) * 10.0
                    d_ep3 = np.linalg.norm(xyz_u[f, kap_idx][:, None, :] - xyz_u[f, ep3_idx][None, :, :], axis=-1) * 10.0
                    inter_contacts_ep2.append(float(np.sum(d_ep2 < 8.0)))
                    inter_contacts_ep3.append(float(np.sum(d_ep3 < 8.0)))
                    min_dist_521_A.append(float(np.min(np.linalg.norm(xyz_u[f, kap_idx] - xyz_u[f, i_521], axis=1) * 10.0)))
                    min_dist_525_A.append(float(np.min(np.linalg.norm(xyz_u[f, kap_idx] - xyz_u[f, i_525], axis=1) * 10.0)))
                    min_dist_526_A.append(float(np.min(np.linalg.norm(xyz_u[f, kap_idx] - xyz_u[f, i_526], axis=1) * 10.0)))

            pep_in_kap_arr = np.asarray(pep_in_kap_frame)
            pep_rmsf_in_kap_A = np.sqrt(np.mean(np.sum((pep_in_kap_arr - np.mean(pep_in_kap_arr, axis=0)) ** 2, axis=2), axis=0))

            extra_md = {
                "pynls_chainB_rmsf_mean_A": float(np.mean(rmsf_A[m_pynls])),
                "pynls_in_kap_rmsf_mean_A": float(np.mean(pep_rmsf_in_kap_A)),
                "pynls_ep1_507_514_rmsf_A": float(np.mean(pep_rmsf_in_kap_A[:8])),
                "pynls_ep2_515_522_rmsf_A": float(np.mean(pep_rmsf_in_kap_A[8:16])),
                "pynls_ep3_523_526_rmsf_A": float(np.mean(pep_rmsf_in_kap_A[16:])),
                "res521_rmsf_in_kap_A": float(pep_rmsf_in_kap_A[14]),  # 507 + 14 = 521
                "res525_rmsf_in_kap_A": float(pep_rmsf_in_kap_A[18]),  # 507 + 18 = 525
                "res526_rmsf_in_kap_A": float(pep_rmsf_in_kap_A[19]),  # 507 + 19 = 526
                "pynls_pose_rmsd_in_kap_A": float(np.mean(pep_pose_rmsd_A)),
                "inter_contacts_8A": float(np.mean(inter_contacts_8A)),
                "inter_contacts_ep2_8A": float(np.mean(inter_contacts_ep2)),
                "inter_contacts_ep3_8A": float(np.mean(inter_contacts_ep3)),
                "min_dist_521_kap_A": float(np.mean(min_dist_521_A)),
                "min_dist_525_kap_A": float(np.mean(min_dist_525_A)),
                "min_dist_526_kap_A": float(np.mean(min_dist_526_A)),
            }
            md_npz_dict[f"{jid}__pep_rmsf_in_kap_A"] = pep_rmsf_in_kap_A
            md_npz_dict[f"{jid}__pep_pose_rmsd_ts"] = pep_pose_rmsd_ts
            md_npz_dict[f"{jid}__inter_contacts_ts"] = inter_contacts_ts
        else:
            # 4FCM: G3BP1 NTF2L domain (Chain A, residues 1..139; WT vs F33W Caprin1/USP10 FG-motif pocket mutant)
            # Check FG-binding hydrophobic pocket cleft distances & pocket RMSF
            # In G3BP1 NTF2L (4FCM), Phe33 sits on alpha2/beta-sheet lining the FG-peptide pocket alongside Phe15, Phe124, Val11, Arg32
            m_fg_pocket = np.isin(ca_res, [11, 13, 15, 17, 30, 32, 33, 36, 120, 122, 124, 126])
            i_15 = np.where(ca_res == 15)[0][0]
            i_33 = np.where(ca_res == 33)[0][0]
            i_124 = np.where(ca_res == 124)[0][0]
            i_11 = np.where(ca_res == 11)[0][0]
            # Pocket triangle area (15 - 33 - 124) in A^2 across equilibrated frames
            v1 = (xyz_u[eq_start:, i_33] - xyz_u[eq_start:, i_15]) * 10.0
            v2 = (xyz_u[eq_start:, i_124] - xyz_u[eq_start:, i_15]) * 10.0
            tri_area_A2 = 0.5 * np.linalg.norm(np.cross(v1, v2), axis=1)
            d_15_124 = np.linalg.norm((xyz_u[eq_start:, i_15] - xyz_u[eq_start:, i_124]) * 10.0, axis=1)
            d_11_33 = np.linalg.norm((xyz_u[eq_start:, i_11] - xyz_u[eq_start:, i_33]) * 10.0, axis=1)
            extra_md = {
                "fg_pocket_rmsf_A": float(np.mean(rmsf_A[m_fg_pocket])),
                "res33_rmsf_A": float(rmsf_A[i_33]),
                "fg_pocket_area_A2": float(np.mean(tri_area_A2)),
                "dist_15_124_A": float(np.mean(d_15_124)),
                "dist_11_33_A": float(np.mean(d_11_33)),
                "global_rmsf_mean_A": float(np.mean(rmsf_A)),
            }

        verified_md = (
            abs(round(rmsd_eq_A, 3) - float(live_row["unwrapped_rmsd_eq_A"])) <= 0.002
            and abs(round(l1_eq_A, 3) - float(live_row["latch1_dist_A"])) <= 0.002
            and abs(round(l2_eq_A, 3) - float(live_row["latch2_dist_A"])) <= 0.002
        )

        rec_md = {
            "job_id": jid,
            "pdb_file": params["pdb_file"],
            "n_solvated_atoms": rs["n_solvated_atoms"],
            "n_ca": len(ca_res),
            "n_segments": int(len(np.unique(ca_seg))),
            "max_com_jump_A": round(max_com_jump_A, 3),
            "unwrapped_rmsd_eq_A": round(rmsd_eq_A, 4),
            "rg_eq_A": round(rg_eq_A, 4),
            "q_native": round(q_native_mean, 4),
            "rmsf_region1_runner_A": round(rmsf_r1_runner, 4),
            "rmsf_region2_runner_A": round(rmsf_r2_runner, 4),
            "latch1_dist_A": round(l1_eq_A, 4),
            "latch2_dist_A": round(l2_eq_A, 4),
            "elapsed_min": rs["elapsed_min"],
            "verified_match": verified_md,
            **extra_md,
        }
        md_records.append(rec_md)
        md_npz_dict[f"{jid}__eq_aligned_A"] = eq_aligned_A.astype(np.float32)
        md_npz_dict[f"{jid}__xyz_u_eq_A"] = (xyz_u[eq_start:] * 10.0).astype(np.float32)
        md_npz_dict[f"{jid}__rmsd_ts_A"] = rmsd_ts_A
        md_npz_dict[f"{jid}__rg_ts_A"] = rg_ts_A
        md_npz_dict[f"{jid}__rmsf_A"] = rmsf_A
        md_npz_dict[f"{jid}__l1_ts_A"] = l1_ts_A
        md_npz_dict[f"{jid}__l2_ts_A"] = l2_ts_A
        md_npz_dict[f"{jid}__ca_res"] = ca_res
        md_npz_dict[f"{jid}__ca_ch"] = ca_ch

        master_audit_rows.append({
            "job_id": jid,
            "suite": j["suite"],
            "engine": j["engine"],
            "status": rs["status"],
            "worker_id": rs["worker_id"],
            "ionic_M": float(params["ionic_M"]),
            "debye_length_nm": round(ld_150, 4),
            "init_geometry": "dodecahedron_PME",
            "lz_nm": np.nan,
            "particles_or_atoms": rs["n_solvated_atoms"],
            "focal_species": params["pdb_file"].replace(".pdb", ""),
            "Kp_focal_live": np.nan,
            "Kp_focal_cpu_audit": np.nan,
            "Kp_focal_SEM": np.nan,
            "c_dense_focal_mg_mL": np.nan,
            "c_dil_focal_mg_mL": np.nan,
            "f_core40_focal": np.nan,
            "donnan_Vm_core_mV": np.nan,
            "r_coloc_runner": np.nan,
            "unwrapped_rmsd_eq_A": round(rmsd_eq_A, 3),
            "latch1_dist_A": round(l1_eq_A, 3),
            "latch2_dist_A": round(l2_eq_A, 3),
            "elapsed_min": rs["elapsed_min"],
            "verified_match_live_csv": verified_md,
        })
        print(f"  {jid:<38} | atoms={rs['n_solvated_atoms']:6d} | segs={len(np.unique(ca_seg))} | maxJump={max_com_jump_A:4.2f}A | RMSD={rmsd_eq_A:.3f}A | Rg={rg_eq_A:.3f}A | Q={q_native_mean:.4f} | L1={l1_eq_A:.3f}A | L2={l2_eq_A:.3f}A | match={verified_md} | extra={ {k: round(v,3) for k,v in extra_md.items()} }")

    master_df = pd.DataFrame(master_audit_rows)
    n_verified = int(master_df["verified_match_live_csv"].sum())
    print(f"\n=== VERIFICATION SUMMARY: {n_verified} / {len(master_df)} JOBS MATCH LIVE CSV EXACTLY ===")
    assert n_verified == 36, f"Expected 36/36 verified matches, got {n_verified}"

    # Save caches & initial tables
    master_df.to_csv(OUT_TABLES / "Table1_Master_36_Jobs_Verified_Audit.csv", index=False)
    seq_df.to_csv(OUT_TABLES / "Table7_Sequence_and_Pharmacophore_Biophysics.csv", index=False)
    np.savez_compressed(
        OUT_CACHE / "p21_extracted_cache.npz",
        cg_json=json.dumps(cg_records),
        md_json=json.dumps(md_records),
    )
    np.savez_compressed(OUT_CACHE / "p21_cg_profiles.npz", **cg_profiles_npz)
    np.savez_compressed(OUT_CACHE / "p21_md_trajs.npz", **md_npz_dict)
    print("Saved Table1, Table7, and extracted caches successfully.")


if __name__ == "__main__":
    main()
