#!/usr/bin/env python3
"""
Deep Mechanistic, Time-Course, Interfacial Thermodynamics, and All-Atom PCA Audit for Sim_P20.
Strictly CPU-only.
"""
import os
os.environ["CUDA_VISIBLE_DEVICES"] = ""

import json
import math
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

DATA_ROOT = Path(r"Z:\Matt\Sim_P20_Anesthetics_Synaptic_Condensates_gnomAD")
RESULTS_DIR = DATA_ROOT / "results"
MANIFEST_PATH = DATA_ROOT / "p20_manifest.json"
OUT_ROOT = Path(r"Z:\Matt\Sim_P20_Anesthetics_Analysis_Results")
OUT_CACHE = OUT_ROOT / "cache"

R_KJ = 8.314462618e-3
KCAL_PER_KJ = 1.0 / 4.184
TEMP_K = 310.15
RT_KJ = R_KJ * TEMP_K
RT_KCAL = RT_KJ * KCAL_PER_KJ


def circ_com_nm(profile, lz):
    z_bins = len(profile)
    z = (np.arange(z_bins) + 0.5) * (lz / z_bins)
    ang = 2.0 * np.pi * z / lz
    s = float(np.sum(profile * np.sin(ang)))
    c = float(np.sum(profile * np.cos(ang)))
    return (math.atan2(s, c) % (2.0 * math.pi)) * lz / (2.0 * math.pi)


def circ_dist_nm(z1, z2, lz):
    d = abs(z1 - z2) % lz
    return min(d, lz - d)


def block_welch(b1, b2):
    b1, b2 = np.asarray(b1, float), np.asarray(b2, float)
    t, p = stats.ttest_ind(b2, b1, equal_var=False)
    s1, s2 = np.std(b1, ddof=1), np.std(b2, ddof=1)
    sp = math.sqrt(((len(b1)-1)*s1**2 + (len(b2)-1)*s2**2) / (len(b1)+len(b2)-2))
    d = (np.mean(b2) - np.mean(b1)) / sp if sp > 0 else 0.0
    J = 1.0 - 3.0 / (4.0*(len(b1)+len(b2)-2) - 1.0)
    return float(t), float(p), float(d * J)


def main():
    manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    cache = np.load(OUT_CACHE / "p20_extracted_cache.npz", allow_pickle=True)
    cg_records = json.loads(str(cache["cg_json"]))
    cg_by_id = {r["job_id"]: r for r in cg_records}
    md_trajs = np.load(OUT_CACHE / "p20_md_trajs.npz")

    # ---------------------------------------------------------
    # 1. Time-course & COM-separation audit for all P20A & P20C
    # ---------------------------------------------------------
    print("=== 1. CG CONVERGENCE, SLAB-VS-DISP, AND SCAFFOLD-CLIENT DEMIXING SEPARATION ===")
    cg_ts_cache = {}
    extra_cg = {}
    for j in manifest["jobs"]:
        if j["engine"] != "calvados2_slab_cg":
            continue
        jid = j["job_id"]
        npz = np.load(RESULTS_DIR / jid / "species_z_profiles.npz")
        lz = float(npz["lz_nm"])
        comps = j["params"]["components"]
        prot_names = [c["name"] for c in comps if len(c["sequence"]) >= 10]
        drug_names = [c["name"] for c in comps if len(c["sequence"]) < 10]
        scaf = j["params"]["scaffold_species"]
        focal = j["params"]["focal_species"]
        n_f, z_bins = npz[prot_names[0]].shape
        eq_start = n_f // 2
        core_sl = slice(int(z_bins * 0.42), int(z_bins * 0.58))
        dil_idx = np.r_[0:int(z_bins * 0.18), int(z_bins * 0.82):z_bins]
        dz = lz / z_bins

        # Time series (0.3 to 30.0 ns)
        t_ns = (np.arange(n_f) + 1) * 0.3
        kp_focal_ts = np.mean(npz[focal][:, core_sl], axis=1) / np.maximum(0.02, np.mean(npz[focal][:, dil_idx], axis=1))
        kp_scaf_ts = np.mean(npz[scaf][:, core_sl], axis=1) / np.maximum(0.02, np.mean(npz[scaf][:, dil_idx], axis=1))
        cdil_focal_ts = np.mean(npz[focal][:, dil_idx], axis=1)

        # Pairwise scaffold-client COM separation & r_coloc(t)
        sep_eq_mean, sep_eq_sd = np.nan, np.nan
        r_ts = np.full(n_f, np.nan)
        sep_ts = np.full(n_f, np.nan)
        if len(prot_names) >= 2:
            p0_all = npz[prot_names[0]].astype(float)
            p1_all = npz[prot_names[1]].astype(float)
            for f in range(n_f):
                if np.std(p0_all[f]) > 1e-9 and np.std(p1_all[f]) > 1e-9:
                    r_ts[f] = float(np.corrcoef(p0_all[f], p1_all[f])[0, 1])
                z0 = circ_com_nm(p0_all[f], lz)
                z1 = circ_com_nm(p1_all[f], lz)
                sep_ts[f] = circ_dist_nm(z0, z1, lz)
            sep_eq_mean = float(np.mean(sep_ts[eq_start:]))
            sep_eq_sd = float(np.std(sep_ts[eq_start:], ddof=1))

        # Check slab FWHM (width of total protein condensate above half-max excess)
        tot_p_eq = sum(npz[nm][eq_start:].astype(float) for nm in prot_names).mean(axis=0)
        p_dil = float(np.mean(tot_p_eq[dil_idx]))
        p_max = float(np.max(tot_p_eq))
        fwhm_nm = float(np.sum(tot_p_eq >= p_dil + 0.5 * (p_max - p_dil)) * dz)

        # Interfacial Gibbs excess for drug (if present): Gamma = 0.5 * integral (c_drug(z) - c_drug_dil) dz across condensate
        gamma_mg_m2 = np.nan
        drug_core_exc_pct = np.nan
        drug_iface_exc_pct = np.nan
        drug_max_enr = np.nan
        drug_max_z_nm = np.nan
        if drug_names:
            dn = drug_names[0]
            dp_eq = npz[dn][eq_start:].astype(float).mean(axis=0)
            # Align to total protein peak
            pk_tp = int(np.argmax(tot_p_eq))
            sh = (z_bins // 2) - pk_tp
            dp_roll = np.roll(dp_eq, sh)
            tp_roll = np.roll(tot_p_eq, sh)
            c_d_dil = float(np.mean(dp_roll[dil_idx]))
            # Integral of (c_drug - c_dil) over central 64% (covers core + both interfaces)
            mid_sl = slice(int(z_bins * 0.18), int(z_bins * 0.82))
            # 1 mg/mL = 1e-3 g/cm3 = 1e-6 mg/mm3; 1 mg/mL * 1 nm = 1e-3 mg/m2 = 1 ug/m2
            gamma_mg_m2 = 0.5 * float(np.sum(dp_roll[mid_sl] - c_d_dil) * dz) * 1e-3  # mg/m^2 per interface
            drug_core_exc_pct = 100.0 * (float(np.mean(dp_roll[core_sl])) / c_d_dil - 1.0)
            iface_idx = np.r_[int(z_bins * 0.26):int(z_bins * 0.42), int(z_bins * 0.58):int(z_bins * 0.74)]
            drug_iface_exc_pct = 100.0 * (float(np.mean(dp_roll[iface_idx])) / c_d_dil - 1.0)
            # Also check localized peak enrichment of drug in 3-bin smoothed profile
            dp_sm = np.convolve(np.r_[dp_roll[-1], dp_roll, dp_roll[0]], [1/3, 1/3, 1/3], mode="valid")
            drug_max_enr = float(np.max(dp_sm) / c_d_dil)
            drug_max_z_nm = (int(np.argmax(dp_sm)) - z_bins // 2) * dz

        # Check early (6-15 ns) vs late (15-30 ns) drift in Kp_focal
        drift_pct = 100.0 * (float(np.mean(kp_focal_ts[eq_start:])) - float(np.mean(kp_focal_ts[20:eq_start]))) / max(0.01, float(np.mean(kp_focal_ts[20:eq_start])))

        extra_cg[jid] = {
            "lz_nm": round(lz, 2),
            "fwhm_nm": round(fwhm_nm, 2),
            "sep_eq_nm": round(sep_eq_mean, 2) if not math.isnan(sep_eq_mean) else np.nan,
            "sep_eq_sd_nm": round(sep_eq_sd, 2) if not math.isnan(sep_eq_sd) else np.nan,
            "kp_drift_early_to_late_pct": round(drift_pct, 1),
            "gamma_ug_m2": round(gamma_mg_m2 * 1000.0, 3) if not math.isnan(gamma_mg_m2) else np.nan,
            "drug_core_exc_pct": round(drug_core_exc_pct, 2) if not math.isnan(drug_core_exc_pct) else np.nan,
            "drug_iface_exc_pct": round(drug_iface_exc_pct, 2) if not math.isnan(drug_iface_exc_pct) else np.nan,
            "drug_max_sm_enr": round(drug_max_enr, 3) if not math.isnan(drug_max_enr) else np.nan,
            "drug_max_z_nm": round(drug_max_z_nm, 2) if not math.isnan(drug_max_z_nm) else np.nan,
        }
        cg_ts_cache[f"{jid}__t_ns"] = t_ns
        cg_ts_cache[f"{jid}__kp_focal_ts"] = kp_focal_ts
        cg_ts_cache[f"{jid}__kp_scaf_ts"] = kp_scaf_ts
        cg_ts_cache[f"{jid}__cdil_focal_ts"] = cdil_focal_ts
        cg_ts_cache[f"{jid}__r_ts"] = r_ts
        cg_ts_cache[f"{jid}__sep_ts"] = sep_ts

        print(f"  {jid:<46} | Lz={lz:5.1f} | FWHM={fwhm_nm:5.1f}nm | sep={str(extra_cg[jid]['sep_eq_nm']):<6}nm | drift={drift_pct:+5.1f}% | drugCore={str(extra_cg[jid]['drug_core_exc_pct']):<6}% | drugIf={str(extra_cg[jid]['drug_iface_exc_pct']):<6}%")

    # ---------------------------------------------------------
    # 2. Block-level statistical comparisons for P20A headlines
    # ---------------------------------------------------------
    print("\n=== 2. BLOCK-LEVEL (5 x 3 ns EQUILIBRATED BLOCKS) COMPARISONS IN P20A & P20C ===")
    comparisons = [
        # Excitatory PSD95/SynGAP1 vs WT
        ("Excitatory_E", "P20A_08_PSD95_SynGAP1_WT_slab", "P20A_12_PSD95_SynGAP1_plus_Propofol_slab", "SynGAP1", "+Propofol (180 mol)"),
        ("Excitatory_E", "P20A_08_PSD95_SynGAP1_WT_slab", "P20A_13_PSD95_SynGAP1_plus_Sevoflurane_slab", "SynGAP1", "+Sevoflurane (180 mol)"),
        ("Excitatory_E", "P20A_08_PSD95_SynGAP1_WT_slab", "P20C_01_PSD95_SynGAP1_Propofol_0e", "SynGAP1", "+Propofol (60 mol tracer)"),
        ("Excitatory_E", "P20A_08_PSD95_SynGAP1_WT_slab", "P20C_02_PSD95_SynGAP1_Isoflurane_0e", "SynGAP1", "+Isoflurane (60 mol tracer)"),
        ("Excitatory_E", "P20A_08_PSD95_SynGAP1_WT_slab", "P20C_03_PSD95_SynGAP1_Sevoflurane_0e", "SynGAP1", "+Sevoflurane (60 mol tracer)"),
        ("Excitatory_E", "P20A_08_PSD95_SynGAP1_WT_slab", "P20C_04_PSD95_SynGAP1_Ketamine_plus1e", "SynGAP1", "+Ketamine +1e (60 mol)"),
        ("Excitatory_gnomAD", "P20A_08_PSD95_SynGAP1_WT_slab", "P20A_10_PSD95_SynGAP1_EAS_A1045G_I1115T_slab", "SynGAP1_EAS", "EAS SynGAP1 A1045G/I1115T"),
        ("Excitatory_gnomAD", "P20A_08_PSD95_SynGAP1_WT_slab", "P20A_11_PSD95_ASJ_H267R_SynGAP1_slab", "SynGAP1", "ASJ DLG4 H267R"),
        # Inhibitory GPHN/GABRA1 vs WT
        ("Inhibitory_I", "P20A_14_GPHN_GABRA1_WT_slab", "P20A_17_GPHN_GABRA1_plus_Propofol_slab", "GABRA1", "+Propofol (180 mol)"),
        ("Inhibitory_I", "P20A_14_GPHN_GABRA1_WT_slab", "P20A_18_GPHN_GABRA1_plus_Etomidate_slab", "GABRA1", "+Etomidate (180 mol)"),
        ("Inhibitory_I", "P20A_14_GPHN_GABRA1_WT_slab", "P20C_05_GPHN_GABRA1_Etomidate_0e", "GABRA1", "+Etomidate (60 mol tracer)"),
        ("Inhibitory_gnomAD", "P20A_14_GPHN_GABRA1_WT_slab", "P20A_16_GPHN_AMR_N298S_GABRA1_slab", "GABRA1", "AMR GPHN N298S"),
        # Presynaptic SYN1 vs WT & PGx interaction
        ("Presynaptic_gnomAD", "P20A_01_SYN1_WT_slab", "P20A_03_SYN1_AFR_T567A_slab", "SYN1_T567A", "AFR SYN1 T567A vs WT"),
        ("Presynaptic_gnomAD", "P20A_01_SYN1_WT_slab", "P20A_04_SYN1_ASJ_H433Y_slab", "SYN1_H433Y", "ASJ SYN1 H433Y vs WT"),
        ("Presynaptic_Drug", "P20A_01_SYN1_WT_slab", "P20A_05_SYN1_WT_plus_Propofol_slab", "SYN1", "WT + Propofol vs WT"),
        ("Presynaptic_PGx", "P20A_03_SYN1_AFR_T567A_slab", "P20A_06_SYN1_AFR_T567A_plus_Propofol_slab", "SYN1_T567A", "AFR T567A + Propofol vs AFR T567A"),
        ("Presynaptic_Drug", "P20A_01_SYN1_WT_slab", "P20A_07_SYN1_WT_plus_Isoflurane_slab", "SYN1", "WT + Isoflurane vs WT"),
    ]
    comp_rows = []
    for grp, id1, id2, sp2, label in comparisons:
        r1, r2 = cg_by_id[id1], cg_by_id[id2]
        sp1 = r1["focal"]
        sd1, sd2 = r1["species_detail"][sp1], r2["species_detail"][sp2]
        t_kp, p_kp, g_kp = block_welch(sd1["Kp_blocks"], sd2["Kp_blocks"])
        t_cd, p_cd, g_cd = block_welch(sd1["cdil_blocks"], sd2["cdil_blocks"])
        ddg_kJ = sd2["dG_core_kJ"] - sd1["dG_core_kJ"]
        fold_kp = sd2["Kp"] / sd1["Kp"]
        # Also r_prot_prot if available
        t_r, p_r, dr = np.nan, np.nan, np.nan
        if "r_prot_prot_blocks" in r1 and "r_prot_prot_blocks" in r2:
            t_r, p_r, _ = block_welch(r1["r_prot_prot_blocks"], r2["r_prot_prot_blocks"])
            dr = r2["r_prot_prot"] - r1["r_prot_prot"]
        comp_rows.append({
            "group": grp, "comparison": label, "ref_job": id1, "test_job": id2,
            "Kp_ref": sd1["Kp"], "Kp_ref_SEM": sd1["Kp_SEM"],
            "Kp_test": sd2["Kp"], "Kp_test_SEM": sd2["Kp_SEM"],
            "Kp_fold": round(fold_kp, 3), "ddG_kJ_mol": round(ddg_kJ, 3), "ddG_kcal_mol": round(ddg_kJ * KCAL_PER_KJ, 3),
            "block_Welch_p_Kp": round(p_kp, 5), "block_g_Kp": round(g_kp, 2),
            "cdil_ref": sd1["c_dil"], "cdil_test": sd2["c_dil"],
            "cdil_diff": round(sd2["c_dil"] - sd1["c_dil"], 2),
            "block_Welch_p_cdil": round(p_cd, 5),
            "r_ref": r1.get("r_prot_prot"), "r_test": r2.get("r_prot_prot"),
            "dr": round(dr, 4) if not (isinstance(dr, float) and math.isnan(dr)) else np.nan,
            "block_Welch_p_r": round(p_r, 5) if not (isinstance(p_r, float) and math.isnan(p_r)) else np.nan,
        })
        print(f"  [{grp:<18}] {label:<34} | Kp: {sd1['Kp']:.3f}->{sd2['Kp']:.3f} ({fold_kp:.2f}x, p={p_kp:.4f}, ddG={ddg_kJ:+.2f} kJ) | cdil: {sd1['c_dil']:.1f}->{sd2['c_dil']:.1f} (p={p_cd:.4f}) | r: {r1.get('r_prot_prot')}->{r2.get('r_prot_prot')}")

    # ---------------------------------------------------------
    # 3. Inspect 2FU3 & 1PK8 structural context of top RMSF/dist shifts + PCA
    # ---------------------------------------------------------
    print("\n=== 3. ALL-ATOM MD STRUCTURAL CONTEXT & ESSENTIAL DYNAMICS (PCA) ===")
    for sys_id, wt_ids, mut_ids, mut_label in [
        ("1PK8_SYN1_Cdom",
         ["P20B_01_1PK8_SYN1_Cdom_WT_rep1", "P20B_02_1PK8_SYN1_Cdom_WT_rep2", "P20B_03_1PK8_SYN1_Cdom_WT_rep3"],
         ["P20B_04_1PK8_SYN1_Cdom_K269A_rep1", "P20B_05_1PK8_SYN1_Cdom_K269A_rep2", "P20B_06_1PK8_SYN1_Cdom_K269A_rep3"],
         "K269A"),
        ("2FU3_GPHN_Edom",
         ["P20B_07_2FU3_GPHN_Edom_WT_rep1", "P20B_08_2FU3_GPHN_Edom_WT_rep2", "P20B_09_2FU3_GPHN_Edom_WT_rep3"],
         ["P20B_10_2FU3_GPHN_Edom_V720G_rep1", "P20B_11_2FU3_GPHN_Edom_V720G_rep2", "P20B_12_2FU3_GPHN_Edom_V720G_rep3"],
         "V720G"),
    ]:
        ca_res = md_trajs[f"{wt_ids[0]}__ca_res"]
        # Check chain/segment breaks in ca_res
        gaps = [(int(ca_res[i]), int(ca_res[i+1])) for i in range(len(ca_res)-1) if ca_res[i+1] - ca_res[i] > 1]
        print(f"  {sys_id}: n_CA={len(ca_res)}, res range={ca_res[0]}..{ca_res[-1]}, chain/missing gaps={gaps}")

        # Reload aligned eq frames for PCA (1PK8 and 2FU3)
        from scipy.linalg import svd
        all_coords = []
        labels = []
        # Reference structure = WT rep1 frame 0
        npz0 = np.load(RESULTS_DIR / wt_ids[0] / "ca_trajectory.npz")
        # Quick unwrap helper
        def load_eq_aligned(jid, ref_xyz):
            nz = np.load(RESULTS_DIR / jid / "ca_trajectory.npz")
            ca = nz["ca_nm"].astype(np.float64)
            bx = nz["box_nm"].astype(np.float64)
            sg = nz["ca_seg"].astype(int)
            # unwrap
            out = ca.copy()
            segs = list(dict.fromkeys(sg.tolist()))
            for s in segs:
                idx = np.where(sg == s)[0]
                for f in range(1, len(out)):
                    inv_b = np.linalg.inv(bx[f])
                    d = out[f, idx].mean(0) - out[f-1, idx].mean(0)
                    out[f, idx] -= np.round(d @ inv_b) @ bx[f]
            if len(segs) > 1:
                idx0 = np.where(sg == segs[0])[0]
                for s in segs[1:]:
                    idx = np.where(sg == s)[0]
                    for f in range(len(out)):
                        inv_b = np.linalg.inv(bx[f])
                        d = out[f, idx].mean(0) - out[f, idx0].mean(0)
                        out[f, idx] -= np.round(d @ inv_b) @ bx[f]
            # Kabsch align eq frames (75..150) to ref_xyz
            Qc = ref_xyz - ref_xyz.mean(0)
            al = []
            for f in range(len(out)//2, len(out)):
                Pc = out[f] - out[f].mean(0)
                U, _, Vt = np.linalg.svd(Pc.T @ Qc)
                d = np.linalg.det(Vt.T @ U.T)
                R = Vt.T @ np.diag([1.0, 1.0, 1.0 if d >= 0 else -1.0]) @ U.T
                al.append((Pc @ R.T) * 10.0)  # Angstroms
            return np.asarray(al)

        ref_xyz = npz0["ca_nm"][0].astype(np.float64)
        # Ensure ref_xyz is unwrapped too
        segs0 = list(dict.fromkeys(npz0["ca_seg"].tolist()))
        if len(segs0) > 1:
            idx0 = np.where(npz0["ca_seg"] == segs0[0])[0]
            bx0 = npz0["box_nm"][0].astype(np.float64)
            inv_b0 = np.linalg.inv(bx0)
            for s in segs0[1:]:
                idx = np.where(npz0["ca_seg"] == s)[0]
                d = ref_xyz[idx].mean(0) - ref_xyz[idx0].mean(0)
                ref_xyz[idx] -= np.round(d @ inv_b0) @ bx0

        rep_blocks = {}
        for jid in wt_ids:
            al = load_eq_aligned(jid, ref_xyz)
            rep_blocks[jid] = al
            all_coords.append(al.reshape(len(al), -1))
            labels.extend(["WT"] * len(al))
        for jid in mut_ids:
            al = load_eq_aligned(jid, ref_xyz)
            rep_blocks[jid] = al
            all_coords.append(al.reshape(len(al), -1))
            labels.extend([mut_label] * len(al))

        X = np.vstack(all_coords)
        Xc = X - X.mean(axis=0)
        U, S, Vt = np.linalg.svd(Xc, full_matrices=False)
        var_exp = (S**2) / np.sum(S**2)
        proj = U[:, :3] * S[:3]
        labels_arr = np.array(labels)
        wt_p1 = proj[labels_arr == "WT", 0]
        mut_p1 = proj[labels_arr == mut_label, 0]
        wt_p2 = proj[labels_arr == "WT", 1]
        mut_p2 = proj[labels_arr == mut_label, 1]
        # Replicate means on PC1 and PC2
        n_eq = len(rep_blocks[wt_ids[0]])
        rep_pc1_wt = [float(np.mean(proj[i*n_eq:(i+1)*n_eq, 0])) for i in range(3)]
        rep_pc1_mut = [float(np.mean(proj[(i+3)*n_eq:(i+4)*n_eq, 0])) for i in range(3)]
        rep_pc2_wt = [float(np.mean(proj[i*n_eq:(i+1)*n_eq, 1])) for i in range(3)]
        rep_pc2_mut = [float(np.mean(proj[(i+3)*n_eq:(i+4)*n_eq, 1])) for i in range(3)]
        _, p_pc1 = stats.ttest_ind(rep_pc1_mut, rep_pc1_wt, equal_var=False)
        _, p_pc2 = stats.ttest_ind(rep_pc2_mut, rep_pc2_wt, equal_var=False)
        print(f"  {sys_id} PCA var explained: PC1={100*var_exp[0]:.1f}%, PC2={100*var_exp[1]:.1f}%, PC3={100*var_exp[2]:.1f}%")
        print(f"    PC1 rep means: WT={np.round(rep_pc1_wt,2)} vs {mut_label}={np.round(rep_pc1_mut,2)} (Welch p={p_pc1:.4f})")
        print(f"    PC2 rep means: WT={np.round(rep_pc2_wt,2)} vs {mut_label}={np.round(rep_pc2_mut,2)} (Welch p={p_pc2:.4f})")

        # Top PC1 loading residues
        pc1_load = np.linalg.norm(Vt[0].reshape(-1, 3), axis=1)
        top_pc1 = np.argsort(pc1_load)[::-1][:10]
        print(f"    PC1 top-loading residues: " + ", ".join(f"{ca_res[i]}({pc1_load[i]:.3f})" for i in top_pc1))

        # Check specific domain/subregion RMSF for 2FU3 (e.g. Subdomain III / IV / C-term / N-term 420-450)
        if "2FU3" in sys_id:
            for nm_reg, lo, hi in [("N-term/Subdom-III loop (420-450)", 420, 450),
                                   ("Subdom-IVb / MoCo loop (530-560)", 530, 560),
                                   ("Central core (561-704)", 561, 704),
                                   ("C-term dimer/V720 loop (705-735)", 705, 735)]:
                msk = (ca_res >= lo) & (ca_res <= hi)
                v_wt = [float(np.mean(md_trajs[f"{k}__rmsf"][msk])) for k in wt_ids]
                v_mut = [float(np.mean(md_trajs[f"{k}__rmsf"][msk])) for k in mut_ids]
                _, pw = stats.ttest_ind(v_mut, v_wt, equal_var=False)
                print(f"    2FU3 {nm_reg:<34}: WT={np.mean(v_wt):.3f}+/-{np.std(v_wt,ddof=1):.3f} -> V720G={np.mean(v_mut):.3f}+/-{np.std(v_mut,ddof=1):.3f} (diff={np.mean(v_mut)-np.mean(v_wt):+.3f} A, p={pw:.4f})")

        cg_ts_cache[f"PCA__{sys_id}__proj"] = proj
        cg_ts_cache[f"PCA__{sys_id}__var"] = var_exp[:5]
        cg_ts_cache[f"PCA__{sys_id}__labels"] = labels_arr

    # Save extended cache
    np.savez_compressed(
        OUT_CACHE / "p20_deep_cache.npz",
        extra_cg_json=json.dumps(extra_cg),
        comp_json=json.dumps(comp_rows),
        **cg_ts_cache,
    )
    print("\nSaved deep audit cache.")


if __name__ == "__main__":
    main()
