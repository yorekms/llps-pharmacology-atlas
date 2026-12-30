#!/usr/bin/env python3
"""
Step 01: CPU-Only Cryptographic & Biophysical Extraction for Sim_P22
(Bioelectric Condensate Batteries v2 — Embedded 4G7V S1-S4 VSD Coupling, 24 Jobs = 660 ns).

Strictly CPU-only: CUDA_VISIBLE_DEVICES="" enforced before any scientific imports.
"""
from __future__ import annotations

import os
os.environ["CUDA_VISIBLE_DEVICES"] = ""

import hashlib
import json
import math
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

CAMPAIGN_ROOT = Path(r"Z:\Matt\Sim_P22_Bioelectric_Batteries_v2_Embedded_S4_VSD")
OUT_ROOT = Path(r"Z:\Matt\Sim_P22_VSD_Batteries_Analysis_Results")
OUT_CACHE = OUT_ROOT / "cache"
OUT_TABLES = OUT_ROOT / "tables"
for d in (OUT_ROOT, OUT_CACHE, OUT_TABLES, OUT_ROOT / "figures", OUT_ROOT / "scripts"):
    d.mkdir(parents=True, exist_ok=True)

R_GAS = 8.314462618
F_FARADAY = 96485.33212
TEMP_K = 310.15
RT_F_MV = (R_GAS * TEMP_K / F_FARADAY) * 1000.0  # 26.7267 mV
NA_NM3 = 0.602214076
E_OVER_EPS0_MV_NM = 18095.128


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


def compute_physical_k_dh(temp_k: float, ionic_m: float) -> tuple[float, float, float]:
    eps_r = 5321.0 / temp_k + 233.76 - 0.9297 * temp_k + 0.001417 * temp_k**2 - 8.292e-7 * temp_k**3
    bjerrum = 1.602176634e-19**2 / (4.0 * math.pi * 8.8541878128e-12 * eps_r * 1.380649e-23 * temp_k) * 1e9
    k_dh = math.sqrt(8.0 * math.pi * bjerrum * ionic_m * 6.02214076e23 * 1e-24)
    felec = 138.935458 / eps_r
    return k_dh, felec, 1.0 / k_dh


def fft_poisson_phi_mv(rho_e_nm3: np.ndarray, lz_nm: float, ext_mask: np.ndarray) -> np.ndarray:
    n = len(rho_e_nm3)
    dz = lz_nm / n
    rho0 = rho_e_nm3 - np.mean(rho_e_nm3)
    k = 2.0 * np.pi * np.fft.rfftfreq(n, d=dz)
    rk = np.fft.rfft(rho0)
    pk = np.zeros_like(rk)
    pk[1:] = (E_OVER_EPS0_MV_NM * rk[1:]) / (k[1:] ** 2)
    phi = np.fft.irfft(pk, n=n)
    phi -= float(np.mean(phi[ext_mask]))
    return phi


def kabsch_align(P: np.ndarray, Q: np.ndarray, mask: np.ndarray) -> np.ndarray:
    Pm = P[mask]
    Qm = Q[mask]
    cP = Pm.mean(axis=0)
    cQ = Qm.mean(axis=0)
    H = (Pm - cP).T @ (Qm - cQ)
    U, _, Vt = np.linalg.svd(H)
    d = np.linalg.det(Vt.T @ U.T)
    D = np.diag([1.0, 1.0, 1.0 if d > 0 else -1.0])
    R = Vt.T @ D @ U.T
    return (P - cP) @ R + cQ


def rmsd_subset(P: np.ndarray, Q: np.ndarray, mask: np.ndarray) -> float:
    Pm = P[mask] - P[mask].mean(axis=0)
    Qm = Q[mask] - Q[mask].mean(axis=0)
    H = Pm.T @ Qm
    U, _, Vt = np.linalg.svd(H)
    D = np.diag([1.0, 1.0, 1.0 if np.linalg.det(Vt.T @ U.T) > 0 else -1.0])
    Pa = Pm @ (Vt.T @ D @ U.T)
    return float(np.sqrt(np.mean(np.sum((Pa - Qm) ** 2, axis=1)))) * 10.0


def main() -> None:
    manifest = json.loads((CAMPAIGN_ROOT / "p22_manifest.json").read_text(encoding="utf-8"))
    live_df = pd.read_csv(CAMPAIGN_ROOT / "LIVE_SIM_P22_VSD_BATTERIES_SUMMARY.csv")
    assert len(manifest["jobs"]) == 24
    assert len(live_df) == 24 and (live_df["status"] == "COMPLETED").all(), "Not all 24 jobs COMPLETED!"

    # Parse 4G7V Chain S residue table (136 residues, 101..236)
    sample_vsd_pdb = CAMPAIGN_ROOT / "results" / "P22B_01_POPC_4G7V_BareVSD_Control_100mM_rep1" / "_vsd_4g7v_S_raw.pdb"
    res_map: list[tuple[int, str]] = []
    for line in sample_vsd_pdb.read_text(encoding="utf-8", errors="ignore").splitlines():
        if line.startswith("ATOM  ") and line[12:16].strip() == "CA":
            res_map.append((int(line[22:26]), line[17:20].strip()))
    assert len(res_map) == 136, f"Expected 136 VSD residues, got {len(res_map)}"
    rnum_to_idx = {rn: idx for idx, (rn, _) in enumerate(res_map)}

    s1_mask = np.array([112 <= rn <= 136 for rn, _ in res_map])
    s2_mask = np.array([148 <= rn <= 174 for rn, _ in res_map])
    s3_mask = np.array([180 <= rn <= 205 for rn, _ in res_map])
    s123_mask = s1_mask | s2_mask | s3_mask
    s4_mask = np.array([215 <= rn <= 235 for rn, _ in res_map])
    all_mask = np.ones(136, dtype=bool)
    r4_idx = [rnum_to_idx[r] for r in (223, 226, 229, 232)]

    master_rows: list[dict[str, Any]] = []
    cg_records: list[dict[str, Any]] = []
    md_records: list[dict[str, Any]] = []
    cg_prof_dict: dict[str, np.ndarray] = {}
    md_traj_dict: dict[str, np.ndarray] = {}

    z_common_md = np.linspace(-5.5, 5.5, 221)  # 0.05 nm grid

    for job in manifest["jobs"]:
        jid = job["job_id"]
        suite = job["suite"]
        params = job["params"]
        jdir = CAMPAIGN_ROOT / "results" / jid
        rs = json.loads((jdir / "result_summary.json").read_text(encoding="utf-8"))
        prog = json.loads((jdir / "progress.json").read_text(encoding="utf-8"))

        if suite.startswith("P22A"):
            npz = np.load(jdir / "species_z_profiles.npz")
            pmeta = json.loads((jdir / "particles.json").read_text(encoding="utf-8"))
            lz = float(npz["lz_nm"])
            n_bins = 72
            dz = lz / n_bins
            z_nm = np.linspace(0.5 * dz, lz - 0.5 * dz, n_bins)
            focal = rs["focal_species"]
            ionic_m = float(params["ionic_M"])
            pm_sigma = float(params["pm_surface_charge_e_nm2"])
            _, _, ld_exact = compute_physical_k_dh(TEMP_K, ionic_m)

            q_arr = npz["charge_e_nm3"].astype(float)  # (100, 72)
            focal_arr = npz[focal].astype(float)       # (100, 72)
            n_fr = focal_arr.shape[0]
            eq0 = n_fr // 2  # frames 50..100 (15..30 ns)

            cg_prof_dict[f"{jid}__z_nm"] = z_nm
            cg_prof_dict[f"{jid}__charge_mean"] = np.mean(q_arr[eq0:], axis=0)
            cg_prof_dict[f"{jid}__charge_t"] = q_arr
            for comp in params["components"]:
                cnm = comp["name"]
                carr = npz[cnm].astype(float)
                cg_prof_dict[f"{jid}__mean__{cnm}"] = np.mean(carr[eq0:], axis=0)
                cg_prof_dict[f"{jid}__std__{cnm}"] = np.std(carr[eq0:], axis=0, ddof=1)
                cg_prof_dict[f"{jid}__t__{cnm}"] = carr

            # 5-block equilibrated statistics (5 blocks x 10 frames = 50 frames)
            blk_kp, blk_cwet, blk_cdil, blk_fwet, blk_rhoq, blk_vm = [], [], [], [], [], []
            for b in range(5):
                sl = slice(eq0 + b * 10, eq0 + (b + 1) * 10)
                f_b = np.mean(focal_arr[sl], axis=0)
                cw = float(np.mean(f_b[3:18]))
                cd = float(np.mean(f_b[45:68]))
                kp_b = cw / max(0.02, cd)
                fw_b = float(np.sum(f_b[:20]) / max(1e-8, np.sum(f_b)))
                q_b = np.mean(q_arr[sl], axis=0)
                rq_b = float(np.mean(q_b[3:12])) / NA_NM3
                vm_b = RT_F_MV * math.asinh(rq_b / (2.0 * ionic_m))
                blk_kp.append(kp_b)
                blk_cwet.append(cw)
                blk_cdil.append(cd)
                blk_fwet.append(fw_b)
                blk_rhoq.append(rq_b)
                blk_vm.append(vm_b)

            rec = {
                "job_id": jid,
                "suite": suite,
                "focal_species": focal,
                "components_str": "+".join(c["name"] for c in params["components"]),
                "ionic_M": ionic_m,
                "ionic_mM": round(ionic_m * 1000.0, 1),
                "debye_length_nm": round(ld_exact, 4),
                "pm_surface_charge_e_nm2": pm_sigma,
                "pm_type": "PIP2RichPM (-0.40 e/nm2)" if pm_sigma < -0.3 else "StdPM (-0.20 e/nm2)",
                "particle_count": int(rs["particle_count"]),
                "total_system_charge_e": round(float(np.sum(pmeta["charges_e"])), 2),
                "done_steps": int(prog["done_steps"]),
                "sim_ns": 30.0,
                "Kp_focal_full": float(rs["Kp_focal"]),
                "Kp_blk_mean": float(np.mean(blk_kp)),
                "Kp_blk_sd": float(np.std(blk_kp, ddof=1)),
                "Kp_blk_sem": float(np.std(blk_kp, ddof=1) / math.sqrt(5)),
                "c_wet_mg_mL_mean": float(np.mean(blk_cwet)),
                "c_wet_mg_mL_sd": float(np.std(blk_cwet, ddof=1)),
                "c_dil_mg_mL_mean": float(np.mean(blk_cdil)),
                "c_dil_mg_mL_sd": float(np.std(blk_cdil, ddof=1)),
                "f_wet20nm_mean": float(np.mean(blk_fwet)),
                "f_wet20nm_sd": float(np.std(blk_fwet, ddof=1)),
                "rho_q_wet_M_mean": float(np.mean(blk_rhoq)),
                "rho_q_wet_M_sd": float(np.std(blk_rhoq, ddof=1)),
                "donnan_Vm_mV_full": float(rs["donnan_Vm_est_mV"]),
                "donnan_Vm_blk_mean": float(np.mean(blk_vm)),
                "donnan_Vm_blk_sd": float(np.std(blk_vm, ddof=1)),
                "donnan_Vm_blk_sem": float(np.std(blk_vm, ddof=1) / math.sqrt(5)),
                "blk_vm_values": blk_vm,
                "blk_kp_values": blk_kp,
                "blk_cwet_values": blk_cwet,
                "blk_fwet_values": blk_fwet,
                "worker_id": rs["worker_id"],
                "host": rs["host"],
                "platform": rs["platform"],
                "elapsed_min": float(rs["elapsed_min"]),
                "completed_utc": rs["completed_utc"],
                "seed": int(params["seed"]),
            }
            cg_records.append(rec)
            master_rows.append({
                "job_id": jid, "suite": suite, "engine": job["engine"], "status": rs["status"],
                "host": rs["host"], "worker_id": rs["worker_id"], "platform": rs["platform"],
                "sim_ns": 30.0, "n_particles_or_atoms": int(rs["particle_count"]),
                "ionic_mM": round(ionic_m * 1000.0, 1), "debye_length_nm": round(ld_exact, 4),
                "condition_or_species": f"{rec['components_str']} ({rec['pm_type']})",
                "primary_voltage_mV": round(float(np.mean(blk_vm)), 2),
                "primary_partition_or_S4_metric": f"Kp={rs['Kp_focal']:.2f} (f_wet={np.mean(blk_fwet):.3f})",
                "elapsed_min": float(rs["elapsed_min"]), "seed": int(params["seed"]),
                "completed_utc": rs["completed_utc"],
            })

        else:
            # Suite P22B: All-Atom Explicit POPC + Embedded 4G7V S1-S4 VSD PME
            am = np.load(jdir / "atom_vsd_meta.npz")
            pme = np.load(jdir / "pme_electrostatics_profiles.npz")
            s4 = np.load(jdir / "vsd_s4_gating_trajectory.npz")
            cond_type = params["condensate_type"]
            ionic_m = float(params["ionic_M"])
            _, _, ld_exact = compute_physical_k_dh(TEMP_K, ionic_m)

            charges = am["charges"].astype(float)
            groups = am["groups"]
            n_atoms = int(charges.size)
            n_popc = int(am["lipid_p_idx"].size)
            n_wat = int(np.sum(groups == 1)) // 3
            n_k = int(np.sum(groups == 2))
            n_cl = int(np.sum(groups == 3))
            q_pep_e = float(np.sum(charges[groups == 4]))
            q_vsd_e = float(np.sum(charges[groups == 5]))
            q_tot_e = float(np.sum(charges))

            lz = pme["lz_nm"].astype(float)
            T = len(lz)
            assert T == 250, f"Expected 250 frames in {jid}, got {T}"
            eq0 = T // 2  # frames 125..250 (12.5..25.0 ns)
            mean_lz = float(np.mean(lz[eq0:]))
            n_bins = 200
            dz = mean_lz / n_bins
            zg = np.linspace(-0.5 * mean_lz + 0.5 * dz, 0.5 * mean_lz - 0.5 * dz, n_bins)

            ext_m = (zg >= -0.45 * mean_lz) & (zg <= -2.8)
            cond_m = (zg >= 2.6) & (zg <= 4.6)
            vest_m = (zg >= 1.4) & (zg <= 2.8)
            core_m = np.abs(zg) <= 0.8

            rk_t = pme["rho_K"].astype(float) / NA_NM3
            rcl_t = -pme["rho_Cl"].astype(float) / NA_NM3
            rk_eq = np.mean(rk_t[eq0:], axis=0)
            rcl_eq = np.mean(rcl_t[eq0:], axis=0)
            rpep_eq = np.mean(pme["rho_peptide"][eq0:].astype(float), axis=0)
            rvsd_eq = np.mean(pme["rho_vsd"][eq0:].astype(float), axis=0)
            rlip_eq = np.mean(pme["rho_lipid"][eq0:].astype(float), axis=0)
            rwat_eq = np.mean(pme["rho_water"][eq0:].astype(float), axis=0)
            rtot_eq = np.mean(pme["rho_total"][eq0:].astype(float), axis=0)
            rion_eq = np.mean((pme["rho_K"][eq0:] + pme["rho_Cl"][eq0:]).astype(float), axis=0)
            rsol_eq = rpep_eq + rvsd_eq + rion_eq

            k_in, k_ex = float(np.mean(rk_eq[cond_m])), float(np.mean(rk_eq[ext_m]))
            cl_in, cl_ex = float(np.mean(rcl_eq[cond_m])), float(np.mean(rcl_eq[ext_m]))
            dk_cond = k_in / max(1e-5, k_ex)
            dcl_cond = cl_in / max(1e-5, cl_ex)
            v_donnan_k = -RT_F_MV * math.log(max(1e-5, dk_cond))
            v_donnan_cl = +RT_F_MV * math.log(max(1e-5, dcl_cond))
            v_donnan_cond = 0.5 * (v_donnan_k + v_donnan_cl)
            gamma_excl = math.sqrt(max(1e-6, dk_cond * dcl_cond))

            k_vest = float(np.mean(rk_eq[vest_m]))
            cl_vest = float(np.mean(rcl_eq[vest_m]))
            dk_vest = k_vest / max(1e-5, k_ex)
            dcl_vest = cl_vest / max(1e-5, cl_ex)
            v_donnan_vest = 0.5 * (-RT_F_MV * math.log(max(1e-5, dk_vest)) + RT_F_MV * math.log(max(1e-5, dcl_vest)))

            # Local z-resolved Nernst-Donnan potential curve V_ND(z)
            rk_safe = np.clip(rk_eq / max(1e-5, k_ex), 1e-3, 1e3)
            rcl_safe = np.clip(rcl_eq / max(1e-5, cl_ex), 1e-3, 1e3)
            v_nd_profile = 0.5 * (-RT_F_MV * np.log(rk_safe) + RT_F_MV * np.log(rcl_safe))

            # Periodic FFT-Poisson electrostatic component potentials
            phi_tot_fft = fft_poisson_phi_mv(rtot_eq, mean_lz, ext_m)
            phi_sol_fft = fft_poisson_phi_mv(rsol_eq, mean_lz, ext_m)
            phi_wat_fft = fft_poisson_phi_mv(rwat_eq, mean_lz, ext_m)
            phi_lip_fft = fft_poisson_phi_mv(rlip_eq, mean_lz, ext_m)
            phi_pep_fft = fft_poisson_phi_mv(rpep_eq, mean_lz, ext_m)
            phi_ion_fft = fft_poisson_phi_mv(rion_eq, mean_lz, ext_m)
            phi_vsd_fft = fft_poisson_phi_mv(rvsd_eq, mean_lz, ext_m)

            # Time-resolved Donnan Vm(t) across 0..25 ns (250 frames)
            k_in_t = np.mean(rk_t[:, cond_m], axis=1)
            cl_in_t = np.mean(rcl_t[:, cond_m], axis=1)
            k_ex_t = np.clip(np.mean(rk_t[:, ext_m], axis=1), 1e-3, None)
            cl_ex_t = np.clip(np.mean(rcl_t[:, ext_m], axis=1), 1e-3, None)
            v_donnan_t = 0.5 * (-RT_F_MV * np.log(np.clip(k_in_t / k_ex_t, 1e-3, 1e3)) + RT_F_MV * np.log(np.clip(cl_in_t / cl_ex_t, 1e-3, 1e3)))

            # Minimum-image PBC unwrapping of 136-residue VSD C-alpha trajectory (250, 136, 3)
            cryst_line = next(l for l in (jdir / "solvated_vsd_bilayer.pdb").read_text(encoding="utf-8", errors="ignore").splitlines() if l.startswith("CRYST1"))
            lx0, ly0 = float(cryst_line[6:15]) / 10.0, float(cryst_line[15:24]) / 10.0
            ca = s4["vsd_ca_nm"].astype(float).copy()
            for t in range(T):
                box_t = np.array([lx0, ly0, lz[t]])
                for i in range(1, ca.shape[1]):
                    diff = ca[t, i] - ca[t, i - 1]
                    ca[t, i:] -= np.where(np.abs(diff) > 2.5, np.round(diff / box_t) * box_t, 0.0)
                if t > 0:
                    dcom = ca[t].mean(axis=0) - ca[t - 1].mean(axis=0)
                    ca[t] -= np.where(np.abs(dcom) > 2.5, np.round(dcom / box_t) * box_t, 0.0)

            max_ca_bond_A = float(np.max(np.linalg.norm(ca[:, 1:] - ca[:, :-1], axis=2))) * 10.0
            max_com_step_A = float(np.max(np.linalg.norm(np.diff(np.mean(ca, axis=1), axis=0), axis=1))) * 10.0
            assert max_ca_bond_A < 4.5, f"PBC bond artifact in {jid}: {max_ca_bond_A:.2f} A"

            # Kabsch alignment onto t=0 S1-S3 scaffold core
            ref0 = ca[0]
            ca_aln = np.array([kabsch_align(ca[t], ref0, s123_mask) for t in range(T)])

            # S4 axial positions & shifts
            s4_z_aln_t = np.mean(ca_aln[:, s4_mask, 2], axis=1) * 10.0
            ds4_aln_t = s4_z_aln_t - s4_z_aln_t[0]
            s4_s123_lab_t = (np.mean(ca[:, s4_mask, 2], axis=1) - np.mean(ca[:, s123_mask, 2], axis=1)) * 10.0
            ds4_s123_lab_t = s4_s123_lab_t - s4_s123_lab_t[0]

            cz_z = s4["s4_cz_z_A"].astype(float)   # (250, 4) relative to lipid midplane
            ca_r4_z = s4["s4_ca_z_A"].astype(float)
            f161_z = s4["f161_z_A"].astype(float)
            tilt_t = s4["s4_tilt_deg"].astype(float)
            dz_guan_t = cz_z - ca_r4_z             # (250, 4) guanidinium tip vector z_CZ - z_CA (A)

            # RMSD & per-residue RMSF (aligned on S1-S3 over eq window)
            rmsd_all_t = np.array([rmsd_subset(ca[t], ref0, all_mask) for t in range(T)])
            rmsd_s123_t = np.array([rmsd_subset(ca[t], ref0, s123_mask) for t in range(T)])
            mean_ca_eq = np.mean(ca_aln[eq0:], axis=0)
            rmsf_A = np.sqrt(np.mean(np.sum((ca_aln[eq0:] - mean_ca_eq) ** 2, axis=2), axis=0)) * 10.0

            # Countercharge CA-CA salt-bridge distances (A)
            def pair_dist_eq(r_a: int, r_b: int) -> float:
                ia, ib = rnum_to_idx[r_a], rnum_to_idx[r_b]
                return float(np.mean(np.linalg.norm(ca_aln[eq0:, ia] - ca_aln[eq0:, ib], axis=1)) * 10.0)

            d_D129_R223 = pair_dist_eq(129, 223)
            d_D136_R223 = pair_dist_eq(136, 223)
            d_D151_R223 = pair_dist_eq(151, 223)
            d_F161_R226 = pair_dist_eq(161, 226)
            d_F161_R229 = pair_dist_eq(161, 229)
            d_D164_R226 = pair_dist_eq(164, 226)
            d_D164_R229 = pair_dist_eq(164, 229)
            d_E183_R226 = pair_dist_eq(183, 226)
            d_E183_R229 = pair_dist_eq(183, 229)
            d_D186_R229 = pair_dist_eq(186, 229)
            d_D186_R232 = pair_dist_eq(186, 232)

            # Save interpolated profiles & trajectories into md_traj_dict
            md_traj_dict[f"{jid}__rk_M"] = np.interp(z_common_md, zg, rk_eq)
            md_traj_dict[f"{jid}__rcl_M"] = np.interp(z_common_md, zg, rcl_eq)
            md_traj_dict[f"{jid}__rpep_e_nm3"] = np.interp(z_common_md, zg, rpep_eq)
            md_traj_dict[f"{jid}__rvsd_e_nm3"] = np.interp(z_common_md, zg, rvsd_eq)
            md_traj_dict[f"{jid}__v_nd_mV"] = np.interp(z_common_md, zg, v_nd_profile)
            md_traj_dict[f"{jid}__phi_tot_fft"] = np.interp(z_common_md, zg, phi_tot_fft)
            md_traj_dict[f"{jid}__phi_sol_fft"] = np.interp(z_common_md, zg, phi_sol_fft)
            md_traj_dict[f"{jid}__phi_wat_fft"] = np.interp(z_common_md, zg, phi_wat_fft)
            md_traj_dict[f"{jid}__phi_lip_fft"] = np.interp(z_common_md, zg, phi_lip_fft)
            md_traj_dict[f"{jid}__phi_pep_fft"] = np.interp(z_common_md, zg, phi_pep_fft)
            md_traj_dict[f"{jid}__phi_ion_fft"] = np.interp(z_common_md, zg, phi_ion_fft)
            md_traj_dict[f"{jid}__v_donnan_t"] = v_donnan_t
            md_traj_dict[f"{jid}__k_in_t"] = k_in_t
            md_traj_dict[f"{jid}__cl_in_t"] = cl_in_t
            md_traj_dict[f"{jid}__ds4_aln_t"] = ds4_aln_t
            md_traj_dict[f"{jid}__tilt_t"] = tilt_t
            md_traj_dict[f"{jid}__dz_guan_t"] = dz_guan_t
            md_traj_dict[f"{jid}__cz_z_t"] = cz_z
            md_traj_dict[f"{jid}__f161_z_t"] = f161_z
            md_traj_dict[f"{jid}__rmsd_all_t"] = rmsd_all_t
            md_traj_dict[f"{jid}__rmsf_A"] = rmsf_A
            md_traj_dict[f"{jid}__ca_aln_nm"] = ca_aln.astype(np.float32)

            rep_idx = int(jid.split("_rep")[-1])
            mrec = {
                "job_id": jid,
                "condensate_type": cond_type,
                "replicate": rep_idx,
                "ionic_mM": round(ionic_m * 1000.0, 1),
                "debye_length_nm": round(ld_exact, 4),
                "n_solvated_atoms": n_atoms,
                "n_popc": n_popc,
                "n_waters": n_wat,
                "n_K_ions": n_k,
                "n_Cl_ions": n_cl,
                "q_wetting_peptides_e": round(q_pep_e, 2),
                "q_vsd_chainS_e": round(q_vsd_e, 2),
                "q_total_system_e": round(q_tot_e, 4),
                "mean_lz_nm": round(mean_lz, 3),
                "max_ca_bond_A": round(max_ca_bond_A, 3),
                "max_com_step_A": round(max_com_step_A, 3),
                "K_cond_M": round(k_in, 4),
                "Cl_cond_M": round(cl_in, 4),
                "K_ext_M": round(k_ex, 4),
                "Cl_ext_M": round(cl_ex, 4),
                "Donnan_K_ratio": round(dk_cond, 4),
                "Donnan_Cl_ratio": round(dcl_cond, 4),
                "K_over_Cl_selectivity": round(k_in / max(1e-5, cl_in), 3),
                "Cl_over_K_selectivity": round(cl_in / max(1e-5, k_in), 3),
                "gamma_excluded_vol": round(gamma_excl, 4),
                "V_Donnan_K_mV": round(v_donnan_k, 3),
                "V_Donnan_Cl_mV": round(v_donnan_cl, 3),
                "V_Donnan_cond_mV": round(v_donnan_cond, 3),
                "V_Donnan_vestibule_mV": round(v_donnan_vest, 3),
                "phi_FFT_total_cond_mV": round(float(np.mean(phi_tot_fft[cond_m])), 2),
                "phi_FFT_solute_ion_cond_mV": round(float(np.mean(phi_sol_fft[cond_m])), 2),
                "phi_FFT_water_cond_mV": round(float(np.mean(phi_wat_fft[cond_m])), 2),
                "phi_FFT_bilayer_core_mV": round(float(np.mean(phi_tot_fft[core_m])), 2),
                "dS4_aln_S123_A": round(float(np.mean(ds4_aln_t[eq0:])), 3),
                "dS4_lab_S123_A": round(float(np.mean(ds4_s123_lab_t[eq0:])), 3),
                "S4_CZ_mean_z_A": round(float(np.mean(cz_z[eq0:])), 3),
                "S4_CZ_minus_F161_A": round(float(np.mean(np.mean(cz_z[eq0:], axis=1) - f161_z[eq0:])), 3),
                "R223_CZ_z_A": round(float(np.mean(cz_z[eq0:, 0])), 3),
                "R226_CZ_z_A": round(float(np.mean(cz_z[eq0:, 1])), 3),
                "R229_CZ_z_A": round(float(np.mean(cz_z[eq0:, 2])), 3),
                "R232_CZ_z_A": round(float(np.mean(cz_z[eq0:, 3])), 3),
                "R223_CA_z_A": round(float(np.mean(ca_r4_z[eq0:, 0])), 3),
                "R226_CA_z_A": round(float(np.mean(ca_r4_z[eq0:, 1])), 3),
                "R229_CA_z_A": round(float(np.mean(ca_r4_z[eq0:, 2])), 3),
                "R232_CA_z_A": round(float(np.mean(ca_r4_z[eq0:, 3])), 3),
                "F161_CA_z_A": round(float(np.mean(f161_z[eq0:])), 3),
                "dz_guan_mean_A": round(float(np.mean(dz_guan_t[eq0:])), 3),
                "dz_guan_R223_A": round(float(np.mean(dz_guan_t[eq0:, 0])), 3),
                "dz_guan_R226_A": round(float(np.mean(dz_guan_t[eq0:, 1])), 3),
                "dz_guan_R229_A": round(float(np.mean(dz_guan_t[eq0:, 2])), 3),
                "dz_guan_R232_A": round(float(np.mean(dz_guan_t[eq0:, 3])), 3),
                "S4_tilt_deg": round(float(np.mean(tilt_t[eq0:])), 3),
                "RMSD_VSD_all_A": round(float(np.mean(rmsd_all_t[eq0:])), 3),
                "RMSD_S123_core_A": round(float(np.mean(rmsd_s123_t[eq0:])), 3),
                "dist_D129_R223_A": round(d_D129_R223, 3),
                "dist_D136_R223_A": round(d_D136_R223, 3),
                "dist_D151_R223_A": round(d_D151_R223, 3),
                "dist_F161_R226_A": round(d_F161_R226, 3),
                "dist_F161_R229_A": round(d_F161_R229, 3),
                "dist_D164_R226_A": round(d_D164_R226, 3),
                "dist_D164_R229_A": round(d_D164_R229, 3),
                "dist_E183_R226_A": round(d_E183_R226, 3),
                "dist_E183_R229_A": round(d_E183_R229, 3),
                "dist_D186_R229_A": round(d_D186_R229, 3),
                "dist_D186_R232_A": round(d_D186_R232, 3),
                "worker_id": rs["worker_id"],
                "host": rs["host"],
                "platform": rs["platform"],
                "elapsed_min": float(rs["elapsed_min"]),
                "completed_utc": rs["completed_utc"],
                "seed": int(params["seed"]),
            }
            md_records.append(mrec)
            master_rows.append({
                "job_id": jid, "suite": suite, "engine": job["engine"], "status": rs["status"],
                "host": rs["host"], "worker_id": rs["worker_id"], "platform": rs["platform"],
                "sim_ns": 25.0, "n_particles_or_atoms": n_atoms,
                "ionic_mM": round(ionic_m * 1000.0, 1), "debye_length_nm": round(ld_exact, 4),
                "condition_or_species": f"POPC + 4G7V VSD + {cond_type} (rep {rep_idx})",
                "primary_voltage_mV": round(v_donnan_cond, 2),
                "primary_partition_or_S4_metric": f"K/Cl={dk_cond:.2f}/{dcl_cond:.2f} | dS4={mrec['dS4_aln_S123_A']:+.2f}A | dGuan={mrec['dz_guan_mean_A']:+.2f}A",
                "elapsed_min": float(rs["elapsed_min"]), "seed": int(params["seed"]),
                "completed_utc": rs["completed_utc"],
            })

    md_traj_dict["z_common_nm"] = z_common_md
    md_traj_dict["res_nums"] = np.array([r[0] for r in res_map], dtype=np.int32)
    md_traj_dict["res_names"] = np.array([r[1] for r in res_map])

    np.savez_compressed(OUT_CACHE / "p22_cg_profiles.npz", **cg_prof_dict)
    np.savez_compressed(OUT_CACHE / "p22_md_trajs.npz", **md_traj_dict)
    np.savez_compressed(
        OUT_CACHE / "p22_extracted_cache.npz",
        cg_json=json.dumps(cg_records),
        md_json=json.dumps(md_records),
        res_map_json=json.dumps(res_map),
    )

    df_t1 = pd.DataFrame(master_rows)
    df_t1.to_csv(OUT_TABLES / "Table1_Master_24_Jobs_Verified_Audit.csv", index=False)
    tot_gpu_hr = df_t1["elapsed_min"].sum() / 60.0
    print(f"[01_audit_and_extract_p22] SUCCESS: 24/24 jobs verified (660 ns total, {tot_gpu_hr:.2f} GPU-hours).")
    print(f"  Saved Table1 ({len(df_t1)} rows) & NPZ caches in {OUT_CACHE}")


if __name__ == "__main__":
    main()
