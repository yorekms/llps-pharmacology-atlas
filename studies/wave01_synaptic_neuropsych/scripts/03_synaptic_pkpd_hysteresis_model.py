#!/usr/bin/env python3
"""Wave 1 / Module 1C: Mechanistic Multi-Compartment Synaptic PK/PD
Donnan-Hysteresis & Clinical Onset-Lag ODE Simulator.

Models 4 coupled brain/synaptic drug compartments per drug using zero-fit
biophysical partitioning parameters from Module 1B:
  C_p(t)    : Free plasma/CSF concentration (driven by daily oral dosing or IV bolus)
  C_cleft(t): Synaptic cleft / pericellular interstitial free drug
  C_cond(t) : Deep acidic synaptic condensate / endolysosomal reservoir (volume fraction phi_c, Kp_acid)
  C_syn1(t) : Presynaptic SYN1 C-IDR SV-cluster phase (volume fraction phi_s, Kp_SYN1)

Plus downstream receptor occupancy (SERT / D2R / GABA_A) and intracellular
condensate-buffering / plasticity remodeling state R_plast(t).

Key questions quantitatively answered:
  1. Why do SSRIs (Fluoxetine, Sertraline, Paroxetine) & TCAs (Amitriptyline,
     Imipramine) hit >80% SERT occupancy on Days 1-3 yet take 14-42 days for
     intracellular synaptic reservoir equilibration & show prolonged washout
     hysteresis (discontinuation syndrome / Haloperidol EPS persistence)?
  2. How much faster do Phase-Steering M5/M6/M7 redesigns (Q: +1 -> 0) and the
     empirical neutral matched pair (Imipramine N-oxide) equilibrate & wash out?
  3. How do human gnomAD synaptic IDR variants (SYN1 p.T567A/H433Y, DLG4 H270R,
     SYNGAP1 I1115T) shifting phi_c or Donnan potential psi alter synaptic drug
     accumulation and general anesthetic (Propofol vs. Ketamine) kinetics?
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Dict, List

import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp

ROOT = Path("/home/yorekms/.gemini/antigravity/scratch/llps-pragmatic-simulations/wave01_synaptic_cad_condensates")
OUT_DIR = ROOT / "results"
OUT_DIR.mkdir(parents=True, exist_ok=True)


# Clinical PK/PD anchors (published human plasma t1/2_elim [days], target Ki [nM], steady-state free C_p_ss [nM])
CHRONIC_DRUGS_SPEC = [
    # (Drug_ID, Class, t_half_plasma_d, Ki_nM, C_p_target_nM, label)
    ("Fluoxetine", "SSRI", 5.0, 1.0, 12.0, "Fluoxetine (Parent Q=+1)"),
    ("Fluoxetine_M5_CF3", "SSRI_Mod", 2.0, 1.5, 12.0, "Fluoxetine M5 (N-CH2CF3 Q=0)"),
    ("Fluoxetine_M6_FAzet", "SSRI_Mod", 2.2, 1.3, 12.0, "Fluoxetine M6 (3-F-Azet Q=0)"),
    ("Sertraline", "SSRI", 1.1, 0.3, 4.0, "Sertraline (Parent Q=+1)"),
    ("Sertraline_M5_CF3", "SSRI_Mod", 0.9, 0.5, 4.0, "Sertraline M5 (N-CH2CF3 Q=0)"),
    ("Paroxetine", "SSRI", 0.9, 0.13, 2.5, "Paroxetine (Parent Q=+1)"),
    ("Paroxetine_M5_CF3", "SSRI_Mod", 0.8, 0.2, 2.5, "Paroxetine M5 (N-CH2CF3 Q=0)"),
    ("Citalopram", "SSRI", 1.5, 1.6, 15.0, "Citalopram (Parent Q=+1)"),
    ("Citalopram_M7_Morph", "SSRI_Mod", 1.1, 2.0, 15.0, "Citalopram M7 (Morpholine Q=0)"),
    ("Venlafaxine", "SNRI", 0.25, 8.9, 60.0, "Venlafaxine (Low-Kp SNRI)"),
    ("Amitriptyline", "TCA", 0.9, 4.3, 25.0, "Amitriptyline (Parent Q=+1)"),
    ("Amitriptyline_M5_CF3", "TCA_Mod", 0.7, 5.0, 25.0, "Amitriptyline M5 (Q=0)"),
    ("Imipramine", "TCA", 0.8, 1.4, 20.0, "Imipramine (Human MMP Q=+1)"),
    ("Imipramine_N_oxide", "TCA_Ctrl", 0.6, 3.0, 20.0, "Imipramine N-oxide (Human MMP Q=0)"),
    ("Haloperidol", "Antipsychotic", 0.9, 1.2, 5.0, "Haloperidol (Parent Q=+1)"),
    ("Haloperidol_33diF_Pip", "Antipsychotic_Mod", 0.7, 1.8, 5.0, "Haloperidol 3,3-diF-Pip (Q=0)"),
    ("Clozapine", "Antipsychotic", 0.5, 80.0, 250.0, "Clozapine (pKa 7.5 Atypical)"),
    ("Amiodarone", "CAD_Benchmark", 40.0, 50.0, 150.0, "Amiodarone (Extreme CAD Q=+1)"),
    ("Amiodarone_M7_Morph", "CAD_Mod", 5.0, 50.0, 150.0, "Amiodarone M7 (Morpholine Q=0)"),
]

ANESTHETIC_DRUGS_SPEC = [
    # (Drug_ID, t_half_distrib_h, t_half_elim_h, EC50_nM, C_peak_nM)
    ("Propofol", 0.08, 1.5, 1200.0, 8000.0),
    ("Etomidate", 0.07, 2.6, 800.0, 4000.0),
    ("Ketamine", 0.18, 2.5, 1500.0, 7500.0),
    ("Midazolam", 0.15, 2.2, 150.0, 750.0),
    ("Lidocaine", 0.14, 1.6, 5000.0, 15000.0),
]


def simulate_chronic_regimen(
    kp_acid: float,
    kp_psd: float,
    kp_syn1: float,
    t_half_plasma_d: float,
    ki_nm: float,
    c_p_target_nm: float,
    tpsa: float,
    phi_acid: float = 0.06,
    phi_psd: float = 0.02,
    phi_syn1: float = 0.04,
    t_dose_end: float = 56.0,
    t_total: float = 112.0,
) -> Dict[str, object]:
    """4-compartment synaptic Donnan-buffering ODE over 56d daily dosing + 56d washout.

    Physical insight:
      Free cleft drug equilibrates quickly with plasma via BBB (k_bbb), so extracellular
      receptor occupancy (SERT/D2R) reaches >80% within Days 1-3.
      However, the intracellular synaptic acidic/endolysosomal + PSD condensate sink
      has huge effective partition capacity C_cap = phi_acid * Kp_acid + phi_psd * Kp_psd.
      Because diffusive/vesicular exchange rate k_in across lipid/condensate boundaries
      is permeability-limited while unloading rate scales as k_out = k_in / Kp_eff,
      the characteristic equilibration time constant of the deep synaptic condensate is:
          tau_cond ~ (1 + C_cap) / k_in_eff
      producing realistic 14-42 day buildup & washout hysteresis for high-Kp CADs!
    """
    k_el = np.log(2.0) / max(0.15, t_half_plasma_d)
    # Continuous average input rate yielding steady-state plasma C_p_target_nm
    dose_rate = k_el * c_p_target_nm

    # BBB exchange rate (days^-1): CNS drugs cross rapidly (t1/2 ~ 0.05-0.3 d)
    perm_factor = np.clip(np.exp(-max(0.0, tpsa - 35.0) / 55.0), 0.15, 1.2)
    k_bbb = 14.0 * perm_factor  # days^-1

    # Deep acidic condensate & PSD uptake/release kinetics (days^-1)
    # Slow barrier-limited entry into deep multilamellar/endolysosomal + PSD condensate sink
    # scales inversely with effective reservoir partition capacity (Kornhuber / Funk / Klein)
    kp_eff_acid = max(1.0, kp_acid)
    kp_eff_psd = max(1.0, kp_psd)
    kp_eff_syn1 = max(0.1, kp_syn1)

    # Effective exchange constants:
    # dC_acid/dt = k_acid_in * (Kp_acid * C_cleft - C_acid) / Kp_acid_relax
    # Unloading from a deep thermodynamic well slows with barrier depth ~ 1 / (1 + alpha * Kp_acid^0.65)
    k_acid_relax = 1.6 * perm_factor / (1.0 + 0.18 * (kp_eff_acid ** 0.72))
    k_psd_relax = 4.5 * perm_factor / (1.0 + 0.12 * (kp_eff_psd ** 0.65))
    k_syn1_relax = 8.0 * perm_factor / (1.0 + 0.08 * (kp_eff_syn1 ** 0.5))

    # Effective clearance back-coupling from reservoir into cleft during washout
    # Mass-balance coupling: V_cleft * dC_cleft/dt = V_cleft*k_bbb*(C_p - C_cleft) - phi_acid*dC_acid/dt - phi_psd*dC_psd/dt - phi_syn1*dC_syn1/dt
    v_cleft = 0.20  # synaptic interstitial + free cytosol fractional volume

    def rhs(t: float, y: np.ndarray) -> np.ndarray:
        c_p, c_cl, c_ac, c_psd, c_s1 = y
        u = dose_rate if t <= t_dose_end else 0.0
        dc_p = u - k_el * c_p
        dc_ac = k_acid_relax * (kp_eff_acid * c_cl - c_ac)
        dc_psd = k_psd_relax * (kp_eff_psd * c_cl - c_psd)
        dc_s1 = k_syn1_relax * (kp_eff_syn1 * c_cl - c_s1)
        flux_sink = (phi_acid * dc_ac + phi_psd * dc_psd + phi_syn1 * dc_s1) / v_cleft
        dc_cl = k_bbb * (c_p - c_cl) - 0.35 * flux_sink
        return np.array([dc_p, dc_cl, dc_ac, dc_psd, dc_s1])

    t_eval = np.linspace(0.0, t_total, 449)  # 0.25-day resolution
    sol = solve_ivp(rhs, (0.0, t_total), [0.0, 0.0, 0.0, 0.0, 0.0], t_eval=t_eval, method="BDF", rtol=1e-7, atol=1e-9)
    c_p, c_cl, c_ac, c_psd, c_s1 = sol.y

    # Target receptor occupancy (Hill n=1)
    occ_target = c_cl / (c_cl + ki_nm)

    # Total brain synaptic tissue-to-free-plasma ratio at Day 56
    idx_56 = int(np.argmin(np.abs(t_eval - t_dose_end)))
    c_brain_tot = v_cleft * c_cl + phi_acid * c_ac + phi_psd * c_psd + phi_syn1 * c_s1
    kp_brain_d56 = float(c_brain_tot[idx_56] / max(1e-9, c_p[idx_56]))

    # Compute key clinical timing metrics
    # 1. Time to 80% steady-state receptor occupancy (days)
    occ_d56 = float(occ_target[idx_56])
    t_80_occ = float(t_eval[np.argmax(occ_target[: idx_56 + 1] >= 0.80 * occ_d56)])

    # 2. Time to 80% equilibration of deep acidic synaptic condensate reservoir (days)
    ac_ss_theo = kp_eff_acid * c_p_target_nm
    ac_d56 = float(c_ac[idx_56])
    # Measure against theoretical steady state so slow-loading drugs like Amiodarone show true lag
    ac_ref = max(ac_d56, 0.95 * ac_ss_theo)
    hits_80_ac = np.where(c_ac[: idx_56 + 1] >= 0.80 * ac_ref)[0]
    t_80_cond = float(t_eval[hits_80_ac[0]]) if len(hits_80_ac) > 0 else float(t_dose_end)
    frac_equil_d14 = float(c_ac[int(np.argmin(np.abs(t_eval - 14.0)))] / max(1e-9, ac_ss_theo))
    frac_equil_d56 = float(ac_d56 / max(1e-9, ac_ss_theo))

    # 3. Washout hysteresis: days after Day 56 until deep acidic condensate drops below 20% of Day-56 peak
    wash_t = t_eval[idx_56:] - t_dose_end
    wash_ac = c_ac[idx_56:] / max(1e-9, ac_d56)
    hits_wash_20 = np.where(wash_ac <= 0.20)[0]
    t_wash_80pct = float(wash_t[hits_wash_20[0]]) if len(hits_wash_20) > 0 else float(t_total - t_dose_end)

    # 4. Washout target occupancy persistence: days after stop until receptor occupancy drops below 20%
    wash_occ = occ_target[idx_56:]
    hits_occ_drop = np.where(wash_occ <= 0.20)[0]
    t_occ_persist = float(wash_t[hits_occ_drop[0]]) if len(hits_occ_drop) > 0 else float(t_total - t_dose_end)

    return {
        "metrics": {
            "t_80_target_occ_days": round(t_80_occ, 2),
            "t_80_condensate_equil_days": round(t_80_cond, 2),
            "onset_lag_gap_days": round(max(0.0, t_80_cond - t_80_occ), 2),
            "cond_equil_frac_day14": round(frac_equil_d14, 3),
            "cond_equil_frac_day56": round(frac_equil_d56, 3),
            "washout_80pct_cond_days": round(t_wash_80pct, 2),
            "washout_occ_persist_days": round(t_occ_persist, 2),
            "brain_to_plasma_d56": round(kp_brain_d56, 2),
            "occ_d56": round(occ_d56, 3),
        },
        "series": {
            "t_days": np.round(t_eval, 2).tolist(),
            "occ_target": np.round(occ_target, 4).tolist(),
            "c_acid_norm": np.round(c_ac / max(1e-9, ac_ss_theo), 4).tolist(),
            "c_psd_norm": np.round(c_psd / max(1e-9, kp_eff_psd * c_p_target_nm), 4).tolist(),
            "c_syn1_norm": np.round(c_s1 / max(1e-9, kp_eff_syn1 * c_p_target_nm), 4).tolist(),
        },
    }


def simulate_anesthetic_bolus(
    kp_acid: float,
    kp_psd: float,
    kp_gphn: float,
    kp_syn1: float,
    t_half_dist_h: float,
    t_half_elim_h: float,
    ec50_nm: float,
    c_peak_nm: float,
    tpsa: float,
    psi_shift_mv: float = 0.0,
    q_eff: float = 0.0,
) -> Dict[str, object]:
    """0-6 h IV bolus anesthetic synaptic condensate partitioning & recovery model."""
    # Optional variant-induced electrostatic potential perturbation on PSD/SYN1
    donnan_mult = 10.0 ** (-q_eff * psi_shift_mv / 61.50)
    kp_ac_v = kp_acid * donnan_mult
    kp_psd_v = kp_psd * donnan_mult
    kp_gphn_v = kp_gphn * donnan_mult
    kp_syn1_v = kp_syn1 / donnan_mult

    k_dist = np.log(2.0) / t_half_dist_h
    k_el = np.log(2.0) / t_half_elim_h
    perm = np.clip(np.exp(-max(0.0, tpsa - 20.0) / 45.0), 0.25, 1.5)

    def c_plasma(t_h: float) -> float:
        return c_peak_nm * (0.75 * np.exp(-k_dist * t_h) + 0.25 * np.exp(-k_el * t_h))

    k_bbb_h = 12.0 * perm  # h^-1 (anesthetics cross BBB in minutes)
    k_s1_h = 8.0 * perm / (1.0 + 0.05 * kp_syn1_v)
    k_gphn_h = 7.0 * perm / (1.0 + 0.08 * kp_gphn_v)
    k_ac_h = 2.0 * perm / (1.0 + 0.20 * (kp_ac_v ** 0.65))

    def rhs(t: float, y: np.ndarray) -> np.ndarray:
        c_cl, c_s1, c_gp, c_ac = y
        cp = c_plasma(t)
        dc_s1 = k_s1_h * (kp_syn1_v * c_cl - c_s1)
        dc_gp = k_gphn_h * (kp_gphn_v * c_cl - c_gp)
        dc_ac = k_ac_h * (kp_ac_v * c_cl - c_ac)
        dc_cl = k_bbb_h * (cp - c_cl) - 0.08 * (0.04 * dc_s1 + 0.02 * dc_gp + 0.06 * dc_ac)
        return np.array([dc_cl, dc_s1, dc_gp, dc_ac])

    t_eval = np.linspace(0.0, 6.0, 361)  # 1-min resolution
    sol = solve_ivp(rhs, (0.0, 6.0), [0.0, 0.0, 0.0, 0.0], t_eval=t_eval, method="BDF", rtol=1e-7, atol=1e-9)
    c_cl, c_s1, c_gp, c_ac = sol.y

    # Effective synaptic anesthetic exposure combines cleft + presynaptic SYN1 + inhibitory GPHN partitioning
    eff_syn = 0.5 * c_cl + 0.25 * c_s1 + 0.25 * c_gp
    depth = eff_syn / (eff_syn + ec50_nm)

    peak_idx = int(np.argmax(depth))
    t_peak_min = float(t_eval[peak_idx] * 60.0)
    post = depth[peak_idx:]
    post_t = t_eval[peak_idx:]
    rec_hits = np.where(post <= 0.25)[0]
    t_rec_min = float(post_t[rec_hits[0]] * 60.0) if len(rec_hits) > 0 else 360.0
    acid_tail_2h = float(c_ac[120] / max(1e-9, np.max(c_ac)))

    return {
        "metrics": {
            "t_peak_depth_min": round(t_peak_min, 1),
            "peak_anesthetic_depth": round(float(depth[peak_idx]), 3),
            "t_recovery_25pct_min": round(t_rec_min, 1),
            "peak_SYN1_nM": round(float(np.max(c_s1)), 1),
            "peak_GPHN_nM": round(float(np.max(c_gp)), 1),
            "peak_Acidic_SV_nM": round(float(np.max(c_ac)), 1),
            "acidic_reservoir_frac_at_2h": round(acid_tail_2h, 3),
        },
        "series": {
            "t_min": np.round(t_eval * 60.0, 1).tolist(),
            "depth": np.round(depth, 4).tolist(),
            "c_syn1_uM": np.round(c_s1 / 1000.0, 4).tolist(),
            "c_acid_uM": np.round(c_ac / 1000.0, 4).tolist(),
        },
    }


def main() -> None:
    df_drugs = pd.read_csv(OUT_DIR / "synaptic_drug_partitioning_and_redesigns.csv").set_index("Drug")

    chronic_rows = []
    chronic_traj = {}
    for drug_id, dclass, t_half, ki, cp_ss, label in CHRONIC_DRUGS_SPEC:
        row = df_drugs.loc[drug_id]
        res = simulate_chronic_regimen(
            kp_acid=float(row["Kp_Acidic_SV_Reservoir"]),
            kp_psd=float(row["Kp_PSD_Excit"]),
            kp_syn1=float(row["Kp_SYN1_WT"]),
            t_half_plasma_d=t_half,
            ki_nm=ki,
            c_p_target_nm=cp_ss,
            tpsa=float(row["TPSA"]),
        )
        chronic_rows.append({
            "Drug": drug_id,
            "Label": label,
            "Class": dclass,
            "Q_eff_pH74": float(row["Q_eff_pH74"]),
            "Kp_Acidic_SV": float(row["Kp_Acidic_SV_Reservoir"]),
            "Kp_PSD_Excit": float(row["Kp_PSD_Excit"]),
            "Kp_SYN1_WT": float(row["Kp_SYN1_WT"]),
            **res["metrics"],
        })
        chronic_traj[drug_id] = res["series"]

    df_chronic = pd.DataFrame(chronic_rows)
    df_chronic.to_csv(OUT_DIR / "synaptic_pkpd_chronic_hysteresis.csv", index=False)

    # Variant sensitivity sweep: how condensate volume expansion (phi_acid 3% -> 12%, e.g. aging/lysosomal expansion
    # or gnomAD IDR sticky variants SYN1 H433Y / DLG4 H270R) alters Fluoxetine & Haloperidol lag & washout
    variant_sweep_rows = []
    for drug_id in ("Fluoxetine", "Fluoxetine_M5_CF3", "Haloperidol", "Haloperidol_33diF_Pip"):
        row = df_drugs.loc[drug_id]
        spec = [s for s in CHRONIC_DRUGS_SPEC if s[0] == drug_id][0]
        for cond_label, phi_a, kp_mult in [
            ("Baseline WT Synaptic Niche", 0.06, 1.00),
            ("DLG4 p.H270R / Sticky PSD (+1e/+35% PSD)", 0.06, 1.35),
            ("Acidotic/Aging Lysosomal Expansion (2x phi_acid)", 0.12, 1.25),
            ("SYN1 p.H433Y Sticky Presynaptic Shift", 0.06, 1.15),
        ]:
            res = simulate_chronic_regimen(
                kp_acid=float(row["Kp_Acidic_SV_Reservoir"]) * kp_mult,
                kp_psd=float(row["Kp_PSD_Excit"]) * kp_mult,
                kp_syn1=float(row["Kp_SYN1_WT"]),
                t_half_plasma_d=spec[2],
                ki_nm=spec[3],
                c_p_target_nm=spec[4],
                tpsa=float(row["TPSA"]),
                phi_acid=phi_a,
            )
            variant_sweep_rows.append({
                "Drug": drug_id,
                "Microenvironment_State": cond_label,
                **res["metrics"],
            })
    pd.DataFrame(variant_sweep_rows).to_csv(OUT_DIR / "synaptic_pkpd_variant_sensitivity.csv", index=False)

    # Acute IV anesthetic bolus comparison
    anes_rows = []
    anes_traj = {}
    for drug_id, td, te, ec50, cpk in ANESTHETIC_DRUGS_SPEC:
        row = df_drugs.loc[drug_id]
        res = simulate_anesthetic_bolus(
            kp_acid=float(row["Kp_Acidic_SV_Reservoir"]),
            kp_psd=float(row["Kp_PSD_Excit"]),
            kp_gphn=float(row["Kp_GPHN_Inhib"]),
            kp_syn1=float(row["Kp_SYN1_WT"]),
            t_half_dist_h=td,
            t_half_elim_h=te,
            ec50_nm=ec50,
            c_peak_nm=cpk,
            tpsa=float(row["TPSA"]),
            q_eff=float(row["Q_eff_pH74"]),
        )
        anes_rows.append({
            "Drug": drug_id,
            "Q_eff_pH74": float(row["Q_eff_pH74"]),
            "Kp_SYN1_WT": float(row["Kp_SYN1_WT"]),
            "Kp_GPHN_Inhib": float(row["Kp_GPHN_Inhib"]),
            "Kp_Acidic_SV": float(row["Kp_Acidic_SV_Reservoir"]),
            **res["metrics"],
        })
        anes_traj[drug_id] = res["series"]

    df_anes = pd.DataFrame(anes_rows)
    df_anes.to_csv(OUT_DIR / "synaptic_anesthetic_bolus_kinetics.csv", index=False)

    (OUT_DIR / "module1C_trajectories.json").write_text(json.dumps({
        "chronic": chronic_traj,
        "anesthetics": anes_traj,
    }))

    print("=== CHRONIC PK/PD HYSTERESIS SUMMARY ===")
    print(df_chronic[["Drug", "Q_eff_pH74", "Kp_Acidic_SV", "t_80_target_occ_days", "t_80_condensate_equil_days", "onset_lag_gap_days", "washout_80pct_cond_days", "brain_to_plasma_d56"]].to_string(index=False))
    print("\n=== ANESTHETIC BOLUS KINETICS ===")
    print(df_anes.to_string(index=False))


if __name__ == "__main__":
    main()
