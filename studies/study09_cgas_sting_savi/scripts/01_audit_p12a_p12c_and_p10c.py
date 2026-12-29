#!/usr/bin/env python3
"""CPU-only diagnostic & thermodynamic audit for Sim_P12 Suites P12A & P12C + Sim_P10_v2 P10C cross-study comparison."""
import json
import math
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(r"Z:\Matt\Sim_P12_cGAS_STING_dsDNA_Condensate_Switch")
P10_ROOT = Path(r"Z:\Matt\Sim_P10_v2_NLRP3_CG_kdh_Corrected")
MANIFEST = json.loads((ROOT / "p12_manifest.json").read_text(encoding="utf-8"))

# Exact CALVADOS-2 charge model from run_p12_cgas_sting_campaign.py
CALVADOS2_FIXED_Q = {"d": -2.0, "a": 0.0, "b": 0.0, "r": -0.5, "v": -0.25, "s": -1.0, "q": +0.5}

def residue_charge_hh(aa: str, ph: float = 7.2) -> float:
    if aa in CALVADOS2_FIXED_Q:
        return CALVADOS2_FIXED_Q[aa]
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

def seq_charge(seq: str, ph: float = 7.2, is_prot: bool = True, teth_2d: bool = False) -> float:
    q = sum(residue_charge_hh(ch, ph) for ch in seq)
    if is_prot:
        if teth_2d:
            q -= 0.5  # C-term only in teth_2d code
        else:
            q += 0.5  # N-term
            q -= 0.5  # C-term
    return q

print("=== CHARGE ACCOUNTING FOR P12A & P12C COMPONENTS (pH 7.2) ===")
seen = {}
for j in MANIFEST["jobs"]:
    if j["engine"] != "p12_calvados_cgas_sting":
        continue
    teth = j["params"].get("tether_2d_er", False)
    for c in j["params"]["components"]:
        nm, sq, n_m = c["name"], c["sequence"], c["n_molecules"]
        is_dna = all(ch == "d" for ch in sq)
        is_prot = (len(sq) >= 10) and (not is_dna)
        q_mol = seq_charge(sq, 7.2, is_prot=is_prot, teth_2d=teth)
        key = (nm, len(sq), round(q_mol, 3))
        if key not in seen:
            seen[key] = (nm, len(sq), q_mol, n_m, q_mol * n_m)
            print(f"  {nm:20s} | len={len(sq):3d} | q/mol={q_mol:+8.2f} e | sample n={n_m:2d} -> Q_tot={q_mol*n_m:+9.1f} e")

print("\n=== SUITE P12A & P12C PROFILE & CONVERGENCE CHECK ===")
for j in MANIFEST["jobs"]:
    jid = j["job_id"]
    if j["engine"] != "p12_calvados_cgas_sting":
        continue
    jdir = ROOT / "results" / jid
    rs = json.loads((jdir / "result_summary.json").read_text(encoding="utf-8"))
    npz = np.load(jdir / "species_profiles.npz")
    axis_len = float(npz["axis_len_nm"])
    focal = rs["focal_species"]
    arr = npz[focal].astype(float)
    n_frames, n_bins = arr.shape
    core_sl = slice(int(n_bins * 0.38), int(n_bins * 0.62))
    dil_idx = np.r_[0 : int(n_bins * 0.18), int(n_bins * 0.82) : n_bins]
    f40_sl = slice(int(n_bins * 0.30), int(n_bins * 0.70))
    # Compare Q2 (frames 25-50), Q3 (50-75), Q4 (75-100)
    def stats_slice(a):
        mp = np.mean(a, axis=0)
        cc = float(np.mean(mp[core_sl]))
        cd = float(np.mean(mp[dil_idx]))
        kp = cc / max(0.02, cd)
        f40 = float(np.sum(mp[f40_sl]) / max(1e-9, np.sum(mp)))
        return cc, cd, kp, f40
    q2 = stats_slice(arr[n_frames//4 : n_frames//2])
    q3 = stats_slice(arr[n_frames//2 : 3*n_frames//4])
    q4 = stats_slice(arr[3*n_frames//4 :])
    eq = stats_slice(arr[n_frames//2 :])
    # Compute net charge of whole system
    teth = j["params"].get("tether_2d_er", False)
    q_sys = 0.0
    for c in j["params"]["components"]:
        sq = c["sequence"]
        is_dna = all(ch == "d" for ch in sq)
        is_prot = (len(sq) >= 10) and (not is_dna)
        q_sys += c["n_molecules"] * seq_charge(sq, 7.2, is_prot=is_prot, teth_2d=teth)
    print(f"{jid:46s} | nF={n_frames:3d} nB={n_bins:2d} L={axis_len:4.1f} | Q_sys={q_sys:+7.1f} | Kp(eq)={eq[2]:8.2f} [Q2={q2[2]:7.1f}, Q3={q3[2]:7.1f}, Q4={q4[2]:7.1f}] | cdil={eq[1]:6.3f} | f40={eq[3]:.4f}")

print("\n=== SIM_P10_V2 P10C CROSS-STUDY DRUG PARTITIONING ===")
p10_manifest = json.loads((P10_ROOT / "p10_manifest.json").read_text(encoding="utf-8"))
for j in p10_manifest["jobs"]:
    jid = j["job_id"]
    if not jid.startswith("P10C_"):
        continue
    jdir = P10_ROOT / "results" / jid
    rs = json.loads((jdir / "result_summary.json").read_text(encoding="utf-8"))
    # check components in P10C
    comps = [(c["name"], len(c["sequence"]), c["n_molecules"]) for c in j["params"]["components"]]
    print(f"{jid:52s} | focal={rs['focal_species']:18s} | Kp={rs['Kp_focal']:6.3f} +- {rs['Kp_focal_SEM']:5.3f} | cdil={rs['c_dil_raw_focal_mg_mL']:6.4f} | f40={rs['f_core40_focal']:.4f} | comps={comps}")
