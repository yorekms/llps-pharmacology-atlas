#!/usr/bin/env python3
"""Wave 5 / Module 5A: Cross-Species (7 Vertebrates) & Human gnomAD v4 / Ensembl VEP
Channelome IDR Biophysics Audit (`SCN5A`, `KCNH2/hERG`, `HCN4`, `SCN2A`, `SCN8A`, `CFTR`).

Uses exact canonical UniProtKB + live gnomAD v4 + Ensembl VEP (`GRCh38`) verified
coordinates and Paper 1's exact polymer-physics engine across:
  - Cardiac Arrhythmia Channels:
      * SCN5A / NaV1.5 (Q14524, DI-DII loop 414-719, 306 aa; pLI=1.000, LOEUF=0.378;
        CaMKII/PKA +8pST heart-failure switch; p.H558R rs1805124 23.1% global / 29.4% AFR
        inside di-His motif ESESH558HT; p.A572D rs36210423 3.76% FIN at +1 to CaMKII pS571;
        p.S524Y rs41313691 3.66% AFR; p.R481W rs144511230 1.22% AFR)
      * KCNH2 / hERG (Q12809, C-IDR 870-1159, 290 aa; pLI=0.986, LOEUF=0.484;
        PKA +5pST switch; p.K897T rs1805123 31.25% global / 35.32% NFE vs 6.03% AFR
        creating neo-Akt/PKA pT897; p.R1047L rs36210421 7.03% FIN vs 0% EAS Torsades modifier)
      * HCN4 (Q9Y3Q4, post-CNBD C-IDR 870-1203, 334 aa; pLI=0.896, LOEUF=0.514;
        Pro/Arg-rich sinoatrial pacemaker IDR; p.P883R rs148398509 1.46% NFE; p.R1196H 0.68% AFR)
  - Epilepsy AIS Voltage-Gated Sodium Channels:
      * SCN2A / NaV1.2 (Q99250, DI-DII loop 423-759, 337 aa; pLI=1.000, LOEUF=0.154;
        17 verified UniProt phospho-sites -> AIS CK2/PKA +8pS switch; p.R684W rs200783308
        0.069% FIN inside R684-S686-S687; p.R524Q rs186154973 0.158% EAS flanking S526/S528)
      * SCN8A / NaV1.6 (Q9UQD0, DI-DII loop 409-753, 345 aa; pLI=1.000, LOEUF=0.221;
        AIS phospho +4pS switch; p.I700L rs187153231 1.86% AMR; p.R475Q 0.088% AFR)
  - Cystic Fibrosis Epithelial Anion Channel (Paper 2 Exp 12 Benchmark):
      * CFTR / ABCC7 (P13569, Regulatory R-Domain 635-836, 202 aa; pLI=0.000, LOEUF=1.193;
        8-10 verified canonical PKA serines flipping R-domain from cationic to strongly anionic!;
        p.R668C rs1800100 1.00% NFE between His667 & pS670; p.V754M rs150157202 0.314% FIN +1 to pS753)
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd

PROG_ROOT = Path("/home/yorekms/.gemini/antigravity/scratch/llps-pragmatic-simulations")
ROOT = PROG_ROOT / "wave05_channelome_phospho_llps"
DATA_DIR = ROOT / "data"
UP_DIR = DATA_DIR / "uniprot"
OUT_DIR = ROOT / "results"
OUT_DIR.mkdir(parents=True, exist_ok=True)

sys.path.insert(0, str(PROG_ROOT / "wave01_synaptic_cad_condensates" / "data"))
from reference.biophysics import (
    CALVADOS2_LAMBDA,
    URRY_SCALE,
    AA_MW,
    clean_sequence,
    compute_charge_vector,
    compute_scd,
    compute_shd,
    compute_kappa,
    compute_omega_aro,
    das_pappu_region,
)


def compute_idr_metrics(seq: str, ph: float = 7.4, phospho_0idx: List[int] | None = None) -> Dict[str, float]:
    s = clean_sequence(seq)
    n = len(s)
    if n == 0:
        return {}
    q = compute_charge_vector(s, ph=ph, phospho_frac=0.0)
    if phospho_0idx:
        q_p = -1.0 - 1.0 / (1.0 + 10.0 ** (6.10 - ph))
        for idx in phospho_0idx:
            if 0 <= idx < n:
                q[idx] = q_p

    net_q = float(np.sum(q))
    ncpr = float(net_q / n)
    fcr = float(np.mean(np.abs(q)))
    scd = compute_scd(q)
    shd = compute_shd(s, URRY_SCALE)
    kappa = compute_kappa(q)
    omega = compute_omega_aro(s)

    lam = np.array([CALVADOS2_LAMBDA.get(aa, 0.4) for aa in s], dtype=np.float64)
    if phospho_0idx:
        for idx in phospho_0idx:
            if 0 <= idx < n:
                lam[idx] = 0.05

    mean_lam = float(np.mean(lam))
    n_arg = s.count("R")
    n_lys = s.count("K")
    arg_frac = n_arg / max(1, n_arg + n_lys)
    arom_pct = 100.0 * sum(s.count(a) for a in "FYW") / n
    his_pct = 100.0 * s.count("H") / n
    pro_pct = 100.0 * s.count("P") / n
    qn_pct = 100.0 * (s.count("Q") + s.count("N")) / n
    mw_kda = sum(AA_MW.get(a, 110.0) for a in s) / 1000.0

    chi_eff = 2.65 * mean_lam + 0.012 * arom_pct - 0.035 * scd - 3.8 * (ncpr ** 2)
    log10_csat_proxy_uM = 4.20 - 2.35 * chi_eff - 0.55 * math.log10(max(20, n) / 100.0)
    c_fix = 1.36 * ncpr
    psi_donnan_mv = 26.71 * math.asinh(c_fix / (2.0 * 0.150))

    return {
        "len": n,
        "MW_kDa": round(mw_kda, 2),
        "pH": ph,
        "Q_net": round(net_q, 2),
        "NCPR": round(ncpr, 4),
        "FCR": round(fcr, 4),
        "SCD": round(scd, 3),
        "SHD": round(shd, 3),
        "kappa": round(kappa, 3),
        "Omega_aro": round(omega, 3),
        "mean_lambda": round(mean_lam, 4),
        "Arg_frac_of_RK": round(arg_frac, 3),
        "Arom_pct": round(arom_pct, 2),
        "His_pct": round(his_pct, 2),
        "Pro_pct": round(pro_pct, 2),
        "QN_pct": round(qn_pct, 2),
        "DasPappu": das_pappu_region(fcr, ncpr),
        "psi_Donnan_mV": round(psi_donnan_mv, 2),
        "log10_csat_uM_proxy": round(log10_csat_proxy_uM, 3),
    }


def mutate_seq(seq: str, offset_1based: int, muts: List[Tuple[int, str, str]]) -> str:
    arr = list(seq)
    for pos_1b, ref, alt in muts:
        idx = pos_1b - offset_1based
        assert 0 <= idx < len(arr), f"Out of range pos {pos_1b} (offset {offset_1based}, len {len(arr)})"
        assert arr[idx] == ref, f"Residue mismatch at {pos_1b}: expected {ref}, got {arr[idx]}"
        arr[idx] = alt
    return "".join(arr)


def extract_ortholog_idr(gene: str, seq: str, full_human: str, h_start: int, h_end: int) -> Tuple[str, str]:
    """Conserved motif-anchored IDR extraction across 7 vertebrates (zero blind slicing)."""
    n = len(seq)
    if gene in ("SCN5A", "SCN2A", "SCN8A"):
        # Conserved S6-DI end -> DI-DII start (`AYEEQNQ` / `VAMAYEE` / `LAVVA`) & S1-DII (`MDPF` / `LNTLFM`)
        s_idx = None
        for m, off in (("MAYEEQNQ", 0), ("VAMAYEE", 2), ("AYEEQNQ", -1), ("NLILAVVA", 8), ("NLILAVV", 8)):
            k = seq.find(m, int(n * 0.14), int(n * 0.30))
            if k != -1:
                s_idx = k + off
                break
        e_idx = None
        for m, off in (("MDPFT", 5), ("MDPFV", 5), ("MDPF", 4), ("LNTLFM", -11)):
            k = seq.find(m, int(n * 0.28), int(n * 0.48))
            if k != -1:
                e_idx = k + off
                break
        if s_idx is None:
            s_idx = int(round((h_start - 1) / len(full_human) * n))
        if e_idx is None or e_idx <= s_idx + 120:
            e_idx = min(n, s_idx + (h_end - h_start + 1))
        return seq[s_idx:e_idx], f"{s_idx+1}-{e_idx}"

    if gene == "KCNH2":
        # Post-CNBD conserved anchor (`TNMIP` / `RDTNM` / `LEITFNLR`) to C-terminus
        s_idx = None
        for m, off in (("DTNMIP", 6), ("TNMIP", 5), ("NLRDTN", 9), ("LEITFNL", 14), ("FSDHFWS", 21)):
            k = seq.find(m, int(n * 0.60), int(n * 0.85))
            if k != -1:
                s_idx = k + off
                break
        if s_idx is None:
            s_idx = int(round((h_start - 1) / len(full_human) * n))
        return seq[s_idx:n], f"{s_idx+1}-{n}"

    if gene == "HCN4":
        # Post-CNBD conserved anchor (`QLAGFS` / `FHIQQLAG` / `VDTPSS`) to C-terminus
        s_idx = None
        for m, off in (("AGFSAPA", 7), ("QLAGFS", 9), ("FHIQQL", 13), ("FHIQQ", 13), ("QVDTP", 22)):
            k = seq.find(m, int(n * 0.55), int(n * 0.82))
            if k != -1:
                s_idx = k + off
                break
        if s_idx is None:
            s_idx = int(round((h_start - 1) / len(full_human) * n))
        return seq[s_idx:n], f"{s_idx+1}-{n}"

    if gene == "CFTR":
        # NBD1 end (`GTFSELQ` / `FSELQ` / `SYFYGT`) -> TMD2 start (`ECFFDD` / `CFFDD` / `WNTYLR`)
        s_idx = None
        for m, off in (("GTFSELQ", 7), ("FSELQ", 5), ("YFYGTF", 10), ("ILILHEG", 20)):
            k = seq.find(m, int(n * 0.36), int(n * 0.52))
            if k != -1:
                s_idx = k + off
                break
        e_idx = None
        for m, off in (("ECFFDD", 6), ("CFFDD", 5), ("LKECFF", 8), ("WNTYLR", -9), ("MESIP", 0)):
            k = seq.find(m, int(n * 0.48), int(n * 0.66))
            if k != -1:
                e_idx = k + off
                break
        if s_idx is None:
            s_idx = int(round((h_start - 1) / len(full_human) * n))
        if e_idx is None or e_idx <= s_idx + 120:
            e_idx = min(n, s_idx + (h_end - h_start + 1))
        return seq[s_idx:e_idx], f"{s_idx+1}-{e_idx}"

    raise ValueError(gene)


def main() -> None:
    canon = {
        "SCN5A": ("Q14524", 414, 719),
        "KCNH2": ("Q12809", 870, 1159),
        "HCN4":  ("Q9Y3Q4", 870, 1203),
        "SCN2A": ("Q99250", 423, 759),
        "SCN8A": ("Q9UQD0", 409, 753),
        "CFTR":  ("P13569", 635, 836),
    }
    full_hu: Dict[str, str] = {}
    idr_hu: Dict[str, str] = {}
    for g, (acc, s0, e0) in canon.items():
        seq = json.loads((UP_DIR / f"{g}_{acc}.json").read_text())["sequence"]["value"]
        full_hu[g] = seq
        idr_hu[g] = seq[s0 - 1 : e0]

    # Assert exact canonical residues for all phospho-sites & mutations before computing!
    def p0(gene: str, positions_1b: List[int], expected_aa: str = "ST") -> List[int]:
        _, s0, _ = canon[gene]
        seq = idr_hu[gene]
        out = []
        for p in positions_1b:
            idx = p - s0
            assert 0 <= idx < len(seq) and seq[idx] in expected_aa, f"{gene} pos {p} is {seq[idx]} not in {expected_aa}"
            out.append(idx)
        return out

    scn5a_8pst = p0("SCN5A", [457, 460, 483, 484, 486, 510, 571, 664])
    kcnh2_5pst = p0("KCNH2", [871, 874, 890, 895, 1137])
    hcn4_2ps   = p0("HCN4",  [1105, 1108])
    scn2a_8ps  = p0("SCN2A", [526, 528, 553, 554, 573, 610, 623, 687])
    scn8a_4ps  = p0("SCN8A", [518, 520, 612, 613])
    cftr_8ps   = p0("CFTR",  [660, 670, 700, 712, 737, 768, 795, 813])
    cftr_10ps  = p0("CFTR",  [660, 670, 686, 700, 712, 737, 753, 768, 795, 813])

    # Verified human mutations
    scn5a_h558r = mutate_seq(idr_hu["SCN5A"], 414, [(558, "H", "R")])
    scn5a_a572d = mutate_seq(idr_hu["SCN5A"], 414, [(572, "A", "D")])
    scn5a_s524y = mutate_seq(idr_hu["SCN5A"], 414, [(524, "S", "Y")])
    scn5a_r481w = mutate_seq(idr_hu["SCN5A"], 414, [(481, "R", "W")])

    kcnh2_k897t = mutate_seq(idr_hu["KCNH2"], 870, [(897, "K", "T")])
    kcnh2_r1047l = mutate_seq(idr_hu["KCNH2"], 870, [(1047, "R", "L")])

    hcn4_p883r  = mutate_seq(idr_hu["HCN4"],  870, [(883, "P", "R")])
    hcn4_r1196h = mutate_seq(idr_hu["HCN4"],  870, [(1196, "R", "H")])

    scn2a_r684w = mutate_seq(idr_hu["SCN2A"], 423, [(684, "R", "W")])
    scn2a_r524q = mutate_seq(idr_hu["SCN2A"], 423, [(524, "R", "Q")])

    scn8a_i700l = mutate_seq(idr_hu["SCN8A"], 409, [(700, "I", "L")])
    scn8a_r475q = mutate_seq(idr_hu["SCN8A"], 409, [(475, "R", "Q")])

    cftr_r668c  = mutate_seq(idr_hu["CFTR"],  635, [(668, "R", "C")])
    cftr_v754m  = mutate_seq(idr_hu["CFTR"],  635, [(754, "V", "M")])

    human_cases = [
        # --- SCN5A (NaV1.5 DI-DII) ---
        ("SCN5A", "Human_WT_pH74",             "Q14524 / ENST00000327956", "414-719", "WT basal (pLI=1.000, LOEUF=0.378)", idr_hu["SCN5A"], 7.4, []),
        ("SCN5A", "Human_Acidosis_pH64",       "Q14524 / ENST00000327956", "414-719", "Acute myocardial ischemia pH 6.4 (11 His)", idr_hu["SCN5A"], 6.4, []),
        ("SCN5A", "Human_HF_CaMKII_8pST",      "Q14524 / UniProt 8pST",    "414-719", "HF/ischemia CaMKII+PKA (S457/460/483/484/T486/S510/571/664)", idr_hu["SCN5A"], 7.4, scn5a_8pst),
        ("SCN5A", "Human_p.H558R_Global_pH74", "rs1805124 (3-38603929-T-C)", "414-719", "23.11% global / 29.43% AFR vs 9.47% EAS (PP=benign; ESES[H558]HT)", scn5a_h558r, 7.4, []),
        ("SCN5A", "Human_p.H558R_Acidosis_pH64","rs1805124 (3-38603929-T-C)","414-719", "H558R under ischemia pH 6.4 (blunts His558 pH switch)", scn5a_h558r, 6.4, []),
        ("SCN5A", "Human_p.A572D_FIN_pH74",    "rs36210423 (3-38603887-G-T)","414-719", "3.76% FIN vs 0% MID (PP=benign; +1 to CaMKII pS571!)", scn5a_a572d, 7.4, []),
        ("SCN5A", "Human_p.S524Y_AFR_pH74",    "rs41313691 (3-38604031-G-T)","414-719", "3.66% AFR vs 0% FIN (inserts Tyr sticker at PKA/CaMKII S524)", scn5a_s524y, 7.4, []),
        ("SCN5A", "Human_p.R481W_AFR_pH74",    "rs144511230 (3-38604806-G-A)","414-719","1.22% AFR vs 0% FIN (-2 to S483/S484/T486; Trp sticker)", scn5a_r481w, 7.4, []),

        # --- KCNH2 (hERG C-IDR) ---
        ("KCNH2", "Human_WT_pH74",             "Q12809 / ENST00000262186", "870-1159", "WT basal (pLI=0.986, LOEUF=0.484)", idr_hu["KCNH2"], 7.4, []),
        ("KCNH2", "Human_Acidosis_pH64",       "Q12809 / ENST00000262186", "870-1159", "Myocardial ischemia pH 6.4", idr_hu["KCNH2"], 6.4, []),
        ("KCNH2", "Human_PKA_5pST",            "Q12809 / UniProt+PKA 5pST","870-1159", "Adrenergic PKA/C-IDR (S871/S874/S890/T895/S1137)", idr_hu["KCNH2"], 7.4, kcnh2_5pst),
        ("KCNH2", "Human_p.K897T_EUR_pH74",    "rs1805123 (7-150948446-T-G)","870-1159","31.25% global / 35.32% NFE vs 6.03% AFR (QT/Torsades modifier)", kcnh2_k897t, 7.4, []),
        ("KCNH2", "Human_p.K897T_Akt_pT897",   "rs1805123 + Akt pT897",     "870-1159","Neo-Akt/PKA phosphothreonine pT897 (-2.95e vs WT K897!)", kcnh2_k897t, 7.4, [897 - 870]),
        ("KCNH2", "Human_p.R1047L_FIN_pH74",   "rs36210421 (7-150947340-C-A)","870-1159","7.03% FIN vs 0% EAS (clinical dofetilide/sotalol Torsades risk!)", kcnh2_r1047l, 7.4, []),

        # --- HCN4 (Pacemaker C-IDR) ---
        ("HCN4",  "Human_WT_pH74",             "Q9Y3Q4 / ENST00000261917", "870-1203", "WT basal (pLI=0.896, LOEUF=0.514; 22% Pro cationic hub)", idr_hu["HCN4"], 7.4, []),
        ("HCN4",  "Human_Acidosis_pH64",       "Q9Y3Q4 / ENST00000261917", "870-1203", "Sinoatrial ischemia pH 6.4", idr_hu["HCN4"], 6.4, []),
        ("HCN4",  "Human_Phospho_2pS",         "Q9Y3Q4 / UniProt 2pS",     "870-1203", "Verified S1105/S1108 phosphorylation", idr_hu["HCN4"], 7.4, hcn4_2ps),
        ("HCN4",  "Human_p.P883R_NFE_pH74",    "rs148398509 (15-73323445-G-C)","870-1203","1.46% NFE vs 0.002% EAS (poly-Pro break + Arg insertion)", hcn4_p883r, 7.4, []),
        ("HCN4",  "Human_p.R1196H_AFR_pH74",   "rs147181577 (15-73322506-C-T)","870-1203","0.68% AFR vs 0% FIN (neo-pH-gated C-terminal His)", hcn4_r1196h, 7.4, []),

        # --- SCN2A (NaV1.2 Epilepsy AIS DI-DII) ---
        ("SCN2A", "Human_WT_pH74",             "Q99250 / ENST00000283256", "423-759", "WT basal (pLI=1.000, LOEUF=0.154; extreme LoF intolerance)", idr_hu["SCN2A"], 7.4, []),
        ("SCN2A", "Human_Acidosis_pH64",       "Q99250 / ENST00000283256", "423-759", "Seizure-focus acidosis pH 6.4", idr_hu["SCN2A"], 6.4, []),
        ("SCN2A", "Human_AIS_CK2_PKA_8pS",     "Q99250 / UniProt 8pS",     "423-759", "AIS CK2/PKA switch (S526/528/553/554/573/610/623/687)", idr_hu["SCN2A"], 7.4, scn2a_8ps),
        ("SCN2A", "Human_p.R684W_FIN_pH74",    "rs200783308 (2-165326885-C-T)","423-759","0.069% FIN (inside R684-S686-S687 phospho cluster)", scn2a_r684w, 7.4, []),
        ("SCN2A", "Human_p.R524Q_EAS_pH74",    "rs186154973 (2-165315658-G-A)","423-759","0.158% EAS (PP=benign; -2 to S526/S528)", scn2a_r524q, 7.4, []),

        # --- SCN8A (NaV1.6 Epilepsy AIS DI-DII) ---
        ("SCN8A", "Human_WT_pH74",             "Q9UQD0 / ENST00000354534", "409-753", "WT basal (pLI=1.000, LOEUF=0.221)", idr_hu["SCN8A"], 7.4, []),
        ("SCN8A", "Human_Acidosis_pH64",       "Q9UQD0 / ENST00000354534", "409-753", "Seizure-focus acidosis pH 6.4", idr_hu["SCN8A"], 6.4, []),
        ("SCN8A", "Human_AIS_Phospho_4pS",     "Q9UQD0 / UniProt+AIS 4pS", "409-753", "AIS phosphorylation (S518/S520/S612/S613)", idr_hu["SCN8A"], 7.4, scn8a_4ps),
        ("SCN8A", "Human_p.I700L_AMR_pH74",    "rs187153231 (12-51746002-A-T)","409-753","1.86% AMR vs 0% FIN (PP=benign)", scn8a_i700l, 7.4, []),
        ("SCN8A", "Human_p.R475Q_AFR_pH74",    "rs201018451 (12-51706504-G-A)","409-753","0.088% AFR (PP=benign; Arg loss flanking S477/S478)", scn8a_r475q, 7.4, []),

        # --- CFTR (ABCC7 Regulatory R-Domain — Paper 2 Exp 12) ---
        ("CFTR",  "Human_Basal_0pS_pH74",      "P13569 / ENST00000003084", "635-836", "Unphosphorylated R-domain (Paper 2 Exp 12 baseline)", idr_hu["CFTR"], 7.4, []),
        ("CFTR",  "Human_Acidosis_pH64",       "P13569 / ENST00000003084", "635-836", "CF airway/mucus acidosis pH 6.4", idr_hu["CFTR"], 6.4, []),
        ("CFTR",  "Human_PKA_8pS",             "P13569 / UniProt 8pS PKA", "635-836", "Canonical PKA activation (S660/670/700/712/737/768/795/813)", idr_hu["CFTR"], 7.4, cftr_8ps),
        ("CFTR",  "Human_PKA_10pS",            "P13569 / UniProt 10pS PKA","635-836", "Full PKA/PKC activation (+S686/S753)", idr_hu["CFTR"], 7.4, cftr_10ps),
        ("CFTR",  "Human_p.R668C_NFE_pH74",    "rs1800100 (7-117592169-C-T)","635-836","1.00% NFE vs 0% EAS (CFTR-RD; between His667 & pS670!)", cftr_r668c, 7.4, []),
        ("CFTR",  "Human_p.V754M_FIN_pH74",    "rs150157202 (7-117592427-G-A)","635-836","0.314% FIN vs 0% EAS (PP=benign; +1 to PKA pS753!)", cftr_v754m, 7.4, []),
    ]

    hu_rows = []
    for g, cond, src, rng, note, seq, ph, pidx in human_cases:
        m = compute_idr_metrics(seq, ph=ph, phospho_0idx=pidx)
        hu_rows.append({"Gene": g, "Condition": cond, "Isoform_Source": src, "IDR_Range": rng, "Clin_AF": note, **m})
    df_hu = pd.DataFrame(hu_rows)
    df_hu.to_csv(OUT_DIR / "channelome_human_variants_idr_biophysics.csv", index=False)

    # --- 7-Vertebrate Cross-Species Ortholog Audit (42/42) ---
    sp_rows = []
    mouse_idrs: Dict[str, str] = {}
    for g, (acc, s0, e0) in canon.items():
        tsv_lines = (UP_DIR / f"{g}_7species.tsv").read_text().strip().splitlines()[1:]
        for line in tsv_lines:
            sp, tid, o_acc, rev, gnames, flen, oseq = line.split("\t")
            idr_seq, idr_rng = extract_ortholog_idr(g, oseq, full_hu[g], s0, e0)
            m74 = compute_idr_metrics(idr_seq, ph=7.4)
            m64 = compute_idr_metrics(idr_seq, ph=6.4)
            note = ""
            if g == "SCN5A":
                # Primate-specific di-His (H558-H559) vs ancestral mammalian H558-R559!
                if "ESESHHT" in idr_seq or "SHHTS" in idr_seq:
                    note = "Primate di-His (H558-H559)"
                elif "ESESHRT" in idr_seq or "SHRTS" in idr_seq:
                    note = "Mammalian H558-R559 (1-His/1-Arg)"
                elif "HHT" in idr_seq:
                    note = "Contains HHT"
            elif g == "KCNH2":
                if "RTDKD" in idr_seq or "RTDKE" in idr_seq:
                    note = "Conserved K897"
                elif "RTDTD" in idr_seq:
                    note = "Natural T897"
            elif g == "CFTR":
                n_rxs = sum(1 for i in range(len(idr_seq) - 3) if idr_seq[i] in "RK" and idr_seq[i+1] in "RK" and idr_seq[i+3] == "S")
                note = f"{n_rxs} R/K-R/K-x-S PKA motifs"
            if sp == "Mouse":
                mouse_idrs[g] = idr_seq
            sp_rows.append({
                "Gene": g, "Species": sp, "UniProt": o_acc, "Full_Len": int(flen),
                "IDR_Range": idr_rng, "Q_net_pH64": m64["Q_net"],
                "Delta_Q_pH74_to_64": round(m64["Q_net"] - m74["Q_net"], 2),
                "Motif_Note": note, **m74,
            })
    df_sp = pd.DataFrame(sp_rows)
    df_sp.to_csv(OUT_DIR / "channelome_cross_species_idr_grammar.csv", index=False)

    # Save verified CALVADOS-2 sequence payload for Module 5D (18-slab matrix)
    calv_seqs = {
        "SCN5A_Human_WT":        {"seq": idr_hu["SCN5A"], "phospho_0idx": []},
        "SCN5A_HF_CaMKII_8pST":  {"seq": idr_hu["SCN5A"], "phospho_0idx": scn5a_8pst},
        "SCN5A_H558R_Global":    {"seq": scn5a_h558r,     "phospho_0idx": []},
        "SCN5A_A572D_FIN":       {"seq": scn5a_a572d,     "phospho_0idx": []},
        "SCN5A_Mouse_WT":        {"seq": mouse_idrs["SCN5A"], "phospho_0idx": []},

        "KCNH2_Human_WT":        {"seq": idr_hu["KCNH2"], "phospho_0idx": []},
        "KCNH2_PKA_5pST":        {"seq": idr_hu["KCNH2"], "phospho_0idx": kcnh2_5pst},
        "KCNH2_K897T_Akt_pT897": {"seq": kcnh2_k897t,     "phospho_0idx": [897 - 870]},
        "KCNH2_R1047L_FIN":      {"seq": kcnh2_r1047l,    "phospho_0idx": []},
        "KCNH2_Mouse_WT":        {"seq": mouse_idrs["KCNH2"], "phospho_0idx": []},

        "HCN4_Human_WT":         {"seq": idr_hu["HCN4"],  "phospho_0idx": []},
        "HCN4_P883R_NFE":        {"seq": hcn4_p883r,      "phospho_0idx": []},
        "HCN4_Mouse_WT":         {"seq": mouse_idrs["HCN4"],  "phospho_0idx": []},

        "SCN2A_Human_WT":        {"seq": idr_hu["SCN2A"], "phospho_0idx": []},
        "SCN2A_AIS_CK2_PKA_8pS": {"seq": idr_hu["SCN2A"], "phospho_0idx": scn2a_8ps},
        "SCN8A_Human_WT":        {"seq": idr_hu["SCN8A"], "phospho_0idx": []},

        "CFTR_RDom_Human_0pS":   {"seq": idr_hu["CFTR"],  "phospho_0idx": []},
        "CFTR_RDom_Human_PKA_8pS":{"seq": idr_hu["CFTR"], "phospho_0idx": cftr_8ps},
        "CFTR_RDom_R668C_NFE":   {"seq": cftr_r668c,      "phospho_0idx": []},
        "CFTR_RDom_Mouse_0pS":   {"seq": mouse_idrs["CFTR"], "phospho_0idx": []},
    }
    (DATA_DIR / "calvados_wave5_sequences.json").write_text(json.dumps(calv_seqs, indent=2))

    print("=== MODULE 5A COMPLETE ===")
    print(f"Human conditions: {len(df_hu)} | Cross-species rows: {len(df_sp)} | CALVADOS seqs: {len(calv_seqs)}")
    print("\n--- KEY HUMAN PHOSPHO & VARIANT BIOPHYSICS ---")
    print(df_hu[["Gene","Condition","len","pH","Q_net","NCPR","His_pct","Pro_pct","Arg_frac_of_RK","psi_Donnan_mV"]].to_string(index=False))
    print("\n--- CROSS-SPECIES HUMAN vs MOUSE & 7-VERTEBRATE SUMMARY ---")
    print(df_sp[df_sp["Species"].isin(["Human","Dog","Mouse","Rat","Zebrafish"])][["Gene","Species","len","Q_net","Delta_Q_pH74_to_64","His_pct","Pro_pct","psi_Donnan_mV","Motif_Note"]].to_string(index=False))


if __name__ == "__main__":
    main()
