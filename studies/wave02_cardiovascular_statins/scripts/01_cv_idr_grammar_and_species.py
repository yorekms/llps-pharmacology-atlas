#!/usr/bin/env python3
"""Wave 2 / Module 2A: Cross-Species & Human gnomAD Cardiovascular/Statin IDR
Biophysics Audit (`AKAP5`, `CACNA1C`, `PDE4D`, `RYR2`, `HMGCR`).

Uses exact UniProtKB + Ensembl VEP verified coordinates and Paper 1's exact
polymer-physics engine (CALVADOS-2 lambda, Henderson-Hasselbalch pH/PTM charges,
FFT SCD, O(N) SHD, Das-Pappu kappa, Martin Omega_aro, Donnan psi) across:
  - Human WT (basal pH 7.4 & ischemic/HF acidosis pH 6.4)
  - PKA/CaMKII phosphorylation switches (CaV1.2 S1981 [cardiac S1928], RyR2 S2808/S2814, PDE4D S142)
  - High-frequency ancestry-stratified gnomAD human variants:
      * AKAP5 p.R188Q (10.27% AFR, rs61740636)
      * AKAP5 p.E314K (2.73% AFR, 23 homozygotes, rs34433837, +2e charge flip!)
      * AKAP5 p.G291R (1.17% EAS, rs138067674)
      * CACNA1C p.R1972S [cardiac p.R1924S] (5.69% AMR, rs185788586)
      * CACNA1C p.G1843R [cardiac p.G1795R] (5.30% AFR, rs111298509, -1 to His1844!)
      * PDE4D p.S20R (1.20% FIN, rs139967640)
  - Cross-species orthologs: Human, Pig, Dog, Mouse, Rat, Zebrafish, Frog
    (highlighting rodent AKAP150 +318 aa insertion vs. Human/Pig/Dog AKAP79!)
"""

from __future__ import annotations

import csv
import json
import math
import sys
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd

ROOT = Path("/home/yorekms/.gemini/antigravity/scratch/llps-pragmatic-simulations/wave02_cv_arb_bb_statin")
DATA_DIR = ROOT / "data"
OUT_DIR = ROOT / "results"
OUT_DIR.mkdir(parents=True, exist_ok=True)

sys.path.insert(0, str(DATA_DIR))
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

# Verified Canonical Human IDR Windows (UniProtKB + AFDB v6 Paper 2 boundaries)
HUMAN_CV_SCAFFOLDS = {
    "AKAP5": {
        "acc": "P24588",
        "idr_start": 41,
        "idr_end": 335,
        "role": "AKAP79 Cardiac Dyad Polyanionic Lys-Brush (427 aa; Mouse AKAP150 = 745 aa!)",
        "phospho_sites": [],
    },
    "CACNA1C": {
        "acc": "Q13936",
        "idr_start": 1750,
        "idr_end": 2033,
        "role": "CaV1.2 C-Tail IDR (spans G1841/H1842, R1972, & PKA S1981 [cardiac S1928])",
        "phospho_sites": [1973, 1975, 1981],  # PKA S1981 + flanking S1973/S1975
    },
    "PDE4D": {
        "acc": "Q08499",
        "idr_start": 1,
        "idr_end": 225,
        "role": "PDE4D Arg-Rich Cationic cAMP Hub (ARB & Lipophilic Statin c-Mod Sink)",
        "phospho_sites": [142],  # UCR1 PKA activation site
    },
    "RYR2": {
        "acc": "Q92736",
        "idr_start": 2690,
        "idr_end": 2955,
        "role": "Cardiac RyR2 SR Ca2+ PKA/CaMKII Phosphorylation Hotspot (S2808/S2814)",
        "phospho_sites": [2697, 2797, 2808, 2811, 2814, 2947],  # HF hyperphosphorylation set
    },
    "HMGCR": {
        "acc": "P04035",
        "idr_start": 268,
        "idr_end": 438,
        "role": "HMG-CoA Reductase Statin-Target Disordered Linker IDR (171 aa)",
        "phospho_sites": [],
    },
}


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
        "psi_Donnan_mV": round(psi_donnan_mv, 1),
        "log10_csat_uM_proxy": round(log10_csat_proxy_uM, 2),
    }


def extract_homologous_idr(seq: str, ref_len: int, ref_start: int, ref_end: int) -> Tuple[str, int, int]:
    n = len(seq)
    s_idx = max(0, min(n - 10, int(round((ref_start - 1) / ref_len * n))))
    e_idx = max(s_idx + 20, min(n, int(round(ref_end / ref_len * n))))
    return seq[s_idx:e_idx], s_idx + 1, e_idx


def main() -> None:
    uniprot_dir = DATA_DIR / "uniprot"
    human_seqs: Dict[str, str] = {}
    for gene, cfg in HUMAN_CV_SCAFFOLDS.items():
        d = json.load(open(uniprot_dir / f"human_{cfg['acc']}.json"))
        human_seqs[gene] = d["sequence"]["value"]

    variant_rows = []
    calvados_seqs: Dict[str, Dict] = {}

    for gene, cfg in HUMAN_CV_SCAFFOLDS.items():
        full = human_seqs[gene]
        s0, e0 = cfg["idr_start"], cfg["idr_end"]
        idr = full[s0 - 1 : e0]

        m74 = compute_idr_metrics(idr, ph=7.4)
        variant_rows.append({"Gene": gene, "Condition": "Human_WT_pH7.4", "Isoform_Source": cfg["acc"], "IDR_Range": f"{s0}-{e0}", "Clin_AF": "WT", **m74})
        m64 = compute_idr_metrics(idr, ph=6.4)
        variant_rows.append({"Gene": gene, "Condition": "Human_WT_pH6.4_Ischemia", "Isoform_Source": cfg["acc"], "IDR_Range": f"{s0}-{e0}", "Clin_AF": "Ischemic_pH6.4", **m64})

        calvados_seqs[f"{gene}_Human_WT"] = {"gene": gene, "seq": idr, "phospho_0idx": [], "source": f"{cfg['acc']}:{s0}-{e0}"}

        if cfg["phospho_sites"]:
            p_idx = [p - s0 for p in cfg["phospho_sites"] if s0 <= p <= e0]
            mph = compute_idr_metrics(idr, ph=7.4, phospho_0idx=p_idx)
            variant_rows.append({"Gene": gene, "Condition": f"Human_Phospho_{len(p_idx)}pS_pH7.4", "Isoform_Source": cfg["acc"], "IDR_Range": f"{s0}-{e0}", "Clin_AF": f"+{len(p_idx)}pS", **mph})
            calvados_seqs[f"{gene}_Human_Phospho"] = {"gene": gene, "seq": idr, "phospho_0idx": p_idx, "source": f"{cfg['acc']}:{s0}-{e0} +{len(p_idx)}pS"}

    # --- Exact Verified Human gnomAD Cardiac Dyad Variants ---
    # 1. AKAP5 (P24588: 41-335): R188Q (10.27% AFR), E314K (2.73% AFR, +2e!), G291R (1.17% EAS)
    ak = human_seqs["AKAP5"][40:335]
    assert ak[188 - 41] == "R" and ak[314 - 41] == "E" and ak[291 - 41] == "G"
    ak_r188q = ak[: 188 - 41] + "Q" + ak[188 - 41 + 1 :]
    ak_e314k = ak[: 314 - 41] + "K" + ak[314 - 41 + 1 :]
    ak_g291r = ak[: 291 - 41] + "R" + ak[291 - 41 + 1 :]
    for label, seq_v, af in [
        ("AKAP5_p.R188Q_AFR", ak_r188q, "AFR 10.27% / ASJ 0.003% (rs61740636; -1e Arg loss)"),
        ("AKAP5_p.E314K_AFR", ak_e314k, "AFR 2.73% (23 homozygotes!) / EAS 0.0% (rs34433837; +2e flip!)"),
        ("AKAP5_p.G291R_EAS", ak_g291r, "EAS 1.17% / NFE 0.0% (rs138067674; +1e Arg gain)"),
    ]:
        m = compute_idr_metrics(seq_v, ph=7.4)
        variant_rows.append({"Gene": "AKAP5", "Condition": label, "Isoform_Source": "P24588", "IDR_Range": "41-335", "Clin_AF": af, **m})
        calvados_seqs[label] = {"gene": "AKAP5", "seq": seq_v, "phospho_0idx": [], "source": f"P24588:41-335 {label}"}

    # 2. CACNA1C (Q13936: 1750-2033): R1972S [=cardiac R1924S, 5.69% AMR], G1841R [=cardiac G1795R, 5.30% AFR]
    cac = human_seqs["CACNA1C"][1749:2033]
    assert cac[1972 - 1750] == "R" and cac[1981 - 1750] == "S" and cac[1841 - 1750] == "G" and cac[1842 - 1750] == "H"
    cac_r1972s = cac[: 1972 - 1750] + "S" + cac[1972 - 1750 + 1 :]
    cac_g1841r = cac[: 1841 - 1750] + "R" + cac[1841 - 1750 + 1 :]
    for label, seq_v, ph, p_sites, af in [
        ("CACNA1C_p.R1972S_AMR_basal", cac_r1972s, 7.4, [], "AMR 5.69% / EAS 0.0% (rs185788586; cardiac R1924S, -1e)"),
        ("CACNA1C_p.R1972S_AMR_1pS", cac_r1972s, 7.4, [1981 - 1750], "AMR 5.69% (PKA S1981 only, lost R1972 flank)"),
        ("CACNA1C_p.G1841R_AFR_pH74", cac_g1841r, 7.4, [], "AFR 5.30% / EAS 0.0% (rs111298509; cardiac G1795R, -1 to H1842!)"),
        ("CACNA1C_p.G1841R_AFR_pH64", cac_g1841r, 6.4, [], "AFR 5.30% ischemia (Arg+His+ cluster at 1841-1842!)"),
    ]:
        m = compute_idr_metrics(seq_v, ph=ph, phospho_0idx=p_sites)
        variant_rows.append({"Gene": "CACNA1C", "Condition": label, "Isoform_Source": "Q13936", "IDR_Range": "1750-2033", "Clin_AF": af, **m})

    calvados_seqs["CACNA1C_R1972S_AMR"] = {"gene": "CACNA1C", "seq": cac_r1972s, "phospho_0idx": [], "source": "Q13936:1750-2033 R1972S (cardiac R1924S)"}
    calvados_seqs["CACNA1C_G1841R_AFR"] = {"gene": "CACNA1C", "seq": cac_g1841r, "phospho_0idx": [], "source": "Q13936:1750-2033 G1841R (cardiac G1795R)"}

    # 3. PDE4D (Q08499: 1-225): S20R (1.20% FIN)
    p4 = human_seqs["PDE4D"][0:225]
    assert p4[19] == "S"
    p4_s20r = p4[:19] + "R" + p4[20:]
    variant_rows.append({"Gene": "PDE4D", "Condition": "PDE4D_p.S20R_FIN", "Isoform_Source": "Q08499", "IDR_Range": "1-225", "Clin_AF": "FIN 1.20% / EAS 0.003% (rs139967640; +1e Arg gain)", **compute_idr_metrics(p4_s20r, ph=7.4)})

    df_var = pd.DataFrame(variant_rows)
    df_var.to_csv(OUT_DIR / "cv_human_variants_idr_biophysics.csv", index=False)

    # --- Cross-Species Ortholog IDR Audit (Human, Pig, Dog, Mouse, Rat, Zebrafish, Frog) ---
    selected_orthologs = {
        "AKAP5": [
            ("Homo sapiens", "P24588"),
            ("Sus scrofa (Pig)", "F1SA75"),
            ("Canis lupus (Dog)", "A0A8I3MN52"),
            ("Mus musculus (AKAP150)", "D3YVF0"),
            ("Rattus norvegicus (AKAP150)", "P24587"),
            ("Xenopus tropicalis", "A0A8J0R499"),
        ],
        "CACNA1C": [
            ("Homo sapiens", "Q13936"),
            ("Sus scrofa (Pig)", "A0A8W4FNC0"),
            ("Mus musculus", "Q01815"),
            ("Rattus norvegicus", "P22002"),
            ("Danio rerio", "A0AB32TQ81"),
        ],
        "PDE4D": [
            ("Homo sapiens", "Q08499"),
            ("Sus scrofa (Pig)", "A0A287ATE7"),
            ("Canis lupus (Dog)", "A0A8I3N1V4"),
            ("Mus musculus", "Q01063"),
            ("Rattus norvegicus", "P14270"),
            ("Danio rerio", "A0A8M3B1W5"),
        ],
        "RYR2": [
            ("Homo sapiens", "Q92736"),
            ("Sus scrofa (Pig)", "A0A5G2R1W3"),
            ("Canis lupus (Dog)", "A0A8I3MT21"),
            ("Mus musculus", "E9Q401"),
            ("Rattus norvegicus", "B0LPN4"),
        ],
        "HMGCR": [
            ("Homo sapiens", "P04035"),
            ("Sus scrofa (Pig)", "Q1W675"),
            ("Canis lupus (Dog)", "A0A8I3NME2"),
            ("Mus musculus", "Q01237"),
            ("Rattus norvegicus", "P51639"),
            ("Xenopus tropicalis", "F6WAG3"),
        ],
    }

    species_rows = []
    for gene, pairs in selected_orthologs.items():
        tsv_rows = {r["Entry"]: r for r in csv.DictReader(open(uniprot_dir / f"orthologs_{gene}.tsv"), delimiter="\t")}
        cfg = HUMAN_CV_SCAFFOLDS[gene]
        ref_len = len(human_seqs[gene])
        for sp_name, acc in pairs:
            if acc == cfg["acc"]:
                seq = human_seqs[gene]
                idr_seq = seq[cfg["idr_start"] - 1 : cfg["idr_end"]]
                s_idx, e_idx = cfg["idr_start"], cfg["idr_end"]
            else:
                if acc not in tsv_rows:
                    continue
                seq = tsv_rows[acc]["Sequence"]
                # For AKAP150 (Mouse 745 aa / Rat 714 aa), extract full internal brush 41..N-92 (everything before C-term PKA-RII anchor!)
                if gene == "AKAP5" and len(seq) > 600:
                    s_idx, e_idx = 41, len(seq) - 92
                    idr_seq = seq[s_idx - 1 : e_idx]
                else:
                    idr_seq, s_idx, e_idx = extract_homologous_idr(seq, ref_len, cfg["idr_start"], cfg["idr_end"])

            m74 = compute_idr_metrics(idr_seq, ph=7.4)
            m64 = compute_idr_metrics(idr_seq, ph=6.4)
            note = ""
            if gene == "AKAP5" and len(seq) > 600:
                note = f"Rodent AKAP150 octapeptide-repeat expansion (+{len(idr_seq)-295} aa!)"
            elif gene == "CACNA1C":
                note = "GRRASFH PKA switch conserved" if "GRRASFH" in idr_seq else "Divergent PKA motif"
            elif gene == "RYR2":
                note = "RRISQTSQVSV (S2808/S2814) conserved" if "RRISQTSQVSV" in idr_seq else "Divergent RyR2 PKA motif"

            # Save Mouse orthologs for CALVADOS-2 Suite C1-C3
            if "Mus musculus" in sp_name:
                # For Mouse Akap150 (613 aa brush), take representative 300-aa central octapeptide+brush window for equal-chain slab comparison AND full brush for grammar
                calv_seq = idr_seq if len(idr_seq) <= 350 else idr_seq[150:450]
                calvados_seqs[f"{gene}_Mouse_WT"] = {"gene": gene, "seq": calv_seq, "phospho_0idx": [], "source": f"{acc} ({sp_name}, len={len(calv_seq)})"}

            species_rows.append({
                "Gene": gene,
                "Species": sp_name,
                "UniProt": acc,
                "Full_Len": len(seq),
                "IDR_Range": f"{s_idx}-{e_idx}",
                "Delta_Q_pH74_to_64": round(m64["Q_net"] - m74["Q_net"], 2),
                "Motif_Note": note,
                **m74,
            })

    df_sp = pd.DataFrame(species_rows)
    df_sp.to_csv(OUT_DIR / "cv_cross_species_idr_grammar.csv", index=False)
    (DATA_DIR / "calvados_wave2_sequences.json").write_text(json.dumps(calvados_seqs, indent=2))

    print("=== WAVE 2 HUMAN VARIANTS & PTM/ISCHEMIA BIOPHYSICS ===")
    print(df_var[["Gene", "Condition", "len", "Q_net", "NCPR", "mean_lambda", "His_pct", "Arom_pct", "psi_Donnan_mV", "log10_csat_uM_proxy"]].to_string(index=False))
    print("\n=== WAVE 2 CROSS-SPECIES CARDIAC/HMGCR IDR CONSERVATION & DIVERGENCE ===")
    print(df_sp[["Gene", "Species", "UniProt", "Full_Len", "len", "Q_net", "NCPR", "Arg_frac_of_RK", "His_pct", "mean_lambda", "Delta_Q_pH74_to_64", "psi_Donnan_mV", "Motif_Note"]].to_string(index=False))


if __name__ == "__main__":
    main()
