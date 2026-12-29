#!/usr/bin/env python3
"""Wave 3 / Module 3A: Cross-Species & Human gnomAD / Somatic Nuclear Receptor
Oncology IDR Biophysics Audit (`MED1`, `ESR1`, `AR` / `AR-V7`, `FOXA1`, `NCOA3`).

Uses exact UniProtKB + Ensembl VEP (`GRCh38`, human default) verified coordinates
and Paper 1's exact polymer-physics engine (CALVADOS-2 lambda, Henderson-Hasselbalch
pH/PTM charges, FFT SCD, O(N) SHD, Das-Pappu kappa, Martin Omega_aro, Donnan psi)
across:
  - ER+ Breast Cancer (`MED1 Q15648`, `ESR1 P03372`):
      * Human WT basal (pH 7.4) & Warburg tumor acidosis (pH 6.4)
      * Verified MAPK/ERK phosphorylation on MED1 (pT1032, pS1156, pS1207, pT1215, pS1223, pS1302)
      * Verified CDK2/MAPK/CK2 endocrine-resistance phosphorylation on ESR1 AF-1 (pS104, pS106, pS118, pS167)
      * Verified gnomAD variants: MED1 p.S1167F (0.571% ASJ, rs150979306, +1 Phe sticker) &
        MED1 p.S1240G (2.804% AFR, rs35668211)
  - Prostate Cancer (`AR P10275`, `AR-V7 P10275-3`):
      * PolyQ repeat polymorphism (chrX:67545316:CAG[n]): 19Q (AFR modal, aggressive PCa),
        23Q (canonical ref), 24Q (EAS modal), 46Q (ClinVar VID:4890749 SBMA pathogenic)
      * Verified gnomAD variant: AR p.G216R (1.250% SAS, rs199554641, +1e triple-Arg patch)
      * AR TAU5+PolyG aromatic LLPS core (270-559, 9.0% Arom) WT vs. CRPC Ack1/Src/CSK +6pY
        (pY309, pY348, pY359, pY364, pY365, pY395)
      * AR-V7 cryptic exon 3 (CE3, +4e tail EKFRVGNCKHLKMTRP) LBD-deleted splice variant
  - Cross-species orthologs (Human, Rhesus, Dog, Mouse, Rat, Chicken, Zebrafish):
      * Highlighting Mouse Ar (P19091) total loss of N-terminal pos-58 PolyQ tract!
"""

from __future__ import annotations

import json
import math
import re
import sys
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd

ROOT = Path("/home/yorekms/.gemini/antigravity/scratch/llps-pragmatic-simulations/wave03_nuclear_receptor_oncology")
DATA_DIR = ROOT / "data"
UP_DIR = DATA_DIR / "uniprot"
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

# Verified Canonical Human Nuclear Receptor & Coactivator IDR Windows
HUMAN_NR_SCAFFOLDS = {
    "MED1": {
        "acc": "Q15648",
        "idr_start": 1020,
        "idr_end": 1320,
        "full_idr_range": (948, 1566),
        "role": "Mediator Subunit 1 Cationic Ser/Lys/His C-IDR (Klein Science 2020 Tamoxifen/MYC Super-Enhancer)",
        "phospho_sites": [1032, 1051, 1057, 1156, 1207, 1215, 1223, 1302],  # Verified UniProtKB MAPK/CDK sites in 1020-1320
    },
    "ESR1": {
        "acc": "P03372",
        "idr_start": 1,
        "idr_end": 184,
        "full_idr_range": (1, 184),
        "role": "Estrogen Receptor Alpha AF-1 Transactivation IDR (8.7% Arom; MAPK/CDK2 S104/106/118/167 Switch)",
        "phospho_sites": [104, 106, 118, 167],  # Verified UniProtKB CDK2/MAPK/CK2 endocrine-resistance sites
    },
    "AR_PolyQ_TAU1": {
        "acc": "P10275",
        "gene_orth": "AR",
        "idr_start": 1,
        "idr_end": 300,
        "full_idr_range": (1, 559),
        "role": "Androgen Receptor NTD-A (Pos 58-80 23Q PolyQ + TAU1 + G216R SAS + CDK9 S83)",
        "phospho_sites": [83, 96, 225, 258, 269],  # Verified UniProtKB CDK9/CSK/TNK2 sites
    },
    "AR_TAU5_PolyG": {
        "acc": "P10275",
        "gene_orth": "AR",
        "idr_start": 270,
        "idr_end": 559,
        "full_idr_range": (1, 559),
        "role": "Androgen Receptor NTD-B (TAU5 9.0% Arom LLPS Core + Pos 451-473 23G PolyG + Ack1/Src 6pY)",
        "phospho_sites": [309, 348, 359, 364, 365, 395],  # Verified UniProtKB CSK/TNK2 (Ack1) Tyr-phospho cluster
    },
    "FOXA1": {
        "acc": "P55317",
        "idr_start": 269,
        "idr_end": 472,
        "full_idr_range": (269, 472),
        "role": "Pioneer Factor FOXA1 C-Terminal IDR (ERa/AR Chromatin Co-Condensate Anchor)",
        "phospho_sites": [307, 331],
    },
    "NCOA3": {
        "acc": "Q9Y6Q9",
        "idr_start": 408,
        "idr_end": 798,
        "full_idr_range": (408, 798),
        "role": "SRC-3 / AIB1 Nuclear Receptor Coactivator Amplified in ER+ Breast & CRPC",
        "phospho_sites": [551, 569, 694, 728],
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


def load_human_seq(acc: str) -> str:
    d = json.loads((UP_DIR / f"{acc}_human.json").read_text())
    return clean_sequence(d["sequence"]["value"])


def mutate_1idx(seq: str, pos_1idx: int, ref: str, alt: str) -> str:
    assert seq[pos_1idx - 1] == ref, f"Expected {ref} at {pos_1idx}, found {seq[pos_1idx - 1]}"
    return seq[: pos_1idx - 1] + alt + seq[pos_1idx:]


def edit_ar_polyq(ar_seq: str, target_q: int) -> str:
    """Replace verified pos 58-80 (23Q) PolyQ tract in Human AR (P10275) with target_q Qs."""
    assert ar_seq[57:80] == "Q" * 23, f"AR 58-80 PolyQ mismatch: {ar_seq[57:80]}"
    assert ar_seq[56] == "L" and ar_seq[80] == "E", f"AR PolyQ flank mismatch: {ar_seq[55:83]}"
    return ar_seq[:57] + ("Q" * target_q) + ar_seq[80:]


def extract_homologous_idr(seq: str, ref_len: int, ref_start: int, ref_end: int) -> Tuple[str, int, int]:
    n = len(seq)
    s_idx = max(0, min(n - 10, int(round((ref_start - 1) / ref_len * n))))
    e_idx = max(s_idx + 20, min(n, int(round(ref_end / ref_len * n))))
    return seq[s_idx:e_idx], s_idx + 1, e_idx


def main() -> None:
    med1_full = load_human_seq("Q15648")
    esr1_full = load_human_seq("P03372")
    ar_full = load_human_seq("P10275")
    foxa1_full = load_human_seq("P55317")
    ncoa3_full = load_human_seq("Q9Y6Q9")
    arv7_full = clean_sequence(
        "".join(l.strip() for l in (UP_DIR / "P10275-3_AR_V7.fasta").read_text().splitlines() if not l.startswith(">"))
    )

    # Strict coordinate assertions (Zero Fabrication Rule)
    assert len(med1_full) == 1581 and med1_full[1166] == "S" and med1_full[1239] == "S"
    assert med1_full[1031] == "T" and med1_full[1155] == "S" and med1_full[1206] == "S" and med1_full[1214] == "T"
    assert len(esr1_full) == 595 and all(esr1_full[p - 1] == "S" for p in [104, 106, 118, 167])
    assert len(ar_full) == 920 and ar_full[215] == "G" and ar_full[57:80] == "Q" * 23 and ar_full[450:473] == "G" * 23
    assert all(ar_full[p - 1] == "Y" for p in [309, 348, 359, 364, 365, 395])
    assert len(arv7_full) == 644 and arv7_full[628:644] == "EKFRVGNCKHLKMTRP"

    # Extract canonical IDR segments
    med1_wt = med1_full[1019:1320]      # 301 aa (1020-1320), spans T1032..S1167..S1240..S1302
    med1_full_idr = med1_full[947:1566] # 619 aa (948-1566), full Klein C-IDR
    esr1_wt = esr1_full[0:184]          # 184 aa (1-184), AF-1 IDR
    ar_ntda_23q = ar_full[0:300]        # 300 aa (1-300), PolyQ 23Q + TAU1 + G216
    ar_ntda_19q = edit_ar_polyq(ar_full, 19)[0:296]  # 296 aa (exact homologous end at res 300)
    ar_ntda_24q = edit_ar_polyq(ar_full, 24)[0:301]  # 301 aa
    ar_ntda_46q = edit_ar_polyq(ar_full, 46)[0:323]  # 323 aa (ClinVar SBMA 46Q)
    ar_ntda_g216r = mutate_1idx(ar_full, 216, "G", "R")[0:300]
    ar_tau5_wt = ar_full[269:559]       # 290 aa (270-559), TAU5 9.0% Arom + 23G PolyG
    ar_v7_tau5_ce3 = ar_full[329:559] + arv7_full[628:644]  # 246 aa: TAU5+PolyG fused to +4e CE3 cryptic tail
    ar_v7_dbd_ce3 = arv7_full[549:644]  # 95 aa: DBD + CE3
    foxa1_wt = foxa1_full[268:472]
    ncoa3_wt = ncoa3_full[407:798]

    med1_s1167f = mutate_1idx(med1_full, 1167, "S", "F")[1019:1320]
    med1_s1240g = mutate_1idx(med1_full, 1240, "S", "G")[1019:1320]

    # Phospho 0-indexed coordinates inside windows
    med1_p_0idx = [p - 1020 for p in HUMAN_NR_SCAFFOLDS["MED1"]["phospho_sites"]]
    esr1_p_0idx = [p - 1 for p in HUMAN_NR_SCAFFOLDS["ESR1"]["phospho_sites"]]
    ar_tau5_6py_0idx = [p - 270 for p in HUMAN_NR_SCAFFOLDS["AR_TAU5_PolyG"]["phospho_sites"]]
    ar_ntda_p_0idx = [p - 1 for p in HUMAN_NR_SCAFFOLDS["AR_PolyQ_TAU1"]["phospho_sites"]]

    # 1. Human WT, Acidosis, Phosphorylation, PolyQ, Splice & gnomAD Variant Table
    human_conditions = [
        ("MED1", "Human_WT_Core_pH74", "Q15648", "1020-1320", "Ref", med1_wt, 7.4, []),
        ("MED1", "Human_WT_Core_Acidosis_pH64", "Q15648", "1020-1320", "Warburg Tumor pH 6.4", med1_wt, 6.4, []),
        ("MED1", "Human_WT_Full_CIDR_pH74", "Q15648", "948-1566", "Klein Science 2020 full IDR", med1_full_idr, 7.4, []),
        ("MED1", "Human_MAPK_CDK_8pST", "Q15648", "1020-1320", "Verified T1032/S1156/S1207/T1215/S1223/S1302", med1_wt, 7.4, med1_p_0idx),
        ("MED1", "gnomAD_p.S1167F_ASJ", "Q15648 (ENST00000300651)", "1020-1320", "rs150979306: 0.571% ASJ / 0.445% FIN vs 0% EAS (+1 Phe)", med1_s1167f, 7.4, []),
        ("MED1", "gnomAD_p.S1240G_AFR", "Q15648 (ENST00000300651)", "1020-1320", "rs35668211: 2.804% AFR vs 0% SAS/FIN/ASJ", med1_s1240g, 7.4, []),
        ("ESR1", "Human_AF1_WT_pH74", "P03372", "1-184", "Ref ERa AF-1 (8.7% Arom)", esr1_wt, 7.4, []),
        ("ESR1", "Human_AF1_Acidosis_pH64", "P03372", "1-184", "Warburg Tumor pH 6.4", esr1_wt, 6.4, []),
        ("ESR1", "Human_AF1_CDK2_MAPK_4pS", "P03372", "1-184", "Endocrine-resistance S104/S106/S118/S167", esr1_wt, 7.4, esr1_p_0idx),
        ("AR", "Human_NTD_Full_23Q_pH74", "P10275", "1-559", "Ref full NTD (23Q + TAU1 + TAU5 + 23G)", ar_full[0:559], 7.4, []),
        ("AR", "Human_NTD_A_23Q_Ref_pH74", "P10275", "1-300", "Ref 23Q PolyQ+TAU1 (EUR modal)", ar_ntda_23q, 7.4, []),
        ("AR", "Human_NTD_A_19Q_AFR", "P10275", "1-296 (19Q)", "AFR modal 19Q (higher PCa risk & transactivation)", ar_ntda_19q, 7.4, []),
        ("AR", "Human_NTD_A_24Q_EAS", "P10275", "1-301 (24Q)", "EAS modal 24Q (lower PCa incidence)", ar_ntda_24q, 7.4, []),
        ("AR", "Human_NTD_A_46Q_SBMA_ClinVar", "P10275", "1-323 (46Q)", "ClinVar VID:4890749 Pathogenic SBMA/Kennedy", ar_ntda_46q, 7.4, []),
        ("AR", "gnomAD_p.G216R_SAS", "P10275 (ENST00000374690)", "1-300", "rs199554641: 1.250% SAS vs 0% AMR/FIN/ASJ (+1e Arg)", ar_ntda_g216r, 7.4, []),
        ("AR", "Human_NTD_A_CDK9_5pSY", "P10275", "1-300", "CDK9 S83/S96 + CSK Y225/Y269 + S258", ar_ntda_23q, 7.4, ar_ntda_p_0idx),
        ("AR", "Human_TAU5_PolyG_WT_pH74", "P10275", "270-559", "Basu/Xie TAU5 9.0% Arom LLPS core + 23G", ar_tau5_wt, 7.4, []),
        ("AR", "Human_TAU5_PolyG_Acidosis_pH64", "P10275", "270-559", "Warburg Tumor pH 6.4", ar_tau5_wt, 6.4, []),
        ("AR", "Human_TAU5_CRPC_Ack1_6pY", "P10275", "270-559", "CRPC Ack1/Src/CSK Y309/348/359/364/365/395", ar_tau5_wt, 7.4, ar_tau5_6py_0idx),
        ("AR_V7", "Human_ARV7_TAU5_CE3_Fusion", "P10275-3", "330-559+CE3(16aa)", "CRPC LBD-deleted splice variant (+4e CE3 tail)", ar_v7_tau5_ce3, 7.4, []),
        ("AR_V7", "Human_ARV7_DBD_CE3_Tail", "P10275-3", "550-644", "DBD + 16aa CE3 cationic anchor (Q=+10e)", ar_v7_dbd_ce3, 7.4, []),
        ("FOXA1", "Human_CTail_WT_pH74", "P55317", "269-472", "Pioneer factor C-IDR co-condensate anchor", foxa1_wt, 7.4, []),
        ("NCOA3", "Human_SRC3_IDR_WT_pH74", "Q9Y6Q9", "408-798", "SRC-3/AIB1 coactivator IDR (ER+/CRPC)", ncoa3_wt, 7.4, []),
    ]

    h_rows = []
    for gene, cond, iso, rng, af, seq, ph, pidx in human_conditions:
        m = compute_idr_metrics(seq, ph=ph, phospho_0idx=pidx)
        h_rows.append({
            "Gene": gene,
            "Condition": cond,
            "Isoform_Source": iso,
            "IDR_Range": rng,
            "Clin_AF": af,
            **m,
        })
    df_human = pd.DataFrame(h_rows)
    df_human.to_csv(OUT_DIR / "nr_human_variants_idr_biophysics.csv", index=False)

    # 2. Cross-Species Ortholog Grammar Table (7 Species)
    species_map = {
        9606: "Human",
        9544: "Rhesus",
        9615: "Dog",
        10090: "Mouse",
        10116: "Rat",
        9031: "Chicken",
        7955: "Zebrafish",
    }
    orth_targets = [
        ("MED1", "MED1", 1581, 1020, 1320),
        ("ESR1", "ESR1", 595, 1, 184),
        ("AR_PolyQ_TAU1", "AR", 920, 1, 300),
        ("AR_TAU5_PolyG", "AR", 920, 270, 559),
        ("FOXA1", "FOXA1", 472, 269, 472),
        ("NCOA3", "NCOA3", 1424, 408, 798),
    ]

    sp_rows = []
    mouse_seqs: Dict[str, str] = {}
    for label, gene_file, ref_len, r_start, r_end in orth_targets:
        df_o = pd.read_csv(UP_DIR / f"{gene_file}_orthologs.tsv", sep="\t")
        df_o["is_rev"] = (df_o["Reviewed"].astype(str).str.lower() == "reviewed").astype(int)
        # Filter out short fragments (<70% of human length) unless no full length exists
        for tax_id, sp_name in species_map.items():
            sub = df_o[df_o["Organism (ID)"] == tax_id].copy()
            if sub.empty:
                continue
            full_sub = sub[sub["Length"] >= 0.70 * ref_len]
            if not full_sub.empty:
                sub = full_sub
            best = sub.sort_values(["is_rev", "Length"], ascending=[False, False]).iloc[0]
            full_seq = clean_sequence(str(best["Sequence"]))
            # Exact human canonical override for 9606
            if tax_id == 9606:
                acc_h = {"MED1": "Q15648", "ESR1": "P03372", "AR": "P10275", "FOXA1": "P55317", "NCOA3": "Q9Y6Q9"}[gene_file]
                full_seq = load_human_seq(acc_h)
                acc = acc_h
            else:
                acc = str(best["Entry"])

            idr_seq, s1, e1 = extract_homologous_idr(full_seq, ref_len, r_start, r_end)
            if sp_name == "Mouse":
                mouse_seqs[label] = idr_seq
            m74 = compute_idr_metrics(idr_seq, ph=7.4)
            m64 = compute_idr_metrics(idr_seq, ph=6.4)
            dq = round(m64["Q_net"] - m74["Q_net"], 2)

            note = ""
            if label == "AR_PolyQ_TAU1":
                qruns = [(m.start() + 1, len(m.group())) for m in re.finditer(r"Q{4,}", idr_seq)]
                max_q = max([ln for _, ln in qruns], default=0)
                pos58_q = [ln for pos, ln in qruns if 40 <= pos <= 95]
                if pos58_q:
                    note = f"N-term PolyQ={pos58_q[0]}Q (runs={qruns})"
                elif qruns:
                    note = f"NO pos-58 PolyQ! Shifted downstream (runs={qruns})"
                else:
                    note = "Zero PolyQ tract (max Q-run <4)"
            elif label == "MED1" and sp_name in ("Human", "Mouse", "Rat"):
                note = f"Cationic C-IDR Q={m74['Q_net']:+.1f}e, His={m74['His_pct']:.1f}%"

            sp_rows.append({
                "Gene": label,
                "Species": sp_name,
                "UniProt": acc,
                "Full_Len": len(full_seq),
                "IDR_Range": f"{s1}-{e1}",
                "Delta_Q_pH74_to_64": dq,
                "Motif_Note": note,
                **m74,
            })

    df_sp = pd.DataFrame(sp_rows)
    df_sp.to_csv(OUT_DIR / "nr_cross_species_idr_grammar.csv", index=False)

    # 3. Export exact verified sequences for Module 3D CALVADOS-2 Slab MD (18 Slabs)
    calv_seqs = {
        "MED1_Human_WT": {"seq": med1_wt, "phospho_0idx": [], "note": "Q15648 1020-1320 (301 aa, Q=+31.0e)"},
        "MED1_p.S1167F_ASJ": {"seq": med1_s1167f, "phospho_0idx": [], "note": "rs150979306 0.571% ASJ (+1 Phe)"},
        "MED1_p.S1240G_AFR": {"seq": med1_s1240g, "phospho_0idx": [], "note": "rs35668211 2.804% AFR"},
        "ESR1_AF1_Human_WT": {"seq": esr1_wt, "phospho_0idx": [], "note": "P03372 1-184 (184 aa, 8.7% Arom)"},
        "ESR1_AF1_Phospho_4pS": {"seq": esr1_wt, "phospho_0idx": esr1_p_0idx, "note": "CDK2/MAPK/CK2 S104/106/118/167"},
        "AR_NTD_23Q_Human_WT": {"seq": ar_ntda_23q, "phospho_0idx": [], "note": "P10275 1-300 canonical 23Q"},
        "AR_NTD_19Q_AFR": {"seq": ar_ntda_19q, "phospho_0idx": [], "note": "AFR modal 19Q (aggressive PCa)"},
        "AR_NTD_24Q_EAS": {"seq": ar_ntda_24q, "phospho_0idx": [], "note": "EAS modal 24Q"},
        "AR_NTD_46Q_SBMA": {"seq": ar_ntda_46q, "phospho_0idx": [], "note": "ClinVar VID:4890749 46Q SBMA"},
        "AR_NTD_G216R_SAS": {"seq": ar_ntda_g216r, "phospho_0idx": [], "note": "rs199554641 1.250% SAS (+1e Arg)"},
        "AR_NTD_Mouse_WT": {"seq": mouse_seqs["AR_PolyQ_TAU1"], "phospho_0idx": [], "note": "Mouse P19091 homologous NTD (NO pos-58 PolyQ!)"},
        "AR_TAU5_Human_WT": {"seq": ar_tau5_wt, "phospho_0idx": [], "note": "P10275 270-559 (9.0% Arom + 23G)"},
        "AR_TAU5_CRPC_6pY": {"seq": ar_tau5_wt, "phospho_0idx": ar_tau5_6py_0idx, "note": "Ack1/Src/CSK 6pY CRPC hyperphospho"},
        "AR_V7_TAU5_CE3": {"seq": ar_v7_tau5_ce3, "phospho_0idx": [], "note": "AR-V7 330-559 + 16aa CE3 (+4e tail)"},
    }
    (DATA_DIR / "calvados_wave3_sequences.json").write_text(json.dumps(calv_seqs, indent=2))

    print("=== MODULE 3A COMPLETE ===")
    print(f"Human conditions ({len(df_human)} rows):")
    print(df_human[["Gene", "Condition", "len", "pH", "Q_net", "Arom_pct", "QN_pct", "His_pct", "psi_Donnan_mV", "log10_csat_uM_proxy"]].to_string(index=False))
    print(f"\nCross-species AR_PolyQ_TAU1 & MED1 highlights ({len(df_sp)} total rows):")
    print(df_sp[df_sp["Gene"].isin(["MED1", "ESR1", "AR_PolyQ_TAU1", "AR_TAU5_PolyG"])][["Gene", "Species", "UniProt", "Full_Len", "Q_net", "QN_pct", "Arom_pct", "psi_Donnan_mV", "Motif_Note"]].to_string(index=False))


if __name__ == "__main__":
    main()
