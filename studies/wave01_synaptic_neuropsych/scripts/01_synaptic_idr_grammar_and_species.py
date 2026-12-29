#!/usr/bin/env python3
"""Wave 1 / Module 1A: Cross-Species & Human gnomAD Synaptic IDR Grammar Audit.

Uses Paper 1's exact polymer-physics descriptors (CALVADOS-2 lambda, Henderson-
Hasselbalch pH/PTM charges, exact FFT SCD, exact O(N) SHD, Das-Pappu kappa,
Martin Omega_aro) on real UniProtKB and Ensembl isoform sequences across:
  - 5 core synaptic condensate scaffolds: SYN1, DLG4 (PSD-95), SYNGAP1, GPHN, SHANK3
  - Cross-species orthologs: Human, Mouse, Rat, Zebrafish, Frog, Chicken, Fruit fly
  - All in-IDR human gnomAD variants from Paper 2 (including splice-isoform-restricted
    variants DLG4 ENST00000485100 p.H270R and GPHN ENST00000903922 p.N280S)
  - Exact PTM/pH gating sweeps (pH 6.4 synaptic/terminal acidosis vs pH 7.4 basal;
    CaMKII/PKA/PLK2 phosphorylation states)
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

ROOT = Path("/home/yorekms/.gemini/antigravity/scratch/llps-pragmatic-simulations/wave01_synaptic_cad_condensates")
DATA_DIR = ROOT / "data"
OUT_DIR = ROOT / "results"
OUT_DIR.mkdir(parents=True, exist_ok=True)

# Import exact Paper 1 polymer physics primitives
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

# Canonical Human IDR boundaries (verified from Paper 2 AFDB v6 audit + UniProtKB disordered features)
HUMAN_SCAFFOLDS = {
    "SYN1": {
        "acc": "P17600",
        "idr_start": 420,
        "idr_end": 683,
        "role": "Presynaptic SV Cluster LLPS (Arg-rich, CaMKII-dispersed)",
        "key_ptms_in_idr": [427, 432, 436, 438, 551, 553, 568, 605, 663, 665, 683],
        "camkii_sites": [568, 605],  # Canonical CaMKII Sites 2 & 3 (plus Site 1 S9 in N-term)
        "pdpk1_camkii_set": [551, 568, 605],
    },
    "DLG4": {
        "acc": "P78352",
        "idr_start": 245,
        "idr_end": 309,
        "role": "Excitatory PSD PDZ2-PDZ3 Linker IDR (Aromatic-polyanionic)",
        "key_ptms_in_idr": [295],
        "camkii_sites": [295],
        "pdpk1_camkii_set": [295],
    },
    "SYNGAP1": {
        "acc": "Q96PV0",
        "idr_start": 728,
        "idr_end": 1190,
        "role": "Excitatory PSD Co-Condensate Driver (with PSD-95; PLK2/CaMKII-gated)",
        "key_ptms_in_idr": [752, 766, 780, 823, 825, 828, 836, 840, 842, 876, 892, 895, 898, 985, 1114, 1118, 1121],
        "camkii_sites": [1114, 1118, 1121],
        "pdpk1_camkii_set": [836, 840, 842, 895, 1114, 1118, 1121],
    },
    "GPHN": {
        "acc": "Q9NQX3",
        "idr_start": 174,
        "idr_end": 305,
        "role": "Inhibitory GABA_A/GlyR Postsynaptic C-Linker IDR (Polyanionic polar)",
        "key_ptms_in_idr": [188, 194, 198, 200, 262, 265, 266, 268, 270, 305],
        "camkii_sites": [268, 270, 305],
        "pdpk1_camkii_set": [188, 194, 200, 268, 270, 305],
    },
    "SHANK3": {
        "acc": "Q9BYB0",
        "idr_start": 1192,
        "idr_end": 1736,
        "role": "Excitatory PSD Deep Master Scaffold IDR (Zn2+/PKA-gated)",
        "key_ptms_in_idr": [1204, 1208, 1233, 1237, 1240, 1309, 1328, 1495, 1585, 1596],
        "camkii_sites": [1233, 1237, 1240, 1585],
        "pdpk1_camkii_set": [1204, 1208, 1233, 1237, 1240, 1309, 1328, 1495, 1585, 1596],
    },
}


def compute_idr_metrics(seq: str, ph: float = 7.4, phospho_positions_0idx: List[int] | None = None) -> Dict[str, float]:
    """Compute comprehensive sequence-grammar & thermodynamic LLPS proxy metrics."""
    s = clean_sequence(seq)
    n = len(s)
    if n == 0:
        return {}
    q = compute_charge_vector(s, ph=ph, phospho_frac=0.0)
    if phospho_positions_0idx:
        q_p = -1.0 - 1.0 / (1.0 + 10.0 ** (6.10 - ph))
        for idx in phospho_positions_0idx:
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
    if phospho_positions_0idx:
        for idx in phospho_positions_0idx:
            if 0 <= idx < n:
                lam[idx] = 0.05  # hydrophilic phosphorylated Ser/Thr bead

    mean_lam = float(np.mean(lam))
    n_arg = s.count("R")
    n_lys = s.count("K")
    arg_frac = n_arg / max(1, n_arg + n_lys)
    arom_pct = 100.0 * sum(s.count(a) for a in "FYW") / n
    his_pct = 100.0 * s.count("H") / n
    pro_pct = 100.0 * s.count("P") / n
    qn_pct = 100.0 * (s.count("Q") + s.count("N")) / n
    gly_pct = 100.0 * s.count("G") / n
    mw_kda = sum(AA_MW.get(a, 110.0) for a in s) / 1000.0

    # Empirical mean-field LLPS driving score (CALVADOS-2 sticker + SCD + arom - net-charge repulsion)
    # Calibrated qualitatively to Tesei & Lindorff-Larsen (2023) & Paper 1 log10(c_sat_uM) scaling:
    # Higher mean_lam, more negative SCD (blocky polyampholyte), higher N -> lower c_sat (stronger LLPS)
    # Higher |NCPR|^2 -> electrostatic self-repulsion raises c_sat (unless counter-partner/RNA/membrane present)
    chi_eff = 2.65 * mean_lam + 0.012 * arom_pct - 0.035 * scd - 3.8 * (ncpr ** 2)
    log10_csat_proxy_uM = 4.20 - 2.35 * chi_eff - 0.55 * math.log10(max(20, n) / 100.0)

    # Approximate internal Donnan potential (mV) at C_dense ~ 150 mg/mL, I = 150 mM
    # c_fixed_charge (M) ~ (150 g/L / MW_res_avg 110 Da) * NCPR = 1.36 M * NCPR
    c_fix = 1.36 * ncpr
    c_salt = 0.150
    psi_donnan_mv = 26.71 * math.asinh(c_fix / (2.0 * c_salt))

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
        "Gly_pct": round(gly_pct, 2),
        "DasPappu": das_pappu_region(fcr, ncpr),
        "psi_Donnan_mV": round(psi_donnan_mv, 1),
        "log10_csat_uM_proxy": round(log10_csat_proxy_uM, 2),
    }


def extract_homologous_idr(seq: str, ref_len: int, ref_start: int, ref_end: int) -> Tuple[str, int, int]:
    """Extract proportionally aligned IDR window on an ortholog sequence."""
    n = len(seq)
    s_frac = (ref_start - 1) / ref_len
    e_frac = ref_end / ref_len
    s_idx = max(0, min(n - 10, int(round(s_frac * n))))
    e_idx = max(s_idx + 20, min(n, int(round(e_frac * n))))
    return seq[s_idx:e_idx], s_idx + 1, e_idx


def main() -> None:
    uniprot_dir = DATA_DIR / "uniprot"
    human_seqs: Dict[str, str] = {}
    for gene, cfg in HUMAN_SCAFFOLDS.items():
        d = json.load(open(uniprot_dir / f"human_{cfg['acc']}.json"))
        human_seqs[gene] = d["sequence"]["value"]

    # 1. Human Baseline + pH 6.4 Acidosis + Phospho-Switch + gnomAD Variant Biophysics
    variant_rows = []
    # Load splice-isoform sequences verified by Ensembl VEP
    dlg4_iso_seq = "".join(l.strip() for l in open(uniprot_dir / "DLG4_ENST00000485100.fasta") if not l.startswith(">"))
    gphn_iso_seq = "".join(l.strip() for l in open(uniprot_dir / "GPHN_ENST00000903922.fasta") if not l.startswith(">"))

    # Save exact IDR sequences for Module 1D (CALVADOS-2 MD)
    calvados_seqs: Dict[str, Dict] = {}

    for gene, cfg in HUMAN_SCAFFOLDS.items():
        full = human_seqs[gene]
        s0, e0 = cfg["idr_start"], cfg["idr_end"]
        idr = full[s0 - 1 : e0]

        # Basal pH 7.4
        m74 = compute_idr_metrics(idr, ph=7.4)
        variant_rows.append({"Gene": gene, "Condition": "Human_WT_pH7.4", "Isoform_Source": cfg["acc"], "IDR_Range": f"{s0}-{e0}", "Clin_AF": "WT", **m74})
        # Activity-induced synaptic acidosis pH 6.4
        m64 = compute_idr_metrics(idr, ph=6.4)
        variant_rows.append({"Gene": gene, "Condition": "Human_WT_pH6.4_Acidosis", "Isoform_Source": cfg["acc"], "IDR_Range": f"{s0}-{e0}", "Clin_AF": "WT_pH6.4", **m64})
        # Canonical kinase-gated phospho state
        p_idx = [p - s0 for p in cfg["pdpk1_camkii_set"] if s0 <= p <= e0]
        m_ph = compute_idr_metrics(idr, ph=7.4, phospho_positions_0idx=p_idx)
        variant_rows.append({"Gene": gene, "Condition": f"Human_Phospho_{len(p_idx)}pS_pH7.4", "Isoform_Source": cfg["acc"], "IDR_Range": f"{s0}-{e0}", "Clin_AF": f"+{len(p_idx)}pS", **m_ph})

        calvados_seqs[f"{gene}_Human_WT"] = {"gene": gene, "seq": idr, "phospho_0idx": [], "source": f"{cfg['acc']}:{s0}-{e0}"}
        calvados_seqs[f"{gene}_Human_Phospho"] = {"gene": gene, "seq": idr, "phospho_0idx": p_idx, "source": f"{cfg['acc']}:{s0}-{e0} +{len(p_idx)}pS"}

    # Exact gnomAD human variants (verified residues!)
    # A. SYN1 p.T567A (rs200533370, 4.739% AFR) & p.H433Y (rs41298474, 1.367% ASJ) on canonical P17600 (420-683)
    syn1_idr = human_seqs["SYN1"][419:683]
    assert syn1_idr[567 - 420] == "T" and syn1_idr[568 - 420] == "S"
    assert syn1_idr[433 - 420] == "H"

    syn1_t567a = syn1_idr[: 567 - 420] + "A" + syn1_idr[567 - 420 + 1 :]
    syn1_h433y = syn1_idr[: 433 - 420] + "Y" + syn1_idr[433 - 420 + 1 :]
    # Also model T567A impairing CaMKII Site 2 (S568) phosphorylation (only S551 & S605 phosphorylated vs S551+S568+S605)
    for label, seq_v, ph, p_sites, af in [
        ("SYN1_p.T567A_pH7.4", syn1_t567a, 7.4, [], "AFR 4.74% / FIN 0.0% (rs200533370; -1 to CaMKII S568!)"),
        ("SYN1_p.T567A_ImpairedS568_2pS", syn1_t567a, 7.4, [551 - 420, 605 - 420], "AFR 4.74% (loss of S568 CaMKII switch)"),
        ("SYN1_p.H433Y_pH7.4", syn1_h433y, 7.4, [], "ASJ 1.37% / FIN 0.0% (rs41298474; His->Tyr sticker)"),
        ("SYN1_p.H433Y_pH6.4_Acidosis", syn1_h433y, 6.4, [], "ASJ 1.37% (blunts pH 6.4 protonation)"),
    ]:
        m = compute_idr_metrics(seq_v, ph=ph, phospho_positions_0idx=p_sites)
        variant_rows.append({"Gene": "SYN1", "Condition": label, "Isoform_Source": "P17600", "IDR_Range": "420-683", "Clin_AF": af, **m})

    calvados_seqs["SYN1_Human_T567A"] = {"gene": "SYN1", "seq": syn1_t567a, "phospho_0idx": [], "source": "P17600:420-683 T567A"}
    calvados_seqs["SYN1_Human_T567A_2pS"] = {"gene": "SYN1", "seq": syn1_t567a, "phospho_0idx": [551 - 420, 605 - 420], "source": "P17600:420-683 T567A +S551/S605"}
    calvados_seqs["SYN1_Human_H433Y"] = {"gene": "SYN1", "seq": syn1_h433y, "phospho_0idx": [], "source": "P17600:420-683 H433Y"}

    # B. SYNGAP1 p.A1045G (2.70% EAS) & p.I1115T (2.54% EAS, +1 to pS1114!) on canonical Q96PV0 (728-1190)
    sg_idr = human_seqs["SYNGAP1"][727:1190]
    assert sg_idr[1045 - 728] == "A" and sg_idr[1115 - 728] == "I" and sg_idr[1114 - 728] == "S"
    sg_a1045g = sg_idr[: 1045 - 728] + "G" + sg_idr[1045 - 728 + 1 :]
    sg_i1115t = sg_idr[: 1115 - 728] + "T" + sg_idr[1115 - 728 + 1 :]
    # Sub-window (930-1190, 261 aa) containing the disordered C-tail + both EAS variants + pS1114/1118/1121 for fast CALVADOS co-slab with DLG4
    sg_ctail_wt = human_seqs["SYNGAP1"][929:1190]
    sg_ctail_i1115t = sg_ctail_wt[: 1115 - 930] + "T" + sg_ctail_wt[1115 - 930 + 1 :]
    sg_ctail_a1045g = sg_ctail_wt[: 1045 - 930] + "G" + sg_ctail_wt[1045 - 930 + 1 :]

    for label, seq_v, p_sites, af in [
        ("SYNGAP1_p.A1045G_pH7.4", sg_a1045g, [], "EAS 2.70% / FIN 0.0% (rs139759084)"),
        ("SYNGAP1_p.I1115T_pH7.4", sg_i1115t, [], "EAS 2.54% / AFR 0.24% (rs191549504; +1 to pS1114!)"),
        ("SYNGAP1_p.I1115T_GainPhosphoT1115", sg_i1115t, [1114 - 728, 1115 - 728, 1118 - 728, 1121 - 728], "EAS 2.54% (neo-pT1115 inside pS1114-1121 cluster)"),
    ]:
        m = compute_idr_metrics(seq_v, ph=7.4, phospho_positions_0idx=p_sites)
        variant_rows.append({"Gene": "SYNGAP1", "Condition": label, "Isoform_Source": "Q96PV0", "IDR_Range": "728-1190", "Clin_AF": af, **m})

    calvados_seqs["SYNGAP1_Ctail_WT"] = {"gene": "SYNGAP1", "seq": sg_ctail_wt, "phospho_0idx": [], "source": "Q96PV0:930-1190 WT"}
    calvados_seqs["SYNGAP1_Ctail_I1115T"] = {"gene": "SYNGAP1", "seq": sg_ctail_i1115t, "phospho_0idx": [], "source": "Q96PV0:930-1190 I1115T"}
    calvados_seqs["SYNGAP1_Ctail_I1115T_4pST"] = {"gene": "SYNGAP1", "seq": sg_ctail_i1115t, "phospho_0idx": [1114 - 930, 1115 - 930, 1118 - 930, 1121 - 930], "source": "Q96PV0:930-1190 I1115T +4pST"}
    calvados_seqs["SYNGAP1_Ctail_A1045G"] = {"gene": "SYNGAP1", "seq": sg_ctail_a1045g, "phospho_0idx": [], "source": "Q96PV0:930-1190 A1045G"}

    # C. Splice-isoform-restricted variants verified via Ensembl VEP!
    # DLG4 ENST00000485100 (C-terminal disordered linker 200-296 containing H270)
    dlg4_iso_idr = dlg4_iso_seq[199:296]
    assert dlg4_iso_idr[270 - 200] == "H"
    dlg4_iso_h270r = dlg4_iso_idr[: 270 - 200] + "R" + dlg4_iso_idr[270 - 200 + 1 :]
    for label, seq_v, ph, af in [
        ("DLG4_Isoform_WT_pH7.4", dlg4_iso_idr, 7.4, "ENST00000485100:200-296 WT (splice-specific)"),
        ("DLG4_Isoform_p.H270R_pH7.4", dlg4_iso_h270r, 7.4, "ASJ 0.69% / EAS 0.0% (rs183574494; +1e Arg gain)"),
        ("DLG4_Isoform_WT_pH6.4", dlg4_iso_idr, 6.4, "ENST00000485100 WT acidosis"),
        ("DLG4_Isoform_p.H270R_pH6.4", dlg4_iso_h270r, 6.4, "ASJ 0.69% acidosis (loses His pH-gating)"),
    ]:
        m = compute_idr_metrics(seq_v, ph=ph)
        variant_rows.append({"Gene": "DLG4_iso", "Condition": label, "Isoform_Source": "ENST00000485100", "IDR_Range": "200-296", "Clin_AF": af, **m})

    calvados_seqs["DLG4_Iso_WT"] = {"gene": "DLG4", "seq": dlg4_iso_idr, "phospho_0idx": [], "source": "ENST00000485100:200-296 WT"}
    calvados_seqs["DLG4_Iso_H270R"] = {"gene": "DLG4", "seq": dlg4_iso_h270r, "phospho_0idx": [], "source": "ENST00000485100:200-296 H270R"}

    # GPHN ENST00000903922 (C3/C4 splice-cassette C-linker 174-351 containing N280)
    gphn_iso_idr = gphn_iso_seq[173:351]
    assert gphn_iso_idr[280 - 174] == "N"
    gphn_iso_n280s = gphn_iso_idr[: 280 - 174] + "S" + gphn_iso_idr[280 - 174 + 1 :]
    for label, seq_v, p_sites, af in [
        ("GPHN_C3C4_Iso_WT_pH7.4", gphn_iso_idr, [], "ENST00000903922:174-351 WT (C3/C4 cassette)"),
        ("GPHN_C3C4_p.N280S_pH7.4", gphn_iso_n280s, [], "AMR 1.10% / EAS 0.02% (rs41285470; neo-Ser next to YSHHST)"),
        ("GPHN_C3C4_p.N280S_PhosphoS280", gphn_iso_n280s, [280 - 174], "AMR 1.10% (if neo-S280 phosphorylated: -2e)"),
    ]:
        m = compute_idr_metrics(seq_v, ph=7.4, phospho_positions_0idx=p_sites)
        variant_rows.append({"Gene": "GPHN_iso", "Condition": label, "Isoform_Source": "ENST00000903922", "IDR_Range": "174-351", "Clin_AF": af, **m})

    calvados_seqs["GPHN_Iso_WT"] = {"gene": "GPHN", "seq": gphn_iso_idr, "phospho_0idx": [], "source": "ENST00000903922:174-351 WT"}
    calvados_seqs["GPHN_Iso_N280S"] = {"gene": "GPHN", "seq": gphn_iso_n280s, "phospho_0idx": [], "source": "ENST00000903922:174-351 N280S"}

    df_var = pd.DataFrame(variant_rows)
    df_var.to_csv(OUT_DIR / "synaptic_human_variants_idr_biophysics.csv", index=False)

    # 2. Cross-Species Ortholog IDR Grammar Comparison (Human vs Mouse/Rat/Zebrafish/Frog/Chicken/Fly)
    # Verified canonical accessions per species (explicitly excluding false-alias LLGL1 for DLG4!)
    selected_orthologs = {
        "SYN1": [
            ("Homo sapiens", "P17600"),
            ("Mus musculus", "O88935"),
            ("Rattus norvegicus", "P09951"),
            ("Xenopus tropicalis", "A0A803JPA3"),
            ("Danio rerio", "B0UXI4"),
            ("Drosophila melanogaster", "Q9VNY2"),
        ],
        "DLG4": [
            ("Homo sapiens", "P78352"),
            ("Mus musculus", "Q62108"),
            ("Rattus norvegicus", "P31016"),
            ("Xenopus tropicalis", "A0A8J1J8R1"),
            ("Danio rerio", "Q6R005"),
        ],
        "SYNGAP1": [
            ("Homo sapiens", "Q96PV0"),
            ("Mus musculus", "F6SEU4"),
            ("Rattus norvegicus", "Q9QUH6"),
            ("Xenopus tropicalis", "A0A8J1IRI8"),
        ],
        "GPHN": [
            ("Homo sapiens", "Q9NQX3"),
            ("Mus musculus", "Q8BUV3"),
            ("Rattus norvegicus", "Q03555"),
            ("Gallus gallus", "Q9PW38"),
            ("Xenopus tropicalis", "A0A8J0SVT1"),
        ],
        "SHANK3": [
            ("Homo sapiens", "Q9BYB0"),
            ("Mus musculus", "Q4ACU6"),
            ("Rattus norvegicus", "Q9JLU4"),
            ("Gallus gallus", "A0A8V0XTB5"),
            ("Xenopus tropicalis", "A0A6I8RN81"),
            ("Drosophila melanogaster", "A1Z9K8"),
        ],
    }

    species_rows = []
    for gene, pairs in selected_orthologs.items():
        tsv_rows = {r["Entry"]: r for r in csv.DictReader(open(uniprot_dir / f"orthologs_{gene}.tsv"), delimiter="\t")}
        cfg = HUMAN_SCAFFOLDS[gene]
        ref_len = len(human_seqs[gene])
        human_idr_seq = human_seqs[gene][cfg["idr_start"] - 1 : cfg["idr_end"]]

        for sp_name, acc in pairs:
            if acc == cfg["acc"]:
                seq = human_seqs[gene]
                idr_seq = human_idr_seq
                s_idx, e_idx = cfg["idr_start"], cfg["idr_end"]
            else:
                if acc not in tsv_rows:
                    continue
                seq = tsv_rows[acc]["Sequence"]
                idr_seq, s_idx, e_idx = extract_homologous_idr(seq, ref_len, cfg["idr_start"], cfg["idr_end"])

            m74 = compute_idr_metrics(idr_seq, ph=7.4)
            m64 = compute_idr_metrics(idr_seq, ph=6.4)
            # Check conservation of exact human gnomAD motif for SYN1
            motif_note = ""
            if gene == "SYN1":
                has_rqtsv = "RQTSV" in idr_seq
                has_rqas = "RQASI" in idr_seq or "RQASV" in idr_seq
                motif_note = "RQTSV (Human-derived Thr567)" if has_rqtsv else ("RQASI (Ancestral Ala567 = Human AFR T567A!)" if has_rqas else "Divergent S568 motif")
                if sp_name in ("Mus musculus", "Danio rerio"):
                    tag = "Mouse" if "Mus" in sp_name else "Zebrafish"
                    calvados_seqs[f"SYN1_{tag}_WT"] = {"gene": "SYN1", "seq": idr_seq, "phospho_0idx": [], "source": f"{acc}:{s_idx}-{e_idx} ({sp_name})"}
            if gene == "GPHN" and sp_name == "Mus musculus":
                calvados_seqs["GPHN_Mouse_WT"] = {"gene": "GPHN", "seq": idr_seq, "phospho_0idx": [], "source": f"{acc}:{s_idx}-{e_idx} ({sp_name})"}
            if gene == "SYNGAP1" and sp_name == "Mus musculus":
                # Homologous mouse C-tail (proportional to 930-1190)
                ms_ctail, ms_s, ms_e = extract_homologous_idr(seq, ref_len, 930, 1190)
                calvados_seqs["SYNGAP1_Mouse_Ctail"] = {"gene": "SYNGAP1", "seq": ms_ctail, "phospho_0idx": [], "source": f"{acc}:{ms_s}-{ms_e} ({sp_name})"}

            species_rows.append({
                "Gene": gene,
                "Species": sp_name,
                "UniProt": acc,
                "Full_Len": len(seq),
                "IDR_Range": f"{s_idx}-{e_idx}",
                "Delta_Q_pH74_to_64": round(m64["Q_net"] - m74["Q_net"], 2),
                "Motif_Note": motif_note,
                **m74,
            })

    df_sp = pd.DataFrame(species_rows)
    df_sp.to_csv(OUT_DIR / "synaptic_cross_species_idr_grammar.csv", index=False)

    # Save verified sequences JSON for Module 1D CALVADOS-2 OpenMM batch
    (DATA_DIR / "calvados_wave1_sequences.json").write_text(json.dumps(calvados_seqs, indent=2))

    print("=== HUMAN VARIANTS & PTM/pH BIOPHYSICS ===")
    print(df_var[["Gene", "Condition", "len", "Q_net", "NCPR", "mean_lambda", "His_pct", "Arom_pct", "psi_Donnan_mV", "log10_csat_uM_proxy"]].to_string(index=False))
    print("\n=== CROSS-SPECIES SYNAPTIC IDR CONSERVATION & DIVERGENCE ===")
    print(df_sp[["Gene", "Species", "UniProt", "len", "Q_net", "NCPR", "Arg_frac_of_RK", "His_pct", "Arom_pct", "mean_lambda", "Delta_Q_pH74_to_64", "psi_Donnan_mV", "Motif_Note"]].to_string(index=False))


if __name__ == "__main__":
    main()
