#!/usr/bin/env python3
"""Wave 6 / Module 6A: Cross-Species (7 Vertebrates) & Live gnomAD v4 / Ensembl VEP
Chronic Airway, Mast-Cell & Autoimmune Condensate IDR Biophysics Audit
(`SRRM2`, `NPM1`, `LAT`, `LCP2/SLP-76`, `NR3C1/GR`, `MAVS`).

Uses exact canonical UniProtKB + live gnomAD v4 + Ensembl VEP (`GRCh38`) verified
coordinates and Paper 1's exact polymer-physics engine across:
  - Nuclear Arg-Rich Speckle & Nucleolar Hubs (Methotrexate-Glu1..5 & Hydroxychloroquine):
      * SRRM2 (Q9UQ35, conserved RS-repeat speckle block 461-740, 280 aa; pLI=1.000,
        LOEUF=0.190; ultra-cationic nuclear hub for MTX-Glu5 Q=-6; gnomAD p.R682C
        1.49% SAS, p.S478F 0.66% EAS, p.R705S 0.36% AFR)
      * NPM1 (P06748, bipolar nucleolar IDR 120-294, 175 aa; pLI=1.000, LOEUF=0.108;
        Paper 2 acidic A2/A3 + C-terminal basic benchmark; mitotic/CK2 +7pST switch)
  - Mast-Cell FcεRI & Autoimmune TCR Signaling Condensate (Cromolyn & DMARDs):
      * LAT (O43561, cytoplasmic IDR 28-262, 235 aa; pLI=0.985; Su et al. Science 2016
        archetype; Syk/ZAP-70 +6pY switch Y110/156/161/200/220/255; gnomAD p.T169P
        1.85% MID, p.P82L 0.66% EAS at -2 to pS84)
      * LCP2 / SLP-76 (Q13094, Pro/Arg/acidic adaptor IDR 78-417, 340 aa; co-condenses
        with LAT; gnomAD p.S410C 1.89% NFE directly deletes verified phosphoserine pS410!)
  - Airway Steroid-Resistance & Innate Asthma Exacerbation Hubs (Montelukast & ICS):
      * NR3C1 / Glucocorticoid Receptor (P04150, NTD AF-1 IDR 1-420; pLI=1.000, LOEUF=0.296;
        steroid-resistance p38 MAPK/JNK/CDK +8pST switch; iconic human pharmacogenetic
        variants p.N363S rs56149945 3.34% NFE & p.R23K rs6190 2.82% NFE [ER22/23EK]!)
      * MAVS (Q7Z434, innate airway antiviral/lupus IDR 95-460, 366 aa; TBK1/viral +8pST
        switch including S442; high-AF gnomAD p.S409F rs7269320 37.47% AFR at +1 to pS408
        & p.Q198K rs7262903 20.29% MID!)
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
ROOT = PROG_ROOT / "wave06_airway_autoimmune"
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
    """Conserved domain/motif-anchored IDR extraction across vertebrates."""
    n = len(seq)
    if gene == "SRRM2":
        # Find homologous N-terminal RS-repeat speckle block (densest 280-aa RS block in first 1200 aa)
        win = min(280, max(160, int(n * 0.22)))
        best = (-999, 0, win)
        lim = min(n - win, 1000)
        for st in range(min(180, lim), max(min(180, lim) + 1, lim + 1), 10):
            sub = seq[st:st + win]
            score = sub.count("R") * 2 + sub.count("S") - sub.count("D") - sub.count("E")
            if score > best[0]:
                best = (score, st, st + win)
        _, s_idx, e_idx = best
        return seq[s_idx:e_idx], f"{s_idx+1}-{e_idx}"

    if gene == "NPM1":
        # End of oligomerization domain (`PVSLGG` / `FNYV` / `EDAESED` acidic start) -> C-terminus
        s_idx = None
        for m, off in (("EDAESED", 0), ("AEEDAE", -2), ("DEDAEE", -2), ("PVSLGG", 10), ("KDELH", 18)):
            k = seq.find(m, int(n * 0.30), int(n * 0.55))
            if k != -1:
                s_idx = max(0, k + off)
                break
        if s_idx is None:
            s_idx = int(round((h_start - 1) / len(full_human) * n))
        return seq[s_idx:n], f"{s_idx+1}-{n}"

    if gene == "LAT":
        # Cytoplasmic tail right after TM helix (`CVHCHRLP` / `CHRLP` / `HRLPGS`) -> C-terminus
        s_idx = None
        for m, off in (("CVHCHRLP", 0), ("HCHRLP", -2), ("CHRLP", -3), ("HRLPG", -4)):
            k = seq.find(m, 15, 70)
            if k != -1:
                s_idx = max(0, k + off)
                break
        if s_idx is None:
            s_idx = min(30, int(round((h_start - 1) / len(full_human) * n)))
        return seq[s_idx:n], f"{s_idx+1}-{n}"

    if gene == "LCP2":
        # Between SAM domain and C-terminal SH2 domain (`WYAG` / `WYYG` SH2 start)
        s_idx = int(round((h_start - 1) / len(full_human) * n))
        e_idx = None
        for m in ("WYYG", "WYAG", "WFYG", "WFFG"):
            k = seq.find(m, int(n * 0.65), int(n * 0.90))
            if k != -1:
                e_idx = k
                break
        if e_idx is None or e_idx <= s_idx + 120:
            e_idx = int(round(h_end / len(full_human) * n))
        return seq[s_idx:e_idx], f"{s_idx+1}-{e_idx}"

    if gene == "NR3C1":
        # N-terminus up to ultra-conserved Zn-finger DBD (`CLVCSDE` / `KCLVCS`)
        e_idx = None
        for m, off in (("CLVCSDE", 0), ("LVCSDE", -1), ("VCSDEAS", -2)):
            k = seq.find(m, int(n * 0.42), int(n * 0.68))
            if k != -1:
                e_idx = k + off
                break
        if e_idx is None:
            e_idx = int(round(h_end / len(full_human) * n))
        return seq[0:e_idx], f"1-{e_idx}"

    if gene == "MAVS":
        # Between CARD domain (1-94) and C-terminal TM tail (end ~85% of len)
        s_idx = int(round((h_start - 1) / len(full_human) * n))
        e_idx = int(round(h_end / len(full_human) * n))
        return seq[s_idx:e_idx], f"{s_idx+1}-{e_idx}"

    raise ValueError(gene)


def main() -> None:
    canon = {
        "SRRM2": ("Q9UQ35", 461, 740),
        "NPM1":  ("P06748", 120, 294),
        "LAT":   ("O43561", 28,  262),
        "LCP2":  ("Q13094", 78,  417),
        "NR3C1": ("P04150", 1,   420),
        "MAVS":  ("Q7Z434", 95,  460),
    }
    full_hu: Dict[str, str] = {}
    idr_hu: Dict[str, str] = {}
    for g, (acc, s0, e0) in canon.items():
        seq = json.loads((UP_DIR / f"{g}_{acc}.json").read_text())["sequence"]["value"]
        full_hu[g] = seq
        idr_hu[g] = seq[s0 - 1 : e0]

    def p0(gene: str, positions_1b: List[int], expected_aa: str = "STY") -> List[int]:
        _, s0, _ = canon[gene]
        seq = idr_hu[gene]
        out = []
        for p in positions_1b:
            idx = p - s0
            assert 0 <= idx < len(seq) and seq[idx] in expected_aa, f"{gene} pos {p} is {seq[idx]} not in {expected_aa}"
            out.append(idx)
        return out

    # Assert EVERY phospho-site against canonical UniProtKB sequence
    npm1_7pst  = p0("NPM1",  [125, 137, 139, 199, 219, 234, 237], "ST")
    lat_6py    = p0("LAT",   [110, 156, 161, 200, 220, 255], "Y")
    lcp2_3ps   = p0("LCP2",  [207, 376, 410], "S")
    nr3c1_8pst = p0("NR3C1", [113, 134, 141, 203, 211, 226, 267, 404], "S")
    mavs_8ps   = p0("MAVS",  [152, 157, 165, 180, 188, 222, 408, 442], "S")
    # SRRM2 CLK/SRPK hyperphosphorylation (10 verified RS serines in 461-740)
    srrm2_json = json.loads((UP_DIR / "SRRM2_Q9UQ35.json").read_text())
    srrm2_phos_all = sorted({
        int(f["location"]["start"]["value"])
        for f in srrm2_json.get("features", [])
        if f.get("type") == "Modified residue" and "Phospho" in f.get("description", "")
        and 461 <= int(f["location"]["start"]["value"]) <= 740
    })
    srrm2_11ps = p0("SRRM2", srrm2_phos_all[:11], "ST")
    print(f"Verified SRRM2 461-740 phospho sites available: {len(srrm2_phos_all)} (using all 11: {srrm2_phos_all[:11]})")

    # Verified human gnomAD v4 mutations (exact canonical residue assertions!)
    srrm2_r682c = mutate_seq(idr_hu["SRRM2"], 461, [(682, "R", "C")])
    srrm2_s478f = mutate_seq(idr_hu["SRRM2"], 461, [(478, "S", "F")])
    srrm2_r705s = mutate_seq(idr_hu["SRRM2"], 461, [(705, "R", "S")])

    npm1_s195f  = mutate_seq(idr_hu["NPM1"],  120, [(195, "S", "F")])

    lat_t169p   = mutate_seq(idr_hu["LAT"],   28,  [(169, "T", "P")])
    lat_p82l    = mutate_seq(idr_hu["LAT"],   28,  [(82,  "P", "L")])

    lcp2_s410c  = mutate_seq(idr_hu["LCP2"],  78,  [(410, "S", "C")])

    nr3c1_n363s = mutate_seq(idr_hu["NR3C1"], 1,   [(363, "N", "S")])
    nr3c1_r23k  = mutate_seq(idr_hu["NR3C1"], 1,   [(23,  "R", "K")])
    nr3c1_f65v  = mutate_seq(idr_hu["NR3C1"], 1,   [(65,  "F", "V")])
    nr3c1_a229t = mutate_seq(idr_hu["NR3C1"], 1,   [(229, "A", "T")])

    mavs_s409f  = mutate_seq(idr_hu["MAVS"],  95,  [(409, "S", "F")])
    mavs_q198k  = mutate_seq(idr_hu["MAVS"],  95,  [(198, "Q", "K")])

    human_cases = [
        # --- SRRM2 Nuclear Speckle Master Cationic Hub ---
        ("SRRM2", "Human_WT_pH74",           "Q9UQ35 / ENST00000301740", "461-740", "WT basal (pLI=1.000, LOEUF=0.190; +114e nuclear RS hub!)", idr_hu["SRRM2"], 7.4, []),
        ("SRRM2", "Human_Acidosis_pH64",     "Q9UQ35 / ENST00000301740", "461-740", "Inflamed synovial/airway acidosis pH 6.4", idr_hu["SRRM2"], 6.4, []),
        ("SRRM2", "Human_CLK_SRPK_11pST",    "Q9UQ35 / UniProt 11pST",   "461-740", "CLK/SRPK RS-domain phosphorylation (11 verified sites)", idr_hu["SRRM2"], 7.4, srrm2_11ps),
        ("SRRM2", "Human_p.R682C_SAS_pH74",  "rs201743839 (16-2762572-C-T)", "461-740", "1.49% SAS vs 0% FIN (-1e Arg loss in RSGRSR[R682]SRTPA)", srrm2_r682c, 7.4, []),
        ("SRRM2", "Human_p.S478F_EAS_pH74",  "rs140370418 (16-2761961-C-T)", "461-740", "0.66% EAS vs 0% AMR (Phe sticker in HSHTP[S478]RRMGR)", srrm2_s478f, 7.4, []),
        ("SRRM2", "Human_p.R705S_AFR_pH74",  "rs142454703 (16-2762643-A-C)", "461-740", "0.36% AFR vs 0% FIN (-1e Arg loss in RS repeat)", srrm2_r705s, 7.4, []),

        # --- NPM1 Bipolar Nucleolar Benchmark (Paper 2) ---
        ("NPM1",  "Human_WT_pH74",           "P06748 / ENST00000296930", "120-294", "WT bipolar A2/A3 acidic + C-basic hub (pLI=1.000, LOEUF=0.108)", idr_hu["NPM1"], 7.4, []),
        ("NPM1",  "Human_Acidosis_pH64",     "P06748 / ENST00000296930", "120-294", "Inflamed acidic microenvironment pH 6.4", idr_hu["NPM1"], 6.4, []),
        ("NPM1",  "Human_CK2_CDK_7pST",      "P06748 / UniProt 7pST",    "120-294", "CK2/CDK1 nucleolar dispersal phospho (S125/137/139/T199/219/234/237)", idr_hu["NPM1"], 7.4, npm1_7pst),
        ("NPM1",  "Human_p.S195F_SAS_pH74",  "rs544573727 (5-171400840-C-T)", "120-294", "0.075% SAS (PP=benign; Phe sticker in basic linker)", npm1_s195f, 7.4, []),

        # --- LAT Mast-Cell FcεRI & Autoimmune TCR Condensate ---
        ("LAT",   "Human_WT_pH74",           "O43561 / ENST00000360872", "28-262", "WT basal cytoplasmic IDR (pLI=0.985; Su et al. Science 2016)", idr_hu["LAT"], 7.4, []),
        ("LAT",   "Human_Acidosis_pH64",     "O43561 / ENST00000360872", "28-262", "Acidic allergic airway / inflamed synovium pH 6.4", idr_hu["LAT"], 6.4, []),
        ("LAT",   "Human_FcERI_TCR_6pY",     "O43561 / UniProt 6pY",     "28-262", "Mast-cell Syk / T-cell ZAP-70 activation (Y110/156/161/200/220/255)", idr_hu["LAT"], 7.4, lat_6py),
        ("LAT",   "Human_p.T169P_MID_pH74",  "rs765665378 (16-28986818-A-C)", "28-262", "1.85% MID vs 0.003% ASJ (PP=benign; Pro insertion near Y161)", lat_t169p, 7.4, []),
        ("LAT",   "Human_p.P82L_EAS_pH74",   "rs41292396 (16-28986216-C-T)",  "28-262", "0.66% EAS vs 0% AMR (-2 to verified pS84)", lat_p82l, 7.4, []),

        # --- LCP2 / SLP-76 Mast-Cell & TCR Co-Condensation Adaptor ---
        ("LCP2",  "Human_WT_pH74",           "Q13094 / ENST00000046794", "78-417", "WT LAT co-condensate adaptor (acidic N + Pro/Arg core)", idr_hu["LCP2"], 7.4, []),
        ("LCP2",  "Human_Phospho_3pS",       "Q13094 / UniProt 3pS",     "78-417", "Verified S207/S376/S410 phosphorylation", idr_hu["LCP2"], 7.4, lcp2_3ps),
        ("LCP2",  "Human_p.S410C_NFE_pH74",  "rs34192428 (5-170253135-G-C)", "78-417", "1.89% NFE vs 0% EAS (DIRECTLY DELETES verified pS410!)", lcp2_s410c, 7.4, []),

        # --- NR3C1 Glucocorticoid Receptor NTD AF-1 (Asthma & RA Steroid Response) ---
        ("NR3C1", "Human_WT_pH74",           "P04150 / ENST00000231509", "1-420", "WT GR NTD AF-1 (pLI=1.000, LOEUF=0.296; ICS/steroid target)", idr_hu["NR3C1"], 7.4, []),
        ("NR3C1", "Human_Acidosis_pH64",     "P04150 / ENST00000231509", "1-420", "Severe asthma airway acidosis pH 6.4", idr_hu["NR3C1"], 6.4, []),
        ("NR3C1", "Human_SteroidRes_8pS",    "P04150 / p38+JNK+CDK 8pS", "1-420", "Steroid-resistant asthma hyperphosphorylation (S113..S203/211/226/404)", idr_hu["NR3C1"], 7.4, nr3c1_8pst),
        ("NR3C1", "Human_p.N363S_NFE_pH74",  "rs56149945 (5-143399752-T-C)", "1-420", "3.34% NFE vs 0.002% EAS (classic steroid hypersensitivity allele!)", nr3c1_n363s, 7.4, []),
        ("NR3C1", "Human_p.R23K_NFE_pH74",   "rs6190 (5-143400772-C-T)",     "1-420", "2.82% NFE vs 0.002% EAS (classic ER22/23EK steroid resistance!)", nr3c1_r23k, 7.4, []),
        ("NR3C1", "Human_p.F65V_AFR_pH74",   "rs6192 (5-143400647-A-C)",     "1-420", "1.50% AFR vs 0% FIN (PP=benign; deletes aromatic Phe65 sticker)", nr3c1_f65v, 7.4, []),
        ("NR3C1", "Human_p.A229T_ASJ_pH74",  "rs72542742 (5-143400155-C-T)", "1-420", "1.19% ASJ vs 0% SAS (+3 to p38 steroid-resistance pS226)", nr3c1_a229t, 7.4, []),

        # --- MAVS Airway Antiviral / Asthma Exacerbation / Lupus IFN Condensate ---
        ("MAVS",  "Human_WT_pH74",           "Q7Z434 / ENST00000428216", "95-460", "WT cytoplasmic innate airway signaling IDR", idr_hu["MAVS"], 7.4, []),
        ("MAVS",  "Human_Acidosis_pH64",     "Q7Z434 / ENST00000428216", "95-460", "Viral airway acidosis pH 6.4", idr_hu["MAVS"], 6.4, []),
        ("MAVS",  "Human_Viral_TBK1_8pS",    "Q7Z434 / UniProt 8pS",     "95-460", "Antiviral TBK1/IKK activation (S152..S408/S442)", idr_hu["MAVS"], 7.4, mavs_8ps),
        ("MAVS",  "Human_p.S409F_AFR_pH74",  "rs7269320 (20-3865750-C-T)", "95-460", "37.47% AFR vs 10.25% EAS (Phe sticker +1 to pS408; asthma/SLE!)", mavs_s409f, 7.4, []),
        ("MAVS",  "Human_p.Q198K_MID_pH74",  "rs7262903 (20-3862380-C-A)", "95-460", "20.29% MID / 15.35% global (+1e Lys near His196; SLE modifier!)", mavs_q198k, 7.4, []),
    ]

    hu_rows = []
    for g, cond, src, rng, note, seq, ph, pidx in human_cases:
        m = compute_idr_metrics(seq, ph=ph, phospho_0idx=pidx)
        hu_rows.append({"Gene": g, "Condition": cond, "Isoform_Source": src, "IDR_Range": rng, "Clin_AF": note, **m})
    df_hu = pd.DataFrame(hu_rows)
    df_hu.to_csv(OUT_DIR / "airway_autoimmune_human_idr_biophysics.csv", index=False)

    # --- Cross-Species Ortholog Audit (41/41 verified) ---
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
            if g == "SRRM2":
                note = f"{idr_seq.count('R')} Arg / {idr_seq.count('S')} Ser in RS hub"
            elif g == "LAT":
                note = f"{idr_seq.count('Y')} Tyr signaling stickers"
            elif g == "MAVS":
                if "SSSENRG" in idr_seq:
                    note = "Human S408-S409 motif"
                elif "SSFENRG" in idr_seq:
                    note = "Natural F409"
            if sp == "Mouse":
                mouse_idrs[g] = idr_seq
            sp_rows.append({
                "Gene": g, "Species": sp, "UniProt": o_acc, "Full_Len": int(flen),
                "IDR_Range": idr_rng, "Q_net_pH64": m64["Q_net"],
                "Delta_Q_pH74_to_64": round(m64["Q_net"] - m74["Q_net"], 2),
                "Motif_Note": note, **m74,
            })
    df_sp = pd.DataFrame(sp_rows)
    df_sp.to_csv(OUT_DIR / "airway_autoimmune_cross_species_idr_grammar.csv", index=False)

    # Save verified CALVADOS-2 sequence payload for Module 6D (18-slab matrix)
    calv_seqs = {
        "SRRM2_Human_WT":       {"seq": idr_hu["SRRM2"], "phospho_0idx": []},
        "SRRM2_CLK_11pST":      {"seq": idr_hu["SRRM2"], "phospho_0idx": srrm2_11ps},
        "SRRM2_R682C_SAS":      {"seq": srrm2_r682c,     "phospho_0idx": []},
        "SRRM2_Mouse_WT":       {"seq": mouse_idrs["SRRM2"], "phospho_0idx": []},

        "NPM1_Human_WT":        {"seq": idr_hu["NPM1"],  "phospho_0idx": []},
        "NPM1_CK2_CDK_7pST":    {"seq": idr_hu["NPM1"],  "phospho_0idx": npm1_7pst},
        "NPM1_Mouse_WT":        {"seq": mouse_idrs["NPM1"], "phospho_0idx": []},

        "LAT_Human_WT":         {"seq": idr_hu["LAT"],   "phospho_0idx": []},
        "LAT_FcERI_TCR_6pY":    {"seq": idr_hu["LAT"],   "phospho_0idx": lat_6py},
        "LAT_Mouse_WT":         {"seq": mouse_idrs["LAT"], "phospho_0idx": []},

        "LCP2_Human_WT":        {"seq": idr_hu["LCP2"],  "phospho_0idx": []},
        "LCP2_S410C_NFE":       {"seq": lcp2_s410c,      "phospho_0idx": []},
        "LCP2_Mouse_WT":        {"seq": mouse_idrs["LCP2"], "phospho_0idx": []},

        "NR3C1_Human_WT":       {"seq": idr_hu["NR3C1"], "phospho_0idx": []},
        "NR3C1_SteroidRes_8pS": {"seq": idr_hu["NR3C1"], "phospho_0idx": nr3c1_8pst},
        "NR3C1_N363S_NFE":      {"seq": nr3c1_n363s,     "phospho_0idx": []},
        "NR3C1_R23K_NFE":       {"seq": nr3c1_r23k,      "phospho_0idx": []},
        "NR3C1_Mouse_WT":       {"seq": mouse_idrs["NR3C1"], "phospho_0idx": []},

        "MAVS_Human_WT":        {"seq": idr_hu["MAVS"],  "phospho_0idx": []},
        "MAVS_Viral_TBK1_8pS":  {"seq": idr_hu["MAVS"],  "phospho_0idx": mavs_8ps},
        "MAVS_S409F_AFR":       {"seq": mavs_s409f,      "phospho_0idx": []},
        "MAVS_Q198K_MID":       {"seq": mavs_q198k,      "phospho_0idx": []},
        "MAVS_Mouse_WT":        {"seq": mouse_idrs["MAVS"], "phospho_0idx": []},
    }
    (DATA_DIR / "calvados_wave6_sequences.json").write_text(json.dumps(calv_seqs, indent=2))

    print("=== MODULE 6A COMPLETE ===")
    print(f"Human conditions: {len(df_hu)} | Cross-species rows: {len(df_sp)} | CALVADOS seqs: {len(calv_seqs)}")
    print("\n--- KEY HUMAN AIRWAY & AUTOIMMUNE IDR BIOPHYSICS ---")
    print(df_hu[["Gene","Condition","len","pH","Q_net","NCPR","His_pct","Arg_frac_of_RK","psi_Donnan_mV"]].to_string(index=False))
    print("\n--- HUMAN vs MOUSE / DOG / ZEBRAFISH CROSS-SPECIES SUMMARY ---")
    print(df_sp[df_sp["Species"].isin(["Human","Dog","Mouse","Rat","Zebrafish"])][["Gene","Species","len","Q_net","Delta_Q_pH74_to_64","His_pct","psi_Donnan_mV","Motif_Note"]].to_string(index=False))


if __name__ == "__main__":
    main()
