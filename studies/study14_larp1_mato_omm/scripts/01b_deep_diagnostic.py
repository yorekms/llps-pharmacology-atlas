#!/usr/bin/env python3
"""Deep diagnostic of Suite P17A (charges, z-profiles, wetting, drug partitioning) & Suite P17B crystal refs."""
import os
os.environ["CUDA_VISIBLE_DEVICES"] = ""

import json, math
from pathlib import Path
import numpy as np

ROOT = Path(r"Z:\Matt\Sim_P17_LARP1_MATOs_and_OMM_ContactSites")
RES = ROOT / "results"
MANIFEST = json.loads((ROOT / "p17_manifest.json").read_text(encoding="utf-8"))

# Charge function identical to runner
def res_q(aa, ph=7.4):
    if aa == "u": return -1.0
    if aa == "r": return 0.0
    if aa == "m": return +1.0
    if aa == "p": return -1.0 - 1.0 / (1.0 + 10.0 ** (6.10 - ph))
    if aa == "D": return -1.0 / (1.0 + 10.0 ** (3.90 - ph))
    if aa == "E": return -1.0 / (1.0 + 10.0 ** (4.25 - ph))
    if aa == "H": return +1.0 / (1.0 + 10.0 ** (ph - 6.50))
    if aa == "K": return +1.0 / (1.0 + 10.0 ** (ph - 10.50))
    if aa == "R": return +1.0 / (1.0 + 10.0 ** (ph - 12.48))
    return 0.0

print("=== SEQUENCE BIOPHYSICS AT pH 7.4 ===")
seen = {}
for job in MANIFEST["jobs"]:
    if not job["job_id"].startswith("P17A"): continue
    for c in job["params"]["components"]:
        nm, sq = c["name"], c["sequence"]
        if nm not in seen:
            qs = [res_q(a, 7.4) for a in sq]
            q_net = sum(qs)
            n_pos = sum(1 for a in sq if a in "RK")
            n_neg = sum(1 for a in sq if a in "DE")
            n_p = sq.count("p")
            n_aro = sum(1 for a in sq if a in "FYW")
            seen[nm] = (len(sq), q_net, n_pos, n_neg, n_p, n_aro)
for nm, (L, qn, np_, nn_, np_s, na) in seen.items():
    print(f"  {nm:18s}: len={L:3d} | Q_net={qn:+7.2f} | R+K={np_:2d} | D+E={nn_:2d} | pS={np_s} | FYW={na:2d} | NCPR={qn/L:+.4f}")

print("\n=== P17A_09..16 (2D-OMM) DETAILED Z-SHELL DECOMPOSITION ===")
# Membrane tether is at z_wall = 0.5 * Lz = 38.0 nm.
# Let's check density in concentric shells around z_wall = 38.0 nm:
#   brush_core: |z - 38| <= 5 nm (33..43 nm)
#   prox_15:    |z - 38| <= 15 nm (23..53 nm)
#   prox_20:    |z - 38| <= 20 nm (18..58 nm)
#   corona_5_20: 5 < |z - 38| <= 20 nm
#   corona_5_25: 5 < |z - 38| <= 25 nm
#   bulk_far:   |z - 38| >= 24.3 nm (same as dil_idx: 0..13.7 and 62.3..76)
for job in MANIFEST["jobs"]:
    jid = job["job_id"]
    if not job["params"].get("tether_2d_omm", False): continue
    z = np.load(RES / jid / "species_z_profiles.npz")
    lz = float(z["lz_nm"])
    z_wall = 0.5 * lz
    sp_keys = [k for k in z.files if k != "lz_nm"]
    n_fr, n_bins = z[sp_keys[0]].shape
    zc = (np.arange(n_bins) + 0.5) * (lz / n_bins)
    dz = np.abs(zc - z_wall)
    # Also signed z - z_wall
    m_brush = dz <= 5.0
    m_p15 = dz <= 15.0
    m_p20 = dz <= 20.0
    m_cor = (dz > 5.0) & (dz <= 20.0)
    m_cor_pos = (zc - z_wall > 5.0) & (zc - z_wall <= 25.0)
    m_bulk = dz >= 24.0
    print(f"\n{jid} (z_wall={z_wall:.1f} nm):")
    profs = {k: z[k][n_fr // 2:].mean(axis=0) for k in sp_keys}
    for k in sp_keys:
        p = profs[k]
        # Compute peak in +z vs -z
        print(f"  {k:16s} | mean={p.mean():6.2f} | <=5nm:{p[m_brush].mean():6.2f} | 5-20nm:{p[m_cor].mean():6.2f} | <=15nm:{p[m_p15].mean():6.2f} | <=20nm:{p[m_p20].mean():6.2f} | bulk(>=24nm):{p[m_bulk].mean():6.2f} | E15={p[m_p15].mean()/max(0.02,p[m_bulk].mean()):5.2f} | E20={p[m_p20].mean()/max(0.02,p[m_bulk].mean()):5.2f} | Ecor={p[m_cor].mean()/max(0.02,p[m_bulk].mean()):5.2f}")
    # Pairwise correlations
    for i in range(len(sp_keys)):
        for j in range(i + 1, len(sp_keys)):
            a, b = sp_keys[i], sp_keys[j]
            r = np.corrcoef(profs[a], profs[b])[0, 1]
            # Also correlation outside brush core (|z-38| > 5 nm)
            r_out = np.corrcoef(profs[a][~m_brush], profs[b][~m_brush])[0, 1]
            print(f"    r({a}, {b}) = {r:+.4f} (outside brush core: {r_out:+.4f})")

print("\n=== P17A_19..20 DRUG PARTITIONING DETAILED INSPECTION ===")
R_kcal = 1.98720425864083e-3  # kcal / (mol K)
T = 310.15
RT_kcal = R_kcal * T
RT_kJ = 8.314462618e-3 * T
for jid in ["P17A_19_DrugPart_Rapamycin_Q0_in_MATO", "P17A_20_DrugPart_Metformin_Cat1_in_MATO"]:
    z = np.load(RES / jid / "species_z_profiles.npz")
    lz = float(z["lz_nm"])
    sp_keys = [k for k in z.files if k != "lz_nm"]
    n_fr, n_bins = z[sp_keys[0]].shape
    zc = (np.arange(n_bins) + 0.5) * (lz / n_bins)
    profs = {k: z[k][n_fr // 2:].mean(axis=0) for k in sp_keys}
    drug = sp_keys[2]
    larp = profs["LARP1_NIDR"]
    mrna = profs["5TOP_mRNA"]
    dp = profs[drug]
    # Define MATO dense core by:
    # (a) runner fixed core_sl (42%-58%) vs dil_idx (<18% or >82%)
    core_sl = slice(int(n_bins * 0.42), int(n_bins * 0.58))
    dil_idx = np.r_[0:int(n_bins * 0.18), int(n_bins * 0.82):n_bins]
    # (b) peak-centered around LARP1 peak +/- 6 nm (or +/- 8 nm) vs dilute > 24 nm from peak
    pk_z = zc[int(np.argmax(larp))]
    # periodic distance from pk_z
    dz_pk = np.abs(((zc - pk_z + 0.5 * lz) % lz) - 0.5 * lz)
    # (c) thresholded dense mask: LARP1 > 0.5*(max+min) or top 20% bins of LARP1+mRNA vs bottom 30% bins
    tot_mato = larp + mrna
    top20 = tot_mato >= np.percentile(tot_mato, 80)
    bot30 = tot_mato <= np.percentile(tot_mato, 30)
    top25 = larp >= np.percentile(larp, 75)
    bot35 = larp <= np.percentile(larp, 35)
    print(f"\n{jid} (LARP1 peak at {pk_z:.1f} nm):")
    for label, cm, dm in [
        ("Fixed center 42-58% vs outer 36%", np.arange(n_bins)[core_sl], dil_idx),
        ("Peak-centered +/-6nm vs >22nm", dz_pk <= 6.0, dz_pk >= 22.0),
        ("Peak-centered +/-8nm vs >22nm", dz_pk <= 8.0, dz_pk >= 22.0),
        ("Peak-centered +/-10nm vs >24nm", dz_pk <= 10.0, dz_pk >= 24.0),
        ("MATO dense top20% vs dilute bot30%", top20, bot30),
        ("LARP1 dense top25% vs dilute bot35%", top25, bot35),
    ]:
        kp_d = dp[cm].mean() / dp[dm].mean()
        kp_l = larp[cm].mean() / larp[dm].mean()
        kp_m = mrna[cm].mean() / mrna[dm].mean()
        dg_kcal = -RT_kcal * math.log(kp_d)
        dg_kj = -RT_kJ * math.log(kp_d)
        print(f"  {label:38s} | Kp_drug={kp_d:.3f} (dG={dg_kcal:+.3f} kcal/mol, {dg_kj:+.3f} kJ/mol) | Kp_LARP1={kp_l:.2f} | Kp_mRNA={kp_m:.2f}")
    # Also check per-frame peak-centered drug Kp!
    larp_eq = z["LARP1_NIDR"][n_fr // 2:]
    mrna_eq = z["5TOP_mRNA"][n_fr // 2:]
    drug_eq = z[drug][n_fr // 2:]
    # Check correlations
    print(f"  r(LARP1, mRNA)={np.corrcoef(larp, mrna)[0,1]:+.4f} | r(drug, LARP1)={np.corrcoef(dp, larp)[0,1]:+.4f} | r(drug, mRNA)={np.corrcoef(dp, mrna)[0,1]:+.4f} | r(drug, MATO_tot)={np.corrcoef(dp, tot_mato)[0,1]:+.4f}")
    # Print binned profile every 4 bins (every 3.8 nm)
    print("  z(nm) | LARP1 | mRNA | Drug:")
    for b in range(0, n_bins, 4):
        print(f"   {zc[b:b+4].mean():5.1f} | {larp[b:b+4].mean():5.2f} | {mrna[b:b+4].mean():5.2f} | {dp[b:b+4].mean():5.3f}")
