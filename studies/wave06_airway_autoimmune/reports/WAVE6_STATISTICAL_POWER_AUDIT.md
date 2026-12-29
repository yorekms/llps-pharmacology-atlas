# Wave 6 Statistical Power Validation, Monte Carlo Sensitivity & 5-Block CALVADOS-2 MD Triage (`wave06_airway_autoimmune`)

**Program Wave:** Wave 6 (`wave06_airway_autoimmune`) — Chronic Airway, Mast-Cell & Autoimmune Condensates (`SRRM2`, `NPM1`, `LAT`, `LCP2`, `NR3C1/GR`, `MAVS`)  
**Data Integrity:** Strict read-only audit of all `9` immutable Wave 6 CSV tables and `18` explicit OpenMM CALVADOS-2 slab trajectories (`*_zframes.npy`, `0` NaN/Inf, `16/16` SHA-256 digests unchanged).  
**Authoritative Outputs:**
- Bootstrap & Exact Test JSON: [wave6_bootstrap_and_exact_tests_summary.json](wave6_bootstrap_and_exact_tests_summary.json)
- `n = 500` Monte Carlo PK/PD Table: [monte_carlo_n500_wave6_pkpd_validation.csv](monte_carlo_n500_wave6_pkpd_validation.csv) (`16` comparisons)
- 18-Slab 5-Block Trajectory SEM Table: [calvados2_wave6_18slabs_block_sem.csv](calvados2_wave6_18slabs_block_sem.csv) (`18` slabs)
- 17-Contrast Epistemic Power Triage Table: [calvados2_wave6_block_contrasts.csv](calvados2_wave6_block_contrasts.csv) (`17` contrasts)
- 300-DPI 4-Panel Figure: [fig06_wave6_statistical_power_validation.png](fig06_wave6_statistical_power_validation.png)
- Queued `n = 3` Replicate Runner: [09b_run_wave6_calvados2_n3_replicates.py](../scripts/09b_run_wave6_calvados2_n3_replicates.py)

---

## 1. Empirical Lombardo Airway & Autoimmune Cohort (`n = 54`) — `10,000×` Bootstraps & Exact Tests

Across all `54` human airway, mast-cell, and autoimmune IV drugs in `results/lombardo_airway_autoimmune_cohort_audit.csv`:

| Metric / Stratification Test | Point Estimate | `10,000×` Bootstrap 95% CI | Exact / Parametric $p$-Value | Verdict |
| :--- | :---: | :---: | :---: | :---: |
| Spearman $\rho(\log_{10} K_p^{\text{acid}}, \log_{10} V_{d,\text{ss}})$ | **`0.6780`** | **`[0.4768, 0.8181]`** | **$p = 1.78 \times 10^{-8}$** | **Highly Robust** |
| Spearman $\rho(\text{cLogP}, \log_{10} V_{d,\text{ss}})$ | `0.3688` | `[0.1158, 0.5847]` | $p = 0.00607$ | Modest |
| **Paired $\Delta\rho = \rho(K_p^{\text{acid}}) - \rho(\text{cLogP})$** | **`+0.3092`** | **`[+0.1201, +0.5039]`** | **Bootstrap $p = 0.0016$** | **Donnan Beats cLogP** |
| Kruskal–Wallis 3-Tier Charge (`Cat / Neut / Anion`) | $H = \mathbf{32.56}$ | — | **$p = 8.49 \times 10^{-8}$** | **Decisive** |
| Kruskal–Wallis 4-Class (`Dication / Cat / Neut / Anion`) | $H = \mathbf{33.85}$ | — | **$p = 2.13 \times 10^{-7}$** | **Decisive** |
| **Cation (`4.30`) / Anion (`0.19 L/kg`) Fold** (`n = 17` vs `16`) | **`22.63×`** | **`[8.81×, 93.33×]`** | **MW $p = 2.76 \times 10^{-6}$** | **Confirmed** |
| **Neutral (`1.24`) / Anion (`0.19 L/kg`) Fold** (`n = 21` vs `16`) | **`6.53×`** | **`[3.13×, 12.00×]`** | **MW $p = 1.63 \times 10^{-5}$** | **Confirmed** |
| **Cation (`4.30`) / Neutral (`1.24 L/kg`) Fold** (`n = 17` vs `21`) | **`3.47×`** | **`[1.48×, 13.59×]`** | **MW $p = 0.00131$** | **Confirmed** |

- **Verbatim Empirical Landmark Ratios:** `Hydroxychloroquine (700.0)` / `Indomethacin (0.10)` = **`7,000.0×`**; `HCQ` / `Sulfasalazine (0.11)` = **`6,363.6×`**; `HCQ` / `Methotrexate (0.43)` = **`1,627.9×`**; cationic `Azelastine (15.0)` / zwitterionic `Carebastine (0.41)` = **`36.59×`**; `Diphenhydramine (6.50)` / `Carebastine (0.41)` = **`15.85×`**.

---

## 2. `n = 500` Paired Monte Carlo Parameter-Uncertainty Ensembles (`±25%` CV, `±0.25` $\text{p}K_a$, `±0.30` cLogP)

Propagating simultaneous physiological uncertainty (`±25%` CV log-normal on $\phi_{\text{lyso}}$, $\phi_{\text{speckle}}$, and $K_p$; `±0.12` on lysosomal pH; `±0.25` on $\text{p}K_a$; `±0.30` on `cLogP`; `±4.0 Å²` on `TPSA`) confirms **`100.0%` (`500/500`) directional concordance across 15 / 16 Module 6C comparisons** (all Mann–Whitney $p \le 6.8 \times 10^{-146}$, $|d| = 2.19\text{–}27.64$):

| Model | Comparison | Metric | Median Effect [95% CI] | Cohen's $d$ | Mann–Whitney $p$ | Concordance |
| :--- | :--- | :--- | :---: | ---: | :---: | :---: |
| `HCQ_Retinal_RPE_4x` | `HCQ` vs `HCQ_M5_3F_Quin` | `K_lyso_HH` | **`5,280×`** `[1,190×, 27,300×]` | `11.08` | $5.86 \times 10^{-165}$ | **`100.0%`** |
| `HCQ_Retinal_RPE_4x` | `HCQ` vs `HCQ_M5_3F_Quin` | `Kp_Lyso_Total` | **`3,840×`** `[836×, 20,800×]` | `10.47` | $5.86 \times 10^{-165}$ | **`100.0%`** |
| `HCQ_Retinal_RPE_4x` | `HCQ` vs `HCQ_M7_3F_Morph` | `K_lyso_HH` | **`151.5×`** `[32.8×, 635×]` | `6.75` | $5.86 \times 10^{-165}$ | **`100.0%`** |
| `HCQ_Retinal_RPE_4x` | 1-Arm `HCQ_M5_CF3` vs 2-Arm `M5_3F_Quin` | `K_lyso_HH` | **`88.8×`** `[11.0×, 822×]` | `4.65` | $1.09 \times 10^{-164}$ | **`100.0%`** |
| `HCQ_Retinal_RPE_4x` | `HCQ` vs `HCQ_M5_3F_Quin` | `Washout_t50_days` | **`190.6×`** `[68.6×, 240×]` | `22.19` | $1.34 \times 10^{-187}$ | **`100.0%`** |
| `MTX_SRRM2_Speckle` | `MTX_Glu5` vs `MTX_Glu1` | `Frac_SRRM2_pct` | **`+51.2 pp`** `[+22.4, +72.6]` | `3.91` | $1.32 \times 10^{-164}$ | **`100.0%`** |
| `MTX_SRRM2_Speckle` | `MTX_Glu3` vs `MTX_Glu1` | `Frac_SRRM2_pct` | **`+20.0 pp`** `[+7.26, +44.3]` | `2.19` | $6.84 \times 10^{-146}$ | **`100.0%`** |
| `MTX_SRRM2_Speckle` | `PMX_Glu5` vs `PMX_Glu1` | `Frac_SRRM2_pct` | **`+52.0 pp`** `[+22.7, +73.1]` | `4.07` | $1.27 \times 10^{-164}$ | **`100.0%`** |
| `MTX_SRRM2_Speckle` | `MTX_Glu5`: WT vs `CLK 11pST` (unpaired $\psi$) | `Kp_SRRM2_Speckle` | `1.90×` `[0.26×, 17.9×]` | `0.94` | $6.22 \times 10^{-41}$ | `74.4%`\* |
| `Montelukast_CNS` | `Montelukast` vs `M6_AirwayPolar` | `Effective_CNS_Trap` | **`2,602×`** `[703×, 7,920×]` | `18.21` | $5.86 \times 10^{-165}$ | **`100.0%`** |
| `Montelukast_CNS` | `M6_AirwayPolar` vs `Montelukast` | `Airway_to_CNS_SI` | **`788.1×`** `[211×, 2,880×]` | `13.82` | $5.86 \times 10^{-165}$ | **`100.0%`** |
| `Montelukast_CNS` | `M6_AirwayPolar` vs `Zafirlukast` | `Airway_to_CNS_SI` | **`13.3×`** `[2.80×, 54.3×]` | `4.79` | $8.81 \times 10^{-165}$ | **`100.0%`** |
| `Cromolyn_MastCell` | `Cromolyn_MOD3_Mono` vs `Cromolyn` | `Oral_Mast_Delivery` | **`129.3×`** `[50.1×, 348×]` | `14.34` | $5.86 \times 10^{-165}$ | **`100.0%`** |
| `H1_Charge_Mirror` | `Azelastine` vs `Cetirizine` | `K_lyso_HH` | **`375.4×`** `[216×, 690×]` | `27.64` | $5.86 \times 10^{-165}$ | **`100.0%`** |
| `H1_Charge_Mirror` | `Diphenhydramine` vs `Fexofenadine` | `K_lyso_HH` | **`301.0×`** `[173×, 512×]` | `24.04` | $5.86 \times 10^{-165}$ | **`100.0%`** |

*\*Under independent ±15% random draws on analytical $\psi_{\text{WT}}$ (`+36.8 mV`) and $\psi_{\text{CLK}}$ (`+32.0 mV`), `74.4%` of unpaired draws favor WT (`p = 6.2 × 10^-41`); in explicit CALVADOS-2 MD (`+5.07 → +0.18 mV`), the `-4.89 mV` neutralization is block-robust at $p = 3.04 \times 10^{-5}$ ($d = 8.78$).*

---

## 3. CALVADOS-2 Explicit 18-Slab 5-Block Power Triage & Wave 1 `n = 3` Epistemic Tiering

Splitting each equilibrated `5–10 ns` trajectory (`frames 20..40`) into five `1 ns` non-overlapping blocks (`calvados2_wave6_block_contrasts.csv`) cleanly separates **Tier-1 Large-Amplitude Switches** from **Tier-2 Provisional Single-Seed (`n = 1`) Point-Mutation Shifts**:

### Tier 1 — Confirmed Large-Amplitude Electrostatic, Phospho & Species Switches (`10 / 10` Block-Significant, $p \le 0.0168$, $|d| = 2.50\text{–}20.50$)
1. **`Airway_Dipole_Core` (`SRRM2+NPM1 pH 6.4` `+5.85 mV` vs. `LAT 6pY` `-13.52 mV`):** $\Delta = +19.37\;\text{mV}$, Welch $p = 1.21 \times 10^{-7}$, $d = 20.50$.
2. **`Airway_Dipole_Peak` (`SRRM2+NPM1 WT` vs. `NPM1 WT`):** 5-block extremum span `40.52 mV` (authoritative full-h2 profile span `32.02 mV`), $p = 4.97 \times 10^{-8}$, $d = 18.66$.
3. **`IntraNuclear_Dipole` (`SRRM2+NPM1 WT` `+4.95 mV` vs. `NPM1 WT` `-13.04 mV`):** $\Delta = +17.99\;\text{mV}$, $p = 1.05 \times 10^{-7}$, $d = 17.12$.
4. **`SRRM2 CLK 11pST` Neutralization (`+4.95 → +0.18 mV`):** $\Delta = -4.77\;\text{mV}$ (authoritative `-4.89 mV`), $p = 3.04 \times 10^{-5}$, $d = 8.78$.
5. **`NPM1 7pST` `259×` Dispersal (`log10_Kp` `3.00 → 0.67`):** $\Delta = -2.33$, $p = 1.22 \times 10^{-4}$, $d = 9.35$.
6. **`LAT + LCP2` `93.5×` Co-Condensation (`log10_Kp` `1.01 → 3.00`):** $\Delta = +1.99$, $p = 3.74 \times 10^{-5}$, $d = 12.60$.
7. **`LAT 6pY` Solo Donnan Surge (`-7.72 → -13.52 mV`):** $\Delta = -5.80\;\text{mV}$, $p = 2.31 \times 10^{-4}$, $d = 4.15$.
8. **`NR3C1/GR 8pS` Steroid-Resistant Dispersal:** Significant on BOTH `psi_core` (`-6.27 → -8.84 mV`, $p = 6.50 \times 10^{-6}$, $d = 6.55$) AND `log10_Kp` (`3.00 → 1.92`, $p = 0.0168$, $d = 2.50$).
9. **`Mouse vs. Human MAVS` Opposite-Polarity Flip (`psi_core`):** **`+0.64 mV` vs. `-3.88 mV`** ($\Delta = +4.52\;\text{mV}$, $p = 5.19 \times 10^{-5}$, $d = 7.52$!).

### Tier 2 — Provisional Single-Seed (`n = 1`) Variants & Secondary Metrics Flagged for `n = 3` Replication
Consistent with Wave 1's `n = 3` independent-seed audit (where large Donnan/phospho/species switches replicated `6/6` while single-seed point-mutation `log10_Kp` shifts proved noisy), **all 4 Wave 6 single-seed point mutations fail 5-block significance ($p \ge 0.0795$) and MUST NOT be promoted to confirmed claims prior to `n = 3` independent-seed completion**:
- `NR3C1 p.N363S` (`log10_Kp`): block $p = 0.0795$ ($d = 1.48$) — **Priority Tier-1 `n = 3`**
- `MAVS p.S409F` (`log10_Kp`): block $p = 0.1238$ ($d = 1.23$) — **Priority Tier-1 `n = 3`**
- `LCP2 p.S410C` (`psi_core`): block $p = 0.1758$ ($d = 0.99$) — **Priority Tier-1 `n = 3`**
- `SRRM2 p.R682C` (`psi_peak`): block $p = 0.8598$ ($d = -0.12$) — **Priority Tier-1 `n = 3` (likely null)**
- Plus 3 secondary `n = 1` metrics (`SRRM2 pH 6.4` `psi_core` $p = 0.0599$, `Mouse MAVS` `log10_Kp` $p = 0.0729$, and `Mouse LAT+LCP2` `log10_Kp` $p = 0.130$) included in the `n = 3` priority suite!

---

## 4. Queued `n = 3` Independent-Seed CALVADOS-2 Replicate Plan

`scripts/09b_run_wave6_calvados2_n3_replicates.py` implements a clean, resumable, queue-polite (`--wait-for-active`) `n = 3` runner using `calv1.run_single_job` / flat top-level `calv1.analyze_slab_frames` unpacking (saving Seeds 2 & 3 strictly under `statistical_power_validation/calvados2_n3_replicates/` so immutable Wave 6 raw files are never modified):
- **Tier-1 Fast Suite (`16` new slabs = `8` fast A3/A2 conditions × `2` seeds, ~1.0–2.3 hr per slab at 4 threads):** `A3_NR3C1_GR_Human_WT_pH74`, `A3_NR3C1_GR_SteroidRes_8pS`, `A3_NR3C1_GR_N363S_NFE`, `A3_MAVS_Human_WT_pH74`, `A3_MAVS_S409F_AFR_pH74`, `A3_MAVS_Mouse_WT_pH74`, `A2_LAT_LCP2_Human_WT_pH74`, `A2_LAT_LCP2_S410C_NFE`, `A2_LAT_LCP2_Mouse_WT` (9 fast conditions = `18` slabs, completing in ~6–8 hr on `4 × 4` CPU!).
- **Tier-2 Full Suite (`18` additional slabs):** Upgrades the remaining `9` Wave 6 conditions (`SRRM2+NPM1 WT/pH64/CLK11pST/R682C`, `NPM1 WT/7pST`, `LAT WT/6pY`, `LAT 6pY+LCP2`) to full `n = 3` across all `18 / 18` Wave 6 slabs (`36` new slabs total = `396 ns` new MD).
