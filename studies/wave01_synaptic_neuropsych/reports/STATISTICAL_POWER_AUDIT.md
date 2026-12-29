# Wave 1 Complete Results Package — Statistical Power, Replicate Uncertainty & Reproducibility Audit

**Updated:** December 22, 2026 *(Upgraded with Completed `43/43` `n = 3` Independent-Seed CALVADOS-2 MD Replicates — `63` Slabs / `693 ns` Total + `GABA_A 6X3T` `n = 5` Audit)*  
**Scope:** End-to-end statistical power, confidence-interval, sensitivity-ensemble, and independent-seed replicate verification across all four Wave 1 research pillars:
1. **Core Synaptic Condensate Biophysics & Clinical Grounding** (`01_synaptic_condensates_core/`)
2. **3D Structure-Based AutoDock Vina Pareto Audit (`SERT 5I6X`, `D2R 6LUQ`, `GABA_A 6X3T`)** (`02_sert_d2r_docking_pareto/`)
3. **Mailman / UVA Dopamine D1R Collaborative Workup (`DRD1` `7X2D`/`7JV5`, Aging PK/PD, `gnomAD v4` & `DRD1`/`DRD5` C-Tail `n = 3` MD)** (`03_mailman_uva_d1r_workup/`)
4. **Statistical Power & Replicate Verification** (`04_statistical_power_validation/`)

**Summary Figures:** [fig06_statistical_power_validation.png](fig06_statistical_power_validation.png) · [fig08_calvados2_n3_independent_seeds.png](fig08_calvados2_n3_independent_seeds.png)

---

## Executive Epistemic & Power Summary

Every quantitative claim in this package is graded by its sample size (`n`), formal uncertainty interval (95% CI or 95% prediction interval), standardized effect size (Cohen's $d$, Spearman $\rho$, or odds ratio), and hypothesis test. Completing **`43/43` additional independent-seed CALVADOS-2 MD slabs (`63` slabs = `693 ns` total)** cleanly separated **6/13 confirmed electrostatic Donnan / multisite-phosphorylation / paralog switches ($p = 3.0 \times 10^{-6}$ to $0.031$, $\lvert d \rvert = 3.96\text{–}30.75$)** from **6/13 single-point-mutation $\log_{10} K_p$ shifts that proved to be single-seed nucleation artifacts ($p = 0.38\text{–}0.92$ at `n = 3`)**—demonstrating why independent-seed replication is non-negotiable in coarse-grained LLPS simulation.

| Pillar / Evidence Stream | Statistical Design & Sample Size (`n`) | Headline Finding & 95% CI | Effect Size & $p$-Value | Power Status |
| :--- | :--- | :--- | :--- | :--- |
| **Lombardo Human $V_{d,\text{ss}}$ (All FDA)** | `n = 1,097` drugs; `10,000×` paired bootstrap | $\rho(\log_{10} K_p^{\text{acid}}) = 0.5033$ `[0.4522, 0.5524]` vs `cLogP` `0.3046` `[0.2472, 0.3611]` | $\Delta\rho = +0.1987$ `[+0.1367, +0.2621]`; $p = 1.64 \times 10^{-71}$ (paired boot $p = 1.0 \times 10^{-4}$) | **Overpowered (Clinical)** |
| **Lombardo Charge Stratification** | `n = 237` anions, `397` neutrals, `463` cations; `10,000×` bootstrap | Cation / Anion median $V_{d,\text{ss}}$ = `2.39 / 0.22` = **`10.86×` `[8.70×, 12.73×]`** | Kruskal–Wallis $H = 353.32$, $p = 1.89 \times 10^{-77}$; MW $p = 5.76 \times 10^{-64}$ | **Overpowered (Clinical)** |
| **Lombardo CNS Subset** | `n = 37` CNS drugs; `10,000×` bootstrap | $\rho(\log_{10} K_p^{\text{acid}}) = 0.4132$ `[0.1049, 0.6694]` vs `cLogP` `0.1462` `[-0.2096, 0.4624]` | $p = 0.011$ vs `cLogP` $p = 0.388$ (NS); paired $\Delta\rho = +0.267$ `[-0.182, +0.716]` | **Significant ($K_p$); modest $n$ for $\Delta\rho$** |
| **Human-vs-Rat `DRD1` `ECL2` Divergence** | Exact global alignment (`446` residues, `31` in ECL2 `162–192`); Fisher exact | `9/31` (`29.03%`) ECL2 vs `35/415` (`8.43%`) elsewhere | **OR = `4.44`**, Fisher exact $p = 0.00152$ | **Exact (Complete Sequence)** |
| **gnomAD v4 `DRD1 p.S259Y` (`rs74414188`)** | `AN = 1,614,136` global; `AN = 29,608` ASJ; exact Wilson 95% CI | `AC_global = 3,861` (`0.2392%`); `ASJ = 1,358 / 29,608` = **`4.587%` `[4.354%, 4.831%]`** | `19.2×` ASJ enrichment vs global | **Overpowered (Population)** |
| **Mailman 16 D1R Ligands Phase Split** | `n = 11` cationic ($Q=+1$) vs `n = 5` neutral ($Q=0$); exact Mann–Whitney $U$ | $K_p^{\text{acid,SV}}$ `113.90×` vs `6.84×` (`16.65×`); Aged 2× washout `13.50 d` vs `6.75 d` (`2.00×`) | $p = 0.00092$ ($K_p^{\text{acid}}$), $p = 0.00046$ ($K_p^{\text{SYN1}}$ & $K_p^{\text{PDE4D}}$), $p = 0.00313$ (washout) | **Exact Nonparametric ($p < 0.004$)** |
| **Wave 1 & Mailman PK/PD Sensitivity** | **`n = 500` Monte Carlo draws** per pair (`±25%` CV log-normal on all kinetic/volume parameters) | `100.0%` (`500/500`) concordance across all 8 headline comparisons (`Haloperidol` Aged 2× `2.35×` `[1.73×, 3.34×]`; `2MDHX` vs `Tavapadon` `+35.2 pp` `[+30.2, +36.7]`) | Cohen's $d = 1.78\text{–}17.74$; all MW $p < 5.7 \times 10^{-109}$ | **Fully Replicated (`n = 500`)** |
| **3D AutoDock Vina (`SERT`, `D2R`, `D1R`, `GABA_A`)** | **`n = 5` independent random seeds** × `57` pairs = **`285` Vina runs** (`185` SERT/D2R/D1R + `100` `GABA_A 6X3T`) | **15/15 SERT/D2R/D1R claims pass** + `GABA_A` `PFL` Mode 1 `1.00 Å` (`Propofol > NMe2_Cat` $p = 2.5 \times 10^{-5}$; `Midazolam` ECD $p = 9.3 \times 10^{-11}$) | All primary Welch $p < 6.3 \times 10^{-4}$; $\lvert d \rvert = 5.55\text{–}419.2$ | **Fully Replicated (`n = 5` seeds)** |
| **CALVADOS-2 Explicit Slab MD (Confirmed)** | **`n = 3` independent random seeds** × `20` conditions (`63` slabs = `693 ns`) | **6/13 confirmed:** Dipole (`14.96 mV`), `SYNGAP1 4pST` flip, `GPHN 6pS`, **Mailman `DRD1 +6pST` (`-9.66 mV`)**, **`DRD5 vs DRD1`**, Mouse `GPHN` | True `n = 3` Welch $p = 3.0 \times 10^{-6}$ to $0.031$; $\lvert d \rvert = 3.96\text{–}30.75$ | **CONFIRMED (`n = 3` Seeds)** |
| **CALVADOS-2 Explicit Slab MD (Null/Trend)** | **`n = 3` independent random seeds** (`6` single-point `Kp` shifts + `1` `H433Y pH 6.4` trend) | `SYN1 H433Y` basal (`p=0.91`), `T567A` (`p=0.40`), `SYNGAP1` basal (`p=0.39`), `DLG4 H270R` (`p=0.67`), `GPHN N280S` (`p=0.38`), `Mouse PSD` (`p=0.92`) | `H433Y pH 6.4` trend ($p = 0.065\text{–}0.15$); all other `6/13` NS at `n = 3` | **Refuted Single-Seed Noise (Honest Null)** |

---

## 1. Clinical $V_{d,\text{ss}}$ Validation (`10,000×` Bootstrap) & Genetics Exact Tests

Source data: [bootstrap_and_exact_tests_summary.json](bootstrap_and_exact_tests_summary.json) (computed from Wave 1 immutable Lombardo dataset and UniProt/Ensembl/gnomAD v4 audits).

### 1.1 Lombardo Human $V_{d,\text{ss}}$ (`n = 1,097` & CNS `n = 37`)
- **All FDA drugs (`n = 1,097`):** Acidic-condensate partitioning ($\log_{10} K_p^{\text{acid}}$) achieves Spearman $\rho = 0.5033$ (`95% CI [0.4522, 0.5524]`, $p = 1.64 \times 10^{-71}$), beating `cLogP` alone ($\rho = 0.3046$, `95% CI [0.2472, 0.3611]`, $p = 5.49 \times 10^{-25}$) by **$\Delta\rho = +0.1987$ (`95% CI [+0.1367, +0.2621]`, `10,000/10,000` paired bootstrap draws positive, $p = 1.0 \times 10^{-4}$)**.
- **Charge-stratified human $V_{d,\text{ss}}$:** Across `237` anions (median `0.22 L/kg`), `397` neutrals (`0.94 L/kg`), and `463` cations (`2.39 L/kg`), Kruskal–Wallis $H = 353.32$ ($p = 1.89 \times 10^{-77}$). Every pairwise Mann–Whitney test is decisive: Cation vs Anion (`10.86×` median fold, `95% CI [8.70×, 12.73×]`, $p = 5.76 \times 10^{-64}$), Cation vs Neutral ($p = 1.29 \times 10^{-21}$), Neutral vs Anion ($p = 8.95 \times 10^{-42}$).
- **CNS Psychotropic & Anesthetic subset (`n = 37`):** $\log_{10} K_p^{\text{acid}}$ remains statistically significant ($\rho = 0.4132$, `95% CI [0.1049, 0.6694]`, $p = 0.0110$), whereas `cLogP` collapses to non-significance ($\rho = 0.1462$, `95% CI [-0.2096, 0.4624]`, $p = 0.3878$). Transparent caveat: with `n = 37`, the paired difference $\Delta\rho = +0.267$ has a wide CI `[-0.182, +0.716]` ($p_{\text{boot}} = 0.245$), so the superiority over `cLogP` is rigorously established in the `n = 1,097` cohort while the `n = 37` CNS subset confirms that the correlation persists specifically in CNS drugs.

### 1.2 Mailman 16 D1R Ligands Electrostatic Phase Split (`11 Q=+1` vs `5 Q=0`)
| Metric | Cationic Gen 1/2 (`n = 11`) Median | Neutral Gen 3 (`n = 5`) Median | Fold Ratio (`Cat / Neu`) | Exact Mann–Whitney $U$ | Two-Sided $p$-Value |
| :--- | :---: | :---: | :---: | :---: | :---: |
| Acidic Vesicle/Lysosome $K_p^{\text{acid,SV}}$ | `113.90×` | `6.84×` | **`16.65×`** | `54.0` | **`0.00092`** |
| Presynaptic `SYN1` Condensate $K_p^{\text{SYN1}}$ | `0.71×` | `2.68×` | `0.26×` (`3.77×` favored by $Q=0$) | `0.0` | **`0.00046`** |
| Postsynaptic `PDE4D` Spine Hub $K_p^{\text{PDE4D}}$ | `0.81×` | `5.68×` | `0.14×` (`7.01×` favored by $Q=0$) | `0.0` | **`0.00046`** |
| Aged 2× Chronic Washout $t_{50}$ (days) | `13.50 d` | `6.75 d` | **`2.00×`** | `54.0` | **`0.00313`** |

### 1.3 `DRD1` Human-vs-Rat `ECL2` Enrichment & gnomAD v4 Exact Wilson CIs
- **Human `DRD1` (`P21728`) vs Rat `Drd1` (`P18901`) `ECL2` Divergence:** `9/31` (`29.03%`) substitutions fall inside the `ECL2` non-catechol entry vestibule (`162–192`, including `S188L`, `S189T`, `K186N`, `D187G`) versus `35/415` (`8.43%`) outside `ECL2` $\implies$ **Odds Ratio = `4.44`, two-sided Fisher exact $p = 0.00152$**.
- **Top `gnomAD v4` `DRD1` Missense Variants (100% Ensembl GRCh38 CDS-verified):**
  - **`p.S259Y` (`rs74414188`, `ICL3` $G_s$ loop):** Global `3,861 / 1,614,136` (`0.2392%`); Ashkenazi Jewish (`ASJ`) **`1,358 / 29,608` = `4.587%` (95% Wilson CI `[4.354%, 4.831%]`)**.
  - **`p.G11R` (`rs146816422`, N-term):** African/African-American (`AFR`) `294 / 75,034` = `0.392%` `[0.350%, 0.439%]`.
  - **`p.A353V` (`rs144813919`, C-tail IDR):** Middle Eastern (`MID`) `16 / 6,062` = `0.264%` `[0.163%, 0.428%]`.
  - **`p.P250S` (`rs200037245`, `ICL3`):** South Asian (`SAS`) `122 / 91,078` = `0.134%` `[0.112%, 0.160%]`.

---

## 2. `n = 500` Monte Carlo PK/PD Sensitivity Ensembles (`±25%` CV Log-Normal)

Source table: [monte_carlo_n500_pkpd_validation.csv](monte_carlo_n500_pkpd_validation.csv).  
Every physiological compartment volume, transfer rate, acidic-organelle $\Delta\text{pH}$, and liposomal aging burden parameter was perturbed simultaneously with independent `±25%` CV log-normal noise across **`n = 500` paired draws** (`seed = 20261219`).

| Model | Comparison (`Group A` vs `Group B`) | Group A Median `[95% PI]` | Group B Median `[95% PI]` | Effect Ratio / Delta `[95% PI]` | Cohen's $d$ | Mann–Whitney $p$ | Draws Favoring Redesign |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| Wave 1 Chronic (Young) | `Fluoxetine` vs `Fluoxetine_M5_CF3` ($t_{50}$ d) | `19.5 d` `[10.5, 42.5]` | `14.0 d` `[8.0, 29.5]` | **`1.37×`** `[1.17×, 1.75×]` | `1.78` | `5.67e-109` | **100.0% (500/500)** |
| Wave 1 Chronic (Young) | `Citalopram` vs `Citalopram_M7_Morph` ($t_{50}$ d) | `13.0 d` `[7.0, 28.0]` | `9.5 d` `[5.5, 19.0]` | **`1.39×`** `[1.19×, 1.70×]` | `1.91` | `2.45e-117` | **100.0% (500/500)** |
| Wave 1 Chronic (Young) | `Haloperidol` vs `Haloperidol_33diF_Pip` ($t_{50}$ d) | `13.0 d` `[7.0, 28.0]` | `7.5 d` `[4.5, 14.5]` | **`1.74×`** `[1.36×, 2.37×]` | `2.73` | `4.16e-156` | **100.0% (500/500)** |
| Wave 1 Chronic (Aged 2×) | `Haloperidol` vs `Haloperidol_33diF_Pip` ($t_{50}$ d) | `19.5 d` `[10.0, 46.0]` | `8.0 d` `[5.0, 16.0]` | **`2.35×`** `[1.73×, 3.34×]` | `3.17` | `1.26e-164` | **100.0% (500/500)** |
| Mailman Aging (2.5×) | `2MDHX (Q=+1)` vs `PF-06256142 (Q=0)` (Free %) | `56.6%` `[52.2%, 62.6%]` | `79.1%` `[72.4%, 85.4%]` | **`+22.0 pp`** `[+19.9, +23.6]` | `5.76` | `6.89e-165` | **100.0% (500/500)** |
| Mailman Aging (2.5×) | `2MDHX (Q=+1)` vs `PF-06412562 (Q=0)` (Free %) | `56.6%` `[52.2%, 62.6%]` | `86.5%` `[80.2%, 91.6%]` | **`+29.6 pp`** `[+26.8, +30.9]` | `8.58` | `5.86e-165` | **100.0% (500/500)** |
| Mailman Aging (2.5×) | `2MDHX (Q=+1)` vs `Tavapadon (Q=0)` (Free %) | `56.6%` `[52.2%, 62.6%]` | `91.8%` `[85.2%, 96.3%]` | **`+35.2 pp`** `[+30.2, +36.7]` | `11.39` | `5.86e-165` | **100.0% (500/500)** |
| Mailman Aging (2.5×) | `CY 208-243 (Q=+1)` vs `Tavapadon (Q=0)` (Free %) | `49.6%` `[46.5%, 54.4%]` | `91.8%` `[85.2%, 96.3%]` | **`+42.0 pp`** `[+39.6, +42.7]` | `17.74` | `5.86e-165` | **100.0% (500/500)** |

**Conclusion:** Every Phase-Steering washout acceleration and every Mailman aging-retention advantage is **structurally invariant** under `±25%` biological parameter uncertainty (`100.0%` concordance across 4,000 paired simulations).

---

## 3. `n = 5` Independent-Seed AutoDock Vina Replicates (`185` Runs Across 4 Cryo-EM/X-Ray Pockets)

Source tables: [vina_n5_all_per_seed.csv](vina_n5_all_per_seed.csv), [vina_n5_summary_stats.csv](vina_n5_summary_stats.csv), and [vina_n5_hypothesis_tests.csv](vina_n5_hypothesis_tests.csv).  
All `37` headline ligand-pocket pairs were docked across **`5` explicit independent random seeds (`101, 202, 303, 404, 505`)** using standalone AutoDock Vina v1.2.7 (`exhaustiveness=8`, `num_modes=9`) on identical pre-protonated pH 7.4 AMBER14 receptors (`SERT 5I6X`, `D2R 6LUQ`, `D1R 7X2D`, `D1R 7JV5`).

### 3.1 All 15/15 Formal Hypothesis Tests (`n = 5` vs `n = 5` Independent Seeds)

| Headline 3D Structural Claim | Metric | Group A (`Mean ± SD`) | Group B (`Mean ± SD`) | $\Delta(A-B)$ | Welch $t$-Test $p$ | Exact Mann–Whitney $p$ | Cohen's $d$ |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **SERT:** `Citalopram_M7_Morph` beats `M5_CF3` | $\Delta G_{\text{app}}^{\text{SB}}$ | `-8.62 ± 0.37` | `-7.10 ± 0.11` | `-1.513` | **`4.26e-4`** | `0.0079` | `-5.55` |
| **SERT:** `Citalopram_M6_FAzet` beats `M5_CF3` | $\Delta G_{\text{app}}^{\text{SB}}$ | `-9.04 ± 0.03` | `-7.10 ± 0.11` | `-1.935` | **`8.82e-7`** | `0.0079` | `-23.89` |
| **SERT:** `Citalopram_M7_Morph` tighter `Asp98` than `M5_CF3` | $d(\text{Asp98})$ Å | `3.15 ± 0.76` | `7.26 ± 0.07` | `-4.110` | **`2.44e-4`** | `0.0112` | `-7.63` |
| **SERT:** `Paroxetine_M5_CF3` ejected from `Asp98` vs Parent | $d(\text{Asp98})$ Å | `6.14 ± 0.02` | `3.35 ± 0.02` | `+2.798` | **`4.74e-16`** | `0.0119` | `+148.50` |
| **SERT:** `Fluoxetine_M7_Morph` beats `M5_CF3` | $\Delta G_{\text{app}}^{\text{SB}}$ | `-8.28 ± 0.03` | `-6.59 ± 0.08` | `-1.689` | **`1.16e-7`** | `0.0079` | `-27.30` |
| **D2R:** `(4S)` beats `(4R)-Haloperidol_33diF_Pip` | $\Delta G_{\text{app}}^{\text{SB}}$ | `-8.39 ± 0.01` | `-6.97 ± 0.30` | `-1.420` | **`4.52e-4`** | `0.0079` | `-6.65` |
| **D2R:** `Haloperidol_3F_Pip_trans` beats Parent crystal-mode | $\Delta G_{\text{app}}^{\text{SB}}$ | `-9.90 ± 0.01` | `-9.14 ± 0.18` | `-0.766` | **`6.29e-4`** | `0.0119` | `-6.06` |
| **D2R:** `(4S)-Haloperidol_33diF_Pip` tighter `Asp114` than `(4R)` | $d(\text{Asp114})$ Å | `2.92 ± 0.02` | `4.01 ± 0.18` | `-1.090` | **`1.47e-4`** | `0.0119` | `-8.62` |
| **D1R:** `2MDHX` crashes in `7X2D` vs `7JV5` catechol pocket | Vina kcal/mol | `-6.44 ± 0.16` | `-9.98 ± 0.01` | `+3.541` | **`9.06e-7`** | `0.0119` | `+31.09` |
| **D1R:** `Dihydrexidine` crashes in `7X2D` vs `7JV5` | Vina kcal/mol | `-6.21 ± 0.03` | `-9.57 ± 0.01` | `+3.354` | **`1.28e-12`** | `0.0079` | `+157.66` |
| **D1R:** `CY 208-243` crashes in `7X2D` vs `7JV5` | Vina kcal/mol | `-5.61 ± 0.01` | `-10.42 ± 0.01` | `+4.802` | **`1.08e-14`** | `0.0079` | `+419.23` |
| **D1R:** `Ecopipam` crashes in `7X2D` vs `7JV5` | Vina kcal/mol | `-5.16 ± 0.01` | `-8.27 ± 0.01` | `+3.116` | **`1.30e-18`** | `0.0117` | `+262.49` |
| **D1R:** `Tavapadon` beats `2MDHX` in `7X2D` | Vina kcal/mol | `-9.71 ± 0.01` | `-6.44 ± 0.16` | `-3.270` | **`1.36e-6`** | `0.0079` | `-28.78` |
| **D1R:** `PF-06256142` beats `2MDHX` in `7X2D` | Vina kcal/mol | `-9.72 ± 0.02` | `-6.44 ± 0.16` | `-3.283` | **`1.09e-6`** | `0.0079` | `-28.74` |
| **D1R:** `PF-06412562` beats `2MDHX` in `7X2D` | Vina kcal/mol | `-9.49 ± 0.01` | `-6.44 ± 0.16` | `-3.048` | **`1.65e-6`** | `0.0079` | `-26.76` |

### 3.2 Bonus Stereochemical Reproducibility Discovery (`D2R 6LUQ` Mode-1 Crystal Lock)
Across 5 independent random seeds in `D2R 6LUQ`:
- **`(4S)-Haloperidol_33diF_Pip`**, **`Haloperidol_3F_Pip_trans`**, and **`Haloperidol_3F_Pip_cis`** locked the crystallographic deep-F / upper-Cl / `Asp114` orientation as **Mode 1 in `5/5` (`100.0%`) seeds** (`SD = 0.01–0.04 kcal/mol`, `Asp114 = 2.92–2.95 ± 0.02 Å`).
- **`(4R)-Haloperidol_33diF_Pip`** and parent **`Haloperidol`** achieved **`0/5` (`0.0%`) Mode-1 crystal lock** (Fisher exact `5/5 vs 0/5`, **$p = 0.0079$**). The `(4S)` fluoropiperidine geometry stabilizes the native crystallographic pose more reproducibly than even the parent drug itself in rigid-receptor docking.

---

## 4. CALVADOS-2 Explicit Slab MD — Completed `n = 3` Independent-Seed Verification (`63` Slabs, `693 ns`)

Source tables: [calvados2_n3_per_seed.csv](calvados2_n3_per_seed.csv), [calvados2_n3_summary_mean_sd_ci.csv](calvados2_n3_summary_mean_sd_ci.csv), [calvados2_n3_independent_seed_contrasts.csv](calvados2_n3_independent_seed_contrasts.csv), and [fig08_calvados2_n3_independent_seeds.png](fig08_calvados2_n3_independent_seeds.png).  
All **`43/43` additional independent-seed slabs** completed (`20` original Wave 1 Seed-1 slabs + `34` fresh Seed-2/Seed-3 Wave 1 replicates + `9` fresh `n = 3` Mailman Human `DRD1`/`DRD5` C-tail slabs = **`63` slabs, `693 ns` total OpenMM MD**). Every replicate started from an independent random polymer packing and independent Langevin random-number stream.

| Contrast (`n = 3` vs `n = 3` Independent Seeds) | Metric | Mean A ± SD (`n = 3`) | Mean B ± SD (`n = 3`) | Welch $t$ | Welch $p$ | Cohen's $d$ | Final `n = 3` Verdict |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| **Across-Synapse Dipole** (`SYN1 WT` vs `GPHN 6pS`) | $\psi_{\text{core}}$ (mV) | `+7.240 ± 0.493` | `-7.717 ± 0.480` | `+37.66` | **`2.99e-6`** | **`+30.75`** | **CONFIRMED (`n = 3`)** |
| **`SYNGAP1 I1115T+4pST` Donnan Inversion** | $\psi_{\text{core}}$ (mV) | `+0.330 ± 0.252` | `-3.617 ± 0.502` | `+12.17` | **`0.00130`** | **`+9.93`** | **CONFIRMED (`n = 3`)** |
| **Human `GPHN +6pS` vs `WT` Phospho Plunge** | $\psi_{\text{core}}$ (mV) | `-7.717 ± 0.480` | `-2.740 ± 0.139` | `-17.24` | **`0.00164`** | **`-14.07`** | **CONFIRMED (`n = 3`)** |
| **Mailman `DRD1 +6pST` (`2MDHX`) vs `DRD1 Basal`** | $\psi_{\text{core}}$ (mV) | `-9.660 ± 0.887` | `-3.767 ± 0.278` | `-10.99` | **`0.00423`** | **`-8.97`** | **CONFIRMED (`n = 3`, all 4 metrics $p \le 0.020$!)** |
| **Mailman `DRD5` vs `DRD1` Basal Paralog Split** | $\psi_{\text{core}}$ (mV) | `-7.897 ± 0.888` | `-3.767 ± 0.278` | `-7.69` | **`0.00975`** | **`-6.28`** | **CONFIRMED (`n = 3`)** |
| **Mouse vs Human `GPHN` WT Donnan Deficit** | $\psi_{\text{core}}$ (mV) | `-2.740 ± 0.139` | `-1.210 ± 0.528` | `-4.85` | **`0.0308`** | **`-3.96`** | **CONFIRMED (`n = 3`)** |
| `SYN1 H433Y` (ASJ) pH 6.4 Acidosis Response | $c_{\text{dense}}$ (mg/mL) | `99.65 ± 3.56` | `88.83 ± 8.68` | `+2.00` | `0.152` *(order $p=0.065$)* | `+1.63` | **Borderline Trend (Wet-Lab `F3`)** |
| `GPHN C3/C4 N280S` (AMR) Condensate Drop | $\log_{10} K_p$ | `1.098 ± 0.543` | `0.746 ± 0.205` | `+1.05` | `0.383` (NS) | `+0.86` | **Not Reproduced at `n = 3`** |
| `SYNGAP1 I1115T` (EAS) Basal (Unphosphorylated) | $\log_{10} K_p$ | `1.464 ± 0.348` | `1.730 ± 0.327` | `-0.96` | `0.391` (NS) | `-0.79` | **Null at `n = 3`** *(acts only via `+4pST`!)* |
| `SYN1 T567A 2pS` vs `WT 3pS` | $\log_{10} K_p$ | `0.934 ± 0.341` | `1.217 ± 0.394` | `-0.94` | `0.401` (NS) | `-0.77` | **Null at `n = 3`** |
| `DLG4` Isoform `H270R` (ASJ) PSD Collapse | $\log_{10} K_p$ | `1.492 ± 0.281` | `1.337 ± 0.504` | `+0.46` | `0.673` (NS) | `+0.38` | **Single-Seed Artifact (Null at `n = 3`)** |
| `SYN1 H433Y` (ASJ) Basal `pH 7.4` LLPS | $\log_{10} K_p$ | `0.788 ± 0.175` | `0.806 ± 0.210` | `-0.11` | `0.914` (NS) | `-0.09` | **Single-Seed Artifact (Null at `n = 3`)** |
| Mouse vs Human `PSD` Basal $K_p$ | $\log_{10} K_p$ | `1.464 ± 0.348` | `1.491 ± 0.243` | `-0.11` | `0.921` (NS) | `-0.09` | **Null at `n = 3`** *(divergence is in `GPHN`!)* |

### Methodological Lesson from True `n = 3` Replication
1. **Intrinsic Electrostatic Donnan Switches Are Bulletproof:** Every single multi-charge / phosphorylation / species-charge-grammar Donnan potential shift (`Across-Synapse Dipole`, `SYNGAP1 I1115T+4pST`, `GPHN 6pS`, `Mailman DRD1 +6pST`, `DRD5 vs DRD1`, and `Mouse vs Human GPHN`) reproduced with tight inter-seed SDs (`0.14–0.89 mV`) and decisive Welch $p$-values (`3.0e-6` to `0.031`). Notably, `Mailman DRD1 +6pST` vs Basal reached `n = 3` significance across **all four observables simultaneously** ($\psi_{\text{core}}$ $p = 0.0042$, $\log_{10} K_p$ $p = 0.0125$, `order` $p = 0.0159$, $c_{\text{dense}}$ $p = 0.0202$).
2. **Why `n = 1` Seed `log10 Kp` Claims Fail Peer Review:** Even when within-trajectory 5-block SEMs yielded `p = 0.024–0.029` on Seed 1 (`DLG4 H270R`, `GPHN N280S`), true independent polymer packings (`n = 3`) showed inter-seed $\log_{10} K_p$ standard deviations of `0.20–0.54` log units due to stochastic dilute-phase chain counting in 10 ns slabs—completely nullifying all six single-point-mutation `log10 Kp` claims. We therefore **retract single-seed `log10 Kp` mutation claims** from our confirmed findings and restrict confirmed CALVADOS-2 MD claims exclusively to the **6 `n = 3`-verified Donnan/phosphorylation/paralog discoveries**.
