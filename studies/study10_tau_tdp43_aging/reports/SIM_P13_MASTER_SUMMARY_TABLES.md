# Sim_P13 Master Summary Tables & Statistical Audit

**Campaign:** `Sim_P13_Tau_TDP43_Aging_and_cMod_Rescue` (36/36 GPU Jobs Completed, 0 Failures)  
**Total Compute:** `17.86 GPU-hours` (`P13A`: 1.73 h | `P13B`: 15.58 h | `P13C`: 0.56 h)  
**Debye-Hückel Calibration (all 24 CG jobs):** `T = 310.15 K`, `I = 0.15 M`, `ε_r = 74.1367`, `ℓ_B = 0.7267 nm`, `κ = 1.2845 nm⁻¹`, `λ_D = 0.7785 nm` (Exact Physical Calibration Verified)  
**PBC Integrity (all 12 Explicit-Water MD jobs):** 100% clean triclinic unwrapping (`max single-frame Cα jump = 4.35–6.96 Å`, zero imaging jumps)  

---

## Table 1. Suite P13A Bidirectional Condensate Thermodynamics & Hysteresis Audit (18 × 30 ns CALVADOS-2)

> **Modeling Transparency Note:** Familial aging variants `P301L` (`ε_scale = 1.15`), `M337V` (`ε_scale = 1.05`), and `A315T/Q331K` (`ε_scale = 1.12`) combine the explicit primary-sequence substitution with phenomenological aging-compaction interaction scaling to represent cross-β/helical maturation. `WT`, `AT8 4pST`, `I277P/I308P`, `CK1 pS409/pS410`, and `6AroA` are strictly unscaled (`ε_scale = 1.00`).

| Condition | Axis | ε_scale | $K_p$ (Slab / Disp) | $c_{\text{dense}}$ Slab / Disp (mg/mL) | $f_{\text{core40}}$ Slab / Disp | $\Delta G_{\text{transfer}}$ Slab / Disp (kJ/mol) | Convergence Grade |
|---|---|---:|---:|---:|---:|---:|---|
| `Tau_K18_WT_RNA` | Tau Axis | 1.00 | 1.72 / 1.34 | 48.2 / 43.9 | 0.5018 / 0.4424 | -1.40 / -0.76 | MODEST_NUCLEATION_LAG |
| `Tau_AT8_4pST_Self` | Tau Axis | 1.00 | 1.57 / 1.22 | 65.9 / 58.8 | 0.4801 / 0.4415 | -1.17 / -0.52 | MODEST_NUCLEATION_LAG |
| `Tau_K18_P301L_Aging` | Tau Axis | 1.15 | 2.02 / 1.64 | 51.3 / 50.5 | 0.5270 / 0.4871 | -1.82 / -1.28 | MODEST_NUCLEATION_LAG |
| `Tau_K18_I277P_I308P` | Tau Axis | 1.00 | 1.49 / 1.87 | 44.6 / 44.3 | 0.4570 / 0.5147 | -1.03 / -1.61 | MODEST_NUCLEATION_LAG |
| `TDP43_LCD_WT` | TDP-43 Axis | 1.00 | 1.90 / 1.90 | 55.8 / 55.1 | 0.5285 / 0.5081 | -1.65 / -1.66 | EXACT_CONVERGED |
| `TDP43_ALS_M337V` | TDP-43 Axis | 1.05 | 6.84 / 3.02 | 103.0 / 91.3 | 0.7259 / 0.6101 | -4.96 / -2.85 | SLOW_NUCLEATION_HYSTERESIS |
| `TDP43_ALS_A315T_Q331K` | TDP-43 Axis | 1.12 | 46.28 / 19.62 | 161.6 / 151.3 | 0.9480 / 0.8992 | -9.89 / -7.67 | MODEST_NUCLEATION_LAG |
| `TDP43_CK1_pS409_pS410` | TDP-43 Axis | 1.00 | 2.03 / 1.60 | 77.1 / 53.3 | 0.5535 / 0.4934 | -1.83 / -1.21 | MODEST_NUCLEATION_LAG |
| `TDP43_KillSwitch_6AroA` | TDP-43 Axis | 1.00 | 1.28 / 2.13 | 48.8 / 59.8 | 0.4464 / 0.5250 | -0.64 / -1.95 | MODEST_NUCLEATION_LAG |

### Table 1B. Suite P13A Pairwise Inferential Statistical Contrasts (Pooled 10 Equilibrium Blocks: 5 Slab + 5 Disp)

| Contrast | Mean $c_{\text{dense}}$ A vs B (mg/mL) | $\Delta c_{\text{dense}}$ (Fold) | Hedges' $g$ ($c_{\text{dense}}$) | Welch $p$ ($c_{\text{dense}}$) | $\Delta f_{\text{core40}}$ | Welch $p$ ($f_{\text{core40}}$) |
|---|---:|---:|---:|---:|---:|---:|
| Tau: P301L Aging vs WT | 50.9 vs 46.0 | +4.9 (1.11×) | +0.97 | 3.67e-02 | +0.0349 | 1.31e-01 |
| Tau: I277P/I308P vs WT | 44.5 vs 46.0 | -1.6 (0.97×) | -0.33 | 4.49e-01 | +0.0138 | 5.15e-01 |
| Tau: P301L vs I277P/I308P | 50.9 vs 44.5 | +6.5 (1.15×) | +1.28 | 7.81e-03 | +0.0212 | 2.96e-01 |
| Tau: AT8 4pST Self-LLPS vs WT+RNA | 62.4 vs 46.0 | +16.3 (1.35×) | +2.47 | 4.30e-05 | -0.0113 | 5.80e-01 |
| TDP-43: ALS M337V vs WT | 97.1 vs 55.5 | +41.7 (1.75×) | +3.42 | 0.00e+00 | +0.1497 | 1.31e-04 |
| TDP-43: ALS A315T/Q331K vs WT | 156.5 vs 55.5 | +101.0 (2.82×) | +9.89 | 0.00e+00 | +0.4053 | 0.00e+00 |
| TDP-43: ALS A315T/Q331K vs M337V | 156.5 vs 97.1 | +59.3 (1.61×) | +5.00 | 0.00e+00 | +0.2556 | 1.00e-06 |
| TDP-43: CK1 pS409/pS410 vs WT | 65.2 vs 55.5 | +9.8 (1.18×) | +0.73 | 1.06e-01 | +0.0052 | 7.70e-01 |
| TDP-43: CK1 pS409/pS410 vs A315T/Q331K | 65.2 vs 156.5 | -91.2 (0.42×) | -7.01 | 0.00e+00 | -0.4001 | 0.00e+00 |
| TDP-43: 6AroA Kill-Switch vs WT | 54.3 vs 55.5 | -1.1 (0.98×) | -0.12 | 7.86e-01 | -0.0326 | 1.33e-01 |
| TDP-43: 6AroA Kill-Switch vs M337V | 54.3 vs 97.1 | -42.8 (0.56×) | -3.82 | 0.00e+00 | -0.1823 | 1.90e-05 |

---

## Table 2. Suite P13B Explicit-Water 4-Layer Amyloid Fibril MD Condition Summary (12 × 15 ns = 180 ns)

> **Topology Audit:** `5O3L` Tau PHF (res 306–378) stacks spatially as `A—C—E—G` (interior core = `C, E`; adjacent pairs `A-C, C-E, E-G`). `7PY2` TDP-43 (res 282–360) stacks spatially as `B—A—D—C` (interior core = `A, D`; adjacent pairs `B-A, A-D, D-C`). Cross-β backbone H-bonds are quantified using parallel-sheet stagger `dr ∈ {-1, 0, +1}` with `d(N,O) ≤ 3.5 Å` and `∠N–H···O ≥ 120°`.

| Condition | n (ns) | Full RMSD (Å) | Core-2 RMSD (Å) | Stack Runner IF (Å) | Stack All-3 IF (Å) | Core-IF Stack (Å) | Cross-β H-Bond (%) | Native $Q$ | Region1 / Region2 RMSF (Å) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `TauPHF_WT` | 3 (45 ns) | 3.06 ± 0.91 | 2.91 ± 0.85 | 4.952 ± 0.099 | 4.940 ± 0.030 | 4.905 ± 0.018 | 66.7 ± 3.4 | 0.9120 | 1.37 / 1.41 |
| `TauPHF_I308P` | 3 (45 ns) | 3.34 ± 0.64 | 2.90 ± 0.66 | 5.113 ± 0.080 | 5.080 ± 0.019 | 4.998 ± 0.087 | 62.6 ± 3.4 | 0.8780 | 1.57 / 1.42 |
| `TDP43_WT` | 2 (30 ns) | 1.49 ± 0.12 | 1.15 ± 0.04 | 4.853 ± 0.004 | 4.903 ± 0.023 | 4.896 ± 0.087 | 63.0 ± 0.6 | 0.9660 | 0.48 / 0.56 |
| `TDP43_M337V` | 2 (30 ns) | 1.69 ± 0.06 | 1.47 ± 0.07 | 4.919 ± 0.034 | 4.956 ± 0.071 | 4.914 ± 0.095 | 62.3 ± 3.1 | 0.9450 | 0.58 / 0.57 |
| `TDP43_A315T` | 2 (30 ns) | 1.62 ± 0.37 | 1.29 ± 0.31 | 4.885 ± 0.043 | 4.901 ± 0.002 | 4.876 ± 0.057 | 61.2 ± 2.1 | 0.9600 | 0.50 / 0.53 |

### Table 2B. Suite P13B Key Site-Specific & Inferential Contrasts (Replicate-Level & 5-Block-Level)

| Comparison | Metric | Mutant vs WT | $\Delta$ (Mut − WT) | Rep Welch $p$ | Rep Hedges' $g$ | Block Welch $p$ | Block Hedges' $g$ |
|---|---|---:|---:|---:|---:|---:|---:|
| 5O3L: I308P vs WT | Runner Interface (A-C) CA Stacking (A) | 5.113 vs 4.952 | +0.161 | 0.0975 | +1.43 | 9.40e-05 | +1.64 |
| 5O3L: I308P vs WT | All-3-Interface Mean CA Stacking (A) | 5.080 vs 4.940 | +0.139 | 0.0043 | +4.49 | 0.00e+00 | +4.11 |
| 5O3L: I308P vs WT | PHF6 (306-311) Local CA Stacking (A) | 6.104 vs 5.094 | +1.010 | 0.0146 | +3.92 | 0.00e+00 | +4.54 |
| 5O3L: I308P vs WT | Site 308 (I308P) CA Stacking (A) | 5.675 vs 4.809 | +0.865 | 0.1947 | +1.25 | 1.98e-04 | +1.77 |
| 5O3L: I308P vs WT | Total Cross-Beta Backbone H-Bond Occupancy (%) | 62.650 vs 66.677 | -4.027 | 0.2184 | -0.95 | 1.01e-03 | -1.30 |
| 5O3L: I308P vs WT | PHF6 (306-311) Backbone H-Bond Occupancy (%) | 45.493 vs 73.477 | -27.983 | 0.0012 | -6.62 | 0.00e+00 | -6.62 |
| 5O3L: I308P vs WT | Interior Core (C+E) CA RMSD (A) | 2.904 vs 2.912 | -0.008 | 0.9904 | -0.01 | 9.77e-01 | -0.01 |
| 5O3L: I308P vs WT | Native Contact Fraction Q | 0.878 vs 0.912 | -0.034 | 0.0589 | -1.95 | 1.00e-06 | -2.34 |
| 7PY2: M337V vs WT | Interior Core (A+D) CA RMSD (A) | 1.468 vs 1.153 | +0.314 | 0.0544 | +3.12 | 5.00e-06 | +2.74 |
| 7PY2: M337V vs WT | Runner Interface (B-A) CA Stacking (A) | 4.919 vs 4.853 | +0.066 | 0.2175 | +1.56 | 5.48e-04 | +1.87 |
| 7PY2: M337V vs WT | All-3-Interface Mean CA Stacking (A) | 4.956 vs 4.903 | +0.053 | 0.4763 | +0.57 | 2.16e-02 | +1.13 |
| 7PY2: M337V vs WT | Site 337 (M337V) CA Stacking (A) | 4.865 vs 4.756 | +0.109 | 0.0955 | +1.82 | 4.19e-04 | +1.97 |
| 7PY2: M337V vs WT | Total Cross-Beta Backbone H-Bond Occupancy (%) | 62.260 vs 62.960 | -0.700 | 0.8035 | -0.18 | 4.15e-01 | -0.36 |
| 7PY2: M337V vs WT | Latch 1 (A:315-B:315) Heavy Min Dist (A) | 3.256 vs 3.247 | +0.010 | 0.3119 | +0.93 | 1.05e-01 | +0.73 |
| 7PY2: M337V vs WT | Latch 2 (A:337-B:337) Heavy Min Dist (A) | 3.477 vs 3.442 | +0.034 | 0.0843 | +2.03 | 1.01e-01 | +0.75 |
| 7PY2: M337V vs WT | Native Contact Fraction Q | 0.945 vs 0.966 | -0.021 | 0.1080 | -3.06 | 0.00e+00 | -3.77 |
| 7PY2: A315T vs WT | Interior Core (A+D) CA RMSD (A) | 1.288 vs 1.153 | +0.135 | 0.6512 | +0.35 | 1.35e-01 | +0.68 |
| 7PY2: A315T vs WT | Runner Interface (B-A) CA Stacking (A) | 4.885 vs 4.853 | +0.032 | 0.4887 | +0.59 | 3.24e-02 | +1.00 |
| 7PY2: A315T vs WT | All-3-Interface Mean CA Stacking (A) | 4.901 vs 4.903 | -0.003 | 0.8856 | -0.10 | 7.33e-01 | -0.15 |
| 7PY2: A315T vs WT | Site 315 (A315T) CA Stacking (A) | 4.869 vs 4.722 | +0.147 | 0.0877 | +2.82 | 0.00e+00 | +5.57 |
| 7PY2: A315T vs WT | Total Cross-Beta Backbone H-Bond Occupancy (%) | 61.185 vs 62.960 | -1.775 | 0.4422 | -0.65 | 1.45e-02 | -1.21 |
| 7PY2: A315T vs WT | Latch 1 (A:315-B:315) Heavy Min Dist (A) | 3.026 vs 3.247 | -0.220 | 0.4927 | -0.58 | 1.53e-02 | -1.28 |
| 7PY2: A315T vs WT | Latch 2 (A:337-B:337) Heavy Min Dist (A) | 3.484 vs 3.442 | +0.042 | 0.0605 | +2.30 | 4.45e-03 | +1.39 |
| 7PY2: A315T vs WT | Native Contact Fraction Q | 0.960 vs 0.966 | -0.006 | 0.6374 | -0.34 | 1.20e-01 | -0.71 |

---

## Table 3. Suite P13C FDA c-Mod Drug Partitioning & Orthogonal Host Remodeling (6 × 30 ns Slabs)

| Host Condensate (Net $Q$) | Drug ($Q$, $\bar{\lambda}$) | $K_p \pm$ SEM (95% Boot CI) | $\Delta G_{\text{transfer}}$ (kJ/mol) | $f_{\text{core40}}$ ($\Delta$ vs 0.40) | Host $\Delta c_{\text{dense}}$ (%) | Mechanistic Class |
|---|---|---:|---:|---:|---:|---|
| Tau_K18 + polyU-RNA (`-330.1e`) | `EGCG_Polyphenol` (`+0e`, `0.84`) | 0.907 ± 0.049 [0.82, 1.00] | +0.252 | 0.3739 (-2.61%) | -5.19% ($p=0.417$) | Excluded Neutral Polyphenol |
| Tau_K18 + polyU-RNA (`-330.1e`) | `MethyleneBlue_Cation` (`+1e`, `0.80`) | 1.351 ± 0.195 [1.05, 1.71] | -0.776 | 0.4454 (+4.54%) | -14.46% ($p=0.037$) | Enriched Softener (Counterion Dispersal) |
| Tau_K18 + polyU-RNA (`-330.1e`) | `Cromolyn_Dianion` (`-2e`, `0.78`) | 1.004 ± 0.085 [0.86, 1.16] | -0.011 | 0.4102 (+1.02%) | -5.96% ($p=0.389$) | Weak/Neutral Partitioner |
| Tau_K18 + polyU-RNA (`-330.1e`) | `Diflunisal_Anion` (`-1e`, `0.73`) | 1.050 ± 0.064 [0.95, 1.16] | -0.126 | 0.4029 (+0.29%) | -1.47% ($p=0.845$) | Weak/Neutral Partitioner |
| TDP-43 LCD (`+120.1e`) | `EGCG_Polyphenol` (`+0e`, `0.84`) | 1.034 ± 0.093 [0.91, 1.22] | -0.087 | 0.3975 (-0.25%) | -11.91% ($p=0.278$) | Weak/Neutral Partitioner |
| TDP-43 LCD (`+120.1e`) | `Atorvastatin_Anion` (`-1e`, `0.86`) | 1.341 ± 0.253 [0.97, 1.81] | -0.756 | 0.4621 (+6.21%) | +31.29% ($p=0.043$) | Enriched Cross-Linker (Anionic Bridge) |

---

## Complete CSV File Inventory (`03_Master_Tables_and_Statistics/`)
- `Table_S0_Master_36Job_Validated_Campaign_Audit.csv` — Master 36-job QC & headline audit
- `Table_S1_P13A_CALVADOS_Thermodynamics.csv` — Full per-species equilibrium thermodynamics, bootstrap CIs, tanh slab geometry, and Q3→Q4 drift for all 18 P13A jobs
- `Table_S2_P13A_Bidirectional_Hysteresis.csv` — Bidirectional slab-vs-dispersed convergence & hysteresis metrics for all 9 P13A conditions
- `Table_S2B_P13A_Statistical_Contrasts.csv` — Pairwise Welch's t-test, Mann-Whitney U, and Hedges' g contrasts across Tau and TDP-43 aging ladders
- `Table_S3_P13B_ExplicitMD_PerJob.csv` — Full per-job atomistic structural audit across all 12 explicit-water amyloid trajectories (180 ns)
- `Table_S4_P13B_ExplicitMD_Condition_Summary.csv` — Condition-level mean ± SD / SEM across independent replicates
- `Table_S5_P13B_ExplicitMD_Inferential_Stats.csv` — Replicate-level and 5-block-level Welch's t-test, Mann-Whitney U, and Hedges' g inferential table
- `Table_S6_P13C_Drug_Partitioning_and_Host_Perturbation.csv` — Drug partitioning thermodynamics, one-sample enrichment tests, and host remodeling
- `Table_S6B_P13C_All_Species_Profiles.csv` — All co-partitioning species metrics (Tau, RNA, TDP-43, and drugs) in Suite P13C
- `Table_S7_CrossCondensate_Tau_vs_TDP43_cMod_Selectivity.csv` — Charge-complementarity selectivity and host remodeling classification matrix
