# Sim_P12 Master Summary Tables & Statistical Audit
**Campaign:** `Sim_P12_cGAS_STING_dsDNA_Condensate_Switch` (36/36 Completed, 0 Failures)  
**Analysis Mode:** 100% CPU-Only (`NumPy 2.5.3 / SciPy 1.18.1 / Pandas 3.0.6`), Exact Physical Debye–Hückel Audit + Fragment-Aware Triclinic PBC Unwrapping  
**Date:** December 22, 2026

---

## Index of Machine-Readable CSV Tables (`03_Master_Tables_and_Statistics/`)

| Table | Filename | Contents |
| :--- | :--- | :--- |
| **Table S0** | `Table_S0_Master_36Job_Validated_Campaign_Audit.csv` | All 36 completed jobs with raw & PBC-cleaned P12B columns and audit status |
| **Table S1** | `Table_S1_P12A_CALVADOS_Thermodynamics.csv` | 18 CG jobs: $K_p$, $c_{\text{dense}}$, $c_{\text{dil,raw}}$, $f_{\text{core40}}$, $\Delta G_{\text{tr}}$, tanh slab thickness/width, $r_{\text{cGAS-dsDNA}}$, net charges |
| **Table S2** | `Table_S2_P12A_Bidirectional_Hysteresis.csv` | 6 bidirectional Slab vs Dispersed pairs with hysteresis index $\log_{10}(K_{p,\text{slab}}/K_{p,\text{disp}})$ and $\Delta f_{\text{core40}}$ |
| **Table S3** | `Table_S3_P12B_ExplicitMD_CleanUnwrapped_PerJob.csv` | All 12 explicit-water MD jobs: Raw vs Clean PBC-unwrapped RMSD, RMSF (R1/R2/R3), Latches L1/L2, $R_g$, max intra-fragment Cα–Cα QC |
| **Table S4** | `Table_S4_P12B_ExplicitMD_Condition_Summary.csv` | Condition-level mean $\pm$ SD/SEM across independent replicates ($n=3$ for 6CT9 cGAS; $n=2$ for 4KSY STING) |
| **Table S5** | `Table_S5_P12B_ExplicitMD_Inferential_Stats.csv` | Pairwise Welch's $t$-test, $p$-values, % change, and small-sample bias-corrected Hedges' $g$ |
| **Table S6** | `Table_S6_P12C_Drug_Partitioning_cGAS_dsDNA.csv` | 6 drug probes in `cGAS + 50 bp dsDNA`: $K_p$, $K_{p,\text{corona}}$, $c_{\text{dil,raw}}$, $f_{\text{core40}}$, $\Delta G_{\text{tr}}$, 1-sample $t$-test vs $K_p=1$ |
| **Table S7** | `Table_S7_CrossCondensate_NLRP3_vs_cGAS_Drug_Inversion.csv` | Cross-study 12-job comparison (`Sim_P12` cGAS–dsDNA vs `Sim_P10_v2` NLRP3–ASC–NEK7) with host charges & Donnan regression |

---

## Table 1: Suite P12A — Equal-bp (`600 bp`) dsDNA-Length Switch, Perturbations & 2D-ER STING (`18 × 30 ns` CALVADOS-2, `T = 310.15 K`, `pH 7.2`)

| Job ID | System / Perturbation | Geom | $I$ (mM) | $\lambda_D$ (nm) | $\varepsilon_{\text{scale}}$ | $Q_{\text{sys}}$ ($e$) | $c_{\text{dense}}$ (mg/mL) | $c_{\text{dil,raw}}$ (mg/mL) | $K_p \pm \text{SEM}$ | $f_{\text{core40}}$ | Slab $L / w$ (nm) | $r_{\text{cGAS-DNA}}$ |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `P12A_01` | cGAS + 15 bp dsDNA (40×15) | slab | 150 | 0.7785 | 1.00 | −755.9 | 143.09 | 2.3517 | 60.85 ± 1661.0 | 0.9629 | 17.3 / 4.28 | 0.9960 |
| `P12A_02` | cGAS + 15 bp dsDNA (40×15) | disp | 150 | 0.7785 | 1.00 | −755.9 | 112.05 | 21.0594 | 5.32 ± 0.39 | 0.7305 | 11.2 / 3.40 | 0.9871 |
| `P12A_03` | cGAS + 30 bp dsDNA (20×30) | slab | 150 | 0.7785 | 1.00 | −755.9 | 159.79 | 0.0000 | 7,989.7 ± 77.1 | 0.9995 | 11.4 / 4.94 | 0.9956 |
| `P12A_04` | cGAS + 30 bp dsDNA (20×30) | disp | 150 | 0.7785 | 1.00 | −755.9 | 160.61 | 1.5864 | 101.24 ± 1937.8 | 0.9756 | 11.4 / 4.50 | 0.9965 |
| `P12A_05` | cGAS + 50 bp dsDNA (12×50) | slab | 150 | 0.7785 | 1.00 | −755.9 | 168.58 | 0.0000 | 8,428.8 ± 51.8 | 1.0000 | 14.2 / 2.66 | 0.9966 |
| `P12A_06` | cGAS + 50 bp dsDNA (12×50) | disp | 150 | 0.7785 | 1.00 | −755.9 | 168.15 | 0.0000 | 8,407.7 ± 48.3 | 1.0000 | 13.9 / 3.04 | 0.9985 |
| `P12A_07` | cGAS + 75 bp dsDNA (8×75) | slab | 150 | 0.7785 | 1.00 | −755.9 | 170.89 | 0.0000 | 8,544.6 ± 16.6 | 1.0000 | 11.1 / 2.96 | 0.9961 |
| `P12A_08` | cGAS + 75 bp dsDNA (8×75) | disp | 150 | 0.7785 | 1.00 | −755.9 | 170.78 | 0.0000 | 8,538.9 ± 30.3 | 1.0000 | 12.4 / 2.66 | 0.9947 |
| `P12A_09` | cGAS + 30 bp + $\text{Zn}^{2+}$ boost | slab | 150 | 0.7785 | 1.25 | −755.9 | 172.41 | 0.0000 | 8,620.7 ± 3.8 | 1.0000 | 9.9 / 2.50 | 0.9950 |
| `P12A_10` | cGAS + 50 bp + $\text{Zn}^{2+}$ boost | disp | 150 | 0.7785 | 1.25 | −755.9 | 172.70 | 0.0000 | 8,634.9 ± 0.3 | 1.0000 | 8.0 / 2.17 | 0.9990 |
| `P12A_11` | Kill-Switch `12RK→Q` + 50 bp | slab | 150 | 0.7785 | 1.00 | −1043.8 | 115.92 | 1.3259 | 87.43 ± 1172.5 | 0.9494 | 26.8 / 4.71 | 0.9838 |
| `P12A_12` | Kill-Switch `12RK→Q` + 50 bp | disp | 150 | 0.7785 | 1.00 | −1043.8 | 84.33 | 6.5596 | 12.86 ± 1.48 | 0.8385 | 32.5 / 2.21 | 0.9678 |
| `P12A_13` | cGAS + 50 bp High Salt | slab | 300 | 0.5505 | 1.00 | −755.9 | 161.45 | 0.0000 | 8,072.7 ± 83.8 | 0.9988 | 15.4 / 3.26 | 0.9937 |
| `P12A_14` | Mouse-Ruler `K187N/L195R` + 30 bp | slab | 150 | 0.7785 | 1.00 | −755.8 | 158.27 | 2.4701 | 64.07 ± 1513.1 | 0.9494 | 11.1 / 3.15 | 0.9986 |
| `P12A_15` | 2D-ER STING WT Resting | slab | 150 | 0.7785 | 1.00 | −187.5 | 62.39 | 41.4259 | 1.506 ± 0.102 | 0.4760 | 9.6 / 3.39 | — |
| `P12A_16` | 2D-ER STING WT Resting | disp | 150 | 0.7785 | 1.00 | −187.5 | 58.61 | 43.4739 | 1.348 ± 0.028 | 0.4520 | 12.7 / 6.45 | — |
| `P12A_17` | 2D-ER STING TBK1 `pS366` | slab | 150 | 0.7785 | 1.00 | −233.7 | 59.39 | 43.5741 | 1.363 ± 0.032 | 0.4555 | 10.9 / 2.97 | — |
| `P12A_18` | 2D-ER STING SAVI `N154S/V155M` | slab | 150 | 0.7785 | 1.18 | −187.5 | 64.24 | 38.7297 | 1.659 ± 0.086 | 0.4876 | 12.0 / 5.41 | — |

*Note:* When $c_{\text{dil,raw}} = 0.0000\text{ mg/mL}$ (complete depletion of dilute phase), $K_p$ uses the standard floor $c_{\text{dil}} = \max(0.02, c_{\text{dil,raw}})$ and therefore represents a strict lower bound ($K_p \ge c_{\text{dense}}/0.02$). Large block SEMs in `P12A_01`, `P12A_04`, `P12A_11`, and `P12A_14` arise when 1–2 single chains transiently escape from the dense slab into the dilute flanks across 5 time blocks (causing individual block $K_p$ to switch between floor-saturated $\sim 8,000$ and finite $\sim 40\text{–}100$).

---

## Table 2: Suite P12A — Bidirectional Slab vs Dispersed Hysteresis Audit

| Condition | $K_{p,\text{slab}}$ | $K_{p,\text{disp}}$ | Ratio (Slab/Disp) | Hysteresis $\log_{10}(K_{p,s}/K_{p,d})$ | $c_{\text{dil,slab}}$ (mg/mL) | $c_{\text{dil,disp}}$ (mg/mL) | $\Delta f_{\text{core40}}$ | Classification |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| 15 bp dsDNA (Short) | 60.85 | 5.32 | 11.43× | **1.0582** | 2.352 | 21.059 | +0.2324 | High Nucleation Barrier / Hysteresis |
| 30 bp dsDNA (Mid) | 7,989.7 | 101.24 | 78.92× | **1.8972** | 0.000 | 1.586 | +0.0239 | High Nucleation Barrier / Hysteresis |
| 50 bp dsDNA (Long) | 8,428.8 | 8,407.7 | 1.003× | **0.0011** | 0.000 | 0.000 | 0.0000 | **Zero-Hysteresis Equilibrium** |
| 75 bp dsDNA (Pathogen) | 8,544.6 | 8,538.9 | 1.001× | **0.0003** | 0.000 | 0.000 | 0.0000 | **Zero-Hysteresis Equilibrium** |
| 50 bp + `12RK→Q` Kill-Switch | 87.43 | 12.86 | 6.80× | **0.8325** | 1.326 | 6.560 | +0.1109 | High Nucleation Barrier / Hysteresis |
| 2D-ER STING WT Resting | 1.506 | 1.348 | 1.117× | **0.0481** | 41.426 | 43.474 | +0.0240 | **Zero-Hysteresis Equilibrium** |

---

## Table 3: Suite P12B — Explicit-Water MD (`12 × 15 ns`) Fragment-Aware PBC Audit & Clean Structural Metrics

| Job ID | Condition | Raw RMSD (Å) | **Clean RMSD (Å)** | Clean R1 RMSF (Å) | Clean R2 RMSF (Å) | Clean R3 RMSF (Å) | Clean L1 (Å) | Raw L2 (Å) | **Clean L2 (Å)** | Max Cα–Cα (Å) | Audit Status |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| `P12B_01` | 6CT9 cGAS WT rep1 | 1.663 | **1.663** | 0.769 | 1.559 | 0.859 | 8.770 | 5.917 | **5.917** | 4.12 | Verified Clean |
| `P12B_02` | 6CT9 cGAS WT rep2 | 1.688 | **1.688** | 0.624 | 1.127 | 0.720 | 11.182 | 4.324 | **4.324** | 4.11 | Verified Clean |
| `P12B_03` | 6CT9 cGAS WT rep3 | ~~4.402~~ | **1.621** | 0.805 | 1.105 | 0.793 | 10.254 | 3.588 | **3.588** | 4.14 | **PBC FIXED** |
| `P12B_04` | 6CT9 K187N/L195R rep1 | 1.542 | **1.542** | 0.595 | 1.304 | 0.847 | 11.361 | 6.065 | **6.065** | 4.13 | Verified Clean |
| `P12B_05` | 6CT9 K187N/L195R rep2 | 1.608 | **1.608** | 0.822 | 1.276 | 0.892 | 9.848 | 3.996 | **3.996** | 4.13 | Verified Clean |
| `P12B_06` | 6CT9 K187N/L195R rep3 | ~~7.493~~ | **1.529** | 0.637 | 1.170 | 0.830 | 10.503 | ~~82.980~~ | **5.117** | 4.11 | **PBC FIXED** |
| `P12B_07` | 4KSY STING WT rep1 | 1.885 | **1.885** | 0.690 | 1.025 | 0.801 | 9.275 | 12.719 | **12.719** | 4.11 | Verified Clean |
| `P12B_08` | 4KSY STING WT rep2 | 1.647 | **1.647** | 0.729 | 1.292 | 1.219 | 9.142 | 11.386 | **11.386** | 4.13 | Verified Clean |
| `P12B_09` | 4KSY SAVI V155M rep1 | 1.635 | **1.635** | 0.846 | 1.014 | 1.074 | 9.123 | 12.267 | **12.267** | 4.14 | Verified Clean |
| `P12B_10` | 4KSY SAVI V155M rep2 | 1.997 | **1.997** | 0.902 | 1.553 | 1.473 | 7.667 | 13.323 | **13.323** | 4.12 | Verified Clean |
| `P12B_11` | 4KSY SAVI N154S rep1 | 1.549 | **1.549** | 0.688 | 0.982 | 0.903 | 10.180 | 9.666 | **9.666** | 4.11 | Verified Clean |
| `P12B_12` | 4KSY SAVI N154S rep2 | 1.696 | **1.696** | 0.763 | 1.344 | 1.281 | 9.275 | 9.884 | **9.884** | 4.13 | Verified Clean |

*Regions:* **6CT9 cGAS**: R1 = activation loop (`210–225`), R2 = $\text{Zn}^{2+}$-thumb (`390–405`), R3 = DNA-ruler helix (`185–205`); L1 = `187–227`, L2 = `390–404`. **4KSY STING**: R1 = connector helix (`152–168`), R2 = cGAMP lid (`226–242`), R3 = lateral polymerization loop (`265–285`); L1 = `155–284`, L2 = `238–260`.

---

## Table 4: Suite P12B — Condition-Level Summary & Inferential Statistics (Clean Unwrapped)

| Comparison | Observable | Ref Mean ± SD | Mut Mean ± SD | $\Delta$ (Mut − Ref) | % Change | Welch $p$ (Rep) | Hedges' $g$ | Block-Pooled Check ($n=10$/cond) |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **cGAS K187N/L195R vs WT** ($n=3$) | Backbone RMSD (Å) | 1.657 ± 0.034 | 1.560 ± 0.042 | **−0.098** | **−5.9%** | **0.0379** | **−2.04** | Consistent across all 3 reps |
| cGAS K187N/L195R vs WT | Ruler Helix `185–205` RMSF (Å) | 0.791 ± 0.070 | 0.856 ± 0.032 | +0.066 | +8.3% | 0.249 | +1.05 | Mild local remodeling |
| cGAS K187N/L195R vs WT | Activation Loop `210–225` RMSF (Å) | 0.733 ± 0.096 | 0.685 ± 0.121 | −0.048 | −6.6% | 0.620 | −0.35 | Apo loop preserved |
| **STING SAVI V155M vs WT** ($n=2$) | **Connector Helix `152–168` RMSF (Å)** | 0.710 ± 0.028 | 0.874 ± 0.040 | **+0.164** | **+23.2%** | **0.0503** | **+2.76** | Both reps > both WT reps |
| STING SAVI V155M vs WT | Polymer Loop `265–285` RMSF (Å) | 1.010 ± 0.296 | 1.273 ± 0.282 | +0.264 | +26.2% | 0.495 | +0.54 | Peak hotspot res `276` (+1.17 Å) |
| **STING SAVI N154S vs WT** ($n=2$) | **Lid Latch L2 `238–260` (Å)** | 12.052 ± 0.943 | 9.775 ± 0.154 | **−2.277** | **−18.9%** | 0.173 | **−1.93** | **$p = 1.58\times 10^{-4}$** (MWU $0.0022$); $P(\le 10\text{ Å})$: **63.3% vs 2.1%** |
| **STING N154S vs V155M** ($n=2$) | **Lid Latch L2 `238–260` (Å)** | 12.795 ± 0.747 | 9.775 ± 0.154 | **−3.020** | **−23.6%** | 0.0988 | **−3.20** | **$p = 8.00\times 10^{-6}$**; $P(\le 10\text{ Å})$: **63.3% vs 3.6%** |

---

## Table 5: Suite P12C & Cross-Condensate Drug-Charge Inversion (`Sim_P12` cGAS–dsDNA vs `Sim_P10_v2` NLRP3)

| Drug Probe | Charge $Q$ ($e$) | **cGAS + 50 bp dsDNA** ($Q_{\text{host}} = -755.9\text{ e}$, $\psi = -11.0\text{ mV}$) $K_p \pm \text{SEM}$ | cGAS $\Delta G_{\text{tr}}$ (kcal/mol) | cGAS $p$ vs $K_p=1$ | **NLRP3–ASC–NEK7** ($Q_{\text{host}} = +66.0\text{ e}$, $\psi = +7.0\text{ mV}$) $K_p \pm \text{SEM}$ | NLRP3 $\Delta G_{\text{tr}}$ (kcal/mol) | Selectivity Ratio |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Hydroxychloroquine (HCQ)** | **+1** | **2.187 ± 0.116** (`f40 = 0.522`) | **−0.482** | **0.00011** | 0.869 ± 0.118 (`f40 = 0.388`) | +0.087 | **2.52× cGAS** |
| **RU.521** (cGAS inhibitor) | 0 | 1.016 ± 0.147 (`f40 = 0.403`) | −0.010 | 0.884 | — | — | Neutral (1.02×) |
| **H-151** (STING inhibitor) | 0 | 1.020 ± 0.034 (`f40 = 0.399`) | −0.012 | 0.593 | — | — | Neutral (1.02×) |
| **Colchicine** (neutral ctrl) | 0 | — | — | — | 0.910 ± 0.170 (`f40 = 0.383`) | +0.058 | Neutral (0.91×) |
| **Atorvastatin** | **−1** | 0.800 ± 0.101 (`f40 = 0.357`) | +0.138 | 0.153 | 1.323 ± 0.221 (`f40 = 0.449`) | −0.173 | **1.65× NLRP3** |
| **MCC950** (NLRP3 inhibitor) | −1 | — | — | — | 1.444 ± 0.268 (`f40 = 0.446`) | −0.227 | NLRP3 Enriched |
| **Diflunisal** | −1 | — | — | — | 1.011 ± 0.055 (`f40 = 0.408`) | −0.007 | Neutral |
| **Cromolyn** | **−2** | **0.571 ± 0.079** (`f40 = 0.320`) | **+0.345** | **0.0160** | **1.926 ± 0.267** (`f40 = 0.498`) | **−0.404** | **3.37× NLRP3** |
| **Suramin** (DNA-mimic) | **−6** | 0.807 ± 0.128 (`f40 = 0.381`) | +0.132 | 0.315 | — | — | Core-excl. (0.75×) / Rim-neutral (1.00×) |

**Donnan Regression Summary ($\Delta G_{\text{tr}} = \Delta G_0 + F Q \psi_{\text{Donnan}}$):**
- **cGAS + 50 bp dsDNA ($Q \in [-2, +1]$):** $\psi_{\text{Donnan}} = \mathbf{-11.00 \pm 2.09\text{ mV}}$, $r = -0.950$, $p = 0.0134$
- **NLRP3–ASC–NEK7 ($Q \in [-2, +1]$):** $\psi_{\text{Donnan}} = \mathbf{+6.97 \pm 1.97\text{ mV}}$, $r = +0.871$, $p = 0.0239$
- **Cross-Condensate Donnan Potential Inversion:** $\Delta \psi = \mathbf{17.97\text{ mV}}$; **Orthogonal Selectivity Index** (`HCQ/Cromolyn` in cGAS vs NLRP3) = **8.49-fold**!
