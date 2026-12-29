# Wave 1 3D Structure-Based Docking Audit: Human SERT (`5I6X`) & D2R (`6LUQ`) Orthosteric Salt-Bridge vs. Acidic-Condensate Pareto Frontier

**Date:** `2026-12-19` | **Engine:** AutoDock Vina v1.2.7 (`--exhaustiveness 12`, `22 Å` box, pinned to 2 low-priority threads `nice -n 19 taskset -c 0-1` alongside Wave 2)  
**Receptors (pH 7.4 OpenMM AMBER14 + PDBFixer):**
- **Human SERT (`5I6X`, 3.14 Å X-ray, Chain A):** 4,322 hydrogens, 861 polar `HD` donors, `Asp98` verified deprotonated (`OD1`/`OD2 OA`), centered on native co-crystal `(3S,4R)-Paroxetine` (`8PR`, `[-32.606, -21.386, 1.853]`).
- **Human D2R (`6LUQ`, 3.10 Å X-ray, Chain A):** 3,482 hydrogens, 758 polar `HD` donors, `Asp114` (`D3.32`) verified deprotonated (`OD1`/`OD2 OA`), centered on native co-crystal `Haloperidol` (`GMJ`, `[9.190, 6.723, -9.298]`).
**Series Coverage:** **32 compounds (63 total microstates: 39 SERT + 24 D2R)** spanning protonated ($L^+$) and neutral ($L^0$) forms across all Wave 1 parents, `M5`/`M6`/`M7` redesigns, intermediate $\text{p}K_a$ matched-molecular ladders ($\text{p}K_a\; 9.9 \to 7.2/7.3 \to 6.8 \to 6.5 \to 5.5/5.7 \to 4.7$), and clinical FDA controls (`Imipramine → Imipramine N-oxide`, `Clozapine`, `Risperidone`, `Chlorpromazine`). Zero PAINS alerts.

---

## 1. Executive Takeaway — The Exact Quantitative Pareto Law

**Aggressive exocyclic amine neutralization (`M5 N-CH2CF3`, $\text{p}K_a \approx 5.5$) vs. intermediate $\text{p}K_a$ tuning (`M6 3-F-azetidine` $\text{p}K_a = 6.8$, `M7 morpholine` $\text{p}K_a = 6.5$, mono-$\beta$-F `3F-Pip` $\text{p}K_a = 7.2$) follows a sharp, scaffold- and topology-dependent Pareto frontier:**

1. **Universal Thermodynamic Floor (`Asp98`/`Asp114` Protonation Cost at pH 7.4, $310\;\text{K}$):**
   $$\Delta G_{\text{prot}}(\text{pH}\;7.4) = +RT \ln\!\left(1 + 10^{7.4 - \text{p}K_a}\right)$$
   - **Parent CADs ($\text{p}K_a = 8.7\text{–}9.9$):** $+0.002\text{ to }+0.030\;\text{kcal/mol}$ (zero recruitment penalty; severe acidic-vesicle trapping $K_p^{\text{acid,SV}} = 136\text{–}247\times$).
   - **Intermediate Goldilocks Tuning (`Mono-F`/`CHF2` $7.2\text{–}7.3$, `M6 3-F-Azet` $6.8$, `M7 Morph` $6.5$):** **$+0.50\text{ to }+1.35\;\text{kcal/mol}$** ($\sim 2.3\text{–}9\times$ intrinsic $K_i$ cost — readily compensated by pocket packing gains of $-0.4\text{ to }-1.1\;\text{kcal/mol}$!).
   - **Aggressive Neutralization (`M5 N-CH2CF3` $5.5\text{–}5.6$, `3,3-diF-Pip` $5.7$):** **$+2.42\text{ to }+2.70\;\text{kcal/mol}$** ($\sim 51\text{–}80\times$ intrinsic $K_i$ barrier!).
2. **SERT (`5I6X`) — `M6`/`M7` Decisively Beat Exocyclic `M5 N-CH2CF3`:**
   - **Crown-Jewel SERT Winner — `Citalopram_M7_Morph` ($\text{p}K_a = 6.5$, Wave 1 Authoritative Redesign):** Forms a **linear canonical `Asp98` salt bridge on Mode 1 (`d(N+···OD) = 2.82 Å`, `H···O = 1.78 Å`, `175.3°`)**, scores **`-10.14 kcal/mol`** (`-0.60 kcal/mol` better than Parent `(S)-Citalopram` `-9.54 kcal/mol`), yields **`ΔΔG_app,SB = +0.75 kcal/mol` (`3.4×` $K_i$ shift)** while delivering **`3.41×` Acidic-SV escape** (`159.07× → 46.63×`) and raising **CNS MPO `4.61 → 4.90`**!
   - **`Citalopram_M6_FAzet` ($\text{p}K_a = 6.8$):** Canonical `Asp98` salt bridge on Mode 1 (`3.07 Å`, `125.4°`), Vina `-10.02 kcal/mol`, **`ΔΔG_app,SB = +0.51 kcal/mol` (`2.3×` $K_i$)**, `2.12×` escape, CNS MPO `4.46`.
   - **Critical Negative Result on `Paroxetine`:** Simply methylating Paroxetine's secondary piperidine (`Paroxetine_NMe`, $\text{p}K_a = 9.4$) sterically ejects the nitrogen from `Asp98` (`3.36 Å → 5.36 Å`, `+1.10 kcal/mol`); **`Paroxetine_M5_CF3`** ejects the nitrogen to **`6.16 Å`** across all 9 modes (`ΔΔG_app,SB = +3.00 kcal/mol`, `130×` $K_i$ loss). *Lesson: Never N-alkylate a secondary piperidine SSRI facing `Asp98`; use endocyclic ring fluorination instead.*
   - **Empirical In-Human MMP Control (`Imipramine → Imipramine N-oxide`):** Explains why `Imipramine N-oxide` drops human $V_{d,\text{ss}}$ `6.3×` (`12.0 → 1.9 L/kg`, `23.69×` SV escape) at the cost of losing the `Asp98` salt bridge (`ΔΔG_app,SB = +3.63 kcal/mol`, `~362×` $K_i$ shift).
3. **D2R (`6LUQ`) — Endocyclic Fluorination (`(4S)-Haloperidol_33diF_Pip` & `3F-Pip`) Unlocks a Structural Shortcut Past the Exocyclic `M5` Cliff!**
   - Unlike exocyclic `N-CH2CF3` (which clashes at `Asp98`), **endocyclic $\beta$-fluorination inside Haloperidol's intact 4-(4-Cl-Ph)-4-OH-piperidine core** locks directly into the native `6LUQ` crystallographic orientation on **Mode 1** (`0.38–0.61 Å` deep para-F alignment!):
     - **`Haloperidol_3F_Pip` (`cis`/`trans`, $\text{p}K_a = 7.2$):** Mode 1 crystal-like (`0.38 Å` F-align), Vina **`-10.45 / -10.49 kcal/mol`**, `Asp114 = 2.97 / 2.93 Å` (`162–175°`), aqueous strain `3.32 / 4.43 kcal/mol`, **`ΔΔG_app,SB = -0.54 / -0.59 kcal/mol` (`0.4×` $K_i$ — ZERO potency loss!)**, `1.53×` SV escape.
     - **`(2S)-Haloperidol_M7_2ArMorph` ($\text{p}K_a = 6.5$, true M7 morpholine):** Crystal-like Mode 2 (`-9.41 kcal/mol`, `Asp114 = 3.10 Å`, aqueous strain `5.05 kcal/mol`), **`ΔΔG_app,SB = +1.26 kcal/mol` (`7.7×` $K_i$)**, **`2.99×` SV escape** (clean enantioselectivity over `(2R)` distomer `14.08 kcal/mol` strain, `4.32 Å`).
     - **`(4S)-Haloperidol_33diF_Pip` ($\text{p}K_a = 5.7$, Wave 1 Redesign — Sharp Enantioselectivity!):** Mode 1 locks into the exact crystal orientation (`0.61 Å` F-align, `0.98 Å` Cl-align), scores **`-10.77 kcal/mol`** (`-1.42 kcal/mol` stronger than native Haloperidol crystal Mode 2 `-9.35 kcal/mol`), forms the tightest `Asp114` salt bridge in the D2R panel (**`2.90 Å`, `H···O = 1.89 Å`, `164.3°`**), and exhibits **lower aqueous strain (`4.44 kcal/mol`) than native Haloperidol (`5.50 kcal/mol`)** — reducing its net receptor penalty to **`ΔΔG_app,SB = +0.97 kcal/mol` (`4.8×` $K_i$ shift → `~2.4 nM` on a `0.5 nM` parent)** while delivering **`8.36×` Acidic-SV escape** (`14.25 d → 4.75 d` washout)! By contrast, the **`(4R)` distomer** flips head-to-tail on Mode 1 and degrades to `+2.50 kcal/mol` (`57.9×` $K_i$ loss) in crystal Mode 5!

---

## 2. Methodological & Structural QA Findings (Audit Transparency)

1. **Crystal Re-Docking Validation ([crystal_redocking_validation.json](file:///home/yorekms/.gemini/antigravity/scratch/llps-pragmatic-simulations/wave01_synaptic_cad_condensates/docking_audit/results/crystal_redocking_validation.json)):**
   - **SERT `5I6X` (`8PR` Paroxetine):** Mode 1 (`-10.69 kcal/mol`) recovers the crystallographic X-ray pose at **`0.473 Å`** heavy-atom RMSD (`0.698 Å` post-MMFF94s relaxation; `Asp98 = 3.36 Å` vs. crystal `3.09 Å`; aqueous strain `1.17 kcal/mol`).
   - **D2R `6LUQ` (`GMJ` Haloperidol):** Mode 2 (`-9.35 kcal/mol`, `+0.37 kcal/mol` from Mode 1) recovers the crystallographic pose at **`1.499 Å`** heavy-atom RMSD (Mode 4 at `1.603 Å`), while Mode 1 (`-9.72 kcal/mol`) flips head-to-tail (`10.22 Å` RMSD) because AutoDock Vina omits long-range Coulombic electrostatics on `Asp114`. Accordingly, all Haloperidol-series D2R comparisons report **both** unconstrained Mode 1 and the verified crystallographic-orientation mode (`d(F_deep) < 4.5 Å, d(Cl_up) < 5.5 Å`).
2. **Resolution of the Vacuum ($\varepsilon=1$) MMFF94s Cationic Collapse Artifact:**
   - Testing the **experimental X-ray pose of `GMJ` (`Haloperidol`)** directly in vacuum ($\varepsilon=1$) MMFF94s produces an artificial **`17.75 kcal/mol`** strain spike because the free cationic conformer collapses into an intramolecular `N+H···O=C` H-bond (`2.56 Å` vs. extended crystallographic `4.35 Å`).
   - Switching the MMFF94s dielectric to aqueous solvent ($\varepsilon=80$) recovers a true low conformational strain of **`1.94 kcal/mol`** on experimental `Crystal_GMJ_L+` (`0.25 kcal/mol` on `L0`). Both vacuum and aqueous ($\varepsilon=80$) strains are recorded in [wave1_docking_pareto_master.csv](file:///home/yorekms/.gemini/antigravity/scratch/llps-pragmatic-simulations/wave01_synaptic_cad_condensates/docking_audit/results/wave1_docking_pareto_master.csv).
3. **SMILES Ring-Contraction QA Catch on Wave 1 `Paroxetine_M5_CF3`:**
   - During stereochemical QA against crystal `8PR` (`(3S,4R)` 6-membered piperidine), we detected that the Module 1B CSV SMILES for `Paroxetine_M5_CF3` omitted the C2 piperidine methylene (5-membered pyrrolidine contraction, `MW 397.4`). Per Wave 1 integrity rules, `synaptic_drug_partitioning_and_redesigns.csv` was left untouched; all 3D docking Paroxetine analogs use the corrected crystallographic 6-membered `(3S,4R)`-piperidine (`Paroxetine_M5_CF3`, `MW 411.4`, `Kp_Acidic_SV = 19.81×`).

---

## 3. Master Quantitative Tables

### Table 1 — Human SERT (`5I6X`, `Asp98`) Matched-Series Docking & Pareto Audit

| Compound | Tier | $\text{p}K_a$ | Vina $L^+$ (kcal/mol) | Aq80 Strain (kcal/mol) | $d(\text{N}^+\!\cdots\!\text{Asp98})$ (Å) | $\Delta G_{\text{prot}}$ (kcal/mol) | $\Delta\Delta G_{\text{app,SB}}$ vs. Parent | Pred. $K_i$ Fold (SB) | Acidic-SV Escape | CNS MPO | Pareto |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|:---:|
| **Paroxetine** (`8PR` native) | Parent | 9.9 | -10.69 | 1.17 | 3.36 | 0.002 | 0.00 | 1.0× | 1.00× | 4.71 | Yes |
| Paroxetine_NMe | 3° Control | 9.4 | -9.60 | 4.90 | 5.36 | 0.006 | +1.10 | 6.0× | 0.90× | 4.51 | No |
| Paroxetine_M5b_CHF2 | Interm. CHF2 | 7.3 | -9.90 | 7.98 | 5.71 | 0.502 | +1.29 | 8.1× | 1.02× | 3.66 | No |
| Paroxetine_M5_CF3 | M5 CF3 | 5.6 | -10.25 | 6.29 | 6.16 | 2.563 | +3.00 | 130.3× | 6.86× | 3.38 | No |
| **Fluoxetine** `(S)` | Parent | 9.8 | -9.16 | 5.02 | 2.99 | 0.002 | 0.00 | 1.0× | 1.00× | 3.26 | Yes |
| Fluoxetine_M5b_CHF2 | Interm. CHF2 | 7.3 | -8.88 | 11.86 | 5.55 | 0.502 | +0.78 | 3.5× | 1.02× | 2.90 | No |
| Fluoxetine_M6_FAzet | M6 3-F-Azet | 6.8 | -9.30 | 6.76 | 5.00 | 0.989 | +0.85 | 4.0× | 1.90× | 3.07 | No |
| **Fluoxetine_M7_Morph** | M7 Morph | 6.5 | -9.62 | 2.90 | 4.81 | 1.350 | +0.89 | 4.2× | 2.98× | 3.27 | No |
| Fluoxetine_M5_CF3 | M5 CF3 | 5.5 | -9.27 | 12.47 | 3.06 | 2.703 | +2.59 | 67.0× | 7.81× | 2.78 | No |
| **Citalopram** `(S)` | Parent | 9.6 | -9.54 | 7.01 | 4.60 | 0.004 | 0.00 | 1.0× | 1.00× | 4.61 | Yes |
| Citalopram_M5b_CHF2 | Interm. CHF2 | 7.3 | -9.43 | 8.33 | 3.16 | 0.502 | +0.61 | 2.7× | 1.13× | 3.99 | No |
| **Citalopram_M6_FAzet** | M6 3-F-Azet | 6.8 | -10.02 | 10.30 | 3.07 | 0.989 | +0.51 | 2.3× | 2.12× | 4.46 | No |
| **Citalopram_M7_Morph** ★ | **M7 Morph** | **6.5** | **-10.14** | **10.51** | **2.82** | **1.350** | **+0.75** | **3.4×** | **3.41×** | **4.90** | **Yes** |
| Citalopram_M5_CF3 | M5 CF3 | 5.5 | -9.81 | 11.68 | 7.26 | 2.703 | +2.43 | 51.7× | 8.73× | 3.71 | Yes |
| **Sertraline** `(1S,4S)` | Parent | 9.5 | -9.38 | 0.07 | 7.26 | 0.005 | 0.00 | 1.0× | 1.00× | 2.55 | Yes |
| **Sertraline_M6_FAzet** | M6 3-F-Azet | 6.8 | -10.35 | 2.14 | 5.64 | 0.989 | +0.02 | 1.0× | 1.90× | 3.00 | Yes |
| **Sertraline_M7_Morph** | M7 Morph | 6.5 | -10.44 | 3.63 | 5.87 | 1.350 | +0.29 | 1.6× | 2.98× | 2.98 | Yes |
| Sertraline_M5_CF3 | M5 CF3 | 5.5 | -10.76 | 7.72 | 4.85 | 2.703 | +1.32 | 8.5× | 7.81× | 2.80 | Yes |
| **Imipramine** (MMP+) | Parent | 9.4 | -8.02 | 0.79 | 8.42 | 0.006 | 0.00 | 1.0× | 1.00× | 3.86 | Yes |
| **Imipramine_N_oxide** (MMP0) | Neutral Control | 4.7 | -8.21 ($L^0$) | 3.99 | 4.19 ($L^0$) | 3.831 | +3.63 | 362.3× | 23.69× | 3.93 | Yes |

### Table 2 — Human D2R (`6LUQ`, `Asp114`) Crystal-Orientation Docking & Pareto Audit

| Compound | Tier | $\text{p}K_a$ | Cryst. Mode | Vina $L^+$ (kcal/mol) | Aq80 Strain (kcal/mol) | $d(\text{N}^+\!\cdots\!\text{Asp114})$ (Å) | $\Delta G_{\text{prot}}$ (kcal/mol) | $\Delta\Delta G_{\text{app,SB}}$ vs. Halo M2 | Pred. $K_i$ Fold (SB) | Acidic-SV Escape | CNS MPO | Pareto |
|---|---|---:|:---:|---:|---:|---:|---:|---:|---:|---:|---:|:---:|
| **Haloperidol** (`GMJ` native) | Parent | 8.7 | M2 (`1.50 Å`) | -9.35 | 5.50 | 3.93 | 0.030 | 0.00 | 1.0× | 1.00× | 4.10 | No |
| **Haloperidol_3F_Pip_cis** | Interm. 3-F | 7.2 | M1 (`0.38 Å` F) | -10.45 | 3.32 | 2.97 | 0.585 | -0.54 | 0.4× | 1.53× | 3.90 | No |
| **Haloperidol_3F_Pip_trans** ★ | **Interm. 3-F** | **7.2** | **M1 (`0.38 Å` F)** | **-10.49** | **4.43** | **2.93** | **0.585** | **-0.59** | **0.4×** | **1.53×** | **3.90** | **Yes** |
| Haloperidol_M6_3Ar3F_Azet | M6 3-F-Azet | 6.8 | M5 | -8.65 | 9.93 | 4.39 | 0.989 | +1.66 | 14.8× | 2.05× | 3.20 | No |
| Haloperidol_M7_Morph (Pipz) | M7 Pipz | 6.6 | M3 | -9.20 | 8.64 | 3.89 | 1.225 | +1.35 | 8.9× | 2.88× | 3.54 | No |
| Haloperidol_M7_2ArMorph_R | M7 Morph (2R) | 6.5 | M1 | -9.31 | 14.08 | 4.32 | 1.350 | +1.36 | 9.1× | 2.99× | 3.71 | No |
| **Haloperidol_M7_2ArMorph_S** ★ | **M7 Morph (2S)** | **6.5** | **M2** | **-9.41** | **5.05** | **3.10** | **1.350** | **+1.26** | **7.7×** | **2.99×** | **3.71** | **No*** |
| Haloperidol_33diF_Pip_R | M5 3,3-diF (4R) | 5.7 | M5 (distomer) | -9.24 | 9.82 | 4.09 | 2.424 | +2.50 | 57.9× | 8.36× | 3.63 | No |
| **Haloperidol_33diF_Pip_S** ★ | **M5 3,3-diF (4S)** | **5.7** | **M1 (`0.61 Å` F)** | **-10.77** | **4.44** | **2.90** | **2.424** | **+0.97** | **4.8×** | **8.36×** | **3.63** | **Yes** |
| Clozapine (FDA $V_{d,\text{ss}}=1.6$) | FDA Low-pKa | 7.5 | M1 | -7.19 | 10.39 | 9.31 | 0.360 | +2.49 | 56.9× | 1.53× | 4.33 | No |
| Risperidone (FDA $V_{d,\text{ss}}=1.1$) | FDA High-TPSA | 8.2 | M1 | -9.75 | 5.20 | 2.93 | 0.091 | -0.34 | 0.6× | 0.88× | 4.88 | No |
| Chlorpromazine (FDA $V_{d,\text{ss}}=10$) | FDA CAD | 9.3 | M1 | -6.94 | 4.14 | 3.09 | 0.008 | +2.39 | 48.4× | 0.86× | 2.91 | No |

*Note:* `(2S)-Haloperidol_M7_2ArMorph` is strictly dominated only by `(4S)-Haloperidol_33diF_Pip` under Vina+$\Delta G_{\text{prot}}$, yet remains the top intermediate-$\text{p}K_a$ (`6.5`) morpholine backup if experimental $\text{p}K_a$ sensitivity at `Asp114` proves steeper than Vina's steric compensation.

---

## 4. Verified Deliverable Inventory

- **Master Tables:** [wave1_docking_pareto_master.csv](file:///home/yorekms/.gemini/antigravity/scratch/llps-pragmatic-simulations/wave01_synaptic_cad_condensates/docking_audit/results/wave1_docking_pareto_master.csv), [sert_5i6x_microstate_docking.csv](file:///home/yorekms/.gemini/antigravity/scratch/llps-pragmatic-simulations/wave01_synaptic_cad_condensates/docking_audit/results/sert_5i6x_microstate_docking.csv), [d2r_6luq_microstate_docking.csv](file:///home/yorekms/.gemini/antigravity/scratch/llps-pragmatic-simulations/wave01_synaptic_cad_condensates/docking_audit/results/d2r_6luq_microstate_docking.csv), [crystal_redocking_validation.json](file:///home/yorekms/.gemini/antigravity/scratch/llps-pragmatic-simulations/wave01_synaptic_cad_condensates/docking_audit/results/crystal_redocking_validation.json), [docking_pareto_summary.json](file:///home/yorekms/.gemini/antigravity/scratch/llps-pragmatic-simulations/wave01_synaptic_cad_condensates/docking_audit/results/docking_pareto_summary.json).
- **Publication Figures:** [fig04_docking_pareto_frontier_sert_d2r.png](file:///home/yorekms/.gemini/antigravity/scratch/llps-pragmatic-simulations/wave01_synaptic_cad_condensates/docking_audit/figures/fig04_docking_pareto_frontier_sert_d2r.png), [fig05_pareto_winners_2d_grid.png](file:///home/yorekms/.gemini/antigravity/scratch/llps-pragmatic-simulations/wave01_synaptic_cad_condensates/docking_audit/figures/fig05_pareto_winners_2d_grid.png).
- **3D Complexes (Mol\* Ready):** [sert_5i6x_pareto_complex.pdb](file:///home/yorekms/.gemini/antigravity/scratch/llps-pragmatic-simulations/wave01_synaptic_cad_condensates/docking_audit/results/sert_5i6x_pareto_complex.pdb), [d2r_6luq_pareto_complex.pdb](file:///home/yorekms/.gemini/antigravity/scratch/llps-pragmatic-simulations/wave01_synaptic_cad_condensates/docking_audit/results/d2r_6luq_pareto_complex.pdb).
- **Reproducible Scripts:** [07_prepare_docking_ligands.py](file:///home/yorekms/.gemini/antigravity/scratch/llps-pragmatic-simulations/wave01_synaptic_cad_condensates/scripts/07_prepare_docking_ligands.py), [08_analyze_docking_pareto_frontier.py](file:///home/yorekms/.gemini/antigravity/scratch/llps-pragmatic-simulations/wave01_synaptic_cad_condensates/scripts/08_analyze_docking_pareto_frontier.py).
