# Falsifiable Wet-Lab Experimental Validation Protocol — Synaptic Condensates, Phase-Steering Redesigns & Mailman/UVA Dopamine D1R Pharmacology

**Target Laboratories:** UVA Anesthesiology / Neuroscience & Dr. Richard B. Mailman / Dr. Xuemei Huang Laboratory (UVA School of Medicine)  
**Companion Dataset:** `wave01_complete_results_package/` (SHA-256 verified)  
**Timeline:** 10–14 bench days (3 parallelizable modular workstreams)  
**Design Principle:** Every computational prediction is paired with a **single decisive falsification experiment**, a pre-registered statistical sample size ($n$) achieving $\ge 90\%$ power at $\alpha = 0.05$, and explicit **Pass / Falsify numeric thresholds** decided prior to unblinding.

---

## 1. Master Pre-Registered Falsification Matrix

| # | Computational Prediction (Wave 1 / Docking / Mailman D1R) | Decisive Bench Assay | Replicate Size ($n$) | Pass Criterion (Confirms Model) | Falsification Criterion (Refutes Model) |
| :--- | :--- | :--- | :---: | :--- | :--- |
| **F1** | **Across-Synapse Donnan Dipole (`+14.2 mV`):** Presynaptic `SYN1 WT` (`+6.75 mV`) vs Inhibitory `GPHN 6pS` (`-7.48 mV`) | Confocal partitioning of anionic (`Alexa-488`, $Q=-2$) vs cationic (`Rhodamine-123` / `ATTO-488-amine`, $Q=+1$) fluorophores in purified droplets | `n = 3` preps (`15` droplets/prep) | Ratio $K_p(\text{Anion})/K_p(\text{Cation})$ is $\ge 2.5\times$ higher in `SYN1` than in `GPHN 6E` ($p < 0.01$) | Both droplets partition anionic and cationic dyes within ±20% (same electrostatic polarity) |
| **F2** | **Acidic-Vesicle Trap vs Neutral Phase Escape (`Propofol` vs `Ketamine`; `Imipramine` vs `N-oxide`)** | Spin-down LC-MS/MS partitioning in `pH 5.5` acidic liposomes (`ΔpH = 1.9`) & purified `SYN1`/`GPHN` droplets | `n = 4` independent phase separations | `Ketamine` $K_p^{\text{acid}} / \text{Propofol } K_p^{\text{acid}} \ge 8\times$ (model `19.3×`); `Imipramine / N-oxide` $\ge 4\times$ (human $V_{d,\text{ss}}$ `6.3×`) | Neutral `Propofol` traps $\ge$ cationic `Ketamine` in acidic liposomes, or `Imipramine N-oxide` shows $< 1.5\times$ reduction |
| **F3** | **Human vs Mouse `GPHN` Donnan Deficit (`-2.89` vs `-0.65 mV`, `4.5×`) & Splice-Isoform Variants (`DLG4 H270R`, `GPHN N280S`)** | UV-280 supernatant depletion ($c_{\text{sat}}$), turbidity ($A_{350}$), and FRAP ($t_{1/2}$) on purified recombinant IDRs | `n = 4` independent protein preps | `DLG4_Iso H270R` & `GPHN C3/C4 N280S` raise $c_{\text{sat}}$ by $\ge 1.5\times$ ($p < 0.05$); Human `GPHN` recruits cationic probe $\ge 1.8\times$ more strongly than Mouse `Gphn` | No $c_{\text{sat}}$ increase ($< 1.15\times$) for `H270R`/`N280S`, or Mouse `Gphn` shows equal/stronger negative Donnan recruitment |
| **F4** | **SERT Goldilocks `pKa` (`Citalopram_M7_Morph > M5_CF3`) & D2R Enantioselectivity (`(4S) > (4R)-Haloperidol_33diF_Pip`)** | Radioligand competition (`[3H]-Citalopram` on hSERT; `[3H]-Spiperone` on hD2R) + acidic-liposome LC-MS washout | `n = 4` concentration-response curves (`10` pts each) | `Citalopram_M7_Morph` $K_i$ is $\ge 5\times$ tighter than `M5_CF3` while cutting acidic-liposome trapping $\ge 2.5\times$; **`(4S)` beats `(4R)-Haloperidol_33diF_Pip` by $\ge 4\times$ on hD2R** | `M5_CF3` equals/beats `M7_Morph` on hSERT, OR `(4R)` equals/beats `(4S)-Haloperidol_33diF_Pip` on hD2R |
| **F5** | **Mailman D1R Aging Mechanism (`PMID 38823551`): Lysosomal Sequestration of Cationic `2MDHX` vs Neutral `PF-06256142` / `Tavapadon`** | Acute cAMP (`GloSensor`) & $\beta$-arrestin2 (`NanoBiT`) `EC50` in lysosome-expanded (aged/sucrose-loaded) D1R cells **$\pm$ `100 nM` Bafilomycin A1** (V-ATPase collapse) | `n = 5` independent biological replicates | Bafilomycin A1 **left-shifts (rescues) `2MDHX` & `CY 208-243` `EC50` by $\ge 1.5\times$** ($p < 0.01$) while shifting neutral `Tavapadon` & `PF-06256142` by $< 1.2\times$ | Bafilomycin A1 produces no differential `EC50` rescue between cationic `2MDHX` and neutral `Tavapadon` ($p > 0.10$) |
| **F6** | **Human-vs-Rat `DRD1` `ECL2` Divergence (`9/31` vs `35/415`, `OR = 4.44`) & `gnomAD v4` `p.S259Y` (`4.59%` ASJ)** | HEK293T expression of Human `DRD1`, Rat `Drd1`, Rat-`hECL2` chimera, and Human `DRD1 p.S259Y` (`Gs`-cAMP + $\beta$-arrestin2 BRET) | `n = 5` independent transfections | Rat-`hECL2` swap shifts non-catechol (`Tavapadon`/`PF-06412562`) affinity/efficacy toward Human `DRD1`; `p.S259Y` measurably alters $\Delta\log(E_{\max}/\text{EC}_{50})$ `Gs`/$\beta$-arrestin2 bias factor ($\ge 0.3$ log units) | Zero functional difference between Human and Rat `DRD1` for non-catechols, and `p.S259Y` bias factor matches WT within $\pm 0.1$ log units |
| **F7** | **`GABA_A (6X3T)` Neutral TMD Requirement (`Propofol`/`Etomidate` vs Cationic `Propofol_NMe2_Cat` & `S-Ketamine`)** | Whole-cell patch-clamp on HEK293 cells expressing human $\alpha 1\beta 2\gamma 2$ `GABA_A` (WT vs $\beta 2\text{-N265M}$) | `n = 6` cells per construct | Neutral `Propofol` & `Propofol_4F` potentiate `EC10` GABA current $\ge 3\times$ (abolished by $\beta 2\text{-N265M}$), whereas cationic `Propofol_NMe2_Cat` loses $\ge 5\times$ potency and traps in acidic vesicles | Cationic `Propofol_NMe2_Cat` matches `Propofol` $\beta 2\text{-N265}$-dependent potentiation without acidic-vesicle trapping |

---

## 2. Workstream A (Days 1–5): Cell-Free Synaptic Condensate & Partitioning Assays

### 2.1 Recombinant Protein Constructs (E. coli BL21(DE3), His6-TEV Cleavable)
All constructs match the exact UniProt / Ensembl `GRCh38` coordinates simulated in Wave 1:

| Construct | Accession / Isoform | Residue Range | Variant / Control Arm | Expression Tag & Buffer Storage |
| :--- | :--- | :---: | :--- | :--- |
| **Human `SYN1` C-IDR** | `P17600` (canonical) | `416–705` (290 aa) | `WT`, **`p.H433Y`** (ASJ), **`p.T567A`** (AFR) | `His6-SUMO-SYN1` → cleave tag cleanly (`500 mM NaCl, 20 mM HEPES pH 7.4, 1 mM TCEP` to keep soluble until dilution!) |
| **Human `DLG4` (PSD-95) & `SYNGAP1`** | Canonical `P78352` + Isoform `ENST00000485100`; `Q96PV0` C-tail | Full PDZ3-SH3-GK + `SYNGAP1` `1030–1343` | `DLG4_Iso WT` vs **`p.H270R`** (ASJ); `SYNGAP1 WT` vs **`p.I1115T`** (EAS) | High-salt soluble stock (`300 mM KCl, 20 mM HEPES pH 7.4, 1 mM DTT`) |
| **Human & Mouse `GPHN` Linker** | Human `Q9NQX3` + C3/C4 `ENST00000903922`; Mouse `Q8BUV3` | Linker `181–318` (and C3/C4 `181–359`) | Human `WT`, **`6E` phosphomimetic** (`6pS`), C3/C4 `WT` vs **`p.N280S`** (AMR), **Mouse `Gphn` WT** | `250 mM KCl, 20 mM HEPES pH 7.4, 1 mM TCEP` |

### 2.2 Assay Buffer Recipes (Matched Exactly to CALVADOS-2 `150 mM` Ionic Strength)
- **Physiological Buffer (`pH 7.4`):** `150 mM KCl, 20 mM HEPES-KOH (pH 7.40 ± 0.02 at 37 °C), 1 mM TCEP, 0.01% NaN3` (verify conductivity matches `150 mM` ionic strength).
- **Synaptic / Ischemic Acidosis Buffer (`pH 6.4`):** `150 mM KCl, 20 mM MES-KOH (pH 6.40 ± 0.02 at 37 °C), 1 mM TCEP`.
- **Enzymatic `SYN1` CaMKII Phosphorylation Control:** Incubate `40 µM` `SYN1 WT` or `T567A` with `50 nM` active recombinant `CaMKIIα`, `1 µM` Calmodulin, `1 mM CaCl2`, `5 mM MgCl2`, `2 mM ATP` for `30 min` at `30 °C` (confirm `3pS` vs `2pS` stoichiometry by intact-protein ESI-MS before triggering LLPS!).
- **Acidic Synaptic Vesicle / Lysosome Mimetic Liposomes (`pH 5.5` lumen / `pH 7.4` exterior):** Extrude `100 nm` LUVs (`POPC : POPE : POPS : Cholesterol = 45 : 20 : 15 : 20 mol%`) in `150 mM KCl, 50 mM Citrate-MES pH 5.50`, then immediately exchange exterior buffer via PD-10 desalting column into `150 mM KCl, 20 mM HEPES pH 7.40` (verify $\Delta\text{pH}$ persistence over 60 min with `1 µM` intraluminal `HPTS` pyranine ratiometric dye; negative control = `+10 µM Nigericin` to collapse $\Delta\text{pH}$!).

### 2.3 Experiment A1 — Direct Optical Readout of the Across-Synapse Donnan Dipole (`F1`)
1. Trigger phase separation at `25 µM` protein (`3% w/v` PEG-8000 for `GPHN` if needed; run PEG-free `35 µM` verification arm for `SYN1` & `PSD-95+SynGAP1`) in `pH 7.4` buffer at `37 °C` inside passivated (`1% Pluronic F-127`) 384-well glass-bottom plates (`Cellvis`).
2. Add `200 nM` **anionic probe** (`Alexa Fluor 488 free acid`, $Q=-2$, Ex 488 / Em 520) OR `200 nM` **cationic probe** (`ATTO 488-amine` or `Rhodamine-123`, $Q=+1$) to separate paired wells (`n = 3` biological protein preps, `15` droplets per well, mid-plane z-slice).
3. Compute background-subtracted partition coefficient $K_p = (I_{\text{dense}} - I_{\text{bg}}) / (I_{\text{dilute}} - I_{\text{bg}})$ and the **electrostatic polarity index** $\Pi = \log_{10}[K_p(\text{Anion}) / K_p(\text{Cation})]$.
4. **Expected Quantitative Outcome:** `SYN1 WT` yields $\Pi > +0.4$ (positive core Donnan potential attracts anion, excludes cation), whereas `GPHN 6E` yields $\Pi < -0.4$ (negative core Donnan potential attracts cation, excludes anion), directly establishing the `~14 mV` across-synapse Donnan dipole. Mouse `Gphn` WT is predicted to show a substantially muted negative $\Pi$ vs Human `GPHN WT` (`F3`).

### 2.4 Experiment A2 — Spin-Down LC-MS/MS Drug Partitioning (`F2` & `F4`)
1. Assemble `100 µL` droplet reactions (`30 µM` `SYN1 WT`, `GPHN 6E`, or `5 mM` lipid `pH 5.5/7.4` acidic LUVs ± `10 µM Nigericin`) containing `5 µM` test compound (`0.5%` DMSO max, blinded tube IDs):
   - **Anesthetic panel:** `Propofol`, `Etomidate`, `S-Ketamine`, `Midazolam`, `Lidocaine`, `Propofol_4F`, `Propofol_NMe2_Cat`.
   - **Clinical benchmark pair:** `Imipramine` vs `Imipramine N-oxide`.
   - **Phase-Steering SERT/D2R pairs:** `Citalopram` vs `Citalopram_M7_Morph` vs `Citalopram_M5_CF3`; `Haloperidol` vs `(4S)-Haloperidol_33diF_Pip`.
   - **Mailman D1R panel:** `2MDHX`, `Dihydrexidine`, `CY 208-243`, `PF-06256142`, `PF-06412562`, `Tavapadon`.
2. Equilibrate `20 min` at `37 °C` with gentle orbital mixing (`300 rpm`), then pellet dense condensate phase at `16,000 × g` for `15 min` at `37 °C` (or `100,000 × g` `30 min` ultracentrifugation / `10 kDa` ultrafiltration for LUVs).
3. Aspirate `80 µL` dilute supernatant without disturbing pellet; dissolve pellet in `100 µL` `80:20` MeCN:water + `0.1%` formic acid + deuterated internal standard (`d6-Propofol` / `d4-Haloperidol` / `d6-Dopamine`). Quantify both phases by LC-MS/MS (standard curve `1 nM–20 µM`, $R^2 > 0.995$) and compute mass-balance recovery (`target 85–115%`) and volume-corrected $K_p = C_{\text{dense}} / C_{\text{dilute}}$.

### 2.5 Experiment A3 — Variant Phase Boundary (`c_sat`) & FRAP (`F3`)
1. Prepare `8`-point serial protein dilutions (`1–80 µM`) in `pH 7.4` and `pH 6.4` buffers (`n = 4` independent preps).
2. Read turbidity ($A_{350}$) in 384-well plates (`37 °C`), then spin down (`16,000 × g, 15 min`) and quantify dilute-phase saturation concentration $c_{\text{sat}}$ via NanoDrop / BCA / fluorescent calibration curve (`1%` labeled tracer).
3. Perform FRAP (`1.5 µm` circular bleach ROI inside `> 5 µm` droplets, `488 nm` `100%` laser `200 ms`, recover `120 s` at `1 Hz`) to separate liquid-like condensation from gelation/aggregation for `DLG4_Iso H270R`, `GPHN C3/C4 N280S`, `SYN1 H433Y` (`pH 7.4` vs `pH 6.4`), and `SYNGAP1 I1115T`.

---

## 3. Workstream B (Days 5–10): Mailman / Huang Lab Dopamine D1R Validation Suite

### 3.1 Experiment B1 — Direct Bafilomycin A1 Falsification of Aging Potency Loss (`F5`, `PMID 38823551`)
This is the **single cleanest, fastest (3-day) mechanistic test** for Dr. Mailman & Dr. Huang's aging D1R program:

1. **Cell System (2 Parallel Arms):**
   - *Arm 1 (Rapid Controlled Model):* Stable `HEK293-hDRD1` (co-expressing `pGloSensor-22F` cAMP or `LgBiT-β-arr2 / hDRD1-SmBiT`) cultured for `48 h` in normal media (**Young/Basal**) vs **`50 mM` sucrose** (`48 h`, classic reversible non-toxic osmotic lysosomal enlargement expanding acidic compartment volume `2.5–3.0×` — verify exact fold-expansion by `50 nM LysoTracker Red DND-99` flow cytometry!).
   - *Arm 2 (Native Aging Validation):* Primary striatal/cortical neurons or acute striatal slices from young (`3–4 mo`) vs aged (`20–24 mo`) rats/mice (matching `PMID 38823551`).
2. **V-ATPase Collapse Perturbation (`± Bafilomycin A1`):**
   - Pretreat paired replicate plates for **`30 min` at `37 °C`** with **`100 nM Bafilomycin A1`** (collapses lysosomal/endosomal $\Delta\text{pH}$ from `~4.8` to `~7.2` with zero acute cytotoxicity; confirm complete `LysoTracker` quenching on sentinel wells!) or `0.1% DMSO` vehicle.
3. **Head-to-Head Agonist Concentration-Response (`10` half-log doses, `0.03 nM – 10 µM`, `n = 5` independent biological runs):**
   - **Cationic Gen-2 Panel ($Q=+1$):** `2MDHX`, `Dihydrexidine`, `CY 208-243`.
   - **Neutral Gen-3 Panel ($Q=0$):** `PF-06256142`, `PF-06412562`, `Tavapadon`.
   - Measure acute cAMP peak (`10 min`) and $\beta$-arrestin2 recruitment (`15 min`), plus `60 min` washout recovery (`3×` warm HBSS washes → residual signaling at `15, 30, 60, 120 min` to directly test lysosomal slow-bleed hysteresis!).
4. **Decisive Readout:** Compute the **Bafilomycin Potency Shift Ratio** `BPR = EC50(Veh) / EC50(BafA1)` in lysosome-expanded cells.
   - **Model Confirmation:** $\text{BPR} \ge 1.5\times$ for cationic `2MDHX`/`CY 208-243` AND $\text{BPR} \in [0.85, 1.20]$ for neutral `PF-06256142`/`Tavapadon` (two-way ANOVA Charge × BafA1 interaction $p < 0.01$).
   - **Clean Falsification:** If Bafilomycin A1 fails to rescue `2MDHX` potency ($\text{BPR} < 1.2\times$) despite verified `LysoTracker` collapse, the lysosomal-sequestration explanation of `PMID 38823551` is refuted and age-dependent shifts must be driven instead by receptor density / `Gs` coupling.

### 3.2 Experiment B2 — Human vs. Rat `DRD1` `ECL2` Chimera Swap (`F6a`)
1. Generate 3 matched N-terminally `FLAG`-tagged pcDNA3.1 constructs (normalize surface expression by cell-surface anti-FLAG ELISA!):
   - `hDRD1-WT` (Human `P21728`),
   - `rDrd1-WT` (Rat `P18901`),
   - `rDrd1-hECL2` (Rat backbone with Human `ECL2` residues `162–192`, restoring Human `S188`, `S189`, `K186`, `D187`, `S170`, `A176`, `A180`, `I183`).
2. Run `[3H]-SCH 23390` saturation (`Kd`/`Bmax`) + competition binding (`Ki`) and `GloSensor` cAMP / $\beta$-arrestin2 concentration-response curves (`n = 5`) for **`Tavapadon`**, **`PF-06412562`**, **`PF-06256142`**, **`PW0464`**, and **`2MDHX`** (control catechol that does not rely on the extended `ECL2` subpocket).

### 3.3 Experiment B3 — `gnomAD v4` `DRD1 p.S259Y` (`rs74414188`, `4.59%` ASJ) Signaling-Bias Assay (`F6b`)
1. Construct `FLAG-hDRD1-WT`, **`FLAG-hDRD1-S259Y`** (deletes verified `ICL3` phosphoserine `pS259`), and **`FLAG-hDRD1-S259D`** (phosphomimetic control) via QuikChange mutagenesis (Sanger-verified).
2. In matched-expression HEK293T cells (`n = 5` independent transfections), measure `Gs`-cAMP (`GloSensor`), `GRK2/4` translocation, and $\beta$-arrestin2 recruitment (`BRET2`) across `Dopamine`, `2MDHX`, `Dihydrexidine`, `PF-06412562`, and `Tavapadon`.
3. Compute the operational bias factor $\Delta\Delta\log(\tau/K_A)$ relative to `Dopamine` on `WT` vs `p.S259Y` (Black–Leff operational model). A $\ge 0.3$ log-unit shift (`≥ 2×` signaling bias shift) establishes `rs74414188` as an actionable human pharmacogenetic modifier for clinical D1R trials (`Tavapadon`/*Juvmo*, `PF-06412562`).

---

## 4. Workstream C (Days 7–14): Receptor Binding & Electrophysiology Checks (`SERT`, `D2R`, `GABA_A`)

| Target | Assay Format | Compounds Compared (`n = 4–6` per arm) | Critical Structural Test |
| :--- | :--- | :--- | :--- |
| **Human SERT (`5I6X`)** | `[3H]-Citalopram` competition binding + `[3H]-5-HT` uptake in hSERT-HEK293 membranes | `Citalopram`, **`Citalopram_M7_Morph`**, `Citalopram_M6_FAzet`, `Citalopram_M5_CF3`; `Paroxetine` vs `Paroxetine_M5_CF3` | Verifies intermediate `pKa 6.5–6.8` (`M7_Morph`/`M6_FAzet`) preserves `Asp98` potency within `≤ 5×` of parent while `M5_CF3` suffers a `> 20×` cliff (`n = 5` Vina Welch $p = 4.3 \times 10^{-4}$). |
| **Human D2R (`6LUQ`)** | `[3H]-Spiperone` competition binding + Gi/o cAMP inhibition in hD2R-CHO membranes | `Haloperidol`, `Haloperidol_3F_Pip_trans`, **`(4S)-Haloperidol_33diF_Pip`** vs **`(4R)-Haloperidol_33diF_Pip`** (chiral HPLC separated!) | Verifies `≥ 4×` eudismic ratio favoring `(4S)` over `(4R)` (`5/5` vs `0/5` Mode-1 crystal lock, Fisher $p = 0.0079$) plus `8×` acidic-liposome washout escape. |
| **Human `GABA_A` (`6X3T`)** | Automated whole-cell patch-clamp (`HEK293` $\alpha 1\beta 2\gamma 2$ **WT** vs **$\beta 2\text{-N265M}$** mutant) | `Propofol`, `Propofol_4F`, `Etomidate`, **`Propofol_NMe2_Cat`**, `Midazolam`, `S-Ketamine` | Verifies neutral `Propofol`/`Propofol_4F`/`Etomidate` act selectively via the $\beta 2\text{-N265}$ TMD pocket without acidic-SV trapping, whereas cationic `Propofol_NMe2_Cat` & `S-Ketamine` fail $\beta 2\text{-N265}$ potentiation and trap `58–95×` in acidic vesicles. |

---

## 5. Statistical Power Justification, Blinding & QC Standards

1. **Sample Size Power Calculations ($\alpha = 0.05$, Two-Sided Welch $t$-Test, Power $1-\beta \ge 0.90$):**
   - For large expected shifts (`|d| ≥ 2.5`: Donnan dipole `F1`, acidic-liposome partitioning `F2`, `M7 vs M5` SERT `F4`, Bafilomycin A1 `2MDHX` vs `Tavapadon` `F5`), **`n = 4` biological replicates per arm provides `> 92%` statistical power**. We mandate **`n = 4–5` independent biological replicates** (never technical well replicates counted as $n$!) for all biochemical/cellular assays and **`n = 6` patched cells** per construct for `GABA_A` electrophysiology.
2. **Blinding & Randomization:**
   - All compound vials (`M7_Morph` vs `M5_CF3`; `(4S)` vs `(4R)`; `2MDHX` vs `Tavapadon`) and mutant protein aliquots (`WT` vs `H270R`/`N280S`/`S259Y`) must be coded by a third party prior to assay execution and plate layout randomized across inner wells (avoiding edge-well evaporation artifacts).
3. **Mandatory Quality Controls:**
   - **Mass-balance check** on every LC-MS/MS partitioning run (`85–115%` total drug recovery); exclude & repeat any compound adhering nonspecifically to polypropylene tubes (use low-binding glass inserts for lipophilic anesthetics like `Propofol`!).
   - **Surface expression normalization** (`anti-FLAG ELISA`) on all `DRD1` mutant/chimera transfections (`< 15%` variance across constructs before comparing $E_{\max}$ or bias factors).
   - **Multiple-testing control:** Apply Benjamini–Hochberg FDR (`q < 0.05`) across multi-compound panels alongside exact reported two-sided $p$-values and 95% confidence intervals.
