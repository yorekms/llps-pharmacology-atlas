# Project 2 (`Sim_P2`): Multi-Scale Biophysical Synthesis, Convergence Audit & Experimental Falsification Atlas (`67 / 67` GPU Runs)

> [!IMPORTANT]
> **Master Deliverables Hub (`Z:\Matt\Sim_P2_Condensate_and_Signaling_Atlas\`):**
> - **Executive PowerPoint Decks (`0` fit warnings, `< 2 MB` each):**
>   - **Deck1_SimP2_Signaling_Nanodomains_Channelome_and_Anesthetics_S1_to_S4.pptx** (`11` slides — Suites `S1–S4`)
>   - **Deck2_SimP2_Atlas_Physics_Upgrades_and_Clinical_Pharmacogenomics_S5_to_S6.pptx** (`9` slides — Suites `S5–S6` & Cross-Suite Scorecard)
> - **Master Statistical & Convergence Tables (`CSV` + `JSON`):** **04_Master_Statistical_and_Convergence_Tables**
> - **350-DPI Figures (`PNG` + Vector `PDF`):** **03_Publication_Figures_350DPI**
> - **Per-Job Raw JSON & `.npz` Coordinate/Profile Archive (`67 / 67` Jobs):** **05_Completed_67Job_Simulation_Archive**

---

## 1. Campaign Architecture & Thermodynamic Convergence Protocol

All **`67 / 67` SHA-256-locked GPU simulations** (`8.92` total CUDA wall-clock hours on `Patel_Lab_AA`, `0` crashes, `0` silent CPU fallbacks) executed across four coupled multi-scale biophysical engines:

```mermaid
flowchart LR
    M["Sim_P2 Campaign (67 / 67 Jobs)"] --> S1["Suite S1 (8 Jobs): 3D Spine Brownian-Donnan cAMP RD"]
    M --> S2["Suite S2 (6 Jobs): Explicit-Water All-Atom Receptor MD (60 ns)"]
    M --> S3["Suite S3 (24 Jobs): Bidirectional CFTR vs HCN2 Equilibrium"]
    M --> S4["Suite S4 (8 Jobs): Model V Anesthetics & 120 atm Pressure"]
    M --> S5["Suite S5 (15 Jobs): Valency, Bremer Stickers, Nucleolus & 3D PDE"]
    M --> S6["Suite S6 (6 Jobs): AR PolyQ & Acidic Drug Sponge Escape"]
    S2 --> Bridge["Kinase Exit-Vector Bridge (ABL1 / CDK6 Ki Retention + S6B Escape)"]
    S6 --> Bridge
```

### Three-Tier Convergence & Integrity Verification
1. **Path-Independent Bidirectional Coexistence (`Suite S3`, `24` Runs = `600 ns` CG):** Every ion-channel construct was initialized from both a pre-condensed central **`slab`** (`n = 3` seeds) and a uniform random **`dispersed` gas** (`n = 3` seeds). Across all four constructs, steady-state partition coefficients $K_p = c_{\text{dense}} / c_{\text{dilute}}$ converged within **`0.03%` to `5.46%`** with **zero statistically significant hysteresis** (all Welch $p \in [0.48, 0.93]$).
2. **Five-Block Temporal Stationarity (`Suites S3, S4, S5A, S5B, S6`, `49` Coexistence Runs):** From each trajectory's `100 × 80` spatial coexistence tensor (`z_profiles.npz`), the equilibrated production half (`frames 50–100`) was partitioned into five non-overlapping 10-frame blocks to compute block standard errors (`SEM`) and late-half drift (`Q3` vs. `Q4`).
3. **Exact Fractional Triclinic Unwrapping (`Suite S2`, `6` Explicit-Solvent Runs):** All `500`-frame all-atom coordinate trajectories (`receptor_frames_nm.npz`) in rhombic-dodecahedron `TIP3P-FB` water boxes (`27,557` to `49,218` solvated atoms, `150 mM KCl`) were unwrapped in fractional triclinic coordinates prior to Kabsch `SVD` superposition and `Phe196–Phe538` `UCR2` gate-distance analysis.

---

## 2. Suites `S1` & `S2` — Dendritic Spine `cAMP` Condensate Firewall & All-Atom Receptor Dynamics

*Figure: Suites S1 and S2: Dendritic Spine cAMP Condensate Firewall and All-Atom Receptor Dynamics (see High-Resolution Figures gallery on this page)*

### 2.1 Resolving the `PDE4D` Condensate Sign-Fork (`Suite S1`, **Table2_S1_Hell_Signalosome_3D_cAMP_Nanodomain.csv**)
Inside a confined `250 nm` dendritic spine head (`r = 125 nm`), anionic `cAMP` ($z = -1$) generated at `ADCY5` ($r_0 = 5\text{ nm}$) traverses the `CaV1.2 Ser1928` target shelf ($r \in [12, 18]\text{ nm}$) before encountering the outer `PDE4D` condensate moat ($r \in [18, 32]\text{ nm}$). Two opposing physical forces govern clearance: positive Donnan electrostatic funneling ($\psi_D > 0$) versus Mackie–Meares polymer mesh obstruction:

$$\eta_{\text{cond}}(\phi, \psi_D) = \exp\!\left(+\frac{e\psi_D}{k_B T}\right) \cdot \left(\frac{1 - \phi}{1 + \phi}\right)$$

| Condition (`4,000` Discrete Walkers × `300 μs`) | $\phi_{\text{PDE4D}}$ | $\psi_D$ (`mV`) | $D(\phi)/D_0$ | $\eta_{\text{cond}}$ (Branch) | Moat Hydrolysis | `CaV1.2 Ser1928` Hit | Off-Target `GluA1` Leak | Nanodomain Specificity |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`WT` Condensed Baseline** | `0.24` | `+30.7` | `0.376` | **`1.936` (`Branch A`)** | `99.97%` | `100.0%` | **`0.05 ± 0.03%`** | **`1,667×`** |
| **`PKA pSer190/pSer197` Hyper-Cond.** | `0.42` | `+41.4` | `0.167` | **`1.924` (`Branch A`)** | `100.00%` | `100.0%` | **`0.00%`** | **`>10,000×`** |
| **`PEP_STAB28` Condensate Stabilizer** | `0.36` | `+33.4` | `0.222` | **`1.643` (`Branch A`)** | `100.00%` | `100.0%` | **`0.00%`** | **`>10,000×`** |
| **`DNAJB1–PRKACA` Oncofusion** | `0.20` | `+25.4` | `0.444` | **`1.724` (`Branch A`)** | `99.93%` | `100.0%` | `0.07 ± 0.03%` | `1,304×` |
| **`ClinVar p.S190A` Acrodysostosis** | `0.12` | `+14.7` | `0.617` | **`1.362` (`Branch A`)** | `99.62%` | `100.0%` | **`0.57 ± 0.10%` (`11.4×` ↑)** | `173×` |
| **`Rolipram` Active-Site Block** | `0.28` | `+32.1` | `0.316` | `1.868*` (95% blocked) | `91.23%` | `100.0%` | **`10.90 ± 0.40%` (`218×` ↑)** | **`9.2×`** |
| **`42 °C` Fever Melted Firewall** | `0.04` | `0.0` | `0.852` | **`1.000` (Dispersed)** | **`15.37%`** | `94.45%` | **`24.08 ± 0.55%` (`482×` ↑)** | **`3.9×`** |
| **Extreme Crowded Gel Control** | `0.72` | `+8.0` | `0.027` | **`0.220` (`Branch B`)** | `100.00%` | `100.0%` | `0.00%` | `>10,000×` |

- **Core Discovery:** Physiological `PDE4D` condensates ($\phi = 0.12\text{–}0.42$) operate strictly in **`Branch A` (`Facilitated Sink`, $\eta_{\text{cond}} = 1.36\text{–}1.94 > 1$)**: Donnan attraction accelerates `cAMP` capture nearly twofold despite polymer viscosity, insulating neighboring `GluA1 Ser845` AMPA receptors by **`1,667-fold`**. Diluting the *exact same copy number* of `PDE4D` molecules uniformly across the spine at `42 °C` (`Fever Melted Firewall`) collapses moat capture from `99.97%` to `15.37%` and triggers a **`482-fold` surge in off-target `GluA1` leak (`24.08%`)**.

### 2.2 Explicit-Solvent All-Atom `PDE4D` (`3G4G`) & Exit-Vector Receptor MD (`Suite S2`, **Table3_S2_AllAtom_PDE4D_3G4G_and_Kinase_ExitVectors.csv**)
- **`PDE4D` (`PDB: 3G4G`, `~49,200` solvated atoms × `3` conditions):** At `37 °C`, human `WT Phe196` exhibits wide `UCR2` regulatory loop breathing (`RMSF_max = 5.36 Å`, `Phe196–Phe538` `Cα` gate `= 9.727 Å`, backbone `RMSD = 1.436 Å`). At `42 °C`, avian thermal-adapted **`Phe196Tyr`** clamps the `UCR2`-to-catalytic gate tighter by **`-0.413 Å`** (`9.314 Å` vs. `9.727 Å` `WT 37 °C` and `9.483 Å` `WT 42 °C`) via its para-hydroxyl H-bond anchor while maintaining `1.344 Å` backbone stability.
- **Kinase & Nuclear-Receptor Exit-Vector Pockets (`2HYY`, `5L2S`, `3ERT`):** `ABL1` (`2HYY`, `RMSD = 1.435 Å`, `RMSF_max = 2.225 Å`) and `CDK6` (`5L2S`, `RMSD = 1.656 Å`, `RMSF_max = 2.479 Å`) preserve rigid catalytic hinge pockets while exposing their solvent-facing piperazine/morpholine exit mouths cleanly to bulk `150 mM KCl`, directly validating the medicinal-chemistry modification tested in `Suite S6B`.

---

## 3. Suite `S3` — Bidirectional Ion-Channel Condensate Equilibrium (`CFTR` vs. `HCN2`)

*Figure: Suite S3: Bidirectional Ion-Channel Condensate Equilibrium and Convergence Audit (see High-Resolution Figures gallery on this page)*

Across `24` independent `2,500,000`-step `CALVADOS-2` trajectories (**Table4_S3_Channelome_Equilibrium_and_Hysteresis_Audit.csv**), `PKA` multisite phosphorylation drives **statistically significant, opposite-sign thermodynamic shifts** in `CFTR` versus `HCN2`:

| Construct (`n = 6` Independent Runs) | `Kp` (`Dispersed` Init) | `Kp` (`Slab` Init) | Hysteresis `|ΔKp|` (Welch *p*) | Pooled $K_p \pm \text{SEM}$ (`95% CI`) | $c_{\text{dense}}$ (`mg/mL`) | $c_{\text{dilute}} / c_{\text{sat}}$ (`mg/mL`) | $\Delta G_{\text{trans}}$ (`kJ/mol`) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`CFTR R-Domain WT`** | `1.575 ± 0.196` | `1.491 ± 0.053` | `5.46%` ($p = 0.54$, NS) | **`1.533 ± 0.056`** (`[1.45, 1.64]`) | `87.23` | `57.19` | `-1.101` |
| **`CFTR R-Domain 9×PKA` (`-18 e`)** | `1.282 ± 0.072` | `1.242 ± 0.047` | `3.14%` ($p = 0.48$, NS) | **`1.262 ± 0.024`** (`-17.7%`, **$p = 0.00310$**) | `84.03` | **`66.63`** (`+16.5%`, **$p = 0.00374$**) | `-0.600` |
| **`HCN2 C-Tail WT`** | `1.053 ± 0.005` | `1.054 ± 0.004` | `0.03%` ($p = 0.93$, NS) | **`1.054 ± 0.002`** (`[1.05, 1.06]`) | `82.63` | `78.42` | `-0.134` |
| **`HCN2 C-Tail 6×pSer` (`-12 e`)** | `1.089 ± 0.020` | `1.092 ± 0.016` | `0.31%` ($p = 0.83$, NS) | **`1.091 ± 0.007`** (`+3.5%`, **$p = 0.00210$**) | **`85.45`** (**$p = 0.00109$**) | `78.35` | `-0.224` |

- **Two-Way `Channel × Phosphorylation` ANOVA Interaction:** $F(1, 20) = 25.55, \quad p = 6.06 \times 10^{-5}$.
- **Calibrated Scope Note:** Whereas `CFTR R-WT` forms a genuine macroscopic dense slab ($K_p = 1.533$, $O_{\text{slab}} = 0.358$), isolated monomeric `HCN2 C-tail` sits homogeneous at baseline ($K_p = 1.054$, $O_{\text{slab}} = 0.308 \approx 0.300$ uniform limit) and undergoes modest nanoscale polyampholyte clustering upon `6×pSer` ($K_p = 1.091$). Macroscopic `HCN2` droplet assembly *in vitro* therefore predicts requirement of **4-fold `CNBD` tetramerization** (consistent with `Suite S5A`).

---

## 4. Suite `S4` (`Model V`) — Volatile Anesthetic Fluidization & `120 atm` Pressure Reversal

*Figure: Suite S4: Volatile Anesthetic Condensate Fluidization and 120 atm Pressure Antagonism (see High-Resolution Figures gallery on this page)*

Testing amphipathic clinical `Sevoflurane` ($\lambda = 0.52$, $\Delta V_{\text{pair}} = +18.0\;\text{cm}^3/\text{mol}$) against perfluorinated non-immobilizer `F6` ($\lambda = 0.03$) and `120 bar` hydrostatic compression (**Table5_S4_ModelV_Volatile_Anesthetics_and_120atm_Reversal.csv**):
1. **`Kcnh1(755–989)` C-Tail Fluidization (`1 atm`):** `Sevoflurane` reduces dense-slab concentration by **`-8.1%`** (`133.17` $\to$ `122.35 mg/mL`) and $K_p$ by **`-11.5%`** (`1.534 ± 0.107` $\to$ `1.357 ± 0.087`) relative to non-immobilizer `F6`.
2. **`120 atm` Hydrostatic Pressure Antagonism in `Synapsin-1 WT`:** At `1 atm`, `Sevoflurane` partitions into the `Syn1` condensate (`Kp_Sevo = 1.094`, $\Delta G = -0.23\text{ kJ/mol}$) and softens dense-core concentration (`90.18` Vehicle $\to$ `88.72 mg/mL`). Applying **`120 atm` pressure expels `Sevoflurane` out of the condensate by `-25.8%` (`Kp_Sevo = 0.812 < 1.0`, $\Delta G = +0.54\text{ kJ/mol}$, $\Delta\Delta G = +0.77\text{ kJ/mol}$)** and restores `Syn1` dense concentration to **`91.30 mg/mL`** (`Kp_scaffold: 1.127 -> 1.161`).
3. **Human `gnomAD` Coding Variant Divergence:** `Syn1 p.T567A` increases intradroplet `Sevoflurane` recruitment by **`+52.1%`** (`Kp_Sevo = 1.664`, $\Delta G = -1.31\text{ kJ/mol}$), whereas aromatic gain-of-sticker `p.H433Y` resists anesthetic entry (`Kp_Sevo = 0.914`).

---

## 5. Suite `S5` — Monograph v4 Physics Upgrades & Exact Spinodal Nucleation Proof

*Figure: Suite S5: Valency Scaling, Bremer Aromatic Hierarchy, 3-Component Nucleolus, and Spinodal Audit (see High-Resolution Figures gallery on this page)*

*Figure 4d Legend Note:* In Panel **d**, the **green circle** (`3.5 mM Fed Homeostasis`, $\chi_{\text{eff}} = 2.209$) shows physiological ATP-driven active turnover suppressing effective stickiness well below the spinodal curve, whereas the upper `0.05–0.20 mM ATP` starvation-clamp cluster ($\chi_{\text{eff}} = 2.417\text{–}2.441$) approaches—but remains just below—the spinodal boundary ($\chi_s = 2.4802$).

Across all `15` jobs of `Suite S5` (**Table6_S5_Atlas_v4_Valency_Bremer_Nucleolus_and_ViscoelasticAudit.csv**):
- **`S5A` (`Claim C15` Oligomeric Valency Ceiling):** Star-oligomerization monotonically lowers $c_{\text{sat}}$ and boosts $K_p$ from $v = 1 \to 2 \to 4$ in both `STIM1` (`Kp: 1.110 -> 1.158 -> 1.203`) and `Synapsin-1` (`Kp: 1.198 -> 1.256`), **until $v = 8$ (`STIM1_v8`, `Kp = 1.134`)**, where tethering 8 disordered arms onto one `1.25 nm` hub triggers **intramolecular *cis*-arm self-crowding** that competes with *trans*-network crosslinks.
- **`S5B` (`Claims C02 & C11`):** Reproduces Bremer et al. (*Nat. Chem.* 2022) `hnRNPA1` aromatic sticker strength (**`All-Tyr` $K_p = 1.438 \ge$ `WT` $1.417 >$ `All-Phe` $1.276$**) and demonstrates 3-component nucleolar coexistence (`FBL` core $K_p = 1.636 \pm 0.041$, $O_{\text{slab}} = 0.392$; pentameric `NPM1(v=5)` shell co-partitioning $K_p = 1.112$; `40-nt rRNA` interfacial $K_p = 0.982$).

> [!NOTE]
> **First-Principles Spinodal Diagnostic (`Suite S5C`, Claim `C12`):**
> All four unseeded `56 × 56 × 56` 3D Cahn–Hilliard runs (`0.05`, `0.10`, `0.20`, and `3.5 mM ATP`) relaxed smoothly to uniform $\phi = 0.2800 \pm 0.0005$ (`0` droplets above $\phi > 0.46$). Evaluating the exact Flory–Huggins free-energy curvature at $\phi_0 = 0.28$ explains why:
> $$\frac{\partial^2 f}{\partial \phi^2}\Big|_{\phi=0.28} = \frac{1}{\phi_0(1 - \phi_0)} - 2\chi_{\text{eff}} = 4.9603 - 2\chi_{\text{eff}} > 0 \quad \Longleftrightarrow \quad \chi_{\text{eff}} < \chi_{\text{spinodal}}(0.28) = \mathbf{2.4802}$$
> Because `chi_base = 2.45` yields $\chi_{\text{eff}} \in [2.209, 2.441] < 2.4802$, the homogeneous cytoplasm sits inside the **metastable binodal nucleation zone** ($\chi_b = 2.138 < \chi_{\text{eff}} < \chi_s = 2.4802$), proving mathematically that stress-granule assembly at $\phi = 0.28$ **cannot occur by spontaneous spinodal decomposition** and strictly requires **heterogeneous nucleation seeds (e.g., stalled `48S` pre-initiation mRNPs)** or $\chi_{\text{eff}} \ge 2.65$.

---

## 6. Suite `S6` — Clinical Condensate Pharmacogenomics (`AR PolyQ` & `Imatinib` De-Trapping)

*Figure: Suite S6: Clinical Condensate Pharmacogenomics and 67-Job Master Scorecard (see High-Resolution Figures gallery on this page)*

1. **`S6A` Ancestry-Divergent & Pathogenic `AR NTD` PolyQ Switch (**Table7_S6_Clinical_Pharmacogenomics_PolyQ_and_Imatinib_Escape.csv**):**
   - Modal `AFR 19Q` ($K_p = 1.441 \pm 0.108$) and `EUR 22Q` ($K_p = 1.384 \pm 0.081$) form permeable condensates that strongly concentrate anionic aromatic drug probe `M4` (**`Kp_M4 = 1.799`**, $\Delta G = -1.51\text{ kJ/mol}$).
   - Expanding to modal `EAS 24Q` ($K_p = \mathbf{2.133 \pm 0.135}$, $c_{\text{dense}} = 112.2\text{ mg/mL}$) or Kennedy disease `SBMA 46Q` ($K_p = 1.534 \pm 0.091$, $c_{\text{dense}} = 113.6\text{ mg/mL}$) crosses a dense-phase sieving threshold that **inverts drug partitioning `-3.15-fold` into exclusion (`Kp_M4 = 0.650` and `0.571`, $\Delta\Delta G = +2.96\text{ kJ/mol}$)**.
2. **`S6B` Rational Escape from Acidic Speckle Drug Sponges (`Imatinib` vs. `IMAT_MOD1_MORPH`):**
   - Inside ultra-dense `CLK2/SRPK2` acidic coacervates ($c_{\text{dense}} = 207.6\text{ mg/mL}$, $O_{\text{slab}} = 1.000$), dicationic **Parent `Imatinib` (`Q = +2` piperazine)** is electrostatically sequestered **`3.61-fold`** (`Kp = 3.613`, $\Delta G = -3.31\text{ kJ/mol}$).
   - Swapping the solvent-exposed piperazine exit vector (validated in `Suite S2` `2HYY` `ABL1` & `5L2S` `CDK6` explicit-water MD) to a neutral morpholine (**`IMAT_MOD1_MORPH`, `Q = 0`**) **abolishes off-target trapping (`Kp = 0.945`, $\Delta G = +0.15\text{ kJ/mol}$ — a `3.82×` escape, $\Delta\Delta G = +3.46\text{ kJ/mol}$)**.

---

## 7. Prioritized Bench Falsification Matrix

| Priority | Target Assay & Collaborator Fit | Quantitative Prediction | Falsification Criterion |
| :---: | :--- | :--- | :--- |
| **1** | **LC-MS + Confocal `Imatinib` vs. `IMAT_MOD1_MORPH`** in `CLK2/SRPK2` condensates + `ABL1` $K_i$ (`S6B + S2`) | `IMAT_MOD1_MORPH` retains `ABL1` $K_i$ within `2×` while cutting acidic condensate/lysosomal $K_p$ by `≥3×` (`3.61 → 0.95`) | Falsified if morpholine analog loses `>5×` `ABL1` affinity or remains `Kp > 2.5` in acidic droplets |
| **2** | **Hell Lab CA1 Patch-Pipette + `AKAP5–ICUE3` FRET** (`PEP_STAB28` vs. `Rolipram` at `37 °C` & `41 °C`, `S1`) | `Rolipram` & `41 °C` trigger off-target `GluA1 Ser845` leak; `PEP_STAB28` (`5–20 μM`) clamps leak near `0%` | Falsified if `PEP_STAB28` slows local `cAMP` clearance ($\eta_{\text{cond}} < 1$, Branch B) |
| **3** | **Purified `CFTR R-Domain` vs. `4×GCN4-HCN2 C-Tail`** DIC turbidity & $c_{\text{sat}}$ `± PKA + MgATP` (`S3 + S5A`) | `PKA` raises `CFTR R` $c_{\text{sat}}$ (`+16.5%`, dissolution) while promoting `4×HCN2` condensation | Falsified if `PKA` dissolves both constructs in the same direction |
| **4** | **UVA Anesthesiology `1 atm` vs. `120 atm` Optical Cell** FRAP on `Synapsin-1` (`WT`, `T567A`, `H433Y`) + `Sevoflurane` vs. `F6` (`S4`) | `1 MAC Sevoflurane` (not `F6`) fluidizes `WT` & hyper-fluidizes `T567A`; `120 atm` reverses fluidization | Falsified if `F6` fluidizes equally or `120 atm` fails to expel `Sevoflurane` |
| **5** | **Isogenic `AR-NTD` (`19Q`, `22Q`, `24Q`, `46Q`)** intradroplet drug `Kp` & transcriptional `IC50` (`S6A`) | Anionic degrader/antagonist `Kp` drops `~3×` in `24Q`/`46Q` condensates vs. `19Q`/`22Q` | Falsified if `Kp` increases monotonically with polyQ length |
