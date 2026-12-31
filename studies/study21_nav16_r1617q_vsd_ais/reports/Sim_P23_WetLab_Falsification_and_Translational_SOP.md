# Sim_P23 Wet-Lab Falsification & Translational Patch-Clamp SOP

## Experimental Validation Roadmap for Human $\text{Na}_V1.6$ (`SCN8A p.R1617Q`) Layer 4–5 Cortical Slices & Heterologous `WT / R1617Q` Voltage-Clamp

**Study Reference:** `Study 21` (`Sim_P23_SCN8A_Nav16_R1617Q_VSD_Condensates`, `30/30` GPU Runs = `840.0 ns` MD)  
**Empirical Anchor:** Layer 4–5 Cortical Pyramidal Neurons in `Scn8a^{R1617Q/+}` Mutant Mice (`Master_Ramp.csv`, recording `2025_9_11msy_0001.abf`: `RMP = −53.19 mV`, `Thresh = −50.90 mV`, `70` ramp spikes, `Mean ISI = 10.71 ms` [`~93 Hz`], `+956.2 V/s` upstroke, `APD50 = 0.098 ms`)

---

## 1. Objective & Falsification Philosophy

`Sim_P23` makes **four sharp, quantitative, falsifiable experimental predictions** linking intracellular axon-initial-segment (AIS) condensate electrostatics (`CK2`, `PKA`, `PIP2`) directly to human $\text{Na}_V1.6$ `DIV S4` fast-inactivation gating and clinical anti-seizure drug pharmacology. Every protocol below includes explicit **confirmation thresholds** and **falsification criteria**.

---

## 2. Protocol 1 — Acute `CK2` Blockade (`CX-4945 / Silmitasertib`) Double-Dissociation Test

### Mechanistic Rationale
- In `Suite P23A`, `CK2 4pS` phosphorylation of the $\text{Na}_V1.6$ `II–III` loop deepens the physiological `AnkG` anionic AIS Donnan potential from **`−11.47 mV` to `−15.13 mV`** (`+10.7` percentage points wet mass).
- In `Suite P23B`, an intracellular anionic condensate battery pulls `WT DIV S4` inward by **`+3.40 Å` ($\mathrm{C_\zeta}$) / `+4.02 Å` ($\mathrm{C_\alpha}$, $p = 0.031^*$)** (dragging `R1626` `+4.43 Å` across `F1561`), whereas **`p.R1617Q` inverts this coupling (`−1.23 Å`, `2 × 2` interaction `+4.63 Å**` / `+5.02 Å**`, $p = 0.0036$)**.

### Experimental Design
1. **Preparation:** Acute coronal cortical slices (`300 μm`) from `WT` (`Scn8a^{+/+}`) and heterozygous `Scn8a^{R1617Q/+}` littermates (P21–P35), targeting Layer 4–5 pyramidal neurons (or HEK293T/ND7-23 cells co-expressing `Nav1.6 WT` vs. `p.R1617Q` + `AnkG-190` + `β1`).
2. **Treatment:** Pre-incubate slices/cells for `30–45 min` at `32 °C` in `10 μM CX-4945` (`Silmitasertib`, selective ATP-competitive `CK2` inhibitor, `0.1% DMSO`) vs. matched `0.1% DMSO` vehicle.
3. **Readouts:**
   - **Voltage-Clamp:** Steady-state fast inactivation $h_\infty(V)$ (`500 ms` conditioning steps from `−120` to `−20 mV`, `5 mV` increments, test pulse `−10 mV`) and ramp persistent current ($I_{\text{NaP}}$, `50 mV/s` ramp from `−80` to `0 mV`, `TTX`-subtracted).
   - **Current-Clamp (L4–5 Slices):** Depolarizing current ramp (`0 → 400 pA` over `1 s`): measure `RMP`, first-spike threshold, total ramp spikes, `Mean ISI`, and `dV/dt_max`.
4. **Quantitative Pass / Falsification Criteria:**
   - **Confirmed:** `CX-4945` shifts `WT` $V_{1/2,\text{inact}}$ **hyperpolarized by `3–7 mV`** (restoring outward `DIV S4` fast-inactivation bias as the `−15.1 mV` anionic battery relaxes toward `−11.5 mV`), while producing a **significantly smaller or opposite (`< 1.5 mV` or depolarizing) shift in `R1617Q`** (significant `Genotype × CX-4945` interaction $p < 0.05$).
   - **Falsified:** Identical-direction, equal-magnitude $V_{1/2,\text{inact}}$ shifts in `WT` and `R1617Q` ($\Delta\Delta V_{1/2} < 1.0\text{ mV}$).

---

## 3. Protocol 2 — `PKA` Activation (`Forskolin / IBMX`) `FGF14` AIS Dissociation Test

### Mechanistic Rationale
- In `Suite P23A`, `PKA 4pS` phosphorylation of the $\text{Na}_V1.6$ C-terminal tail decreases `FGF14` membrane-proximal partitioning **`20.9×`** (`Kp: 446.5× → 21.3×`, $\Delta\Delta G = +7.84\text{ kJ/mol}$) while shifting local Donnan voltage from `+6.66` to `+4.80 mV`.

### Experimental Design
1. **Treatment:** Bath application of `10 μM Forskolin + 100 μM IBMX` (`15 min`) vs. inactive analog `1,9-dideoxyforskolin` (`10 μM`) in `WT` and `Scn8a^{R1617Q/+}` Layer 4–5 slices (and parallel fixed-slice AIS immunofluorescence co-staining `AnkG`, `Nav1.6`, and `FGF14`).
2. **Readouts:** Proximal-to-distal AIS `FGF14 / Nav1.6` fluorescence intensity ratio (`0–35 μm` from soma) + ramp $I_{\text{NaP}}$ and peak $I_{\text{NaT}}$ amplitude.
3. **Quantitative Pass / Falsification Criteria:**
   - **Confirmed:** `Forskolin` measurably lowers proximal AIS `FGF14 / Nav1.6` co-localization while leaving `AnkG` anchoring intact, accompanied by enhanced $I_{\text{NaP}}$ fraction (prevented by `H-89` / `KT5720` PKA blockade).
   - **Falsified:** Zero change in AIS `FGF14` enrichment or `I_NaP` ratio after verified `pCREB / pSer` PKA activation.

---

## 4. Protocol 3 — Barrier-Free Neutral $I_{\text{NaP}}$ Rescue (`Relutrigine` & `Cenobamate`) vs. `DIV-VSD` Sulfonamide (`NBI-921352`) Head-to-Head in `R1617Q`

### Mechanistic Rationale
- In `Suite P23C`, all five neutral clinical ASMs permeate phosphorylated `Nav1.6_4pS + AnkG` AIS condensates barrier-free (`|ΔG| ≤ 0.23 kJ/mol < 0.09 RT`).
- However, `Suite P23B` reveals that `p.R1617Q` structurally retracts `DIV S4` `+2.26 Å**`, widens `1617–E1551` by `+2.60 Å`, and collapses `Q_ext` by `−1.12 e***`. Because **`NBI-921352` (`XEN901`)** directly coordinates `DIV S4` outer arginines, its affinity/efficacy is structurally exposed to `p.R1617Q`, whereas neutral pore-state persistent-$\mathrm{Na^+}$ blockers (**`Relutrigine / PRAX-562`**, **`Cenobamate`**, **`GS967`**) occlude the non-inactivating open pore independently of `Arg1617`.

### Experimental Design
1. **Concentration–Response Matrix in `Scn8a^{R1617Q/+}` Layer 4–5 Pyramidal Neurons:**
   - **Arm A (Neutral Pore $I_{\text{NaP}}$ Leads):** `Relutrigine` (`0.1, 0.3, 1.0, 3.0 μM`) and `Cenobamate` (`10, 30, 100 μM`).
   - **Arm B (Neutral `DIV-VSD` Comparator):** `NBI-921352` (`0.05, 0.2, 1.0, 3.0 μM`).
   - **Arm C (Cationic Inner-Leaflet Control):** `Lidocaine` (`30, 100 μM`, $+1e$, predicted to enrich `+23.8%` in the `3–9 nm` AIS brush and show `CX-4945` / `Forskolin` kinase-dependent potency drift).
2. **Primary Translational Endpoints:**
   - Collapse of `R1617Q` ramp spike count from baseline `~70` spikes (`~93 Hz`) toward `WT` firing (`< 25` spikes) while preserving first-spike `dV/dt_max > 70%` of baseline (`therapeutic window = IC50_peak / IC50_INaP`).
   - **Kinase-Invariant Potency Check:** Compare `IC50` before vs. after `10 μM CX-4945` (`CK2` inhibition): neutral `Relutrigine`/`Cenobamate` should exhibit **`< 1.2×` `IC50` drift** (Donnan-immune), whereas cationic `Lidocaine` exhibits a measurable shift in effective onset/potency as the `−15.1 mV` inner-leaflet potential relaxes.

---

## 5. Protocol 4 — $\text{PIP}_2$ Depletion (`Wortmannin` / `Dr-VSP`) AIS Triad & `AKAP5` Dissociation Assay

### Mechanistic Rationale
- `Suite P23A` (`P23A_09` vs. `P23A_11`) predicts that doubling inner-leaflet `PIP2` surface charge (`−0.20 → −0.40 e/nm²`) switches `Nav1.6_4pS + AnkG + AKAP5` triad assembly by **`1,267×`** (`Kp: 1.90× → 2,410×`, `f_wet: 37.7% → 84.3%`).

### Experimental Design
1. Acute `PIP2` depletion via `10 μM Wortmannin` (PI4K inhibition) or optogenetic/voltage-activated `Dr-VSP` in primary cortical neurons (`DIV 14–18`), quantifying live `AKAP5-mScarlet` and `AnkG-GFP` FRAP recovery & proximal AIS enrichment (`0–30 μm`).
2. **Confirmation Criterion:** Rapid (`< 5 min`) loss of `AKAP5` AIS puncta intensity (`> 40%` reduction) and accelerated FRAP mobility prior to slower cytoskeletal `AnkG` disassembly.
