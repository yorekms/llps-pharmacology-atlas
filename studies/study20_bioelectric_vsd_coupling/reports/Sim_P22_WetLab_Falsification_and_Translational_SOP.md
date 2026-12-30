# Sim_P22 Wet-Lab Falsification & Translational Electrophysiology SOP (`Study 20`)

## 1. Objective
Experimentally test—and attempt to falsify—the atomistic predictions of `Sim_P22` (`12 × 25 ns` explicit-water `POPC` + unrestrained `4G7V` `Ci-VSP` `S1–S4` VSD PME MD and `12 × 30 ns` exact-$\lambda_D$ channel-IDR CG):
1. **Null Steric Falsifier (`Q = 0`):** Membrane recruitment of an uncharged isosteric condensate (`FKBP-QN40`, `Q = 0`) onto the intracellular face of `Ci-VSP` (`4G7V`) or `Nav1.6` (`SCN8A`) produces **$< 1.5\text{ mV}$** shift in gating-charge $Q\text{–}V$ or activation $G\text{–}V$ $V_{1/2}$.
2. **Bipolar Donnan VSD Shift (`−40e` vs. `+40e`):** Acute chemically induced dimerization (`FRB-CAAX` + `100 nM` rapamycin) of anionic `FKBP-DE40` (`−40e`) vs. cationic `FKBP-KR40` (`+40e`) in excised inside-out patches (`100 mM KCl`, pH `7.4`, `37 °C`) shifts `Ci-VSP` / `ArcLight` and `Nav1.6` $V_{1/2}$ in opposite directions (`+14 to +21 mV` vs. `−12 to −17 mV`; total bipolar span `26–38 mV` at $\alpha \approx 0.45\text{–}0.55$).
3. **Debye Ionic-Strength Scaling & Kinase Shunt:** Diluting bath `[KCl]` from `150 mM → 100 mM → 60 mM` (at osmolarity balanced with neutral mannitol) amplifies the `V1/2` shift **`1.8–2.2×`** (`CFTR 9pS` / `Nav1.6+AKAP5`), while PKA catalytic subunit + MgATP (`Nav1.6 4×pS` or `HCN2 6×pS`) shunts the cationic Donnan offset by **`55–94%`** without detaching the membrane-wetted protein layer (`TIRF` fluorescence invariant!).

## 2. Experimental Assay Matrix

| Assay Arm | Construct (`HEK293T` Inside-Out Macro-Patch + `TIRF`) | Bath `[KCl]` | Predicted $\Delta V_{\text{Donnan,intra}}$ | Predicted $\Delta V_{1/2}$ ($\alpha = 0.5$) | Falsification Threshold |
| :--- | :--- | :---: | :---: | :---: | :--- |
| **Arm 1 (Steric Null)** | `ArcLight (Ci-VSP 4G7V S1–S4)` + `FRB-CAAX` + `FKBP-QN40 (Q=0)` | `100 mM` | `−0.9 ± 0.8 mV` *(NS)* | **`0.0 ± 1.0 mV`** | Rejected if $|\Delta V_{1/2}| > 3\text{ mV}$ |
| **Arm 2 (Anionic Battery)** | `ArcLight / Nav1.6` + `FRB-CAAX` + `FKBP-DE40 (−40e)` | `100 mM` | `−40.8 mV` vs `Q=0` | **`+16 to +21 mV`** | Rejected if $\Delta V_{1/2} \le +4\text{ mV}$ |
| **Arm 3 (Cationic Battery)** | `ArcLight / Nav1.6` + `FRB-CAAX` + `FKBP-KR40 (+40e)` | `100 mM` | `+31.6 mV` vs `Q=0` | **`−12 to −16 mV`** | Rejected if $\Delta V_{1/2} \ge -3\text{ mV}$ |
| **Arm 4 (Debye Scaling)** | Arm 2 or `CFTR 9pS` / `Nav1.6+AKAP5` | `150 → 60 mM` | `2.16×` to `3.57×` gain | **`~2.0×` larger $|\Delta V_{1/2}|$** | Rejected if salt-invariant |
| **Arm 5 (Isostructural PKA Shunt)** | `HCN2 WT` or `Nav1.6 WT + AKAP5 + PIP2` + `PKA-Cα / ATP` | `100 mM` | `−94.1%` / `−54.5%` collapse | **Reverts $V_{1/2}$ by `5–11 mV` at constant TIRF intensity** | Rejected if TIRF mass drops $>25\%$ |

## 3. Translational Pharmacology Guidance
- **Avoid high-$\text{p}K_a$ cationic channel blockers** (`pKa > 8.2`) when targeting hyperexcitable states governed by kinase-modulated channel condensates: PKA bursts (`Nav1.6 4×pS`, `HCN2 6×pS`, `CFTR 9×pS`) abruptly invert or discharge perimembrane Donnan voltage (`−5 to −22 mV`), creating local drug-concentration surges on top of acidic vesicle trapping.
- **Prioritize neutral (`Q = 0`) VSD/pore modulators** (`Suzetrigine / VX-548`, `Cenobamate`, `Carbamazepine`, `Ivacaftor`) or **moderated Goldilocks `pKa 6.4–6.7` leads**, which maintain uniform access across `−31 mV` to `+42 mV` inner-leaflet double layers with `0%` lysosomal depot hysteresis.
