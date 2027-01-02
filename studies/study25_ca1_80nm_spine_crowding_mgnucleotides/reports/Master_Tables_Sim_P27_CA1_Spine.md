# Master Statistical & Thermodynamic Tables — `Sim_P27` (`CA1 80 nm Spine Phase 1`)

All CSV tables and the `Sim_P28` parameter handoff JSON in `Z:\Matt\Sim_P27_CA1_Spine_Crowding_Analysis\tables\` were computed strictly on CPU (`CUDA_VISIBLE_DEVICES=""`) directly from the raw `species_z_profiles.npz`, `particles.json`, `ca_trajectory.npz`, and `solvated.pdb` outputs of all `36 / 36` completed GPU jobs (`0` errors).

---

## Table 1. Master CSV & JSON Inventory

| File Name | Rows | Scope & Description |
| :--- | :---: | :--- |
| `Table_P27_CG_30Jobs_JobLevel_Audit.csv` | `30` | Job-level exact $\lambda_D$, box $L_z$, core/rim/dilute macromolecular crowding (`mg/mL`), core/rim/dilute $V_{\text{Donnan}}$ (`± 5-block SEM`), and chelated vs. total `[GTP]/[GDP]` selectivity ($\Gamma_{\text{Mg}}$, $\Gamma_{\text{tot}}$) across `P27A` (`12`) + `P27B` (`18`) |
| `Table_P27A_Additive_Spine_Ladder_Species_Audit.csv` | `175` | Per-species unclipped $K_{p,\text{exact}}$, $0.02$-clipped $K_p$, `Rim/Core` enrichment ratio, $f_{\text{core40}} \pm \text{SEM}$, $\Delta G_{\text{transfer}}$, and scaffold $r_{\text{coloc}}$ across all `12` `Suite P27A` ladder jobs |
| `Table_P27A_Additive_Ladder_Pivot_Matrix.csv` | `20` | Side-by-side `20`-species × `12`-job pivot matrix of $K_{p,\text{exact}}$, $f_{\text{core40}}$, and `Rim/Core` ratios from `Ladder 0` (`8` proteins) to `Ladder 3` (`18` proteins) |
| `Table_P27B_MgNucleotide_3Env_Species_Audit.csv` | `264` | Full macromolecule + `7`-probe (`Mg·GTP²⁻`, `GTP⁴⁻`, `Mg·GDP¹⁻`, `GDP³⁻`, `GMP²⁻`, `cAMP¹⁻`, `Mg²⁺`) unclipped $K_{p,\text{exact}} \pm \text{jackknife SEM}$, Boltzmann Donnan theoretical $K_{p,\text{Donnan}}$, and non-Donnan $\Delta\Delta G$ across `18` `Suite P27B` jobs |
| `Table_P27B_Pooled_Environment_and_Gradient_Stats.csv` | `12` | Replicate- and block-pooled (`5–15` blocks) $K_p \pm \text{SEM}$, $\Gamma_{\text{Mg}}$, $\Gamma_{\text{tot}}$, paired block $t$-test $p$-values, and trajectory Welch $p$-values across `3 Modules × 4 Environments` |
| `Table_P27_Slab_vs_Disp_Convergence_Audit.csv` | `7` | Bidirectional `slab` vs. `disp` equilibrium convergence audit across all `7` paired ensembles (`MAD f_core40 = 0.0342–0.0475` for nucleotide/`Mg²⁺` probes) |
| `Table_P27C_3LL8_PP2B_AKAP79_6Jobs_Audit.csv` | `6` | Per-replicate (`~97.5k` atoms, `15 ns`) Voronoi-unwrapped `PP2B` core RMSD, `AKAP79` groove `L-RMSD`, intrinsic peptide RMSD, corrected `Chain E` groove RMSF, $\beta$14 strand angle, and `P337/I340/T343` pocket distances |
| `Table_P27C_3LL8_WT_vs_AxxAxA_TwoSample_Stats.csv` | `22` | Two-sample Welch $t$-test, exact Mann–Whitney $U$, and Hedges' $g$ across `22` structural observables (`n = 3` `WT EPIAIIITDTE` vs. `n = 3` `AxxAxA EAIAIIADTE`) |
| `Table_P27C_3LL8_AKAP79_PerResidue_Stats.csv` | `11` | Per-residue (`E336–E346`) groove-frame RMSF and minimum pocket distance $d_{\min}$ statistics (`WT` vs. `AxxAxA`) |
| `Sim_P27_to_Sim_P28_CA1_80nm_Spine_Parameter_Handoff.json` | JSON | Machine-readable parameter handoff into `Sim_P28` (`Suite P28C` closed-loop `80 nm` spine reaction–diffusion engine) |

---

## Table 2. Pooled `Suite P27B` Nucleotide Partitioning & `[GTP]/[GDP]` Selectivity Summary

| Module | Environment | $n_{\text{traj}}$ (`Blocks`) | $C_{\text{prot,core}}$ (`mg/mL`) | $D_{\text{eff}}/D_0$ | $V_D$ (`mV`) | $K_p(\text{Mg}\cdot\text{GTP}^{2-})$ | $K_p(\text{Mg}\cdot\text{GDP}^{1-})$ | $K_p(\text{cAMP}^{1-})$ | $K_p(\text{Mg}^{2+})$ | $\Gamma_{\text{Mg}}$ (`Shift`) | $\Gamma_{\text{tot}}$ (`Shift`, $p_{\text{blk}}$) |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **PSD Core** | Resting (`1 mM Mg²⁺`) | `3` (`15`) | `89.7` | `0.75` | `-1.88` | `0.864 ± 0.045` | `1.107 ± 0.090` | `0.931` | `1.025` | `0.780 ± 0.068` (`-21.9%`*) | **`0.775 ± 0.058` (`-22.4%`, $p=0.0040^{**}$)** |
| **PSD Core** | LTP Burst (`1 mM Mg²⁺`) | `1` (`5`) | `94.7` | `0.73` | `-1.76` | `0.877 ± 0.102` | `0.866 ± 0.215` | `0.897` | `0.889` | `1.013 ± 0.176` (`+1.3%`) | `0.876 ± 0.056` (`-12.4%`, $p=0.114$) |
| **PSD Core** | Seizure (`42 °C, 3 mM Mg²⁺`) | `1` (`5`) | `72.7` | `0.79` | `-1.82` | `0.746 ± 0.087` | `1.064 ± 0.153` | `1.126` | `1.055` | `0.701 ± 0.095` (`-29.9%`) | **`0.681 ± 0.086` (`-31.9%`, $p=0.0367^*$)** |
| **PSD Core** | Low-Mg (`0.2 mM`) | `1` (`5`) | `83.9` | `0.76` | `-2.10` | `0.861 ± 0.138` | `0.982 ± 0.272` | `1.113` | `1.054` | `0.876 ± 0.346` (`-12.3%`) | `0.818 ± 0.200` (`-18.2%`, $p=0.427$) |
| **AKAP5 Rim** | Resting (`1 mM Mg²⁺`) | `3` (`15`) | `88.7` | `0.75` | `-2.91` | `0.846 ± 0.049` | `0.880 ± 0.087` | `0.913` | `1.393` | `0.961 ± 0.089` (`-3.9%`) | `0.871 ± 0.089` (`-12.9%`, $p=0.269$) |
| **AKAP5 Rim** | **LTP Burst (`1 mM Mg²⁺`)** | `1` (`5`) | `63.8` | `0.82` | `-2.73` | **`0.969 ± 0.112`** | **`0.714 ± 0.079`** | **`1.322`** | `0.934` | **`1.356 ± 0.303` (`+35.6%`)** | **`1.407 ± 0.250` (`+40.7%`, $p=0.118$)** |
| **AKAP5 Rim** | Seizure (`42 °C, 3 mM Mg²⁺`) | `1` (`5`) | `89.8` | `0.75` | `-2.59` | `0.963 ± 0.078` | `0.850 ± 0.131` | `0.763` | `0.980` | `1.133 ± 0.192` (`+13.3%`) | `0.986 ± 0.183` (`-1.4%`, $p=0.902$) |
| **AKAP5 Rim** | Low-Mg (`0.2 mM`) | `1` (`5`) | `87.3` | `0.76` | `-2.69` | `1.151 ± 0.185` | `1.021 ± 0.464` | `0.932` | `1.227` | `1.127 ± 0.687` (`+12.7%`) | `1.081 ± 0.433` (`+8.1%`, $p=0.766$) |
| **Coupled Spine** | Resting (`1 mM Mg²⁺`) | `2` (`10`) | `80.1` | `0.79` | `-3.17` | `1.134 ± 0.067` | `0.955 ± 0.059` | `0.978` | `1.025` | `1.187 ± 0.091` (`+18.7%`) | `1.256 ± 0.132` (`+25.6%`, $p=0.060$) |
| **Coupled Spine** | LTP Burst (`1 mM Mg²⁺`) | `1` (`5`) | `94.2` | `0.74` | `-3.36` | `1.040 ± 0.043` | `1.087 ± 0.109` | `0.853` | `1.087` | `0.957 ± 0.103` (`-4.3%`) | `1.011 ± 0.129` (`+1.1%`, $p=0.903$) |
| **Coupled Spine** | Seizure (`42 °C, 3 mM Mg²⁺`) | `2` (`10`) | `75.6` | `0.78` | `-2.70` | `1.124 ± 0.074` | `1.226 ± 0.032` | `1.073` | `1.056` | `0.917 ± 0.066` (`-8.3%`) | `0.911 ± 0.068` (`-8.9%`, $p=0.250$) |
| **Coupled Spine** | Low-Mg (`0.2 mM`) | `1` (`5`) | `104.3` | `0.71` | `-3.77` | `1.082 ± 0.074` | `0.732 ± 0.099` | `0.910` | `0.960` | `1.478 ± 0.126` (`+47.8%`*) | `1.079 ± 0.131` (`+7.9%`, $p=0.573$) |
