# Sim_P14 Complete Analysis & Figures Index

**Campaign:** `Sim_P14_NPM1c_AML_CBody_and_Oncology_DrugSponge` (36 / 36 GPU Jobs Completed, 0 Failures)
**Analysis Mode:** 100% CPU-Only (0% GPU usage; preserves RIG3, Patel_Lab_AA, Patel_Lab_AI for Sim_P15)

## Directory Structure

### `01_Executive_Report/`
- `SIM_P14_EXECUTIVE_ANALYSIS_REPORT.md` — Complete publication-grade executive synthesis, statistical tables, physical calibration audit, and falsifiable wet-lab predictions.
- `SIM_P14_NPM1c_AML_Executive_Deck.pptx` — 10-slide widescreen (16:9) executive PowerPoint deck embedding all 6 350-DPI figures, headline KPI cards, and translational decision roadmap.

### `02_Publication_Figures_350DPI/`
All 6 multi-panel figures provided in **350-DPI PNG** and **vector PDF**:
1. `Fig1_NPM1c_W288fs_CBody_Ignition_and_AcidicNull_Inversion.png/.pdf` — Sequence charge profile, 4-state z-density profiles (WT, W288fs, AcidicNull eviction, NES4A retention), `log10(Kp)` comparison, and `r_coloc` vs `f_core40` phase-space inversion.
2. `Fig2_Multiphase_Client_Sorting_NUP98FG_Menin_and_Convergence.png/.pdf` — 3-component `NUP98-FG` core-shell immiscibility, `Menin-IDR` core exclusion, equilibration kinetics (`0–3M` steps), and transfer free energy `ΔG` + Debye audit.
3. `Fig3_2VXD_NPM1_3HB_W288C_W290A_HydrophobicCore_Collapse.png/.pdf` — Explicit-water MD (`n = 3 × 15 ns`) Latch L2 collapse, `d(H2–H3)` inter-helix contraction (`p = 0.0048`), per-residue RMSF/ΔRMSF, and 2D conformational shift.
4. `Fig4_4GQ6_Menin_MLL1_Revumenib_Resistance_Dynamics.png/.pdf` — Explicit-water MD (`n = 2 × 15 ns`) of clinical `M327I` and `G331R` resistance mutants: Latch L2 tightening, loop width constriction (`p = 0.014 / 0.044`), pocket ΔRMSF, and divergent escape basins.
5. `Fig5_P14C_Oncology_DrugSponge_and_IMAT_MOD1_Escape.png/.pdf` — Spatial drug profiles (`Imatinib +2` vs `IMAT_MOD1 0`, `Venetoclax +1`, `Revumenib +1`), dual Box vs Scaffold-Masked `Kp`, `r(Drug, NPM1c)` vs `ΔG_scaf` inversion trajectory, and `f_core40` block audit.
6. `Fig6_CrossAtlas_DrugCharge_Grammar_NLRP3_cGAS_NPM1c_and_Clinical_Translation.png/.pdf` — Cross-condensate Donnan selectivity atlas (`Sim_P10_v2` NLRP3 vs `Sim_P12` cGAS-dsDNA vs `Sim_P13` Tau/TDP-43 vs `Sim_P14` NPM1c+), `Cromolyn (-2)` polarity sensor, 60-FDA-drug clinical atlas, and multi-scale mechanistic synthesis.

### `03_Master_Tables_and_Statistics/`
- `MASTER_SIM_P14_36JOBS_ALL_METRICS.csv` — Unified 36-job campaign audit merging runner metrics, Debye verification, scaffold-masked drug `Kp`, and structural MD observables.
- `Table1_Master_CG_Condensate_and_DrugSponge_Summary.csv` — All 24 CG jobs with full pairwise `r_coloc` (including `r(focal, scaffold)` and `r(focal, KMT2A)`).
- `Table2_P14A_Slab_vs_Dispersed_Convergence.csv` — Paired slab vs dispersed convergence matrix for all 9 P14A conditions.
- `Table3_CG_Hypothesis_Tests_and_EffectSizes.csv` — Block-level Welch's t-tests, Mann-Whitney U, and Hedges' g across 18 key CG contrasts.
- `Table4_P14C_Oncology_DrugSponge_and_IMAT_MOD1_Escape.csv` & `Table4B_P14C_ScaffoldMasked_Escape_Tests.csv` — Complete drug-sponge thermodynamics & statistical escape tests.
- `Table5_CrossAtlas_DrugCharge_Partitioning_P10_P12_P13_P14.csv` — Cross-atlas drug-charge comparison (24 drug-condensate simulations across 4 campaigns).
- `Table6_P14B_ExplicitWater_MD_AllReplicates.csv` & `Table7_P14B_ExplicitWater_MD_Statistical_Summary.csv` — Replicate-level & pooled-block MD statistics for 2VXD and 4GQ6.
- `TableS1..TableS5` — Sequence/probe biophysics, all-species interface/tanh fits, per-residue 2VXD & 4GQ6 RMSF profiles, and clinical FDA oncology alignment.

### `04_Analysis_Scripts_CPU_Only/`
- `01_analyze_p14_cg_condensates.py`
- `02_analyze_p14b_allatom_md.py`
- `03_build_master_summary_tables.py`
- `04_generate_publication_figures_350dpi.py`
- `05_build_executive_powerpoint.py`
