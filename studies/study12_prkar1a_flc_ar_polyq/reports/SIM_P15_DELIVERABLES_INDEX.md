# Sim_P15 Complete Analysis & Figures Index

**Campaign:** `Sim_P15_PRKAR1A_PKA_and_AR_PolyQ_Clinical_Atlas` (36 / 36 GPU Jobs Completed, 0 Failures)  
**Analysis Mode:** 100% CPU-Only (0% GPU usage; preserves `Rig3`, `Patel_Lab_AA`, and `Patel_Lab_AI` for `Sim_P18`)  
**Physical Calibration:** All 24 CALVADOS-2 CG jobs verified at exact `λ_D = 0.7785 nm` (`150 mM`, `310.15 K`); all 12 explicit-water Amber14/TIP3P-FB MD trajectories (`n = 3 × 15 ns = 180 ns`) verified with chain-aware PBC unwrapping.

## Directory Structure

### `01_Executive_Report/`
- `SIM_P15_EXECUTIVE_ANALYSIS_REPORT.md` — Complete publication-grade executive synthesis, statistical tables, physical calibration audit, dual-pole cAMP synthesis, and falsifiable wet-lab predictions.
- `SIM_P15_PRKAR1A_AR_PolyQ_Executive_Deck.pptx` — 10-slide widescreen (16:9) executive PowerPoint deck embedding all 6 350-DPI figures, KPI cards, statistical comparison tables, and translational roadmap.

### `02_Publication_Figures_350DPI/`
All 6 multi-panel figures provided in **350-DPI PNG** and **vector PDF**:
1. `Fig1_PRKAR1A_FLC_Carney_Condensate_Dissolution_and_DualPole_cAMP.png/.pdf` — PRKAR1A/PKA RIα slab profiles, bidirectional FLC/Carney dissolution (`Kp 3.11 → 1.66` slab; `1.92 → 1.40` disp), dual-pole cAMP nanodomain architecture (`Sim_P15` RIα vs `Sim_P6Bv2` PDE4D5 at `λ_D = 0.7785 nm`), and equilibration kinetics.
2. `Fig2_AR_NTD_PolyQ_Ancestry_SBMA_Ladder_and_Aro2A_KillSwitch.png/.pdf` — Monotonic human ancestry & SBMA AR NTD PolyQ ladder (`19Q AFR → 24Q EAS → 46Q SBMA`, `c_dil` slope `−0.186 mg/mL/Q`, `p = 0.022`), cooperative aromatic sticker kill-switch (`AR_46Q_Aro2A`, `p = 0.0032`, `g = −1.49`), and `AR_24Q + MED1_IDR` co-condensation.
3. `Fig3_4MX3_PRKAR1A_Carney_R335C_ExplicitWater_MD_n3.png/.pdf` — Explicit-water MD (`n = 3 × 15 ns`) of `4MX3` WT vs Carney Complex `p.Arg335Cys (ARG-333-CYS)`: domain-specific CNB-B local destabilization (`+27.6%`, `p_rep = 0.0108`, `g = +2.94`), `Arg333` hotspot (`+48.2%`, `p_rep = 0.0235`), per-residue ΔRMSF, and 100% replicate separation.
4. `Fig4_4WB5_WT_vs_4WB7_DNAJB1_PRKACA_FLC_ExplicitWater_MD_n3.png/.pdf` — Explicit-water MD (`n = 3 × 15 ns`) of `4WB5` WT vs `4WB7` `DNAJB1-PRKACA` FLC oncofusion: 2.59× N-terminal J-domain hyper-mobility (`p_rep = 7.0×10⁻⁵`, `g = +11.11`) and `+16.3%` `Rg` expansion over a 100% intact 336-residue kinase core (`+0.44%`, `p_rep = 0.960`).
5. `Fig5_P15C_Hormone_and_cAMP_Condensate_Pharmacology.png/.pdf` — Spatial drug profiles in `AR_24Q + MED1` (`Enzalutamide`, `EPI-001`, `Tamoxifen`) and `PRKAR1A RIα` (`Rp-cAMPS`, `Zatolmilast`, `H-89`), dual Box vs Scaffold-Masked `Kp`, and audit disentanglement of `r(Drug, Scaffold)` vs `r(Scaffold, Partner)`.
6. `Fig6_CrossAtlas_Donnan_DrugGrammar_and_Clinical_Condensate_Genetics_Synthesis.png/.pdf` — 5-campaign 30-drug cross-atlas Donnan selectivity map (`P10_v2`–`P15`), Tier-1 clinical condensate genetics blindspots, bidirectional convergence parity audit (`11/11` pairs converged), and translational scorecard.

### `03_Master_Tables_and_Statistics/`
- `MASTER_SIM_P15_36JOBS_ALL_METRICS.csv` — Unified 36-job campaign audit (45 columns).
- `Table1_Master_CG_Condensate_and_DrugPart_Summary.csv` — All 24 CG jobs with box & scaffold-masked metrics and full pairwise `r_coloc`.
- `Table2_P15A_Slab_vs_Dispersed_Convergence.csv` — Bidirectional slab vs dispersed convergence matrix (`11/11` pairs converged, max `|ΔΔG| = 0.319 kcal/mol`).
- `Table3_CG_Hypothesis_Tests_and_EffectSizes.csv` — Block-level Welch's t-tests, Mann-Whitney U, and Hedges' `g` across 23 key CG contrasts.
- `Table4_P15C_Condensate_Pharmacology_Summary.csv` — Complete drug-partitioning thermodynamics & scaffold-partner remodeling metrics.
- `Table5_DualPole_cAMP_RIa_vs_PDE4D_Comparison.csv` & `Table5B_CrossAtlas_DrugCharge_Partitioning_P10_to_P15.csv` — Dual-pole cAMP comparison and 30-drug 5-campaign cross-atlas table.
- `Table6_P15B_ExplicitWater_MD_AllReplicates.csv` & `Table7_P15B_ExplicitWater_MD_Statistical_Summary.csv` — All 12 replicates and 32 replicate-level (`n = 3`) + block-level (`n = 15`) statistical tests for `4MX3` and `4WB5/4WB7`.
- `TableS1..TableS5` — Sequence/probe biophysics, all-species interface/tanh fits, per-residue `4MX3` & `4WB5/4WB7` RMSF tables, and clinical Tier-1 genetics alignment.

### `04_Analysis_Scripts_CPU_Only/`
- `01_analyze_p15_cg_condensates.py`
- `02_analyze_p15b_allatom_md.py`
- `03_build_master_summary_tables.py`
- `04_generate_publication_figures_350dpi.py`
- `05_build_executive_powerpoint.py`
