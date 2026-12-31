# Pragmatic LLPS & IDR Pharmacology Atlas

**Open Multiscale Computational Biophysics, Condensate Drug Partitioning & Phase-Steering Research Hub**  
*Matthew S. Yorek, M.S.* · Companion Repository to [condensate-pharmacology](https://yorekms.github.io/condensate-pharmacology/) (PDE4 Signalosome, TLR4 Myddosome, TRPM8 Oscillator & Paper 1/2 Preprints)

[![GitHub Pages](https://img.shields.io/badge/GitHub%20Pages-Live%20Interactive%20Hub-38bdf8?style=flat-square)](https://yorekms.github.io/llps-pharmacology-atlas/)
[![Studies](https://img.shields.io/badge/Completed%20Studies-21%20Studies%20(Studies%201--21)-10b981?style=flat-square)](#all-21-completed-multiscale-studies)
[![Multiscale MD](https://img.shields.io/badge/Explicit%20OpenMM%20MD-16.05%20%CE%BCs%20(524%20CALVADOS--2%20%2B%20299%20All--Atom)-a78bfa?style=flat-square)](#all-21-completed-multiscale-studies)
[![3D & Docking](https://img.shields.io/badge/3D%20Docking%20%26%20Structures-5%2C662%20Vina%20Runs%20%7C%2066%20WebGL%20PDBs-f59e0b?style=flat-square)](#interactive-educational-tools-zero-install-web-apps)
[![SHA-256](https://img.shields.io/badge/Integrity-749%20SHA--256%20Verified%20Files-2dd4bf?style=flat-square)](MANIFEST_SHA256.json)

---

## Interactive Educational Tools (Zero-Install Web Apps)

Live on GitHub Pages at **[https://yorekms.github.io/llps-pharmacology-atlas/](https://yorekms.github.io/llps-pharmacology-atlas/)**:

| Page | Direct File | What's Inside |
|---|---|---|
| **Main Atlas Hub** | [`index.html`](index.html) | Plain-English visual explainers (60-second intuitions), live KPI strip, clickable cards for **all 21 completed studies (`Study 1 (Wave 1)` – `Study 21`)** + Capstone Universal Laws |
| **Simulators & 1080p MD Cinema** | [`simulations.html`](simulations.html) | **26 interactive multiphysics cockpits & 3D/4D trajectory studios** (22 hosted apps + 4 connected flagships) and **24 inline 1080p H.264 MD movies** across 5 thematic suites |
| **SCN8A 35-Drug Precision Atlas** | [`scn8a-atlas.html`](scn8a-atlas.html) | Dedicated `SCN8A` (`Nav1.6`) channelopathy portal uniting 620 ns explicit-membrane MD (WT + 9 patient mutants), 3,367 Vina dockings across 35 drugs (ROC-AUC 1.000), and 4 live MD movies |
| **Phase-Steering Cockpit** | [`cockpit.html`](cockpit.html) | Animated HTML5 cellular particle simulator + 6 real-physics sliders + Parent vs. Redesign flip across **22 sequentially ordered presets covering all 21 studies (`Study 1` – `Study 21`)** + 4 Phone-Calculator Worked Proofs |
| **3D Molecular Studio** | [`viewer3d.html`](viewer3d.html) | Unified 3Dmol.js WebGL studio across **all 66 crystal-aligned & cryo-EM multi-ligand PDB complexes** (`Studies 1–21`) with per-ligand toggles & pocket surface rendering |
| **300–350 DPI Figures Gallery** | [`gallery.html`](gallery.html) | Searchable gallery of **all 150 publication 300–350 DPI plates** across Studies 1–21 + Capstone with click-to-pan & wheel-zoom lightbox |
| **Data & Chart Explorer** | [`data-explorer.html`](data-explorer.html) | Interactive Plotly explorers (1,097 All-FDA IV drugs, 110-slab Donnan ladder, 6/6 baseline waves vs. `cLogP`) + searchable CSV export |

---

## All 21 Completed Multiscale Studies

| Study | Clinical & Biophysical World | Patient / Scientific Scale | Walkthrough & Open Data | Headline Discovery |
|---|---|---|---|---|
| **Study 1 (Wave 1)** | **Synaptic & Neuropsychiatry** (`SYN1`, `DLG4`, `SYNGAP1`, `GPHN`, `DRD1/5`) | 300M+ psychotropic + 300M+ surgeries/yr | [`studies/wave01_synaptic_neuropsych/`](studies/wave01_synaptic_neuropsych/) | 63 slabs (`693 ns`, `n=3`), `14.96 mV` synapse dipole, SSRI `21.5 → 7.5 d` lag cut, `(4S)-Haloperidol_33diF_Pip`, Mailman D1R `Tavapadon` `16.7×` SV escape |
| **Study 2 (Wave 2)** | **Cardiovascular & Statins** (`AKAP5`, `PDE4D`, `CACNA1C`, `RYR2`, `HMGCR`) | 500M+ CV/lipid patients | [`studies/wave02_cardiovascular_statins/`](studies/wave02_cardiovascular_statins/) | `ρ = 0.713` vs `cLogP` NS (`0.070`), `14.2/22.0 mV` dyad dipole, `61.3×` statin muscle sink, Mouse `AKAP150` `13.3×` collapse, `260` Vina runs |
| **Study 3 (Wave 3)** | **ER+ Breast & Prostate Oncology** (`MED1–ERα`, `CDK4/6`, `AR PolyQ / AR-V7`) | ~3.8M new cases/yr (>15M+ prevalent) | [`studies/wave03_nuclear_receptor_oncology/`](studies/wave03_nuclear_receptor_oncology/) | `19.7/26.3 mV` dipole, `Abemaciclib_33diF_Pip` `69×` selectivity, `ESR1 +4pS` `125×` MED1 lock, `19Q` AFR `17.3×` surge, Mouse `Ar` PolyQ loss, `555` Vina runs |
| **Study 4 (Wave 4)** | **Oncology TKIs & pH-Gated Kinases** (`DYRK1A 13-His`, `CLK1/2`, `SRPK1/2`, `EGFR`, `ABL1`) | Millions (NSCLC, CML, RCC, Down/AD) | [`studies/wave04_tki_cmgc_kinases/`](studies/wave04_tki_cmgc_kinases/) | `29.9×` `Gefitinib`/`Erlotinib`, `DYRK1A` `+8.8 mV` flip & `175.6×` `SRPK1` capture, **0/6 kinase pKa cliffs** (`Imatinib_M7_CyclicUrea` & `Cirtuvivint_33diF` beat parents!), `575` Vina runs |
| **Study 5 (Wave 5)** | **Cardiac Arrhythmia, Epilepsy & CFTR** (`SCN5A`, `hERG`, `HCN4`, `SCN2A/8A`, `CFTR`) | 60M+ arrhythmia + 50M epilepsy + 105K CF | [`studies/wave05_channelome_arrhythmia/`](studies/wave05_channelome_arrhythmia/) | `21.5×` `Amlodipine`/`Nifedipine`, `Amiodarone` `201×` lung-trap cut (`t50 15.4→0.5 d`), `SCN2A` `−10.8 mV` AIS flip, `HCN4` `109×` acidosis surge, `SCN5A H558R` = Mouse `Scn5a` |
| **Study 6 (Wave 6)** | **Airway, Mast-Cell & Autoimmune** (`SRRM2`, `NPM1`, `LAT`, `LCP2`, `NR3C1`, `MAVS`) | 100M+ asthma, RA, SLE, psoriasis | [`studies/wave06_airway_autoimmune/`](studies/wave06_airway_autoimmune/) | `7,000×` `HCQ`/`Indomethacin`, `(S)-HCQ_M7_3F_Morph3One` `11,376×` retinal-trap cut beating HCQ on TLR7/8/cGAS, `MTX-Glu5` `62%` `SRRM2` speckle lock, `n=3` Mouse `Mavs` polarity flip (`p=0.00033`) |
| **Study 7** | **SCN8A (`Nav1.6`) Epilepsy & 35-Drug Precision Rescue** (`7W9K` / `Q9UQD0`) | Developmental & epileptic encephalopathy | [`studies/study07_scn8a_nav16_channelopathy/`](studies/study07_scn8a_nav16_channelopathy/) | `620 ns` (`724k` atoms, `n=3`) all-atom MD across WT + 9 mutants, `3,367` Vina dockings (`ROC-AUC 1.000`), live `−300 mV` Holo-MD proving `Carbamazepine` corks `N1768D` & `Relutrigine` contracts `N1877S` |
| **Study 8** | **Innate Immunity & NLRP3 Inflammasome** (`FISNA-IDR`, `ASC`, `NEK7`, `7ALV`) | 150M+ gout, atherosclerosis, AD, CAPS | [`studies/study08_nlrp3_inflammasome/`](studies/study08_nlrp3_inflammasome/) | `1,065 ns` (`43` runs): `60 mM K+` ignites `>500×` autonomous `FISNA-IDR` condensation (`1.7%` hysteresis), CAPS `R262W` `p=0.0095`, PKA `S295E` `−1.06 Å` lock, `Cromolyn`/`Atorvastatin`/`MCC950` `162–484×` fluidization |
| **Study 9** | **Cytosolic DNA Sensing & SAVI Autoimmunity** (`cGAS+dsDNA`, `6CT9`, `4KSY STING`) | 5M+ SLE, SAVI, Aicardi-Goutières | [`studies/study09_cgas_sting_savi/`](studies/study09_cgas_sting_savi/) | `900 ns` (`36` runs): zero-hysteresis `≥50 bp` DNA valency switch at fixed `−1,200e`, orthogonal SAVI `N154S` (`30×` lid lock) vs `V155M` (`+23%` helix), `18.0 mV` (`8.49×`) `HCQ`/`Cromolyn` inversion vs NLRP3 |
| **Study 10** | **Neurodegeneration: Tau & TDP-43 Aging** (`Tau K18`, `TDP-43`, `5O3L`, `7PY2`) | 55M+ Alzheimer's, FTLD & ALS | [`studies/study10_tau_tdp43_aging/`](studies/study10_tau_tdp43_aging/) | `900 ns` (`36` runs): CK1 `pS409/pS410` `−58.3%` liquid brake on ALS `A315T/Q331K`, `I308P` unzips `5O3L` Tau PHF6 (`p=0.00122`), `7PY2` `2.81 Å` `Thr315` zipper, `Methylene Blue` (`−14.5%`) vs `Atorvastatin` (`+31.3%`) |
| **Study 11** | **AML Oncology: NPM1c+ C-Bodies & Menin** (`NPM1c+ W288fs`, `NUP98`, `4GQ6`, `7UJ4`) | ~35% of adult Acute Myeloid Leukemia | [`studies/study11_npm1c_aml_cbody/`](studies/study11_npm1c_aml_cbody/) | `900 ns` (`36` runs): `NPM1c+` ignites `1,091×` nuclear C-bodies (`1.6%` hysteresis), `4GQ6` Menin `M327I` (`+28.9%`, `p=0.029`) & `G331R` (`+41.7%`, `p=0.0034`), `IMAT_MOD1` neutral morpholine escapes C-body drug sponge `2.4×` |
| **Study 12** | **Oncofusions & Ancestry PolyQ Genetics** (`PRKAR1A 4MX3`, `FLC 4WB7`, `AR-NTD`) | 1.5M+ prostate, SBMA, Carney & FLC | [`studies/study12_prkar1a_flc_ar_polyq/`](studies/study12_prkar1a_flc_ar_polyq/) | `900 ns` (`36` runs): `4WB7` FLC `2.59×` hyper-mobile J-domain propeller (`p=7e-5`) on invariant kinase core (`p=0.960`), Carney `R335C` `+27.6%` CNB-B (`p=0.0108`), `19Q→24Q→46Q` ladder rescued by `Aro2A` (`p=0.0032`) |
| **Study 13** | **Membrane Biophysics: Condensate Batteries** (`50k-Atom POPC PME`, `AKAP5`, `Stargazin`) | Epilepsy, cardiac arrhythmia & plasticity | [`studies/study13_bioelectric_batteries/`](studies/study13_bioelectric_batteries/) | `720 ns` (`28` runs): explicit-water POPC bilayers prove `±28` to `±43 mV` Donnan batteries (`85.8 mV` swing, `R²=0.951`, `0.0 mV` for `Q=0`), PKA `CaV1.2 6pS` flips `−10.9 mV`, shifting `S4` `V1/2` by `±14–22 mV` |
| **Study 14** | **Mitochondrial Contact Sites & Translation** (`LARP1 MATOs`, `5V4R`, `4BEJ DRP1`) | Pediatric DRP1 encephalopathies & mTOR | [`studies/study14_larp1_mato_omm/`](studies/study14_larp1_mato_omm/) | `780 ns` (`32` runs): `5'TOP` mRNA nucleates `2.08×` LARP1 MATOs (`p=0.0091`) dissolved by `mTORC1 6pS`, AMPK `MFF-2pS` flips OMM corona sorting, PBC-repaired `4BEJ` DRP1 `G362D` (Int-2) vs `A395D` (Int-3) double-dissociation |
| **Study 15** | **Human Channelome PKA Gating Atlas** (`CFTR 2PZE`, `HCN4 3OTF`, `Nav1.6`, `Nav1.8`) | 200M+ CF, chronic pain, epilepsy & SA node | [`studies/study15_channelome_phospho/`](studies/study15_channelome_phospho/) | `900 ns` (`36` runs): universal Donnan NCPR law (`R²=0.966`), binary Class A solubilizers vs Class B `Nav1.6 4pS + AKAP5` `2.76×` surge, `CFTR G551D` locks `16/16` `LSGGQ` (`p=0.0085`), `Suzetrigine` & `Ivacaftor` `0%` sink loss |
| **Study 16** | **Anesthesiology & Synaptic gnomAD PGx** (`SYN1 1PK8`, `Gephyrin 2FU3`, `PSD-95`) | 300M+ general/local anesthetics/yr | [`studies/study16_anesthetics_synaptic_gnomad/`](studies/study16_anesthetics_synaptic_gnomad/) | `900 ns` (`36` runs): volatile/IV anesthetics demix excitatory `PSD-95/SynGAP1` (`3.85×` drop) while boosting inhibitory `Gephyrin/GABRA1`, `1PK8 W356×` collapses ATP cleft `−1.08 Å` (`p=0.0029`), `2FU3 G375D` `+0.43 Å` (`p=0.036`) |
| **Study 17** | **Precision Epilepsy: `KCNH1 p.V643M`** (`4LLO`, `8EOW/8EP1`, `C-Tail + CUL7`) | First-in-world `KCNH1 p.V643M` + TBS/ZLS | [`studies/study17_kcnh1_v643m_epilepsy/`](studies/study17_kcnh1_v643m_epilepsy/) | `1.56 μs` (`84` pocket MD + tetramers + `720 ns` CG): sulfur-specific `Met643–His579+` clamp (`96.1%` vs `V643L` `55.8%` @ pH 6.4, `p=0.0038`), `−29%` `H579F+H601F` rescue, `Thiamet-G` O-GlcNAc `>11×` `CUL7` shield |
| **Study 18** | **Foundational 67-Job Multiscale Synthesis** (`80 nm Spine cAMP`, `120 atm`, `Spinodal`) | 67 SHA-256 GPU runs across 4 engines | [`studies/study18_simp2_signaling_atlas/`](studies/study18_simp2_signaling_atlas/) | `1,667×` Facilitated-Sink cAMP firewall (`η_cond=1.94`), `n=6` `CFTR×HCN2` ANOVA (`p=6.1e-5`), `120 atm` expels `Sevoflurane` `−25.8%`, `v=8` valency ceiling, exact Flory–Huggins spinodal proof, `3.82×` `IMAT_MOD1` escape |
| **Study 19** | **ALS6 FUS, Kapβ2 & G3BP1 Stress Granules** (`4FDD Kapβ2`, `4FCM G3BP1`, `Lipoamide`) | Familial ALS Type 6, FTLD-FUS & SG aging | [`studies/study19_fus_als_g3bp1_sg/`](studies/study19_fus_als_g3bp1_sg/) | `900 ns` (`36` runs): `Kapβ2` buffers WT `FUS` (`−22.8%`) while ALS6 `R521C+P525L` loses `45.5%` PY-NLS contacts (`p=0.0005`, `+3.96 Å` drift), `G3BP1 F33W` collapses FG pocket `−1.86 Å` (`p=0.0029`), `Lipoamide` dissolves SGs `−24.2%*` (`p=0.0145`) |
| **Study 20** | **Bioelectric Batteries v2: Embedded `4G7V` `S4`-VSD Coupling** (`4G7V Ci-VSP`, `Nav1.6`, `CFTR 9pS`, `HCN2 6pS`) | Epilepsy (`SCN8A`), cardiac pacing & CF | [`studies/study20_bioelectric_vsd_coupling/`](studies/study20_bioelectric_vsd_coupling/) | `660 ns` (`24` runs, `n=3` `4G7V` VSD PME): `72.4 mV***` bipolar Donnan swing (`70.2 mV**` inside `S1–S4` vestibule; `Q=0` `p=0.245` NS), `−2.19 Å*` `R1–R4` guanidinium swivel, `−1.80 Å*` `E183–R226` lock, `−46.5%***` RMSD clamp, `−94.1%***` `HCN2 6pS` PKA shunt |
| **Study 21** | **Human `Nav1.6` (`8FHD`) `p.R1617Q` `DIV S4` & Bioelectric AIS Coupling** (`8FHD DIV`, `AnkG`, `FGF14`, `AKAP5`, `6` AEDs) | `SCN8A p.R1617Q` DEE & L4–5 cortical patch-clamp | [`studies/study21_nav16_r1617q_vsd_ais/`](studies/study21_nav16_r1617q_vsd_ais/) | `840 ns` (`30` runs, `2×3` `8FHD` PME + `18` AIS CG): `−40e` pulls WT `DIV S4` `+3.40 Å*` `Cζ` / `+4.02 Å*` `Cα` (`4.8×` vs `4G7V`, `R1626` crosses `F1561` `+4.43 Å`); `p.R1617Q` retracts `+2.26 Å**` (`−1.12 e***`) & inverts coupling (`+4.63 Å**` / `+5.02 Å**`); CK2 `−15.1 mV`, PKA `20.9×` `FGF14`, `2,410×` `PIP2` Triad; barrier-free `Relutrigine`/`Cenobamate` (`|ΔG| ≤ 0.23 kJ/mol`) |

---

## Adding More Simulations From Another Computer (30-Second Plug-and-Play)

This repository is engineered to grow seamlessly as new GPU campaigns finish (e.g., `Study 22` / `Sim_P24`). See **[`ADD_NEW_STUDY_GUIDE.md`](ADD_NEW_STUDY_GUIDE.md)** for full instructions—the entire workflow is:

```bash
cp -r studies/_template studies/study22_my_new_system
# Drop your PNGs in figures/, CSVs in data/, PDBs in pdbs/, MP4s in videos/, apps in apps/, reports in reports/, edit study.json
python3 scripts/build_hub.py
git add . && git commit -m "Add study22_my_new_system" && git push
```

`build_hub.py` uses Python 3 standard library only (zero pip installs required) and automatically builds the new study's dedicated walkthrough webpage, registers all figures, videos, simulators & 3D PDBs in strict numerical `Study 1` → `Study N` order across the hub, and updates `MANIFEST_SHA256.json`.

---

## Companion Portal Card

To embed a matching portal card on your main `yorekms/condensate-pharmacology` site, paste the ready-made snippet in [`CONDENSATE_PHARMACOLOGY_CARD.html`](CONDENSATE_PHARMACOLOGY_CARD.html).

---

## License & Cryptographic Integrity

- **Code & Interactive Studios (`scripts/`, `assets/`, `*.html`, `studies/*/apps/*.html`):** MIT License
- **Data Tables, 3D Structures, 1080p MD Movies, Reports & 300–350 DPI Figures (`studies/`):** CC-BY-4.0 International
- **Cryptographic Provenance:** Verify all **749 published artifacts** anytime via [`MANIFEST_SHA256.json`](MANIFEST_SHA256.json).
