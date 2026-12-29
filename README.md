# Pragmatic LLPS & IDR Pharmacology Atlas

**Open Computational Biophysics, Condensate Drug Partitioning & Phase-Steering Research Hub**  
*Matthew S. Yorek, M.S.* · Companion Repository to [condensate-pharmacology](https://yorekms.github.io/condensate-pharmacology/) (PDE4 Signalosome, TLR4 Myddosome & Paper 1/2 Preprints)

[![GitHub Pages](https://img.shields.io/badge/GitHub%20Pages-Live%20Interactive%20Hub-38bdf8?style=flat-square)](https://yorekms.github.io/llps-pharmacology-atlas/)
[![Studies](https://img.shields.io/badge/Completed%20Studies-6%20%2F%206%20Waves-10b981?style=flat-square)](#the-six-completed-studies)
[![CALVADOS-2 MD](https://img.shields.io/badge/Explicit%20CALVADOS--2%20MD-189%20Slabs%20(2%2C079%20ns)-a78bfa?style=flat-square)](#quantitative-scope)
[![3D Docking](https://img.shields.io/badge/3D%20Vina%20n%3D5-2%2C295%20Runs%20%7C%2030%20WebGL%20PDBs-f59e0b?style=flat-square)](#interactive-educational-tools)
[![SHA-256](https://img.shields.io/badge/Integrity-282%20SHA--256%20Verified%20Files-2dd4bf?style=flat-square)](MANIFEST_SHA256.json)

---

## Interactive Educational Tools (Zero-Install Web Apps)

Once GitHub Pages is enabled (Settings → Pages → `main` branch, `/ (root)`), this repository automatically renders a full dark-navy educational research studio matching the [PDE4 Signalosome](https://yorekms.github.io/condensate-pharmacology/pde4-spine-signalosome.html) and [TLR4 Myddosome](https://yorekms.github.io/condensate-pharmacology/tlr4-myddosome/) sites:

| Page | Direct File | What's Inside |
|---|---|---|
| **Main Atlas Hub** | [`index.html`](index.html) | Plain-English visual explainers (60-second intuitions), KPI strip, clickable cards for all 6 studies + Capstone Universal Laws |
| **Phase-Steering Cockpit** | [`cockpit.html`](cockpit.html) | Animated HTML5 cellular particle simulator + 6 real-physics sliders + Parent vs. Redesign flip across 7 clinical presets + 4 Phone-Calculator Worked Proofs |
| **3D Molecular Studio** | [`viewer3d.html`](viewer3d.html) | Unified 3Dmol.js WebGL studio across **all 30 crystal-aligned multi-ligand PDB complexes** (Waves 1, 2, 3, 4 & 6) with per-ligand toggles & pocket surface |
| **300-DPI Figures Gallery** | [`gallery.html`](gallery.html) | Searchable gallery of **all 42 publication 300-DPI plates** with click-to-pan & wheel-zoom lightbox |
| **Data & Chart Explorer** | [`data-explorer.html`](data-explorer.html) | Interactive Plotly explorers (1,097 All-FDA drugs, 110-slab Donnan ladder, 6/6 waves vs cLogP) + searchable CSV export |

---

## The Six Completed Studies

| Wave | Clinical World | Patient Scale | Walkthrough & Open Data | Headline Discovery |
|---|---|---|---|---|
| **Wave 1** | **Synaptic & Neuropsychiatry** (`SYN1`, `DLG4`, `SYNGAP1`, `GPHN`, `DRD1/5`) | 300M+ psychotropic + 300M+ surgeries/yr | [`studies/wave01_synaptic_neuropsych/`](studies/wave01_synaptic_neuropsych/) | 63 slabs (`693 ns`, `n=3`), `14.96 mV` synapse dipole, SSRI `21.5 → 7.5 d` lag cut, `(4S)-Haloperidol_33diF_Pip`, Mailman D1R `Tavapadon` `16.7×` SV escape |
| **Wave 2** | **Cardiovascular & Statins** (`AKAP5`, `PDE4D`, `CACNA1C`, `RYR2`, `HMGCR`) | 500M+ CV/lipid patients | [`studies/wave02_cardiovascular_statins/`](studies/wave02_cardiovascular_statins/) | `ρ = 0.713` vs `cLogP` NS (`0.070`), `14.2/22.0 mV` dyad dipole, `61.3×` statin muscle sink, Mouse `AKAP150` `13.3×` collapse, `260` Vina runs |
| **Wave 3** | **ER+ Breast & Prostate Oncology** (`MED1–ERα`, `CDK4/6`, `AR PolyQ / AR-V7`) | ~3.8M new cases/yr (>15M+ prevalent) | [`studies/wave03_nuclear_receptor_oncology/`](studies/wave03_nuclear_receptor_oncology/) | `19.7/26.3 mV` dipole, `Abemaciclib_33diF_Pip` `69×` selectivity, `ESR1 +4pS` `125×` MED1 lock, `19Q` AFR `17.3×` surge, Mouse `Ar` PolyQ loss, `555` Vina runs |
| **Wave 4** | **Oncology TKIs & pH-Gated Kinases** (`DYRK1A 13-His`, `CLK1/2`, `SRPK1/2`, `EGFR`, `ABL1`) | Millions (NSCLC, CML, RCC, Down/AD) | [`studies/wave04_tki_cmgc_kinases/`](studies/wave04_tki_cmgc_kinases/) | `29.9×` `Gefitinib`/`Erlotinib`, `DYRK1A` `+8.8 mV` flip & `175.6×` `SRPK1` capture, **0/6 kinase pKa cliffs** (`Imatinib_M7_CyclicUrea` & `Cirtuvivint_33diF` beat parents!), `575` Vina runs |
| **Wave 5** | **Cardiac Arrhythmia, Epilepsy & CFTR** (`SCN5A`, `hERG`, `HCN4`, `SCN2A/8A`, `CFTR`) | 60M+ arrhythmia + 50M epilepsy + 105K CF | [`studies/wave05_channelome_arrhythmia/`](studies/wave05_channelome_arrhythmia/) | `21.5×` `Amlodipine`/`Nifedipine`, `Amiodarone` `201×` lung-trap cut (`t50 15.4→0.5 d`), `SCN2A` `-10.8 mV` AIS flip, `HCN4` `109×` acidosis surge, `SCN5A H558R` = Mouse `Scn5a` |
| **Wave 6** | **Airway, Mast-Cell & Autoimmune** (`SRRM2`, `NPM1`, `LAT`, `LCP2`, `NR3C1`, `MAVS`) | 100M+ asthma, RA, SLE, psoriasis | [`studies/wave06_airway_autoimmune/`](studies/wave06_airway_autoimmune/) | `7,000×` `HCQ`/`Indomethacin`, `(S)-HCQ_M7_3F_Morph3One` `11,376×` retinal-trap cut beating HCQ on TLR7/8/cGAS, `MTX-Glu5` `62%` `SRRM2` speckle lock, `Montelukast` `780×` SI, `n=3` confirmed Mouse `Mavs` polarity flip (`p=0.00033`) |

---

## Adding More Simulations From Another Computer (30-Second Plug-and-Play)

This repository is engineered to grow seamlessly as you add simulations from other workstations. See **[`ADD_NEW_STUDY_GUIDE.md`](ADD_NEW_STUDY_GUIDE.md)** for full instructions—the entire workflow is:

```bash
cp -r studies/_template studies/study07_my_new_system
# Drop your PNGs in figures/, CSVs in data/, PDBs in pdbs/, report in reports/, edit study.json
python3 scripts/build_hub.py
git add . && git commit -m "Add study07_my_new_system" && git push
```

`build_hub.py` uses Python 3 standard library only (zero pip installs required) and automatically builds the new study's dedicated walkthrough webpage, registers all figures & 3D PDBs across the hub, and updates `MANIFEST_SHA256.json`.

---

## Quick Push to GitHub & Enable Pages

```bash
cd /home/yorekms/.gemini/antigravity/scratch/llps-pharmacology-atlas
# Create an empty repo named `llps-pharmacology-atlas` on GitHub (or run `gh repo create`)
git remote add origin https://github.com/yorekms/llps-pharmacology-atlas.git
git push -u origin main
```

Then in **GitHub → Settings → Pages**, select **Deploy from a branch → `main` → `/ (root)`**.  
To add a matching portal card on your main `yorekms/condensate-pharmacology` site, paste the ready-made snippet in [`CONDENSATE_PHARMACOLOGY_CARD.html`](CONDENSATE_PHARMACOLOGY_CARD.html).

---

## License & Integrity

- **Code & Interactive Studio (`scripts/`, `assets/`, `*.html`):** MIT License
- **Data Tables, 3D Structures, Reports & 300-DPI Figures (`studies/`):** CC-BY-4.0 International
- **Cryptographic Provenance:** Verify all 282 published artifacts anytime via [`MANIFEST_SHA256.json`](MANIFEST_SHA256.json).
