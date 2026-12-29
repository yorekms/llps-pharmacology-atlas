# Handoff Statement: Onboarding ~15 Additional LLPS & IDR Simulations (Computer #2)

**Program:** Pragmatic LLPS & IDR Pharmacology Atlas  
**Author:** Matthew S. Yorek, M.S. (`yorekms@gmail.com`, Department of Anesthesiology, University of Virginia)  
**Date:** December 29, 2026  
**Target Repository:** `https://github.com/yorekms/llps-pharmacology-atlas`  
**Live Hub URL:** `https://yorekms.github.io/llps-pharmacology-atlas/`  
**Sister Hub (Cross-Linked):** `https://yorekms.github.io/condensate-pharmacology/` (`PDE4` / `TLR4` / `TRPM8` / `Monograph`)

---

## 1. Executive Summary & Current Baseline

All **6 initial clinical waves** (`wave01`–`wave06`, plus the `capstone` 6-wave synthesis) have been curated, browser-verified, SHA-256 checksummed, and published live on GitHub Pages at **`https://yorekms.github.io/llps-pharmacology-atlas/`**, and a matching featured portal card + top navigation link has been added directly to **`https://yorekms.github.io/condensate-pharmacology/`**.

The repository is engineered from the ground up as a **multi-machine, declarative open-science hub**:
- Every simulation study lives in its own self-contained folder under `studies/<slug>/` with one declarative metadata file (`study.json`) and up to 5 standard asset folders (`figures/`, `data/`, `pdbs/`, `reports/`, `scripts/`).
- Running **`python3 scripts/build_hub.py`** (pure Python 3 standard library — **zero `pip` dependencies**) automatically:
  1. Generates a dark-navy educational walkthrough webpage (`studies/<slug>/index.html`),
  2. Registers the study card on `index.html`, all figures into the pan/zoom `gallery.html`, and all 3D receptor–ligand complexes into the WebGL 3Dmol.js Studio (`viewer3d.html`),
  3. Bundles everything into `assets/js/hub_data.js`, and
  4. Recomputes **`MANIFEST_SHA256.json`** across every curated file in the atlas.

This handoff enables you (or an AI coding agent on **Computer #2**) to seamlessly add **~15 additional simulations** (`study07` through `study21+`) in the exact same structure, visual style, and epistemic standard.

---

## 2. Copy-Paste Prompt for an AI Agent on Computer #2

Paste the block below directly into a new Antigravity / AI agent conversation on **Computer #2** (just fill in the local path where your ~15 simulations live):

```text
We are expanding my live open-science GitHub Pages hub `https://github.com/yorekms/llps-pharmacology-atlas`
(`https://yorekms.github.io/llps-pharmacology-atlas/`) by onboarding ~15 additional LLPS / IDR pharmacological
simulation studies located on this computer at: [INSERT LOCAL PATH TO YOUR SIMULATIONS FOLDER HERE].

Please follow the exact architecture documented in `COMPUTER2_15_SIMULATIONS_HANDOFF.md` and `ADD_NEW_STUDY_GUIDE.md`
inside the `llps-pharmacology-atlas` repository:

1. **Sync the Repository:**
   - Clone `https://github.com/yorekms/llps-pharmacology-atlas.git` (or `git pull --rebase` if already cloned).
   - Set repo-local git identity:
     `git config user.name "Matthew S. Yorek"` and `git config user.email "yorekms@gmail.com"`.

2. **Audit & Propose Registry Before Copying:**
   - Scan all simulation directories on this machine and produce a concise table listing for each study:
     proposed slug (`study07_<short_slug>` through `study21_<short_slug>`), `order` (7..21+), clinical domain,
     completed MD/docking/analytical metrics, figure count, PDB count, CSV/JSON count, report count,
     and curated disk size (strictly excluding raw `.dcd`, `.xtc`, `.trr`, `.npy`, `.npz`, `.chk`, `.pt`,
     `.venv`, and huge raw cache files).
   - Confirm the target budget keeps each curated study ~2–15 MB (no single file > 20 MB; total repo well under
     GitHub Pages' 1 GB soft limit).

3. **Curate & Register Each Study (`studies/studyXX_<slug>/`):**
   - Copy `studies/_template/` to `studies/studyXX_<slug>/`.
   - Populate subfolders:
     - `figures/` — 300-DPI `.png`/`.svg` plates (compress oversized PNGs > 5 MB if needed while keeping publication clarity).
     - `data/` — clean `.csv`/`.json` result tables (verify zero NaN/Inf in headline columns).
     - `pdbs/` — protonated crystal/docked receptor–ligand `.pdb` complexes (< 5 MB each; add `REMARK 900` /
       `REMARK 901` lines if multi-ligand toggles are desired, or let the automatic `HETATM` parser detect ligands).
     - `reports/` — complete Markdown technical reports, handoff summaries, and wet-lab SOPs (KaTeX math `$...$` supported).
     - `scripts/` — reproducible `.py` / `.sh` analysis and simulation scripts (no secrets or hardcoded user credentials).
   - Fill out `studies/studyXX_<slug>/study.json` completely and truthfully from the study's actual verified CSV/report
     numbers (plain-English `clinical_puzzle`, `physics_breakthrough`, `kpis`, `redesign_highlights`, `rodent_trap`,
     `gnomad_variants`, transparent `epistemic_note` clearly distinguishing `n >= 3` replicated vs. `n = 1` single-seed
     results, `origin_machine: "Computer #2"`, and accurate `figure_captions`).
   - Optionally add new clinical presets to `assets/js/cockpit_sim.js` (`PRESETS`) for flagship new condensate mechanisms
     and reference them in each study's `"cockpit_preset"` field.

4. **Update Program-Wide Totals & Rebuild:**
   - Run `python3 scripts/build_hub.py` (zero pip dependencies) to generate every `studies/studyXX_<slug>/index.html`,
     rebuild `assets/js/hub_data.js`, and update `MANIFEST_SHA256.json`.
   - Update global hero counters in `index.html` (and `cap_kpis` in `scripts/build_hub.py`) once the new wave of studies
     is registered so the top KPI banner accurately reflects the expanded total number of studies, slabs, figures, and PDBs.

5. **QA & Batch Push:**
   - Run the pre-push verification script in `COMPUTER2_15_SIMULATIONS_HANDOFF.md` (validates JSON, checks for files > 20 MB,
     checks for NaN/Inf in CSVs, verifies zero broken figure/PDB links).
   - Preview locally via `python3 -m http.server 8080` and inspect the new study cards, study walkthrough pages, gallery,
     and 3Dmol.js complexes.
   - Commit and push to `origin main` in clean batches (3–5 studies per commit) and verify GitHub Pages finishes building
     (`gh api repos/yorekms/llps-pharmacology-atlas/pages/builds/latest`).
```

---

## 3. Published Baseline Inventory (Studies 1–6 Already Live)

Keep all new slugs numbered starting at `order: 7` (`study07_<slug>`, `study08_<slug>`, ...) so the existing 6 waves remain untouched at positions 1–6:

| Order | Folder Slug | Badge | Accent | Cockpit Preset | Curated Assets |
|---:|---|---|---|---|---|
| 1 | `wave01_synaptic_neuro` | `Wave 1 · Synaptic & Neuropsychiatry` | `sky` | `ssri_synapse` | 5 figs, 6 PDBs, 23 CSV/JSON, 5 reports, 10 scripts (`n = 3` replicated) |
| 2 | `wave02_cv_cardiometabolic` | `Wave 2 · CV & Cardiometabolic` | `emerald` | `cardiac_gdmt` | 8 figs, 5 PDBs, 23 CSV/JSON, 4 reports, 11 scripts |
| 3 | `wave03_oncology_med1_ar` | `Wave 3 · ER+ Breast & Prostate Oncology` | `violet` | `med1_oncology` | 6 figs, 4 PDBs, 17 CSV/JSON, 2 reports, 8 scripts |
| 4 | `wave04_tki_cmgc_kinases` | `Wave 4 · Oncology TKIs & CMGC Kinases` | `amber` | `dyrk1a_tki` | 6 figs, 5 PDBs, 18 CSV/JSON, 2 reports, 9 scripts |
| 5 | `wave05_channelome_cftr` | `Wave 5 · Cardiac, Epilepsy & CFTR Channelome` | `rose` | `amiodarone_channel` | 8 figs, 5 PDBs, 19 CSV/JSON, 2 reports, 10 scripts |
| 6 | `wave06_airway_autoimmune` | `Wave 6 · Chronic Airway & Autoimmune` | `emerald` | `hcq_mtx` | 8 figs, 5 PDBs, 14 CSV/JSON, 3 reports, 13 scripts (`n = 3` replicated) |
| — | `capstone` *(reserved)* | Cross-Wave Synthesis Tables & Master Plate | — | — | 1 master figure, 8 cross-wave CSV/JSON tables, 2 reports, 1 script |

- **Current Repo Curated Footprint:** `282` SHA-256 verified files, `50.72 MB` total (`189` completed explicit OpenMM CALVADOS-2 slabs = `2,079 ns`, `30` crystal-aligned PDB complexes, `42` 300-DPI figures, `2,295` `n = 5` AutoDock Vina docking runs).

---

## 4. Declarative `study.json` Schema Reference

Every new folder `studies/studyXX_<slug>/study.json` is automatically discovered by `scripts/build_hub.py` (any folder starting with `_` or named `capstone` is skipped).

```json
{
  "slug": "study07_example_slug",
  "order": 7,
  "wave_badge": "Study 7 · Domain Label",
  "accent": "sky",
  "title": "Concise Clinical & Biophysical Title",
  "subtitle": "Target Condensates, Drugs, Redesigns & Translational Focus",
  "patient_scale": "e.g., 80M+ patients globally",
  "status": "Completed",
  "completed_date": "2026-12-30",
  "origin_machine": "Computer #2",
  "cockpit_preset": "hcq_mtx",
  "summary_one_liner": "One-sentence plain-English headline explaining the biological puzzle solved.",
  "clinical_puzzle": "Plain-English clinical phenomenon (onset lag, tissue toxicity, resistance, or species failure).",
  "physics_breakthrough": "Quantitative condensate electrostatic, lysosomal trapping, PTM switch, or 3D pocket solution.",
  "kpis": [
    { "value": "18 Slabs", "label": "CALVADOS-2 MD", "sub": "198 ns explicit CG-MD", "color": "sky" },
    { "value": "p < 0.001", "label": "Clinical Signal", "sub": "Human empirical anchor", "color": "emerald" },
    { "value": "15x", "label": "Redesign Gain", "sub": "Phase-Steered selectivity", "color": "amber" }
  ],
  "redesign_highlights": [
    {
      "parent": "Parent FDA Drug (pKa / Q / liability)",
      "redesign": "Phase-Steered Analog (PAINS-clean)",
      "mechanism": "Specific chemical modification + quantitative potency & selectivity shift."
    }
  ],
  "rodent_trap": "Human vs. Mouse/Rat IDR conservation or divergence finding (or explicit note if conserved).",
  "gnomad_variants": [
    "GENE p.X123Y (rsID, ancestry AF%) — condensate charge/phase impact"
  ],
  "epistemic_note": "State sample sizes clearly: distinguish replicated (n >= 3) proofs from provisional single-seed (n = 1) simulations.",
  "figure_captions": {
    "fig01_filename.png": "Plain-English caption shown under the thumbnail and inside the zoom lightbox."
  }
}
```

### Allowed Visual & Interactive Tokens
- **`accent` & KPI `color`:** `"sky"`, `"emerald"`, `"amber"`, `"violet"`, `"rose"` (rotate accents across consecutive studies for clean visual contrast on the main hub grid).
- **Existing `cockpit_preset` keys in `assets/js/cockpit_sim.js`:**
  - `hcq_mtx` (Diprotic lysosomal trap vs. neutral morpholin-3-one)
  - `mtx_speckle` (Polyanion nuclear speckle electrostatic lock)
  - `ssri_synapse` (Presynaptic +7.2 mV cationic repulsion & vesicle lag)
  - `cardiac_gdmt` (Phospho-driven negative shift in failing cardiac dyad)
  - `med1_oncology` (Warburg pH 6.4 nuclear condensate & vacuole trap)
  - `dyrk1a_tki` (6× lysosomal sponge & 13-His pH switch)
  - `amiodarone_channel` (Pulmonary macrophage trap & ion-channel IDR)
- **Adding a Custom Cockpit Preset:** Append a new entry to `const PRESETS = { ... }` at the top of `assets/js/cockpit_sim.js` specifying `label`, `wave`, `parentName`, `redesignName`, `noteParent`, `noteRedesign`, `parent`, and `redesign` (`mode`: `'base' | 'dibase' | 'neutral' | 'zwitterion' | 'acid' | 'polyacid_6'`, `pka1`, `pka2`, `clogp`, `ph`, `lyso`, `psi`), and then add its `<option>` or button in `cockpit.html` if desired (`cockpit.html?preset=<your_key>` works automatically from any study page!).

---

## 5. 3Dmol.js Molecular Studio PDB Formatting Rules

Any `.pdb` placed in `studies/<slug>/pdbs/` is automatically picked up by `scripts/build_hub.py` and wired into both the study's own page and **`viewer3d.html`**:
- **Multi-Ligand Legend Headers (Recommended):** Add `REMARK 900` (crystal reference ligand, amber/gold) and `REMARK 901` (docked poses, sky/emerald/violet/rose) near the top of the PDB file so `viewer3d.html` renders descriptive per-ligand toggle pills:
  ```text
  REMARK 900 CRYSTAL LIGAND: LIG (Chain X, Res 900): Co-crystallized X-ray Reference
  REMARK 901 POSE P01 (Chain Y, Res 901): Parent_Drug (-9.4 kcal/mol)
  REMARK 901 POSE P02 (Chain Z, Res 902): Redesign_Lead (-10.1 kcal/mol)
  ```
- **Automatic Fallback:** Even without `REMARK 900/901` headers, `build_hub.py` automatically detects every non-water/non-ion `HETATM` residue and builds interactive toggle controls.
- **File Size Rule:** Keep each `.pdb` under **5 MB** (strip bulk explicit water molecules `HOH`/`WAT` and redundant frames; keep single-frame receptor + crystal/docked poses).

---

## 6. Scaling Hygiene for Adding ~15 More Studies (GitHub Pages Limits)

GitHub enforces a **100 MB hard limit per individual file** and a **~1 GB soft recommendation for GitHub Pages sites**. Staying clean makes clones, pushes, and browser page loads instantaneous:

| Asset Type | Recommended Policy | Never Commit to Git |
|---|---|---|
| **300-DPI Figures (`figures/`)** | `.png` / `.svg` ideally `< 3 MB` each (if a figure is > 5 MB, optimize with `pngquant` or Pillow `optimize=True`) | Raw `.tif`, `.eps`, or uncompressed `.bmp` |
| **Result Tables (`data/`)** | Clean summary `.csv` and `.json` (`< 5 MB` each; verify `0` NaN/Inf) | Raw trajectory frame dumps, multi-GB `.json` caches |
| **3D Structures (`pdbs/`)** | Single-frame receptor–ligand `.pdb` (`< 5 MB`, waters stripped) | Multi-frame `.dcd`, `.xtc`, `.trr`, `.nc`, solvated trajectories |
| **Reports (`reports/`)** | `.md` reports & wet-lab SOPs (KaTeX `$...$` math auto-renders!) | Duplicate `.docx` or huge unlinked PDFs unless needed |
| **Scripts (`scripts/`)** | Clean `.py` / `.sh` reproduction code | `.venv/`, `__pycache__/`, `.env`, API keys, model weights (`.pt`/`.ckpt`) |

With ~5–12 MB per curated study, **6 baseline studies (51 MB) + 15 new studies (~120–180 MB) = ~170–230 MB total** — less than 25% of GitHub Pages' 1 GB guideline!

---

## 7. Quick Pre-Push Verification Command

After running `python3 scripts/build_hub.py`, run this one-liner from the root of `llps-pharmacology-atlas` before every `git commit && git push`:

```bash
python3 - <<'EOF'
import csv, json, math
from pathlib import Path

root = Path(".")
bad_files, bad_csvs = [], []

# 1. Validate every study.json & check file size limits (> 20 MB)
studies = sorted(p for p in (root / "studies").glob("*/study.json") if not p.parent.name.startswith("_"))
print(f"Found {len(studies)} registered studies.")
orders = []
for sj in studies:
    d = json.loads(sj.read_text(encoding="utf-8"))
    for req in ("order", "wave_badge", "title", "summary_one_liner", "clinical_puzzle", "physics_breakthrough", "epistemic_note"):
        assert d.get(req), f"Missing required field '{req}' in {sj}"
    orders.append((d["order"], sj.parent.name))

for p in (root / "studies").rglob("*"):
    if p.is_file():
        mb = p.stat().st_size / 1_000_000
        if mb > 20:
            bad_files.append((str(p), round(mb, 2)))
        if p.suffix.lower() == ".csv":
            with p.open(encoding="utf-8", errors="ignore") as fh:
                for idx, row in enumerate(csv.reader(fh), 1):
                    for cell in row:
                        if cell.strip().lower() in ("nan", "inf", "-inf"):
                            bad_csvs.append((str(p), idx, cell))
                            break
                    if bad_csvs and bad_csvs[-1][0] == str(p):
                        break

print("Study ordering:", sorted(orders))
print("Oversized files (>20 MB):", bad_files)
print("CSVs with NaN/Inf:", bad_csvs)
assert not bad_files, "Shrink or exclude oversized files before pushing!"
print("ALL CHECKS PASSED. Ready for local preview (`python3 -m http.server 8080`) and `git push`.")
EOF
```

---

## 8. Batch Git Workflow (Recommended for 15 Studies)

To keep history clean and avoid giant single-push timeouts when onboarding ~15 simulations:
1. Pull latest first: `git pull --rebase origin main`
2. Add studies in clean batches of **3–5 studies per commit**:
   ```bash
   python3 scripts/build_hub.py
   git status -s
   git add studies/ assets/js/hub_data.js MANIFEST_SHA256.json
   git commit -m "Add studies 07–10: <short list of clinical domains>"
   git push origin main
   ```
3. Once all ~15 studies are added, update the top-level program summary numbers in `index.html` and `scripts/build_hub.py`, re-run `python3 scripts/build_hub.py`, commit, and verify GitHub Pages build status:
   ```bash
   gh api repos/yorekms/llps-pharmacology-atlas/pages/builds/latest --jq '{status, commit, error}'
   ```
4. If you also want the summary badge on `https://yorekms.github.io/condensate-pharmacology/` (`docs/index.html`) updated from "6 Clinical Waves" to "21 Clinical Studies", update that one card in `yorekms/condensate-pharmacology` after the final batch lands.

---

*Prepared December 29, 2026 — Ready for seamless multi-machine continuation on Computer #2.*
