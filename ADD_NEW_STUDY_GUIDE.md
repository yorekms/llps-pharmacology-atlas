# Adding Simulations From Another Computer (30-Second Drop-In Guide)

This repository (`llps-pharmacology-atlas`) uses a **declarative folder registry** (`studies/<slug>/study.json`) plus a zero-dependency Python 3 builder (`scripts/build_hub.py`). You can add any number of new simulation studies from another Linux, macOS, or Windows computer without editing a single line of HTML or JavaScript.

---

## Step 1 — Pull the Repo on Your Other Computer

```bash
git clone https://github.com/yorekms/llps-pharmacology-atlas.git
cd llps-pharmacology-atlas
```
*(If already cloned: `git pull --rebase` first.)*

---

## Step 2 — Copy the Template & Drop In Your Files

```bash
cp -r studies/_template studies/study07_your_topic_slug
```

Place your curated outputs into the subfolders (keep raw gigabyte trajectories/caches outside Git so the repo stays fast and GitHub-Pages friendly):

| Subfolder | What to Drop In | Automatic Hub Integration |
|---|---|---|
| `figures/` | `.png` or `.svg` figures (300 DPI recommended; keep individual files < 10 MB) | Auto-added to the study's page AND the main Pan/Zoom Gallery (`gallery.html`) |
| `data/` | `.csv` and `.json` result tables | Auto-listed with row counts & download buttons on the study page |
| `pdbs/` | Optional `.pdb` receptor–ligand complexes | Auto-added to the 3Dmol.js Molecular Studio (`viewer3d.html`)! Include `REMARK 900` / `REMARK 901` lines for custom per-ligand toggle names, or any `HETATM` ligands are detected automatically |
| `reports/` | `.md` technical reports, preprints, or wet-lab SOPs | Auto-linked with inline KaTeX Markdown reader + raw download |
| `scripts/` | Reproducible `.py` or `.sh` simulation scripts | Auto-listed as downloadable pills on the study page |

---

## Step 3 — Fill In `studies/study07_your_topic_slug/study.json`

Edit the short JSON metadata file:
- Set `"order": 7` (controls card ordering on the main hub)
- Set `"wave_badge"`, `"accent"` (`sky`, `emerald`, `amber`, `violet`, `rose`, or `teal`), `"title"`, `"subtitle"`, `"patient_scale"`, `"origin_machine"` (e.g. `"Workstation #2"`), `"clinical_puzzle"`, `"physics_breakthrough"`, `"kpis"`, `"redesign_highlights"`, `"rodent_trap"`, `"gnomad_variants"`, `"epistemic_note"`, and optional `"figure_captions"`.
- Pick any `"cockpit_preset"` (`hcq_mtx`, `mtx_speckle`, `ssri_synapse`, `cardiac_gdmt`, `med1_oncology`, `dyrk1a_tki`, `amiodarone_channel`) for the study's *"Simulate This Mechanism"* button.

---

## Step 4 — Rebuild the Site & SHA-256 Manifest (1 Command, Zero Dependencies)

```bash
python3 scripts/build_hub.py
```

This single command automatically:
1. Generates `studies/study07_your_topic_slug/index.html` (complete dark-navy educational walkthrough page)
2. Rebuilds `assets/js/hub_data.js` (registering the new study card in `index.html`, all figures in `gallery.html`, and all PDBs in `viewer3d.html`)
3. Recomputes `MANIFEST_SHA256.json` across every curated file in the repo!

---

## Step 5 — Preview Locally & Push to GitHub

```bash
python3 -m http.server 8080
# Inspect http://localhost:8080 in your browser, then Ctrl+C and push:
git add .
git commit -m "Add study07: <short description>"
git push
```

GitHub Pages automatically updates your live site within ~60 seconds!
