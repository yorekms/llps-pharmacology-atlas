# Drop-In Template for Adding Simulations From Another Computer

1. Copy this `_template/` folder to `studies/<your_new_study_slug>/` (for example, `studies/study07_metabolic_liver_llps/`).
2. Drop your files into the subfolders:
   - `figures/` — any `.png` or `.svg` figures (300 DPI recommended)
   - `data/` — any `.csv` or `.json` summary tables
   - `pdbs/` — optional `.pdb` receptor-ligand complexes (if `REMARK 900` / `REMARK 901` headers are present, `viewer3d.html` automatically creates per-ligand toggle buttons!)
   - `reports/` — any `.md` technical reports, briefs, or wet-lab SOPs
   - `scripts/` — reproducible `.py` or `.sh` simulation scripts
3. Edit `study.json` with your title, plain-English clinical puzzle, KPIs, and optional custom `figure_captions`.
4. From the repository root, run:
   ```bash
   python3 scripts/build_hub.py
   ```
5. Commit & push (`git add . && git commit -m "Add <your_new_study_slug>" && git push`). Your new study card, dedicated walkthrough page, figures, 3D PDBs, CSV explorer entries, and SHA-256 checksums update automatically!
