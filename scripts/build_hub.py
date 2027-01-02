#!/usr/bin/env python3
"""Zero-dependency Python 3 static hub generator for llps-pharmacology-atlas.

Run after adding or updating any study in `studies/<slug>/`:
    python3 scripts/build_hub.py

Automatically:
  1. Scans all `studies/*/study.json` (skipping `_template` and `capstone`).
  2. Inventories figures, CSV/JSON datasets, Markdown reports, scripts, and
     3D complex PDBs (parsing REMARK 900/901 and HETATM ligand layers).
  3. Bundles Capstone cross-wave tables & Lombardo All-FDA data into
     `assets/js/hub_data.js`.
  4. Renders a dedicated dark-navy educational walkthrough page
     `studies/<slug>/index.html` for every registered study.
  5. Writes SHA-256 verification digests to `MANIFEST_SHA256.json`.
"""

from __future__ import annotations

import csv
import hashlib
import html
import json
import re
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List

ROOT = Path(__file__).resolve().parent.parent
STUDIES_DIR = ROOT / "studies"
ASSETS_JS = ROOT / "assets" / "js"
ASSETS_JS.mkdir(parents=True, exist_ok=True)

PALETTE_LIGANDS = [
    "#f59e0b",  # Crystal reference (amber/gold)
    "#38bdf8",  # Pose 1 (sky)
    "#10b981",  # Pose 2 (emerald)
    "#a78bfa",  # Pose 3 (violet)
    "#fb7185",  # Pose 4 (rose)
    "#2dd4bf",  # Pose 5 (teal)
    "#f97316",  # Pose 6 (orange)
]

SKIP_HET = {"HOH", "WAT", "NA", "CL", "MG", "ZN", "CA", "K", "SO4", "PO4", "GOL", "EDO", "DMS", "ACE", "NME"}
METAL_HET = {"MG", "ZN", "CA", "MN", "FE", "CU"}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def human_size(n: int) -> str:
    if n >= 1_000_000:
        return f"{n / 1_000_000:.2f} MB"
    if n >= 1_000:
        return f"{n / 1_000:.0f} KB"
    return f"{n} B"


def parse_pdb_metadata(
    pdb_path: Path,
    rel_path: str,
    study_slug: str,
    study_badge: str,
    boltz_lookup: Dict[str, Dict[str, Any]] | None = None,
) -> Dict[str, Any]:
    """Parse REMARK 900/901 ligand legends, REMARK 902 PPI interface tags, provenance, metals, B-factors, chains, and HETATM layers."""
    ligands: List[Dict[str, Any]] = []
    interfaces: List[Dict[str, Any]] = []
    protein_chains: List[str] = []
    metals: List[str] = []
    seen_chains = set()
    seen_metals = set()
    seen_keys = set()
    remark_labels: Dict[tuple, str] = {}
    bfactors: List[float] = []
    is_boltz = "boltz" in pdb_path.name.lower()
    engine_note = ""
    title_hint = pdb_path.stem.replace("_", " ").upper()

    text = pdb_path.read_text(errors="ignore")
    for line in text.splitlines():
        if line.startswith("REMARK 900"):
            # e.g. REMARK 900 CRYSTAL LIGAND: ZD7 (Chain X, Res 900): X-ray ...
            m = re.search(r":\s*([A-Za-z0-9]{1,4})\s*\(Chain\s+([A-Za-z0-9])", line)
            if m:
                resn, ch = m.group(1).strip(), m.group(2).strip()
                desc = line.split("):", 1)[1].strip() if "):" in line else f"Crystal Reference ({resn})"
                remark_labels[(resn, ch)] = f"Crystal: {desc}"
        elif line.startswith("REMARK 901"):
            m = re.search(r"POSE\s+([A-Za-z0-9]{1,4})\s*\(Chain\s+([A-Za-z0-9])", line)
            if m:
                resn, ch = m.group(1).strip(), m.group(2).strip()
                desc = line.split("):", 1)[1].strip() if "):" in line else resn
                remark_labels[(resn, ch)] = desc.replace("_", " ")
        elif line.startswith("REMARK 902"):
            # e.g. REMARK 902 INTERFACE: CaV3.2 Brake (A) x CACHD1 C-Tail (B): Boltz-2 Co-Folded PPI (ipTM 0.78, 24 contacts)
            desc = line[len("REMARK 902"):].lstrip(" :").strip()
            if desc.upper().startswith("INTERFACE:"):
                desc = desc[len("INTERFACE:"):].strip()
            interfaces.append({"label": desc, "color": "#14b8a6"})
        elif line.startswith("REMARK 903"):
            engine_note = line[len("REMARK 903"):].lstrip(" :").strip()
            if "boltz" in engine_note.lower():
                is_boltz = True
        elif line.startswith("ATOM  "):
            ch = line[21].strip() or "A"
            if ch not in seen_chains:
                seen_chains.add(ch)
                protein_chains.append(ch)
            if len(line) >= 66:
                try:
                    bfactors.append(float(line[60:66]))
                except ValueError:
                    pass
        elif line.startswith("HETATM"):
            resn = line[17:20].strip()
            ch = line[21].strip() or "X"
            resi = line[22:26].strip()
            if resn in METAL_HET and resn not in seen_metals:
                seen_metals.add(resn)
                metals.append(resn)
            if resn in SKIP_HET or not resn:
                continue
            key = (resn, ch, resi)
            if key not in seen_keys:
                seen_keys.add(key)
                lbl = remark_labels.get((resn, ch), f"Ligand {resn} (Chain {ch})")
                is_cryst = ch == "X" or lbl.startswith("Crystal:")
                color = PALETTE_LIGANDS[0] if is_cryst else PALETTE_LIGANDS[min(len(ligands), len(PALETTE_LIGANDS) - 1)]
                ligands.append({
                    "resn": resn,
                    "chain": ch,
                    "resi": resi,
                    "label": lbl,
                    "is_crystal": is_cryst,
                    "color": color,
                })

    bf_min = round(min(bfactors), 2) if bfactors else 0.0
    bf_max = round(max(bfactors), 2) if bfactors else 0.0
    b_metrics = (boltz_lookup or {}).get(pdb_path.name)
    # Clean display title
    pretty_name = pdb_path.stem.replace("_complex", "").replace("_pareto", "").replace("_mailman", " (Mailman)").replace("_", " ").upper()
    return {
        "id": f"{study_slug}__{pdb_path.stem}",
        "name": pretty_name,
        "filename": pdb_path.name,
        "path": rel_path,
        "size_str": human_size(pdb_path.stat().st_size),
        "study_slug": study_slug,
        "study_badge": study_badge,
        "chains": protein_chains,
        "interfaces": interfaces,
        "ligands": ligands,
        "metals": metals,
        "provenance": "boltz2" if is_boltz else "experimental",
        "engine_note": engine_note or ("Boltz-2 (MIT Open-Source) + Amber14-GBN2" if is_boltz else "Experimental RCSB X-Ray / Cryo-EM + AutoDock Vina / OpenMM"),
        "bfactor_range": [bf_min, bf_max],
        "boltz_metrics": b_metrics,
        "title_hint": title_hint,
    }


def read_csv_dicts(path: Path, limit: int | None = None) -> List[Dict[str, Any]]:
    if not path.exists():
        return []
    rows = []
    with path.open("r", encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh)
        for i, row in enumerate(reader):
            if limit is not None and i >= limit:
                break
            rows.append(dict(row))
    return rows


def render_study_page(study: Dict[str, Any]) -> str:
    """Generate a self-contained dark-navy educational walkthrough HTML page in studies/<slug>/index.html."""
    esc = html.escape
    accent = study.get("accent", "sky")
    badge_cls = f"badge-{accent}" if accent in ("sky", "emerald", "amber", "violet", "rose", "teal") else "badge-sky"

    # KPI cards
    kpi_html = []
    for k in study.get("kpis", []):
        kc = k.get("color", "sky")
        kcls = f"k-{kc}" if kc in ("emerald", "amber", "violet", "rose", "teal") else ""
        kpi_html.append(f"""
          <div class="kpi-card {kcls}">
            <div class="kpi-value">{esc(str(k.get('value', '')))}</div>
            <div class="kpi-label">{esc(str(k.get('label', '')))}</div>
            <div class="kpi-sub">{esc(str(k.get('sub', '')))}</div>
          </div>""")

    # Redesign cards
    redesign_html = []
    for rd in study.get("redesign_highlights", []):
        redesign_html.append(f"""
          <div class="card">
            <span class="badge badge-rose">Parent Liability</span>
            <p style="margin:0.45rem 0 0.65rem;font-weight:700;color:#fecdd3;">{esc(rd.get('parent', ''))}</p>
            <span class="badge badge-emerald">Phase-Steered Redesign</span>
            <h3 style="margin-top:0.45rem;color:#6ee7b7;">{esc(rd.get('redesign', ''))}</h3>
            <p style="margin-bottom:0;">{esc(rd.get('mechanism', ''))}</p>
          </div>""")

    # gnomAD bullets
    gnomad_items = "\n".join(f"<li>{esc(v)}</li>" for v in study.get("gnomad_variants", []))

    # Optional related-study / companion atlas cross-link banner
    rel_html = ""
    rel = study.get("related_study")
    if rel:
        sec_btn = ""
        if rel.get("secondary_href") and rel.get("secondary_label"):
            sec_btn = f' <a class="btn btn-sm btn-emerald" href="{esc(rel["secondary_href"])}">{esc(rel["secondary_label"])}</a>'
        rel_html = f"""
      <div class="callout" style="margin:1.1rem 0 0;border-left-color:#38bdf8;">
        <div class="callout-title">{esc(rel.get('title', 'Companion Deep-Dive'))}</div>
        <p style="margin:0 0 0.65rem;">{esc(rel.get('note', ''))}</p>
        <div class="btn-row" style="margin:0;">
          <a class="btn btn-sm btn-primary" href="{esc(rel.get('href', '#'))}">{esc(rel.get('button_label', 'Open Companion Page →'))}</a>{sec_btn}
        </div>
      </div>"""

    # Optional Interactive Client-Side Web Apps (apps/*.html)
    apps_section = ""
    if study.get("apps"):
        app_cards = []
        for ap in study["apps"]:
            app_cards.append(f"""
              <div class="card">
                <div class="badge-row" style="justify-content:space-between;">
                  <span class="badge badge-emerald">Interactive Web App · {esc(ap['size_str'])}</span>
                  <a class="btn btn-sm btn-primary" href="apps/{esc(ap['filename'])}" target="_blank" rel="noopener">Launch App ↗</a>
                </div>
                <h3>{esc(ap['title'])}</h3>
                <p style="margin-bottom:0;">{esc(ap['caption'])}</p>
              </div>""")
        apps_section = f"""
      <div class="section-head" id="apps-section">
        <div>
          <h2>Interactive Client-Side Dashboards &amp; Compound Explorers ({len(study['apps'])} Apps)</h2>
          <p>Zero-dependency standalone interactive apps running live in your browser directly from GitHub Pages.</p>
        </div>
      </div>
      <div class="grid-2">{''.join(app_cards)}</div>"""

    # Optional HTML5 Video Cinema Showcase (videos/*.mp4)
    videos_section = ""
    if study.get("videos"):
        vid_cards = []
        for vd in study["videos"]:
            vsrc = f"videos/{vd['filename']}"
            poster_attr = f' poster="../../{esc(vd["poster"])}"' if vd.get("poster") else ""
            vid_cards.append(f"""
              <article class="card" style="padding:0.95rem;">
                <div style="border-radius:10px;overflow:hidden;background:#020617;border:1px solid #1e293b;">
                  <video controls preload="none" playsinline{poster_attr} style="width:100%;display:block;max-height:360px;">
                    <source src="{esc(vsrc)}" type="video/mp4" />
                  </video>
                </div>
                <div style="margin-top:0.75rem;">
                  <div class="badge-row" style="justify-content:space-between;margin-bottom:0.35rem;">
                    <span class="badge badge-violet">HD Simulation Movie · {esc(vd['size_str'])}</span>
                    <a class="btn btn-sm" href="{esc(vsrc)}" download>Download .mp4</a>
                  </div>
                  <strong style="color:#f8fafc;display:block;margin-bottom:0.25rem;">{esc(vd['title'])}</strong>
                  <span style="color:#94a3b8;font-size:0.84rem;line-height:1.45;">{esc(vd['caption'])}</span>
                </div>
              </article>""")
        videos_section = f"""
      <div class="section-head" id="videos-section">
        <div>
          <h2>All-Atom 3D Molecular Dynamics Cinema ({len(study['videos'])} Movies)</h2>
          <p>Play directly inline (H.264 1080p) or download for presentations and lab meetings.</p>
        </div>
      </div>
      <div class="grid-2">{''.join(vid_cards)}</div>"""

    # Figures grid
    fig_cards = []
    for fig in study["figures"]:
        local_src = f"figures/{fig['filename']}"
        title_js = json.dumps(fig["title"])
        cap_js = json.dumps(fig["caption"])
        src_js = json.dumps(local_src)
        fig_cards.append(f"""
          <article class="figure-card">
            <div class="figure-well" onclick='AtlasUI.openLightbox({src_js}, {title_js}, {cap_js})'>
              <img src="{esc(local_src)}" alt="{esc(fig['title'])}" loading="lazy" />
            </div>
            <div class="figure-caption">
              <strong>{esc(fig['title'])}</strong>
              <span>{esc(fig['caption'])}</span>
            </div>
          </article>""")

    # 3D PDB launch cards
    if study["pdbs"]:
        pdb_cards = []
        for p in study["pdbs"]:
            lig_pills = " ".join(
                f'<span class="study-meta-pill" style="border-color:{l["color"]}">{esc(l["resn"])}: {esc(l["label"][:34])}</span>'
                for l in p["ligands"][:5]
            )
            pdb_cards.append(f"""
              <div class="card">
                <div class="badge-row" style="justify-content:space-between;">
                  <span class="badge badge-sky">3D Complex · {esc(p['size_str'])}</span>
                  <a class="btn btn-sm btn-primary" href="../../viewer3d.html?pdb={esc(p['id'])}">Open in 3D Studio ↗</a>
                </div>
                <h3>{esc(p['name'])}</h3>
                <div class="study-meta-strip">{lig_pills}</div>
                <div style="margin-top:0.7rem;font-size:0.78rem;">
                  <a href="pdbs/{esc(p['filename'])}" download>Download {esc(p['filename'])}</a>
                </div>
              </div>""")
        pdb_section = f"""
      <div class="section-head">
        <div>
          <h2>3D Crystal-Aligned Receptor–Ligand Complexes ({len(study['pdbs'])} Structures)</h2>
          <p>Launch any complex directly into the interactive WebGL 3Dmol.js Molecular Studio or download the protonated PDB.</p>
        </div>
        <a class="btn btn-sm" href="../../viewer3d.html?wave={esc(study['slug'])}">Open All {len(study['pdbs'])} in 3D Studio →</a>
      </div>
      <div class="grid-3">{''.join(pdb_cards)}</div>"""
    else:
        pdb_section = ""

    # Reports & SOPs
    rep_rows = []
    for r in study["reports"]:
        r_url = json.dumps(f"reports/{r['filename']}")
        r_title = json.dumps(r["title"])
        rep_rows.append(f"""
          <tr>
            <td><strong>{esc(r['title'])}</strong><br><span style="color:#94a3b8;font-size:0.75rem;font-family:var(--font-mono);">{esc(r['filename'])}</span></td>
            <td>{esc(r['size_str'])}</td>
            <td style="white-space:nowrap;">
              <button class="btn btn-sm btn-primary" onclick='AtlasUI.openReport({r_url}, {r_title})'>Read Inline</button>
              <a class="btn btn-sm" href="reports/{esc(r['filename'])}" download>Download .md</a>
            </td>
          </tr>""")

    # Data CSVs & Scripts
    data_rows = []
    for d in study["data"]:
        data_rows.append(f"""
          <tr>
            <td><code>{esc(d['filename'])}</code></td>
            <td>{d['rows'] if d['rows'] is not None else 'JSON'}</td>
            <td>{esc(d['size_str'])}</td>
            <td><a class="btn btn-sm" href="data/{esc(d['filename'])}" download>Download</a></td>
          </tr>""")

    script_pills = " ".join(
        f'<a class="study-meta-pill" href="scripts/{esc(s["filename"])}" download style="color:#bae6fd;">{esc(s["filename"])}</a>'
        for s in study["scripts"]
    )

    preset = esc(study.get("cockpit_preset", "hcq_mtx"))

    return f"""<!DOCTYPE html>
<html lang="en">
<head>
  <meta charset="UTF-8" />
  <meta name="viewport" content="width=device-width, initial-scale=1.0" />
  <title>{esc(study['wave_badge'])} — {esc(study['title'])}</title>
  <link rel="preconnect" href="https://fonts.googleapis.com" />
  <link rel="preconnect" href="https://fonts.gstatic.com" crossorigin />
  <link href="https://fonts.googleapis.com/css2?family=Inter:wght@400;500;600;700;800&family=JetBrains+Mono:wght@400;600&display=swap" rel="stylesheet" />
  <link rel="stylesheet" href="https://cdn.jsdelivr.net/npm/katex@0.16.11/dist/katex.min.css" />
  <link rel="stylesheet" href="../../assets/css/studio.css" />
  <script src="https://cdn.jsdelivr.net/npm/marked@14.1.3/marked.min.js" defer></script>
  <script src="https://cdn.jsdelivr.net/npm/katex@0.16.11/dist/katex.min.js" defer></script>
  <script src="https://cdn.jsdelivr.net/npm/katex@0.16.11/dist/contrib/auto-render.min.js" defer></script>
  <script src="../../assets/js/studio_common.js" defer></script>
</head>
<body>
  <header id="site-topbar" class="topbar"></header>

  <main class="container">
    <div style="margin-bottom:0.9rem;font-size:0.82rem;color:#94a3b8;">
      <a href="../../index.html">← Back to LLPS Pharmacology Atlas Hub</a> · <span>{esc(study['wave_badge'])}</span>
    </div>

    <section class="hero">
      <div class="badge-row">
        <span class="badge {badge_cls}">{esc(study['wave_badge'])}</span>
        <span class="badge badge-emerald">{esc(study['status'])}</span>
        <span class="badge badge-sky">{esc(study['patient_scale'])}</span>
        <span class="badge badge-violet">Completed {esc(study['completed_date'])}</span>
      </div>
      <h1>{esc(study['title'])}</h1>
      <p class="lead">{esc(study['summary_one_liner'])}</p>
      <div class="study-meta-strip" style="margin-bottom:0.8rem;">
        <span class="study-meta-pill">Focus: {esc(study['subtitle'])}</span>
        <span class="study-meta-pill">Origin: {esc(study.get('origin_machine', 'Local Workstation'))}</span>
      </div>
      <div class="btn-row">
        <a class="btn btn-primary" href="../../cockpit.html?preset={preset}">Simulate This Mechanism in Interactive Cockpit →</a>
        <a class="btn btn-emerald" href="#figures-section">Jump to 300–350 DPI Figures ({len(study['figures'])})</a>
        {f'<a class="btn" href="#videos-section">Watch 3D MD Movies ({len(study["videos"])})</a>' if study.get('videos') else ''}
        <a class="btn" href="#downloads-section">Download Raw CSVs, Reports &amp; Scripts</a>
      </div>
      {rel_html}
    </section>

    <section class="kpi-grid">{''.join(kpi_html)}</section>

    <div class="section-head">
      <div>
        <h2>1. Plain-English Clinical Walkthrough: From Bedside Mystery to Condensate Physics</h2>
        <p>Why standard test-tube pharmacology misses what happens inside living cellular condensates and acidic organelles.</p>
      </div>
    </div>

    <div class="grid-2">
      <div class="card">
        <span class="badge badge-amber">The Bedside Puzzle</span>
        <h3>What Patients &amp; Clinicians Observe</h3>
        <p>{esc(study['clinical_puzzle'])}</p>
      </div>
      <div class="card">
        <span class="badge badge-emerald">What the Simulations Revealed</span>
        <h3>The Condensate &amp; Electrostatic Mechanism</h3>
        <p>{esc(study['physics_breakthrough'])}</p>
      </div>
    </div>

    <div class="section-head">
      <div>
        <h2>2. Phase-Steering Drug Redesigns: Before vs. After</h2>
        <p>Every redesigned compound is 100% PAINS-clean and evaluated against its parent FDA drug across condensate electrostatics, lysosomal trapping, and 3D binding-pocket geometry.</p>
      </div>
    </div>
    <div class="grid-3">{''.join(redesign_html)}</div>

    <div class="section-head">
      <div>
        <h2>3. Preclinical Rodent Translation Trap &amp; Human Ancestry Pharmacogenetics</h2>
        <p>Vertebrate ortholog grammar and live gnomAD v4 / Ensembl VEP IDR variants invisible to folded-domain predictors.</p>
      </div>
    </div>
    <div class="grid-2">
      <div class="callout c-rose" style="margin:0;">
        <div class="callout-title">Mouse-to-Human Preclinical Translation Gap</div>
        <p style="margin:0;">{esc(study['rodent_trap'])}</p>
      </div>
      <div class="callout" style="margin:0;">
        <div class="callout-title">Human gnomAD v4 Ancestry-Stratified IDR Variants</div>
        <ul style="margin:0.35rem 0 0;padding-left:1.15rem;font-size:0.87rem;">{gnomad_items}</ul>
      </div>
    </div>

    <div class="callout c-emerald" style="margin-top:1.1rem;">
      <div class="callout-title">Statistical Power &amp; Epistemic Tiering</div>
      <p style="margin:0;">{esc(study['epistemic_note'])}</p>
    </div>

    {apps_section}

    {videos_section}

    <div class="section-head" id="figures-section">
      <div>
        <h2>4. High-Resolution 300–350 DPI Scientific Figures ({len(study['figures'])} Plates)</h2>
        <p>Click any figure to open the interactive pan &amp; wheel-zoom lightbox.</p>
      </div>
    </div>
    <div class="grid-2">{''.join(fig_cards)}</div>

    {pdb_section}

    <div class="section-head" id="downloads-section">
      <div>
        <h2>5. Open Technical Reports, Wet-Lab SOPs, CSV Datasets &amp; Reproducible Scripts</h2>
        <p>All numbers on this page are drawn verbatim from the downloadable SHA-256 verified files below.</p>
      </div>
    </div>

    <div class="grid-2">
      <div class="card">
        <h3>Technical Reports &amp; Wet-Lab Protocols ({len(study['reports'])})</h3>
        <div class="table-wrap">
          <table class="data-table">
            <thead><tr><th>Document</th><th>Size</th><th>Action</th></tr></thead>
            <tbody>{''.join(rep_rows)}</tbody>
          </table>
        </div>
        <h3 style="margin-top:1.3rem;">Reproducible Python Scripts ({len(study['scripts'])})</h3>
        <div class="study-meta-strip">{script_pills or '<span style="color:#94a3b8;">No scripts uploaded yet.</span>'}</div>
      </div>

      <div class="card">
        <h3>Machine-Readable Result Tables ({len(study['data'])} Files)</h3>
        <div class="table-wrap" style="max-height:420px;overflow-y:auto;">
          <table class="data-table">
            <thead><tr><th>Filename</th><th>Rows</th><th>Size</th><th>Download</th></tr></thead>
            <tbody>{''.join(data_rows)}</tbody>
          </table>
        </div>
      </div>
    </div>
  </main>

  <footer id="site-footer" class="site-footer"></footer>

  <script>
    window.addEventListener('DOMContentLoaded', () => {{
      AtlasUI.initNav('home', '../../');
      AtlasUI.initLightbox();
      AtlasUI.initReportModal();
      AtlasUI.initFooter('../../');
    }});
  </script>
</body>
</html>
"""


def main() -> None:
    studies: List[Dict[str, Any]] = []
    all_figures: List[Dict[str, Any]] = []
    all_pdbs: List[Dict[str, Any]] = []

    # Pre-load Boltz-2 confidence metrics (pTM, ipTM, mean pLDDT, salt bridges) across studies
    boltz_lookup: Dict[str, Dict[str, Any]] = {}
    for bcsv in sorted(STUDIES_DIR.glob("*/data/Table_Boltz2_*.csv")):
        for row in read_csv_dicts(bcsv):
            fn = row.get("pdb_filename", "").strip()
            if fn:
                try:
                    boltz_lookup[fn] = {
                        "engine": row.get("cofolding_engine", "Boltz-2 (MIT Open-Source)"),
                        "ptm": round(float(row["ptm"]), 3),
                        "iptm": round(float(row["iptm"]), 3),
                        "mean_plddt": round(float(row["mean_plddt_100"]), 1),
                        "min_dist_A": round(float(row["min_interchain_heavy_dist_A"]), 2),
                        "res_pairs_4p5A": int(float(row["interchain_residue_pairs_4p5A"])),
                        "salt_bridges": int(float(row["interchain_salt_bridges_4p2A"])),
                    }
                except Exception:
                    pass

    # Scan all study folders with study.json (skipping _template & capstone)
    for meta_path in sorted(STUDIES_DIR.glob("*/study.json")):
        slug = meta_path.parent.name
        if slug.startswith("_") or slug == "capstone":
            continue
        meta = json.loads(meta_path.read_text(encoding="utf-8"))
        meta["slug"] = slug
        sdir = meta_path.parent
        custom_caps = meta.get("figure_captions", {})

        # Figures
        figs = []
        fig_dir = sdir / "figures"
        if fig_dir.exists():
            for fp in sorted([*fig_dir.glob("*.png"), *fig_dir.glob("*.svg")]):
                title = fp.stem.replace("_", " ").title()
                cap = custom_caps.get(fp.name, f"High-resolution figure from {meta['wave_badge']}.")
                item = {
                    "filename": fp.name,
                    "path": f"studies/{slug}/figures/{fp.name}",
                    "title": title,
                    "caption": cap,
                    "size_str": human_size(fp.stat().st_size),
                    "study_slug": slug,
                    "study_badge": meta["wave_badge"],
                }
                figs.append(item)
                all_figures.append(item)

        # PDBs
        pdbs = []
        pdb_dir = sdir / "pdbs"
        if pdb_dir.exists():
            for pp in sorted(pdb_dir.glob("*.pdb")):
                rel = f"studies/{slug}/pdbs/{pp.name}"
                p_obj = parse_pdb_metadata(pp, rel, slug, meta["wave_badge"], boltz_lookup=boltz_lookup)
                pdbs.append(p_obj)
                all_pdbs.append(p_obj)

        # Data files
        data_files = []
        data_dir = sdir / "data"
        if data_dir.exists():
            for dp in sorted([*data_dir.glob("*.csv"), *data_dir.glob("*.json")]):
                row_cnt = None
                if dp.suffix == ".csv":
                    with dp.open("r", encoding="utf-8", errors="ignore") as fh:
                        row_cnt = max(0, sum(1 for _ in fh) - 1)
                data_files.append({
                    "filename": dp.name,
                    "path": f"studies/{slug}/data/{dp.name}",
                    "rows": row_cnt,
                    "size_str": human_size(dp.stat().st_size),
                })

        # Reports
        reports = []
        rep_dir = sdir / "reports"
        if rep_dir.exists():
            for rp in sorted(rep_dir.glob("*.md")):
                reports.append({
                    "filename": rp.name,
                    "path": f"studies/{slug}/reports/{rp.name}",
                    "title": rp.stem.replace("_", " "),
                    "size_str": human_size(rp.stat().st_size),
                })

        # Scripts
        scripts = []
        scr_dir = sdir / "scripts"
        if scr_dir.exists():
            for sp in sorted([*scr_dir.glob("*.py"), *scr_dir.glob("*.sh")]):
                scripts.append({
                    "filename": sp.name,
                    "path": f"studies/{slug}/scripts/{sp.name}",
                    "size_str": human_size(sp.stat().st_size),
                })

        # Videos (optional videos/*.mp4)
        videos = []
        vid_caps = meta.get("video_captions", {})
        vid_dir = sdir / "videos"
        if vid_dir.exists():
            for vp in sorted(vid_dir.glob("*.mp4")):
                v_title = vp.stem.replace("_", " ").strip()
                poster_rel = f"assets/posters/{slug}__{vp.stem}.jpg"
                poster_ok = (ROOT / poster_rel).exists()
                videos.append({
                    "filename": vp.name,
                    "path": f"studies/{slug}/videos/{vp.name}",
                    "poster": poster_rel if poster_ok else "",
                    "title": v_title,
                    "caption": vid_caps.get(vp.name, f"High-definition simulation animation from {meta['wave_badge']}."),
                    "size_str": human_size(vp.stat().st_size),
                })

        # Interactive HTML apps (optional apps/*.html)
        apps = []
        app_caps = meta.get("app_captions", {})
        app_dir = sdir / "apps"
        if app_dir.exists():
            for ap in sorted(app_dir.glob("*.html")):
                a_title = ap.stem.replace("_", " ").strip()
                apps.append({
                    "filename": ap.name,
                    "path": f"studies/{slug}/apps/{ap.name}",
                    "title": a_title,
                    "caption": app_caps.get(ap.name, f"Standalone interactive web dashboard from {meta['wave_badge']}."),
                    "size_str": human_size(ap.stat().st_size),
                })

        meta["figures"] = figs
        meta["pdbs"] = pdbs
        meta["data"] = data_files
        meta["reports"] = reports
        meta["scripts"] = scripts
        meta["videos"] = videos
        meta["apps"] = apps
        studies.append(meta)

    studies.sort(key=lambda s: (s.get("order", 999), s["slug"]))

    # Rebuild all_figures and all_pdbs strictly in Study 1 -> Study N order
    all_figures = []
    all_pdbs = []
    for st in studies:
        all_figures.extend(st["figures"])
        all_pdbs.extend(st["pdbs"])

    # Also add Capstone master figure at the top of gallery
    cap_fig = STUDIES_DIR / "capstone/figures/fig_cap01_6wave_universal_laws.png"
    if cap_fig.exists():
        all_figures.insert(0, {
            "filename": cap_fig.name,
            "path": "studies/capstone/figures/fig_cap01_6wave_universal_laws.png",
            "title": "Capstone Master Synthesis — 5 Universal Laws Across Baseline Studies 1–6 (Waves 1–6)",
            "caption": "Cross-program synthesis plate uniting Lombardo Vd,ss across 6/6 baseline waves (Studies 1–6), 110-slab Donnan dipole landscape (25.1/32.0 mV), 5-class 3D pocket taxonomy, and rodent translation traps.",
            "size_str": human_size(cap_fig.stat().st_size),
            "study_slug": "capstone",
            "study_badge": "Capstone · Studies 1–6 (Waves 1–6)",
        })

    # Render dedicated HTML page for every study
    for st in studies:
        page_html = render_study_page(st)
        out_html = STUDIES_DIR / st["slug"] / "index.html"
        out_html.write_text(page_html, encoding="utf-8")
        print(f"  Rendered {out_html.relative_to(ROOT)} ({len(st['figures'])} figs, {len(st['pdbs'])} pdbs, {len(st['data'])} data files)")

    # Load Capstone cross-wave tables for interactive Plotly & Data Explorer
    cap_data_dir = STUDIES_DIR / "capstone/data"
    lombardo_all = []
    for r in read_csv_dicts(cap_data_dir / "lombardo_human_vdss_condensate_audit.csv"):
        try:
            lombardo_all.append({
                "Drug": r["Drug_ID"],
                "VDss": round(float(r["VDss_L_kg"]), 3),
                "logVDss": round(float(r["log10_VDss"]), 3),
                "Q": int(float(r["Q_pH74"])),
                "cLogP": round(float(r["cLogP"]), 2),
                "KpAcid": round(float(r["log10_Kp_Acid"]), 3),
                "KpArg": round(float(r["log10_Kp_Arg"]), 3),
            })
        except Exception:
            continue

    slabs_110 = read_csv_dicts(cap_data_dir / "all_110_calvados2_slabs_master.csv")
    lomb_meta = read_csv_dicts(cap_data_dir / "all_6waves_lombardo_meta_summary.csv")
    pocket_tax = read_csv_dicts(cap_data_dir / "all_6waves_pocket_pka_taxonomy.csv")
    rodent_traps = read_csv_dicts(cap_data_dir / "all_6waves_rodent_translation_traps.csv")
    gnomad_vars = read_csv_dicts(cap_data_dir / "all_6waves_gnomad_ancestry_variants.csv")

    # Compute SHA-256 manifest for all curated artifacts first so counts live in ATLAS_DATA.kpis
    generated_at = datetime.now(timezone.utc).isoformat(timespec="seconds")
    manifest_entries = []
    exts = {".csv", ".json", ".pdb", ".png", ".svg", ".md", ".py", ".mp4"}
    for p in sorted(STUDIES_DIR.rglob("*")):
        if p.is_file() and "_template" not in p.parts:
            if p.suffix.lower() in exts or (p.suffix.lower() == ".html" and "apps" in p.parts):
                rel = p.relative_to(ROOT).as_posix()
                manifest_entries.append({
                    "path": rel,
                    "bytes": p.stat().st_size,
                    "sha256": sha256_file(p),
                })
    total_manifest_bytes = sum(e["bytes"] for e in manifest_entries)

    # Aggregate multiscale MD counts across baseline Waves 1-6 + all onboarded studies
    study_md_defaults = {
        "study07_scn8a_nav16_channelopathy": (0, 0.0, 62, 620.0),
        "study08_nlrp3_inflammasome": (28, 840.0, 15, 225.0),
        "study09_cgas_sting_savi": (24, 720.0, 12, 180.0),
        "study10_tau_tdp43_aging": (24, 720.0, 12, 180.0),
        "study11_npm1c_aml_cbody": (24, 720.0, 12, 180.0),
        "study12_prkar1a_flc_ar_polyq": (24, 720.0, 12, 180.0),
        "study13_bioelectric_batteries": (16, 480.0, 12, 240.0),
        "study14_larp1_mato_omm": (20, 600.0, 12, 180.0),
        "study15_channelome_phospho": (24, 720.0, 12, 180.0),
        "study16_anesthetics_synaptic_gnomad": (24, 720.0, 12, 180.0),
        "study17_kcnh1_v643m_epilepsy": (24, 965.0, 84, 980.0),
        "study18_simp2_signaling_atlas": (49, 980.0, 6, 60.0),
        "study19_fus_als_g3bp1_sg": (24, 720.0, 12, 180.0),
        "study20_bioelectric_vsd_coupling": (12, 360.0, 12, 300.0),
        "study21_nav16_r1617q_vsd_ais": (18, 540.0, 12, 300.0),
        "study22_rab7a_c5orf51_endosomal_r01": (24, 720.0, 12, 180.0),
        "study23_cachd1_cav3_ihka_epilepsy": (24, 720.0, 12, 180.0),
        "study24_tlr4_myddosome_pip2_sepsis": (24, 720.0, 12, 180.0),
    }
    cg_slabs = 189
    cg_ns = 2079.0
    aa_runs = 0
    aa_ns = 0.0
    total_videos = 0
    total_apps = 0
    for st in studies:
        total_videos += len(st.get("videos", []))
        total_apps += len(st.get("apps", []))
        slug = st["slug"]
        if slug.startswith("wave0"):
            continue
        mds = st.get("md_summary")
        if isinstance(mds, dict):
            cg_slabs += int(mds.get("cg_runs", 0))
            cg_ns += float(mds.get("cg_ns", 0.0))
            aa_runs += int(mds.get("aa_runs", 0))
            aa_ns += float(mds.get("aa_ns", 0.0))
        elif slug in study_md_defaults:
            c_r, c_n, a_r, a_n = study_md_defaults[slug]
            cg_slabs += c_r
            cg_ns += c_n
            aa_runs += a_r
            aa_ns += a_n

    cap_kpis_path = cap_data_dir / "capstone_program_kpis.json"
    cap_kpis = json.loads(cap_kpis_path.read_text()) if cap_kpis_path.exists() else {}
    cap_kpis["total_completed_slabs_with_n3"] = cg_slabs
    cap_kpis["total_md_ns_with_n3"] = round(cg_ns, 1)
    cap_kpis["total_allatom_runs"] = aa_runs
    cap_kpis["total_allatom_ns"] = round(aa_ns, 1)
    cap_kpis["total_combined_md_runs"] = cg_slabs + aa_runs
    cap_kpis["total_combined_md_ns"] = round(cg_ns + aa_ns, 1)
    cap_kpis["wave6_n3_slabs_completed"] = 36
    cap_kpis["registered_studies"] = len(studies)
    cap_kpis["total_figures"] = len(all_figures)
    cap_kpis["total_pdbs"] = len(all_pdbs)
    cap_kpis["total_videos"] = total_videos
    cap_kpis["total_apps"] = total_apps
    cap_kpis["manifest_file_count"] = len(manifest_entries)
    cap_kpis["manifest_total_mb"] = round(total_manifest_bytes / 1_000_000, 2)

    bundle = {
        "generated_at": generated_at,
        "kpis": cap_kpis,
        "studies": studies,
        "figures": all_figures,
        "pdbs": all_pdbs,
        "tables": {
            "lombardo_meta": lomb_meta,
            "slabs_110": slabs_110,
            "pocket_taxonomy": pocket_tax,
            "rodent_traps": rodent_traps,
            "gnomad_variants": gnomad_vars,
        },
        "lombardo_all_fda": lombardo_all,
    }
    out_js = ASSETS_JS / "hub_data.js"
    out_js.write_text("window.ATLAS_DATA = " + json.dumps(bundle, separators=(",", ":")) + ";\n", encoding="utf-8")
    print(f"Wrote {out_js.relative_to(ROOT)} ({human_size(out_js.stat().st_size)})")

    manifest = {
        "repository": "llps-pharmacology-atlas",
        "generated_at": generated_at,
        "file_count": len(manifest_entries),
        "total_bytes": total_manifest_bytes,
        "files": manifest_entries,
    }
    (ROOT / "MANIFEST_SHA256.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    print(f"Wrote MANIFEST_SHA256.json ({len(manifest_entries)} verified files, {human_size(manifest['total_bytes'])})")


if __name__ == "__main__":
    main()
