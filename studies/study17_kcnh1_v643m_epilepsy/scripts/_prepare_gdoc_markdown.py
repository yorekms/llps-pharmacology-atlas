"""Prepare clean Google-Docs-compatible Markdown files (staging local PNG figures
into a sibling assets/ folder and converting LaTeX math to clean Unicode typography)
and ensure All_Completed_S7A_S7B_S7C_Result_Summaries.zip is fresh.
"""
from __future__ import annotations

import os
import re
import shutil
import tempfile
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent

IMAGE_FALLBACK_MAP = {
    "PreViz_Movie1_Alkalosis_SideBySide.png": ROOT / "03_1080p_Molecular_Movies_and_3D_Sessions" / "HighRes_1080p_Video_Stills" / "Still_01_Alkalosis_SideBySide_1080p.png",
    "PreViz_Callout_Act5_SideBySide_Sulfur_His579.png": ROOT / "03_1080p_Molecular_Movies_and_3D_Sessions" / "HighRes_1080p_Video_Stills" / "Still_02_Acidosis_Sulfur_Latch_SideBySide_1080p.png",
    "PreViz_Movie3_Bidirectional_Trap_SideBySide.png": ROOT / "03_1080p_Molecular_Movies_and_3D_Sessions" / "HighRes_1080p_Video_Stills" / "Still_03_Bidirectional_Trap_SideBySide_1080p.png",
    "PreViz_Callout_Act4_Alkalosis_Sulfur.png": ROOT / "03_1080p_Molecular_Movies_and_3D_Sessions" / "HighRes_1080p_Video_Stills" / "Still_04_CloseUp_V643M_Acidosis_Sulfur_Latch_1080p.png",
}

LATEX_REPLACEMENTS = [
    (
        r"\$\$F\s*=\s*\\frac\{\\text\{Mean-Square Variance Driven by the Experimental Factor\}\}\{\\text\{Mean-Square Residual Noise Across Independent MD Replicates\}\}\$\$",
        "**F = (Mean-Square Variance Driven by Experimental Factor) / (Mean-Square Residual Noise Across Independent MD Replicates)**",
    ),
    (r"\\text\{([^}]*)\}", r"\1"),
    (r"\\mathrm\{([^}]*)\}", r"\1"),
    (r"\\mathbf\{([^}]*)\}", r"\1"),
    (r"V_\{1/2\}", "V₁/₂"),
    (r"t_\{90\\%\}", "t₉₀%"),
    (r"t_\{90%\}", "t₉₀%"),
    (r"pK_a", "pKₐ"),
    (r"\\Delta\\Delta G", "ΔΔG"),
    (r"\\Delta G", "ΔG"),
    (r"\\Delta", "Δ"),
    (r"\\pm", "±"),
    (r"\\times", "×"),
    (r"\\approx", "≈"),
    (r"\\le", "≤"),
    (r"\\ge", "≥"),
    (r"\\neq", "≠"),
    (r"\\rightarrow", "→"),
    (r"\\to", "→"),
    (r"\\leftrightarrow", "↔"),
    (r"\\alpha", "α"),
    (r"\\beta", "β"),
    (r"\\gamma", "γ"),
    (r"\\delta", "δ"),
    (r"\\epsilon", "ε"),
    (r"\\sigma", "σ"),
    (r"\\mu", "μ"),
    (r"\\AA\^2", "Å²"),
    (r"\\AA", "Å"),
    (r"\^\{2\+\}", "²⁺"),
    (r"\^\+", "⁺"),
    (r"\^-", "⁻"),
    (r"\\tau_\{act\}", "τ_act"),
    (r"\\tau_\{deact\}", "τ_deact"),
    (r"\\tau", "τ"),
    (r"pH_i", "pHᵢ"),
    (r"F_\{3,36\}", "F(3,36)"),
    (r"CO_2", "CO₂"),
    (r"H_2O", "H₂O"),
    (r"K\^\+", "K⁺"),
]


def clean_latex_for_gdocs(md_text: str) -> str:
    text = md_text
    for pat, rep in LATEX_REPLACEMENTS:
        text = re.sub(pat, rep, text)

    # Convert remaining display math $$...$$ and inline math $...$ into clean bold/plain Unicode
    def strip_math(match: re.Match[str]) -> str:
        inner = match.group(1).strip()
        inner = inner.replace(r"\%", "%").replace("{", "").replace("}", "").replace("\\", "")
        return f"**{inner}**" if match.group(0).startswith("$$") else inner

    text = re.sub(r"\$\$(.+?)\$\$", strip_math, text, flags=re.DOTALL)
    text = re.sub(r"(?<!\\)\$([^\$\n]+?)\$", strip_math, text)
    text = text.replace(r"\$", "$")
    # Convert GitHub alert callouts (> [!IMPORTANT] etc.) into clean bold Google Docs callouts
    text = re.sub(r"^>\s*\[!(NOTE|TIP|IMPORTANT|WARNING|CAUTION)\]\s*", r"> **[\1]** ", text, flags=re.MULTILINE)
    return text


def resolve_local_png(raw_path: str) -> Path | None:
    clean = raw_path.replace("file:///", "").replace("/", os.sep)
    bname = Path(clean).name
    if bname in IMAGE_FALLBACK_MAP and IMAGE_FALLBACK_MAP[bname].exists():
        return IMAGE_FALLBACK_MAP[bname]
    fig_candidate = ROOT / "04_Publication_Figures_350DPI" / bname
    if fig_candidate.exists():
        return fig_candidate
    still_candidate = ROOT / "03_1080p_Molecular_Movies_and_3D_Sessions" / "HighRes_1080p_Video_Stills" / bname
    if still_candidate.exists():
        return still_candidate
    p = Path(clean)
    if p.exists() and p.suffix.lower() in {".png", ".jpg", ".jpeg"}:
        return p
    return None


def stage_markdown(src_md: Path, stage_root: Path) -> Path:
    doc_dir = stage_root / src_md.stem
    if doc_dir.exists():
        shutil.rmtree(doc_dir)
    assets_dir = doc_dir / "assets"
    assets_dir.mkdir(parents=True, exist_ok=True)

    raw = src_md.read_text(encoding="utf-8")

    # Rewrite markdown image embeds ![alt](path) to local staged assets/
    def rewrite_img(match: re.Match[str]) -> str:
        alt, target = match.group(1), match.group(2).strip()
        resolved = resolve_local_png(target)
        if resolved is not None:
            dst = assets_dir / resolved.name
            if not dst.exists():
                shutil.copy2(resolved, dst)
            return f"![{alt}](assets/{resolved.name})"
        return f"*[Figure: {alt} — see 04_Publication_Figures_350DPI in Drive]*"

    rewritten = re.sub(r"!\[([^\]]*)\]\(([^)]+)\)", rewrite_img, raw)
    # Rewrite local file:/// links to clean bold filenames so Google Docs doesn't have broken file:/// links
    rewritten = re.sub(r"\[([^\]]+)\]\(file:///[^)]+\)", r"`\1`", rewritten)
    cleaned = clean_latex_for_gdocs(rewritten)

    out_md = doc_dir / src_md.name
    out_md.write_text(cleaned, encoding="utf-8")
    return out_md


def ensure_summary_zip() -> None:
    suites_dir = ROOT / "06_Completed_Simulation_Suites"
    zip_out = suites_dir / "All_Completed_S7A_S7B_S7C_Result_Summaries.zip"
    if zip_out.exists():
        return
    summary_files = sorted(suites_dir.rglob("result_summary.json"))
    if summary_files:
        with zipfile.ZipFile(zip_out, "w", compression=zipfile.ZIP_DEFLATED) as zf:
            for sf_item in summary_files:
                zf.write(sf_item, sf_item.relative_to(suites_dir).as_posix())


def main() -> None:
    ensure_summary_zip()
    stage_root = Path(tempfile.gettempdir()) / "kcnh1_gdoc_stage"
    stage_root.mkdir(parents=True, exist_ok=True)
    guides_dir = ROOT / "02_Clinical_and_Parent_Written_Guides"
    for name in [
        "01_KCNH1_V643M_Parent_and_Clinical_DeepDive_Guide.md",
        "02_KCNH1_Bidirectional_840ns_Complete_Analysis_Report.md",
        "05_KCNH1_WaveK2B_FullTetramer_140ns_Complete_Report.md",
    ]:
        src = guides_dir / name
        if src.exists():
            staged = stage_markdown(src, stage_root)
            print(f"STAGED|{name}|{staged}")


if __name__ == "__main__":
    main()
