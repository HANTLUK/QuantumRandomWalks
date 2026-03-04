#!/usr/bin/env python3
"""
Post-process gnuplot output: rename PDFs and patch .tex references.

Replacement for plot_names.sh. Run after gnuplot to prepare figures for LaTeX.
For each PDF in output/figures/, renames foo.pdf to foo_pdf.pdf and patches
foo.tex to reference foo_pdf instead of foo.

Run from project root: python3 scripts/postprocess.py
"""

from pathlib import Path

FIGURES_DIR = Path(__file__).resolve().parent.parent / "output" / "figures"


def postprocess(figures_dir: Path = FIGURES_DIR) -> None:
    """Rename each PDF foo.pdf to foo_pdf.pdf and patch foo.tex references."""
    for pdf in sorted(figures_dir.glob("*.pdf")):
        stem = pdf.stem
        new_stem = stem + "_pdf"
        new_pdf = pdf.with_name(new_stem + ".pdf")
        pdf.rename(new_pdf)
        tex_file = figures_dir / (stem + ".tex")
        if tex_file.exists():
            content = tex_file.read_text(encoding="utf-8")
            content = content.replace(stem, new_stem)
            tex_file.write_text(content, encoding="utf-8")


if __name__ == "__main__":
    postprocess()
