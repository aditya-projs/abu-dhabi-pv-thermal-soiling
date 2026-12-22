"""Render Notes/manuscript.md with embedded figures into Results/manuscript.pdf cleanly."""

from __future__ import annotations

import re
from pathlib import Path

import mistune
import pymupdf


ROOT = Path(__file__).resolve().parent.parent
MD_PATH = ROOT / "Notes" / "manuscript.md"
OUT_PDF = ROOT / "Results" / "manuscript.pdf"


def latex_inline_to_html(expr: str) -> str:
    """Convert inline LaTeX math into clean HTML for PyMuPDF Story rendering."""
    s = expr.strip()
    token_map = [
        (r"\langle", "&lang;"),
        (r"\rangle", "&rang;"),
        (r"\Delta", "&Delta;"),
        (r"\gamma", "&gamma;"),
        (r"\eta", "&eta;"),
        (r"\theta", "&theta;"),
        (r"\kappa", "&kappa;"),
        (r"\lambda", "&lambda;"),
        (r"\sigma", "&sigma;"),
        (r"\rho", "&rho;"),
        (r"\tau", "&tau;"),
        (r"\mu", "&mu;"),
        (r"\alpha", "&alpha;"),
        (r"\approx", "&approx;"),
        (r"\sim", "&sim;"),
        (r"\le", "&le;"),
        (r"\ge", "&ge;"),
        (r"\times", "&times;"),
        (r"\pm", "&plusmn;"),
        (r"\in", "&isin;"),
        (r"\to", "&rarr;"),
        (r"\cdot", "&middot;"),
        (r"\exp", "exp"),
        (r"\min", "min"),
        (r"\max", "max"),
        (r"\%", "%"),
        (r"\{", "{"),
        (r"\}", "}"),
        (r"^\circ", "&deg;"),
        (r"\circ", "&deg;"),
        (r"\;", " "),
        (r"\,", " "),
        (r"\ ", " "),
    ]
    for k, v in token_map:
        s = s.replace(k, v)
    s = re.sub(r"\\text\{([^\}]+)\}", r"\1", s)
    s = re.sub(r"\\mathrm\{([^\}]+)\}", r"\1", s)
    s = re.sub(r"\\mathbf\{([^\}]+)\}", r"<b>\1</b>", s)
    s = re.sub(r"\\frac\{([^\}]+)\}\{([^\}]+)\}", r"(\1)/(\2)", s)
    s = re.sub(r"\^\{([^\}]+)\}", r"<sup>\1</sup>", s)
    s = re.sub(r"\^([A-Za-z0-9\-\+]+)", r"<sup>\1</sup>", s)
    s = re.sub(r"_\{([^\}]+)\}", r"<sub>\1</sub>", s)
    s = re.sub(r"_([A-Za-z0-9]+)", r"<sub>\1</sub>", s)
    return f"<i>{s}</i>"


def replace_display_math(raw: str) -> str:
    """Convert $$...$$ blocks into centered HTML equations."""
    def _sub(m: re.Match) -> str:
        inner = latex_inline_to_html(m.group(1))
        return f"\n<p style='text-align:center; font-size:9.8pt; margin:6px 0;'>{inner}</p>\n"
    return re.sub(r"\$\$(.+?)\$\$", _sub, raw, flags=re.DOTALL)


def main() -> None:
    raw = MD_PATH.read_text(encoding="utf-8")
    raw = replace_display_math(raw)
    raw = raw.replace("../Results/figures/", "")

    math_slots: list[str] = []

    def _stash(m: re.Match) -> str:
        idx = len(math_slots)
        math_slots.append(latex_inline_to_html(m.group(1)))
        return f"@@MATH{idx}@@"

    stashed = re.sub(r"\$([^\$]+)\$", _stash, raw)
    html_body = mistune.create_markdown(plugins=["table"], escape=False)(stashed)
    for idx, html_expr in enumerate(math_slots):
        html_body = html_body.replace(f"@@MATH{idx}@@", html_expr)

    full_html = f"""
    <html>
    <head>
    <style>
      body {{ font-family: Helvetica, Arial, sans-serif; font-size: 9.2pt; line-height: 1.38; color: #1a1a1a; }}
      h1 {{ font-size: 13.8pt; color: #0b2545; border-bottom: 1.5px solid #0b2545; padding-bottom: 4px; margin-bottom: 6px; }}
      h2 {{ font-size: 11.0pt; color: #13315c; margin-top: 11px; margin-bottom: 4px; }}
      h3 {{ font-size: 9.7pt; color: #1d4e89; margin-top: 8px; margin-bottom: 3px; }}
      p {{ margin: 4px 0; }}
      ul, ol {{ margin: 4px 0 6px 18px; padding: 0; }}
      li {{ margin: 2px 0; }}
      table {{ border-collapse: collapse; width: 100%; margin: 6px 0; font-size: 8.0pt; }}
      th, td {{ border: 0.6px solid #bbbbbb; padding: 3.5px 5px; text-align: left; }}
      th {{ background-color: #eef3f8; font-weight: bold; }}
      img {{ max-width: 100%; height: auto; margin: 5px 0; }}
      code {{ font-family: Courier, monospace; font-size: 8.1pt; background-color: #f4f4f4; padding: 1px 3px; }}
      blockquote {{ border-left: 2.5px solid #1d4e89; padding-left: 8px; margin: 5px 0; color: #333333; font-size: 8.7pt; }}
    </style>
    </head>
    <body>{html_body}</body>
    </html>
    """
    OUT_PDF.parent.mkdir(parents=True, exist_ok=True)
    mediabox = pymupdf.paper_rect("letter")
    where = mediabox + (44, 42, -44, -42)
    arch = pymupdf.Archive(str(ROOT / "Results" / "figures"))
    story = pymupdf.Story(html=full_html, archive=arch)
    writer = pymupdf.DocumentWriter(str(OUT_PDF))
    more = 1
    while more:
        dev = writer.begin_page(mediabox)
        more, _ = story.place(where)
        story.draw(dev, None)
        writer.end_page()
    writer.close()

    doc = pymupdf.open(OUT_PDF)
    doc.rewrite_images(dpi_threshold=200, dpi_target=150, quality=85)
    tmp_pdf = OUT_PDF.with_suffix(".pdf.tmp")
    doc.save(str(tmp_pdf), garbage=4, deflate=True)
    num_pages = len(doc)
    doc.close()
    tmp_pdf.replace(OUT_PDF)
    print(f"Compiled {OUT_PDF} ({num_pages} pages, {OUT_PDF.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
