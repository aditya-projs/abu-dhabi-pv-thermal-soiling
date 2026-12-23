"""Render Notes/manuscript.md with embedded figures into Results/manuscript.pdf cleanly."""

from __future__ import annotations

import re
from pathlib import Path

import mistune
import pymupdf


ROOT = Path(__file__).resolve().parent.parent
MD_PATH = ROOT / "Notes" / "manuscript.md"
OUT_PDF = ROOT / "Results" / "manuscript.pdf"


def _extract_brace_arg(s: str, pos: int) -> tuple[str, int] | None:
    """Extract balanced {...} group starting at s[pos] == '{'."""
    if pos >= len(s) or s[pos] != "{":
        return None
    depth = 0
    start = pos + 1
    i = pos
    while i < len(s):
        if s[i] == "{":
            depth += 1
        elif s[i] == "}":
            depth -= 1
            if depth == 0:
                return s[start:i], i + 1
        i += 1
    return None


def _replace_cmd_1arg(s: str, cmd: str, formatter) -> str:
    """Replace all occurrences of \\cmd{arg} using balanced braces."""
    token = f"\\{cmd}"
    out: list[str] = []
    i = 0
    while i < len(s):
        if s.startswith(token, i):
            after_tok = i + len(token)
            if after_tok < len(s) and s[after_tok] == "{":
                parsed = _extract_brace_arg(s, after_tok)
                if parsed is not None:
                    arg, nxt = parsed
                    out.append(formatter(arg))
                    i = nxt
                    continue
        out.append(s[i])
        i += 1
    return "".join(out)


def _replace_frac(s: str, display: bool = False) -> str:
    """Replace \\frac{num}{den} with balanced braces."""
    token = r"\frac"
    out: list[str] = []
    i = 0
    while i < len(s):
        if s.startswith(token, i):
            after_tok = i + len(token)
            p1 = _extract_brace_arg(s, after_tok)
            if p1 is not None:
                num, mid = p1
                p2 = _extract_brace_arg(s, mid)
                if p2 is not None:
                    den, nxt = p2
                    num_h = _latex_core_to_html(num)
                    den_h = _latex_core_to_html(den)
                    if display:
                        out.append(
                            "</td>"
                            "<td style='border:none; padding:0 3px; vertical-align:middle;'>"
                            "<table style='border-collapse:collapse; margin:0; width:auto;'>"
                            f"<tr><td style='border:none; border-bottom:1px solid #1a1a1a; text-align:center; padding:1px 6px;'>{num_h}</td></tr>"
                            f"<tr><td style='border:none; text-align:center; padding:1px 6px;'>{den_h}</td></tr>"
                            "</table>"
                            "</td>"
                            "<td style='border:none; vertical-align:middle; padding:0 3px;'>"
                        )
                    else:
                        out.append(f"({num_h})/({den_h})")
                    i = nxt
                    continue
        out.append(s[i])
        i += 1
    return "".join(out)


def _latex_core_to_html(expr: str) -> str:
    """Convert LaTeX math tokens/commands into clean HTML without outer <i>."""
    s = expr.strip()

    token_map = [
        (r"\leftarrow", "&larr;"),
        (r"\rightarrow", "&rarr;"),
        (r"\langle", "&lang;"),
        (r"\rangle", "&rang;"),
        (r"\Delta", "&Delta;"),
        (r"\alpha", "&alpha;"),
        (r"\beta", "&beta;"),
        (r"\gamma", "&gamma;"),
        (r"\delta", "&delta;"),
        (r"\eta", "&eta;"),
        (r"\theta", "&theta;"),
        (r"\kappa", "&kappa;"),
        (r"\lambda", "&lambda;"),
        (r"\mu", "&mu;"),
        (r"\pi", "&pi;"),
        (r"\rho", "&rho;"),
        (r"\sigma", "&sigma;"),
        (r"\tau", "&tau;"),
        (r"\phi", "&phi;"),
        (r"\psi", "&psi;"),
        (r"\omega", "&omega;"),
        (r"\approx", "&approx;"),
        (r"\sim", "&sim;"),
        (r"\le", "&le;"),
        (r"\ge", "&ge;"),
        (r"\ne", "&ne;"),
        (r"\times", "&times;"),
        (r"\pm", "&plusmn;"),
        (r"\sum", "&Sigma;"),
        (r"\prod", "&Pi;"),
        (r"\in", "&isin;"),
        (r"\to", "&rarr;"),
        (r"\cdot", "&middot;"),
        (r"\cos", "cos"),
        (r"\sin", "sin"),
        (r"\tan", "tan"),
        (r"\log", "log"),
        (r"\ln", "ln"),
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

    # Strip sizing delimiters AFTER \leftarrow / \rightarrow have been replaced
    for delim in [r"\Bigl", r"\Bigr", r"\bigl", r"\bigr", r"\left", r"\right"]:
        s = s.replace(delim, "")

    # Balanced-brace commands (inside-out / recursive)
    s = _replace_cmd_1arg(s, "text", lambda a: f"<span style='font-style:normal;'>{_latex_core_to_html(a)}</span>")
    s = _replace_cmd_1arg(s, "mathrm", lambda a: f"<span style='font-style:normal;'>{_latex_core_to_html(a)}</span>")
    s = _replace_cmd_1arg(s, "mathbf", lambda a: f"<b>{_latex_core_to_html(a)}</b>")
    s = _replace_cmd_1arg(s, "overline", lambda a: f"{_latex_core_to_html(a)}&#772;")
    s = _replace_cmd_1arg(s, "bar", lambda a: f"{_latex_core_to_html(a)}&#772;")
    s = _replace_cmd_1arg(s, "hat", lambda a: f"{_latex_core_to_html(a)}&#770;")
    s = _replace_cmd_1arg(s, "sqrt", lambda a: f"&radic;({_latex_core_to_html(a)})")
    s = _replace_frac(s, display=False)

    # Balanced superscripts and subscripts
    while "^{" in s:
        idx = s.find("^{")
        parsed = _extract_brace_arg(s, idx + 1)
        if parsed is None:
            break
        arg, nxt = parsed
        s = s[:idx] + f"<sup>{_latex_core_to_html(arg)}</sup>" + s[nxt:]
    while "_{" in s:
        idx = s.find("_{")
        parsed = _extract_brace_arg(s, idx + 1)
        if parsed is None:
            break
        arg, nxt = parsed
        s = s[:idx] + f"<sub>{_latex_core_to_html(arg)}</sub>" + s[nxt:]

    s = re.sub(r"\^(&[A-Za-z0-9#]+;|[A-Za-z0-9\-\+]+)", r"<sup>\1</sup>", s)
    s = re.sub(r"_(&[A-Za-z0-9#]+;|[A-Za-z0-9]+)", r"<sub>\1</sub>", s)
    s = s.replace("<i></i>", "")
    return s


def latex_inline_to_html(expr: str) -> str:
    """Convert inline LaTeX math into clean HTML for PyMuPDF Story rendering."""
    return f"<i>{_latex_core_to_html(expr)}</i>"


def replace_display_math(raw: str) -> str:
    """Convert $$...$$ blocks into centered HTML equations."""
    def _sub(m: re.Match) -> str:
        inner = latex_inline_to_html(m.group(1).strip())
        return f"\n<p style='text-align:center; font-size:9.8pt; margin:7px 0;'>{inner}</p>\n"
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
      body {{ font-family: Helvetica, Arial, sans-serif; font-size: 9.2pt; line-height: 1.38; color: #111111; }}
      h1 {{ font-size: 13.8pt; color: #000000; border-bottom: 1.5px solid #000000; padding-bottom: 4px; margin-bottom: 6px; }}
      h2 {{ font-size: 11.0pt; color: #000000; margin-top: 11px; margin-bottom: 4px; }}
      h3 {{ font-size: 9.7pt; color: #111111; margin-top: 8px; margin-bottom: 3px; }}
      p {{ margin: 4px 0; }}
      ul, ol {{ margin: 4px 0 6px 18px; padding: 0; }}
      li {{ margin: 2px 0; }}
      table {{ border-collapse: collapse; width: 100%; margin: 6px 0; font-size: 8.0pt; background-color: transparent; }}
      th, td {{ border: 0.6px solid #777777; padding: 3.5px 5px; text-align: left; background-color: transparent; color: #111111; }}
      th {{ font-weight: bold; border-bottom: 1.2px solid #000000; }}
      img {{ max-width: 100%; height: auto; margin: 5px 0; }}
      code {{ font-family: Courier, monospace; font-size: 8.1pt; background-color: transparent; color: #111111; padding: 0; }}
      sub {{ font-size: 72%; vertical-align: sub; }}
      sup {{ font-size: 72%; vertical-align: super; }}
      blockquote {{ border-left: 2px solid #444444; padding-left: 8px; margin: 5px 0; color: #222222; background-color: transparent; font-size: 8.7pt; }}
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

    # Add clickable URI annotations for pinned GitHub repository & script URLs
    pinned_sha = "bc971529277cbea00bae570463a71de234b52a28"
    repo_base = f"https://github.com/aditya-projs/abu-dhabi-pv-thermal-soiling"
    uri_targets = [
        ("tree/" + pinned_sha, f"{repo_base}/tree/{pinned_sha}"),
        ("experiment_analyze.py", f"{repo_base}/blob/{pinned_sha}/Code/experiment_analyze.py"),
        ("experiment_plot.py", f"{repo_base}/blob/{pinned_sha}/Code/experiment_plot.py"),
        ("test_solar_pipeline.py", f"{repo_base}/blob/{pinned_sha}/Code/test_solar_pipeline.py"),
    ]
    added_links = 0
    for page in doc:
        for needle, uri in uri_targets:
            rects = page.search_for(needle)
            for rect in rects:
                # Avoid duplicating the exact same URI on overlapping rects
                existing = [l.get("uri") for l in page.get_links() if l.get("from") and l.get("from").intersects(rect)]
                if uri not in existing:
                    page.insert_link({"kind": pymupdf.LINK_URI, "from": rect, "uri": uri})
                    added_links += 1

    tmp_pdf = OUT_PDF.with_suffix(".pdf.tmp")
    doc.save(str(tmp_pdf), garbage=4, deflate=True)
    num_pages = len(doc)
    doc.close()
    tmp_pdf.replace(OUT_PDF)
    print(f"Compiled {OUT_PDF} ({num_pages} pages, {OUT_PDF.stat().st_size} bytes, {added_links} URI links)")


if __name__ == "__main__":
    main()
