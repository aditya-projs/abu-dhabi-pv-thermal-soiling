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
    # Strip sizing delimiters before other substitutions
    for delim in [r"\Bigl", r"\Bigr", r"\bigl", r"\bigr", r"\left", r"\right"]:
        s = s.replace(delim, "")

    token_map = [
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

    # Balanced-brace commands (inside-out / recursive)
    s = _replace_cmd_1arg(s, "text", lambda a: f"</i><span style='font-style:normal;'>{_latex_core_to_html(a)}</span><i>")
    s = _replace_cmd_1arg(s, "mathrm", lambda a: f"</i><span style='font-style:normal;'>{_latex_core_to_html(a)}</span><i>")
    s = _replace_cmd_1arg(s, "mathbf", lambda a: f"<b>{_latex_core_to_html(a)}</b>")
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

    s = re.sub(r"\^([A-Za-z0-9\-\+]+)", r"<sup>\1</sup>", s)
    s = re.sub(r"_([A-Za-z0-9]+)", r"<sub>\1</sub>", s)
    s = s.replace("<i></i>", "")
    return s


def latex_inline_to_html(expr: str) -> str:
    """Convert inline LaTeX math into clean HTML for PyMuPDF Story rendering."""
    return f"<i>{_latex_core_to_html(expr)}</i>"


def replace_display_math(raw: str) -> str:
    """Convert $$...$$ blocks into centered HTML equations (with stacked fractions)."""
    def _sub(m: re.Match) -> str:
        expr = m.group(1).strip()
        if r"\frac" in expr:
            frac_slots: list[str] = []
            s = expr
            out: list[str] = []
            i = 0
            while i < len(s):
                if s.startswith(r"\frac", i):
                    p1 = _extract_brace_arg(s, i + len(r"\frac"))
                    if p1 is not None:
                        num, mid = p1
                        p2 = _extract_brace_arg(s, mid)
                        if p2 is not None:
                            den, nxt = p2
                            num_h = _latex_core_to_html(num)
                            den_h = _latex_core_to_html(den)
                            slot = (
                                "</i></td>"
                                "<td style='border:none; padding:0 3px; vertical-align:middle;'>"
                                "<table style='border-collapse:collapse; margin:0; width:auto;'>"
                                f"<tr><td style='border:none; border-bottom:1px solid #1a1a1a; text-align:center; padding:1px 6px;'><i>{num_h}</i></td></tr>"
                                f"<tr><td style='border:none; text-align:center; padding:1px 6px;'><i>{den_h}</i></td></tr>"
                                "</table>"
                                "</td>"
                                "<td style='border:none; vertical-align:middle; padding:0 3px;'><i>"
                            )
                            idx = len(frac_slots)
                            frac_slots.append(slot)
                            out.append(f"@@DFRAC{idx}@@")
                            i = nxt
                            continue
                out.append(s[i])
                i += 1
            converted = _latex_core_to_html("".join(out))
            for idx, slot in enumerate(frac_slots):
                converted = converted.replace(f"@@DFRAC{idx}@@", slot)
            return (
                "\n<table style='margin:6px auto; border-collapse:collapse; width:auto; font-size:9.8pt;'>"
                f"<tr><td style='border:none; vertical-align:middle; padding:0 3px;'><i>{converted}</i></td></tr>"
                "</table>\n"
            )
        inner = latex_inline_to_html(expr)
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
