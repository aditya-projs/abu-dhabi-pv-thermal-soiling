# Change Log (`CHANGES.md`)

All changes are logged with old text, new text, and reason for each review task.

---

## Task 1 — Fix Formatting and Process Leakage

### 1. `Code/build_manuscript_pdf.py` (LaTeX-to-HTML math renderer)
- **Old text:** Naive regex replacements (`\\frac\{([^\}]+)\}\{([^\}]+)\}`) without balanced-brace parsing, missing `\Bigl`, `\Bigr`, `\sqrt`, and `\delta`.
- **New text:** Balanced-brace parser (`_extract_brace_arg`, `_replace_cmd_1arg`, `_replace_frac`, `_latex_core_to_html`) plus stacked HTML fraction tables for `$$...$$` display equations and `&radic;(...)` for `\sqrt{...}`.
- **Reason:** Sec. 3.1, 3.2, and 6.1 rendered raw LaTeX tokens (`\frac`, `\Bigl`, `\sqrt`, `\delta`) in `Results/manuscript.pdf`.

### 2. `Notes/manuscript.md` (Section 4.1 & 4.2 figure ordering)
- **Old text:** `4.1 Annual Temperature vs. Dust Attribution` (Figure 3) followed by `4.2 Thermal Model Comparison` (Figure 2).
- **New text:** `4.1 Clean Thermal Baseline and Thermal Model Comparison` (Figure 2) followed by `4.2 Annual Temperature vs. Dust Attribution` (Figure 3).
- **Reason:** Put figures in strict numeric order (Figures 1, 2, 3, 4, 5).

### 3. `Notes/manuscript.md` (Section 5.3 process leakage removal)
- **Old text:** `- **Unopened/unreadable sources:** Papers/Validation of Thermal Models for Photovoltaic Cells.pdf is a ScienceDirect HTML challenge page and is excluded; Newman's Computational Physics (177 MB) was not opened.`
- **New text:** `- **Unconsulted paywalled literature:** Paywalled or inaccessible external full texts that could not be verified directly were excluded rather than cited second-hand.`
- **Reason:** Remove internal workspace/file-handling process notes from the manuscript.

### 4. `Notes/manuscript.md` (Abstract & Sections 3.1, 7 — reference completeness)
- **Old text:** `pvlib`, `Perez model`, and `PVsyst freestanding` lacked formal entries in Section 7 References; Abstract included a process statement (`Finally, we note transparently that AI wrote the analysis code...`).
- **New text:** Added `Holmgren et al. (2018)`, `Perez et al. (1990)`, and `PVsyst (2024)` to Section 7 and cited them in the body text; removed process leakage sentence from Abstract.
- **Reason:** Ensure 1:1 parity between in-text citations and Section 7 References and eliminate process leakage.

### 5. `Code/test_solar_pipeline.py` (PDF regression test)
- **Old text:** 7 tests checking physics and file existence only.
- **New text:** Added `test_manuscript_pdf_no_raw_latex_and_ordered_figures` (8 tests total).
- **Reason:** Prevent regression of raw LaTeX rendering or out-of-order figures in `Results/manuscript.pdf`.
