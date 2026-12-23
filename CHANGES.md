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

---

## Task 2 — Remove the Dataset Confound (Sections 2, 4.4, 5.1)

### 1. `Code/fetch_weather.py` (ERA5 2005–2025, NASA POWER 2022–2025, PVGIS `seriescalc` check)
- **Old text:** Fetched only PVGIS TMY and NASA POWER 2022–2024 (`fetch_nasa_power(2022, 2024)`).
- **New text:** Added `fetch_pvgis_hourly_series(2005, 2023)` (detects JRC maintenance HTML until Jan 4 and records `UNVERIFIED`), `fetch_era5_openmeteo(2005, 2025)` (184,080 hourly rows via Open-Meteo), and extended `fetch_nasa_power(2022, 2025)` (35,064 rows including complete 2025).
- **Reason:** Separate product-level diffuse-fraction differences from genuine multi-year inter-annual variability and add complete 2025 NASA POWER data.

### 2. `Code/pv_models.py` & `Code/run_analysis.py` (Timestamp alignment, ERA5 inter-annual, transposition gain)
- **Old text:** Conflated PVGIS TMY with NASA POWER 2022–2024 in Figure 5 and `dataset_and_interannual_comparison`; did not compute `POA/GHI` transposition gain or preceding-hour `-30 min` midpoint alignment for ERA5.
- **New text:** Added `solar_time_offset_minutes` to `compute_poa_irradiance`, ran all 19 individual ERA5 years (2005–2023) to produce `Results/era5_interannual_2005_2023.csv` (mean temp loss `7.41% ± 0.16%`, range `7.18%–7.73%`; High dust `22.33%–39.35%`), generated `Results/dataset_comparison.csv` with `transposition_gain_poa_ghi` (`1.0865` PVGIS TMY, `1.0949` ERA5, `1.0000–1.0147` NASA POWER), and updated Figure 5(a) to separate ERA5 inter-annual spread from NASA POWER alternative-product runs.
- **Reason:** Explain the `POA/GHI` gap physically via `DHI/GHI` (`33.73%` PVGIS TMY, `24.78%` ERA5 vs. `48.83%–50.54%` NASA POWER) and eliminate the dataset confound.

### 3. `Notes/manuscript.md` (Abstract, Sections 2, 4.4, 5.1, 5.3, 7)
- **Old text:** Treated NASA POWER 2022–2024 as inter-annual variability alongside PVGIS TMY; reported old 2024 GHI (`1989.22 kWh/m²`); lacked transposition-gain comparison and ground-truth search statement.
- **New text:** Added Table 2.1 with `DHI/GHI` and `POA/GHI` across PVGIS TMY, ERA5 2005–2023, and NASA POWER 2022–2025 (updating NASA 2024 GHI to `1994.67 kWh/m²` and adding 2025 `2012.70 kWh/m²`, High dust `37.61%`); added ground-truth availability check (no open monthly/hourly pyranometer time series available; Mokhtar et al., 2010 cited for historical annual context); marked PVGIS-SARAH3 `seriescalc` 2005–2023 as `UNVERIFIED` pending JRC API reopening.
- **Reason:** Full methodological separation of data-product vs. inter-annual climate variability and transparent reporting of unverified/unavailable sources.

### 4. `Code/test_solar_pipeline.py`
- **Old text:** Checked 2022–2024 NASA POWER only.
- **New text:** Updated `test_saved_weather_data_integrity` for 2022–2025 NASA POWER + 2005–2025 ERA5, and added `test_transposition_gain_and_era5_interannual_outputs` (9 tests passing).
- **Reason:** Verify new multi-year datasets and transposition-gain invariants.
