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

---

## Task 3 — Verify and Fix the Rainfall Input

### 1. `Code/fetch_weather.py` (Abu Dhabi International Airport WMO 41217 station precipitation)
- **Old text:** Only NASA POWER `PRECTOTCORR` was used for daily precipitation.
- **New text:** Added `fetch_noaa_gsod_precip(2005, 2025)` (station `41217099999`, 2005–2024 complete years mean `55.44 mm/yr`, median `41.53 mm/yr`, `2.35 days/yr >= 5 mm`, median `2.0`) and `fetch_meteostat_daily(2005, 2025)` (station `41217`), plus `ERA5` precipitation (`34.28 mm/yr`, `1.42 days/yr >= 5 mm`).
- **Reason:** Cross-check NASA POWER's high rainfall (`158.17 mm/yr`, `324.76 mm` in 2024) against independent station and reanalysis records.

### 2. `Code/pv_models.py` & `Code/run_analysis.py` (Parametric rain reset & cementation)
- **Old text:** Binary reset (`>= 5 mm` resets `days_since_clean = 0`); TMY rain days `(35, 340)` asserted without climatological justification.
- **New text:** Added `rain_reset_fraction` (`0.3, 0.6, 1.0`), `cementation_penalty_frac` (`+0.5%` on light rain `0.2–5.0 mm`), and `tmy_rain_days` to `build_soiling_loss_series`. Generated `Results/rainfall_sensitivity.csv` and `Results/rainfall_reset_parametric.csv`. Re-running 2024 with ERA5 (`22.10%`), NOAA GSOD (`22.06%`), and Meteostat (`22.08%`) corrects NASA POWER's `10.34%` wet outlier, shifting the 2022–2025 High-dust range from `10.34%–37.61%` to `22.06%–38.96%`. Justified 2 rain events/yr from the 20-year GSOD median (`2.0 days/yr >= 5 mm`) and compared Day `(35, 340)` (`31.40%`) against climatological Jan/Mar Days `(15, 74)` (`29.50%` at `f_reset=1.0`).
- **Reason:** Replace the binary wash rule with a physically parametric one and isolate rainfall-dataset uncertainty.

### 3. `Code/test_solar_pipeline.py` & `Notes/manuscript.md`
- **Old text:** High-dust NASA range stated as `10.34%–35.79%`; no parametric reset or station rain checks.
- **New text:** Updated Sec. 2, 3.3, 4.4, 5.1, 7, and Appendix B; added `test_parametric_rain_reset_monotonicity_and_station_outputs` (10 tests passing).
- **Reason:** Document independent rainfall validation, partial wash sensitivity, and climatological grounding of TMY rain frequency.

---

## Task 4 — Make the Thermal-Dust Coupling Physically Defensible (Sec. 3.2 and 4.1/4.2)

### 1. `Code/pv_models.py` (`simulate_dc_output`)
- **Old text:** Lowered thermal irradiance unconditionally by full `soiling_loss` (`g_eff_soiled = poa_global * (1 - soiling_loss)`).
- **New text:** Added `dust_heat_fraction: float = 0.0` (`f in [0, 1]`), defining `g_therm_soiled = poa_global * (1 - (1 - f) * soiling_loss)`.
- **Reason:** Account for absorbed dust/glass heating rather than assuming 100% reflection; `f = 0` is explicitly an upper bound on cooling feedback.

### 2. `Code/run_analysis.py` & `Results/thermal_dust_coupling.csv`
- **Old text:** Only reported `f = 0` (`-0.29%`, `-0.51%`, `-3.67%`).
- **New text:** Swept `f = 0, 0.25, 0.5, 1.0` across Low, Middle, and High dust on PVGIS TMY: interaction shifts from `-0.29% / -0.51% / -3.67%` (`f = 0`, cooling upper bound) to `-0.16% / -0.30% / -2.72%` (`f = 1`, zero cooling feedback, multiplicative product only).
- **Reason:** Quantify and separate physical cooling feedback from the algebraic multiplicative cross-term.

### 3. `Notes/manuscript.md` & `Code/test_solar_pipeline.py`
- **Old text:** Stated negative interaction without `f` parameter or upper-bound qualification.
- **New text:** Added `G_therm,soiled` equation in Sec. 3.2, `f = 0..1` sensitivity table in Sec. 4.2, and `f = 0` / `0.5` / `1.0` assertions in `test_dust_thermal_coupling_sign` (10/10 passing).
- **Reason:** Physically defensible thermal-dust coupling model and verification.

---

## Task 5 — Fix the Engineering Conclusions (Sec. 5.2)

### 1. `Code/pv_models.py` (`compute_poa_irradiance` IAM support)
- **Old text:** Only computed unadjusted `poa_global` without front-glass incidence-angle reflection losses.
- **New text:** Added `iam_model` (`"physical"` via `pvlib.iam.physical` + `marion_diffuse`, or `"ashrae"` via `pvlib.iam.ashrae` + `marion_diffuse`) computing `aoi` and `poa_effective`.
- **Reason:** Quantify optical reflection losses (~2.51% ashrae, ~2.61% physical) that an unadjusted POA model overstates.

### 2. `Code/run_analysis.py` (Commercial module classes, tilt 0–40°, azimuth 150–210°, IAM comparison)
- **Old text:** Linear `gamma_pdc` sweep (`-0.0025` to `-0.0045 /C`) and percentage-only tilt comparison (`15` vs `30 deg`).
- **New text:** Replaced linear `gamma` sweep with datasheet-verified module classes (`PERC -0.35%/C`, `TOPCon -0.30%/C` / `-0.29%/C`, `HJT -0.26%/C`), added `Results/iam_comparison.csv`, and added `Results/engineering_geometry_module_sweep.csv` comparing absolute `kWh/kWp` across tilts `0–40 deg` (5° steps: `1985.04` at 0° to peak `2159.62` at 25°, `+174.58 kWh/kWp`), azimuth `150–210 deg` (`2098.86–2163.04 kWh/kWp`), and module technologies (`2159.02` PERC vs `2198.24 kWh/kWp` HJT, `+39.22 kWh/kWp`).
- **Reason:** Correct the misleading percentage-only claim so tilt vs. module selection is evaluated in absolute energy yield (`kWh/kWp`).

### 3. `Notes/manuscript.md` & `Code/test_solar_pipeline.py`
- **Old text:** Claimed "module selection matters more than tilt" based on temperature-loss `%`; omitted IAM and system-level loss boundaries.
- **New text:** Reframed Sec. 5.2 in absolute `kWh/kWp` (0°->25° tilt gives `+174.58 kWh/kWp`, >4× the `+39.22 kWh/kWp` PERC->HJT gain, while inside 15°–30° tilt HJT rivals fine tilt tuning); added datasheet citations (`LONGi Solar, 2021`; `JinkoSolar, 2023`; `Huasun Energy, 2023`) opened directly; explicitly stated DC specific yield excludes inverter, wiring, mismatch, degradation, and spectral losses; added `test_iam_and_engineering_sweep_physics` (11/11 passing).
- **Reason:** Physically rigorous engineering takeaways and explicit system boundaries.

---

## Task 6 — Add Uncertainty to the Headline Numbers

### 1. `Code/run_analysis.py` (2,000-draw Monte Carlo + Analytic Taylor Propagation)
- **Old text:** Point-estimate headline losses only (`6.67%` thermal; `2.18%`, `3.84%`, `31.40%` incremental dust).
- **New text:** Added 2,000-draw Monte Carlo (`seed=42`) over thermal model choice (4 models), `gamma_pdc` (`[-0.0045, -0.0026] /C`), GHI bias (`+/-5%`), soiling rate (`0.1–0.5 %/day`), cleaning interval, and rain-reset fraction (`0.3–1.0`), plus `Results/monte_carlo_uncertainty.csv` and analytic Taylor (1997) error propagation (`sigma_LT = 1.48%` vs MC SD `1.59%`; `sigma_L_mid = 1.94%` vs MC SD `1.62%`).
- **Reason:** Attach formal medians and 5th–95th percentile intervals to every headline loss metric.

### 2. `Notes/manuscript.md` & `Code/test_solar_pipeline.py`
- **Old text:** Abstract and Results reported point estimates without uncertainty percentiles.
- **New text:** Added Monte Carlo medians and 5th–95th percentiles to the Abstract (`temp 8.02% [5.62–10.83%]`, `Low incr 2.09% [1.51–2.65%]`, `Middle incr 3.59% [1.36–6.76%]`, `High incr 33.51% [15.52–40.60%]`) and new Section 4.5 with Taylor-propagation equations; added `test_monte_carlo_uncertainty_ordering_and_bounds` (12/12 passing).
- **Reason:** Quantify parametric and structural uncertainty across all headline results.

---

## Task 7 — Strengthen the Soiling Scenarios

### 1. `Code/fetch_weather.py` (Open-Meteo CAMS PM2.5/PM10 2023–2025)
- **Old text:** No particulate matter (`pm2_5`, `pm10`) data fetched.
- **New text:** Added `fetch_openmeteo_air_quality(2023, 2025)` saving 26,304 hourly CAMS rows (`pm2_5` mean `38.3 ug/m3`, `pm10` mean `92.1 ug/m3`, 0 NaNs).
- **Reason:** Enable `pvlib.soiling.hsu` comparison against our linear/power-law scenarios.

### 2. `Code/pv_models.py` & `Code/run_analysis.py` (Controlled intervals, Shah CI, `pvlib.soiling`, Faiman wind height)
- **Old text:** Low and Middle differed in both source and functional form; no parameter CI on Shah (2020); no `pvlib.soiling` comparison; 10 m wind passed unadjusted to Faiman (2008).
- **New text:**
  - Controlled interval sweep (`Results/soiling_interval_controlled.csv`): evaluated both power-law and linear (0.30%/d) at 7, 15, 30, and 60 days (`1.26%–5.42%` power-law vs `0.80%–7.82%` linear).
  - Shah et al. (2020) Table 3 re-verified (`3, 5, 7, 13%` at `10, 20, 30, 90 d`) with `df = 2` Student-$t$ 95% CIs (`fit_shah2020_power_law_with_ci`: `a = 0.00782 +/- 0.00114`, `b = 0.6262 +/- 0.0355`, day-15 = `4.26% [3.28%–5.25%]`).
  - `pvlib.soiling` benchmark (`Results/pvlib_soiling_comparison.csv`): `kimber` (`33.17%, 19.60%, 36.97%` rain-only; `2.72%–3.62%` 30-d wash) and `hsu` (`9.86%–12.38%` using CAMS PM).
  - Faiman (2008) wind-height audit (`Results/wind_height_sensitivity.csv`): `scale_wind_speed_height` (`10 m -> 2 m`, `alpha = 0.143, 0.20`) raises PVGIS TMY POA-weighted `T_cell` from `44.06 C` to `45.68–46.33 C` and clean thermal loss from `6.67%` to `7.24%–7.46%`.
- **Reason:** Isolate cleaning-interval vs functional-form effects, quantify small-sample fit uncertainty, benchmark against standard `pvlib` soiling models, and test the 10 m vs module-height wind convention.

### 3. `Notes/manuscript.md` & `Code/test_solar_pipeline.py`
- **Old text:** Did not discuss Shah fit uncertainty, `kimber`/`hsu`, or Faiman wind-height correction.
- **New text:** Updated Sec. 3.1, 3.3, 5.3, 7, and added Sec. 4.6; added `test_controlled_soiling_intervals_and_wind_height` (13/13 passing).
- **Reason:** Complete empirical and methodological robustness checks for soiling and thermal modeling.

---

## Task 8 — Turn the Experiment Proposal into Data (Sec. 6)

### 1. `Code/experiment_templates/` (Header-only CSV templates)
- **Old text:** Protocol existed only as prose in `Notes/experiment_plan.md` and Sec. 6.
- **New text:** Created header-only `Code/experiment_templates/soiling_trial_template.csv` and `Code/experiment_templates/thermal_sweep_template.csv` (0 data rows; zero invented data).
- **Reason:** Provide ready-to-log field spreadsheets with explicit timestamps, voltages, currents, backsheet temperatures, and sky/rain notes.

### 2. `Code/experiment_analyze.py` & `Code/experiment_plot.py`
- **Old text:** No analysis or plotting code existed for the Grade 11 experiment.
- **New text:** Created `experiment_analyze.py` (quadrature uncertainty propagation, temperature-normalized $SR(t)$, linear + power-law fits with 95% CIs, and least-squares $\gamma_P$ & $\beta_{V_{\mathrm{oc}}}$ regression) and `experiment_plot.py` (plots measured $1 - SR(t)$ and $P/P(25\,^\circ\text{C})$ directly against modeled curves).
- **Reason:** Make the supervised low-voltage experiment immediately runnable once field readings are collected.

### 3. `Notes/manuscript.md` & `Code/test_solar_pipeline.py`
- **Old text:** Sec. 6 lacked scripts, templates, and a formal measurement-to-model comparison protocol; Appendix A listed 7 tests.
- **New text:** Updated Sec. 6.1 with template/script usage and quantitative model-comparison criteria (temperature-normalizing Panel B and testing 95% CI overlap / dimensionless discrepancy); updated Appendix A manifest to 14 tests and all new Result CSVs; added `test_experiment_templates_and_scripts_end_to_end` using `tmp_path` synthetic checks (14/14 passing).
- **Reason:** Complete reproducibility and end-to-end verification without inventing field data.

---

## Round 2 Review Improvements

### 1. Re-baseline to `pvlib.iam.physical` + 2 m Wind-Corrected Faiman (`Code/run_analysis.py`, `Notes/manuscript.md`)
- **Old text:** Primary PVGIS TMY baseline had no IAM (`2375.31 kWh/m²` POA) and 10 m wind passed unadjusted to Faiman (2008) (`6.67%` clean thermal loss; `2.18%`, `3.84%`, `31.40%` incremental dust). Abstract led with single Faiman `6.67%` value; Sec. 5.1 stated thermal losses were "tightly bounded".
- **New text:** Primary baseline uses `pvlib.iam.physical` + Marion (2017) diffuse IAM (`2311.53 kWh/m²` effective POA) and 2 m height-corrected wind ($\alpha = 0.143$) for Faiman (2008) per `pvlib` v0.16.2 docs (`7.16%` clean thermal loss, `2146.12 kWh/kWp`; `2.16%`, `3.80%`, `31.13%` incremental dust; `Results/baseline_comparison.csv` and `Results/thermal_model_all_scenarios.csv` show both 2 m and 10 m Faiman plus all 4 thermal models across all 4 scenarios). Faiman (2008) primary full text is paywalled so its original anemometer height is marked `UNVERIFIED`. Abstract shortened to 161 words leading with multi-model range (`7.16%–8.82%`, `6.60%` unadjusted 10 m) and Monte Carlo intervals, and front-matter AI-Use Disclosure restored. Sec. 5.1 rewritten to show structural model spread (`1.66–2.22 pp`) exceeds 19-year inter-annual climate spread (`0.56 pp`, `7.68%–8.24%`).
- **Reason:** Eliminate unadjusted optical reflection and wind-height biases, reflect full structural model uncertainty upfront, and satisfy abstract length and AI-disclosure requirements.

### 2. Ground Comparison (Mokhtar et al., 2010), Asymmetric Monte Carlo, and -7% GHI Sensitivity (`Code/run_analysis.py`, `Notes/manuscript.md`)
- **Old text:** No ground-truth GHI/DNI table; symmetric `±5%` GHI bias in Monte Carlo (`temp 8.02% [5.62%–10.83%]`).
- **New text:** Added Table 2.2 and `Results/ground_comparison_mokhtar2010.csv` comparing PVGIS TMY (`+6.96%` GHI, `+16.59%` DNI), ERA5 2008 (`+8.77%` GHI, `+41.05%` DNI), ERA5 2005–2023 mean (`+7.69%` GHI, `+39.33%` DNI, `24.78%` diffuse fraction), and NASA POWER (`-1.60%` GHI, `-27.40%` DNI) against Mokhtar et al. (2010; *Applied Energy* 87, 3766–3778, 2008 Mirfa/Abu Dhabi ground values: `2044 kWh/m²` GHI, `1800 kWh/m²` DNI). Replaced symmetric `±5%` Monte Carlo GHI bias with asymmetric `-10%` to `+5%` (`Uniform(0.90, 1.05)`) on the IAM-on baseline (`temp 7.96% [5.78%–10.51%]`, Low incr. `2.09% [1.51%–2.66%]`, Middle incr. `3.61% [1.37%–6.76%]`, High incr. `33.55% [15.59%–40.71%]`), and added `Results/ghi_bias_minus7pct_sensitivity.csv` (`-141.59 kWh/kWp` Clean at `-7%` GHI).
- **Reason:** Ground GHI/DNI uncertainty in published Abu Dhabi observations and capture asymmetric upper-bias risk.

### 3. 19-Year Inter-Annual Dust with NOAA GSOD Station 41217 Rain (`Code/run_analysis.py`, `Notes/manuscript.md`)
- **Old text:** 2005–2023 ERA5 inter-annual dust runs used ERA5 precipitation (`High 22.33%–39.35%`).
- **New text:** Re-ran 2005–2023 (and 2005–2024) using NOAA GSOD station `41217099999` daily precipitation (`Results/era5_interannual_2005_2023.csv`, `Results/era5_gsod_interannual_2005_2024.csv`), giving Middle `3.39%–3.79%` and High `16.90%–39.03%` (mean `31.36%`, SD `7.30 pp`), with ERA5 rain (`22.14%–39.03%`) retained as sensitivity.
- **Reason:** Use actual airport rain-gauge observations instead of reanalysis precipitation for multi-year dust-soiling variability.

### 4. Leap-Year GHI Fix, PDF Math Cleanup, Covariance Explanation, and Citations (`Code/fetch_weather.py`, `Code/build_manuscript_pdf.py`, `Code/test_solar_pipeline.py`, `Notes/manuscript.md`)
- **Old text:** `summarize_dataset` divided 2024's 8784 leap-year hours by 8760 (`1989.22` vs true `1994.67 kWh/m²`); PDF leaked `\cos`, `arrow` (from `\leftarrow`), `\overline`, `\bar`, `\hat`, `\sum`, and wrapped display fractions across multiple lines; POA gap lacked explicit denominators; `f=1` interaction lacked seasonal covariance decomposition; references omitted SARAH-3, ERA5, NASA POWER, Open-Meteo, CAMS, Marion, and datasheet versions.
- **New text:** Fixed leap-year divisor in `fetch_weather.py`; fixed `build_manuscript_pdf.py` (clean centered equations, `\leftarrow` before `\left`, `\cos`, `\sum`, `\overline`, `\bar`, `\hat`, `sub`/`sup` CSS) and strengthened `test_manuscript_pdf_no_raw_latex_and_ordered_figures` (checking `\`, `arrow`, `\bar`, `\hat`, `\overline`, `\cos`, Abstract `<= 200` words); added `annual_mean_product_pct` (`-2.51%`) vs actual `f=1` interaction (`-2.89%`, `-0.38 pp` seasonal covariance in High dust); specified POA gap denominators (`15.06%` rel. to PVGIS, `17.73%` rel. to NASA with IAM); added verified citations (`Huld et al., 2012`; `Pfeifroth et al., 2024`; `Hersbach et al., 2020`; `NASA POWER Project, 2025`; `Zippenfenig, 2023`; `Inness et al., 2019`; `Marion, 2017`; exact LONGi `20220810V16 G2`, Jinko `JKM580-605N-72HL4-(V)-F8-EN`, Huasun `G12-132-DS_EN`, CSI `V1.4_EN` datasheets); all 15 tests passing.
- **Reason:** Eliminate remaining rendering/data inconsistencies and document every external model/dataset/datasheet version cleanly.
