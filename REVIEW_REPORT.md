# Photovoltaic Performance Modeling Review Report (`REVIEW_REPORT.md`)

**Manuscript:** *Annual DC Output Losses from Cell Temperature and Dust Soiling in Abu Dhabi: A Coupled pvlib Simulation Study*  
**Review Date:** 2026-12-23  
**Final Verification:** `.venv/bin/pytest Code/test_solar_pipeline.py -v` — **14/14 tests passed**; `Code/build_manuscript_pdf.py` — **12 pages, 0 raw LaTeX tokens, Figures 1–5 ordered**.

---

## 1. Summary of Tasks Completed (Tasks 1–8)

1. **Task 1 (Formatting & Process Leakage):** Fixed balanced-brace LaTeX-to-HTML math rendering in `Code/build_manuscript_pdf.py` (eliminating raw `\frac`, `\Bigl`, `\sqrt`, `\delta` in Sec. 3.1, 3.2, and 6.1), reordered Sec. 4.1/4.2 so Figures 1–5 appear in strict numeric order, deleted internal file-handling process notes in Sec. 5.3 and Abstract, and verified 1:1 parity across all 21 references.
2. **Task 2 (Dataset Confound Removed):** Separated PVGIS TMY (`POA/GHI = 1.0865`, `DHI/GHI = 33.73%`), 19 individual years of ERA5 (2005–2023 via Open-Meteo, `POA/GHI = 1.0949`, `DHI/GHI = 24.78%`), and NASA POWER 2022–2025 (adding complete 2025, `POA/GHI = 1.0000–1.0147`, `DHI/GHI = 48.83%–50.54%`, labelled strictly as an alternative-product sensitivity).
3. **Task 3 (Rainfall Verification & Parametric Reset):** Cross-checked NASA POWER `PRECTOTCORR` (`158.17 mm/yr`, `324.76 mm` in 2024) against NOAA GSOD Abu Dhabi Intl Airport (`41217099999`, 2005–2024 median `41.53 mm/yr`, `2.0 days/yr >= 5 mm`), Meteostat (`41217`), and ERA5 (`34.28 mm/yr`, `1.42 days/yr >= 5 mm`). Replaced binary reset with parametric `rain_reset_fraction` (`0.3, 0.6, 1.0`), tested light-rain cementation (`0.2–5.0 mm`), and grounded TMY 2-event count in the 20-year GSOD median (`2.0 days/yr`) while testing Jan/Mar climatological timing `(15, 74)`.
4. **Task 4 (Thermal-Dust Coupling `f`):** Introduced `dust_heat_fraction` $f \in \{0, 0.25, 0.5, 1.0\}$ (`G_therm = G_poa * [1 - (1 - f) L_dust]`) and labelled $f = 0$ as an upper bound on cooling feedback.
5. **Task 5 (Engineering Conclusions & IAM):** Added `pvlib.iam.physical` (`-2.61%`) and `pvlib.iam.ashrae` (`-2.51%`); swept tilt `0–40°` (5° steps) and azimuth `150–210°` in absolute `kWh/kWp`; replaced the linear $\gamma_{\mathrm{pdc}}$ sweep with verified commercial module datasheets (PERC `-0.35%/°C`, TOPCon `-0.30/-0.29%/°C`, HJT `-0.26%/°C`); corrected Sec. 5.2 and added explicit DC-only system boundaries.
6. **Task 6 (Monte Carlo & Analytic Taylor Uncertainty):** Ran 2,000 Monte Carlo draws across thermal model (4), $\gamma_{\mathrm{pdc}}$, GHI bias (`±5%`), soiling rate (`0.1–0.5%/d`), cleaning interval, and rain-reset fraction (`0.3–1.0`); added medians and 5th–95th percentiles to the Abstract and Sec. 4.5 alongside Taylor (1997) analytic propagation.
7. **Task 7 (Soiling Robustness & Wind Height):** Added controlled 7/15/30/60-day cleaning-interval runs for both power-law and linear models; re-verified Shah et al. (2020) Table 3 with `df = 2` 95% CIs; benchmarked against `pvlib.soiling.kimber` and `pvlib.soiling.hsu` (2023–2025 ERA5 + CAMS PM); audited Faiman (2008) and tested `10 m -> 2 m` wind-height scaling ($\alpha = 0.143, 0.20$).
8. **Task 8 (Ready-to-Run Grade 11 Experiment):** Created header-only CSV templates (`Code/experiment_templates/`), `Code/experiment_analyze.py`, and `Code/experiment_plot.py`, added a measurement-vs-model comparison protocol in Sec. 6.1, and verified end-to-end execution in `pytest` without inventing field data.

---

## 2. Every Number That Changed (Old vs. New)

| Item | Old Value | New Value | Reason / Context |
|---|---|---|---|
| **PVGIS TMY baseline** (Faiman, no IAM, `f=0`) | Clean `6.67%` (`2216.81 kWh/kWp`); Low `2.18%` / `8.85%`; Mid `3.84%` / `10.51%`; High `31.40%` / `38.07%` | **Unchanged** for direct comparability; now accompanied by MC medians & 5th–95th percentiles (e.g., Temp `8.02% [5.62–10.83%]`, High incr. `33.51% [15.52–40.60%]`) | Baseline retained transparently; uncertainty & IAM reported explicitly. |
| **NASA POWER 2022–2024 vs. 2022–2025** | Annualized `2008.91 kWh/m²` GHI, `195.96 mm/yr`; 2024 GHI `1989.22 kWh/m²` | Annualized `2009.85 kWh/m²` GHI, `158.17 mm/yr`; 2024 GHI `1994.67 kWh/m²` (`POA 2018.25` unchanged); added 2025 (`2012.70 kWh/m²` GHI, `44.69 mm`, `37.61%` High dust) | Re-fetched NASA POWER through 2025 (`abudhabi_nasa_power_2022_2025.csv`); NASA reprocessed 2024 GHI slightly (+5.45 kWh/m²). |
| **Inter-annual variability** | NASA 2022–2024 High dust `10.34%–35.79%` (confounded with product diff.) | **ERA5 2005–2023 (19 yr):** Temp `7.41% ± 0.16%` (`7.18%–7.73%`), Middle `3.68%` (`3.47%–3.83%`), High `33.41%` (`22.33%–39.35%`) | Separated genuine 19-year climate spread from NASA POWER product confound. |
| **2024 High-dust annual loss** | `10.34%` (NASA `PRECTOTCORR`, `324.76 mm`, 10 days $\ge 5$ mm) | **`22.06%–22.11%`** across NOAA GSOD (`229.87 mm`, 8d), Meteostat (`219.50 mm`, 6d), and ERA5 (`189.40 mm`, 5d); 2022–2025 range becomes **`22.06%–38.96%`** | Independent airport gauge & ERA5 records correct NASA POWER's 2024 wet bias. |
| **Thermal-dust interaction** | `-0.29%`, `-0.51%`, `-3.67%` (implicit `f=0`) | Labelled as `f=0` **cooling upper bound**; at `f = 0.25 / 0.50 / 1.0`: Low `-0.26 / -0.23 / -0.16%`, Mid `-0.46 / -0.40 / -0.30%`, High `-3.44 / -3.20 / -2.72%` | Separates physical glass cooling from multiplicative algebraic product. |
| **IAM optical correction** | Not modeled (`0%`) | `physical` IAM: `-2.61%` (`2159.02` vs `2216.81 kWh/kWp`); `ashrae`: `-2.51%` (`2161.12 kWh/kWp`) | Omitting front-glass Fresnel reflection overstates DC yield by 2.5%–2.6%. |
| **Engineering sweep (Sec. 5.2)** | "Module selection matters more than tilt" (based on `6.65%` vs `6.64%` temp loss at 15° vs 30°) | **In absolute `kWh/kWp` (with IAM):** Tilt `0° -> 25°` adds **`+174.58 kWh/kWp`** (`1985.04 -> 2159.62`); PERC (`-0.35%/°C`) -> HJT (`-0.26%/°C`) adds **`+39.22 kWh/kWp`** (`2159.02 -> 2198.24`); within `15°–30°` tilt spread is `30.26 kWh/kWp` | Percentage-only comparison was misleading; tilt gain from flat exceeds module class gain by >4×, though HJT rivals small tilt shifts near 24°. |
| **Faiman 2 m wind-height check** | `6.67%` temp loss (`44.06 °C` POA-weighted $T_{\mathrm{cell}}$, 10 m wind) | `7.24%` (`45.68 °C`, $\alpha=0.143$) and `7.46%` (`46.33 °C`, $\alpha=0.20$) on PVGIS TMY; `7.44% -> 7.98%–8.20%` on ERA5 2023 | 10 m reanalysis wind overcools Faiman (calibrated at module height) by ~1.6–2.3 °C. |

---

## 3. `UNVERIFIED` Items and Exact User Reproduction Steps

1. **PVGIS-SARAH3 + ERA5 Multi-Year Hourly Series (`seriescalc`, 2005–2023) — `UNVERIFIED`:**
   - **Why:** Live requests on 2026-12-23 to `https://re.jrc.ec.europa.eu/api/v5_3/seriescalc`, `v5_2/seriescalc`, and `seriescalc` (as well as `/tmy`) all returned HTTP 200 with an HTML maintenance page: *"This service is temporarily unavailable until 4 January."*
   - **Interim Mitigation:** Downloaded complete 2005–2023 hourly **ERA5** data via Open-Meteo (`Data/abudhabi_era5_2005_2025.csv`) to quantify 19-year inter-annual variability without using PVGIS-SARAH3 satellite series.
   - **Exact Steps to Verify After 4 January:**
     ```bash
     cd /Users/adi/Documents/PhysicsResearch/04_Solar_Panel_Efficiency
     .venv/bin/python Code/fetch_weather.py
     .venv/bin/python Code/run_analysis.py
     .venv/bin/pytest Code/test_solar_pipeline.py -v
     ```
     (`fetch_pvgis_hourly_series(2005, 2023)` in `Code/fetch_weather.py` will automatically detect that the maintenance notice has cleared and save `Data/abudhabi_pvgis_sarah3_2005_2023.csv`.)

2. **Local Abu Dhabi Ground-Truth Pyranometer Series (Monthly GHI/DNI/DHI Bias) — `UNVERIFIED`:**
   - **Why:** Public UAE NCM API (`data.ncm.ae`) failed DNS resolution, no Abu Dhabi/Masdar BSRN dataset was openly downloadable, and Mokhtar et al. (2010) provides 2008 annual totals (~2044 kWh/m² GHI, ~1800 kWh/m² DNI) rather than an open monthly GHI/DNI/DHI validation series.
   - **Action Needed:** If institutional NCM or Masdar pyranometer CSVs are obtained later, place them in `Data/` and compute monthly MBE/RMSE against PVGIS TMY, ERA5, and NASA POWER.

---

## 4. Remaining Weaknesses & Limitations

- **High-dust scenario remains assumption-driven:** Even with verified NOAA GSOD/Meteostat airport rainfall and parametric `rain_reset_fraction`, the `0.30%/day` constant linear accumulation rate is an IEA-PVPS benchmark assumption rather than a coastal Abu Dhabi field measurement.
- **No field IV-curve or local PM validation yet:** Local Grade 11 matched-panel measurements remain to be collected using `Code/experiment_templates/` and `Code/experiment_analyze.py`; `pvlib.soiling.hsu` used coarse CAMS reanalysis PM rather than a local dust monitor.
- **DC-only module boundary:** Inverter efficiency/clipping, DC/AC cabling, module mismatch, LID/PID degradation, and spectral mismatch are outside the current PVWatts v5 DC scope.
