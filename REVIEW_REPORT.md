# Photovoltaic Performance Modeling Review Report (`REVIEW_REPORT.md`)

**Manuscript:** *Annual DC Output Losses from Cell Temperature and Dust Soiling in Abu Dhabi: A Coupled pvlib Simulation Study*  
**Review Date:** 2026-12-23 (Round 1 + Round 2 Complete)  
**Final Verification:** `.venv/bin/pytest Code/test_solar_pipeline.py -v` — **15/15 tests passed**; `Code/build_manuscript_pdf.py` — **13 pages, 0 raw LaTeX tokens, Figures 1–5 ordered, Abstract 161 words ($\le 200$)**.

---

## 1. Summary of Round 1 & Round 2 Improvements

- **Round 1 (Tasks 1–8):** Fixed PDF LaTeX rendering and figure ordering (1–5), removed process leakage, separated ERA5 2005–2023 inter-annual variability from NASA POWER 2022–2025 alternative-product runs, cross-validated rainfall against NOAA GSOD `41217099999` and Meteostat `41217`, added parametric rain reset + cementation, introduced dust-heating fraction $f \in [0, 1]$, added IAM + absolute `kWh/kWp` tilt/azimuth sweeps + commercial module datasheets, ran 2,000-draw Monte Carlo + Taylor propagation, benchmarked `pvlib.soiling.kimber` & `hsu`, audited Faiman wind height, and created ready-to-run Grade 11 experiment templates/scripts.
- **Round 2 (Items 1–7):**
  1. Re-baselined primary simulation to **`pvlib.iam.physical`** + Marion (2017) diffuse IAM and **2 m wind-height-corrected Faiman** ($\alpha = 0.143$), while displaying unadjusted 10 m Faiman and all 4 thermal models across all 4 dust scenarios side by side (`Results/baseline_comparison.csv`, `Results/thermal_model_all_scenarios.csv`). Rewrote Sec. 5.1 to highlight that structural model spread (1.66–2.22 pp) exceeds 19-year inter-annual spread (0.56 pp), removing "tightly bounded".
  2. Tabulated PVGIS TMY, ERA5 (2008 & 2005–2023), and NASA POWER against **Mokhtar et al. (2010)** 2008 Mirfa/Abu Dhabi ground values (`2044 kWh/m²` GHI, `1800 kWh/m²` DNI; `Results/ground_comparison_mokhtar2010.csv`), discussed ERA5's low diffuse fraction (24.78%) and +39%–41% DNI overestimate, replaced symmetric `±5%` GHI bias in Monte Carlo with **asymmetric `-10%` to `+5%`**, and added **-7% GHI bias sensitivity** (`Results/ghi_bias_minus7pct_sensitivity.csv`).
  3. Re-ran 19-year (2005–2023) and 20-year (2005–2024) inter-annual dust simulations using **NOAA GSOD station 41217** precipitation (`Results/era5_interannual_2005_2023.csv`, `Results/era5_gsod_interannual_2005_2024.csv`), retaining ERA5 rain as sensitivity.
  4. Eliminated all remaining PDF LaTeX leaks (`\cos`, `\leftarrow`, `\overline`, `\bar`, `\hat`, `\sum`), strengthened `test_manuscript_pdf_no_raw_latex_and_ordered_figures`, decomposed $f=1$ interaction into annual-mean product vs. seasonal covariance (`Results/thermal_dust_coupling.csv`), clarified SD (`0.16 pp`) vs. range (`0.56 pp`), gave exact POA-gap denominators, and resolved the NASA 2024 leap-year `1989.22` vs `1994.67` GHI discrepancy.
  5. Added verified citations for PVGIS-SARAH3 (Huld et al., 2012; Pfeifroth et al., 2024), ERA5 (Hersbach et al., 2020), NASA POWER (2025), Open-Meteo (Zippenfenig, 2023), CAMS (Inness et al., 2019), Marion (2017), Mokhtar et al. (2010), and opened commercial datasheet PDFs with exact revision IDs.
  6. Shortened the Abstract to **161 words** (leading with multi-model range and Monte Carlo intervals) and restored a concise **AI-Use Disclosure** in the front matter.
  7. Re-ran all 15 `pytest` tests and regenerated all 5 figures and CSVs.

---

## 2. Every Number That Changed (Round 1 Baseline → Round 2 Final)

| Item | Round 1 / Legacy Value | Round 2 Final Value | Reason |
|---|---|---|---|
| **Primary PVGIS TMY effective POA** | `2375.31 kWh/m²` (no IAM) | **`2311.53 kWh/m²`** (`pvlib.iam.physical`) | Re-baselined to physical IAM + Marion diffuse. |
| **Primary Faiman clean thermal loss** | `6.67%` (`2216.81 kWh/kWp`, no IAM, 10 m) | **`7.16%`** (`2146.12 kWh/kWp`, IAM, 2 m $\alpha=0.143$); `6.60%` (`2159.02`) at 10 m with IAM | IAM reflection (-2.60%) + 10 m→2 m wind scaling (+0.56 pp). |
| **Multi-model clean thermal range** | `6.67%–8.94%` (no IAM) | **`7.16%–8.82%`** (2 m Faiman to PVsyst, IAM-on; `6.60%–8.82%` incl. 10 m Faiman) | All 4 models re-evaluated on IAM-adjusted POA. |
| **Primary Low / Middle / High dust (TMY)** | Incr: `2.18%` / `3.84%` / `31.40%` (`8.85%` / `10.51%` / `38.07%` comb.) | Incr: **`2.16%` / `3.80%` / `31.13%`** (**`9.31%` / `10.96%` / `38.29%`** comb.) | Re-baselined to IAM-on + 2 m Faiman. |
| **Thermal-dust interaction ($f=0$)** | `-0.29%` / `-0.51%` / `-3.67%` | **`-0.31%` / `-0.56%` / `-3.93%`** (at $f=1$: `-0.18%` / `-0.32%` / `-2.89%`; annual-mean prod: `-0.18%` / `-0.31%` / `-2.51%`) | Hotter 2 m cells increase cooling feedback slightly; added $f=1$ seasonal covariance split. |
| **Monte Carlo medians [5th–95th]** | Temp `8.02% [5.62–10.83%]`; Low `2.09% [1.51–2.65%]`; Mid `3.59% [1.36–6.76%]`; High `33.51% [15.52–40.60%]` | Temp **`7.96% [5.78–10.51%]`**; Low **`2.09% [1.51–2.66%]`**; Mid **`3.61% [1.37–6.76%]`**; High **`33.55% [15.59–40.71%]`** (comb: `10.06%`, `11.69%`, `41.60%`) | Re-run on IAM-on + 2 m Faiman with asymmetric `-10% to +5%` GHI bias. |
| **ERA5 2005–2023 inter-annual spread** | Temp `7.41%` (`7.18%–7.73%`), Mid `3.68%` (`3.47–3.83%`), High `33.41%` (`22.33–39.35%`) using ERA5 rain | **ERA5 + NOAA GSOD 41217 rain (IAM+2m):** Temp **`7.91%`** (`7.68%–8.24%`, 0.56 pp span, SD 0.16 pp); Mid **`3.61%`** (`3.39%–3.79%`); High **`31.36%`** (**`16.90%–39.03%`**, vs. ERA5 rain `22.14%–39.03%`) | Station 41217 precipitation replaced ERA5 rain; IAM + 2 m Faiman applied. |
| **NASA POWER 2024 GHI** | `1989.22 kWh/m²` (in `weather_validation.json`) | **`1994.67 kWh/m²`** (calendar-year sum across 366 leap days; `POA no-IAM 2018.25`, `POA IAM 1953.12`) | Fixed 8784/8760 leap-year divisor bug in `Code/fetch_weather.py`. |
| **PVGIS vs. NASA POA gap** | "~15%–17%" (unspecified denominator) | Without IAM: **14.59%** (rel. PVGIS) / **17.08%** (rel. NASA); With IAM: **15.06%** (rel. PVGIS `2311.53`) / **17.73%** (rel. NASA `1963.43`) | Exact denominators reported for both IAM states. |

---

## 3. `UNVERIFIED` Items and User Reproduction Steps

1. **PVGIS-SARAH3 + ERA5 Multi-Year Hourly Series (`seriescalc`, 2005–2023) — `UNVERIFIED`:**
   - **Why:** All JRC PVGIS endpoints returned *"This service is temporarily unavailable until 4 January."* on 2026-12-23.
   - **Steps after Jan 4:** Run `.venv/bin/python Code/fetch_weather.py && .venv/bin/python Code/run_analysis.py && .venv/bin/pytest Code/test_solar_pipeline.py -v`.
2. **Faiman (2008) Original Anemometer Height in Primary Paper — `UNVERIFIED` directly:**
   - **Why:** Wiley full text (`10.1002/pip.813`) is paywalled. `pvlib` v0.16.2 documentation explicitly specifies module-height wind for `faiman`, so both `2 m` ($\alpha = 0.143, 0.20$) and unadjusted `10 m` Faiman results are reported side by side.
3. **Abu Dhabi City Monthly/Hourly Ground Pyranometer Time Series — `UNVERIFIED`:**
   - **Why:** Open monthly/hourly ground GHI/DNI/DHI records were unavailable (`data.ncm.ae` unreachable; BSRN has no open Abu Dhabi series). Annual 2008 ground values from Mokhtar et al. (2010; Mirfa, Abu Dhabi) were opened and tabulated instead.

---

## 4. Remaining Weaknesses

- **High-dust scenario remains assumption-driven** (0.30%/day linear rate from IEA-PVPS Task 13, 2021).
- **No local Grade 11 field dataset yet** (templates and analysis/plotting scripts are ready to run once measurements are logged).
- **DC-only module scope** (excludes inverter, wiring, mismatch, LID/PID degradation, and spectral mismatch).
