# Abu Dhabi Solar Panel Efficiency: Temperature vs. Dust Soiling Simulation

Reproducible `pvlib` simulation code and tests for quantifying annual DC output losses from elevated cell temperature and dust soiling on a 400 Wp open-rack monocrystalline silicon (c-Si) module (24° south-facing tilt, `pvlib.iam.physical` + Marion diffuse IAM, 2 m wind-corrected Faiman baseline, Perez POA transposition) in Abu Dhabi (24.4539° N, 54.3773° E).

## Project Structure (Code & Tests)

- `Code/fetch_weather.py` — Fetches and validates PVGIS TMY, ERA5, and NASA POWER hourly datasets.
- `Code/pv_models.py` — Perez POA transposition, IAM models, Faiman (2008) / SAPM / PVsyst thermal models, PVWatts v5 DC output, and separate Low/Middle/High dust scenarios.
- `Code/run_analysis.py` — Runs annual/monthly attribution, thermal comparisons, inter-annual checks, sensitivity sweeps, Monte Carlo uncertainty, and figure generation.
- `Code/experiment_analyze.py` — Analyzes supervised field soiling and thermal-coefficient measurements.
- `Code/experiment_plot.py` — Plots empirical field measurements against modeled curves.
- `Code/test_solar_pipeline.py` — `pytest` suite verifying calibration, thermal invariants, data integrity, and output checks.

## Key Findings (PVGIS TMY Baseline & Monte Carlo)

- **Clean thermal loss (IAM + 2 m Faiman, $\alpha = 0.143$):** **7.16%** of ideal STC yield (**2146.12 kWh/kWp**; 4-model range **7.16%–8.82%**, **6.60%** with 10 m Faiman; 2,000-draw Monte Carlo median **7.96%** [5th–95th: **5.78%–10.51%**]).
- **Low dust (15-day cleaning, Shah et al. 2020 Al Ain fit):** Baseline **2.16%** incremental (**9.31%** combined); Monte Carlo median **2.09%** [1.51%–2.66%].
- **Middle dust (30-day cleaning, 0.30%/day IEA-PVPS Task 13):** Baseline **3.80%** incremental (**10.96%** combined); Monte Carlo median **3.61%** [1.37%–6.76%].
- **High dust (uncleaned rain-only, 0.30%/day, 2 rain resets/yr):** Baseline **31.13%** incremental (**38.29%** combined; assumption-driven); Monte Carlo median **33.55%** [15.59%–40.71%].
- **Dataset comparison:** PVGIS TMY effective POA (**2311.53 kWh/m²**) exceeds the NASA POWER 2022–2025 mean (**1963.43 kWh/m²**) by **17.73%** (**17.08%** without IAM).

## Representative Figures

![Abu Dhabi Climate and Operating Temperatures](Results/figures/fig1_abudhabi_climate.png)

![Separate Dust Scenarios and Loss Attribution](Results/figures/fig3_dust_scenarios_comparison.png)

![Inter-Annual and Parametric Sensitivity](Results/figures/fig5_sensitivity_uncertainty.png)

## Setup & Run

```bash
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt
.venv/bin/python Code/fetch_weather.py
.venv/bin/python Code/run_analysis.py
.venv/bin/pytest Code/test_solar_pipeline.py -v
```
