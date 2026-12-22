# Abu Dhabi Solar Panel Efficiency: Temperature vs. Dust Soiling Simulation

Reproducible `pvlib` simulation code and tests for quantifying annual DC output losses from elevated cell temperature and dust soiling on a 400 Wp open-rack monocrystalline silicon (c-Si) module (24° south-facing tilt, Perez POA transposition) in Abu Dhabi (24.4539° N, 54.3773° E).

## Project Structure (Code & Tests)

- `Code/fetch_weather.py` — Fetches and validates PVGIS TMY and NASA POWER (2022–2024) hourly datasets.
- `Code/pv_models.py` — Perez POA transposition, Faiman (2008) / SAPM / PVsyst thermal models, PVWatts v5 DC output, and separate Low/Middle/High dust scenarios.
- `Code/run_analysis.py` — Runs annual/monthly attribution, thermal comparisons, inter-annual checks, sensitivity sweeps, and figure generation.
- `Code/build_manuscript_pdf.py` — Renders Markdown manuscript output to PDF via `mistune` and `PyMuPDF`.
- `Code/test_solar_pipeline.py` — `pytest` suite verifying calibration, thermal invariants, data integrity, and output checks.

## Verified Key Findings (Saved PVGIS TMY Baseline)

From `Results/summary_metrics.json` (Faiman 2008 thermal model, $\gamma_{\mathrm{pdc}} = -0.0035\,^\circ\text{C}^{-1}$, annual POA = 2375.31 kWh/m², ideal STC yield = 2375.31 kWh/kWp):

- **Clean thermal loss:** 6.67% of ideal STC yield (2216.81 kWh/kWp; daytime mean $T_{\mathrm{cell}} = 39.87\,^\circ\text{C}$, peak $77.64\,^\circ\text{C}$).
- **Low dust (15-day cleaning, Shah et al. 2020 Al Ain fit):** 2.18% incremental loss; 8.85% combined loss (2165.01 kWh/kWp).
- **Middle dust (30-day cleaning, 0.30%/day IEA-PVPS Task 13):** 3.84% incremental loss; 10.51% combined loss (2125.55 kWh/kWp).
- **High dust (uncleaned rain-only, 0.30%/day, 2 rain resets/yr):** 31.40% incremental loss; 38.07% combined loss (1471.02 kWh/kWp; model-driven from assumed rate and reset rule).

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
