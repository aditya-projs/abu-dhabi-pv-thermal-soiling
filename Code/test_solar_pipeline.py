"""Pytest validation suite for Abu Dhabi PV temperature and dust-soiling modeling."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
import pvlib
import pytest

from pv_models import (
    DEFAULT_GAMMA_PDC,
    DEFAULT_PDC0_W,
    SHAH2020_DAYS,
    SHAH2020_POWER_LOSS_FRAC,
    build_soiling_loss_series,
    compute_cell_temperatures,
    compute_poa_irradiance,
    fit_shah2020_power_law,
    simulate_dc_output,
)

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "Data"
RESULTS_DIR = ROOT / "Results"


def test_shah2020_calibration_accuracy() -> None:
    """Power-law fit to Shah et al. (2020) Al Ain data matches measurements within < 1%."""
    a, b, rmse = fit_shah2020_power_law()
    pred = a * np.power(SHAH2020_DAYS, b)
    assert rmse < 0.01
    assert np.allclose(pred, SHAH2020_POWER_LOSS_FRAC, atol=0.012)


def test_thermal_models_zero_irradiance_and_wind_monotonicity() -> None:
    """At zero irradiance, T_cell == T_air; higher wind cools Faiman & SAPM."""
    idx = pd.date_range("2023-06-21 00:00", periods=4, freq="h", tz="UTC")
    poa_zero = pd.Series([0.0, 0.0, 0.0, 0.0], index=idx)
    t_air = pd.Series([30.0, 32.0, 35.0, 38.0], index=idx)
    ws = pd.Series([1.0, 2.0, 5.0, 8.0], index=idx)

    temps_night = compute_cell_temperatures(poa_zero, t_air, ws)
    assert np.allclose(temps_night["temp_cell_faiman"], t_air)
    assert np.allclose(temps_night["temp_cell_sapm_gp"], t_air)
    assert np.allclose(temps_night["temp_cell_pvsyst"], t_air)

    poa_high = pd.Series([1000.0, 1000.0, 1000.0, 1000.0], index=idx)
    t_air_const = pd.Series([40.0, 40.0, 40.0, 40.0], index=idx)
    temps_day = compute_cell_temperatures(poa_high, t_air_const, ws)
    # Strictly decreasing cell temperature as wind increases from 1 to 8 m/s
    assert np.all(np.diff(temps_day["temp_cell_faiman"].values) < 0)
    assert np.all(np.diff(temps_day["temp_cell_sapm_gp"].values) < 0)


def test_pvwatts_stc_zero_loss_limit() -> None:
    """Clean module at 25 C produces exact proportional STC DC output."""
    idx = pd.date_range("2023-03-21 08:00", periods=3, freq="h", tz="UTC")
    poa = pd.Series([0.0, 500.0, 1000.0], index=idx)
    t_air = pd.Series([25.0, 25.0, 25.0], index=idx)
    ws = pd.Series([1.0, 1.0, 1.0], index=idx)
    soil = pd.Series([0.0, 0.0, 0.0], index=idx)

    sim = simulate_dc_output(poa, t_air, ws, soil, pdc0=DEFAULT_PDC0_W, gamma_pdc=DEFAULT_GAMMA_PDC)
    assert np.allclose(sim["p_ideal_w"].values, [0.0, 200.0, 400.0])
    # With POA > 0 at T_air=25 C, T_cell > 25 C, so clean thermal power < ideal power
    assert sim["p_clean_thermal_w"].iloc[1] < sim["p_ideal_w"].iloc[1]
    assert sim["p_clean_thermal_w"].iloc[2] < sim["p_ideal_w"].iloc[2]


def test_soiling_scenarios_monotone_and_bounded() -> None:
    """Low < Middle < High annual mean soiling loss and all values stay in [0, 0.60]."""
    idx = pd.date_range("2023-01-01", periods=8760, freq="h", tz="UTC")
    l_clean = build_soiling_loss_series(idx, "clean")
    l_low = build_soiling_loss_series(idx, "low")
    l_mid = build_soiling_loss_series(idx, "middle")
    l_high = build_soiling_loss_series(idx, "high")

    assert (l_clean == 0.0).all()
    for s in [l_low, l_mid, l_high]:
        assert (s >= 0.0).all() and (s <= 0.60).all()
    assert l_low.mean() < l_mid.mean() < l_high.mean()


def test_dust_thermal_coupling_sign() -> None:
    """Soiled panels absorb less irradiance and therefore run slightly cooler than clean panels."""
    idx = pd.date_range("2023-07-01 08:00", periods=5, freq="h", tz="UTC")
    poa = pd.Series([800.0, 900.0, 950.0, 900.0, 700.0], index=idx)
    t_air = pd.Series([42.0] * 5, index=idx)
    ws = pd.Series([3.0] * 5, index=idx)
    soil = pd.Series([0.20] * 5, index=idx)

    sim = simulate_dc_output(poa, t_air, ws, soil, couple_dust_thermal=True)
    assert (sim["temp_cell_soiled"] < sim["temp_cell_clean"]).all()
    # f = 1 means all blocked light still heats the module -> T_cell_soiled == T_cell_clean
    sim_f1 = simulate_dc_output(poa, t_air, ws, soil, couple_dust_thermal=True, dust_heat_fraction=1.0)
    assert np.allclose(sim_f1["temp_cell_soiled"], sim_f1["temp_cell_clean"])
    sim_f05 = simulate_dc_output(poa, t_air, ws, soil, couple_dust_thermal=True, dust_heat_fraction=0.5)
    assert (sim["temp_cell_soiled"] < sim_f05["temp_cell_soiled"]).all()
    assert (sim_f05["temp_cell_soiled"] < sim_f1["temp_cell_soiled"]).all()
    # Combined loss is slightly less severe than naive sum of (temp_loss + isothermal_dust_loss)
    e_ideal = sim["p_ideal_w"].sum()
    e_therm = sim["p_clean_thermal_w"].sum()
    e_dust = sim["p_dust_isothermal_w"].sum()
    e_comb = sim["p_combined_w"].sum()
    assert (1 - e_comb / e_ideal) < (1 - e_therm / e_ideal) + (1 - e_dust / e_ideal)


def test_saved_weather_data_integrity() -> None:
    """Verify fetched Abu Dhabi PVGIS TMY, ERA5 2005-2025, and NASA POWER files are complete and valid."""
    tmy_path = DATA_DIR / "abudhabi_pvgis_tmy.csv"
    nasa_path = DATA_DIR / "abudhabi_nasa_power_2022_2025.csv"
    era5_path = DATA_DIR / "abudhabi_era5_2005_2025.csv"
    assert tmy_path.exists(), "PVGIS TMY CSV missing"
    assert nasa_path.exists(), "NASA POWER 2022-2025 CSV missing"
    assert era5_path.exists(), "ERA5 2005-2025 CSV missing"

    tmy = pd.read_csv(tmy_path, index_col=0, parse_dates=True)
    assert len(tmy) == 8760
    for col in ["ghi", "dni", "dhi", "temp_air", "wind_speed"]:
        assert col in tmy.columns
        assert tmy[col].isna().sum() == 0
    assert (tmy["ghi"] >= 0).all()
    assert (tmy["temp_air"] > 0).all() and (tmy["temp_air"] < 55).all()

    nasa = pd.read_csv(nasa_path, index_col=0, parse_dates=True)
    assert len(nasa) == (365 + 365 + 366 + 365) * 24  # 2022-2025 (2024 leap year)
    assert (nasa["ghi"] >= 0).all()
    assert "PRECTOTCORR" in nasa.columns

    era5 = pd.read_csv(era5_path, index_col=0, parse_dates=True)
    assert len(era5) == 184080  # 2005-2025 inclusive
    assert era5.isna().sum().sum() == 0
    assert (era5["ghi"] >= 0).all()


def test_transposition_gain_and_era5_interannual_outputs() -> None:
    """Verify dataset comparison and ERA5 2005-2023 inter-annual CSVs exist and match physical bounds."""
    ds_path = RESULTS_DIR / "dataset_comparison.csv"
    e5_path = RESULTS_DIR / "era5_interannual_2005_2023.csv"
    assert ds_path.exists() and e5_path.exists()

    ds = pd.read_csv(ds_path)
    pvgis_gain = float(ds.loc[ds["dataset"] == "PVGIS_TMY", "transposition_gain_poa_ghi"].iloc[0])
    nasa_gains = ds.loc[ds["dataset"].str.startswith("NASA_POWER_"), "transposition_gain_poa_ghi"]
    assert 1.07 < pvgis_gain < 1.11
    assert (nasa_gains < pvgis_gain - 0.05).all()

    e5 = pd.read_csv(e5_path)
    assert len(e5) == 19
    assert (e5["temp_loss_pct_of_ideal"] > 6.0).all() and (e5["temp_loss_pct_of_ideal"] < 9.0).all()


def test_parametric_rain_reset_monotonicity_and_station_outputs() -> None:
    """Lower rain_reset_fraction yields higher soiling loss; rainfall sensitivity CSVs exist."""
    idx = pd.date_range("2023-01-01", periods=8760, freq="h", tz="UTC")
    l_full = build_soiling_loss_series(idx, "high", rain_reset_fraction=1.0)
    l_mid = build_soiling_loss_series(idx, "high", rain_reset_fraction=0.6)
    l_low = build_soiling_loss_series(idx, "high", rain_reset_fraction=0.3)
    assert l_full.mean() < l_mid.mean() < l_low.mean()

    assert (RESULTS_DIR / "rainfall_sensitivity.csv").exists()
    assert (RESULTS_DIR / "rainfall_reset_parametric.csv").exists()
    assert (RESULTS_DIR / "thermal_dust_coupling.csv").exists()
    assert (RESULTS_DIR / "iam_comparison.csv").exists()
    assert (RESULTS_DIR / "engineering_geometry_module_sweep.csv").exists()
    assert (RESULTS_DIR / "monte_carlo_uncertainty.csv").exists()
    assert (RESULTS_DIR / "soiling_interval_controlled.csv").exists()
    assert (RESULTS_DIR / "pvlib_soiling_comparison.csv").exists()
    assert (RESULTS_DIR / "wind_height_sensitivity.csv").exists()
    assert (DATA_DIR / "abudhabi_noaa_gsod_2005_2025.csv").exists()
    assert (DATA_DIR / "abudhabi_air_quality_2023_2025.csv").exists()


def test_controlled_soiling_intervals_and_wind_height() -> None:
    """Verify controlled interval monotonicity, Shah CI bounds, and 2 m wind warming."""
    from pv_models import fit_shah2020_power_law_with_ci, scale_wind_speed_height

    ci = fit_shah2020_power_law_with_ci()
    assert ci["dof"] == 2
    assert ci["day15_ci95_pct"][0] < ci["day15_pred_pct"] < ci["day15_ci95_pct"][1]

    ctrl = pd.read_csv(RESULTS_DIR / "soiling_interval_controlled.csv")
    for law in ctrl["soiling_law"].unique():
        sub = ctrl[ctrl["soiling_law"] == law].sort_values("cleaning_interval_days")
        assert np.all(np.diff(sub["dust_incremental_loss_pct"].values) > 0)

    ws10 = pd.Series([5.0, 4.0])
    ws2 = scale_wind_speed_height(ws10, 10.0, 2.0, 0.143)
    assert (ws2 < ws10).all()

    wh = pd.read_csv(RESULTS_DIR / "wind_height_sensitivity.csv")
    tmy_wh = wh[wh["dataset"] == "PVGIS_TMY"].sort_values("alpha")
    assert np.all(np.diff(tmy_wh["poa_weighted_tcell_c"].values) > 0)
    assert np.all(np.diff(tmy_wh["temp_loss_pct"].values) > 0)


def test_experiment_templates_and_scripts_end_to_end(tmp_path: Path) -> None:
    """Verify header-only CSV templates exist and experiment_analyze/plot work on synthetic temp data."""
    from experiment_analyze import fit_soiling_ratio, fit_thermal_coefficient
    from experiment_plot import make_experiment_plot

    soil_tpl = ROOT / "Code" / "experiment_templates" / "soiling_trial_template.csv"
    therm_tpl = ROOT / "Code" / "experiment_templates" / "thermal_sweep_template.csv"
    assert soil_tpl.exists() and therm_tpl.exists()
    assert len(pd.read_csv(soil_tpl)) == 0
    assert len(pd.read_csv(therm_tpl)) == 0

    df_therm = pd.DataFrame(
        {
            "timestamp_hhmmss": ["12:00:00", "12:05:00", "12:10:00", "12:15:00", "12:20:00"],
            "elapsed_min": [0, 5, 10, 15, 20],
            "t_backsheet_c": [25.0, 35.0, 45.0, 55.0, 65.0],
            "voc_v": [21.0, 20.37, 19.74, 19.11, 18.48],
            "v_load_v": [17.0, 16.4, 15.8, 15.2, 14.6],
            "i_load_a": [0.50, 0.50, 0.50, 0.50, 0.50],
            "ambient_temp_c": [32.0] * 5,
            "sky_condition_notes": ["clear"] * 5,
        }
    )
    t_fit = fit_thermal_coefficient(df_therm)
    assert -0.005 < t_fit["gamma_p_per_c"] < -0.002

    days = np.array([0, 5, 10, 15, 20, 25, 30], dtype=float)
    df_soil = pd.DataFrame(
        {
            "date_yyyy_mm_dd": [f"2026-01-{i+1:02d}" for i in range(len(days))],
            "day_number": days,
            "solar_noon_time_local": ["12:20"] * len(days),
            "ambient_temp_c": [26.0] * len(days),
            "wind_qualitative": ["light"] * len(days),
            "clean_panel_v_load_v": [16.5] * len(days),
            "clean_panel_i_load_a": [0.50] * len(days),
            "clean_panel_t_backsheet_c": [42.0] * len(days),
            "soiled_panel_v_load_v": 16.5 * (1.0 - 0.003 * days),
            "soiled_panel_i_load_a": [0.50] * len(days),
            "soiled_panel_t_backsheet_c": [42.0] * len(days),
            "clean_panel_voc_v": [20.0] * len(days),
            "soiled_panel_voc_v": [19.9] * len(days),
            "rain_or_dust_notes": ["dry"] * len(days),
        }
    )
    _, s_fit = fit_soiling_ratio(df_soil, gamma_p_per_c=t_fit["gamma_p_per_c"])
    assert abs(s_fit["linear_rate_pct_per_day"] - 0.30) < 0.05

    out_png = tmp_path / "exp_test.png"
    make_experiment_plot(df_soil, df_therm, out_png)
    assert out_png.exists() and out_png.stat().st_size > 1000


def test_monte_carlo_uncertainty_ordering_and_bounds() -> None:
    """Verify Monte Carlo medians and 5th-95th percentiles are finite and ordered across scenarios."""
    mc = pd.read_csv(RESULTS_DIR / "monte_carlo_uncertainty.csv").set_index("metric")
    assert len(mc) == 7
    assert mc.isna().sum().sum() == 0
    for _, row in mc.iterrows():
        assert row["p05"] < row["median"] < row["p95"]
    assert mc.loc["low_dust_incr_pct", "median"] < mc.loc["middle_dust_incr_pct", "median"] < mc.loc["high_dust_incr_pct", "median"]


def test_iam_and_engineering_sweep_physics(
    tmy_sample: pd.DataFrame | None = None,
) -> None:
    """Verify IAM reduces effective POA and tilt=25 deg exceeds tilt=0 deg in absolute kWh/kWp."""
    iam_df = pd.read_csv(RESULTS_DIR / "iam_comparison.csv")
    none_y = float(iam_df.loc[iam_df["iam_model"] == "none", "clean_thermal_yield_kwh_kwp"].iloc[0])
    phys_y = float(iam_df.loc[iam_df["iam_model"] == "physical", "clean_thermal_yield_kwh_kwp"].iloc[0])
    ash_y = float(iam_df.loc[iam_df["iam_model"] == "ashrae", "clean_thermal_yield_kwh_kwp"].iloc[0])
    assert phys_y < none_y and ash_y < none_y

    eng_df = pd.read_csv(RESULTS_DIR / "engineering_geometry_module_sweep.csv")
    tilts = eng_df[eng_df["sweep_type"] == "tilt_deg"].set_index("parameter_value")
    assert tilts.loc[25.0, "clean_yield_iam_phys_kwh_kwp"] > tilts.loc[0.0, "clean_yield_iam_phys_kwh_kwp"] + 100.0
    hjt_y = float(eng_df.loc[eng_df["sweep_type"].str.startswith("module_class:HJT"), "clean_yield_iam_phys_kwh_kwp"].iloc[0])
    perc_y = float(eng_df.loc[eng_df["sweep_type"].str.startswith("module_class:PERC"), "clean_yield_iam_phys_kwh_kwp"].iloc[0])
    assert hjt_y > perc_y
    assert (DATA_DIR / "abudhabi_meteostat_41217_2005_2025.csv").exists()


def test_generated_results_and_figures_exist() -> None:
    """Verify summary metrics, CSVs, provenance.json, and <= 5 figures exist and are consistent."""
    summary_path = RESULTS_DIR / "summary_metrics.json"
    prov_path = RESULTS_DIR / "provenance.json"
    assert summary_path.exists()
    assert prov_path.exists()

    with open(summary_path, encoding="utf-8") as f:
        s = json.load(f)

    tmy_sc = s["pvgis_tmy_scenarios"]
    assert tmy_sc["clean"]["temp_loss_pct_of_ideal"] > 0
    assert tmy_sc["low"]["combined_loss_pct_of_ideal"] > tmy_sc["clean"]["combined_loss_pct_of_ideal"]
    assert tmy_sc["middle"]["combined_loss_pct_of_ideal"] > tmy_sc["low"]["combined_loss_pct_of_ideal"]
    assert tmy_sc["high"]["combined_loss_pct_of_ideal"] > tmy_sc["middle"]["combined_loss_pct_of_ideal"]

    figs = list((RESULTS_DIR / "figures").glob("*.png"))
    assert 1 <= len(figs) <= 5


def test_manuscript_pdf_no_raw_latex_and_ordered_figures() -> None:
    """Verify compiled manuscript PDF has no raw LaTeX tokens, figures are ordered, and Abstract <= 200 words."""
    import re
    import pymupdf

    md_path = ROOT / "Notes" / "manuscript.md"
    assert md_path.exists()

    md_text = md_path.read_text(encoding="utf-8")
    fig_nums = [int(m) for m in re.findall(r"!\[Figure\s+(\d+):", md_text)]
    assert fig_nums == sorted(fig_nums) and len(fig_nums) >= 5

    # Verify Abstract <= 200 words
    abs_block = md_text.split("## Abstract", 1)[1].split("## 1.", 1)[0]
    abs_words = [w for w in abs_block.strip().split() if w != "---"]
    assert len(abs_words) <= 200, f"Abstract has {len(abs_words)} words (> 200)"

    pdf_path = RESULTS_DIR / "manuscript.pdf"
    if pdf_path.exists():
        doc = pymupdf.open(pdf_path)
        full_text = "\n".join(page.get_text() for page in doc)
        doc.close()
        assert "\\" not in full_text, "Raw backslash found in manuscript.pdf"
        assert not re.search(r"\barrow\b", full_text), "Raw 'arrow' token found in manuscript.pdf"
        for bad in ["\\frac", "\\Bigl", "\\Bigr", "\\sqrt", "\\delta", "\\mathrm", "\\text{", "\\bar", "\\hat", "\\overline", "overline", "\\cos", "\\leftarrow", "\\rightarrow"]:
            assert bad not in full_text, f"Raw LaTeX token {bad} found in manuscript.pdf"


def test_round2_rebaseline_ground_and_gsod_outputs() -> None:
    """Verify Round 2 re-baseline, Mokhtar (2010) ground table, -7% GHI sensitivity, and GSOD 2005-2024 outputs."""
    for fname in [
        "baseline_comparison.csv",
        "thermal_model_all_scenarios.csv",
        "ground_comparison_mokhtar2010.csv",
        "ghi_bias_minus7pct_sensitivity.csv",
        "era5_gsod_interannual_2005_2024.csv",
    ]:
        assert (RESULTS_DIR / fname).exists(), f"Missing {fname}"

    gnd = pd.read_csv(RESULTS_DIR / "ground_comparison_mokhtar2010.csv")
    assert len(gnd) == 5
    m7 = pd.read_csv(RESULTS_DIR / "ghi_bias_minus7pct_sensitivity.csv")
    assert (m7["yield_delta_kwh_kwp"] < 0).all()
    e20 = pd.read_csv(RESULTS_DIR / "era5_gsod_interannual_2005_2024.csv")
    assert len(e20) == 20
