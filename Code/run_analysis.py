"""Run complete Abu Dhabi PV temperature and dust-soiling simulations, figures, and provenance."""

from __future__ import annotations

import json
import platform
import sys
from datetime import datetime, timezone
from importlib import metadata
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from pv_models import (
    DEFAULT_ALBEDO,
    DEFAULT_GAMMA_PDC,
    DEFAULT_PDC0_W,
    DEFAULT_TEMP_REF_C,
    DEFAULT_TILT_DEG,
    SHAH2020_DAYS,
    SHAH2020_POWER_LOSS_FRAC,
    build_soiling_loss_series,
    compute_cell_temperatures,
    compute_poa_irradiance,
    fit_shah2020_power_law,
    fit_shah2020_power_law_with_ci,
    scale_wind_speed_height,
    simulate_dc_output,
)

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "Data"
RESULTS_DIR = ROOT / "Results"
FIG_DIR = RESULTS_DIR / "figures"

LATITUDE = 24.4539
LONGITUDE = 54.3773
ELEVATION_M = 5.0
PRIMARY_WIND_ALPHA = 0.143

plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 9.5,
        "axes.titlesize": 10.5,
        "axes.labelsize": 9.5,
        "legend.fontsize": 8.2,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
        "figure.dpi": 300,
    }
)


def load_pvgis_tmy() -> pd.DataFrame:
    df = pd.read_csv(DATA_DIR / "abudhabi_pvgis_tmy.csv", index_col=0, parse_dates=True)
    if df.index.tz is None:
        df.index = df.index.tz_localize("UTC")
    return df


def load_nasa_power() -> pd.DataFrame:
    p25 = DATA_DIR / "abudhabi_nasa_power_2022_2025.csv"
    p24 = DATA_DIR / "abudhabi_nasa_power_2022_2024.csv"
    path = p25 if p25.exists() else p24
    df = pd.read_csv(path, index_col=0, parse_dates=True)
    if df.index.tz is None:
        df.index = df.index.tz_localize("UTC")
    return df


def load_era5() -> pd.DataFrame:
    df = pd.read_csv(DATA_DIR / "abudhabi_era5_2005_2025.csv", index_col=0, parse_dates=True)
    if df.index.tz is None:
        df.index = df.index.tz_localize("UTC")
    return df


def load_station_precip() -> tuple[pd.Series, pd.Series]:
    gsod = pd.read_csv(DATA_DIR / "abudhabi_noaa_gsod_2005_2025.csv", index_col=0, parse_dates=True)
    if gsod.index.tz is None:
        gsod.index = gsod.index.tz_localize("UTC")
    met = pd.read_csv(DATA_DIR / "abudhabi_meteostat_41217_2005_2025.csv", index_col=0, parse_dates=True)
    if met.index.tz is None:
        met.index = met.index.tz_localize("UTC")
    return gsod["prcp_mm"], met["prcp"]


def summarize_simulation(df_sim: pd.DataFrame) -> dict:
    """Compute annual kWh/kWp yields and percentage reductions."""
    scale_kwp = 1000.0 / DEFAULT_PDC0_W  # convert W*h -> Wh/kWp, then /1000 -> kWh/kWp
    e_ideal = float(df_sim["p_ideal_w"].sum() * scale_kwp / 1000.0)
    e_therm = float(df_sim["p_clean_thermal_w"].sum() * scale_kwp / 1000.0)
    e_dust_iso = float(df_sim["p_dust_isothermal_w"].sum() * scale_kwp / 1000.0)
    e_comb = float(df_sim["p_combined_w"].sum() * scale_kwp / 1000.0)

    temp_loss_pct = (1.0 - e_therm / e_ideal) * 100.0
    dust_iso_loss_pct = (1.0 - e_dust_iso / e_ideal) * 100.0
    combined_loss_pct = (1.0 - e_comb / e_ideal) * 100.0
    # Additional loss beyond clean thermal (realistic operational dust loss relative to clean panel)
    dust_incremental_pct_of_ideal = ((e_therm - e_comb) / e_ideal) * 100.0
    dust_incremental_pct_of_clean = (1.0 - e_comb / e_therm) * 100.0
    interaction_pct = combined_loss_pct - (temp_loss_pct + dust_iso_loss_pct)

    daytime = df_sim["poa_global"] > 10.0
    poa_weighted_tcell_clean = float(
        (df_sim["temp_cell_clean"] * df_sim["poa_global"]).sum() / df_sim["poa_global"].sum()
    )
    poa_weighted_tcell_soiled = float(
        (df_sim["temp_cell_soiled"] * df_sim["poa_global"]).sum() / df_sim["poa_global"].sum()
    )

    return {
        "annual_poa_kwh_m2": round(float(df_sim["poa_global"].sum() / 1000.0), 2),
        "ideal_stc_yield_kwh_kwp": round(e_ideal, 2),
        "clean_thermal_yield_kwh_kwp": round(e_therm, 2),
        "dust_isothermal_yield_kwh_kwp": round(e_dust_iso, 2),
        "combined_yield_kwh_kwp": round(e_comb, 2),
        "temp_loss_pct_of_ideal": round(temp_loss_pct, 2),
        "dust_isothermal_loss_pct_of_ideal": round(dust_iso_loss_pct, 2),
        "dust_incremental_loss_pct_of_ideal": round(dust_incremental_pct_of_ideal, 2),
        "dust_loss_pct_relative_to_clean_panel": round(dust_incremental_pct_of_clean, 2),
        "combined_loss_pct_of_ideal": round(combined_loss_pct, 2),
        "thermal_dust_interaction_pct_of_ideal": round(interaction_pct, 2),
        "daytime_mean_tcell_clean_c": round(float(df_sim.loc[daytime, "temp_cell_clean"].mean()), 2),
        "max_tcell_clean_c": round(float(df_sim["temp_cell_clean"].max()), 2),
        "poa_weighted_tcell_clean_c": round(poa_weighted_tcell_clean, 2),
        "poa_weighted_tcell_soiled_c": round(poa_weighted_tcell_soiled, 2),
    }


def make_figures(
    tmy_df: pd.DataFrame,
    tmy_poa: pd.DataFrame,
    t_models: pd.DataFrame,
    sims_tmy: dict[str, pd.DataFrame],
    nasa_yearly_summaries: dict,
    thermal_comp_df: pd.DataFrame,
    sens_df: pd.DataFrame,
) -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    months = ["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"]

    # --- Figure 1: Abu Dhabi Solar Resource & Thermal Environment (PVGIS TMY, IAM + 2m Faiman) ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.1))
    m_poa = tmy_poa["poa_effective"].groupby(tmy_poa.index.month).sum() / 1000.0
    m_ghi = tmy_df["ghi"].groupby(tmy_df.index.month).sum() / 1000.0
    x = np.arange(1, 13)
    w = 0.38
    ax1.bar(x - w / 2, m_ghi.values, width=w, color="#6baed6", label="GHI (horizontal)")
    ax1.bar(x + w / 2, m_poa.values, width=w, color="#08519c", label="Effective POA (24° tilt + IAM)")
    ax1.set_xticks(x)
    ax1.set_xticklabels(months, rotation=35)
    ax1.set_ylim(0, 275)
    ax1.set_ylabel("Monthly Irradiation (kWh m$^{-2}$)")
    ax1.set_title("(a) Monthly Solar Irradiation (PVGIS TMY)")
    ax1.grid(axis="y", alpha=0.25)
    ax1.legend(frameon=False, loc="upper right", fontsize=8.0)

    daytime = tmy_poa["poa_effective"] > 10.0
    m_ta_day = tmy_df.loc[daytime, "temp_air"].groupby(tmy_df.loc[daytime].index.month).mean()
    m_tc_day = t_models.loc[daytime, "temp_cell_faiman"].groupby(t_models.loc[daytime].index.month).mean()
    m_tc_max = t_models["temp_cell_faiman"].groupby(t_models.index.month).max()

    ax2.plot(x, m_ta_day.values, "o-", color="#2b8cbe", label="Daytime mean air temp ($T_{air}$)")
    ax2.plot(x, m_tc_day.values, "s-", color="#e6550d", label="Daytime mean cell temp ($T_{cell}$, Faiman 2m)")
    ax2.plot(x, m_tc_max.values, "^--", color="#a63603", alpha=0.85, label="Monthly peak cell temp ($T_{cell,max}$)")
    ax2.axhline(25.0, color="#444444", linestyle=":", linewidth=1.1, label="STC reference (25 °C)")
    ax2.set_xticks(x)
    ax2.set_xticklabels(months, rotation=35)
    ax2.set_ylim(16, 94)
    ax2.set_ylabel("Temperature (°C)")
    ax2.set_title("(b) Operating Cell vs. Ambient Temperature (Simulated)")
    ax2.grid(alpha=0.25)
    ax2.legend(frameon=False, loc="upper left", ncol=1, fontsize=7.8)

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig1_abudhabi_climate.png", dpi=300)
    plt.close(fig)

    # --- Figure 2: Thermal Model Cross-Comparison ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.1))
    model_labels = ["Faiman 2m\n(2008)", "SAPM\nGlass/Poly", "SAPM\nGlass/Glass", "PVsyst\nFreestanding"]
    colors = ["#d95f02", "#1b9e77", "#7570b3", "#e7298a"]
    bars = ax1.bar(
        model_labels,
        thermal_comp_df["temp_loss_pct_of_ideal"].values,
        color=colors,
        width=0.55,
    )
    for bar, val, tc in zip(
        bars,
        thermal_comp_df["temp_loss_pct_of_ideal"].values,
        thermal_comp_df["poa_weighted_tcell_clean_c"].values,
    ):
        ax1.text(
            bar.get_x() + bar.get_width() / 2,
            val + 0.25,
            f"{val:.2f}%\n({tc:.1f} °C)",
            ha="center",
            va="bottom",
            fontsize=7.8,
        )
    ax1.set_ylim(0, max(thermal_comp_df["temp_loss_pct_of_ideal"].values) * 1.25)
    ax1.set_ylabel("Annual DC Temperature Loss (% of Ideal STC)")
    ax1.set_title("(a) Thermal Loss & POA-Weighted $T_{cell}$ Across Models")
    ax1.grid(axis="y", alpha=0.25)

    # Panel (b): Cell temperature rise vs POA irradiance (Faiman vs SAPM GP vs PVsyst)
    g_grid = np.linspace(0, 1100, 100)
    ws_ref = 3.0  # representative daytime breeze in Abu Dhabi
    t_air_ref = 35.0
    dt_faiman = g_grid / (25.0 + 6.84 * ws_ref)
    dt_sapm_gp = g_grid * np.exp(-3.56 - 0.075 * ws_ref) + (g_grid / 1000.0) * 3.0
    dt_sapm_gg = g_grid * np.exp(-3.47 - 0.0594 * ws_ref) + (g_grid / 1000.0) * 3.0
    dt_pvsyst = 0.9 * g_grid * (1 - 0.1) / 29.0

    ax2.plot(g_grid, dt_faiman, "-", color="#d95f02", lw=2, label="Faiman (WS = 3 m/s)")
    ax2.plot(g_grid, dt_sapm_gp, "--", color="#1b9e77", lw=1.8, label="SAPM Glass/Polymer (WS = 3 m/s)")
    ax2.plot(g_grid, dt_sapm_gg, "-.", color="#7570b3", lw=1.8, label="SAPM Glass/Glass (WS = 3 m/s)")
    ax2.plot(g_grid, dt_pvsyst, ":", color="#e7298a", lw=2, label="PVsyst Freestanding ($U_v=0$)")
    ax2.set_xlabel("Plane-of-Array Irradiance $G_{POA}$ (W m$^{-2}$)")
    ax2.set_ylabel("Cell Temperature Rise $\\Delta T = T_{cell} - T_{air}$ (°C)")
    ax2.set_title("(b) Model Temperature-Rise Curves ($T_{air}$ = 35 °C)")
    ax2.grid(alpha=0.25)
    ax2.legend(frameon=False)

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig2_thermal_model_comparison.png", dpi=300)
    plt.close(fig)

    # --- Figure 3: Separate Low, Middle, High Dust Scenarios ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.8, 4.2))
    day_of_year = np.arange(1, 366)
    for sc, lbl, col, ls in [
        ("low", "Low: 15-day cleaning (Shah et al. 2020, Al Ain)", "#2ca25f", "-"),
        ("middle", "Middle: 30-day cleaning (0.30%/d, IEA-PVPS 2021)", "#2b8cbe", "-"),
        ("high", "High: Uncleaned, 2 rain events/yr (0.30%/d, IEA-PVPS)", "#de2d26", "--"),
    ]:
        daily_l = sims_tmy[sc]["soiling_loss"].resample("D").mean() * 100.0
        ax1.plot(day_of_year, daily_l.values[:365], linestyle=ls, color=col, lw=1.5, label=lbl)
    ax1.set_xlabel("Day of Year")
    ax1.set_ylabel("Daily Soiling Power Loss (%)")
    ax1.set_title("(a) Simulated Daily Dust Loss Trajectories (Separate Scenarios)")
    ax1.set_xlim(1, 365)
    ax1.set_ylim(0, 76)
    ax1.grid(alpha=0.25)
    ax1.legend(frameon=False, loc="upper left", fontsize=7.6)

    # Panel (b): Grouped attribution bars
    scen_keys = ["clean", "low", "middle", "high"]
    scen_names = ["Clean\nBaseline", "Low Dust\n(15-d clean)", "Middle Dust\n(30-d clean)", "High Dust\n(Rain-only)"]
    temp_vals = []
    dust_vals = []
    inter_vals = []
    for k in scen_keys:
        s = summarize_simulation(sims_tmy[k])
        temp_vals.append(s["temp_loss_pct_of_ideal"])
        dust_vals.append(s["dust_isothermal_loss_pct_of_ideal"])
        inter_vals.append(s["thermal_dust_interaction_pct_of_ideal"])

    xi = np.arange(len(scen_keys))
    bw = 0.48
    p1 = ax2.bar(xi, temp_vals, width=bw, color="#fc8d62", label="Temperature loss (clean panel)")
    p2 = ax2.bar(xi, dust_vals, width=bw, bottom=temp_vals, color="#8da0cb", label="Dust loss (isothermal 25 °C)")
    # Note: interaction is slightly negative (cooler soiled cells), so plot net combined marker
    comb_vals = [t + d + it for t, d, it in zip(temp_vals, dust_vals, inter_vals)]
    ax2.plot(xi, comb_vals, "ko", markersize=5.5, label="Net combined loss (with cooling feedback)")
    for i, cv in enumerate(comb_vals):
        top_bar = max(cv, temp_vals[i] + dust_vals[i])
        ax2.text(i, top_bar + 1.1, f"{cv:.1f}% net", ha="center", va="bottom", fontsize=8.0, fontweight="bold")
    ax2.set_xticks(xi)
    ax2.set_xticklabels(scen_names)
    ax2.set_ylim(0, 52)
    ax2.set_ylabel("Annual DC Output Reduction (% of Ideal STC)")
    ax2.set_title("(b) Annual Temperature vs. Dust Loss Attribution")
    ax2.grid(axis="y", alpha=0.25)
    ax2.legend(frameon=False, loc="upper left", fontsize=7.6)

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig3_dust_scenarios_comparison.png", dpi=300)
    plt.close(fig)

    # --- Figure 4: Monthly Yield & Loss Attribution ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.8, 4.1))
    scale_kwh_kwp = (1000.0 / DEFAULT_PDC0_W) / 1000.0
    m_ideal = sims_tmy["clean"]["p_ideal_w"].groupby(sims_tmy["clean"].index.month).sum() * scale_kwh_kwp
    m_clean = sims_tmy["clean"]["p_clean_thermal_w"].groupby(sims_tmy["clean"].index.month).sum() * scale_kwh_kwp
    m_low = sims_tmy["low"]["p_combined_w"].groupby(sims_tmy["low"].index.month).sum() * scale_kwh_kwp
    m_mid = sims_tmy["middle"]["p_combined_w"].groupby(sims_tmy["middle"].index.month).sum() * scale_kwh_kwp
    m_high = sims_tmy["high"]["p_combined_w"].groupby(sims_tmy["high"].index.month).sum() * scale_kwh_kwp

    ax1.plot(x, m_ideal.values, "k--", lw=1.4, label="Ideal STC (25 °C, clean)")
    ax1.plot(x, m_clean.values, "o-", color="#e6550d", lw=1.7, label="Clean + Thermal loss")
    ax1.plot(x, m_low.values, "s-", color="#2ca25f", lw=1.4, label="Thermal + Low dust (15-d)")
    ax1.plot(x, m_mid.values, "^-", color="#2b8cbe", lw=1.4, label="Thermal + Middle dust (30-d)")
    ax1.plot(x, m_high.values, "v-", color="#de2d26", lw=1.4, label="Thermal + High dust (rain-only)")
    ax1.set_xticks(x)
    ax1.set_xticklabels(months, rotation=35)
    ax1.set_ylim(60, 232)
    ax1.set_ylabel("Monthly DC Specific Yield (kWh kWp$^{-1}$)")
    ax1.set_title("(a) Monthly DC Energy Yield by Scenario")
    ax1.grid(alpha=0.25)
    ax1.legend(frameon=False, loc="lower left", ncol=1, fontsize=7.5)

    # Panel (b): Monthly percentage loss due to temperature vs dust scenarios
    m_temp_pct = (1.0 - m_clean / m_ideal) * 100.0
    m_dust_low_pct = (m_clean - m_low) / m_ideal * 100.0
    m_dust_mid_pct = (m_clean - m_mid) / m_ideal * 100.0
    m_dust_high_pct = (m_clean - m_high) / m_ideal * 100.0

    ax2.plot(x, m_temp_pct.values, "o-", color="#e6550d", lw=2.0, label="Temperature loss (% of ideal)")
    ax2.plot(x, m_dust_low_pct.values, "s--", color="#2ca25f", lw=1.4, label="Incremental dust loss: Low (15-d)")
    ax2.plot(x, m_dust_mid_pct.values, "^--", color="#2b8cbe", lw=1.5, label="Incremental dust loss: Middle (30-d)")
    ax2.plot(x, m_dust_high_pct.values, "v--", color="#de2d26", lw=1.5, label="Incremental dust loss: High (rain-only)")
    ax2.set_xticks(x)
    ax2.set_xticklabels(months, rotation=35)
    ax2.set_ylabel("Monthly Output Reduction (% of Ideal STC)")
    ax2.set_title("(b) Seasonal Profile: Thermal vs. Dust Losses")
    ax2.grid(alpha=0.25)
    ax2.legend(frameon=False, loc="upper left", fontsize=7.4)

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig4_monthly_loss_attribution.png", dpi=300)
    plt.close(fig)

    # --- Figure 5: Dataset Product Separation, Inter-Annual Spread & Parametric Sensitivity ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.8, 4.2))
    # Panel (a): Separate PVGIS TMY, ERA5 2005-2023 (NOAA GSOD rain), and NASA POWER 2022-2025 (alt product)
    era5_df_plot = nasa_yearly_summaries["ERA5_INTERANNUAL_DF"]
    grp_labels = ["PVGIS\nTMY", "ERA5+GSOD\n(2005–2023)", "NASA\n2022", "NASA\n2023", "NASA\n2024", "NASA\n2025"]
    nasa_keys = ["NASA_2022", "NASA_2023", "NASA_2024", "NASA_2025"]

    t_vals = [
        nasa_yearly_summaries["PVGIS_TMY"]["clean"]["temp_loss_pct_of_ideal"],
        float(era5_df_plot["temp_loss_pct_of_ideal"].mean()),
    ] + [nasa_yearly_summaries[k]["clean"]["temp_loss_pct_of_ideal"] for k in nasa_keys]
    m_vals = [
        nasa_yearly_summaries["PVGIS_TMY"]["middle"]["dust_incremental_loss_pct_of_ideal"],
        float(era5_df_plot["gsod_middle_dust_incr_pct"].mean()),
    ] + [nasa_yearly_summaries[k]["middle"]["dust_incremental_loss_pct_of_ideal"] for k in nasa_keys]
    h_vals = [
        nasa_yearly_summaries["PVGIS_TMY"]["high"]["dust_incremental_loss_pct_of_ideal"],
        float(era5_df_plot["gsod_high_dust_incr_pct"].mean()),
    ] + [nasa_yearly_summaries[k]["high"]["dust_incremental_loss_pct_of_ideal"] for k in nasa_keys]

    xi = np.arange(len(grp_labels))
    w = 0.25
    ax1.bar(xi - w, t_vals, width=w, color="#fc8d62", label="Temperature loss")
    ax1.bar(xi, m_vals, width=w, color="#2b8cbe", label="Dust loss (Middle: 30-d)")
    ax1.bar(xi + w, h_vals, width=w, color="#de2d26", label="Dust loss (High: rain-only)")

    # Min-max error bars on ERA5+GSOD 2005-2023 (index 1)
    for x_off, col_name in [(-w, "temp_loss_pct_of_ideal"), (0.0, "gsod_middle_dust_incr_pct"), (w, "gsod_high_dust_incr_pct")]:
        mn = float(era5_df_plot[col_name].mean())
        lo = mn - float(era5_df_plot[col_name].min())
        hi = float(era5_df_plot[col_name].max()) - mn
        ax1.errorbar(1 + x_off, mn, yerr=[[lo], [hi]], fmt="none", ecolor="black", elinewidth=1.1, capsize=2.5)

    ax1.axvline(1.5, color="#666666", linestyle=":", linewidth=1.0)
    ax1.text(3.75, 44.0, "Alternative product\n(NASA POWER)", ha="center", va="center", fontsize=7.5, color="#444444")
    ax1.set_xticks(xi)
    ax1.set_xticklabels(grp_labels, fontsize=8.0)
    ax1.set_ylim(0, 49)
    ax1.set_ylabel("Annual Loss (% of Ideal STC)")
    ax1.set_title("(a) Inter-Annual (ERA5+GSOD) vs. Alt-Product (NASA)")
    ax1.grid(axis="y", alpha=0.25)
    ax1.legend(frameon=False, loc="upper left", fontsize=7.2)

    # Panel (b): Parameter sensitivity of temperature loss
    sens_plot = sens_df.copy()
    y_pos = np.arange(len(sens_plot))
    ax2.barh(y_pos, sens_plot["temp_loss_pct_of_ideal"].values, color="#4c72b0", height=0.58)
    ax2.axvline(t_vals[0], color="#d95f02", linestyle="--", lw=1.3, label=f"Baseline ({t_vals[0]:.2f}%)")
    pretty_labels = [
        r"HJT ($\gamma = -0.26\%\ ^\circ\mathrm{C}^{-1}$, Huasun)",
        r"TOPCon ($\gamma = -0.29\%\ ^\circ\mathrm{C}^{-1}$, Jinko)",
        r"PERC ($\gamma = -0.35\%\ ^\circ\mathrm{C}^{-1}$, baseline)",
        "Albedo = 0.20",
        "Albedo = 0.35 (bright sand)",
        "Tilt = 15°",
        "Tilt = 30°",
    ]
    ax2.set_yticks(y_pos)
    ax2.set_yticklabels(pretty_labels, fontsize=8.0)
    ax2.set_xlabel("Annual Temperature Loss (% of Ideal STC)")
    ax2.set_title("(b) Parametric Sensitivity of Thermal Loss")
    ax2.grid(axis="x", alpha=0.25)
    ax2.legend(frameon=False, loc="lower right")
    for idx_y, val in enumerate(sens_plot["temp_loss_pct_of_ideal"].values):
        ax2.text(val + 0.15, idx_y, f"{val:.2f}%", va="center", fontsize=7.8)
    ax2.set_xlim(0, max(sens_plot["temp_loss_pct_of_ideal"].values) * 1.18)

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig5_sensitivity_uncertainty.png", dpi=300)
    plt.close(fig)


def main() -> None:
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    FIG_DIR.mkdir(parents=True, exist_ok=True)

    tmy_df = load_pvgis_tmy()
    nasa_df = load_nasa_power()
    era5_df = load_era5()
    gsod_rain, met_rain = load_station_precip()

    # 1. Shah et al. (2020) power-law fit verification with uncertainty (df = 2)
    a_shah, b_shah, rmse_shah = fit_shah2020_power_law()
    shah_ci = fit_shah2020_power_law_with_ci()

    # 2. Compute POA (IAM physical primary) & 2 m wind-height-corrected Faiman temperatures on PVGIS TMY
    tmy_poa = compute_poa_irradiance(tmy_df, LATITUDE, LONGITUDE, ELEVATION_M, iam_model="physical")
    ws_tmy_10m = tmy_df["wind_speed"]
    ws_tmy_2m = scale_wind_speed_height(ws_tmy_10m, from_height_m=10.0, to_height_m=2.0, alpha=0.143)
    ws_tmy_2m_rough = scale_wind_speed_height(ws_tmy_10m, from_height_m=10.0, to_height_m=2.0, alpha=0.20)
    t_models = compute_cell_temperatures(
        tmy_poa["poa_effective"], tmy_df["temp_air"], ws_tmy_2m
    )

    # 3. Primary baseline: IAM-on (physical) + 2 m wind-corrected Faiman (alpha = 0.143)
    scenarios = ["clean", "low", "middle", "high"]
    sims_tmy = {}
    tmy_summaries = {}
    for sc in scenarios:
        soil_s = build_soiling_loss_series(tmy_poa.index, sc)
        sim = simulate_dc_output(
            poa_global=tmy_poa["poa_effective"],
            temp_air=tmy_df["temp_air"],
            wind_speed=ws_tmy_2m,
            soiling_loss=soil_s,
            temp_model="faiman",
        )
        sims_tmy[sc] = sim
        tmy_summaries[sc] = summarize_simulation(sim)

    # Baseline comparison table (IAM-on+2m vs IAM-on+10m vs IAM-on+2m rough vs Legacy No-IAM+10m)
    baseline_comp_rows = []
    for b_lbl, g_ser, w_ser in [
        ("Primary: IAM physical + Faiman 2 m (alpha=0.143)", tmy_poa["poa_effective"], ws_tmy_2m),
        ("Alt wind: IAM physical + Faiman 10 m (unadjusted)", tmy_poa["poa_effective"], ws_tmy_10m),
        ("Rough terrain: IAM physical + Faiman 2 m (alpha=0.20)", tmy_poa["poa_effective"], ws_tmy_2m_rough),
        ("Legacy ref: No IAM + Faiman 10 m", tmy_poa["poa_global"], ws_tmy_10m),
    ]:
        for sc in scenarios:
            s_b = build_soiling_loss_series(tmy_poa.index, sc)
            sm_b = summarize_simulation(simulate_dc_output(g_ser, tmy_df["temp_air"], w_ser, s_b, temp_model="faiman"))
            sm_b["baseline_case"] = b_lbl
            sm_b["scenario"] = sc
            baseline_comp_rows.append(sm_b)
    pd.DataFrame(baseline_comp_rows).to_csv(RESULTS_DIR / "baseline_comparison.csv", index=False)

    # 4. Thermal model comparison across ALL scenarios (IAM physical; Faiman uses 2 m wind, SAPM uses 10 m wind)
    thermal_rows = []
    thermal_all_rows = []
    for tm_key, tm_name, tm_ws in [
        ("faiman", "Faiman (2008, 2 m wind)", ws_tmy_2m),
        ("sapm_gp", "SAPM Open-Rack Glass/Polymer (10 m wind)", ws_tmy_10m),
        ("sapm_gg", "SAPM Open-Rack Glass/Glass (10 m wind)", ws_tmy_10m),
        ("pvsyst", "PVsyst Freestanding (wind-indep.)", ws_tmy_10m),
    ]:
        for sc in scenarios:
            soil_sc = build_soiling_loss_series(tmy_poa.index, sc)
            sim_tm = simulate_dc_output(
                tmy_poa["poa_effective"],
                tmy_df["temp_air"],
                tm_ws,
                soil_sc,
                temp_model=tm_key,
            )
            s_tm = summarize_simulation(sim_tm)
            s_tm["model_key"] = tm_key
            s_tm["model_name"] = tm_name
            s_tm["scenario"] = sc
            thermal_all_rows.append(s_tm)
            if sc == "middle":
                thermal_rows.append(dict(s_tm))
    thermal_comp_df = pd.DataFrame(thermal_rows)
    thermal_comp_df.to_csv(RESULTS_DIR / "thermal_model_comparison.csv", index=False)
    pd.DataFrame(thermal_all_rows).to_csv(RESULTS_DIR / "thermal_model_all_scenarios.csv", index=False)

    # 5. Monthly breakdown table for PVGIS TMY (IAM physical + 2 m Faiman primary)
    scale_kwh_kwp = (1000.0 / DEFAULT_PDC0_W) / 1000.0
    m_df = pd.DataFrame(index=range(1, 13))
    m_df.index.name = "month"
    m_df["ghi_kwh_m2"] = (tmy_df["ghi"].groupby(tmy_df.index.month).sum() / 1000.0).round(2)
    m_df["poa_no_iam_kwh_m2"] = (tmy_poa["poa_global"].groupby(tmy_poa.index.month).sum() / 1000.0).round(2)
    m_df["poa_kwh_m2"] = (tmy_poa["poa_effective"].groupby(tmy_poa.index.month).sum() / 1000.0).round(2)
    daytime = tmy_poa["poa_effective"] > 10.0
    m_df["daytime_tair_mean_c"] = tmy_df.loc[daytime, "temp_air"].groupby(tmy_df.loc[daytime].index.month).mean().round(2)
    m_df["daytime_tcell_mean_c"] = t_models.loc[daytime, "temp_cell_faiman"].groupby(t_models.loc[daytime].index.month).mean().round(2)
    m_df["ideal_stc_kwh_kwp"] = (sims_tmy["clean"]["p_ideal_w"].groupby(sims_tmy["clean"].index.month).sum() * scale_kwh_kwp).round(2)
    m_df["clean_thermal_kwh_kwp"] = (sims_tmy["clean"]["p_clean_thermal_w"].groupby(sims_tmy["clean"].index.month).sum() * scale_kwh_kwp).round(2)
    m_df["temp_loss_pct"] = ((1.0 - m_df["clean_thermal_kwh_kwp"] / m_df["ideal_stc_kwh_kwp"]) * 100.0).round(2)
    for sc in ["low", "middle", "high"]:
        col_y = f"{sc}_combined_kwh_kwp"
        col_dl = f"{sc}_dust_incr_loss_pct"
        m_df[col_y] = (sims_tmy[sc]["p_combined_w"].groupby(sims_tmy[sc].index.month).sum() * scale_kwh_kwp).round(2)
        m_df[col_dl] = (((m_df["clean_thermal_kwh_kwp"] - m_df[col_y]) / m_df["ideal_stc_kwh_kwp"]) * 100.0).round(2)
    m_df.to_csv(RESULTS_DIR / "monthly_breakdown.csv")

    # 6. Round 2 Item 3: 19-year (2005-2023) & 20-year (2005-2024) inter-annual runs with NOAA GSOD station 41217 rain
    #    (primary) and ERA5 rain (sensitivity), under IAM-physical + 2 m Faiman baseline
    era5_rows = []
    for yr in range(2005, 2025):
        sub_e = era5_df[era5_df.index.year == yr]
        poa_e = compute_poa_irradiance(
            sub_e, LATITUDE, LONGITUDE, ELEVATION_M, solar_time_offset_minutes=-30.0, iam_model="physical"
        )
        ws_e_2m = scale_wind_speed_height(sub_e["wind_speed"], 10.0, 2.0, alpha=0.143)
        daily_rain_e = sub_e["precip_mm"].resample("D").sum()
        daily_rain_gsod = gsod_rain[gsod_rain.index.year == yr].dropna()

        yr_gsod = {}
        yr_era5rain = {}
        for sc in scenarios:
            s_g = build_soiling_loss_series(poa_e.index, sc, daily_precip_mm=daily_rain_gsod, rain_threshold_mm=5.0)
            yr_gsod[sc] = summarize_simulation(
                simulate_dc_output(poa_e["poa_effective"], sub_e["temp_air"], ws_e_2m, s_g, temp_model="faiman")
            )
            s_er = build_soiling_loss_series(poa_e.index, sc, daily_precip_mm=daily_rain_e, rain_threshold_mm=5.0)
            yr_era5rain[sc] = summarize_simulation(
                simulate_dc_output(poa_e["poa_effective"], sub_e["temp_air"], ws_e_2m, s_er, temp_model="faiman")
            )

        ghi_e = float(sub_e["ghi"].sum() / 1000.0)
        dni_e = float(sub_e["dni"].sum() / 1000.0)
        dhi_e = float(sub_e["dhi"].sum() / 1000.0)
        poa_noiam_yr = float(poa_e["poa_global"].sum() / 1000.0)
        poa_eff_yr = yr_gsod["clean"]["annual_poa_kwh_m2"]
        era5_rows.append(
            {
                "year": yr,
                "ghi_kwh_m2": round(ghi_e, 2),
                "dni_kwh_m2": round(dni_e, 2),
                "dhi_kwh_m2": round(dhi_e, 2),
                "dhi_fraction": round(dhi_e / ghi_e, 4),
                "poa_no_iam_kwh_m2": round(poa_noiam_yr, 2),
                "poa_kwh_m2": poa_eff_yr,
                "transposition_gain_poa_ghi": round(poa_noiam_yr / ghi_e, 4),
                "clean_thermal_kwh_kwp": yr_gsod["clean"]["clean_thermal_yield_kwh_kwp"],
                "temp_loss_pct_of_ideal": yr_gsod["clean"]["temp_loss_pct_of_ideal"],
                "gsod_valid_rain_days": int(len(daily_rain_gsod)),
                "gsod_precip_mm": round(float(daily_rain_gsod.sum()), 2),
                "gsod_rain_events_ge_5mm": int((daily_rain_gsod >= 5.0).sum()),
                "gsod_middle_dust_incr_pct": yr_gsod["middle"]["dust_incremental_loss_pct_of_ideal"],
                "gsod_high_dust_incr_pct": yr_gsod["high"]["dust_incremental_loss_pct_of_ideal"],
                "gsod_high_combined_loss_pct": yr_gsod["high"]["combined_loss_pct_of_ideal"],
                "era5_precip_mm": round(float(daily_rain_e.sum()), 2),
                "era5_rain_events_ge_5mm": int((daily_rain_e >= 5.0).sum()),
                "era5_middle_dust_incr_pct": yr_era5rain["middle"]["dust_incremental_loss_pct_of_ideal"],
                "era5_high_dust_incr_pct": yr_era5rain["high"]["dust_incremental_loss_pct_of_ideal"],
            }
        )
    era5_all_df = pd.DataFrame(era5_rows)
    era5_all_df.to_csv(RESULTS_DIR / "era5_gsod_interannual_2005_2024.csv", index=False)
    era5_interannual_df = era5_all_df[era5_all_df["year"] <= 2023].copy()
    era5_interannual_df.to_csv(RESULTS_DIR / "era5_interannual_2005_2023.csv", index=False)

    # 6b. NASA POWER 2022-2025 alternative-product sensitivity (same IAM physical + 2 m Faiman baseline)
    nasa_yearly_summaries = {"PVGIS_TMY": tmy_summaries}
    dataset_rows = [
        {
            "dataset": "PVGIS_TMY",
            "product_role": "Primary TMY baseline (SARAH3/ERA5, IAM+2m)",
            "ghi_kwh_m2": round(float(tmy_df["ghi"].sum() / 1000.0), 2),
            "dni_kwh_m2": round(float(tmy_df["dni"].sum() / 1000.0), 2),
            "dhi_kwh_m2": round(float(tmy_df["dhi"].sum() / 1000.0), 2),
            "dhi_fraction": round(float(tmy_df["dhi"].sum() / tmy_df["ghi"].sum()), 4),
            "poa_no_iam_kwh_m2": round(float(tmy_poa["poa_global"].sum() / 1000.0), 2),
            "poa_eff_iam_kwh_m2": tmy_summaries["clean"]["annual_poa_kwh_m2"],
            "transposition_gain_poa_ghi": round(
                float(tmy_poa["poa_global"].sum() / 1000.0) / float(tmy_df["ghi"].sum() / 1000.0), 4
            ),
            "clean_thermal_kwh_kwp": tmy_summaries["clean"]["clean_thermal_yield_kwh_kwp"],
            "temp_loss_pct": tmy_summaries["clean"]["temp_loss_pct_of_ideal"],
            "middle_dust_incr_pct": tmy_summaries["middle"]["dust_incremental_loss_pct_of_ideal"],
            "high_dust_incr_pct": tmy_summaries["high"]["dust_incremental_loss_pct_of_ideal"],
            "rain_days_ge_5mm": 2.0,
            "annual_precip_mm": np.nan,
        },
        {
            "dataset": "ERA5_GSOD_2005_2023_MEAN",
            "product_role": "19-yr ERA5 met + GSOD 41217 rain (IAM+2m)",
            "ghi_kwh_m2": round(float(era5_interannual_df["ghi_kwh_m2"].mean()), 2),
            "dni_kwh_m2": round(float(era5_interannual_df["dni_kwh_m2"].mean()), 2),
            "dhi_kwh_m2": round(float(era5_interannual_df["dhi_kwh_m2"].mean()), 2),
            "dhi_fraction": round(float(era5_interannual_df["dhi_fraction"].mean()), 4),
            "poa_no_iam_kwh_m2": round(float(era5_interannual_df["poa_no_iam_kwh_m2"].mean()), 2),
            "poa_eff_iam_kwh_m2": round(float(era5_interannual_df["poa_kwh_m2"].mean()), 2),
            "transposition_gain_poa_ghi": round(float(era5_interannual_df["transposition_gain_poa_ghi"].mean()), 4),
            "clean_thermal_kwh_kwp": round(float(era5_interannual_df["clean_thermal_kwh_kwp"].mean()), 2),
            "temp_loss_pct": round(float(era5_interannual_df["temp_loss_pct_of_ideal"].mean()), 2),
            "middle_dust_incr_pct": round(float(era5_interannual_df["gsod_middle_dust_incr_pct"].mean()), 2),
            "high_dust_incr_pct": round(float(era5_interannual_df["gsod_high_dust_incr_pct"].mean()), 2),
            "rain_days_ge_5mm": round(float(era5_interannual_df["gsod_rain_events_ge_5mm"].mean()), 2),
            "annual_precip_mm": round(float(era5_interannual_df["gsod_precip_mm"].mean()), 2),
        },
    ]

    for yr in sorted(nasa_df.index.year.unique()):
        sub = nasa_df[nasa_df.index.year == yr]
        poa_y = compute_poa_irradiance(sub, LATITUDE, LONGITUDE, ELEVATION_M, iam_model="physical")
        ws_n_2m = scale_wind_speed_height(sub["wind_speed"], 10.0, 2.0, alpha=0.143)
        daily_rain = sub["PRECTOTCORR"].resample("D").sum()
        yr_sum = {}
        for sc in scenarios:
            soil_y = build_soiling_loss_series(poa_y.index, sc, daily_precip_mm=daily_rain, rain_threshold_mm=5.0)
            sim_y = simulate_dc_output(
                poa_y["poa_effective"], sub["temp_air"], ws_n_2m, soil_y, temp_model="faiman"
            )
            yr_sum[sc] = summarize_simulation(sim_y)
        yr_sum["rain_events_ge_5mm"] = int((daily_rain >= 5.0).sum())
        yr_sum["annual_precip_mm"] = round(float(daily_rain.sum()), 2)
        nasa_yearly_summaries[f"NASA_{yr}"] = yr_sum

        ghi_n = float(sub["ghi"].sum() / 1000.0)
        dni_n = float(sub["dni"].sum() / 1000.0)
        dhi_n = float(sub["dhi"].sum() / 1000.0)
        poa_noiam_n = float(poa_y["poa_global"].sum() / 1000.0)
        poa_eff_n = yr_sum["clean"]["annual_poa_kwh_m2"]
        dataset_rows.append(
            {
                "dataset": f"NASA_POWER_{yr}",
                "product_role": "Alternative product sensitivity (MERRA2/SYN1DEG, IAM+2m)",
                "ghi_kwh_m2": round(ghi_n, 2),
                "dni_kwh_m2": round(dni_n, 2),
                "dhi_kwh_m2": round(dhi_n, 2),
                "dhi_fraction": round(dhi_n / ghi_n, 4),
                "poa_no_iam_kwh_m2": round(poa_noiam_n, 2),
                "poa_eff_iam_kwh_m2": poa_eff_n,
                "transposition_gain_poa_ghi": round(poa_noiam_n / ghi_n, 4),
                "clean_thermal_kwh_kwp": yr_sum["clean"]["clean_thermal_yield_kwh_kwp"],
                "temp_loss_pct": yr_sum["clean"]["temp_loss_pct_of_ideal"],
                "middle_dust_incr_pct": yr_sum["middle"]["dust_incremental_loss_pct_of_ideal"],
                "high_dust_incr_pct": yr_sum["high"]["dust_incremental_loss_pct_of_ideal"],
                "rain_days_ge_5mm": yr_sum["rain_events_ge_5mm"],
                "annual_precip_mm": yr_sum["annual_precip_mm"],
            }
        )
    dataset_comp_df = pd.DataFrame(dataset_rows)
    dataset_comp_df.to_csv(RESULTS_DIR / "dataset_comparison.csv", index=False)

    # 6b2. Round 2 Item 2: Ground comparison against Mokhtar et al. (2010) [Mirfa/Abu Dhabi 2008] & -7% GHI sensitivity
    mokhtar_ghi, mokhtar_dni = 2044.0, 1800.0
    e08 = era5_all_df[era5_all_df["year"] == 2008].iloc[0]
    nasa_mean_ghi = float(np.mean([r["ghi_kwh_m2"] for r in dataset_rows if r["dataset"].startswith("NASA_POWER_")]))
    nasa_mean_dni = float(np.mean([r["dni_kwh_m2"] for r in dataset_rows if r["dataset"].startswith("NASA_POWER_")]))
    nasa_mean_dhi = float(np.mean([r["dhi_kwh_m2"] for r in dataset_rows if r["dataset"].startswith("NASA_POWER_")]))
    ground_rows = [
        {
            "source": "Mokhtar et al. (2010) [2008 Mirfa/Abu Dhabi ground]",
            "ghi_kwh_m2": mokhtar_ghi,
            "dni_kwh_m2": mokhtar_dni,
            "dhi_kwh_m2": np.nan,
            "dhi_pct_of_ghi": np.nan,
            "ghi_bias_vs_mokhtar_pct": 0.0,
            "dni_bias_vs_mokhtar_pct": 0.0,
        },
        {
            "source": "PVGIS TMY (SARAH3/ERA5)",
            "ghi_kwh_m2": round(float(tmy_df["ghi"].sum() / 1000.0), 2),
            "dni_kwh_m2": round(float(tmy_df["dni"].sum() / 1000.0), 2),
            "dhi_kwh_m2": round(float(tmy_df["dhi"].sum() / 1000.0), 2),
            "dhi_pct_of_ghi": round(float(tmy_df["dhi"].sum() / tmy_df["ghi"].sum() * 100.0), 2),
            "ghi_bias_vs_mokhtar_pct": round((float(tmy_df["ghi"].sum() / 1000.0) / mokhtar_ghi - 1.0) * 100.0, 2),
            "dni_bias_vs_mokhtar_pct": round((float(tmy_df["dni"].sum() / 1000.0) / mokhtar_dni - 1.0) * 100.0, 2),
        },
        {
            "source": "ERA5 2008 (matched year)",
            "ghi_kwh_m2": float(e08["ghi_kwh_m2"]),
            "dni_kwh_m2": float(e08["dni_kwh_m2"]),
            "dhi_kwh_m2": float(e08["dhi_kwh_m2"]),
            "dhi_pct_of_ghi": round(float(e08["dhi_fraction"]) * 100.0, 2),
            "ghi_bias_vs_mokhtar_pct": round((float(e08["ghi_kwh_m2"]) / mokhtar_ghi - 1.0) * 100.0, 2),
            "dni_bias_vs_mokhtar_pct": round((float(e08["dni_kwh_m2"]) / mokhtar_dni - 1.0) * 100.0, 2),
        },
        {
            "source": "ERA5 2005-2023 Mean",
            "ghi_kwh_m2": round(float(era5_interannual_df["ghi_kwh_m2"].mean()), 2),
            "dni_kwh_m2": round(float(era5_interannual_df["dni_kwh_m2"].mean()), 2),
            "dhi_kwh_m2": round(float(era5_interannual_df["dhi_kwh_m2"].mean()), 2),
            "dhi_pct_of_ghi": round(float(era5_interannual_df["dhi_fraction"].mean()) * 100.0, 2),
            "ghi_bias_vs_mokhtar_pct": round((float(era5_interannual_df["ghi_kwh_m2"].mean()) / mokhtar_ghi - 1.0) * 100.0, 2),
            "dni_bias_vs_mokhtar_pct": round((float(era5_interannual_df["dni_kwh_m2"].mean()) / mokhtar_dni - 1.0) * 100.0, 2),
        },
        {
            "source": "NASA POWER 2022-2025 Mean",
            "ghi_kwh_m2": round(nasa_mean_ghi, 2),
            "dni_kwh_m2": round(nasa_mean_dni, 2),
            "dhi_kwh_m2": round(nasa_mean_dhi, 2),
            "dhi_pct_of_ghi": round(nasa_mean_dhi / nasa_mean_ghi * 100.0, 2),
            "ghi_bias_vs_mokhtar_pct": round((nasa_mean_ghi / mokhtar_ghi - 1.0) * 100.0, 2),
            "dni_bias_vs_mokhtar_pct": round((nasa_mean_dni / mokhtar_dni - 1.0) * 100.0, 2),
        },
    ]
    pd.DataFrame(ground_rows).to_csv(RESULTS_DIR / "ground_comparison_mokhtar2010.csv", index=False)

    # -7% GHI bias sensitivity on absolute yield (kWh/kWp) under primary baseline
    ghi_m7_rows = []
    for sc in scenarios:
        s_m7 = build_soiling_loss_series(tmy_poa.index, sc)
        sm_base = tmy_summaries[sc]
        sm_m7 = summarize_simulation(
            simulate_dc_output(tmy_poa["poa_effective"] * 0.93, tmy_df["temp_air"], ws_tmy_2m, s_m7, temp_model="faiman")
        )
        ghi_m7_rows.append(
            {
                "scenario": sc,
                "baseline_yield_kwh_kwp": sm_base["combined_yield_kwh_kwp"],
                "minus7pct_ghi_yield_kwh_kwp": sm_m7["combined_yield_kwh_kwp"],
                "yield_delta_kwh_kwp": round(sm_m7["combined_yield_kwh_kwp"] - sm_base["combined_yield_kwh_kwp"], 2),
                "yield_delta_pct": round((sm_m7["combined_yield_kwh_kwp"] / sm_base["combined_yield_kwh_kwp"] - 1.0) * 100.0, 2),
                "temp_loss_pct_at_minus7": sm_m7["temp_loss_pct_of_ideal"],
            }
        )
    pd.DataFrame(ghi_m7_rows).to_csv(RESULTS_DIR / "ghi_bias_minus7pct_sensitivity.csv", index=False)

    # 6c. Task 3 + Round 2: Independent Rainfall Comparison & Parametric Rain-Reset Sensitivity (IAM-on + 2 m Faiman)
    rain_sources_rows = []
    era5_daily_rain = era5_df["precip_mm"].resample("D").sum()
    for yr in [2022, 2023, 2024, 2025]:
        sub_n = nasa_df[nasa_df.index.year == yr]
        poa_n = compute_poa_irradiance(sub_n, LATITUDE, LONGITUDE, ELEVATION_M, iam_model="physical")
        ws_n_2m = scale_wind_speed_height(sub_n["wind_speed"], 10.0, 2.0, PRIMARY_WIND_ALPHA)
        sub_e = era5_df[era5_df.index.year == yr]
        poa_e = compute_poa_irradiance(
            sub_e, LATITUDE, LONGITUDE, ELEVATION_M, solar_time_offset_minutes=-30.0, iam_model="physical"
        )
        ws_e_2m = scale_wind_speed_height(sub_e["wind_speed"], 10.0, 2.0, PRIMARY_WIND_ALPHA)
        rain_map = {
            "NASA_POWER_PRECTOTCORR": sub_n["PRECTOTCORR"].resample("D").sum(),
            "ERA5_precip": era5_daily_rain[era5_daily_rain.index.year == yr],
            "NOAA_GSOD_41217": gsod_rain[gsod_rain.index.year == yr],
            "Meteostat_41217": met_rain[met_rain.index.year == yr],
        }
        for r_name, r_series in rain_map.items():
            valid_r = r_series.dropna()
            ann_mm = round(float(valid_r.sum()), 2)
            ge5 = int((valid_r >= 5.0).sum())
            # Evaluate on NASA POWER meteorology (IAM-on + 2 m Faiman)
            soil_m_n = build_soiling_loss_series(poa_n.index, "middle", daily_precip_mm=valid_r, rain_threshold_mm=5.0)
            soil_h_n = build_soiling_loss_series(poa_n.index, "high", daily_precip_mm=valid_r, rain_threshold_mm=5.0)
            sum_m_n = summarize_simulation(simulate_dc_output(poa_n["poa_effective"], sub_n["temp_air"], ws_n_2m, soil_m_n))
            sum_h_n = summarize_simulation(simulate_dc_output(poa_n["poa_effective"], sub_n["temp_air"], ws_n_2m, soil_h_n))
            # Also evaluate on ERA5 meteorology (IAM-on + 2 m Faiman)
            soil_m_e = build_soiling_loss_series(poa_e.index, "middle", daily_precip_mm=valid_r, rain_threshold_mm=5.0)
            soil_h_e = build_soiling_loss_series(poa_e.index, "high", daily_precip_mm=valid_r, rain_threshold_mm=5.0)
            sum_m_e = summarize_simulation(simulate_dc_output(poa_e["poa_effective"], sub_e["temp_air"], ws_e_2m, soil_m_e))
            sum_h_e = summarize_simulation(simulate_dc_output(poa_e["poa_effective"], sub_e["temp_air"], ws_e_2m, soil_h_e))
            rain_sources_rows.append(
                {
                    "year": yr,
                    "rain_source": r_name,
                    "valid_days": int(len(valid_r)),
                    "annual_precip_mm": ann_mm,
                    "rain_days_ge_5mm": ge5,
                    "nasa_met_middle_dust_incr_pct": sum_m_n["dust_incremental_loss_pct_of_ideal"],
                    "nasa_met_high_dust_incr_pct": sum_h_n["dust_incremental_loss_pct_of_ideal"],
                    "era5_met_middle_dust_incr_pct": sum_m_e["dust_incremental_loss_pct_of_ideal"],
                    "era5_met_high_dust_incr_pct": sum_h_e["dust_incremental_loss_pct_of_ideal"],
                }
            )
    rainfall_sens_df = pd.DataFrame(rain_sources_rows)
    rainfall_sens_df.to_csv(RESULTS_DIR / "rainfall_sensitivity.csv", index=False)

    # Parametric rain-reset fraction (0.3, 0.6, 1.0), light-rain cementation, and TMY rain timing (IAM-on + 2 m Faiman)
    param_rain_rows = []
    # (a) PVGIS TMY High-dust under Day (35, 340) vs Climatological Jan/Mar median (15, 74)
    for timing_label, r_days in [("TMY_baseline_d35_d340", (35, 340)), ("TMY_climatology_Jan15_Mar15", (15, 74))]:
        for f_rst in [0.3, 0.6, 1.0]:
            s_p = build_soiling_loss_series(
                tmy_poa.index, "high", rain_reset_fraction=f_rst, tmy_rain_days=r_days
            )
            sm = summarize_simulation(simulate_dc_output(tmy_poa["poa_effective"], tmy_df["temp_air"], ws_tmy_2m, s_p))
            param_rain_rows.append(
                {
                    "case": timing_label,
                    "rain_reset_fraction": f_rst,
                    "cementation_penalty_frac": 0.0,
                    "high_dust_incr_pct": sm["dust_incremental_loss_pct_of_ideal"],
                    "high_combined_loss_pct": sm["combined_loss_pct_of_ideal"],
                }
            )
    # (b) ERA5 2023 & 2024 with NOAA GSOD airport rain: reset_fraction = 0.3, 0.6, 1.0 + cementation case
    for yr in [2023, 2024]:
        sub_e = era5_df[era5_df.index.year == yr]
        poa_e = compute_poa_irradiance(
            sub_e, LATITUDE, LONGITUDE, ELEVATION_M, solar_time_offset_minutes=-30.0, iam_model="physical"
        )
        ws_e_2m = scale_wind_speed_height(sub_e["wind_speed"], 10.0, 2.0, PRIMARY_WIND_ALPHA)
        g_yr = gsod_rain[gsod_rain.index.year == yr].dropna()
        for f_rst, cem in [(0.3, 0.0), (0.6, 0.0), (1.0, 0.0), (0.6, 0.005)]:
            s_p = build_soiling_loss_series(
                poa_e.index,
                "high",
                daily_precip_mm=g_yr,
                rain_threshold_mm=5.0,
                rain_reset_fraction=f_rst,
                cementation_penalty_frac=cem,
            )
            sm = summarize_simulation(simulate_dc_output(poa_e["poa_effective"], sub_e["temp_air"], ws_e_2m, s_p))
            param_rain_rows.append(
                {
                    "case": f"ERA5_{yr}_with_GSOD_rain" + ("_cementation" if cem > 0 else ""),
                    "rain_reset_fraction": f_rst,
                    "cementation_penalty_frac": cem,
                    "high_dust_incr_pct": sm["dust_incremental_loss_pct_of_ideal"],
                    "high_combined_loss_pct": sm["combined_loss_pct_of_ideal"],
                }
            )
    param_rain_df = pd.DataFrame(param_rain_rows)
    param_rain_df.to_csv(RESULTS_DIR / "rainfall_reset_parametric.csv", index=False)

    # 6d. Task 4 + Round 2 Item 4: Thermal-dust coupling sweep (f = 0, 0.25, 0.5, 1.0) on primary baseline
    #     plus seasonal covariance decomposition at f = 1.0
    coupling_rows = []
    for f_heat in [0.0, 0.25, 0.5, 1.0]:
        for sc in ["low", "middle", "high"]:
            soil_c = build_soiling_loss_series(tmy_poa.index, sc)
            sim_c = simulate_dc_output(
                tmy_poa["poa_effective"],
                tmy_df["temp_air"],
                ws_tmy_2m,
                soil_c,
                temp_model="faiman",
                dust_heat_fraction=f_heat,
            )
            sm_c = summarize_simulation(sim_c)
            ann_mean_prod_pct = -100.0 * (sm_c["temp_loss_pct_of_ideal"] / 100.0) * (sm_c["dust_isothermal_loss_pct_of_ideal"] / 100.0)
            seas_cov_pct = sm_c["thermal_dust_interaction_pct_of_ideal"] - ann_mean_prod_pct
            coupling_rows.append(
                {
                    "dust_heat_fraction_f": f_heat,
                    "scenario": sc,
                    "coupled_yield_kwh_kwp": sm_c["combined_yield_kwh_kwp"],
                    "dust_incremental_loss_pct": sm_c["dust_incremental_loss_pct_of_ideal"],
                    "combined_loss_pct": sm_c["combined_loss_pct_of_ideal"],
                    "interaction_pct": sm_c["thermal_dust_interaction_pct_of_ideal"],
                    "annual_mean_product_pct": round(ann_mean_prod_pct, 2),
                    "seasonal_cov_plus_cooling_pct": round(seas_cov_pct, 2),
                    "poa_weighted_tcell_soiled_c": sm_c["poa_weighted_tcell_soiled_c"],
                }
            )
    coupling_df = pd.DataFrame(coupling_rows)
    coupling_df.to_csv(RESULTS_DIR / "thermal_dust_coupling.csv", index=False)

    # 7. Parametric sensitivity (on primary IAM-physical + 2 m Faiman baseline)
    sens_cases = [
        ("HJT (-0.0026 /C, Huasun)", dict(gamma=-0.0026, albedo=DEFAULT_ALBEDO, tilt=DEFAULT_TILT_DEG)),
        ("TOPCon (-0.0029 /C, Jinko)", dict(gamma=-0.0029, albedo=DEFAULT_ALBEDO, tilt=DEFAULT_TILT_DEG)),
        ("PERC (-0.0035 /C, baseline)", dict(gamma=DEFAULT_GAMMA_PDC, albedo=DEFAULT_ALBEDO, tilt=DEFAULT_TILT_DEG)),
        ("Albedo = 0.20", dict(gamma=DEFAULT_GAMMA_PDC, albedo=0.20, tilt=DEFAULT_TILT_DEG)),
        ("Albedo = 0.35 (bright sand)", dict(gamma=DEFAULT_GAMMA_PDC, albedo=0.35, tilt=DEFAULT_TILT_DEG)),
        ("Tilt = 15 deg", dict(gamma=DEFAULT_GAMMA_PDC, albedo=DEFAULT_ALBEDO, tilt=15.0)),
        ("Tilt = 30 deg", dict(gamma=DEFAULT_GAMMA_PDC, albedo=DEFAULT_ALBEDO, tilt=30.0)),
    ]
    sens_rows = []
    for label, cfg in sens_cases:
        poa_s = compute_poa_irradiance(
            tmy_df, LATITUDE, LONGITUDE, ELEVATION_M, surface_tilt=cfg["tilt"], albedo=cfg["albedo"], iam_model="physical"
        )
        soil_mid = build_soiling_loss_series(poa_s.index, "middle")
        sim_s = simulate_dc_output(
            poa_s["poa_effective"],
            tmy_df["temp_air"],
            ws_tmy_2m,
            soil_mid,
            gamma_pdc=cfg["gamma"],
            temp_model="faiman",
        )
        res_s = summarize_simulation(sim_s)
        res_s["case"] = label
        sens_rows.append(res_s)
    sens_df = pd.DataFrame(sens_rows)
    sens_df.to_csv(RESULTS_DIR / "sensitivity_analysis.csv", index=False)

    # Task 5a: IAM effect on PVGIS TMY (physical & ashrae vs unadjusted POA, 2 m Faiman)
    iam_rows = []
    no_iam_clean_2m = summarize_simulation(
        simulate_dc_output(tmy_poa["poa_global"], tmy_df["temp_air"], ws_tmy_2m, build_soiling_loss_series(tmy_poa.index, "clean"), temp_model="faiman")
    )["clean_thermal_yield_kwh_kwp"]
    for iam_key in [None, "physical", "ashrae"]:
        poa_i = compute_poa_irradiance(tmy_df, LATITUDE, LONGITUDE, ELEVATION_M, iam_model=iam_key)
        g_col = "poa_effective" if iam_key else "poa_global"
        soil_mid = build_soiling_loss_series(poa_i.index, "middle")
        sim_i = simulate_dc_output(poa_i[g_col], tmy_df["temp_air"], ws_tmy_2m, soil_mid, temp_model="faiman")
        sm_i = summarize_simulation(sim_i)
        iam_rows.append(
            {
                "iam_model": iam_key or "none",
                "effective_poa_kwh_m2": sm_i["annual_poa_kwh_m2"],
                "clean_thermal_yield_kwh_kwp": sm_i["clean_thermal_yield_kwh_kwp"],
                "middle_combined_yield_kwh_kwp": sm_i["combined_yield_kwh_kwp"],
                "iam_optical_loss_pct_vs_no_iam": round((1.0 - sm_i["clean_thermal_yield_kwh_kwp"] / no_iam_clean_2m) * 100.0, 2),
                "temp_loss_pct_of_ideal": sm_i["temp_loss_pct_of_ideal"],
            }
        )
    pd.DataFrame(iam_rows).to_csv(RESULTS_DIR / "iam_comparison.csv", index=False)

    # Task 5b: Tilt (0-40 deg in 5 deg steps), Azimuth (150-210 deg in 15 deg steps), and Module Class comparison in kWh/kWp
    eng_rows = []
    for tilt_deg in range(0, 45, 5):
        poa_t = compute_poa_irradiance(
            tmy_df, LATITUDE, LONGITUDE, ELEVATION_M, surface_tilt=float(tilt_deg), surface_azimuth=180.0, iam_model="physical"
        )
        poa_t_noiam = poa_t["poa_global"]
        poa_t_iam = poa_t["poa_effective"]
        soil_mid = build_soiling_loss_series(poa_t.index, "middle")
        sm_noiam = summarize_simulation(simulate_dc_output(poa_t_noiam, tmy_df["temp_air"], ws_tmy_2m, soil_mid))
        sm_iam = summarize_simulation(simulate_dc_output(poa_t_iam, tmy_df["temp_air"], ws_tmy_2m, soil_mid))
        eng_rows.append(
            {
                "sweep_type": "tilt_deg",
                "parameter_value": float(tilt_deg),
                "azimuth_deg": 180.0,
                "gamma_pdc": DEFAULT_GAMMA_PDC,
                "poa_no_iam_kwh_m2": sm_noiam["annual_poa_kwh_m2"],
                "poa_iam_phys_kwh_m2": sm_iam["annual_poa_kwh_m2"],
                "clean_yield_no_iam_kwh_kwp": sm_noiam["clean_thermal_yield_kwh_kwp"],
                "clean_yield_iam_phys_kwh_kwp": sm_iam["clean_thermal_yield_kwh_kwp"],
                "middle_yield_iam_phys_kwh_kwp": sm_iam["combined_yield_kwh_kwp"],
                "temp_loss_pct": sm_iam["temp_loss_pct_of_ideal"],
            }
        )
    for az_deg in [150.0, 165.0, 180.0, 195.0, 210.0]:
        poa_a = compute_poa_irradiance(
            tmy_df, LATITUDE, LONGITUDE, ELEVATION_M, surface_tilt=DEFAULT_TILT_DEG, surface_azimuth=az_deg, iam_model="physical"
        )
        soil_mid = build_soiling_loss_series(poa_a.index, "middle")
        sm_noiam = summarize_simulation(simulate_dc_output(poa_a["poa_global"], tmy_df["temp_air"], ws_tmy_2m, soil_mid))
        sm_iam = summarize_simulation(simulate_dc_output(poa_a["poa_effective"], tmy_df["temp_air"], ws_tmy_2m, soil_mid))
        eng_rows.append(
            {
                "sweep_type": "azimuth_deg",
                "parameter_value": az_deg,
                "azimuth_deg": az_deg,
                "gamma_pdc": DEFAULT_GAMMA_PDC,
                "poa_no_iam_kwh_m2": sm_noiam["annual_poa_kwh_m2"],
                "poa_iam_phys_kwh_m2": sm_iam["annual_poa_kwh_m2"],
                "clean_yield_no_iam_kwh_kwp": sm_noiam["clean_thermal_yield_kwh_kwp"],
                "clean_yield_iam_phys_kwh_kwp": sm_iam["clean_thermal_yield_kwh_kwp"],
                "middle_yield_iam_phys_kwh_kwp": sm_iam["combined_yield_kwh_kwp"],
                "temp_loss_pct": sm_iam["temp_loss_pct_of_ideal"],
            }
        )
    for cls_name, g_val in [
        ("PERC (-0.35%/C)", -0.0035),
        ("PERC_LONGi (-0.34%/C)", -0.0034),
        ("TOPCon (-0.30%/C)", -0.0030),
        ("TOPCon_Jinko (-0.29%/C)", -0.0029),
        ("HJT_Huasun (-0.26%/C)", -0.0026),
        ("HJT_CSI (-0.24%/C)", -0.0024),
    ]:
        poa_m = compute_poa_irradiance(tmy_df, LATITUDE, LONGITUDE, ELEVATION_M, iam_model="physical")
        soil_mid = build_soiling_loss_series(poa_m.index, "middle")
        sm_noiam = summarize_simulation(
            simulate_dc_output(poa_m["poa_global"], tmy_df["temp_air"], ws_tmy_2m, soil_mid, gamma_pdc=g_val)
        )
        sm_iam = summarize_simulation(
            simulate_dc_output(poa_m["poa_effective"], tmy_df["temp_air"], ws_tmy_2m, soil_mid, gamma_pdc=g_val)
        )
        eng_rows.append(
            {
                "sweep_type": f"module_class:{cls_name}",
                "parameter_value": g_val,
                "azimuth_deg": 180.0,
                "gamma_pdc": g_val,
                "poa_no_iam_kwh_m2": sm_noiam["annual_poa_kwh_m2"],
                "poa_iam_phys_kwh_m2": sm_iam["annual_poa_kwh_m2"],
                "clean_yield_no_iam_kwh_kwp": sm_noiam["clean_thermal_yield_kwh_kwp"],
                "clean_yield_iam_phys_kwh_kwp": sm_iam["clean_thermal_yield_kwh_kwp"],
                "middle_yield_iam_phys_kwh_kwp": sm_iam["combined_yield_kwh_kwp"],
                "temp_loss_pct": sm_iam["temp_loss_pct_of_ideal"],
            }
        )
    pd.DataFrame(eng_rows).to_csv(RESULTS_DIR / "engineering_geometry_module_sweep.csv", index=False)

    # 7b. Task 6 + Round 2 Item 2: 2,000-draw Monte Carlo on IAM-physical baseline with asymmetric GHI bias (-10% to +5%)
    rng = np.random.default_rng(42)
    n_mc = 2000
    tm_keys = ["faiman", "sapm_gp", "sapm_gg", "pvsyst"]
    t_air_arr = tmy_df["temp_air"].to_numpy()
    ws_10m_arr = ws_tmy_10m.to_numpy()
    ws_2m_arr = ws_tmy_2m.to_numpy()
    poa_base_arr = tmy_poa["poa_effective"].fillna(0.0).to_numpy()
    day_idx_arr = np.repeat(np.arange(365), 24)
    assert len(poa_base_arr) == 8760

    import pvlib as _pvlib

    dt_per_poa = {}
    dt_per_poa["faiman"] = 1.0 / (25.0 + 6.84 * ws_2m_arr)  # 2 m module-height wind per pvlib docs
    p_gp = _pvlib.temperature.TEMPERATURE_MODEL_PARAMETERS["sapm"]["open_rack_glass_polymer"]
    dt_per_poa["sapm_gp"] = np.exp(p_gp["a"] + p_gp["b"] * ws_10m_arr) + p_gp["deltaT"] / 1000.0
    p_gg = _pvlib.temperature.TEMPERATURE_MODEL_PARAMETERS["sapm"]["open_rack_glass_glass"]
    dt_per_poa["sapm_gg"] = np.exp(p_gg["a"] + p_gg["b"] * ws_10m_arr) + p_gg["deltaT"] / 1000.0
    p_pv = _pvlib.temperature.TEMPERATURE_MODEL_PARAMETERS["pvsyst"]["freestanding"]
    dt_per_poa["pvsyst"] = 0.9 * (1.0 - 0.1) / (p_pv["u_c"] + p_pv["u_v"] * ws_10m_arr)

    # Precompute Shah (2020) parameter covariance for Low-scenario Monte Carlo draws
    from scipy.optimize import curve_fit as _cf

    popt_shah, pcov_shah = _cf(
        lambda d, a, b: a * np.power(d, b),
        SHAH2020_DAYS,
        SHAH2020_POWER_LOSS_FRAC,
        p0=[0.006, 0.67],
        bounds=([0.0, 0.1], [0.2, 2.0]),
    )

    def _fast_linear_soiling_365(rate_per_day: float, clean_interval: int | None, rain_days: tuple[int, ...], f_reset: float) -> np.ndarray:
        daily = np.zeros(365, dtype=float)
        loss = 0.0
        rain_set = set(rain_days)
        for d_i in range(365):
            if d_i in rain_set:
                loss = loss * (1.0 - f_reset)
            elif clean_interval is not None and d_i > 0 and (d_i % clean_interval == 0):
                loss = 0.0
            else:
                loss = min(loss + rate_per_day, 0.60)
            daily[d_i] = loss
        return daily[day_idx_arr]

    def _fast_powerlaw_soiling_365(a_val: float, b_val: float, clean_interval: int, rain_days: tuple[int, ...], f_reset: float) -> np.ndarray:
        daily = np.zeros(365, dtype=float)
        loss = 0.0
        days_c = 0
        rain_set = set(rain_days)
        for d_i in range(365):
            if d_i in rain_set:
                loss = loss * (1.0 - f_reset)
                days_c = int(round((loss / max(a_val, 1e-9)) ** (1.0 / max(b_val, 0.1)))) if loss > 0 else 0
            elif d_i > 0 and (d_i % clean_interval == 0):
                loss = 0.0
                days_c = 0
            else:
                days_c += 1
                loss = min(max(a_val * (days_c ** b_val), 0.0), 0.60)
            daily[d_i] = loss
        return daily[day_idx_arr]

    mc_records = []
    for _ in range(n_mc):
        tm_choice = tm_keys[int(rng.integers(0, len(tm_keys)))]
        gamma_draw = float(rng.uniform(-0.0045, -0.0026))
        ghi_scale = float(rng.uniform(0.90, 1.05))  # Asymmetric (-10% to +5%) justified by Mokhtar (2010) vs PVGIS/ERA5/NASA
        rate_draw = float(rng.uniform(0.001, 0.005))  # 0.1 to 0.5 %/day
        clean_low_d = int(rng.integers(10, 21))       # 10 to 20 days around 15-d
        clean_mid_d = int(rng.integers(20, 41))       # 20 to 40 days around 30-d
        f_reset_draw = float(rng.uniform(0.3, 1.0))
        # Draw Shah (a, b) from fit covariance (clipped positive)
        ab_draw = rng.multivariate_normal(popt_shah, pcov_shah)
        a_draw = float(np.clip(ab_draw[0], 0.001, 0.05))
        b_draw = float(np.clip(ab_draw[1], 0.2, 1.2))

        poa_d = poa_base_arr * ghi_scale
        tcell_clean = t_air_arr + poa_d * dt_per_poa[tm_choice]
        e_ideal = poa_d.sum()
        e_therm = (poa_d * (1.0 + gamma_draw * (tcell_clean - 25.0))).sum()
        temp_loss_pct = (1.0 - e_therm / e_ideal) * 100.0

        s_low = _fast_powerlaw_soiling_365(a_draw, b_draw, clean_low_d, (), f_reset_draw)
        s_mid = _fast_linear_soiling_365(rate_draw, clean_mid_d, (), f_reset_draw)
        s_high = _fast_linear_soiling_365(rate_draw, None, (35, 340), f_reset_draw)

        def _comb_metrics(s_arr: np.ndarray) -> tuple[float, float]:
            g_soiled = poa_d * (1.0 - s_arr)
            tcell_s = t_air_arr + g_soiled * dt_per_poa[tm_choice]
            e_comb = (g_soiled * (1.0 + gamma_draw * (tcell_s - 25.0))).sum()
            dust_incr = ((e_therm - e_comb) / e_ideal) * 100.0
            comb_loss = (1.0 - e_comb / e_ideal) * 100.0
            return dust_incr, comb_loss

        low_d_pct, low_c_pct = _comb_metrics(s_low)
        mid_d_pct, mid_c_pct = _comb_metrics(s_mid)
        high_d_pct, high_c_pct = _comb_metrics(s_high)

        mc_records.append(
            {
                "temp_loss_pct": temp_loss_pct,
                "low_dust_incr_pct": low_d_pct,
                "low_combined_pct": low_c_pct,
                "middle_dust_incr_pct": mid_d_pct,
                "middle_combined_pct": mid_c_pct,
                "high_dust_incr_pct": high_d_pct,
                "high_combined_pct": high_c_pct,
            }
        )

    mc_df = pd.DataFrame(mc_records)
    mc_summary = {}
    mc_rows = []
    for col in mc_df.columns:
        assert mc_df[col].isna().sum() == 0, f"NaN in Monte Carlo column {col}"
        med = float(np.median(mc_df[col]))
        p05 = float(np.percentile(mc_df[col], 5))
        p95 = float(np.percentile(mc_df[col], 95))
        sd = float(np.std(mc_df[col], ddof=1))
        mc_summary[col] = {"median": round(med, 2), "p05": round(p05, 2), "p95": round(p95, 2), "std": round(sd, 2)}
        mc_rows.append({"metric": col, **mc_summary[col]})
    pd.DataFrame(mc_rows).to_csv(RESULTS_DIR / "monte_carlo_uncertainty.csv", index=False)

    # Analytic Taylor propagation (Taylor 1997, Ch. 3) for clean thermal loss & middle dust
    poa_w_dt = float(((t_models["temp_cell_faiman"] - 25.0) * tmy_poa["poa_effective"]).sum() / tmy_poa["poa_effective"].sum())
    poa_w_dtsol = float(((t_models["temp_cell_faiman"] - tmy_df["temp_air"]) * tmy_poa["poa_effective"]).sum() / tmy_poa["poa_effective"].sum())
    sigma_gamma = (0.0045 - 0.0026) / np.sqrt(12.0)
    sigma_ghi_rel = (1.05 - 0.90) / np.sqrt(12.0)  # Uniform(-10%, +5%) SD = 4.33%
    sigma_model = float(thermal_comp_df["temp_loss_pct_of_ideal"].std(ddof=1))
    taylor_temp_gamma_pct = poa_w_dt * sigma_gamma * 100.0
    taylor_temp_ghi_pct = abs(DEFAULT_GAMMA_PDC) * poa_w_dtsol * sigma_ghi_rel * 100.0
    taylor_temp_total_pct = float(np.sqrt(taylor_temp_gamma_pct**2 + taylor_temp_ghi_pct**2 + sigma_model**2))

    r_mean, n_mean = 0.0030, 30.0
    l_mid_mean_pct = 0.5 * r_mean * n_mean * 100.0
    sigma_r = (0.005 - 0.001) / np.sqrt(12.0)
    sigma_n = (40.0 - 20.0) / np.sqrt(12.0)
    taylor_mid_dust_pct = float(l_mid_mean_pct * np.sqrt((sigma_r / r_mean) ** 2 + (sigma_n / n_mean) ** 2))

    taylor_summary = {
        "poa_weighted_delta_t_ref_c": round(poa_w_dt, 2),
        "poa_weighted_delta_t_solar_c": round(poa_w_dtsol, 2),
        "sigma_temp_from_gamma_pct": round(float(taylor_temp_gamma_pct), 2),
        "sigma_temp_from_ghi_pct": round(float(taylor_temp_ghi_pct), 2),
        "sigma_temp_from_model_pct": round(sigma_model, 2),
        "taylor_sigma_temp_total_pct": round(taylor_temp_total_pct, 2),
        "taylor_sigma_middle_dust_pct": round(taylor_mid_dust_pct, 2),
    }

    # 7c. Task 7(a): Controlled cleaning-interval comparison (same law across 7, 15, 30, 60 days on primary baseline)
    controlled_rows = []
    for law_key, law_label in [("low", "Power-law (Shah 2020 Al Ain fit)"), ("middle", "Linear (0.30%/day, IEA-PVPS)")]:
        for interval_d in [7, 15, 30, 60]:
            s_ctrl = build_soiling_loss_series(tmy_poa.index, law_key, cleaning_interval_days=interval_d)
            sim_ctrl = simulate_dc_output(tmy_poa["poa_effective"], tmy_df["temp_air"], ws_tmy_2m, s_ctrl)
            sm_ctrl = summarize_simulation(sim_ctrl)
            controlled_rows.append(
                {
                    "soiling_law": law_label,
                    "cleaning_interval_days": interval_d,
                    "dust_isothermal_loss_pct": sm_ctrl["dust_isothermal_loss_pct_of_ideal"],
                    "dust_incremental_loss_pct": sm_ctrl["dust_incremental_loss_pct_of_ideal"],
                    "combined_loss_pct": sm_ctrl["combined_loss_pct_of_ideal"],
                    "combined_yield_kwh_kwp": sm_ctrl["combined_yield_kwh_kwp"],
                }
            )
    pd.DataFrame(controlled_rows).to_csv(RESULTS_DIR / "soiling_interval_controlled.csv", index=False)

    # 7d. Task 7(c): pvlib.soiling.kimber and pvlib.soiling.hsu comparison (2023-2025 ERA5 + CAMS PM, IAM+2m)
    aq_df = pd.read_csv(DATA_DIR / "abudhabi_air_quality_2023_2025.csv", index_col=0, parse_dates=True)
    if aq_df.index.tz is None:
        aq_df.index = aq_df.index.tz_localize("UTC")

    pvlib_soil_rows = []
    for yr in [2023, 2024, 2025]:
        sub_e = era5_df[era5_df.index.year == yr]
        poa_e = compute_poa_irradiance(sub_e, LATITUDE, LONGITUDE, ELEVATION_M, solar_time_offset_minutes=-30.0, iam_model="physical")
        ws_e_2m = scale_wind_speed_height(sub_e["wind_speed"], 10.0, 2.0, alpha=0.143)
        rain_h = sub_e["precip_mm"]
        rain_d = rain_h.resample("D").sum()
        aq_y = aq_df[aq_df.index.year == yr]

        s_lin_high = build_soiling_loss_series(poa_e.index, "high", daily_precip_mm=rain_d, rain_threshold_mm=5.0)
        s_lin_mid = build_soiling_loss_series(poa_e.index, "middle", daily_precip_mm=rain_d, rain_threshold_mm=5.0)

        k_rain14 = _pvlib.soiling.kimber(
            rain_d, cleaning_threshold=6.0, soiling_loss_rate=0.0030, grace_period=14, max_soiling=0.60
        ).reindex(poa_e.index.normalize()).set_axis(poa_e.index)
        wash_dates = [d.date() for i, d in enumerate(rain_d.index) if i > 0 and i % 30 == 0]
        k_mid30 = _pvlib.soiling.kimber(
            rain_d, cleaning_threshold=6.0, soiling_loss_rate=0.0030, grace_period=14, max_soiling=0.60,
            manual_wash_dates=wash_dates
        ).reindex(poa_e.index.normalize()).set_axis(poa_e.index)

        hsu_sr = _pvlib.soiling.hsu(
            rainfall=rain_h,
            cleaning_threshold=5.0,
            surface_tilt=DEFAULT_TILT_DEG,
            pm2_5=aq_y["pm2_5"] * 1e-6,
            pm10=aq_y["pm10"] * 1e-6,
            rain_accum_period=pd.Timedelta("24h"),
        )
        hsu_loss = (1.0 - hsu_sr).clip(0.0, 0.60)

        for m_label, s_ser in [
            ("Linear High (0.30%/d, 5 mm reset)", s_lin_high),
            ("Kimber Rain-Only (6 mm, 14-d grace)", k_rain14),
            ("HSU Fixed-Velocity (CAMS PM, 5 mm)", hsu_loss),
            ("Linear Middle (30-d wash)", s_lin_mid),
            ("Kimber Middle (30-d wash, 14-d grace)", k_mid30),
        ]:
            sm_p = summarize_simulation(
                simulate_dc_output(poa_e["poa_effective"], sub_e["temp_air"], ws_e_2m, s_ser)
            )
            pvlib_soil_rows.append(
                {
                    "year": yr,
                    "model": m_label,
                    "mean_soiling_loss_pct": round(float(s_ser.mean() * 100.0), 2),
                    "dust_incremental_loss_pct": sm_p["dust_incremental_loss_pct_of_ideal"],
                    "combined_loss_pct": sm_p["combined_loss_pct_of_ideal"],
                }
            )
    pd.DataFrame(pvlib_soil_rows).to_csv(RESULTS_DIR / "pvlib_soiling_comparison.csv", index=False)

    # 7e. Task 7(d): Wind-height power-law correction (10 m -> 2 m) sensitivity for Faiman (2008) (IAM physical)
    wind_rows = []
    sub_e23 = era5_df[era5_df.index.year == 2023]
    poa_e23 = compute_poa_irradiance(sub_e23, LATITUDE, LONGITUDE, ELEVATION_M, solar_time_offset_minutes=-30.0, iam_model="physical")
    for ds_lbl, df_w, poa_w in [("PVGIS_TMY", tmy_df, tmy_poa), ("ERA5_2023", sub_e23, poa_e23)]:
        for alpha_lbl, alpha_val in [("Unadjusted 10 m (alpha=0)", 0.0), ("Open terrain 2 m (alpha=0.143)", 0.143), ("Rough terrain 2 m (alpha=0.20)", 0.20)]:
            ws_adj = scale_wind_speed_height(df_w["wind_speed"], from_height_m=10.0, to_height_m=2.0, alpha=alpha_val)
            soil_clean = build_soiling_loss_series(poa_w.index, "clean")
            sm_w = summarize_simulation(
                simulate_dc_output(poa_w["poa_effective"], df_w["temp_air"], ws_adj, soil_clean, temp_model="faiman")
            )
            wind_rows.append(
                {
                    "dataset": ds_lbl,
                    "wind_height_case": alpha_lbl,
                    "alpha": alpha_val,
                    "daytime_mean_ws_ms": round(float(ws_adj[poa_w["poa_effective"] > 10.0].mean()), 2),
                    "daytime_mean_tcell_c": sm_w["daytime_mean_tcell_clean_c"],
                    "poa_weighted_tcell_c": sm_w["poa_weighted_tcell_clean_c"],
                    "temp_loss_pct": sm_w["temp_loss_pct_of_ideal"],
                    "clean_yield_kwh_kwp": sm_w["clean_thermal_yield_kwh_kwp"],
                }
            )
    pd.DataFrame(wind_rows).to_csv(RESULTS_DIR / "wind_height_sensitivity.csv", index=False)

    # 8. Save master summary metrics JSON
    era5_stats = {
        "years": "2005-2023",
        "rain_source": "NOAA GSOD Station 41217 (with ERA5 rain sensitivity)",
        "n_years": int(len(era5_interannual_df)),
        "ghi_mean_kwh_m2": round(float(era5_interannual_df["ghi_kwh_m2"].mean()), 2),
        "ghi_std_kwh_m2": round(float(era5_interannual_df["ghi_kwh_m2"].std(ddof=1)), 2),
        "poa_no_iam_mean_kwh_m2": round(float(era5_interannual_df["poa_no_iam_kwh_m2"].mean()), 2),
        "poa_mean_kwh_m2": round(float(era5_interannual_df["poa_kwh_m2"].mean()), 2),
        "transposition_gain_mean": round(float(era5_interannual_df["transposition_gain_poa_ghi"].mean()), 4),
        "temp_loss_mean_pct": round(float(era5_interannual_df["temp_loss_pct_of_ideal"].mean()), 2),
        "temp_loss_std_pct": round(float(era5_interannual_df["temp_loss_pct_of_ideal"].std(ddof=1)), 2),
        "temp_loss_min_pct": round(float(era5_interannual_df["temp_loss_pct_of_ideal"].min()), 2),
        "temp_loss_max_pct": round(float(era5_interannual_df["temp_loss_pct_of_ideal"].max()), 2),
        "gsod_middle_dust_mean_pct": round(float(era5_interannual_df["gsod_middle_dust_incr_pct"].mean()), 2),
        "gsod_middle_dust_min_pct": round(float(era5_interannual_df["gsod_middle_dust_incr_pct"].min()), 2),
        "gsod_middle_dust_max_pct": round(float(era5_interannual_df["gsod_middle_dust_incr_pct"].max()), 2),
        "gsod_high_dust_mean_pct": round(float(era5_interannual_df["gsod_high_dust_incr_pct"].mean()), 2),
        "gsod_high_dust_std_pct": round(float(era5_interannual_df["gsod_high_dust_incr_pct"].std(ddof=1)), 2),
        "gsod_high_dust_min_pct": round(float(era5_interannual_df["gsod_high_dust_incr_pct"].min()), 2),
        "gsod_high_dust_max_pct": round(float(era5_interannual_df["gsod_high_dust_incr_pct"].max()), 2),
        "era5_rain_middle_dust_min_pct": round(float(era5_interannual_df["era5_middle_dust_incr_pct"].min()), 2),
        "era5_rain_middle_dust_max_pct": round(float(era5_interannual_df["era5_middle_dust_incr_pct"].max()), 2),
        "era5_rain_high_dust_mean_pct": round(float(era5_interannual_df["era5_high_dust_incr_pct"].mean()), 2),
        "era5_rain_high_dust_min_pct": round(float(era5_interannual_df["era5_high_dust_incr_pct"].min()), 2),
        "era5_rain_high_dust_max_pct": round(float(era5_interannual_df["era5_high_dust_incr_pct"].max()), 2),
        "gsod_rain_events_ge_5mm_mean": round(float(era5_interannual_df["gsod_rain_events_ge_5mm"].mean()), 2),
        "gsod_rain_events_ge_5mm_median": float(era5_interannual_df["gsod_rain_events_ge_5mm"].median()),
    }
    summary_payload = {
        "location": {"city": "Abu Dhabi, UAE", "latitude": LATITUDE, "longitude": LONGITUDE, "elevation_m": ELEVATION_M},
        "module_config": {
            "pdc0_w": DEFAULT_PDC0_W,
            "gamma_pdc_per_c": DEFAULT_GAMMA_PDC,
            "temp_ref_c": DEFAULT_TEMP_REF_C,
            "tilt_deg": DEFAULT_TILT_DEG,
            "azimuth_deg": 180.0,
            "albedo": DEFAULT_ALBEDO,
            "iam_model": "physical (n=1.526, K=4.0, L=0.002) + marion_diffuse",
            "faiman_wind_height_m": "2.0 m (power-law alpha=0.143 from 10 m)",
        },
        "shah2020_power_law_fit": {
            "days": SHAH2020_DAYS.tolist(),
            "measured_loss_frac": SHAH2020_POWER_LOSS_FRAC.tolist(),
            "fitted_a": round(a_shah, 6),
            "fitted_b": round(b_shah, 6),
            "rmse_frac": round(rmse_shah, 6),
            "predicted_day15_loss_pct": round(float(a_shah * (15.0 ** b_shah) * 100.0), 2),
            **shah_ci,
        },
        "pvgis_tmy_scenarios": tmy_summaries,
        "baseline_comparison": baseline_comp_rows,
        "thermal_model_comparison_with_middle_dust": thermal_rows,
        "thermal_model_all_scenarios": thermal_all_rows,
        "era5_interannual_2005_2023_summary": era5_stats,
        "ground_comparison_mokhtar2010": ground_rows,
        "ghi_bias_minus7pct_sensitivity": ghi_m7_rows,
        "dataset_comparison": dataset_rows,
        "rainfall_sensitivity": rain_sources_rows,
        "rainfall_reset_parametric": param_rain_rows,
        "thermal_dust_coupling": coupling_rows,
        "iam_comparison": iam_rows,
        "engineering_geometry_module_sweep": eng_rows,
        "monte_carlo_uncertainty_n2000": mc_summary,
        "taylor_analytic_error_propagation": taylor_summary,
        "soiling_interval_controlled": controlled_rows,
        "pvlib_soiling_comparison": pvlib_soil_rows,
        "wind_height_sensitivity": wind_rows,
        "dataset_and_interannual_comparison": nasa_yearly_summaries,
        "sensitivity_analysis": sens_rows,
    }
    with open(RESULTS_DIR / "summary_metrics.json", "w", encoding="utf-8") as f:
        json.dump(summary_payload, f, indent=2)

    # 9. Generate <= 5 figures
    plot_summaries = dict(nasa_yearly_summaries)
    plot_summaries["ERA5_INTERANNUAL_DF"] = era5_interannual_df
    make_figures(tmy_df, tmy_poa, t_models, sims_tmy, plot_summaries, thermal_comp_df, sens_df)

    # 10. Save provenance.json matching exemplar structure
    pkg_names = ["pvlib", "requests", "pandas", "numpy", "scipy", "matplotlib", "pytest"]
    pkgs = {}
    for p in pkg_names:
        try:
            pkgs[p] = metadata.version(p)
        except metadata.PackageNotFoundError:
            pkgs[p] = "not-installed"
    prov = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "platform": platform.platform(),
        "machine": platform.machine(),
        "python": sys.version.split()[0],
        "packages": pkgs,
    }
    with open(RESULTS_DIR / "provenance.json", "w", encoding="utf-8") as f:
        json.dump(prov, f, indent=2)

    print("Saved Results/summary_metrics.json, CSV tables, provenance.json, and 5 figures.")
    print(json.dumps(tmy_summaries, indent=2))


if __name__ == "__main__":
    main()
