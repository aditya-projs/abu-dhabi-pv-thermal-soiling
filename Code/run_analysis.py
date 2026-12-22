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
    simulate_dc_output,
)

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "Data"
RESULTS_DIR = ROOT / "Results"
FIG_DIR = RESULTS_DIR / "figures"

LATITUDE = 24.4539
LONGITUDE = 54.3773
ELEVATION_M = 5.0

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
    df = pd.read_csv(DATA_DIR / "abudhabi_nasa_power_2022_2024.csv", index_col=0, parse_dates=True)
    if df.index.tz is None:
        df.index = df.index.tz_localize("UTC")
    return df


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

    # --- Figure 1: Abu Dhabi Solar Resource & Thermal Environment (PVGIS TMY) ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.1))
    m_poa = tmy_poa["poa_global"].groupby(tmy_poa.index.month).sum() / 1000.0
    m_ghi = tmy_df["ghi"].groupby(tmy_df.index.month).sum() / 1000.0
    x = np.arange(1, 13)
    w = 0.38
    ax1.bar(x - w / 2, m_ghi.values, width=w, color="#6baed6", label="GHI (horizontal)")
    ax1.bar(x + w / 2, m_poa.values, width=w, color="#08519c", label="POA (24° south tilt)")
    ax1.set_xticks(x)
    ax1.set_xticklabels(months, rotation=35)
    ax1.set_ylabel("Monthly Irradiation (kWh m$^{-2}$)")
    ax1.set_title("(a) Monthly Solar Irradiation (PVGIS TMY)")
    ax1.grid(axis="y", alpha=0.25)
    ax1.legend(frameon=False)

    daytime = tmy_poa["poa_global"] > 10.0
    m_ta_day = tmy_df.loc[daytime, "temp_air"].groupby(tmy_df.loc[daytime].index.month).mean()
    m_tc_day = t_models.loc[daytime, "temp_cell_faiman"].groupby(t_models.loc[daytime].index.month).mean()
    m_tc_max = t_models["temp_cell_faiman"].groupby(t_models.index.month).max()

    ax2.plot(x, m_ta_day.values, "o-", color="#2b8cbe", label="Daytime mean air temp ($T_{air}$)")
    ax2.plot(x, m_tc_day.values, "s-", color="#e6550d", label="Daytime mean cell temp ($T_{cell}$, Faiman)")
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
    model_labels = ["Faiman\n(2008)", "SAPM\nGlass/Poly", "SAPM\nGlass/Glass", "PVsyst\nFreestanding"]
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

    # --- Figure 5: Sensitivity & Inter-Annual Weather Comparison ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.0))
    # Panel (a): Inter-annual comparison (PVGIS TMY vs NASA POWER 2022, 2023, 2024)
    yr_labels = ["PVGIS\nTMY", "NASA\n2022", "NASA\n2023", "NASA\n2024"]
    yr_keys = ["PVGIS_TMY", "NASA_2022", "NASA_2023", "NASA_2024"]
    t_losses = [nasa_yearly_summaries[k]["clean"]["temp_loss_pct_of_ideal"] for k in yr_keys]
    d_mid_losses = [nasa_yearly_summaries[k]["middle"]["dust_incremental_loss_pct_of_ideal"] for k in yr_keys]
    d_high_losses = [nasa_yearly_summaries[k]["high"]["dust_incremental_loss_pct_of_ideal"] for k in yr_keys]

    xi = np.arange(len(yr_keys))
    w = 0.25
    ax1.bar(xi - w, t_losses, width=w, color="#fc8d62", label="Temperature loss")
    ax1.bar(xi, d_mid_losses, width=w, color="#2b8cbe", label="Dust loss (Middle: 30-d)")
    ax1.bar(xi + w, d_high_losses, width=w, color="#de2d26", label="Dust loss (High: rain-only)")
    ax1.set_xticks(xi)
    ax1.set_xticklabels(yr_labels)
    ax1.set_ylim(0, 44)
    ax1.set_ylabel("Annual Loss (% of Ideal STC)")
    ax1.set_title("(a) Inter-Annual & Dataset Sensitivity (Actual Rain in NASA)")
    ax1.grid(axis="y", alpha=0.25)
    ax1.legend(frameon=False, loc="upper right", fontsize=7.5)

    # Panel (b): Parameter sensitivity of temperature loss
    sens_plot = sens_df.copy()
    y_pos = np.arange(len(sens_plot))
    ax2.barh(y_pos, sens_plot["temp_loss_pct_of_ideal"].values, color="#4c72b0", height=0.58)
    ax2.axvline(t_losses[0], color="#d95f02", linestyle="--", lw=1.3, label=f"Baseline ({t_losses[0]:.2f}%)")
    pretty_labels = [
        r"$\gamma_{pdc} = -0.0025\ ^\circ\mathrm{C}^{-1}$ (low c-Si)",
        r"$\gamma_{pdc} = -0.0035\ ^\circ\mathrm{C}^{-1}$ (baseline)",
        r"$\gamma_{pdc} = -0.0045\ ^\circ\mathrm{C}^{-1}$ (high c-Si)",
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

    # 1. Shah et al. (2020) power-law fit verification
    a_shah, b_shah, rmse_shah = fit_shah2020_power_law()

    # 2. Compute POA & cell temperatures on PVGIS TMY
    tmy_poa = compute_poa_irradiance(tmy_df, LATITUDE, LONGITUDE, ELEVATION_M)
    t_models = compute_cell_temperatures(
        tmy_poa["poa_global"], tmy_df["temp_air"], tmy_df["wind_speed"]
    )

    # 3. Run all 4 soiling scenarios on PVGIS TMY (Faiman primary)
    scenarios = ["clean", "low", "middle", "high"]
    sims_tmy = {}
    tmy_summaries = {}
    for sc in scenarios:
        soil_s = build_soiling_loss_series(tmy_poa.index, sc)
        sim = simulate_dc_output(
            poa_global=tmy_poa["poa_global"],
            temp_air=tmy_df["temp_air"],
            wind_speed=tmy_df["wind_speed"],
            soiling_loss=soil_s,
            temp_model="faiman",
        )
        sims_tmy[sc] = sim
        tmy_summaries[sc] = summarize_simulation(sim)

    # 4. Thermal model comparison (Clean & Middle dust)
    thermal_rows = []
    for tm_key, tm_name in [
        ("faiman", "Faiman (2008)"),
        ("sapm_gp", "SAPM Open-Rack Glass/Polymer"),
        ("sapm_gg", "SAPM Open-Rack Glass/Glass"),
        ("pvsyst", "PVsyst Freestanding"),
    ]:
        soil_mid = build_soiling_loss_series(tmy_poa.index, "middle")
        sim_tm = simulate_dc_output(
            tmy_poa["poa_global"],
            tmy_df["temp_air"],
            tmy_df["wind_speed"],
            soil_mid,
            temp_model=tm_key,
        )
        s_tm = summarize_simulation(sim_tm)
        s_tm["model_key"] = tm_key
        s_tm["model_name"] = tm_name
        thermal_rows.append(s_tm)
    thermal_comp_df = pd.DataFrame(thermal_rows)
    thermal_comp_df.to_csv(RESULTS_DIR / "thermal_model_comparison.csv", index=False)

    # 5. Monthly breakdown table for PVGIS TMY
    scale_kwh_kwp = (1000.0 / DEFAULT_PDC0_W) / 1000.0
    m_df = pd.DataFrame(index=range(1, 13))
    m_df.index.name = "month"
    m_df["ghi_kwh_m2"] = (tmy_df["ghi"].groupby(tmy_df.index.month).sum() / 1000.0).round(2)
    m_df["poa_kwh_m2"] = (tmy_poa["poa_global"].groupby(tmy_poa.index.month).sum() / 1000.0).round(2)
    daytime = tmy_poa["poa_global"] > 10.0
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

    # 6. NASA POWER 2022-2024 comparison (including actual daily rain >= 5 mm reset)
    nasa_yearly_summaries = {"PVGIS_TMY": tmy_summaries}
    for yr in [2022, 2023, 2024]:
        sub = nasa_df[nasa_df.index.year == yr]
        poa_y = compute_poa_irradiance(sub, LATITUDE, LONGITUDE, ELEVATION_M)
        daily_rain = sub["PRECTOTCORR"].resample("D").sum()
        yr_sum = {}
        for sc in scenarios:
            soil_y = build_soiling_loss_series(poa_y.index, sc, daily_precip_mm=daily_rain, rain_threshold_mm=5.0)
            sim_y = simulate_dc_output(
                poa_y["poa_global"], sub["temp_air"], sub["wind_speed"], soil_y, temp_model="faiman"
            )
            yr_sum[sc] = summarize_simulation(sim_y)
        yr_sum["rain_events_ge_5mm"] = int((daily_rain >= 5.0).sum())
        yr_sum["annual_precip_mm"] = round(float(daily_rain.sum()), 2)
        nasa_yearly_summaries[f"NASA_{yr}"] = yr_sum

    # 7. Parametric sensitivity (gamma_pdc, albedo, tilt, coupled vs uncoupled thermal)
    sens_cases = [
        ("gamma_pdc = -0.0025 /C (low c-Si)", dict(gamma=-0.0025, albedo=DEFAULT_ALBEDO, tilt=DEFAULT_TILT_DEG)),
        ("gamma_pdc = -0.0035 /C (baseline)", dict(gamma=DEFAULT_GAMMA_PDC, albedo=DEFAULT_ALBEDO, tilt=DEFAULT_TILT_DEG)),
        ("gamma_pdc = -0.0045 /C (high c-Si)", dict(gamma=-0.0045, albedo=DEFAULT_ALBEDO, tilt=DEFAULT_TILT_DEG)),
        ("Albedo = 0.20", dict(gamma=DEFAULT_GAMMA_PDC, albedo=0.20, tilt=DEFAULT_TILT_DEG)),
        ("Albedo = 0.35 (bright sand)", dict(gamma=DEFAULT_GAMMA_PDC, albedo=0.35, tilt=DEFAULT_TILT_DEG)),
        ("Tilt = 15 deg", dict(gamma=DEFAULT_GAMMA_PDC, albedo=DEFAULT_ALBEDO, tilt=15.0)),
        ("Tilt = 30 deg", dict(gamma=DEFAULT_GAMMA_PDC, albedo=DEFAULT_ALBEDO, tilt=30.0)),
    ]
    sens_rows = []
    for label, cfg in sens_cases:
        poa_s = compute_poa_irradiance(
            tmy_df, LATITUDE, LONGITUDE, ELEVATION_M, surface_tilt=cfg["tilt"], albedo=cfg["albedo"]
        )
        soil_mid = build_soiling_loss_series(poa_s.index, "middle")
        sim_s = simulate_dc_output(
            poa_s["poa_global"],
            tmy_df["temp_air"],
            tmy_df["wind_speed"],
            soil_mid,
            gamma_pdc=cfg["gamma"],
            temp_model="faiman",
        )
        res_s = summarize_simulation(sim_s)
        res_s["case"] = label
        sens_rows.append(res_s)
    sens_df = pd.DataFrame(sens_rows)
    sens_df.to_csv(RESULTS_DIR / "sensitivity_analysis.csv", index=False)

    # 8. Save master summary metrics JSON
    summary_payload = {
        "location": {"city": "Abu Dhabi, UAE", "latitude": LATITUDE, "longitude": LONGITUDE, "elevation_m": ELEVATION_M},
        "module_config": {
            "pdc0_w": DEFAULT_PDC0_W,
            "gamma_pdc_per_c": DEFAULT_GAMMA_PDC,
            "temp_ref_c": DEFAULT_TEMP_REF_C,
            "tilt_deg": DEFAULT_TILT_DEG,
            "azimuth_deg": 180.0,
            "albedo": DEFAULT_ALBEDO,
        },
        "shah2020_power_law_fit": {
            "days": SHAH2020_DAYS.tolist(),
            "measured_loss_frac": SHAH2020_POWER_LOSS_FRAC.tolist(),
            "fitted_a": round(a_shah, 6),
            "fitted_b": round(b_shah, 6),
            "rmse_frac": round(rmse_shah, 6),
            "predicted_day15_loss_pct": round(float(a_shah * (15.0 ** b_shah) * 100.0), 2),
        },
        "pvgis_tmy_scenarios": tmy_summaries,
        "thermal_model_comparison_with_middle_dust": thermal_rows,
        "dataset_and_interannual_comparison": nasa_yearly_summaries,
        "sensitivity_analysis": sens_rows,
    }
    with open(RESULTS_DIR / "summary_metrics.json", "w", encoding="utf-8") as f:
        json.dump(summary_payload, f, indent=2)

    # 9. Generate <= 5 figures
    make_figures(tmy_df, tmy_poa, t_models, sims_tmy, nasa_yearly_summaries, thermal_comp_df, sens_df)

    # 10. Save provenance.json matching exemplar structure
    pkg_names = ["pvlib", "requests", "pandas", "numpy", "scipy", "matplotlib", "pytest", "pymupdf", "mistune"]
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
