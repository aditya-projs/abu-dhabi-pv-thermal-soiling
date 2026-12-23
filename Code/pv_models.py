"""Core physics models for Abu Dhabi PV temperature and dust-soiling losses."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pvlib
from scipy.optimize import curve_fit


# Reference module & mounting parameters (400 Wp monocrystalline c-Si, open-rack)
DEFAULT_PDC0_W = 400.0
DEFAULT_GAMMA_PDC = -0.0035  # 1/degC (Jaeger et al. 2014, Sec. 18.3.7; Dobos 2014 range [-0.005, -0.002])
DEFAULT_TEMP_REF_C = 25.0
DEFAULT_TILT_DEG = 24.0      # Latitude-matched fixed tilt for Abu Dhabi (24.45 N)
DEFAULT_AZIMUTH_DEG = 180.0  # Due south
DEFAULT_ALBEDO = 0.25

# Shah et al. (2020) Table/Section 3 measured power loss (%) in Al Ain, UAE (22 Apr - 7 Aug 2018)
SHAH2020_DAYS = np.array([10.0, 20.0, 30.0, 90.0])
SHAH2020_POWER_LOSS_FRAC = np.array([0.03, 0.05, 0.07, 0.13])


def fit_shah2020_power_law() -> tuple[float, float, float]:
    """Fit L(d) = a * d^b to Shah et al. (2020) measured Al Ain power-loss points."""
    popt, _ = curve_fit(
        lambda d, a, b: a * np.power(d, b),
        SHAH2020_DAYS,
        SHAH2020_POWER_LOSS_FRAC,
        p0=[0.006, 0.67],
        bounds=([0.0, 0.1], [0.2, 2.0]),
    )
    a, b = float(popt[0]), float(popt[1])
    pred = a * np.power(SHAH2020_DAYS, b)
    rmse = float(np.sqrt(np.mean((pred - SHAH2020_POWER_LOSS_FRAC) ** 2)))
    return a, b, rmse


def fit_shah2020_power_law_with_ci() -> dict:
    """Fit L(d) = a * d^b with parameter covariance and 95% Student-t CIs (df = 2)."""
    from scipy.stats import t as student_t

    popt, pcov = curve_fit(
        lambda d, a, b: a * np.power(d, b),
        SHAH2020_DAYS,
        SHAH2020_POWER_LOSS_FRAC,
        p0=[0.006, 0.67],
        bounds=([0.0, 0.1], [0.2, 2.0]),
    )
    a, b = float(popt[0]), float(popt[1])
    se = np.sqrt(np.diag(pcov))
    dof = len(SHAH2020_DAYS) - 2
    tcrit = float(student_t.ppf(0.975, df=dof))
    pred = a * np.power(SHAH2020_DAYS, b)
    rmse = float(np.sqrt(np.mean((pred - SHAH2020_POWER_LOSS_FRAC) ** 2)))

    d15 = 15.0
    y15 = a * (d15 ** b)
    grad15 = np.array([d15 ** b, y15 * np.log(d15)])
    se15 = float(np.sqrt(grad15 @ pcov @ grad15))

    return {
        "a": round(a, 6),
        "a_se": round(float(se[0]), 6),
        "a_ci95": [round(float(a - tcrit * se[0]), 6), round(float(a + tcrit * se[0]), 6)],
        "b": round(b, 6),
        "b_se": round(float(se[1]), 6),
        "b_ci95": [round(float(b - tcrit * se[1]), 6), round(float(b + tcrit * se[1]), 6)],
        "dof": int(dof),
        "t_crit_95": round(tcrit, 4),
        "rmse_frac": round(rmse, 6),
        "day15_pred_pct": round(float(y15 * 100.0), 2),
        "day15_se_pct": round(float(se15 * 100.0), 2),
        "day15_ci95_pct": [round(float((y15 - tcrit * se15) * 100.0), 2), round(float((y15 + tcrit * se15) * 100.0), 2)],
    }


def scale_wind_speed_height(
    wind_speed: pd.Series,
    from_height_m: float = 10.0,
    to_height_m: float = 2.0,
    alpha: float = 0.143,
) -> pd.Series:
    """Adjust wind speed from anemometer height (10 m) to module height (2 m) via power law."""
    return wind_speed * ((to_height_m / from_height_m) ** alpha)


def compute_poa_irradiance(
    weather: pd.DataFrame,
    latitude: float,
    longitude: float,
    altitude: float = 5.0,
    surface_tilt: float = DEFAULT_TILT_DEG,
    surface_azimuth: float = DEFAULT_AZIMUTH_DEG,
    albedo: float = DEFAULT_ALBEDO,
    solar_time_offset_minutes: float = 0.0,
    iam_model: str | None = None,
) -> pd.DataFrame:
    """Compute solar position, Perez POA irradiance, and optional IAM effective irradiance."""
    sol_index = (
        weather.index + pd.Timedelta(minutes=solar_time_offset_minutes)
        if solar_time_offset_minutes != 0.0
        else weather.index
    )
    solpos = pvlib.solarposition.get_solarposition(
        time=sol_index,
        latitude=latitude,
        longitude=longitude,
        altitude=altitude,
        temperature=weather["temp_air"].to_numpy(),
    )
    solpos.index = weather.index
    dni_extra = pd.Series(
        pvlib.irradiance.get_extra_radiation(sol_index).to_numpy(),
        index=weather.index,
    )
    airmass = pvlib.atmosphere.get_relative_airmass(solpos["apparent_zenith"])

    poa = pvlib.irradiance.get_total_irradiance(
        surface_tilt=surface_tilt,
        surface_azimuth=surface_azimuth,
        solar_zenith=solpos["apparent_zenith"],
        solar_azimuth=solpos["azimuth"],
        dni=weather["dni"],
        ghi=weather["ghi"],
        dhi=weather["dhi"],
        dni_extra=dni_extra,
        airmass=airmass,
        albedo=albedo,
        model="perez",
    )
    out = poa.copy()
    aoi = pvlib.irradiance.aoi(
        surface_tilt=surface_tilt,
        surface_azimuth=surface_azimuth,
        solar_zenith=solpos["apparent_zenith"],
        solar_azimuth=solpos["azimuth"],
    )
    out["aoi"] = aoi
    out["solar_zenith"] = solpos["apparent_zenith"]
    out["solar_azimuth"] = solpos["azimuth"]

    if iam_model is not None:
        if iam_model == "physical":
            iam_beam = pvlib.iam.physical(aoi, n=1.526, K=4.0, L=0.002).fillna(0.0)
            iam_diff = pvlib.iam.marion_diffuse("physical", surface_tilt, n=1.526, K=4.0, L=0.002)
        elif iam_model == "ashrae":
            iam_beam = pvlib.iam.ashrae(aoi, b=0.05).fillna(0.0)
            iam_diff = pvlib.iam.marion_diffuse("ashrae", surface_tilt, b=0.05)
        else:
            raise ValueError(f"Unknown iam_model: {iam_model}")
        out["iam_beam"] = iam_beam
        out["poa_effective"] = (
            out["poa_direct"] * iam_beam
            + out["poa_sky_diffuse"] * iam_diff["sky"]
            + out["poa_ground_diffuse"] * iam_diff["ground"]
        )
    return out


def compute_cell_temperatures(
    poa_global: pd.Series,
    temp_air: pd.Series,
    wind_speed: pd.Series,
) -> pd.DataFrame:
    """Compute hourly cell temperature using Faiman (primary), SAPM, and PVsyst models."""
    t_faiman = pvlib.temperature.faiman(
        poa_global=poa_global,
        temp_air=temp_air,
        wind_speed=wind_speed,
        u0=25.0,
        u1=6.84,
    )

    sapm_gp_params = pvlib.temperature.TEMPERATURE_MODEL_PARAMETERS["sapm"][
        "open_rack_glass_polymer"
    ]
    t_sapm_gp = pvlib.temperature.sapm_cell(
        poa_global=poa_global,
        temp_air=temp_air,
        wind_speed=wind_speed,
        **sapm_gp_params,
    )

    sapm_gg_params = pvlib.temperature.TEMPERATURE_MODEL_PARAMETERS["sapm"][
        "open_rack_glass_glass"
    ]
    t_sapm_gg = pvlib.temperature.sapm_cell(
        poa_global=poa_global,
        temp_air=temp_air,
        wind_speed=wind_speed,
        **sapm_gg_params,
    )

    pvsyst_params = pvlib.temperature.TEMPERATURE_MODEL_PARAMETERS["pvsyst"][
        "freestanding"
    ]
    t_pvsyst = pvlib.temperature.pvsyst_cell(
        poa_global=poa_global,
        temp_air=temp_air,
        wind_speed=wind_speed,
        **pvsyst_params,
    )

    return pd.DataFrame(
        {
            "temp_cell_faiman": t_faiman,
            "temp_cell_sapm_gp": t_sapm_gp,
            "temp_cell_sapm_gg": t_sapm_gg,
            "temp_cell_pvsyst": t_pvsyst,
        },
        index=poa_global.index,
    )


def build_soiling_loss_series(
    index: pd.DatetimeIndex,
    scenario: str,
    daily_precip_mm: pd.Series | None = None,
    rain_threshold_mm: float = 5.0,
    rain_reset_fraction: float = 1.0,
    light_rain_min_mm: float = 0.2,
    cementation_penalty_frac: float = 0.0,
    tmy_rain_days: tuple[int, ...] = (35, 340),
    cleaning_interval_days: int | None = None,
    soiling_rate_per_day: float = 0.0030,
    max_loss_cap: float = 0.60,
) -> pd.Series:
    """
    Generate hourly fractional soiling loss L_dust(t) in [0, max_loss_cap].

    Scenarios (kept strictly separate, never averaged across studies):
    - 'clean': 0.0 everywhere
    - 'low': 15-day cleaning cycle (default) using Shah et al. (2020) Al Ain power-law curve
    - 'middle': 30-day cleaning cycle (default) at 0.30%/day (IEA-PVPS Task 13, 2021, Abu Dhabi)
    - 'high': Uncleaned (rain-only reset) at 0.30%/day (IEA-PVPS Task 13, 2021, Abu Dhabi)

    Parametric extensions:
    - rain_reset_fraction in [0, 1]: fraction of accumulated soiling removed by >= rain_threshold_mm.
    - cementation_penalty_frac >= 0: extra fractional loss added on light-rain days in [light_rain_min_mm, rain_threshold_mm).
    - tmy_rain_days: day-of-year indices used when daily_precip_mm is None in 'high' scenario.
    """
    if scenario == "clean":
        return pd.Series(0.0, index=index, name="soiling_loss")

    dates = pd.Series(index.normalize(), index=index)
    unique_days = dates.unique()
    n_days = len(unique_days)

    precip_map: dict[pd.Timestamp, float] = {}
    rain_reset_days: set[pd.Timestamp] = set()
    light_rain_days: set[pd.Timestamp] = set()
    if daily_precip_mm is not None:
        precip_norm = daily_precip_mm.copy()
        precip_norm.index = pd.to_datetime(precip_norm.index).normalize()
        for d in unique_days:
            if d in precip_norm.index and pd.notna(precip_norm.loc[d]):
                val = float(precip_norm.loc[d])
                precip_map[d] = val
                if val >= rain_threshold_mm:
                    rain_reset_days.add(d)
                elif light_rain_min_mm <= val < rain_threshold_mm:
                    light_rain_days.add(d)
    elif scenario == "high":
        for d_idx in tmy_rain_days:
            if 0 <= d_idx < n_days:
                rain_reset_days.add(unique_days[d_idx])

    a_shah, b_shah, _ = fit_shah2020_power_law()
    if cleaning_interval_days is None:
        if scenario == "low":
            cleaning_interval_days = 15
        elif scenario == "middle":
            cleaning_interval_days = 30

    daily_losses = {}
    loss = 0.0
    days_since_clean = 0
    for i, d in enumerate(unique_days):
        if d in rain_reset_days:
            if rain_reset_fraction >= 1.0 - 1e-12:
                loss = 0.0
                days_since_clean = 0
            else:
                loss = loss * (1.0 - rain_reset_fraction)
                if scenario == "low":
                    days_since_clean = int(round((loss / a_shah) ** (1.0 / b_shah))) if loss > 0 else 0
                else:
                    days_since_clean = int(round(loss / soiling_rate_per_day)) if loss > 0 else 0
        elif cleaning_interval_days is not None and i > 0 and (i % cleaning_interval_days == 0):
            loss = 0.0
            days_since_clean = 0
        else:
            days_since_clean += 1
            if scenario == "low":
                loss = a_shah * (days_since_clean ** b_shah)
            elif scenario in ("middle", "high"):
                loss = loss + soiling_rate_per_day
            else:
                raise ValueError(f"Unknown scenario: {scenario}")
            if cementation_penalty_frac > 0.0 and d in light_rain_days:
                loss = loss + cementation_penalty_frac

        loss = float(min(max(loss, 0.0), max_loss_cap))
        daily_losses[d] = loss

    hourly_loss = dates.map(daily_losses).astype(float)
    hourly_loss.name = f"soiling_loss_{scenario}"
    return hourly_loss


def simulate_dc_output(
    poa_global: pd.Series,
    temp_air: pd.Series,
    wind_speed: pd.Series,
    soiling_loss: pd.Series,
    pdc0: float = DEFAULT_PDC0_W,
    gamma_pdc: float = DEFAULT_GAMMA_PDC,
    temp_ref: float = DEFAULT_TEMP_REF_C,
    temp_model: str = "faiman",
    couple_dust_thermal: bool = True,
    dust_heat_fraction: float = 0.0,
) -> pd.DataFrame:
    """
    Simulate hourly DC power and isolate STC-ideal, thermal-only, dust-only, and combined outputs.

    dust_heat_fraction (f in [0, 1]): fraction of dust-blocked irradiance that is absorbed in the
    dust/glass layer and still heats the module:
        G_therm_soiled = G_poa * (1 - (1 - f) * L_dust)
    f = 0 gives an upper bound on dust-induced cooling; f = 1 gives T_cell_soiled == T_cell_clean.
    """
    if not (0.0 <= dust_heat_fraction <= 1.0):
        raise ValueError(f"dust_heat_fraction must be in [0, 1], got {dust_heat_fraction}")

    # Transmitted electrical irradiance after dust attenuation
    g_eff_clean = poa_global
    g_eff_soiled = poa_global * (1.0 - soiling_loss)
    g_therm_soiled = poa_global * (1.0 - (1.0 - dust_heat_fraction) * soiling_loss)

    def _calc_tcell(g_series: pd.Series) -> pd.Series:
        if temp_model == "faiman":
            return pvlib.temperature.faiman(g_series, temp_air, wind_speed, u0=25.0, u1=6.84)
        if temp_model == "sapm_gp":
            p = pvlib.temperature.TEMPERATURE_MODEL_PARAMETERS["sapm"]["open_rack_glass_polymer"]
            return pvlib.temperature.sapm_cell(g_series, temp_air, wind_speed, **p)
        if temp_model == "sapm_gg":
            p = pvlib.temperature.TEMPERATURE_MODEL_PARAMETERS["sapm"]["open_rack_glass_glass"]
            return pvlib.temperature.sapm_cell(g_series, temp_air, wind_speed, **p)
        if temp_model == "pvsyst":
            p = pvlib.temperature.TEMPERATURE_MODEL_PARAMETERS["pvsyst"]["freestanding"]
            return pvlib.temperature.pvsyst_cell(g_series, temp_air, wind_speed, **p)
        raise ValueError(f"Unknown temp_model: {temp_model}")

    t_cell_clean = _calc_tcell(g_eff_clean)
    t_cell_soiled = _calc_tcell(g_therm_soiled) if couple_dust_thermal else t_cell_clean

    # 1. Ideal reference (clean panel, held at T_ref = 25 C)
    p_ideal = pvlib.pvsystem.pvwatts_dc(
        effective_irradiance=g_eff_clean,
        temp_cell=temp_ref,
        pdc0=pdc0,
        gamma_pdc=gamma_pdc,
        temp_ref=temp_ref,
    )
    # 2. Clean + thermal losses only
    p_clean_thermal = pvlib.pvsystem.pvwatts_dc(
        effective_irradiance=g_eff_clean,
        temp_cell=t_cell_clean,
        pdc0=pdc0,
        gamma_pdc=gamma_pdc,
        temp_ref=temp_ref,
    )
    # 3. Dust losses only (held at T_ref = 25 C)
    p_dust_isothermal = pvlib.pvsystem.pvwatts_dc(
        effective_irradiance=g_eff_soiled,
        temp_cell=temp_ref,
        pdc0=pdc0,
        gamma_pdc=gamma_pdc,
        temp_ref=temp_ref,
    )
    # 4. Combined thermal + dust losses
    p_combined = pvlib.pvsystem.pvwatts_dc(
        effective_irradiance=g_eff_soiled,
        temp_cell=t_cell_soiled,
        pdc0=pdc0,
        gamma_pdc=gamma_pdc,
        temp_ref=temp_ref,
    )

    return pd.DataFrame(
        {
            "poa_global": poa_global,
            "poa_soiled": g_eff_soiled,
            "soiling_loss": soiling_loss,
            "temp_air": temp_air,
            "wind_speed": wind_speed,
            "temp_cell_clean": t_cell_clean,
            "temp_cell_soiled": t_cell_soiled,
            "p_ideal_w": p_ideal,
            "p_clean_thermal_w": p_clean_thermal,
            "p_dust_isothermal_w": p_dust_isothermal,
            "p_combined_w": p_combined,
        },
        index=poa_global.index,
    )
