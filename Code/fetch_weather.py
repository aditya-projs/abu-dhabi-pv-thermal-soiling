"""Fetch and validate Abu Dhabi hourly meteorological data from PVGIS TMY and NASA POWER."""

from __future__ import annotations

import json
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
import pvlib

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "Data"

# Abu Dhabi reference coordinates
LATITUDE = 24.4539
LONGITUDE = 54.3773
ELEVATION_M = 5.0


def fetch_pvgis_tmy() -> tuple[pd.DataFrame, dict]:
    """Retrieve PVGIS TMY hourly dataset for Abu Dhabi (8760 hours, UTC)."""
    data, meta = pvlib.iotools.get_pvgis_tmy(
        latitude=LATITUDE,
        longitude=LONGITUDE,
        outputformat="json",
        usehorizon=True,
        map_variables=True,
        coerce_year=2023,
        timeout=60,
    )
    data.to_csv(DATA_DIR / "abudhabi_pvgis_tmy.csv")
    with open(DATA_DIR / "abudhabi_pvgis_tmy_meta.json", "w", encoding="utf-8") as f:
        json.dump(meta, f, indent=2)
    return data, meta


def fetch_nasa_power(start_year: int = 2022, end_year: int = 2024) -> tuple[pd.DataFrame, dict]:
    """Retrieve multi-year hourly NASA POWER meteorology including precipitation & humidity."""
    params = ["dni", "dhi", "ghi", "temp_air", "wind_speed", "PRECTOTCORR", "RH2M"]
    data, meta = pvlib.iotools.get_nasa_power(
        latitude=LATITUDE,
        longitude=LONGITUDE,
        start=f"{start_year}-01-01",
        end=f"{end_year}-12-31",
        parameters=params,
        community="re",
        elevation=ELEVATION_M,
        map_variables=True,
    )
    data.to_csv(DATA_DIR / f"abudhabi_nasa_power_{start_year}_{end_year}.csv")
    with open(
        DATA_DIR / f"abudhabi_nasa_power_{start_year}_{end_year}_meta.json",
        "w",
        encoding="utf-8",
    ) as f:
        json.dump(meta, f, indent=2)
    return data, meta


def summarize_dataset(df: pd.DataFrame, name: str, precip_col: str | None = None) -> dict:
    """Validate physical bounds and compute summary meteorological statistics."""
    n_rows = int(len(df))
    nan_counts = {col: int(df[col].isna().sum()) for col in df.columns}
    neg_irrad = {
        col: int((df[col] < 0).sum())
        for col in ["ghi", "dni", "dhi"]
        if col in df.columns
    }

    # Annualized GHI in kWh/m^2/yr (each row is 1 hour in W/m^2 -> Wh/m^2)
    n_years = n_rows / 8760.0
    annual_ghi_kwh_m2 = float(df["ghi"].sum() / 1000.0 / n_years)
    annual_dni_kwh_m2 = float(df["dni"].sum() / 1000.0 / n_years)
    annual_dhi_kwh_m2 = float(df["dhi"].sum() / 1000.0 / n_years)

    daytime = df["ghi"] > 10.0
    summary = {
        "dataset": name,
        "rows": n_rows,
        "start_utc": str(df.index.min()),
        "end_utc": str(df.index.max()),
        "nan_counts": nan_counts,
        "negative_irradiance_counts": neg_irrad,
        "annual_ghi_kwh_m2": round(annual_ghi_kwh_m2, 2),
        "annual_dni_kwh_m2": round(annual_dni_kwh_m2, 2),
        "annual_dhi_kwh_m2": round(annual_dhi_kwh_m2, 2),
        "temp_air_mean_c": round(float(df["temp_air"].mean()), 2),
        "temp_air_daytime_mean_c": round(float(df.loc[daytime, "temp_air"].mean()), 2),
        "temp_air_min_c": round(float(df["temp_air"].min()), 2),
        "temp_air_max_c": round(float(df["temp_air"].max()), 2),
        "wind_speed_mean_ms": round(float(df["wind_speed"].mean()), 2),
        "wind_speed_daytime_mean_ms": round(float(df.loc[daytime, "wind_speed"].mean()), 2),
        "wind_speed_max_ms": round(float(df["wind_speed"].max()), 2),
    }

    if precip_col and precip_col in df.columns:
        daily_rain = df[precip_col].resample("D").sum()
        summary["annual_precip_mm"] = round(float(df[precip_col].sum() / n_years), 2)
        summary["days_rain_gt_1mm_per_yr"] = round(float((daily_rain > 1.0).sum() / n_years), 2)
        summary["days_rain_gt_5mm_per_yr"] = round(float((daily_rain > 5.0).sum() / n_years), 2)

    return summary


def main() -> None:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    print("Fetching PVGIS TMY for Abu Dhabi...")
    tmy_df, tmy_meta = fetch_pvgis_tmy()
    print(f"PVGIS TMY fetched: {len(tmy_df)} rows.")

    print("Fetching NASA POWER (2022-2024) for Abu Dhabi...")
    nasa_df, nasa_meta = fetch_nasa_power(2022, 2024)
    print(f"NASA POWER fetched: {len(nasa_df)} rows.")

    # Check if PRECTOTCORR or RH2M need unit verification (NASA POWER RE hourly is mm/hr and %)
    precip_col = "PRECTOTCORR" if "PRECTOTCORR" in nasa_df.columns else None

    report = {
        "fetched_utc": datetime.now(timezone.utc).isoformat(),
        "location": {
            "city": "Abu Dhabi, UAE",
            "latitude": LATITUDE,
            "longitude": LONGITUDE,
            "elevation_m": ELEVATION_M,
        },
        "pvgis_tmy_summary": summarize_dataset(tmy_df, "PVGIS_TMY"),
        "pvgis_months_selected": tmy_meta.get("inputs", {}).get("meteo_data", {}),
        "pvgis_months_years": tmy_meta.get("months_selected", []),
        "nasa_power_summary": summarize_dataset(nasa_df, "NASA_POWER_2022_2024", precip_col=precip_col),
        "nasa_power_by_year": {
            str(yr): summarize_dataset(
                nasa_df[nasa_df.index.year == yr], f"NASA_POWER_{yr}", precip_col=precip_col
            )
            for yr in [2022, 2023, 2024]
        },
    }

    with open(DATA_DIR / "weather_validation.json", "w", encoding="utf-8") as f:
        json.dump(report, f, indent=2)

    print("Saved Data/weather_validation.json")
    print(json.dumps(report["pvgis_tmy_summary"], indent=2))
    print(json.dumps(report["nasa_power_summary"], indent=2))


if __name__ == "__main__":
    main()
