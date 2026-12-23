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


def fetch_pvgis_hourly_series(start_year: int = 2005, end_year: int = 2023) -> dict:
    """
    Attempt to retrieve PVGIS-SARAH3 + ERA5 hourly series (seriescalc) for 2005-2023.
    If the JRC PVGIS API is unavailable (e.g., maintenance notice), record UNAVAILABLE status cleanly.
    """
    import requests

    probe = requests.get(
        "https://re.jrc.ec.europa.eu/api/v5_3/seriescalc",
        params={
            "lat": LATITUDE,
            "lon": LONGITUDE,
            "startyear": start_year,
            "endyear": start_year,
            "raddatabase": "PVGIS-SARAH3",
            "outputformat": "json",
            "components": 1,
            "angle": 0,
            "aspect": 0,
        },
        timeout=30,
    )
    text_head = probe.text[:400].lower()
    if probe.status_code != 200 or "<html" in text_head or "temporarily unavailable" in text_head:
        reason = "PVGIS API returned HTML maintenance page"
        if "temporarily unavailable until 4 january" in text_head:
            reason = "PVGIS API maintenance: 'This service is temporarily unavailable until 4 January.'"
        return {
            "status": "UNAVAILABLE",
            "reason": reason,
            "endpoint": "https://re.jrc.ec.europa.eu/api/v5_3/seriescalc",
            "requested_years": f"{start_year}-{end_year}",
            "checked_utc": datetime.now(timezone.utc).isoformat(),
        }

    data, meta = pvlib.iotools.get_pvgis_hourly(
        latitude=LATITUDE,
        longitude=LONGITUDE,
        start=start_year,
        end=end_year,
        raddatabase="PVGIS-SARAH3",
        components=True,
        surface_tilt=0,
        surface_azimuth=180,
        outputformat="json",
        usehorizon=True,
        pvcalculation=False,
        map_variables=True,
        timeout=120,
    )
    out_csv = DATA_DIR / f"abudhabi_pvgis_sarah3_{start_year}_{end_year}.csv"
    data.to_csv(out_csv)
    with open(DATA_DIR / f"abudhabi_pvgis_sarah3_{start_year}_{end_year}_meta.json", "w", encoding="utf-8") as f:
        json.dump(meta, f, indent=2)
    return {
        "status": "VERIFIED",
        "rows": int(len(data)),
        "path": str(out_csv),
        "checked_utc": datetime.now(timezone.utc).isoformat(),
    }


def fetch_era5_openmeteo(start_year: int = 2005, end_year: int = 2025) -> tuple[pd.DataFrame, dict]:
    """Retrieve hourly ERA5 radiation & meteorology via Open-Meteo Archive API."""
    import requests
    from requests.adapters import HTTPAdapter
    from urllib3.util.retry import Retry

    session = requests.Session()
    retries = Retry(total=5, backoff_factor=1.5, status_forcelist=[429, 500, 502, 503, 504])
    session.mount("https://", HTTPAdapter(max_retries=retries))

    chunks: list[pd.DataFrame] = []
    year_ranges = []
    cur = start_year
    while cur <= end_year:
        nxt = min(cur + 4, end_year)
        year_ranges.append((cur, nxt))
        cur = nxt + 1

    meta_sample: dict = {}
    for s_yr, e_yr in year_ranges:
        resp = session.get(
            "https://archive-api.open-meteo.com/v1/archive",
            params={
                "latitude": LATITUDE,
                "longitude": LONGITUDE,
                "start_date": f"{s_yr}-01-01",
                "end_date": f"{e_yr}-12-31",
                "hourly": (
                    "shortwave_radiation,direct_normal_irradiance,diffuse_radiation,"
                    "temperature_2m,wind_speed_10m,precipitation"
                ),
                "models": "era5",
                "wind_speed_unit": "ms",
                "timezone": "UTC",
            },
            timeout=60,
        )
        resp.raise_for_status()
        payload = resp.json()
        if not meta_sample:
            meta_sample = {k: v for k, v in payload.items() if k != "hourly"}
        chunk_df = pd.DataFrame(payload["hourly"])
        chunks.append(chunk_df)

    df = pd.concat(chunks, ignore_index=True).rename(
        columns={
            "time": "time_utc",
            "shortwave_radiation": "ghi",
            "direct_normal_irradiance": "dni",
            "diffuse_radiation": "dhi",
            "temperature_2m": "temp_air",
            "wind_speed_10m": "wind_speed",
            "precipitation": "precip_mm",
        }
    )
    df["time_utc"] = pd.to_datetime(df["time_utc"], utc=True)
    df = df.set_index("time_utc").sort_index()
    out_csv = DATA_DIR / f"abudhabi_era5_{start_year}_{end_year}.csv"
    df.to_csv(out_csv)
    with open(DATA_DIR / f"abudhabi_era5_{start_year}_{end_year}_meta.json", "w", encoding="utf-8") as f:
        json.dump(meta_sample, f, indent=2)
    return df, meta_sample


def fetch_noaa_gsod_precip(start_year: int = 2005, end_year: int = 2025) -> pd.DataFrame:
    """Retrieve Abu Dhabi International Airport (WMO 41217099999) daily precipitation from NOAA GSOD."""
    import requests

    resp = requests.get(
        "https://www.ncei.noaa.gov/access/services/data/v1",
        params={
            "dataset": "global-summary-of-the-day",
            "stations": "41217099999",
            "startDate": f"{start_year}-01-01",
            "endDate": f"{end_year}-12-31",
            "dataTypes": "PRCP,PRCP_ATTRIBUTES,FRSHTT",
            "format": "json",
        },
        timeout=45,
    )
    resp.raise_for_status()
    df = pd.DataFrame(resp.json())
    df["date"] = pd.to_datetime(df["DATE"]).dt.tz_localize("UTC")
    df["prcp_in"] = pd.to_numeric(df["PRCP"].astype(str).str.strip(), errors="coerce")
    df["prcp_mm"] = np.where(df["prcp_in"] < 99.0, df["prcp_in"] * 25.4, np.nan)
    df = df.set_index("date").sort_index()[["prcp_mm", "PRCP_ATTRIBUTES", "FRSHTT"]]
    df.to_csv(DATA_DIR / f"abudhabi_noaa_gsod_{start_year}_{end_year}.csv")
    return df


def fetch_meteostat_daily(start_year: int = 2005, end_year: int = 2025) -> pd.DataFrame:
    """Retrieve Abu Dhabi International Airport (WMO 41217) daily station record from Meteostat bulk."""
    import gzip
    import io
    import requests

    resp = requests.get("https://bulk.meteostat.net/v2/daily/41217.csv.gz", timeout=30)
    resp.raise_for_status()
    cols = ["date", "tavg", "tmin", "tmax", "prcp", "snow", "wdir", "wspd", "wpgt", "pres", "tsun"]
    df = pd.read_csv(io.BytesIO(gzip.decompress(resp.content)), names=cols)
    df["date"] = pd.to_datetime(df["date"]).dt.tz_localize("UTC")
    df = df.set_index("date").sort_index()
    df = df[(df.index.year >= start_year) & (df.index.year <= end_year)]
    df.to_csv(DATA_DIR / f"abudhabi_meteostat_41217_{start_year}_{end_year}.csv")
    return df


def fetch_openmeteo_air_quality(start_year: int = 2023, end_year: int = 2025) -> pd.DataFrame:
    """Retrieve hourly CAMS PM2.5 and PM10 (ug/m3) via Open-Meteo Air Quality API."""
    import requests
    from requests.adapters import HTTPAdapter
    from urllib3.util.retry import Retry

    session = requests.Session()
    retries = Retry(total=5, backoff_factor=1.5, status_forcelist=[429, 500, 502, 503, 504])
    session.mount("https://", HTTPAdapter(max_retries=retries))

    chunks: list[pd.DataFrame] = []
    for yr in range(start_year, end_year + 1):
        resp = session.get(
            "https://air-quality-api.open-meteo.com/v1/air-quality",
            params={
                "latitude": LATITUDE,
                "longitude": LONGITUDE,
                "start_date": f"{yr}-01-01",
                "end_date": f"{yr}-12-31",
                "hourly": "pm10,pm2_5",
                "timezone": "UTC",
            },
            timeout=45,
        )
        resp.raise_for_status()
        chunks.append(pd.DataFrame(resp.json()["hourly"]))

    df = pd.concat(chunks, ignore_index=True).rename(columns={"time": "time_utc"})
    df["time_utc"] = pd.to_datetime(df["time_utc"], utc=True)
    df = df.set_index("time_utc").sort_index()
    df.to_csv(DATA_DIR / f"abudhabi_air_quality_{start_year}_{end_year}.csv")
    return df


def fetch_nasa_power(start_year: int = 2022, end_year: int = 2025) -> tuple[pd.DataFrame, dict]:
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

    # Annualized totals in kWh/m^2/yr over full calendar years when complete (handles 366-day leap years cleanly)
    unique_yrs = df.index.year.unique()
    if len(unique_yrs) >= 1 and n_rows in (len(unique_yrs) * 8760, len(unique_yrs) * 8760 + sum(24 for y in unique_yrs if pd.Timestamp(int(y), 12, 31).is_leap_year)):
        n_years = float(len(unique_yrs))
    else:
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


def main(refresh_tmy: bool = False) -> None:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    tmy_csv = DATA_DIR / "abudhabi_pvgis_tmy.csv"
    tmy_meta_path = DATA_DIR / "abudhabi_pvgis_tmy_meta.json"
    if refresh_tmy or not tmy_csv.exists():
        print("Fetching PVGIS TMY for Abu Dhabi...")
        try:
            tmy_df, tmy_meta = fetch_pvgis_tmy()
            print(f"PVGIS TMY fetched: {len(tmy_df)} rows.")
        except Exception as exc:
            print(f"PVGIS TMY fetch failed ({exc}); loading cached CSV.")
            tmy_df = pd.read_csv(tmy_csv, index_col=0, parse_dates=True)
            tmy_meta = json.loads(tmy_meta_path.read_text(encoding="utf-8"))
    else:
        tmy_df = pd.read_csv(tmy_csv, index_col=0, parse_dates=True)
        tmy_meta = json.loads(tmy_meta_path.read_text(encoding="utf-8"))
        print(f"Loaded cached PVGIS TMY: {len(tmy_df)} rows.")

    print("Checking PVGIS-SARAH3 + ERA5 seriescalc (2005-2023)...")
    pvgis_series_status = fetch_pvgis_hourly_series(2005, 2023)
    print("PVGIS seriescalc status:", pvgis_series_status["status"], pvgis_series_status.get("reason", ""))

    print("Fetching ERA5 hourly (2005-2025) via Open-Meteo...")
    era5_df, _ = fetch_era5_openmeteo(2005, 2025)
    print(f"ERA5 fetched: {len(era5_df)} rows.")

    print("Fetching NASA POWER (2022-2025) for Abu Dhabi...")
    nasa_df, nasa_meta = fetch_nasa_power(2022, 2025)
    print(f"NASA POWER fetched: {len(nasa_df)} rows.")

    print("Fetching Abu Dhabi Airport (WMO 41217) station precipitation (NOAA GSOD & Meteostat)...")
    gsod_df = fetch_noaa_gsod_precip(2005, 2025)
    met_df = fetch_meteostat_daily(2005, 2025)
    print(f"NOAA GSOD rows: {len(gsod_df)}, Meteostat rows: {len(met_df)}")

    print("Fetching Open-Meteo CAMS PM2.5/PM10 (2023-2025)...")
    aq_df = fetch_openmeteo_air_quality(2023, 2025)
    print(f"Air quality rows: {len(aq_df)}, NaNs: {int(aq_df.isna().sum().sum())}")

    precip_col = "PRECTOTCORR" if "PRECTOTCORR" in nasa_df.columns else None

    def _daily_rain_stats(series: pd.Series) -> dict:
        valid = series.dropna()
        by_yr = {}
        for yr in sorted(valid.index.year.unique()):
            sub = valid[valid.index.year == yr]
            by_yr[str(yr)] = {
                "valid_days": int(len(sub)),
                "annual_precip_mm": round(float(sub.sum()), 2),
                "days_ge_5mm": int((sub >= 5.0).sum()),
                "days_ge_1mm": int((sub >= 1.0).sum()),
            }
        return by_yr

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
        "pvgis_seriescalc_2005_2023": pvgis_series_status,
        "era5_2005_2023_summary": summarize_dataset(
            era5_df[(era5_df.index.year >= 2005) & (era5_df.index.year <= 2023)],
            "ERA5_2005_2023",
            precip_col="precip_mm",
        ),
        "era5_by_year": {
            str(yr): summarize_dataset(
                era5_df[era5_df.index.year == yr], f"ERA5_{yr}", precip_col="precip_mm"
            )
            for yr in range(2005, 2026)
        },
        "nasa_power_summary": summarize_dataset(nasa_df, "NASA_POWER_2022_2025", precip_col=precip_col),
        "nasa_power_by_year": {
            str(yr): summarize_dataset(
                nasa_df[nasa_df.index.year == yr], f"NASA_POWER_{yr}", precip_col=precip_col
            )
            for yr in [2022, 2023, 2024, 2025]
        },
        "station_precip_comparison": {
            "noaa_gsod_41217099999": _daily_rain_stats(gsod_df["prcp_mm"]),
            "meteostat_41217": _daily_rain_stats(met_df["prcp"]),
        },
        "air_quality_pm_2023_2025": {
            "rows": int(len(aq_df)),
            "nan_counts": {c: int(aq_df[c].isna().sum()) for c in aq_df.columns},
            "pm2_5_mean_ug_m3": round(float(aq_df["pm2_5"].mean()), 2),
            "pm10_mean_ug_m3": round(float(aq_df["pm10"].mean()), 2),
        },
    }

    with open(DATA_DIR / "weather_validation.json", "w", encoding="utf-8") as f:
        json.dump(report, f, indent=2)

    print("Saved Data/weather_validation.json")
    print(json.dumps(report["pvgis_tmy_summary"], indent=2))
    print(json.dumps(report["era5_2005_2023_summary"], indent=2))
    print(json.dumps(report["nasa_power_summary"], indent=2))


if __name__ == "__main__":
    main()
