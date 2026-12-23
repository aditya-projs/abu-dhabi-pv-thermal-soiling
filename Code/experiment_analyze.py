"""Analyze supervised Grade 11 matched-panel soiling and thermal-coefficient measurements.

Usage:
    .venv/bin/python Code/experiment_analyze.py \
        --soiling-csv path/to/soiling_log.csv \
        --thermal-csv path/to/thermal_log.csv \
        --out-json path/to/experiment_fit_summary.json
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import curve_fit
from scipy.stats import t as student_t


def compute_power_with_uncertainty(
    v_load: np.ndarray,
    i_load: np.ndarray,
    rel_dv: float = 0.005,
    rel_di: float = 0.015,
) -> tuple[np.ndarray, np.ndarray]:
    """Return loaded power P = V*I and quadrature uncertainty delta_P (Taylor 1997, Ch. 3)."""
    p = v_load * i_load
    rel_dp = np.sqrt(rel_dv**2 + rel_di**2)
    return p, np.abs(p) * rel_dp


def fit_thermal_coefficient(
    df_therm: pd.DataFrame,
    rel_dv: float = 0.005,
    rel_di: float = 0.015,
    t_ref_c: float = 25.0,
) -> dict:
    """Fit Voc(T) and P(T)/P(25 C) via least-squares regression (Taylor 1997, Ch. 8)."""
    t_mod = df_therm["t_backsheet_c"].to_numpy(dtype=float)
    voc = df_therm["voc_v"].to_numpy(dtype=float)
    v_l = df_therm["v_load_v"].to_numpy(dtype=float)
    i_l = df_therm["i_load_a"].to_numpy(dtype=float)

    if len(t_mod) < 3:
        raise ValueError("Need at least 3 thermal sweep rows for regression and uncertainty.")

    p_load, dp_load = compute_power_with_uncertainty(v_l, i_l, rel_dv=rel_dv, rel_di=rel_di)
    dt = t_mod - t_ref_c
    dof = len(t_mod) - 2
    tcrit = float(student_t.ppf(0.975, df=dof))

    # Linear fit P(T) = P_ref * (1 + gamma_P * (T - 25)) = intercept + slope * (T - 25)
    slope_p, intercept_p = np.polyfit(dt, p_load, 1)
    pred_p = intercept_p + slope_p * dt
    s_yx_p = float(np.sqrt(np.sum((p_load - pred_p) ** 2) / dof))
    ss_dt = float(np.sum((dt - np.mean(dt)) ** 2))
    se_slope_p = s_yx_p / np.sqrt(ss_dt)
    se_intercept_p = s_yx_p * np.sqrt(1.0 / len(dt) + (np.mean(dt) ** 2) / ss_dt)

    gamma_p = slope_p / intercept_p
    # Quadrature propagation for ratio gamma_P = slope / intercept
    se_gamma_p = abs(gamma_p) * np.sqrt((se_slope_p / slope_p) ** 2 + (se_intercept_p / intercept_p) ** 2)

    # Linear fit Voc(T) = Voc_ref + beta_Voc * (T - 25)
    slope_v, intercept_v = np.polyfit(dt, voc, 1)
    pred_v = intercept_v + slope_v * dt
    s_yx_v = float(np.sqrt(np.sum((voc - pred_v) ** 2) / dof))
    se_slope_v = s_yx_v / np.sqrt(ss_dt)
    beta_voc_rel = slope_v / intercept_v

    return {
        "n_points": int(len(t_mod)),
        "dof": int(dof),
        "p_ref_25c_w": round(float(intercept_p), 4),
        "p_ref_se_w": round(float(se_intercept_p), 4),
        "gamma_p_per_c": round(float(gamma_p), 6),
        "gamma_p_se_per_c": round(float(se_gamma_p), 6),
        "gamma_p_ci95_pct_per_c": [
            round(float((gamma_p - tcrit * se_gamma_p) * 100.0), 4),
            round(float((gamma_p + tcrit * se_gamma_p) * 100.0), 4),
        ],
        "gamma_p_pct_per_c": round(float(gamma_p * 100.0), 4),
        "voc_ref_25c_v": round(float(intercept_v), 4),
        "beta_voc_v_per_c": round(float(slope_v), 5),
        "beta_voc_se_v_per_c": round(float(se_slope_v), 5),
        "beta_voc_pct_per_c": round(float(beta_voc_rel * 100.0), 4),
        "mean_instrument_dp_pct": round(float(np.mean(dp_load / p_load) * 100.0), 3),
        "model_baseline_gamma_pct_per_c": -0.35,
    }


def fit_soiling_ratio(
    df_soil: pd.DataFrame,
    gamma_p_per_c: float = -0.0035,
    rel_dv: float = 0.005,
    rel_di: float = 0.015,
) -> tuple[pd.DataFrame, dict]:
    """Compute temperature-normalized SR(t) and fit linear & power-law soiling loss vs time."""
    days = df_soil["day_number"].to_numpy(dtype=float)
    pa, dpa = compute_power_with_uncertainty(
        df_soil["clean_panel_v_load_v"].to_numpy(dtype=float),
        df_soil["clean_panel_i_load_a"].to_numpy(dtype=float),
        rel_dv=rel_dv,
        rel_di=rel_di,
    )
    pb, dpb = compute_power_with_uncertainty(
        df_soil["soiled_panel_v_load_v"].to_numpy(dtype=float),
        df_soil["soiled_panel_i_load_a"].to_numpy(dtype=float),
        rel_dv=rel_dv,
        rel_di=rel_di,
    )
    ta = df_soil["clean_panel_t_backsheet_c"].to_numpy(dtype=float)
    tb = df_soil["soiled_panel_t_backsheet_c"].to_numpy(dtype=float)

    # Normalize soiled panel power to clean panel temperature to isolate optical transmittance loss
    temp_corr = 1.0 + gamma_p_per_c * (ta - tb)
    pb_corr = pb * temp_corr
    dpb_corr = dpb * temp_corr

    raw_ratio = pb_corr / pa
    day0_idx = int(np.argmin(days))
    cal0 = float(raw_ratio[day0_idx])
    sr = raw_ratio / cal0
    # Quadrature uncertainty on SR(t)
    rel_sr = np.sqrt((dpb_corr / pb_corr) ** 2 + (dpa / pa) ** 2)
    dsr = sr * rel_sr
    loss_frac = 1.0 - sr

    out_df = df_soil.copy()
    out_df["p_clean_w"] = pa
    out_df["p_soiled_temp_corr_w"] = pb_corr
    out_df["soiling_ratio"] = sr
    out_df["soiling_ratio_unc"] = dsr
    out_df["soiling_loss_frac"] = loss_frac

    # Fit on days > 0
    mask = days > 0
    if int(mask.sum()) < 3:
        raise ValueError("Need at least 3 days with day_number > 0 to fit soiling rate.")
    d_pos = days[mask]
    l_pos = loss_frac[mask]
    dl_pos = dsr[mask]

    # 1) Linear through origin: L(d) = r * d
    r_lin = float(np.sum(d_pos * l_pos) / np.sum(d_pos**2))
    resid_lin = l_pos - r_lin * d_pos
    dof_lin = len(d_pos) - 1
    s_lin = float(np.sqrt(np.sum(resid_lin**2) / dof_lin))
    se_r_lin = s_lin / float(np.sqrt(np.sum(d_pos**2)))
    tcrit_lin = float(student_t.ppf(0.975, df=dof_lin))

    # 2) Power law: L(d) = a * d^b
    popt_pw, pcov_pw = curve_fit(
        lambda d, a, b: a * np.power(d, b),
        d_pos,
        np.clip(l_pos, 1e-6, 0.99),
        sigma=np.maximum(dl_pos, 1e-4),
        p0=[0.005, 0.7],
        bounds=([0.0, 0.05], [0.5, 2.5]),
        maxfev=5000,
    )
    se_pw = np.sqrt(np.diag(pcov_pw))

    summary = {
        "n_observations": int(len(days)),
        "day0_calibration_ratio": round(cal0, 4),
        "linear_rate_per_day": round(r_lin, 6),
        "linear_rate_pct_per_day": round(r_lin * 100.0, 4),
        "linear_rate_se_pct_per_day": round(se_r_lin * 100.0, 4),
        "linear_rate_ci95_pct_per_day": [
            round((r_lin - tcrit_lin * se_r_lin) * 100.0, 4),
            round((r_lin + tcrit_lin * se_r_lin) * 100.0, 4),
        ],
        "power_law_a": round(float(popt_pw[0]), 6),
        "power_law_a_se": round(float(se_pw[0]), 6),
        "power_law_b": round(float(popt_pw[1]), 6),
        "power_law_b_se": round(float(se_pw[1]), 6),
        "model_linear_pct_per_day": 0.30,
    }
    return out_df, summary


def main() -> None:
    parser = argparse.ArgumentParser(description="Analyze Grade 11 PV soiling and thermal experiment CSVs.")
    parser.add_argument("--soiling-csv", type=Path, required=True, help="Logged soiling trial CSV.")
    parser.add_argument("--thermal-csv", type=Path, required=True, help="Logged thermal sweep CSV.")
    parser.add_argument("--out-json", type=Path, default=Path("experiment_fit_summary.json"))
    parser.add_argument("--out-soiling-csv", type=Path, default=None)
    parser.add_argument("--dv-frac", type=float, default=0.005)
    parser.add_argument("--di-frac", type=float, default=0.015)
    args = parser.parse_args()

    df_therm = pd.read_csv(args.thermal_csv)
    df_soil = pd.read_csv(args.soiling_csv)
    if len(df_therm) == 0 or len(df_soil) == 0:
        raise ValueError("Input CSVs contain header only (0 data rows). Log experimental readings first.")

    therm_fit = fit_thermal_coefficient(df_therm, rel_dv=args.dv_frac, rel_di=args.di_frac)
    soil_df, soil_fit = fit_soiling_ratio(
        df_soil, gamma_p_per_c=therm_fit["gamma_p_per_c"], rel_dv=args.dv_frac, rel_di=args.di_frac
    )

    payload = {"thermal_fit": therm_fit, "soiling_fit": soil_fit}
    args.out_json.parent.mkdir(parents=True, exist_ok=True)
    args.out_json.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    if args.out_soiling_csv is not None:
        soil_df.to_csv(args.out_soiling_csv, index=False)
    print(json.dumps(payload, indent=2))


if __name__ == "__main__":
    main()
