"""Plot Grade 11 matched-panel soiling and thermal regression results against model curves.

Usage:
    .venv/bin/python Code/experiment_plot.py \
        --soiling-csv path/to/soiling_log.csv \
        --thermal-csv path/to/thermal_log.csv \
        --out-png path/to/experiment_results.png
"""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from experiment_analyze import fit_soiling_ratio, fit_thermal_coefficient
from pv_models import fit_shah2020_power_law


def make_experiment_plot(
    df_soil: pd.DataFrame,
    df_therm: pd.DataFrame,
    out_png: Path,
) -> dict:
    """Create two-panel diagnostic plot comparing measured data against Abu Dhabi model curves."""
    therm_fit = fit_thermal_coefficient(df_therm)
    soil_df, soil_fit = fit_soiling_ratio(df_soil, gamma_p_per_c=therm_fit["gamma_p_per_c"])

    a_shah, b_shah, _ = fit_shah2020_power_law()
    days = soil_df["day_number"].to_numpy(dtype=float)
    loss_pct = soil_df["soiling_loss_frac"].to_numpy(dtype=float) * 100.0
    unc_pct = soil_df["soiling_ratio_unc"].to_numpy(dtype=float) * 100.0
    d_grid = np.linspace(0, max(float(days.max()), 1.0), 100)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.1))

    # Panel (a): Measured 1 - SR(t) vs linear/power-law fits & model benchmarks
    ax1.errorbar(days, loss_pct, yerr=unc_pct, fmt="ko", capsize=3, label="Measured 1 - SR(t)")
    ax1.plot(
        d_grid,
        soil_fit["linear_rate_pct_per_day"] * d_grid,
        "b-",
        lw=1.6,
        label=f"Linear fit ({soil_fit['linear_rate_pct_per_day']:.2f}%/d)",
    )
    ax1.plot(
        d_grid,
        soil_fit["power_law_a"] * np.power(d_grid, soil_fit["power_law_b"]) * 100.0,
        "g--",
        lw=1.5,
        label="Power-law fit",
    )
    ax1.plot(d_grid, 0.30 * d_grid, "r:", lw=1.4, label="IEA-PVPS model (0.30%/d)")
    ax1.plot(d_grid, a_shah * np.power(d_grid, b_shah) * 100.0, color="#888888", ls="-.", lw=1.3, label="Shah et al. (2020) fit")
    ax1.set_xlabel("Days Since Cleaning")
    ax1.set_ylabel("Soiling Power Loss 1 - SR (%)")
    ax1.set_title("(a) Measured Soiling Loss vs. Model Curves")
    ax1.grid(alpha=0.25)
    ax1.legend(frameon=False, fontsize=7.6)

    # Panel (b): Normalized loaded power vs backsheet temperature
    t_mod = df_therm["t_backsheet_c"].to_numpy(dtype=float)
    p_meas = (df_therm["v_load_v"] * df_therm["i_load_a"]).to_numpy(dtype=float)
    p_norm = p_meas / therm_fit["p_ref_25c_w"]
    t_grid = np.linspace(min(float(t_mod.min()), 25.0), float(t_mod.max()), 100)

    ax2.plot(t_mod, p_norm, "o", color="#d95f02", label="Measured P / P(25 °C)")
    ax2.plot(
        t_grid,
        1.0 + therm_fit["gamma_p_per_c"] * (t_grid - 25.0),
        "-",
        color="#d95f02",
        lw=1.6,
        label=f"Measured fit ({therm_fit['gamma_p_pct_per_c']:.3f}%/°C)",
    )
    ax2.plot(
        t_grid,
        1.0 - 0.0035 * (t_grid - 25.0),
        "k--",
        lw=1.4,
        label="Baseline PERC model (-0.350%/°C)",
    )
    ax2.set_xlabel("Backsheet Temperature (°C)")
    ax2.set_ylabel("Normalized Loaded Power P / P(25 °C)")
    ax2.set_title("(b) Empirical Temperature Coefficient Check")
    ax2.grid(alpha=0.25)
    ax2.legend(frameon=False, fontsize=7.6)

    fig.tight_layout()
    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png, dpi=300)
    plt.close(fig)
    return {"thermal_fit": therm_fit, "soiling_fit": soil_fit}


def main() -> None:
    parser = argparse.ArgumentParser(description="Plot Grade 11 PV experiment data.")
    parser.add_argument("--soiling-csv", type=Path, required=True)
    parser.add_argument("--thermal-csv", type=Path, required=True)
    parser.add_argument("--out-png", type=Path, default=Path("experiment_results.png"))
    args = parser.parse_args()

    df_soil = pd.read_csv(args.soiling_csv)
    df_therm = pd.read_csv(args.thermal_csv)
    if len(df_soil) == 0 or len(df_therm) == 0:
        raise ValueError("Input CSVs have 0 data rows. Log experimental readings before plotting.")
    make_experiment_plot(df_soil, df_therm, args.out_png)
    print(f"Saved {args.out_png}")


if __name__ == "__main__":
    main()
