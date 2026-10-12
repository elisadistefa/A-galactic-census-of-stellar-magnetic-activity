#!/usr/bin/env python3
"""Compute lower limits to Gaia DR4 G-band flare energies.

The input is the VOTable produced by query_flare_energy_input.sql. Each input
row represents one source and contains aligned arrays for its flare events.
The output CSV contains one row per flare.

Gaia ``absolute_flux_g`` is an excess count rate in photo-electrons per second.
It is converted first to a mean spectral flux density with the Gaia DR4 G-band
factor c_lambda, then to an approximate passband-integrated flux by multiplying
by the G-band FWHM. The lower-limit energy is

    E_low = 4 pi D^2 t_int DeltaF_G.

The GSP-Phot distances are read in parsecs. The default constants are the Gaia
DR4 values c_lambda,G = 1.45374e-21 W m-2 nm-1 per (electron s-1), FWHM_G =
431.30 nm, and t_int = 40 s.
"""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

import numpy as np


PARSEC_TO_CM = 3.0856775814913673e18
W_M2_TO_ERG_S_CM2 = 1.0e3
DEFAULT_G_C_LAMBDA = 1.45374e-21
DEFAULT_G_FWHM_NM = 431.30
DEFAULT_INTEGRATION_TIME_S = 40.0

REQUIRED_COLUMNS = {
    "source_id",
    "flares_time",
    "absolute_flux_g",
    "reference_model",
    "distance_gspphot",
    "distance_gspphot_lower",
    "distance_gspphot_upper",
}

OUTPUT_COLUMNS = [
    "source_id",
    "flare_index",
    "flare_time",
    "reference_model",
    "reference_model_name",
    "absolute_flux_g",
    "distance_gspphot",
    "distance_gspphot_lower",
    "distance_gspphot_upper",
    "g_excess_flux_density_w_m2_nm",
    "g_excess_flux_w_m2",
    "energy_lower_limit_g_erg",
    "energy_lower_limit_g_distance_lower_erg",
    "energy_lower_limit_g_distance_upper_erg",
    "log10_energy_lower_limit_g_erg",
    "quality_flag",
    "g_c_lambda_w_m2_nm_per_e_s",
    "g_fwhm_nm",
    "integration_time_s",
]


def as_float_array(value) -> np.ndarray:
    """Convert an Astropy scalar or array, including masked data, to 1-D float."""
    return np.ma.asarray(value, dtype=float).filled(np.nan).ravel()


def scalar_float(value) -> float:
    """Convert an Astropy scalar, including a masked value, to float."""
    values = as_float_array(value)
    return float(values[0]) if values.size else np.nan


def reference_model_name(value: float) -> str:
    """Return a readable name for the quiet-state reference model."""
    if not np.isfinite(value):
        return "unknown"
    model = int(value)
    if model == 0:
        return "harmonic"
    if model == 1:
        return "mean"
    return f"unknown_{model}"


def energy_from_distance(
    distance_pc: float,
    excess_flux_w_m2: float,
    integration_time_s: float,
) -> float:
    """Return isotropic-equivalent G-band energy in erg."""
    if not np.isfinite(distance_pc) or distance_pc <= 0.0:
        return np.nan
    distance_cm = distance_pc * PARSEC_TO_CM
    excess_flux_erg_s_cm2 = excess_flux_w_m2 * W_M2_TO_ERG_S_CM2
    return float(
        4.0
        * np.pi
        * distance_cm**2
        * integration_time_s
        * excess_flux_erg_s_cm2
    )


def process_event(
    source_id: str,
    flare_index: int,
    flare_time: float,
    reference_model: float,
    absolute_flux_g: float,
    distance: float,
    distance_lower: float,
    distance_upper: float,
    c_lambda: float,
    fwhm_nm: float,
    integration_time_s: float,
) -> dict[str, object]:
    """Calculate the lower-limit energy for one flare event."""
    result: dict[str, object] = {name: np.nan for name in OUTPUT_COLUMNS}
    result.update(
        {
            "source_id": source_id,
            "flare_index": flare_index,
            "flare_time": flare_time,
            "reference_model": reference_model,
            "reference_model_name": reference_model_name(reference_model),
            "absolute_flux_g": absolute_flux_g,
            "distance_gspphot": distance,
            "distance_gspphot_lower": distance_lower,
            "distance_gspphot_upper": distance_upper,
            "g_c_lambda_w_m2_nm_per_e_s": c_lambda,
            "g_fwhm_nm": fwhm_nm,
            "integration_time_s": integration_time_s,
            "quality_flag": "not_processed",
        }
    )

    if not np.isfinite(reference_model) or int(reference_model) not in (0, 1):
        result["quality_flag"] = "invalid_or_unsupported_reference_model"
        return result
    if not np.isfinite(absolute_flux_g) or absolute_flux_g <= 0.0:
        result["quality_flag"] = "missing_or_nonpositive_g_excess_flux"
        return result
    if not np.isfinite(distance) or distance <= 0.0:
        result["quality_flag"] = "missing_or_invalid_distance"
        return result

    flux_density = absolute_flux_g * c_lambda
    integrated_flux = flux_density * fwhm_nm
    energy = energy_from_distance(distance, integrated_flux, integration_time_s)

    result.update(
        {
            "g_excess_flux_density_w_m2_nm": flux_density,
            "g_excess_flux_w_m2": integrated_flux,
            "energy_lower_limit_g_erg": energy,
            "log10_energy_lower_limit_g_erg": np.log10(energy),
            "quality_flag": "ok",
        }
    )

    if np.isfinite(distance_lower) and distance_lower > 0.0:
        result["energy_lower_limit_g_distance_lower_erg"] = energy_from_distance(
            distance_lower, integrated_flux, integration_time_s
        )
    if np.isfinite(distance_upper) and distance_upper > 0.0:
        result["energy_lower_limit_g_distance_upper_erg"] = energy_from_distance(
            distance_upper, integrated_flux, integration_time_s
        )
    return result


def process_catalogue(
    input_path: Path,
    c_lambda: float,
    fwhm_nm: float,
    integration_time_s: float,
) -> list[dict[str, object]]:
    """Expand the source-level arrays and process every flare event."""
    from astropy.table import Table

    table = Table.read(input_path)
    columns = {name.casefold(): name for name in table.colnames}
    missing = REQUIRED_COLUMNS.difference(columns)
    if missing:
        raise KeyError(
            f"Missing input columns: {sorted(missing)}. "
            f"Available columns: {table.colnames}"
        )

    rows: list[dict[str, object]] = []
    for source in table:
        source_id = str(int(source[columns["source_id"]]))
        flare_times = as_float_array(source[columns["flares_time"]])
        fluxes_g = as_float_array(source[columns["absolute_flux_g"]])
        reference_models = as_float_array(source[columns["reference_model"]])
        lengths = {
            "flares_time": flare_times.size,
            "absolute_flux_g": fluxes_g.size,
            "reference_model": reference_models.size,
        }
        if len(set(lengths.values())) != 1:
            raise ValueError(
                f"Source {source_id} has arrays with different lengths: {lengths}"
            )

        distance = scalar_float(source[columns["distance_gspphot"]])
        distance_lower = scalar_float(source[columns["distance_gspphot_lower"]])
        distance_upper = scalar_float(source[columns["distance_gspphot_upper"]])

        for index in range(flare_times.size):
            rows.append(
                process_event(
                    source_id=source_id,
                    flare_index=index,
                    flare_time=float(flare_times[index]),
                    reference_model=float(reference_models[index]),
                    absolute_flux_g=float(fluxes_g[index]),
                    distance=distance,
                    distance_lower=distance_lower,
                    distance_upper=distance_upper,
                    c_lambda=c_lambda,
                    fwhm_nm=fwhm_nm,
                    integration_time_s=integration_time_s,
                )
            )
    return rows


def write_csv(path: Path, rows: list[dict[str, object]]) -> None:
    """Write the event-level output catalogue."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=OUTPUT_COLUMNS)
        writer.writeheader()
        writer.writerows(rows)


def print_summary(rows: list[dict[str, object]], output_path: Path) -> None:
    """Print event counts grouped by processing result."""
    counts: dict[str, int] = {}
    for row in rows:
        flag = str(row["quality_flag"])
        counts[flag] = counts.get(flag, 0) + 1

    print(f"Flare events: {len(rows)}")
    print("Energy results:")
    for flag in sorted(counts):
        print(f"  {flag}: {counts[flag]}")
    print(f"Output: {output_path}")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "input",
        type=Path,
        help="VOTable produced by query_flare_energy_input.sql",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=Path("flare_energy_lower_limits.csv"),
        help="Output event-level CSV (default: flare_energy_lower_limits.csv)",
    )
    parser.add_argument(
        "--g-c-lambda",
        type=float,
        default=DEFAULT_G_C_LAMBDA,
        help=(
            "G-band conversion from electron s-1 to W m-2 nm-1 "
            f"(default: {DEFAULT_G_C_LAMBDA:.5e})"
        ),
    )
    parser.add_argument(
        "--g-fwhm",
        type=float,
        default=DEFAULT_G_FWHM_NM,
        help=f"G-band FWHM in nm (default: {DEFAULT_G_FWHM_NM:.2f})",
    )
    parser.add_argument(
        "--integration-time",
        type=float,
        default=DEFAULT_INTEGRATION_TIME_S,
        help=(
            "Effective G-band transit integration time in seconds "
            f"(default: {DEFAULT_INTEGRATION_TIME_S:.1f})"
        ),
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    if args.g_c_lambda <= 0.0:
        raise ValueError("--g-c-lambda must be positive.")
    if args.g_fwhm <= 0.0:
        raise ValueError("--g-fwhm must be positive.")
    if args.integration_time <= 0.0:
        raise ValueError("--integration-time must be positive.")

    rows = process_catalogue(
        input_path=args.input,
        c_lambda=args.g_c_lambda,
        fwhm_nm=args.g_fwhm,
        integration_time_s=args.integration_time,
    )
    write_csv(args.output, rows)
    print_summary(rows, args.output)


if __name__ == "__main__":
    main()

