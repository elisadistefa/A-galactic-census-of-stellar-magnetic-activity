#!/usr/bin/env python3
"""Estimate Gaia flare black-body temperatures from three-band excess fluxes.

The input table is the VOTable produced by
``queries/flare_temperature/query_flare_temperature_input.sql``. Each row
contains one source and aligned arrays describing its detected flares.

The script can process events whose quiet state was represented either by the
harmonic model (``reference_model == 0``), by the segment mean
(``reference_model == 1``), or by both. Harmonic-only processing remains the
default. Three independent temperatures are derived from the BP/RP, G/RP, and
G/BP excess-flux ratios. Rank 1 is the mean of three estimates with relative
spread <= 20%; rank 2 is the mean with spread between 20% and 40%; rank 3 is
the BP/RP colour temperature when the three-band estimates are incomplete or
more discrepant. No temperature is assigned if BP/RP itself has no physically
valid solution.

The calculation is performed in photo-electron space. For passband X, the
tabulated response is used to compute

    I_X(T) = integral B_lambda(T) * lambda/(h*c) * S_X(lambda) dlambda.

The projected flare area, distance, and telescope pupil area cancel in the
ratios. The reader supports the Gaia DR4 CSV format, in which each band has its
own wavelength grid, and the older seven-column whitespace-delimited format.
Values equal to 99.99 in the older format are treated as undefined.
"""

from __future__ import annotations

import argparse
import csv
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from astropy.table import Table


PLANCK_CONSTANT = 6.62607015e-34  # J s
LIGHT_SPEED = 299792458.0  # m s-1
BOLTZMANN_CONSTANT = 1.380649e-23  # J K-1
UNDEFINED_PASSBAND_VALUE = 99.99
HARMONIC_REFERENCE_MODEL = 0
MEAN_REFERENCE_MODEL = 1

REQUIRED_COLUMNS = {
    "source_id",
    "flares_time",
    "absolute_flux_g",
    "absolute_flux_bp",
    "absolute_flux_rp",
    "reference_model",
    "teff_gspphot",
    "teff_gspphot_lower",
    "teff_gspphot_upper",
}

OUTPUT_COLUMNS = [
    "source_id",
    "flare_index",
    "flare_time",
    "reference_model",
    "reference_model_name",
    "reference_quality_flag",
    "teff_gspphot",
    "teff_gspphot_lower",
    "teff_gspphot_upper",
    "absolute_flux_g",
    "absolute_flux_bp",
    "absolute_flux_rp",
    "q_bp_rp",
    "q_g_rp",
    "q_g_bp",
    "tflare_bp_rp",
    "status_bp_rp",
    "tflare_g_rp",
    "status_g_rp",
    "tflare_g_bp",
    "status_g_bp",
    "relative_spread",
    "tflare",
    "temperature_rank",
    "quality_flag",
    "passband_file",
]


@dataclass(frozen=True)
class BandIntegrals:
    temperature: np.ndarray
    g: np.ndarray
    bp: np.ndarray
    rp: np.ndarray


@dataclass(frozen=True)
class RatioSolution:
    temperature: float
    status: str


def as_float_array(value) -> np.ndarray:
    """Return an Astropy scalar/array, including masked data, as 1-D float."""
    return np.ma.asarray(value, dtype=float).filled(np.nan).ravel()


def scalar_float(value) -> float:
    """Convert an Astropy scalar, including a masked value, to float."""
    array = as_float_array(value)
    return float(array[0]) if array.size else np.nan


def describe_reference_model(value: float) -> tuple[str, str]:
    """Return the model name and its independent reliability classification."""
    if not np.isfinite(value):
        return "unknown", "invalid_reference_model"
    model = int(value)
    if model == HARMONIC_REFERENCE_MODEL:
        return "harmonic", "harmonic_reference"
    if model == MEAN_REFERENCE_MODEL:
        return "mean", "mean_reference"
    return f"unknown_{model}", "unsupported_reference_model"


def validate_passband(
    name: str,
    wavelength_nm: np.ndarray,
    response: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """Remove undefined samples and validate one passband wavelength grid."""
    wavelength_nm = np.asarray(wavelength_nm, dtype=float)
    response = np.asarray(response, dtype=float)
    undefined = np.isclose(
        response, UNDEFINED_PASSBAND_VALUE, rtol=0.0, atol=1e-6
    )
    valid = (
        np.isfinite(wavelength_nm)
        & np.isfinite(response)
        & ~undefined
        & (response >= 0.0)
    )
    wavelength_nm = wavelength_nm[valid]
    response = response[valid]

    if wavelength_nm.size < 2:
        raise ValueError(f"The {name.upper()} passband has fewer than two valid points.")
    if not np.all(np.diff(wavelength_nm) > 0.0):
        raise ValueError(
            f"The {name.upper()} passband wavelengths must be strictly increasing."
        )
    if not np.any(response > 0.0):
        raise ValueError(f"The {name.upper()} passband response is identically zero.")
    return wavelength_nm, response


def read_passbands(path: Path) -> dict[str, tuple[np.ndarray, np.ndarray]]:
    """Read G/BP/RP wavelength grids and responses from a Gaia passband file."""
    with path.open("r", encoding="utf-8-sig") as stream:
        first_data_line = next(
            (line.strip() for line in stream if line.strip() and not line.startswith("#")),
            "",
        )

    if "," in first_data_line:
        data = np.genfromtxt(
            path,
            delimiter=",",
            names=True,
            dtype=float,
            encoding="utf-8-sig",
        )
        if data.dtype.names is None:
            raise ValueError("The CSV passband file has no named columns.")
        names = {name.casefold(): name for name in data.dtype.names}
        required = {"waveg", "g", "wavebp", "bp", "waverp", "rp"}
        missing = required.difference(names)
        if missing:
            raise ValueError(
                f"Missing DR4 passband CSV columns: {sorted(missing)}. "
                f"Available columns: {list(data.dtype.names)}"
            )
        raw = {
            "g": (data[names["waveg"]], data[names["g"]]),
            "bp": (data[names["wavebp"]], data[names["bp"]]),
            "rp": (data[names["waverp"]], data[names["rp"]]),
        }
    else:
        data = np.loadtxt(path, comments="#")
        if data.ndim != 2 or data.shape[1] < 7:
            raise ValueError(
                "The whitespace-delimited passband file must contain at least "
                "seven columns: wavelength, G response/error, BP response/error, "
                "and RP response/error."
            )
        raw = {
            "g": (data[:, 0], data[:, 1]),
            "bp": (data[:, 0], data[:, 3]),
            "rp": (data[:, 0], data[:, 5]),
        }

    return {
        name: validate_passband(name, wavelength, response)
        for name, (wavelength, response) in raw.items()
    }


def compute_band_integrals(
    passbands: dict[str, tuple[np.ndarray, np.ndarray]],
    temperature: np.ndarray,
) -> BandIntegrals:
    """Integrate black-body photon distributions over the three passbands."""
    integrated = {}
    for name, (wavelength_nm, response) in passbands.items():
        wavelength_m = wavelength_nm * 1e-9
        wavelength_2d = wavelength_m[:, None]
        temperature_2d = temperature[None, :]
        exponent = (
            PLANCK_CONSTANT
            * LIGHT_SPEED
            / (wavelength_2d * BOLTZMANN_CONSTANT * temperature_2d)
        )
        planck_energy = (
            2.0
            * PLANCK_CONSTANT
            * LIGHT_SPEED**2
            / (wavelength_2d**5 * np.expm1(exponent))
        )
        planck_photons = planck_energy * wavelength_2d / (
            PLANCK_CONSTANT * LIGHT_SPEED
        )
        integrated[name] = np.trapz(
            planck_photons * response[:, None],
            wavelength_m,
            axis=0,
        )

    return BandIntegrals(
        temperature=temperature,
        g=integrated["g"],
        bp=integrated["bp"],
        rp=integrated["rp"],
    )


def invert_ratio(
    observed_ratio: float,
    numerator: np.ndarray,
    denominator: np.ndarray,
    integrals: BandIntegrals,
    stellar_temperature: float,
) -> RatioSolution:
    """Invert one theoretical excess-flux ratio by monotonic interpolation."""
    candidate = integrals.temperature > stellar_temperature
    if np.count_nonzero(candidate) < 2:
        return RatioSolution(np.nan, "insufficient_temperature_grid")

    numerator_star = np.interp(
        stellar_temperature, integrals.temperature, numerator
    )
    denominator_star = np.interp(
        stellar_temperature, integrals.temperature, denominator
    )
    delta_numerator = numerator[candidate] - numerator_star
    delta_denominator = denominator[candidate] - denominator_star

    valid = (
        np.isfinite(delta_numerator)
        & np.isfinite(delta_denominator)
        & (delta_denominator != 0.0)
    )
    model_temperature = integrals.temperature[candidate][valid]
    model_ratio = delta_numerator[valid] / delta_denominator[valid]
    if model_ratio.size < 2 or not np.all(np.isfinite(model_ratio)):
        return RatioSolution(np.nan, "invalid_model_ratio")

    differences = np.diff(model_ratio)
    increasing = np.all(differences > 0.0)
    decreasing = np.all(differences < 0.0)
    if not (increasing or decreasing):
        raise ValueError("A theoretical flux-ratio curve is not strictly monotonic.")

    low_temperature_ratio = model_ratio[0]
    high_temperature_ratio = model_ratio[-1]
    if increasing:
        if observed_ratio < low_temperature_ratio:
            return RatioSolution(np.nan, "temperature_below_teff")
        if observed_ratio > high_temperature_ratio:
            return RatioSolution(np.nan, "temperature_above_grid")
    else:
        if observed_ratio > low_temperature_ratio:
            return RatioSolution(np.nan, "temperature_below_teff")
        if observed_ratio < high_temperature_ratio:
            return RatioSolution(np.nan, "temperature_above_grid")

    if decreasing:
        model_ratio = model_ratio[::-1]
        model_temperature = model_temperature[::-1]

    if observed_ratio < model_ratio[0] or observed_ratio > model_ratio[-1]:
        return RatioSolution(np.nan, "ratio_outside_model_range")

    return RatioSolution(
        float(np.interp(observed_ratio, model_ratio, model_temperature)),
        "ok",
    )


def blank_result(
    source_id: str,
    flare_index: int,
    flare_time: float,
    reference_model: float,
    teff: float,
    teff_lower: float,
    teff_upper: float,
    flux_g: float,
    flux_bp: float,
    flux_rp: float,
    passband_file: str,
) -> dict[str, object]:
    """Create an event-level result populated with input values and NaNs."""
    result: dict[str, object] = {name: np.nan for name in OUTPUT_COLUMNS}
    reference_model_name, reference_quality_flag = describe_reference_model(
        reference_model
    )
    result.update(
        {
            "source_id": source_id,
            "flare_index": flare_index,
            "flare_time": flare_time,
            "reference_model": reference_model,
            "reference_model_name": reference_model_name,
            "reference_quality_flag": reference_quality_flag,
            "teff_gspphot": teff,
            "teff_gspphot_lower": teff_lower,
            "teff_gspphot_upper": teff_upper,
            "absolute_flux_g": flux_g,
            "absolute_flux_bp": flux_bp,
            "absolute_flux_rp": flux_rp,
            "quality_flag": "not_processed",
            "passband_file": passband_file,
        }
    )
    return result


def analyse_event(
    result: dict[str, object],
    integrals: BandIntegrals,
    robust_relative_spread: float,
    tentative_relative_spread: float,
    selected_reference_models: set[int],
) -> dict[str, object]:
    """Calculate the three temperatures and assign an event quality flag."""
    reference_model = float(result["reference_model"])
    teff = float(result["teff_gspphot"])
    flux_g = float(result["absolute_flux_g"])
    flux_bp = float(result["absolute_flux_bp"])
    flux_rp = float(result["absolute_flux_rp"])

    if not np.isfinite(reference_model):
        result["quality_flag"] = "invalid_reference_model"
        return result
    reference_model_int = int(reference_model)
    if reference_model_int not in (HARMONIC_REFERENCE_MODEL, MEAN_REFERENCE_MODEL):
        result["quality_flag"] = "unsupported_reference_model"
        return result
    if reference_model_int not in selected_reference_models:
        result["quality_flag"] = (
            "non_harmonic_reference_model"
            if selected_reference_models == {HARMONIC_REFERENCE_MODEL}
            else "reference_model_not_selected"
        )
        return result

    if not np.isfinite(teff) or teff <= 0.0:
        result["quality_flag"] = "missing_or_invalid_teff"
        return result

    if teff < integrals.temperature[0] or teff >= integrals.temperature[-1]:
        result["quality_flag"] = "stellar_temperature_outside_grid"
        return result

    fluxes = np.array([flux_g, flux_bp, flux_rp])
    if not np.all(np.isfinite(fluxes)) or np.any(fluxes <= 0.0):
        result["quality_flag"] = "missing_or_nonpositive_excess_flux"
        return result

    q_bp_rp = flux_bp / flux_rp
    q_g_rp = flux_g / flux_rp
    q_g_bp = flux_g / flux_bp
    result.update(
        {
            "q_bp_rp": q_bp_rp,
            "q_g_rp": q_g_rp,
            "q_g_bp": q_g_bp,
        }
    )

    bp_rp = invert_ratio(q_bp_rp, integrals.bp, integrals.rp, integrals, teff)
    g_rp = invert_ratio(q_g_rp, integrals.g, integrals.rp, integrals, teff)
    g_bp = invert_ratio(q_g_bp, integrals.g, integrals.bp, integrals, teff)
    estimates = np.array([bp_rp.temperature, g_rp.temperature, g_bp.temperature])
    result.update(
        {
            "tflare_bp_rp": bp_rp.temperature,
            "status_bp_rp": bp_rp.status,
            "tflare_g_rp": g_rp.temperature,
            "status_g_rp": g_rp.status,
            "tflare_g_bp": g_bp.temperature,
            "status_g_bp": g_bp.status,
        }
    )

    if bp_rp.status != "ok":
        result["quality_flag"] = f"no_valid_temperature_{bp_rp.status}"
        return result

    all_three_valid = all(
        solution.status == "ok" for solution in (bp_rp, g_rp, g_bp)
    )
    if not all_three_valid:
        result["tflare"] = bp_rp.temperature
        result["temperature_rank"] = 3
        result["quality_flag"] = "bp_rp_only_incomplete_three_band"
        return result

    mean_temperature = float(np.mean(estimates))
    relative_spread = float((np.max(estimates) - np.min(estimates)) / mean_temperature)
    result["relative_spread"] = relative_spread
    if relative_spread <= robust_relative_spread:
        result["tflare"] = mean_temperature
        result["temperature_rank"] = 1
        result["quality_flag"] = "robust_three_band"
    elif relative_spread <= tentative_relative_spread:
        result["tflare"] = mean_temperature
        result["temperature_rank"] = 2
        result["quality_flag"] = "tentative_three_band"
    else:
        result["tflare"] = bp_rp.temperature
        result["temperature_rank"] = 3
        result["quality_flag"] = "bp_rp_only_inconsistent_three_band"
    return result


def process_catalogue(
    input_path: Path,
    integrals: BandIntegrals,
    robust_relative_spread: float,
    tentative_relative_spread: float,
    passband_file: str,
    selected_reference_models: set[int],
) -> list[dict[str, object]]:
    """Expand source-level arrays and calculate event-level temperatures."""
    table = Table.read(input_path)
    missing = REQUIRED_COLUMNS.difference(table.colnames)
    if missing:
        raise KeyError(f"Missing input columns: {sorted(missing)}")

    results: list[dict[str, object]] = []
    array_columns = [
        "flares_time",
        "absolute_flux_g",
        "absolute_flux_bp",
        "absolute_flux_rp",
        "reference_model",
    ]

    for row in table:
        source_id = str(int(row["source_id"]))
        arrays = {name: as_float_array(row[name]) for name in array_columns}
        lengths = {name: len(value) for name, value in arrays.items()}
        if len(set(lengths.values())) != 1:
            raise ValueError(
                f"Source {source_id} has arrays with different lengths: {lengths}"
            )

        teff = scalar_float(row["teff_gspphot"])
        teff_lower = scalar_float(row["teff_gspphot_lower"])
        teff_upper = scalar_float(row["teff_gspphot_upper"])

        for index in range(lengths["flares_time"]):
            result = blank_result(
                source_id=source_id,
                flare_index=index,
                flare_time=float(arrays["flares_time"][index]),
                reference_model=float(arrays["reference_model"][index]),
                teff=teff,
                teff_lower=teff_lower,
                teff_upper=teff_upper,
                flux_g=float(arrays["absolute_flux_g"][index]),
                flux_bp=float(arrays["absolute_flux_bp"][index]),
                flux_rp=float(arrays["absolute_flux_rp"][index]),
                passband_file=passband_file,
            )
            results.append(
                analyse_event(
                    result,
                    integrals,
                    robust_relative_spread,
                    tentative_relative_spread,
                    selected_reference_models,
                )
            )

    return results


def write_csv(path: Path, rows: list[dict[str, object]]) -> None:
    """Write event-level results to CSV without converting source IDs to float."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=OUTPUT_COLUMNS)
        writer.writeheader()
        writer.writerows(rows)


def print_summary(rows: list[dict[str, object]], output_path: Path) -> None:
    counts: dict[str, int] = {}
    reference_counts: dict[str, int] = {}
    for row in rows:
        flag = str(row["quality_flag"])
        counts[flag] = counts.get(flag, 0) + 1
        reference_flag = str(row["reference_quality_flag"])
        reference_counts[reference_flag] = reference_counts.get(reference_flag, 0) + 1

    print(f"Flare events: {len(rows)}")
    print("Reference models:")
    for flag in sorted(reference_counts):
        print(f"  {flag}: {reference_counts[flag]}")
    print("Temperature results:")
    for flag in sorted(counts):
        print(f"  {flag}: {counts[flag]}")
    print(f"Output: {output_path}")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "input",
        type=Path,
        help="VOTable produced by query_flare_temperature_input.sql",
    )
    parser.add_argument(
        "--passbands",
        required=True,
        type=Path,
        help="Gaia DR4 CSV passband response table",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=Path("flare_temperatures.csv"),
        help="Output event-level CSV (default: flare_temperatures.csv)",
    )
    parser.add_argument(
        "--reference-model",
        choices=("harmonic", "mean", "all"),
        default="harmonic",
        help=(
            "Quiet-state reference models to process: harmonic (model 0), "
            "mean (model 1), or all (default: harmonic)"
        ),
    )
    parser.add_argument(
        "--temperature-min",
        type=float,
        default=2000.0,
        help="Minimum model-grid temperature in K (default: 2000)",
    )
    parser.add_argument(
        "--temperature-max",
        type=float,
        default=50000.0,
        help="Maximum model-grid temperature in K (default: 50000)",
    )
    parser.add_argument(
        "--temperature-step",
        type=float,
        default=10.0,
        help="Model-grid step in K (default: 10)",
    )
    parser.add_argument(
        "--max-relative-spread",
        type=float,
        default=0.20,
        help=(
            "Maximum (max(T)-min(T))/mean(T) for the three estimates "
            "(default: 0.20)"
        ),
    )
    parser.add_argument(
        "--tentative-relative-spread",
        type=float,
        default=0.40,
        help=(
            "Maximum spread assigned rank 2; larger spreads fall back to "
            "the rank-3 BP/RP temperature (default: 0.40)"
        ),
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    if args.temperature_min <= 0.0:
        raise ValueError("--temperature-min must be positive.")
    if args.temperature_max <= args.temperature_min:
        raise ValueError("--temperature-max must exceed --temperature-min.")
    if args.temperature_step <= 0.0:
        raise ValueError("--temperature-step must be positive.")
    if not 0.0 < args.max_relative_spread < 1.0:
        raise ValueError("--max-relative-spread must lie between 0 and 1.")
    if not args.max_relative_spread < args.tentative_relative_spread < 1.0:
        raise ValueError(
            "--tentative-relative-spread must exceed --max-relative-spread "
            "and be smaller than 1."
        )

    temperature = np.arange(
        args.temperature_min,
        args.temperature_max + 0.5 * args.temperature_step,
        args.temperature_step,
    )
    passbands = read_passbands(args.passbands)
    integrals = compute_band_integrals(passbands, temperature)
    selected_reference_models = {
        "harmonic": {HARMONIC_REFERENCE_MODEL},
        "mean": {MEAN_REFERENCE_MODEL},
        "all": {HARMONIC_REFERENCE_MODEL, MEAN_REFERENCE_MODEL},
    }[args.reference_model]
    rows = process_catalogue(
        input_path=args.input,
        integrals=integrals,
        robust_relative_spread=args.max_relative_spread,
        tentative_relative_spread=args.tentative_relative_spread,
        passband_file=args.passbands.name,
        selected_reference_models=selected_reference_models,
    )
    write_csv(args.output, rows)
    print_summary(rows, args.output)


if __name__ == "__main__":
    main()
