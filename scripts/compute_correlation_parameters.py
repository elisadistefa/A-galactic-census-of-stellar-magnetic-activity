#!/usr/bin/env python3

"""Compute global indicators of the Pearson correlation between the Gaia G
magnitude and the (G_BP - G_RP) colour from Gaia DR4 arrays.

The input is the (optionally gzip-compressed) VOTable produced by
``query_correlation_parameters.sql``. In each correlation array, the last
element refers to the full time series, while all preceding elements refer to
the individual time-series segments.

For each source, the script derives three groups of indicators:

1. the Pearson correlation coefficient and its significance for the full time
   series;
2. the mean and median correlation coefficient over all valid individual
   segments; and
3. the mean and median correlation coefficient over only those individual
   segments whose significance is below the user-defined threshold.

The output also reports the number and fraction of significant segments, the
total number of individual segments, and the number having valid correlation
coefficients and significance values.
"""


from __future__ import annotations

import argparse
import csv
from pathlib import Path

import numpy as np


REQUIRED_COLUMNS = {
    "source_id",
    "segments_correlation_coefficient",
    "segments_correlation_significance",
}

OUTPUT_COLUMNS = [
    "source_id",
    "r0_ts",
    "p_ts",
    "median_r0_segments",
    "mean_r0_segments",
    "median_r0_significant_segments",
    "mean_r0_significant_segments",
    "frac_significant_r0_segments",
    "n_significant_r0_segments",
    "n_segments",
    "n_valid_r0p_segments",
]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Compute full-time-series and segment-level Pearson-correlation "
            "summary parameters from a Gaia Archive VOTable."
        )
    )
    parser.add_argument(
        "input_votable",
        type=Path,
        help="Input VOTable (.vot, .xml, or a gzip-compressed equivalent)",
    )
    parser.add_argument(
        "-o",
        "--output",
        type=Path,
        default=Path("correlation_parameters.csv"),
        help="Output CSV file (default: correlation_parameters.csv)",
    )
    parser.add_argument(
        "--p-threshold",
        type=float,
        default=0.05,
        help="Maximum p-value for a significant correlation (default: 0.05)",
    )
    parser.add_argument(
        "--progress-every",
        type=int,
        default=100_000,
        help="Print progress every N rows; use 0 to disable (default: 100000)",
    )
    parser.add_argument(
        "--overwrite",
        action="store_true",
        help="Overwrite the output file if it already exists",
    )
    return parser.parse_args()


def as_float_array(value: object) -> np.ndarray:
    """Return a flattened float array, replacing masked values with NaN."""
    return np.ma.asarray(value, dtype=float).filled(np.nan).reshape(-1)


def finite_median(values: np.ndarray) -> float:
    finite = values[np.isfinite(values)]
    return float(np.median(finite)) if finite.size else np.nan


def finite_mean(values: np.ndarray) -> float:
    finite = values[np.isfinite(values)]
    return float(np.mean(finite)) if finite.size else np.nan


def scalar(value: object) -> object:
    """Convert a NumPy scalar to a regular Python scalar for CSV output."""
    return value.item() if hasattr(value, "item") else value


def compute_row(
    source_id: object,
    coefficients: object,
    significances: object,
    p_threshold: float,
) -> tuple[dict[str, object], bool]:
    r0 = as_float_array(coefficients)
    p_value = as_float_array(significances)
    lengths_differ = len(r0) != len(p_value)

    # Use only paired entries if malformed input contains arrays of unequal size.
    n_total = min(len(r0), len(p_value))
    r0 = r0[:n_total]
    p_value = p_value[:n_total]

    if n_total == 0:
        return (
            {
                "source_id": scalar(source_id),
                "r0_ts": np.nan,
                "p_ts": np.nan,
                "median_r0_segments": np.nan,
                "mean_r0_segments": np.nan,
                "median_r0_significant_segments": np.nan,
                "mean_r0_significant_segments": np.nan,
                "frac_significant_r0_segments": np.nan,
                "n_significant_r0_segments": 0,
                "n_segments": 0,
                "n_valid_r0p_segments": 0,
            },
            lengths_differ,
        )

    # The last array element refers to the full time series.
    r0_ts = r0[-1]
    p_ts = p_value[-1]
    r0_segments = r0[:-1]
    p_segments = p_value[:-1]

    valid = np.isfinite(r0_segments) & np.isfinite(p_segments)
    significant = valid & (p_segments < p_threshold)
    significant_r0 = r0_segments[significant]

    n_valid = int(valid.sum())
    n_significant = int(significant.sum())
    fraction_significant = n_significant / n_valid if n_valid else np.nan

    return (
        {
            "source_id": scalar(source_id),
            "r0_ts": r0_ts,
            "p_ts": p_ts,
            "median_r0_segments": finite_median(r0_segments),
            "mean_r0_segments": finite_mean(r0_segments),
            "median_r0_significant_segments": finite_median(significant_r0),
            "mean_r0_significant_segments": finite_mean(significant_r0),
            "frac_significant_r0_segments": fraction_significant,
            "n_significant_r0_segments": n_significant,
            "n_segments": len(r0_segments),
            "n_valid_r0p_segments": n_valid,
        },
        lengths_differ,
    )


def main() -> None:
    args = parse_args()

    try:
        from astropy.table import Table
    except ImportError as error:
        raise SystemExit(
            "Astropy is required to read Gaia VOTables. Install it with:\n"
            "  python3 -m pip install astropy"
        ) from error

    if not args.input_votable.is_file():
        raise SystemExit(f"Input file not found: {args.input_votable}")
    if not 0.0 <= args.p_threshold <= 1.0:
        raise SystemExit("--p-threshold must be between 0 and 1")
    if args.progress_every < 0:
        raise SystemExit("--progress-every must be zero or a positive integer")
    if args.output.exists() and not args.overwrite:
        raise SystemExit(
            f"Output file already exists: {args.output}\n"
            "Use --overwrite to replace it."
        )

    print(f"Reading {args.input_votable} ...")
    table = Table.read(args.input_votable, format="votable")
    missing = REQUIRED_COLUMNS.difference(table.colnames)
    if missing:
        raise SystemExit(
            "Missing required input columns: " + ", ".join(sorted(missing))
        )

    args.output.parent.mkdir(parents=True, exist_ok=True)
    n_rows = len(table)
    n_length_mismatches = 0

    print(f"Rows: {n_rows:,}")
    print(f"Significance threshold: p < {args.p_threshold:g}")

    with args.output.open("w", newline="", encoding="utf-8") as output_handle:
        writer = csv.DictWriter(output_handle, fieldnames=OUTPUT_COLUMNS)
        writer.writeheader()

        for index, row in enumerate(table, start=1):
            output_row, lengths_differ = compute_row(
                source_id=row["source_id"],
                coefficients=row["segments_correlation_coefficient"],
                significances=row["segments_correlation_significance"],
                p_threshold=args.p_threshold,
            )
            writer.writerow(output_row)
            n_length_mismatches += int(lengths_differ)

            if args.progress_every and index % args.progress_every == 0:
                print(f"Processed {index:,}/{n_rows:,} rows")

    print(f"Done. Output written to {args.output}")
    if n_length_mismatches:
        print(
            "Warning: coefficient and significance arrays had different "
            f"lengths for {n_length_mismatches:,} sources; only paired "
            "elements were used."
        )


if __name__ == "__main__":
    main()
