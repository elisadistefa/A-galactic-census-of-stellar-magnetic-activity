#!/usr/bin/env python3

"""Classify Gaia DR4 rotation-modulation sources by quality sample.

The input must be a CSV catalogue obtained by matching, on ``source_id``, the
outputs of ``query_rotational_modulation_basic.sql`` and
``query_rotational_modulation_spurious_signal.sql``. The output of the basic
query must be the primary table of the match, with all of its rows retained.

The script reads the input in chunks so that the full catalogue does not need
to fit in memory.
"""


from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd


REQUIRED_COLUMNS = {
    "source_id",
    "best_rotation_period",
    "num_valid_segments",
    "pts",
    "phot_g_corr_ipd",
}

OUTPUT_NAMES = {
    "all": "classified_catalogue.csv",
    "Gold": "gold.csv",
    "Silver": "silver.csv",
    "Bronze": "bronze.csv",
    "Bronze_cleaned": "bronze_cleaned.csv",
}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Split a matched Gaia DR4 rotation-modulation catalogue into "
            "Gold, Silver, Bronze, and cleaned-Bronze samples."
        )
    )
    parser.add_argument("input_csv", type=Path, help="Matched input CSV catalogue")
    parser.add_argument(
        "-o",
        "--output-dir",
        type=Path,
        default=Path("results"),
        help="Output directory (default: results)",
    )
    parser.add_argument(
        "--chunksize",
        type=int,
        default=500_000,
        help="Rows read at a time (default: 500000)",
    )
    parser.add_argument(
        "--overwrite",
        action="store_true",
        help="Overwrite existing output catalogues",
    )
    return parser.parse_args()


def append_csv(frame: pd.DataFrame, path: Path, write_header: bool) -> None:
    frame.to_csv(path, mode="w" if write_header else "a", header=write_header, index=False)


def main() -> None:
    args = parse_args()

    if args.chunksize <= 0:
        raise SystemExit("--chunksize must be a positive integer")
    if not args.input_csv.is_file():
        raise SystemExit(f"Input file not found: {args.input_csv}")

    args.output_dir.mkdir(parents=True, exist_ok=True)
    output_paths = {
        key: args.output_dir / filename for key, filename in OUTPUT_NAMES.items()
    }
    existing = [str(path) for path in output_paths.values() if path.exists()]
    if existing and not args.overwrite:
        joined = "\n  ".join(existing)
        raise SystemExit(
            "Output files already exist. Use --overwrite to replace them:\n  " + joined
        )

    counts = {"Gold": 0, "Silver": 0, "Bronze": 0, "Bronze_cleaned": 0}
    first_chunk = True

    reader = pd.read_csv(
        args.input_csv,
        chunksize=args.chunksize,
        dtype={"source_id": "string"},
        low_memory=False,
    )

    for chunk_number, chunk in enumerate(reader, start=1):
        missing = REQUIRED_COLUMNS.difference(chunk.columns)
        if missing:
            raise SystemExit(
                "Missing required input columns: " + ", ".join(sorted(missing))
            )

        for column in (
            "best_rotation_period",
            "num_valid_segments",
            "pts",
            "phot_g_corr_ipd",
        ):
            chunk[column] = pd.to_numeric(chunk[column], errors="coerce")

        essential = chunk[["best_rotation_period", "num_valid_segments", "pts"]]
        if essential.isna().any(axis=None):
            bad_rows = int(essential.isna().any(axis=1).sum())
            raise SystemExit(
                f"Chunk {chunk_number} contains {bad_rows} rows with missing or "
                "invalid best_rotation_period, num_valid_segments, or pts values."
            )

        best_period = chunk["best_rotation_period"]
        pts = chunk["pts"]
        n_valid = chunk["num_valid_segments"]
        relative_difference = (best_period - pts).abs() / best_period

        bronze = (n_valid == 1) & (best_period == pts)
        gold = (n_valid > 2) | ((n_valid == 2) & (relative_difference > 0.2))
        silver = ~(gold | bronze)
        bronze_cleaned = bronze & (chunk["phot_g_corr_ipd"].abs() < 0.42)

        chunk["quality_sample"] = np.select(
            [gold, bronze], ["Gold", "Bronze"], default="Silver"
        )

        append_csv(chunk, output_paths["all"], first_chunk)
        append_csv(chunk.loc[gold], output_paths["Gold"], first_chunk)
        append_csv(chunk.loc[silver], output_paths["Silver"], first_chunk)
        append_csv(chunk.loc[bronze], output_paths["Bronze"], first_chunk)
        append_csv(
            chunk.loc[bronze_cleaned], output_paths["Bronze_cleaned"], first_chunk
        )

        counts["Gold"] += int(gold.sum())
        counts["Silver"] += int(silver.sum())
        counts["Bronze"] += int(bronze.sum())
        counts["Bronze_cleaned"] += int(bronze_cleaned.sum())
        first_chunk = False

        print(f"Processed chunk {chunk_number}: {len(chunk):,} rows")

    total = counts["Gold"] + counts["Silver"] + counts["Bronze"]
    print("\nClassification completed")
    print(f"Total:           {total:,}")
    print(f"Gold:            {counts['Gold']:,}")
    print(f"Silver:          {counts['Silver']:,}")
    print(f"Bronze:          {counts['Bronze']:,}")
    print(f"Bronze cleaned:  {counts['Bronze_cleaned']:,}")


if __name__ == "__main__":
    main()
