#!/usr/bin/env python3
"""Plot Gaia time-series segments containing detected flares.

The script combines three Gaia products:

* epoch photometry downloaded through the Gaia Archive DataLink service;
* source-level results from ``vari_rotation_modulation``; and
* source-level results from ``vari_flaring_star``.

For every selected source, all flare events stored in the array columns of the
flaring-star table are processed. One figure is produced per flare. The quiet
reference level is chosen from ``reference_model``:

* 0: sinusoidal model fitted by the rotation-modulation pipeline;
* 1: mean G magnitude of the corresponding segment.

The flare is highlighted at the nearest Gaia G-band epoch-photometry point.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from astropy.table import Table


ROTATION_COLUMNS = {
    "source_id",
    "segments_rotation_period",
    "segments_g_cos_term",
    "segments_g_sin_term",
    "segments_g_a0_term",
    "segments_model_reference_time",
}

FLARE_COLUMNS = {
    "source_id",
    "num_flares",
    "flares_time",
    "reference_segment",
    "reference_model",
    "segments_start_time",
    "segments_end_time",
    "segments_quiet_g_mean",
}

EPOCH_COLUMNS = {"source_id", "g_obs_time", "g_mag"}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Plot Gaia G-band time-series segments containing flare events and "
            "their pipeline reference models."
        )
    )
    parser.add_argument(
        "--rotmod",
        required=True,
        type=Path,
        help="VOTable produced from vari_rotation_modulation",
    )
    parser.add_argument(
        "--flares",
        required=True,
        type=Path,
        help="VOTable produced from vari_flaring_star",
    )
    parser.add_argument(
        "--epoch-photometry",
        required=True,
        type=Path,
        nargs="+",
        help="One or more Gaia epoch-photometry XML/VOTable files",
    )
    parser.add_argument(
        "--source-id",
        type=int,
        nargs="+",
        help="Source IDs to plot (default: all sources in the flare VOTable)",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path("flare_segment_plots"),
        help="Output directory (default: flare_segment_plots)",
    )
    parser.add_argument(
        "--zoom",
        choices=("auto", "full"),
        default="auto",
        help=(
            "Plot an automatic window around each flare or the full reference "
            "segment (default: auto)"
        ),
    )
    parser.add_argument(
        "--zoom-periods",
        type=float,
        default=5.0,
        help=(
            "Width of the automatic window in rotation periods when "
            "reference_model=0 (default: 5)"
        ),
    )
    parser.add_argument(
        "--zoom-days",
        type=float,
        default=15.0,
        help=(
            "Width of the automatic window in days when reference_model=1 "
            "(default: 15)"
        ),
    )
    parser.add_argument(
        "--dpi",
        type=int,
        default=300,
        help="Output resolution in dots per inch (default: 300)",
    )
    parser.add_argument(
        "--overwrite",
        action="store_true",
        help="Overwrite figures that already exist",
    )
    return parser.parse_args()


def column_name(table: Table, requested: str) -> str:
    """Return a column name using a case-insensitive lookup."""
    matches = [name for name in table.colnames if name.lower() == requested.lower()]
    if not matches:
        raise KeyError(
            f"Column {requested!r} not found. Available columns: "
            + ", ".join(table.colnames)
        )
    return matches[0]


def check_columns(table: Table, required: set[str], label: str) -> None:
    available = {name.lower() for name in table.colnames}
    missing = sorted(required - available)
    if missing:
        raise ValueError(f"Missing columns in {label}: {', '.join(missing)}")


def float_array(value: object) -> np.ndarray:
    """Convert a scalar/array column value to a one-dimensional float array."""
    return np.ma.asarray(value, dtype=float).filled(np.nan).reshape(-1)


def int_array(value: object) -> np.ndarray:
    """Convert a scalar/array column value to a one-dimensional integer array."""
    array = np.ma.asarray(value).filled(-1).reshape(-1)
    return np.asarray(array, dtype=int)


def source_rows(table: Table) -> dict[int, object]:
    sid_column = column_name(table, "source_id")
    rows: dict[int, object] = {}
    for row in table:
        source_id = int(row[sid_column])
        if source_id in rows:
            raise ValueError(f"Duplicate source_id={source_id} in source-level table")
        rows[source_id] = row
    return rows


def read_epoch_files(paths: list[Path]) -> dict[int, tuple[np.ndarray, np.ndarray]]:
    """Read epoch files and combine G-band photometry by source_id."""
    collected: dict[int, list[tuple[np.ndarray, np.ndarray]]] = {}

    for path in paths:
        if not path.is_file():
            raise FileNotFoundError(f"Epoch-photometry file not found: {path}")

        table = Table.read(path)
        check_columns(table, EPOCH_COLUMNS, str(path))
        sid_column = column_name(table, "source_id")
        time_column = column_name(table, "g_obs_time")
        mag_column = column_name(table, "g_mag")

        source_ids = np.asarray(table[sid_column], dtype=np.int64)
        for source_id in np.unique(source_ids):
            selected = source_ids == source_id
            times = np.ma.asarray(table[time_column][selected], dtype=float).filled(np.nan)
            magnitudes = np.ma.asarray(table[mag_column][selected], dtype=float).filled(
                np.nan
            )
            finite = np.isfinite(times) & np.isfinite(magnitudes)
            collected.setdefault(int(source_id), []).append(
                (times[finite], magnitudes[finite])
            )

    combined: dict[int, tuple[np.ndarray, np.ndarray]] = {}
    for source_id, pieces in collected.items():
        times = np.concatenate([piece[0] for piece in pieces])
        magnitudes = np.concatenate([piece[1] for piece in pieces])
        order = np.argsort(times)
        combined[source_id] = (times[order], magnitudes[order])

    return combined


def array_value(row: object, table: Table, name: str, index: int) -> float:
    values = float_array(row[column_name(table, name)])
    if index < 0 or index >= len(values):
        raise IndexError(
            f"Index {index} outside {name} array (length {len(values)})"
        )
    return float(values[index])


def sinusoidal_model(
    times: np.ndarray,
    period: float,
    a0: float,
    cosine_term: float,
    sine_term: float,
    reference_time: float,
) -> np.ndarray:
    phase = 2.0 * np.pi * (times - reference_time) / period
    return a0 + cosine_term * np.cos(phase) + sine_term * np.sin(phase)


def event_window(
    event_time: float,
    requested_width: float,
    segment_start: float,
    segment_end: float,
) -> tuple[float, float]:
    """Return a flare-centred window contained within the segment.

    The requested width is reduced, rather than shifted, when the flare lies
    close to a segment boundary. This keeps the flare exactly at the centre
    without extrapolating the reference model outside the fitted segment.
    """
    half_width = min(
        0.5 * requested_width,
        event_time - segment_start,
        segment_end - event_time,
    )
    if half_width <= 0:
        raise ValueError("Cannot construct a centred window around this flare")
    return event_time - half_width, event_time + half_width


def output_path(output_dir: Path, source_id: int, flare_number: int) -> Path:
    return output_dir / f"flare_segment_{source_id}_flare{flare_number}.png"


def plot_flare(
    source_id: int,
    flare_index: int,
    flare_row: object,
    flare_table: Table,
    rotation_row: object,
    rotation_table: Table,
    epoch: tuple[np.ndarray, np.ndarray],
    output: Path,
    dpi: int,
    zoom: str,
    zoom_periods: float,
    zoom_days: float,
) -> None:
    flare_times = float_array(flare_row[column_name(flare_table, "flares_time")])
    reference_segments = int_array(
        flare_row[column_name(flare_table, "reference_segment")]
    )
    reference_models = int_array(
        flare_row[column_name(flare_table, "reference_model")]
    )

    if not (
        flare_index < len(flare_times)
        and flare_index < len(reference_segments)
        and flare_index < len(reference_models)
    ):
        raise IndexError(
            f"Inconsistent flare-array lengths for source_id={source_id}"
        )

    flare_time = float(flare_times[flare_index])
    segment_index = int(reference_segments[flare_index])
    reference_model = int(reference_models[flare_index])

    segment_start = array_value(
        flare_row, flare_table, "segments_start_time", segment_index
    )
    segment_end = array_value(
        flare_row, flare_table, "segments_end_time", segment_index
    )
    if not np.isfinite(segment_start) or not np.isfinite(segment_end):
        raise ValueError(
            f"Invalid segment limits for source_id={source_id}, "
            f"segment={segment_index}"
        )
    if segment_end <= segment_start:
        raise ValueError(
            f"Segment end is not after its start for source_id={source_id}, "
            f"segment={segment_index}"
        )
    if not segment_start <= flare_time <= segment_end:
        raise ValueError(
            f"Flare {flare_index + 1} of source_id={source_id} lies outside "
            f"reference segment {segment_index}"
        )

    all_times, all_magnitudes = epoch
    in_segment = (all_times >= segment_start) & (all_times <= segment_end)
    times = all_times[in_segment]
    magnitudes = all_magnitudes[in_segment]
    if len(times) == 0:
        raise ValueError(
            f"No G-band epoch photometry in segment {segment_index} for "
            f"source_id={source_id}"
        )

    nearest = int(np.argmin(np.abs(times - flare_time)))

    fig, axis = plt.subplots(figsize=(8.0, 4.6), constrained_layout=True)
    axis.scatter(
        times,
        magnitudes,
        s=28,
        color="black",
        label="Gaia G epoch photometry",
        zorder=3,
    )

    plot_start = segment_start
    plot_end = segment_end

    if reference_model == 0:
        period = array_value(
            rotation_row, rotation_table, "segments_rotation_period", segment_index
        )
        cosine_term = array_value(
            rotation_row, rotation_table, "segments_g_cos_term", segment_index
        )
        sine_term = array_value(
            rotation_row, rotation_table, "segments_g_sin_term", segment_index
        )
        a0 = array_value(
            rotation_row, rotation_table, "segments_g_a0_term", segment_index
        )
        model_reference_time = array_value(
            rotation_row,
            rotation_table,
            "segments_model_reference_time",
            segment_index,
        )
        parameters = np.array(
            [period, cosine_term, sine_term, a0, model_reference_time], dtype=float
        )
        if not np.all(np.isfinite(parameters)) or period <= 0:
            raise ValueError(
                f"Invalid sinusoidal-model parameters for source_id={source_id}, "
                f"segment={segment_index}"
            )

        if zoom == "auto":
            plot_start, plot_end = event_window(
                flare_time,
                zoom_periods * period,
                segment_start,
                segment_end,
            )

        model_times = np.linspace(plot_start, plot_end, 1200)
        model_magnitudes = sinusoidal_model(
            model_times,
            period,
            a0,
            cosine_term,
            sine_term,
            model_reference_time,
        )
        axis.plot(
            model_times,
            model_magnitudes,
            color="tab:blue",
            linewidth=1.6,
            label=rf"Sinusoidal reference model ($P={period:.3f}$ d)",
            zorder=2,
        )
    elif reference_model == 1:
        quiet_mean = array_value(
            flare_row, flare_table, "segments_quiet_g_mean", segment_index
        )
        if not np.isfinite(quiet_mean):
            raise ValueError(
                f"Invalid segment mean for source_id={source_id}, "
                f"segment={segment_index}"
            )
        axis.axhline(
            quiet_mean,
            color="tab:blue",
            linewidth=1.6,
            label="Segment mean reference model",
            zorder=2,
        )
        if zoom == "auto":
            plot_start, plot_end = event_window(
                flare_time,
                zoom_days,
                segment_start,
                segment_end,
            )
    else:
        raise ValueError(
            f"Unsupported reference_model={reference_model} for "
            f"source_id={source_id}, flare={flare_index + 1}"
        )

    axis.axvline(
        flare_time,
        color="0.45",
        linestyle="--",
        linewidth=1.0,
        label="Flare time",
        zorder=1,
    )
    axis.scatter(
        times[nearest],
        magnitudes[nearest],
        marker="*",
        s=180,
        color="orange",
        edgecolor="black",
        linewidth=0.7,
        label="Detected flare",
        zorder=5,
    )

    axis.set_xlim(plot_start, plot_end)
    axis.set_xlabel(r"Time [BJD(TCB) $-$ 2455197.5] (d)")
    axis.set_ylabel("Gaia G (mag)")
    axis.set_title(
        f"Gaia DR4 {source_id} — flare {flare_index + 1}, "
        f"segment {segment_index}"
    )
    axis.invert_yaxis()
    axis.legend(frameon=False, fontsize=9)

    fig.savefig(output, dpi=dpi)
    plt.close(fig)

    difference = times[nearest] - flare_time
    print(
        f"Saved {output} (source_id={source_id}, flare={flare_index + 1}, "
        f"segment={segment_index}, reference_model={reference_model}, "
        f"nearest epoch - flare time={difference:.3e} d)"
    )


def main() -> None:
    args = parse_args()

    for path in (args.rotmod, args.flares):
        if not path.is_file():
            raise SystemExit(f"Input file not found: {path}")
    if args.dpi <= 0:
        raise SystemExit("--dpi must be a positive integer")
    if args.zoom_periods <= 0:
        raise SystemExit("--zoom-periods must be positive")
    if args.zoom_days <= 0:
        raise SystemExit("--zoom-days must be positive")

    rotation_table = Table.read(args.rotmod)
    flare_table = Table.read(args.flares)
    check_columns(rotation_table, ROTATION_COLUMNS, str(args.rotmod))
    check_columns(flare_table, FLARE_COLUMNS, str(args.flares))

    rotation_rows = source_rows(rotation_table)
    flare_rows = source_rows(flare_table)
    epoch_by_source = read_epoch_files(args.epoch_photometry)

    if args.source_id:
        selected_sources = args.source_id
    else:
        selected_sources = sorted(flare_rows)

    args.output_dir.mkdir(parents=True, exist_ok=True)
    n_plots = 0

    for source_id in selected_sources:
        if source_id not in flare_rows:
            raise SystemExit(f"source_id={source_id} not found in flare VOTable")
        if source_id not in rotation_rows:
            raise SystemExit(
                f"source_id={source_id} not found in rotation-modulation VOTable"
            )
        if source_id not in epoch_by_source:
            raise SystemExit(
                f"No epoch-photometry data supplied for source_id={source_id}"
            )

        flare_row = flare_rows[source_id]
        num_flares = int(flare_row[column_name(flare_table, "num_flares")])
        flare_times = float_array(
            flare_row[column_name(flare_table, "flares_time")]
        )
        if num_flares != len(flare_times):
            raise SystemExit(
                f"num_flares={num_flares}, but flares_time contains "
                f"{len(flare_times)} values for source_id={source_id}"
            )

        for flare_index in range(num_flares):
            destination = output_path(
                args.output_dir, source_id, flare_index + 1
            )
            if destination.exists() and not args.overwrite:
                raise SystemExit(
                    f"Output already exists: {destination}\n"
                    "Use --overwrite to replace existing figures."
                )

            plot_flare(
                source_id=source_id,
                flare_index=flare_index,
                flare_row=flare_row,
                flare_table=flare_table,
                rotation_row=rotation_rows[source_id],
                rotation_table=rotation_table,
                epoch=epoch_by_source[source_id],
                output=destination,
                dpi=args.dpi,
                zoom=args.zoom,
                zoom_periods=args.zoom_periods,
                zoom_days=args.zoom_days,
            )
            n_plots += 1

    print(f"Completed: {n_plots} flare plot(s) created.")


if __name__ == "__main__":
    main()
