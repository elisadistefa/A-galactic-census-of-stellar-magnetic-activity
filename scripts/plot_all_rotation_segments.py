#!/usr/bin/env python3
"""Plot all Gaia rotation segments with a measured period, phase-folded.

The script reads:
  1. Gaia epoch photometry downloaded from the Gaia Archive;
  2. the result of a query to ``gaiadr4.vari_rotational_modulation`` for the
     same source.

For every segment with a finite, positive value of ``segments_rotation_period``,
the G-band observations falling inside that segment are folded with the stored
rotation period. The stored sinusoidal model is overplotted when the required
fit coefficients are available.

Repository example
------------------
The repository example is organised as::

    scripts/plot_all_rotation_segments.py
    examples/source_960233363151631104/epoch_photometry.xml
    examples/source_960233363151631104/rotational_modulation.vot.gz
    examples/source_960233363151631104/folded_rotation_segments.png

The PNG file committed to the repository is the reference output produced from
the two example Gaia data files. It can be reproduced from the repository root
with::

    python scripts/plot_all_rotation_segments.py \
        --epoch examples/source_960233363151631104/epoch_photometry.xml \
        --segments examples/source_960233363151631104/rotational_modulation.vot.gz \
        --output examples/source_960233363151631104/folded_rotation_segments.png

The epoch-photometry file is downloaded from the Gaia Archive for Gaia DR4
source_id 960233363151631104. The rotation-modulation example file is the result
of the following Gaia Archive ADQL query::

    SELECT *
    FROM gaiadr4.vari_rotational_modulation
    WHERE source_id = 960233363151631104

The example files are provided only to make the script immediately reproducible.
The script itself can be used with any source for which compatible Gaia epoch
photometry and rotational-modulation files are available.

Optionally, a maximum false-alarm probability can be required with ``--max-fap``.

Batch processing
----------------
To process multiple sources, place their Gaia epoch-photometry files in a single directory and provide a rotational-modulation VOTable containing the corresponding sources:


    python plot_all_rotation_segments.py \
        --epoch-dir epoch_photometry \
        --segments rotational_modulation.vot.gz \
        --output-dir keplergood_plots

Existing figures are skipped by default, so an interrupted run can be resumed.
Use ``--overwrite`` to recreate them. The default input pattern is ``*.xml``;
it can be changed with ``--pattern``.
"""

from __future__ import annotations

import argparse
import math
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from astropy.table import Table


FIG_WIDTH = 10.0
PANEL_HEIGHT = 3.0
POINT_SIZE = 14
MODEL_LINEWIDTH = 1.35
NCOLS = 2


def to_float_array(value) -> np.ndarray:
    """Convert a scalar/array Astropy value, including masked values, to float."""
    return np.ma.asarray(value, dtype=float).filled(np.nan).ravel()


def read_epoch_photometry(path: Path) -> tuple[str, np.ndarray, np.ndarray]:
    table = Table.read(path)
    required = {"source_id", "g_obs_time", "g_mag"}
    missing = required.difference(table.colnames)
    if missing:
        raise KeyError(f"Missing epoch-photometry columns: {sorted(missing)}")

    source_id = str(int(np.asarray(table["source_id"])[0]))
    time = np.asarray(table["g_obs_time"], dtype=float)
    mag = np.asarray(table["g_mag"], dtype=float)

    valid = np.isfinite(time) & np.isfinite(mag)
    time = time[valid]
    mag = mag[valid]

    if time.size == 0:
        raise ValueError("No valid G-band observations were found.")

    order = np.argsort(time)
    return source_id, time[order], mag[order]


def read_rotation_segments(
    source: Path | Table,
    source_id: str,
    source_index: dict[str, int] | None = None,
) -> list[dict[str, float]]:
    """Read the segment arrays for one source from a path or cached table."""
    table = Table.read(source) if isinstance(source, (str, Path)) else source
    if len(table) == 0:
        raise ValueError("The rotation-modulation VOTable is empty.")

    lookup = {name.lower(): name for name in table.colnames}
    source_name = lookup.get("source_id", lookup.get("sourceid"))
    if source_name is None:
        raise KeyError("No source_id/sourceid column found in the segment table.")

    required = {
        "segments_start_time",
        "segments_end_time",
        "segments_rotation_period",
    }
    missing = [name for name in required if name not in lookup]
    if missing:
        raise KeyError(
            f"Missing segment-table columns: {missing}. "
            f"Available columns are: {table.colnames}"
        )

    if source_index is None:
        matches = np.flatnonzero(np.asarray(table[source_name]).astype(str) == source_id)
        if matches.size == 0:
            raise ValueError(f"Source {source_id} is not present in the segment table.")
        if matches.size > 1:
            raise ValueError(
                f"Multiple rows were found for source {source_id} in the segment table."
            )
        row_number = int(matches[0])
    else:
        if source_id not in source_index:
            raise ValueError(f"Source {source_id} is not present in the segment table.")
        row_number = source_index[source_id]

    row = table[row_number]

    start = to_float_array(row[lookup["segments_start_time"]])
    end = to_float_array(row[lookup["segments_end_time"]])
    period = to_float_array(row[lookup["segments_rotation_period"]])

    n = min(len(start), len(end), len(period))

    def optional_array(name: str) -> np.ndarray:
        if name not in lookup:
            return np.full(n, np.nan)
        arr = to_float_array(row[lookup[name]])
        out = np.full(n, np.nan)
        out[: min(n, len(arr))] = arr[:n]
        return out

    period_error = optional_array("segments_rotation_period_error")
    fap = optional_array("segments_rotation_period_fap")
    reference_time = optional_array("segments_model_reference_time")
    a0 = optional_array("segments_g_a0_term")
    cos_term = optional_array("segments_g_cos_term")
    sin_term = optional_array("segments_g_sin_term")

    segments = []
    for i in range(n):
        segments.append(
            {
                "number": i + 1,
                "start": float(start[i]),
                "end": float(end[i]),
                "period": float(period[i]),
                "period_error": float(period_error[i]),
                "fap": float(fap[i]),
                "reference_time": float(reference_time[i]),
                "a0": float(a0[i]),
                "cos": float(cos_term[i]),
                "sin": float(sin_term[i]),
            }
        )

    return segments


def segment_has_period(segment: dict[str, float], max_fap: float | None) -> bool:
    """Return True when a segment contains a usable stored rotation period."""
    if not np.isfinite(segment["start"]) or not np.isfinite(segment["end"]):
        return False
    if not np.isfinite(segment["period"]) or segment["period"] <= 0:
        return False

    if max_fap is not None:
        if not np.isfinite(segment["fap"]):
            return False
        if segment["fap"] > max_fap:
            return False

    return True


def model_available(segment: dict[str, float]) -> bool:
    return all(
        np.isfinite(segment[name])
        for name in ("reference_time", "a0", "cos", "sin")
    )


def fold_segment(
    time: np.ndarray,
    mag: np.ndarray,
    segment: dict[str, float],
) -> tuple[np.ndarray, np.ndarray]:
    in_segment = (time >= segment["start"]) & (time <= segment["end"])
    seg_time = time[in_segment]
    seg_mag = mag[in_segment]

    if seg_time.size == 0:
        return np.array([]), np.array([])

    if np.isfinite(segment["reference_time"]):
        t0 = segment["reference_time"]
    else:
        t0 = segment["start"]

    phase = ((seg_time - t0) / segment["period"]) % 1.0
    order = np.argsort(phase)
    return phase[order], seg_mag[order]


def make_figure(
    epoch_path: Path,
    segments_source: Path | Table,
    output_path: Path,
    max_fap: float | None,
    ncols: int,
    show: bool,
    source_index: dict[str, int] | None = None,
) -> tuple[str, int]:
    source_id, time, mag = read_epoch_photometry(epoch_path)
    all_segments = read_rotation_segments(segments_source, source_id, source_index)

    selected = [s for s in all_segments if segment_has_period(s, max_fap)]
    if not selected:
        extra = "" if max_fap is None else f" with FAP <= {max_fap:g}"
        raise ValueError(f"No segments with a valid rotation period were found{extra}.")

    ncols = max(1, ncols)
    nrows = math.ceil(len(selected) / ncols)

    fig, axes = plt.subplots(
        nrows,
        ncols,
        figsize=(FIG_WIDTH, PANEL_HEIGHT * nrows),
        squeeze=False,
    )
    axes = axes.ravel()

    plotted = 0
    for ax, segment in zip(axes, selected):
        phase, seg_mag = fold_segment(time, mag, segment)

        if phase.size == 0:
            ax.set_visible(False)
            continue

        ax.scatter(phase, seg_mag, s=POINT_SIZE, color="black", alpha=0.85, zorder=3)

        if model_available(segment):
            phase_grid = np.linspace(0.0, 1.0, 1000)
            rotation_model = (
                segment["a0"]
                + segment["cos"] * np.cos(2.0 * np.pi * phase_grid)
                + segment["sin"] * np.sin(2.0 * np.pi * phase_grid)
            )
            ax.plot(
                phase_grid,
                rotation_model,
                color="red",
                linewidth=MODEL_LINEWIDTH,
                zorder=2,
            )

        period_text = fr"$P_{{\rm rot}}={segment['period']:.3f}\,\rm d$"

        title = f"Segment {segment['number']}   {period_text}"
        if np.isfinite(segment["fap"]):
            title += f"   FAP={segment['fap']:.2g}"

        ax.set_title(title, fontsize=10)
        ax.set_xlim(0.0, 1.0)
        ax.set_xlabel("Phase")
        ax.set_ylabel(r"$G$ (mag)")
        ax.invert_yaxis()
        ax.tick_params(direction="in", top=True, right=True)
        plotted += 1

    for ax in axes[len(selected):]:
        ax.set_visible(False)

    if plotted == 0:
        plt.close(fig)
        raise ValueError("Selected segments contain no matching epoch-photometry points.")

    fig.suptitle(f"Gaia DR4 {source_id}: phase-folded rotation segments", fontsize=12)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    fig.savefig(output_path, dpi=300, bbox_inches="tight")

    print(f"Source: {source_id}")
    print(f"Segments with a stored period: {len(selected)}")
    for segment in selected:
        msg = (
            f"  Segment {segment['number']:2d}: "
            f"[{segment['start']:.2f}, {segment['end']:.2f}] d, "
            f"P = {segment['period']:.5f} d"
        )
        if np.isfinite(segment["period_error"]):
            msg += f" +/- {segment['period_error']:.5f} d"
        if np.isfinite(segment["fap"]):
            msg += f", FAP = {segment['fap']:.3g}"
        print(msg)

    if show:
        plt.show()
    plt.close(fig)
    return source_id, plotted


def output_name(epoch_path: Path, source_id: str) -> str:
    """Build a stable output filename, independent of the input prefix."""
    return f"folded_rotation_segments_{source_id}.png"


def process_directory(
    epoch_dir: Path,
    segments_path: Path,
    output_dir: Path,
    pattern: str,
    max_fap: float | None,
    ncols: int,
    overwrite: bool,
) -> None:
    """Plot every compatible epoch-photometry file in a directory."""
    if not epoch_dir.is_dir():
        raise NotADirectoryError(f"Epoch-photometry directory not found: {epoch_dir}")

    epoch_files = sorted(path for path in epoch_dir.glob(pattern) if path.is_file())
    if not epoch_files:
        raise FileNotFoundError(
            f"No files matching '{pattern}' were found in '{epoch_dir}'."
        )

    # Reading the catalogue once is important when hundreds or thousands of
    # epoch-photometry files are processed.
    segments_table = Table.read(segments_path)
    lookup = {name.lower(): name for name in segments_table.colnames}
    source_name = lookup.get("source_id", lookup.get("sourceid"))
    if source_name is None:
        raise KeyError("No source_id/sourceid column found in the segment table.")
    source_ids = np.asarray(segments_table[source_name]).astype(str)
    if len(set(source_ids)) != len(source_ids):
        raise ValueError("The segment table contains duplicate source_id values.")
    source_index = {source_id: i for i, source_id in enumerate(source_ids)}
    output_dir.mkdir(parents=True, exist_ok=True)

    completed = 0
    skipped = 0
    failed: list[tuple[Path, str]] = []

    for index, epoch_path in enumerate(epoch_files, start=1):
        try:
            source_id, _, _ = read_epoch_photometry(epoch_path)
            output_path = output_dir / output_name(epoch_path, source_id)
            if output_path.exists() and not overwrite:
                print(f"[{index}/{len(epoch_files)}] SKIP {source_id}: output exists")
                skipped += 1
                continue

            print(f"[{index}/{len(epoch_files)}] Processing {source_id}")
            make_figure(
                epoch_path=epoch_path,
                segments_source=segments_table,
                output_path=output_path,
                max_fap=max_fap,
                ncols=ncols,
                show=False,
                source_index=source_index,
            )
            completed += 1
        except Exception as exc:
            failed.append((epoch_path, str(exc)))
            print(f"[{index}/{len(epoch_files)}] ERROR {epoch_path.name}: {exc}")

    print("\nBatch summary")
    print(f"  Input files: {len(epoch_files)}")
    print(f"  Figures created: {completed}")
    print(f"  Existing figures skipped: {skipped}")
    print(f"  Failed: {len(failed)}")
    if failed:
        print("\nFailed files:")
        for path, message in failed:
            print(f"  {path.name}: {message}")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    input_group = parser.add_mutually_exclusive_group(required=True)
    input_group.add_argument(
        "--epoch",
        type=Path,
        help="Gaia epoch-photometry XML/VOTable downloaded from the Gaia Archive",
    )
    input_group.add_argument(
        "--epoch-dir",
        type=Path,
        help="Directory containing epoch-photometry files to process in batch",
    )
    parser.add_argument(
        "--segments",
        required=True,
        type=Path,
        help="VOTable result of a gaiadr4.vari_rotational_modulation query, optionally .gz",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=Path("folded_rotation_segments.png"),
        help="Output figure in single-source mode",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path("folded_rotation_segments"),
        help="Output directory in batch mode (default: folded_rotation_segments)",
    )
    parser.add_argument(
        "--pattern",
        default="*.xml",
        help="Input filename pattern in batch mode (default: *.xml)",
    )
    parser.add_argument(
        "--max-fap",
        type=float,
        default=None,
        help=(
            "Optional maximum segments_rotation_period_fap. "
            "If omitted, every segment with a finite positive stored period is plotted."
        ),
    )
    parser.add_argument(
        "--ncols",
        type=int,
        default=NCOLS,
        help=f"Number of subplot columns (default: {NCOLS})",
    )
    parser.add_argument("--show", action="store_true", help="Display the figure interactively")
    parser.add_argument(
        "--overwrite",
        action="store_true",
        help="Overwrite figures that already exist in batch mode",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    if args.epoch_dir is not None:
        if args.show:
            raise ValueError("--show is available only in single-source mode.")
        process_directory(
            epoch_dir=args.epoch_dir,
            segments_path=args.segments,
            output_dir=args.output_dir,
            pattern=args.pattern,
            max_fap=args.max_fap,
            ncols=args.ncols,
            overwrite=args.overwrite,
        )
    else:
        make_figure(
            epoch_path=args.epoch,
            segments_source=args.segments,
            output_path=args.output,
            max_fap=args.max_fap,
            ncols=args.ncols,
            show=args.show,
        )


if __name__ == "__main__":
    main()
