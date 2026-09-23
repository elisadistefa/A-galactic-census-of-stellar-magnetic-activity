#!/usr/bin/env python3
"""Visualise a Gaia long-term cycle period and one rotation segment.

The upper panel shows the complete Gaia G-band epoch photometry and highlights
one user-selected rotation segment. No sinusoidal curve is drawn for the
long-term cycle because the coefficients of the cycle fit are not provided in
the catalogue. Instead, the catalogue cycle period is reported directly on the
panel.

The lower panel shows the selected segment folded with its catalogue rotation
period and, when available, overlays the sinusoidal model stored for that
segment in ``gaiadr4.vari_rotational_modulation``.

Repository example
------------------
Expected layout::

    scripts/
        plot_cycle_rotation_segment_catalogue.py

    examples/
        source_960233363151631104/
            epoch_photometry.xml
            rotational_modulation.vot.gz

Example command::

    python scripts/plot_cycle_rotation_segment_catalogue.py \
        --epoch examples/source_960233363151631104/epoch_photometry.xml \
        --segments examples/source_960233363151631104/rotational_modulation.vot.gz \
        --segment-number 3 \
        --output examples/source_960233363151631104/cycle_rotation_segment.png

The file ``rotational_modulation.vot.gz`` can be obtained from the Gaia Archive
with an ADQL query such as::

    SELECT *
    FROM gaiadr4.vari_rotational_modulation
    WHERE source_id = 960233363151631104

Notes
-----
The value of ``cycle_period`` shown in the upper panel is the catalogue value.
This script does not attempt to reconstruct the long-term cycle fit or derive
its amplitude from the public epoch photometry.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from astropy.table import Table


FIGSIZE = (10.0, 7.2)
HSPACE = 0.34
POINT_SIZE = 11
MODEL_LINEWIDTH = 1.35

# Optional manual axis ranges. Use None for automatic limits.
AX1_XLIM = None
AX1_YLIM = None
AX2_XLIM = (0.0, 1.0)
AX2_YLIM = None


def as_float_array(values) -> np.ndarray:
    """Convert an Astropy column or array-like object to floats."""
    return np.ma.asarray(values, dtype=float).filled(np.nan)


def scalar_from_array(value, index: int, name: str) -> float:
    """Extract one finite scalar from a variable-length VOTable array."""
    arr = np.ma.asarray(value, dtype=float).filled(np.nan).ravel()
    if index >= arr.size:
        raise IndexError(
            f"Column '{name}' contains {arr.size} elements; "
            f"segment index {index} is unavailable."
        )
    result = float(arr[index])
    if not np.isfinite(result):
        raise ValueError(
            f"Column '{name}' has no finite value for segment {index + 1}."
        )
    return result


def optional_scalar_from_array(value, index: int) -> float:
    """Extract an optional scalar, returning NaN if unavailable."""
    arr = np.ma.asarray(value, dtype=float).filled(np.nan).ravel()
    if index >= arr.size:
        return np.nan
    return float(arr[index])


def read_epoch_photometry(path: Path) -> tuple[str, np.ndarray, np.ndarray]:
    table = Table.read(path)
    required = {"source_id", "g_obs_time", "g_mag"}
    missing = required.difference(table.colnames)
    if missing:
        raise KeyError(f"Missing epoch-photometry columns: {sorted(missing)}")

    source_values = np.asarray(table["source_id"])
    source_id = str(int(source_values[0]))

    time = as_float_array(table["g_obs_time"])
    mag = as_float_array(table["g_mag"])
    valid = np.isfinite(time) & np.isfinite(mag)
    time = time[valid]
    mag = mag[valid]

    if time.size == 0:
        raise ValueError("No valid G-band observations were found.")

    order = np.argsort(time)
    return source_id, time[order], mag[order]


def read_catalogue_row(path: Path, source_id: str):
    table = Table.read(path)
    if len(table) == 0:
        raise ValueError("The rotation-modulation VOTable is empty.")

    lookup = {name.lower(): name for name in table.colnames}
    source_name = lookup.get("source_id") or lookup.get("sourceid")
    if source_name is None:
        raise KeyError("No source_id/sourceid column found in the catalogue table.")

    source_values = np.asarray(table[source_name]).astype(str)
    matches = np.flatnonzero(source_values == source_id)
    if matches.size == 0:
        raise ValueError(f"Source {source_id} is not present in '{path}'.")

    return table[int(matches[0])], lookup


def read_cycle_values(row, lookup: dict[str, str]) -> tuple[float, float, float]:
    if "cycle_period" not in lookup:
        raise KeyError("Column 'cycle_period' is not present in the catalogue table.")

    period = float(row[lookup["cycle_period"]])
    error = (
        float(row[lookup["cycle_period_error"]])
        if "cycle_period_error" in lookup
        else np.nan
    )
    fap = (
        float(row[lookup["cycle_period_fap"]])
        if "cycle_period_fap" in lookup
        else np.nan
    )

    if not np.isfinite(period) or period <= 0:
        raise ValueError("The source has no valid catalogue cycle_period.")

    return period, error, fap


def read_rotation_segment(
    row,
    lookup: dict[str, str],
    segment_index: int,
) -> dict[str, float]:
    required = {
        "segments_start_time",
        "segments_end_time",
        "segments_rotation_period",
    }
    missing = [name for name in required if name not in lookup]
    if missing:
        raise KeyError(f"Missing segment-table columns: {missing}")

    segment = {
        "start": scalar_from_array(
            row[lookup["segments_start_time"]], segment_index, "segments_start_time"
        ),
        "end": scalar_from_array(
            row[lookup["segments_end_time"]], segment_index, "segments_end_time"
        ),
        "period": scalar_from_array(
            row[lookup["segments_rotation_period"]],
            segment_index,
            "segments_rotation_period",
        ),
    }

    optional = {
        "period_error": "segments_rotation_period_error",
        "period_fap": "segments_rotation_period_fap",
        "reference_time": "segments_model_reference_time",
        "a0": "segments_g_a0_term",
        "cos": "segments_g_cos_term",
        "sin": "segments_g_sin_term",
    }

    for key, column in optional.items():
        if column in lookup:
            segment[key] = optional_scalar_from_array(row[lookup[column]], segment_index)
        else:
            segment[key] = np.nan

    return segment


def apply_manual_limits(ax, xlim, ylim) -> None:
    if xlim is not None:
        ax.set_xlim(*xlim)
    if ylim is not None:
        ax.set_ylim(*ylim)


def format_cycle_text(period: float, error: float, fap: float) -> str:
    text = fr"$P_{{\rm cyc}}={period:.1f}\ \rm d$"
    #if np.isfinite(error):
    #    text += fr" $\pm$ {error:.1f} d"
    #if np.isfinite(fap):
    #    text += f"\nFAP = {fap:.2g}"
    return text


def format_rotation_label(segment: dict[str, float]) -> str:
    text = fr"$P_{{\rm rot}}={segment['period']:.3f}\ \rm d$"
    #if np.isfinite(segment["period_error"]):
    #    text += fr" $\pm$ {segment['period_error']:.3f} d"
    return text


def build_figure(
    epoch_path: Path,
    segments_path: Path,
    segment_number: int,
    output_path: Path,
    show: bool,
) -> None:
    if segment_number < 1:
        raise ValueError("--segment-number must be at least 1.")
    segment_index = segment_number - 1

    source_id, time, mag = read_epoch_photometry(epoch_path)
    row, lookup = read_catalogue_row(segments_path, source_id)
    cycle_period, cycle_error, cycle_fap = read_cycle_values(row, lookup)
    segment = read_rotation_segment(row, lookup, segment_index)

    in_segment = (time >= segment["start"]) & (time <= segment["end"])
    segment_time = time[in_segment]
    segment_mag = mag[in_segment]
    if segment_time.size == 0:
        raise ValueError(
            f"No epoch-photometry points occur in segment {segment_number}: "
            f"[{segment['start']:.5f}, {segment['end']:.5f}] d."
        )

    # Use the stored model reference time when available. Otherwise use the
    # segment start as a harmless phase origin for displaying the folded data.
    reference_time = (
        segment["reference_time"]
        if np.isfinite(segment["reference_time"])
        else segment["start"]
    )

    phase = ((segment_time - reference_time) / segment["period"]) % 1.0
    phase_order = np.argsort(phase)
    phase = phase[phase_order]
    segment_mag = segment_mag[phase_order]

    fig, (ax1, ax2) = plt.subplots(
        2,
        1,
        figsize=FIGSIZE,
        sharex=False,
        gridspec_kw={"height_ratios": (1.0, 1.0)},
    )

    # Upper panel: complete time series, selected segment, catalogue cycle period.
    ax1.scatter(time, mag, s=POINT_SIZE, color="black", alpha=0.85, zorder=3)
    ax1.axvspan(
        segment["start"],
        segment["end"],
        facecolor="none",
        edgecolor="tab:blue",
        linewidth=1.5,
        zorder=4,
    )
    ax1.text(
        0.97,
        0.95,
        format_cycle_text(cycle_period, cycle_error, cycle_fap),
        transform=ax1.transAxes,
        ha="right",
        va="top",
        fontsize=10,
    )
    ax1.set_title(f"Gaia DR4 {source_id}", fontsize=11)
    ax1.set_ylabel(r"$G$ (mag)")
    ax1.set_xlabel(r"Time [BJD(TCB) $-$ 2455197.5] (d)")
    ax1.invert_yaxis()
    apply_manual_limits(ax1, AX1_XLIM, AX1_YLIM)

    # Lower panel: selected segment folded at the catalogue rotation period.
    ax2.scatter(phase, segment_mag, s=POINT_SIZE, color="black", alpha=0.85, zorder=3)

    model_available = all(
        np.isfinite(segment[key]) for key in ("a0", "cos", "sin", "reference_time")
    )
    if model_available:
        phase_grid = np.linspace(0.0, 1.0, 1000)
        rotation_model = (
            segment["a0"]
            + segment["cos"] * np.cos(2.0 * np.pi * phase_grid)
            + segment["sin"] * np.sin(2.0 * np.pi * phase_grid)
        )
        ax2.plot(
            phase_grid,
            rotation_model,
            color="red",
            linewidth=MODEL_LINEWIDTH,
            label=format_rotation_label(segment),
            zorder=2,
        )
        ax2.legend(loc="upper right", frameon=False, fontsize=10)
    else:
        ax2.text(
            0.97,
            0.95,
            format_rotation_label(segment),
            transform=ax2.transAxes,
            ha="right",
            va="top",
            fontsize=10,
        )

    ax2.set_title(
        f"Segment {segment_number}: "
        f"[{segment['start']:.2f}, {segment['end']:.2f}] d",
        fontsize=11,
    )
    ax2.set_xlabel("Phase")
    ax2.set_ylabel(r"$G$ (mag)")
    ax2.invert_yaxis()
    apply_manual_limits(ax2, AX2_XLIM, AX2_YLIM)

    for ax in (ax1, ax2):
        ax.tick_params(direction="in", top=True, right=True)

    fig.subplots_adjust(
        hspace=HSPACE,
        left=0.10,
        right=0.98,
        bottom=0.09,
        top=0.96,
    )

    fig.savefig(output_path, dpi=300, bbox_inches="tight")
    if show:
        plt.show()
    plt.close(fig)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--epoch",
        required=True,
        type=Path,
        help="Gaia epoch-photometry XML/VOTable",
    )
    parser.add_argument(
        "--segments",
        required=True,
        type=Path,
        help="gaiadr4.vari_rotational_modulation VOTable, optionally .gz",
    )
    parser.add_argument(
        "--segment-number",
        type=int,
        default=1,
        help="One-based segment number to display (default: 1)",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=Path("cycle_rotation_segment.png"),
        help="Output image",
    )
    parser.add_argument(
        "--show",
        action="store_true",
        help="Display the figure interactively",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    build_figure(
        epoch_path=args.epoch,
        segments_path=args.segments,
        segment_number=args.segment_number,
        output_path=args.output,
        show=args.show,
    )


if __name__ == "__main__":
    main()
