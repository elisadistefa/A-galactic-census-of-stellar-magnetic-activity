# Gaia Data Release 4: A Galactic census of stellar magnetic activity

This repository contains ADQL queries and Python scripts associated with the
paper *Gaia Data Release 4: A Galactic census of stellar magnetic activity*.

> [!NOTE]
> This repository is under active development. Additional queries, scripts,
> documentation, and the complete paper reference will be added.

## Current contents

### Queries

- `queries/query_rotational_modulation_basic.sql` retrieves the basic
  parameters used to define the rotation-modulation quality samples.
- `queries/query_rotational_modulation_spurious_signal.sql` retrieves the
  spurious-signal indicators used to clean the Bronze sample.
- `queries/query_correlation_parameters.sql` retrieves the segment-level Pearson
  correlation coefficients between the Gaia `G` magnitude and the
  `(G_BP - G_RP)` colour, together with their significance values.
- `queries/flare_temperature/query_flare_temperature_input.sql` retrieves the
  flare excess fluxes and GSP-Phot effective temperatures required by
  `compute_flare_temperatures.py`.
- `queries/flare_energy/query_flare_energy_input.sql` retrieves the aligned
  flare times, `G`-band excess fluxes, quiet-state reference models, and
  GSP-Phot distances required by `compute_flare_energy_lower_limits.py`.
- `queries/appendix_b2/` contains the queries used for the
  binary-contamination analysis presented in Appendix B.2.
- `queries/appendix_b3/` contains the query used to retrieve the overlap
  between rotation-modulation variables and eclipsing binaries for the
  reclassification analysis presented in Appendix B.3.

### Scripts

- `scripts/classify_quality_samples.py` separates a matched input catalogue
  into the Gold, Silver, Bronze, and cleaned-Bronze samples described in the
  paper.
- `scripts/compute_correlation_parameters.py` computes global colour--magnitude
  correlation indicators from the arrays returned by the Gaia Archive.
- `scripts/compute_flare_temperatures.py` estimates flare black-body
  temperatures from the `G`-, `BP`-, and `RP`-band excess fluxes in
  `gaiadr4.vari_flaring_star`, using the stellar effective temperature from
  `gaiadr4.ap_xp` and the Gaia DR4 passband response functions.
- `scripts/compute_flare_energy_lower_limits.py` estimates lower limits to the
  flare energy radiated during a Gaia `G`-band transit, using the `G`-band
  excess flux and the GSP-Phot distance.
- `scripts/plot_all_rotation_segments.py` plots the Gaia epoch-photometry
  segments with a measured rotation period, phase-folded according to the
  period stored for each segment. It can process either one source or a
  directory containing epoch-photometry files for multiple sources.
- `scripts/plot_cycle_rotation_segment_catalogue.py` produces a two-panel
  figure for a source with an activity-cycle solution. The first panel shows
  the complete Gaia `G`-band time series in which the cycle with period
  `P_cyc` was detected. The second panel shows a user-selected segment,
  phase-folded according to the rotation period measured in that segment.
- `scripts/plot_flare_segments.py` plots Gaia epoch-photometry segments
  containing detected flares and their quiet-state reference models.

### Examples

- `examples/flare_examples/` contains two reproducible flare-segment examples,
  one for each quiet-state reference model used by the flaring-star pipeline.
- `examples/source_960233363151631104/` contains Gaia epoch photometry, the
  corresponding rotational-modulation result, and the reference phase-folded
  figure produced by `plot_all_rotation_segments.py`.
- `examples/flare_temperature/` contains a small Gaia Archive query result and
  the corresponding event-level temperatures produced by
  `compute_flare_temperatures.py`.
- `examples/flare_energy/` contains a small Gaia Archive query result and the
  corresponding event-level lower-limit flare energies produced by
  `compute_flare_energy_lower_limits.py`.

### Passbands

- `data/passbands/ExtPhotSystemDR4_v3.5.csv` contains the Gaia DR4 `G`, `BP`,
  and `RP` response functions used for the flare-temperature calculation.

## Requirements

The scripts require Python 3 and the following packages:

```bash
python3 -m pip install numpy pandas astropy matplotlib
```

## Basic usage

To generate the quality samples:

```bash
python3 scripts/classify_quality_samples.py INPUT.csv --output-dir results
```

`INPUT.csv` must be obtained by matching, on `source_id`, the outputs of
`query_rotational_modulation_basic.sql` and
`query_rotational_modulation_spurious_signal.sql`. The output of the basic
query must be used as the primary table, retaining all its rows.

To compute the global correlation indicators:

```bash
python3 scripts/compute_correlation_parameters.py INPUT.vot.gz \
    --output correlation_parameters.csv \
    --p-threshold 0.05
```

### Flare-temperature calculation

The input VOTable for `compute_flare_temperatures.py` can be generated with
`queries/flare_temperature/query_flare_temperature_input.sql`. The query
retrieves the aligned arrays containing the flare times, three-band excess
fluxes, and quiet-state reference models, and joins them to the GSP-Phot
effective temperature and its confidence limits.

To run the example from the repository root:

```bash
python3 scripts/compute_flare_temperatures.py \
    examples/flare_temperature/flare_temperature_input.vot.gz \
    --passbands data/passbands/ExtPhotSystemDR4_v3.5.csv \
    --output examples/flare_temperature/expected_flare_temperatures.csv
```

By default, temperatures are evaluated only for flare events whose quiet state
was represented by the harmonic model (`reference_model = 0`). The quiet-state
reference models to be processed can be selected with `--reference-model`:

- `harmonic`: process only events with `reference_model = 0` (default);
- `mean`: process only events with `reference_model = 1`;
- `all`: process events with either reference model.

For example, to process both reference models:

```bash
python3 scripts/compute_flare_temperatures.py \
    examples/flare_temperature/flare_temperature_input.vot.gz \
    --passbands data/passbands/ExtPhotSystemDR4_v3.5.csv \
    --reference-model all \
    --output examples/flare_temperature/expected_flare_temperatures.csv
```

The output columns `reference_model_name` and `reference_quality_flag`
identify the quiet-state reference adopted for each flare event. This
information is kept separate from the temperature ranking, allowing results
based on the harmonic and mean reference models to be analysed independently.

For each selected event, the script independently derives colour temperatures
from the `BP/RP`, `G/RP`, and `G/BP` excess-flux ratios. The final temperature
is assigned according to the following ranking:

- rank 1: all three estimates are valid and their relative spread is at most
  20%; `tflare` is their mean;
- rank 2: all three estimates are valid and their relative spread is between
  20% and 40%; `tflare` is their mean;
- rank 3: the `BP/RP` estimate is valid, but the three-band estimates are
  incomplete or have a relative spread greater than 40%; `tflare` is the
  `BP/RP` colour temperature.

No rank or final temperature is assigned when the `BP/RP` ratio has no
physically valid solution within the adopted temperature grid. In particular,
`bp_rp_temperature_below_teff` indicates that the `BP/RP` ratio would imply a
flare temperature below the stellar effective temperature, whereas
`bp_rp_temperature_above_grid` indicates a solution above the upper limit of
the adopted temperature grid.

The individual temperature estimates, their statuses, the relative spread,
and the quality flag are retained in the output for diagnostic purposes. The
two spread thresholds can be changed with `--max-relative-spread` and
`--tentative-relative-spread`.

### Flare-energy lower limits

The input VOTable for `compute_flare_energy_lower_limits.py` can be generated
with `queries/flare_energy/query_flare_energy_input.sql`. The query retrieves
the aligned arrays containing the flare times, `G`-band excess fluxes, and
quiet-state reference models, and joins them to the GSP-Phot distance and its
confidence limits.

To run the example from the repository root:

```bash
python3.10 scripts/compute_flare_energy_lower_limits.py \
    examples/flare_energy/input-energy.vot \
    --output examples/flare_energy/expected_flare_energy_lower_limits.csv
```

Because the Gaia sampling does not resolve the temporal evolution of a flare,
the script estimates only the energy radiated during the effective integration
time of a single `G`-band transit:

```text
E_low = 4 pi D^2 t_int DeltaF_G.
```

Here, `D` is the GSP-Phot distance, `t_int = 40 s`, and `DeltaF_G` is the
`G`-band excess flux produced by the flare. The Gaia excess count rate is
converted to a mean spectral flux density using the DR4 calibration factor
`c_lambda,G = 1.45374e-21 W m-2 nm-1 per (electron s-1)`. An approximate
passband-integrated flux is then obtained by multiplying by the DR4 `G`-band
FWHM of `431.30 nm`.

GSP-Phot distances are read in metres, and the final energies are reported in
erg. The output contains one row per flare, including the nominal lower-limit
energy and the limits obtained from `distance_gspphot_lower` and
`distance_gspphot_upper`. These bounds account only for the reported distance
interval and do not include uncertainties in the flare excess flux or in the
quiet-state model.

The adopted calibration factor, passband FWHM, and integration time can be
changed with `--g-c-lambda`, `--g-fwhm`, and `--integration-time`, respectively.

### Rotation-segment visualisation

#### Retrieving the input files from the Gaia Archive

The inputs used by `plot_all_rotation_segments.py` are official Gaia Archive
products. For a single source with source identifier `SOURCE_ID`, run the
following query in the Gaia Archive:

```sql
SELECT *
FROM gaiadr4.vari_rotation_modulation
WHERE source_id = SOURCE_ID
```

After the query has completed:

1. Download the query-result table using the download icon next to the query
   summary and save it in VOTable format, for example as
   `rotational_modulation.vot.gz`.
2. Select **Search associated data in DataLink**.
3. From the available associated data, download the epoch-photometry product.
   This is the Gaia Archive XML/VOTable used as the `--epoch` input.

The same procedure can be used for multiple sources. Run one query that
returns the required rows from `gaiadr4.vari_rotation_modulation`, then
download the complete query result as a single VOTable. From the same result,
select **Search associated data in DataLink** and download the epoch-photometry
products as a ZIP archive. Extract the archive into one directory before
running the script in batch mode.

#### Single-source mode

To plot all segments with a measured period for a single source:

```bash
python3 scripts/plot_all_rotation_segments.py \
    --epoch epoch_photometry.xml \
    --segments rotational_modulation.vot.gz \
    --output folded_rotation_segments.png
```

The epoch-photometry file must contain the Gaia `source_id`, `g_obs_time`, and
`g_mag` columns. The rotational-modulation VOTable must contain the row for the
same source, including the segment boundaries and segment-level rotation
periods.

#### Batch mode

To process multiple sources, place their Gaia epoch-photometry files in one
directory and provide a rotational-modulation VOTable containing the
corresponding sources:

```bash
python3 scripts/plot_all_rotation_segments.py \
    --epoch-dir epoch_photometry/ \
    --segments rotational_modulation.vot.gz \
    --output-dir folded_rotation_segments/
```

The rotation-modulation table is read once and matched to each epoch-photometry
file by `source_id`. Existing output figures are skipped by default, allowing
an interrupted batch run to be resumed. Use `--overwrite` to recreate them.

An optional maximum false-alarm probability can be imposed in either mode with
`--max-fap`.

### Flare-segment visualisation

To reproduce the flare-segment figures, follow the instructions in
`examples/flare_examples/README.md`.

Complete command-line options are available with:

```bash
python3 scripts/classify_quality_samples.py --help
python3 scripts/compute_correlation_parameters.py --help
python3 scripts/compute_flare_temperatures.py --help
python3 scripts/compute_flare_energy_lower_limits.py --help
python3 scripts/plot_all_rotation_segments.py --help
python3 scripts/plot_cycle_rotation_segment_catalogue.py --help
python3 scripts/plot_flare_segments.py --help
```

## Data files

Large Gaia query results and generated catalogues are not distributed in this
repository. They can be reproduced using the supplied queries and scripts.

## Citation

If you use this material, please cite the associated paper. The complete
bibliographic reference will be added when available.
