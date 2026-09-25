# Flare-segment examples

This directory contains the input data used to demonstrate
`scripts/plot_flare_segments.py` for the two quiet-state reference models
adopted by the Gaia DR4 flaring-star pipeline:

- Gaia DR4 `63838886357191936`: sinusoidal reference model
  (`reference_model = 0`);
- Gaia DR4 `483994955438629248`: segment-mean reference model
  (`reference_model = 1`).

Each of these sources has one detected flare. The plotting script also supports
sources with multiple flares stored in the array columns of
`vari_flaring_star`.

## Source-level catalogue files

The file `flare_examples_flares-result.vot.gz` was obtained from the Gaia
Archive with:

```sql
SELECT *
FROM gaiadr4.vari_flaring_star
WHERE source_id IN (63838886357191936, 483994955438629248)
```

The file `flare_examples_rotmod-result.vot.gz` was obtained with:

```sql
SELECT *
FROM gaiadr4.vari_rotation_modulation
WHERE source_id IN (63838886357191936, 483994955438629248)
```

Both query results were downloaded as gzip-compressed VOTables.

## Epoch photometry

The epoch-photometry files are:

```text
EPOCH_PHOTOMETRY-Gaia DR4_RC3 63838886357191936.xml
EPOCH_PHOTOMETRY-Gaia DR4_RC3 483994955438629248.xml
```

They were downloaded through the Gaia Archive DataLink interface. After
running either of the queries above, use **Search associated data** (the
DataLink button to the right of the query-result download button), select the
epoch-photometry product for each source, and download it in XML/VOTable
format.

## Reproducing the figures

From the root directory of the repository, run:

```bash
python3 scripts/plot_flare_segments.py \
    --rotmod examples/flare_examples/flare_examples_rotmod-result.vot.gz \
    --flares examples/flare_examples/flare_examples_flares-result.vot.gz \
    --epoch-photometry \
        "examples/flare_examples/EPOCH_PHOTOMETRY-Gaia DR4_RC3 483994955438629248.xml" \
        "examples/flare_examples/EPOCH_PHOTOMETRY-Gaia DR4_RC3 63838886357191936.xml" \
    --output-dir examples/flare_examples/figures
```

Automatic zoom is enabled by default. Run
`python3 scripts/plot_flare_segments.py --help` for all available options.
