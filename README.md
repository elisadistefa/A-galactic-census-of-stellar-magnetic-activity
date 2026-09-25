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
- `scripts/plot_flare_segments.py` plots Gaia epoch-photometry segments
  containing detected flares and their quiet-state reference models.

### Examples

- `examples/flare_examples/` contains two reproducible flare-segment examples,
  one for each quiet-state reference model used by the flaring-star pipeline.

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

To reproduce the flare-segment figures, follow the instructions in
`examples/flare_examples/README.md`.

Complete command-line options are available with:

```bash
python3 scripts/classify_quality_samples.py --help
python3 scripts/compute_correlation_parameters.py --help
python3 scripts/plot_flare_segments.py --help
```

## Data files

Large Gaia query results and generated catalogues are not distributed in this
repository. They can be reproduced using the supplied queries and scripts.

## Citation

If you use this material, please cite the associated paper. The complete
bibliographic reference will be added when available.
