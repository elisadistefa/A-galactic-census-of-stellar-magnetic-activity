# A Galactic Census of Stellar Magnetic Activity

This repository contains ADQL queries and Python scripts associated with the paper *Gaia Data releas 4: A Galactic Census of Stellar Magnetic Activity*. The material
provided here is intended to facilitate the retrieval and processing of the
catalogue quantities used in the analysis.

> [!NOTE]
> This repository is under active development. Additional queries, processing
> scripts, documentation, and the complete paper reference will be added.

Large catalogue files and generated results are not distributed in this
repository. They can be reproduced from the Gaia Archive by following the
workflow below.

## Current repository structure

```text
queries/
    query_rotational_modulation_basic.sql
    query_rotational_modulation_spurious_signal.sql
    query_correlation_parameters.sql

scripts/
    classify_quality_samples.py
    compute_correlation_parameters.py
```

## Requirements

The scripts require Python 3 and the following packages:

```bash
python3 -m pip install numpy pandas astropy
```

`pandas` is used by the quality-sample classifier, while `astropy` is required
to read the VOTable produced by the correlation query.

## Gold, Silver, and Bronze quality samples

### 1. Run the ADQL queries

Run the following queries in the Gaia Archive:

- `queries/query_rotational_modulation_basic.sql`
- `queries/query_rotational_modulation_spurious_signal.sql`

Save both results in CSV format. The basic query selects sources with a valid
positive `best_rotation_period` and returns the quantities required for the
quality classification. The quantity `pts` is the rotation period measured
from the full time series.

### 2. Match the query results

Match the two CSV catalogues by an exact match on `source_id`. This can be done
with TOPCAT or an equivalent table-matching tool.

The output of `query_rotational_modulation_basic.sql` must be used as the
primary table, retaining all its rows. The matched catalogue must contain a
single column named `source_id` and, at minimum, the following columns:

```text
source_id
best_rotation_period
num_valid_segments
pts
phot_g_corr_ipd
```

### 3. Run the classifier

```bash
python3 scripts/classify_quality_samples.py \
    rotational_modulation_matched.csv \
    --output-dir results
```

The input is read in chunks, so the complete catalogue does not need to fit in
memory. The default chunk size is 500,000 rows and can be changed with
`--chunksize`.

The quality samples are defined as follows:

- **Bronze:** `num_valid_segments == 1` and
  `best_rotation_period == pts`;
- **Gold:** `num_valid_segments > 2`, or `num_valid_segments == 2` and
  `abs(best_rotation_period - pts) / best_rotation_period > 0.2`;
- **Silver:** all remaining sources;
- **Bronze cleaned:** the subset of the Bronze sample satisfying
  `abs(phot_g_corr_ipd) < 0.42`.

The script produces:

```text
classified_catalogue.csv
gold.csv
silver.csv
bronze.csv
bronze_cleaned.csv
```

Use `--overwrite` to replace existing output files. Complete command-line help
is available with:

```bash
python3 scripts/classify_quality_samples.py --help
```

## Global colour--magnitude correlation indicators

The Pearson correlation coefficients considered here describe the relation
between the Gaia `G` magnitude and the `(G_BP - G_RP)` colour.

### 1. Run the correlation query

Run:

```text
queries/query_correlation_parameters.sql
```

Save the result as a VOTable. Both uncompressed VOTables and gzip-compressed
files such as `correlation-result.vot.gz` are accepted by the script. The last
element of each correlation array refers to the full time series; all preceding
elements refer to the individual time-series segments.

### 2. Compute the global indicators

```bash
python3 scripts/compute_correlation_parameters.py \
    correlation-result.vot.gz \
    --output correlation_parameters.csv \
    --p-threshold 0.05
```

For each source, the script computes:

- the correlation coefficient and its significance for the full time series;
- the mean and median coefficient over all valid individual segments;
- the mean and median coefficient over the individual segments whose
  significance is below the selected threshold;
- the number and fraction of significant segments;
- the total number of individual segments and the number with valid
  coefficient--significance pairs.

The significance threshold is configurable. For example:

```bash
python3 scripts/compute_correlation_parameters.py \
    correlation-result.vot.gz \
    --output correlation_parameters_p01.csv \
    --p-threshold 0.01
```

Complete command-line help is available with:

```bash
python3 scripts/compute_correlation_parameters.py --help
```

## Data files

Gaia query results and generated catalogues can be very large and should be
kept outside the Git repository. The supplied `.gitignore` excludes CSV files
and the `results/` directory from version control.

## Citation

If you use these queries or scripts, please cite the associated paper. The
complete bibliographic reference will be added when available.
