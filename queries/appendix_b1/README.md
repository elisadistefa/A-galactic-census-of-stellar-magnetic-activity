# Queries for Appendix B.1

This directory contains the ADQL queries used to retrieve the parameters for
the binary-contamination analysis presented in Appendix B.1 of the associated
paper.

The three queries must be run separately in the Gaia Archive:

- `query_variability_statistics.sql` retrieves the Gaia G-band Abbe index,
  Stetson index, and skewness for sources classified as rotation-modulation
  variables;
- `query_ruwe.sql` retrieves the renormalised unit weight error (RUWE) for
  sources in the rotation-modulation catalogue;
- `query_chi_square.sql` retrieves the minimum chi-square value from the
  rotation-modulation analysis.

The query results can be saved in CSV format and matched by an exact match on
`source_id`, using TOPCAT or an equivalent table-matching tool.

Large query results are not included in this repository.
