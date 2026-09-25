# Query for Appendix B.3

This directory contains the ADQL query used for the analysis presented in
Appendix B.3 of the associated paper.

`query_rotmod_eclipsing_binary_overlap.sql` selects sources classified both as
rotation-modulation variables and eclipsing binaries in Gaia DR4 and retrieves
the duration of the primary eclipse. The overlap sources are subsequently
reclassified using `derived_primary_ecl_duration`, as described in the paper.

The query result can be downloaded from the Gaia Archive in CSV or VOTable
format. Large query results are not included in this repository.
