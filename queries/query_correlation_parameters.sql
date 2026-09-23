-- Segment-level Pearson correlation coefficients between the Gaia G magnitude
-- and the (G_BP - G_RP) colour, together with their significance values.
-- The last element of each array refers to the full time series.

SELECT
    source_id,
    segments_correlation_coefficient,
    segments_correlation_significance
FROM gaiadr4.vari_rotation_modulation
