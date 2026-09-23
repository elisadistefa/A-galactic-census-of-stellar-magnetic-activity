-- Basic parameters from the Gaia DR4 rotational-modulation catalogue.
-- The CSV result of this query is intended as an input to the quality-sample
-- classification script.  The column pts is the rotation period retrieved
-- from the full time series.

SELECT
    source_id,
    best_rotation_period,
    best_rotation_period_fap,
    num_valid_segments,
    array_element(
        segments_rotation_period,
        array_length(segments_rotation_period, 1)
    ) AS pts,
    mean_fit_amplitude,
    min_fit_amplitude,
    max_fit_amplitude,
    max_activity_index_g,
    min_phase_coverage,
    max_phase_coverage,
    min_chi_square
FROM gaiadr4.vari_rotation_modulation
where best_rotation_period > 0
