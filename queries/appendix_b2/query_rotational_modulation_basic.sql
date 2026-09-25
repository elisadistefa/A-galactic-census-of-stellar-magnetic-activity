-- Basic parameters from the Gaia DR4 rotational-modulation catalogue.
-- The CSV result of this query is intended as an input to the quality-sample
-- classification script.

SELECT
    source_id,
    best_rotation_period,
    best_rotation_period_fap,
    mean_fit_amplitude,
    min_fit_amplitude,
    max_fit_amplitude,
    max_activity_index_g,
    min_phase_coverage,
    max_phase_coverage,
    min_chi_square
FROM gaiadr4.vari_rotational_modulation
