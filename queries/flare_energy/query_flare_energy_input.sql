-- Input catalogue for scripts/compute_flare_energy_lower_limits.py.
--
-- The flare quantities are aligned arrays: element i of flares_time,
-- absolute_flux_g, and reference_model describes the same flare event.
-- Distances are GSP-Phot estimates in parsecs.

SELECT
    flare.source_id,
    flare.flares_time,
    flare.absolute_flux_g,
    flare.reference_model,
    ap.distance_gspphot,
    ap.distance_gspphot_lower,
    ap.distance_gspphot_upper
FROM gaiadr4.vari_flaring_star AS flare
JOIN gaiadr4.ap_xp AS ap
    USING (source_id);

