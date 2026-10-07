-- Retrieve the flare excess fluxes and stellar effective temperatures required
-- by scripts/compute_flare_temperatures.py.
--
-- The flares_time, absolute_flux_g, absolute_flux_bp, absolute_flux_rp, and
-- reference_model arrays are aligned element by element. The inner join retains
-- only sources with an available GSP-Phot effective temperature.



SELECT
    f.source_id,
    f.flares_time,
    f.absolute_flux_g,
    f.absolute_flux_bp,
    f.absolute_flux_rp,
    f.reference_model,
    ap.teff_gspphot,
    ap.teff_gspphot_lower,
    ap.teff_gspphot_upper
FROM gaiadr4.vari_flaring_star AS f
JOIN gaiadr4.ap_xp AS ap
    USING (source_id)
