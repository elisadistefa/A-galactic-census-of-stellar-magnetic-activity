-- Spurious-signal indicators for sources in the Gaia DR4
-- rotational-modulation catalogue.

SELECT
    r.source_id,
    s.phot_g_corr_exf,
    s.phot_g_corr_ipd
FROM gaiadr4.vari_rotational_modulation AS r
INNER JOIN gaiadr4.spurious_signal AS s
    ON r.source_id = s.source_id
