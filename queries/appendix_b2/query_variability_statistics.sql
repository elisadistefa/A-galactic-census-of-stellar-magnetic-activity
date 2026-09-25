-- Variability statistics used to distinguish binary candidates from
-- single stars in Appendix B.2 of the associated paper.

SELECT
    source_id,
    abbe_mag_g_fov,
    stetson_mag_g_fov,
    skewness_mag_g_fov
FROM gaiadr4.vari_summary
WHERE in_vari_rotation_modulation = 'true'
