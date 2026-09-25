-- Primary-eclipse durations for sources classified both as
-- rotation-modulation variables and eclipsing binaries in Gaia DR4.
-- These values are used for the reclassification analysis presented
-- in Appendix B.3 of the associated paper.

SELECT
    eb.source_id,
    eb.derived_primary_ecl_duration
FROM gaiadr4.vari_eclipsing_binary AS eb
INNER JOIN gaiadr4.vari_rotation_modulation AS rm
    ON eb.source_id = rm.source_id
