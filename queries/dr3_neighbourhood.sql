-- Cross-match Gaia DR4 quasar candidates to Gaia DR3 quasar candidates.
--
-- Gaia source_id is NOT stable across data releases: identifiers can be
-- merged, split, or reassigned during DR4 processing. The authoritative
-- cross-match is the gaiadr4.dr3_neighbourhood table, which maps a DR4
-- source_id to the corresponding E/DR3 source_id(s) and provides a
-- `probable_match` flag.
--
-- See: https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_cross_match/ssec_dm_dr3_neighbourhood.html
--
-- This query returns every (DR4 candidate -> DR3 candidate) association.
-- Use it (e.g. dump to `dr3_neighbourhood_candidates-result.fits`) as input
-- to code/compare_dr3_dr4_candidates.py to compute the true overlap.

SELECT
  n.source_id       AS dr4_source_id,
  n.dr3_source_id   AS dr3_source_id,
  n.angular_distance,
  n.magnitude_difference,
  n.proper_motion_propagation,
  n.probable_match
FROM gaiadr4.dr3_neighbourhood AS n
JOIN gaiadr4.qso_candidates AS q4 ON q4.source_id = n.source_id
JOIN gaiadr3.qso_candidates AS q3 ON q3.source_id = n.dr3_source_id
