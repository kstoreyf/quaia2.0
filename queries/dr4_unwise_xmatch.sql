-- DR4: cross-match quasar candidates to CatWISE2020 (the "unWISE" W1/W2
-- source actually used by QUaIA; the pipeline names the columns mag_w1_vg /
-- mag_w2_vg / unwise_objid but they come from CatWISE2020).
--
-- Produces the DR4 equivalent of gaia_candidates_xunwise_all.csv.
-- Column mapping (Vega, proper-motion-corrected profile magnitudes):
--   t1_source_id  = q.source_id
--   mag_w1_vg     = c.w1mpro_pm
--   mag_w2_vg     = c.w2mpro_pm
--   unwise_objid  = c.obj_id
--
-- Run via the Gaia archive TAP API (astroquery.gaia / raw TAP); no manual
-- upload and no full-catalog download: the JOIN runs server-side.
--
-- NOTE: gaiadr4.qso_candidates has no ra/dec, so we route coordinates through
-- gaiadr4.gaia_source. The CONTAINS radius (~2 arcsec) may return >1 match for
-- a few sources; deduplicate to the nearest in post-processing.
SELECT
  q.source_id AS t1_source_id,
  c.w1mpro_pm AS mag_w1_vg,
  c.w2mpro_pm AS mag_w2_vg,
  c.obj_id AS unwise_objid
FROM gaiadr4.qso_candidates AS q
JOIN gaiadr4.gaia_source AS g ON q.source_id = g.source_id
LEFT JOIN external.catwise2020 AS c
ON 1 = CONTAINS(
  POINT('ICRS', g.ra, g.dec),
  CIRCLE('ICRS', c.ra_icrs, c.de_icrs, 0.00056))
