-- DR4 version of quasars_sdss_xgaiaall.sql
-- NOTE: verify the DR4 table name (gaiadr4.gaia_source) and that the user
-- table (user_kstoreyf.sdss_dr16q_v4_slim) still exists / is re-uploaded.
-- Column names are assumed unchanged from DR3.
SELECT
gaia.ra, gaia.dec, gaia.source_id, sdss.ra AS ra_sdss, sdss.dec AS dec_sdss, sdss.objid, sdss.z AS z_sdss, sdss.thing_id,
sdss.u_mag_sdss, sdss.g_mag_sdss, sdss.r_mag_sdss, sdss.i_mag_sdss, sdss.z_mag_sdss,
sdss.u_mag_err_sdss, sdss.g_mag_err_sdss, sdss.r_mag_err_sdss, sdss.i_mag_err_sdss, sdss.z_mag_err_sdss,
gaia.phot_g_mean_mag, gaia.phot_bp_mean_mag, gaia.phot_rp_mean_mag, gaia.phot_bp_n_obs, gaia.phot_rp_n_obs
FROM user_kstoreyf.sdss_dr16q_v4_slim AS sdss
LEFT JOIN gaiadr4.gaia_source AS gaia
ON 1 = CONTAINS(
   POINT(sdss.ra, sdss.dec),
   CIRCLE(gaia.ra, gaia.dec, 0.00028))
WHERE sdss.zwarning=0
