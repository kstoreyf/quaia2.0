# quaia2.0

Quasars with Gaia DR4 (and more). Re-run of the Quaia pipeline
(see `kstoreyf/gaia-quasars-lss`) on the Gaia DR4 quasar candidates.

## Input data

Raw inputs live in `data/` (symlink to `$SCRATCH/quaia2.0/data`).

| File | Contents | Notes |
|------|----------|-------|
| `gaia_dr4_qso_candidates.fits` | raw `gaiadr4.qso_candidates` (59 cols, 5,370,820 rows) | full QSO-candidate table; no `gaia_source` photometry/astrometry |
| `quaia_parent_dr4-result.fits` | `qso_candidates` JOIN `gaia_source` (23 cols, 4,997,731 rows) | the "parent" sample the pipeline runs on |
| `gaia_dr3_qso_candidates.fits.gz` | DR3 `qso_candidates` JOIN `gaia_source` (22 cols, 6,649,162 rows) | copied from `gaia-quasars-lss` for DR3/DR4 comparisons |
| `dr3_neighbourhood_candidates-result.fits` | DR4->DR3 `source_id` mapping (via `gaiadr4.dr3_neighbourhood`) restricted to DR4 candidates | produced by `code/extract_dr3_neighbourhood.py` |

### DR3 / DR4 cross-match (important)

Gaia `source_id` is **not** stable across data releases: identifiers can be
merged, split, or reassigned during DR4 processing. To match DR3 and DR4
sources you must use the `gaiadr4.dr3_neighbourhood` table
(`source_id` ↔ `dr3_source_id`, with a `probable_match` flag), not a raw
`source_id` intersection. See
`queries/dr3_neighbourhood.sql` (archive query) and
`code/extract_dr3_neighbourhood.py` (reads the local Oak mirror at
`/oak/stanford/projects/c4u/data/gaia/dr4/Cross_match/Dr3Neighbourhood`).
`code/compare_dr3_dr4_candidates.py` uses this mapping to compute the overlap.

### Provenance

Both tables originate from **Giulio** via the following Gaia DR4 archive query:

```sql
SELECT
  q.source_id,
  g.ra, g.dec, g.l, g.b,
  g.phot_g_mean_mag, g.phot_bp_mean_mag, g.phot_rp_mean_mag,
  g.phot_g_n_obs, g.phot_bp_n_obs, g.phot_rp_n_obs,
  q.redshift_qsoc, q.redshift_qsoc_lower, q.redshift_qsoc_upper,
  q.zscore_qsoc, q.flags_qsoc,
  g.pmra, g.pmra_error, g.pmdec, g.pmdec_error,
  g.parallax, g.parallax_error,
  g.pm
FROM gaiadr4.qso_candidates AS q
JOIN gaiadr4.gaia_source    AS g ON q.source_id = g.source_id
```

### Important caveat

The **parent** file (`quaia_parent_dr4-result.fits`) excludes some unreliable
sources: it is the *inner* JOIN of `qso_candidates` with `gaia_source`, so any
candidate whose `source_id` is not in `gaia_source` is dropped. This is
5,370,820 candidates -> 4,997,731 parent rows (~373k sources excluded). The
pipeline is run on the **parent** table.

### Column names

DR4 column names are unchanged from DR3 for everything the pipeline needs —
notably `redshift_qsoc` (and `redshift_qsoc_lower`/`_upper`, `zscore_qsoc`,
`flags_qsoc`) are identical, so no column-mapping shim is required for the core
pipeline. The parent table also already carries `pm` (the pipeline's
`make_data_tables.py` normally recomputes it from `pmra`/`pmdec`).
