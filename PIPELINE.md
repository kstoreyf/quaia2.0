# Quaia 2.0 pipeline

Re-run of the Quaia pipeline on Gaia DR4 quasar candidates. This documents the
steps, the data each step consumes/produces, and the scripts/functions that
implement them. Principle: reuse the orig-repo code (`gaia-quasars-lss`) as much
as possible, calling its functions from thin driver scripts rather than editing.

## Data locations

- Code (git repo): `/home/users/kstoreyf/quaia2.0/code/`
- Data (symlink to scratch): `/home/users/kstoreyf/quaia2.0/data` → `/scratch/users/kstoreyf/quaia2.0/data`
- Orig repo (DR3 reference): `/home/users/kstoreyf/gaia-quasars-lss/` (data on Oak)

## Naming conventions

All Quaia 2.0 data products carry the version tag `2.0.0` immediately after
the product name (no underscore), e.g. `quaia2.0.0_G20.5.fits`,
`selection_function2.0.0_NSIDE64_G20.5.fits`,
`y_pred_selection_function2.0.0_NSIDE64_G20.5.fits`,
`random2.0.0_G20.5_10x.fits`. Keep this pattern when adding any new data
product or rerunning the pipeline.

## Input data

| File | Contents |
|------|----------|
| `gaia_dr4_qso_candidates.fits` | raw `gaiadr4.qso_candidates` (5,370,820 rows) |
| `quaia_parent_dr4-result.fits` | `qso_candidates` JOIN `gaia_source` (4,997,731 rows) — the "parent" sample |
| `gaia_dr4_qso_xp.parquet` | BP/RP XP coefficients for candidates (built by `build_xp.py`) |
| `gaia_dr3_qso_candidates.fits.gz` | DR3 candidates, for comparisons |

## Cross-matches (inputs to the pipeline)

| Target | Script | Output | Status |
|--------|--------|--------|--------|
| unWISE | `code/make_unwise_crossmatch.py` | `gaia_candidates_xunwise_all.csv` (3,137,657) | ✅ done |
| DESI DR1 | `code/make_desi_crossmatch.py` | `gaia_dr4_qso_candidates_xdesi.fits` (562,910) | ✅ done |
| DESI DR1 (DR3 cands) | same | `gaia_dr3_qso_candidates_xdesi.fits` (434,301) | ✅ done |
| DESI DR1 (Quaia cat) | same | `quaia_G20.5_xdesi.fits` (303,781) | ✅ done |
| SDSS DR16Q → gaia_source (local) | `code/make_local_gaia_crossmatch.py` | `quasars_sdss_xgaiaall_dr4_local.fits` (436,051) | ✅ done |
| DESI QSO → gaia_source (local) | same | `desi_qso_xgaia_dr4_local.fits` (728,517) | ✅ done |

## Pipeline steps (order)

Implemented in `code/make_data_tables.py` (functions of the same name) and
driven by `code/run/run_nextsteps.py`.

1. **`gaia_candidates_plus_info()`** — parent + unWISE W1/W2 + dust extinction
   + `rand_ints`.
   - in: `quaia_parent_dr4-result.fits`, `gaia_candidates_xunwise_all.csv`
   - out: `gaia_candidates_plus.fits.gz`
   - deps: `utils.add_ebv`, `utils.add_extinction` (CSFD dustmap), `utils.add_randints_column`
   - ✅ done (4,997,731 rows)

2. **`gaia_candidates_superset()`** — G<20.6 cut + finite photometry/redshift/W1/W2
   + Gaia–WISE colors.
   - in: `gaia_candidates_plus.fits.gz`
   - out: `gaia_candidates_superset.fits`
   - deps: `utils.make_superset_cuts`, `utils.add_gaia_wise_colors` (adds `g_rp`, `bp_g`, `bp_rp`, `g_w1`, `w1_w2`)
   - ✅ done (1,902,964 rows)

3. **SDSS labeled tables + decontamination** — quasars, stars, and galaxies all
   cross-matched to DR4 via the local HEALPix-bucketed matcher
   (`code/make_local_gaia_crossmatch.py --which generic`); Magellanic clouds
   regenerated from the DR4 `gaia_candidates_plus`.
   - in: `*_xgaia_dr4_local.fits`, superset
   - out: `labeled_superset_dr4.fits` (292,813), `gaia_candidates_clean_dr4.fits`
   - ✅ done (99.3% purity, 99.4% completeness)
   - scripts: `code/make_labeled_table_dr4.py`, `code/run/run_decontamination_dr4.py`

4. **spec-photoz redshift** (`redshift_spz`) — kNN (K=27) redshift estimator.
   - script: `code/specphotoz.py`, `code/run/run_specphotoz_dr4.py`
   - in: `quasars_sdss_clean_dr4.fits` (250,147 SDSS quasars),
     `gaia_candidates_clean_dr4.fits`
   - out: `redshift_estimates/redshifts_spz_dr4_kNN_K27_std.fits` (1,574,949)
   - ✅ done (fraction recovered at dz<0.1: SPZ 93.8% vs QSOC 90.5%)

5. **Catalog** — final G<20.0 / G<20.5 catalogs with colors + `redshift_spz`.
   - script: `code/run/run_make_catalogs_dr4.py` (mirrors `make_catalogs.py`)
   - out: `quaia2.0.0_G20.0.fits` (791,303), `quaia2.0.0_G20.5.fits` (1,412,803)
   - ✅ done

6. **Selection function** — maps + systematics (dust/stars/unWISE coverage).
   - scripts: orig `selection_function_map.py`, `write_simple_selfunc.py`
   - ⛔ blocked on catalog

## Figures

- Plotting conventions: `docs/PLOTTING.md`
- Plots page: `docs/index.html` (sections per step)
- Cross-match sanity figures already live in the "DESI DR1 cross-match" section.
- Paper-style figures (sky density, color–color, G/redshift distributions,
  redshift-vs-SDSS, outlier fraction, selection-function maps) follow the orig
  `notebooks/2023-10-08_paper_figures.ipynb`.
- **Reference notebook copied into this repo** at
  `notebooks/2023-10-08_paper_figures.ipynb` (latest paper figures). TODO:
  port the exact plotting styles and reproduce each figure against DR4 data
  (decontamination `G_pm.png` + `color_color.png` first, once SDSS labels are
  in; then redshift-vs-SDSS, outlier fraction, selection-function maps). The
  decontamination styling is summarized in `docs/PLOTTING.md`.

## Current blockers

- **Selection function** (step 6) — needs the selection-function maps and
  systematics (dust/stars/unWISE coverage).
- **XP spectra** (`build_xp.py`) — building in the background; not on the critical
  path for catalog/figures, needed for XP-spectrum figures.
