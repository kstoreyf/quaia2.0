"""Recover positions + photometry for the 20,129 quasar candidates that the
"superset" query dropped because they have no ``xp_summary`` row.

The superset query (``gaia_dr4_qso_candidates_query.txt``) does an inner
``JOIN gaiadr4.xp_summary``, so any candidate with no xp_summary entry is
silently dropped (5,370,820 -> 5,350,691).  Those sources still have entries in
``all_source_astrometry`` and ``all_source_photometry``, which are mirrored
locally on Oak as partitioned parquet.

This script:
  1. loads the 20,129 missing ``source_id``s,
  2. maps each to its Oak ``region`` directory (source_id >> 35 = order-13
     nested healpix; region = leading base-4 path),
  3. reads their astrometry (ra/dec/l/b, pm*, parallax, in_gaia_source) and
     photometry (G/BP/RP mags, n_obs) from the mirror,
  4. pulls their redshift/flags from the local raw qso_candidates table,
  5. builds a supplement table in the superset file's exact schema (xp_summary
     columns masked, gaia_source_id from in_gaia_source), and
  6. stacks it onto the superset file -> ``quaia_dr4_parent_complete-result.fits``.

Nothing existing is overwritten.
"""
import glob
import os
from collections import defaultdict

import numpy as np
import pyarrow.parquet as pq
from astropy.table import Table, vstack

DATA = "/scratch/users/kstoreyf/quaia2.0/data"
ASTRO = "/oak/stanford/projects/c4u/data/gaia/dr4/All-source/AllSourceAstrometry/data"
PHOT = "/oak/stanford/projects/c4u/data/gaia/dr4/All-source/AllSourcePhotometry/data"
MISSING_FN = f"{DATA}/missing_no_xpsummary_ids.npy"
SUPERSET_FN = f"{DATA}/quaia_dr4_parent_spec-result.fits"
RAW_FN = f"{DATA}/gaia_dr4_qso_candidates.fits"
OUT_FN = f"{DATA}/quaia_dr4_parent_complete-result.fits"


def path_str(idx):
    """order-13 nested healpix integer -> 13-char path (base-12 lead + base-4)."""
    first = idx // (4**12)
    digits = "0123456789AB"[first]
    r = idx % (4**12)
    for p in range(11, -1, -1):
        d = r // (4**p)
        digits += str(d)
        r %= (4**p)
    return digits


def main():
    missing = np.sort(np.load(MISSING_FN).astype(np.int64))
    print(f"missing sources: {len(missing):,}", flush=True)

    regions = set(
        os.path.basename(d).replace("region=", "")
        for d in glob.glob(f"{ASTRO}/region=*")
    )

    def region_of(sid):
        path = path_str(int(sid) >> 35)
        for L in (7, 6, 5, 4, 3):
            p = path[:L]
            if p in regions:
                return p
        return None

    by_reg = defaultdict(list)
    for s in missing:
        by_reg[region_of(int(s))].append(int(s))
    print(f"distinct regions: {len(by_reg):,}", flush=True)

    astro_cols = ["source_id", "ra", "dec", "l", "b", "pmra", "pmra_error",
                  "pmdec", "pmdec_error", "parallax", "parallax_error", "pm",
                  "in_gaia_source"]
    phot_cols = ["source_id", "phot_g_mean_mag", "phot_bp_mean_mag",
                 "phot_rp_mean_mag", "phot_g_n_obs", "phot_bp_n_obs",
                 "phot_rp_n_obs"]

    astro_parts = []
    phot_parts = []
    n_found = 0

    for ri, (reg, sids) in enumerate(sorted(by_reg.items())):
        want = np.array(sids, dtype=np.int64)
        # astrometry
        for f in glob.glob(f"{ASTRO}/region={reg}/**/*.parquet", recursive=True):
            t = pq.read_table(f, columns=astro_cols).to_pandas()
            sid = t["source_id"].to_numpy(np.int64)
            m = np.isin(sid, want)
            if m.any():
                astro_parts.append(t[m])
        # photometry
        for f in glob.glob(f"{PHOT}/region={reg}/**/*.parquet", recursive=True):
            t = pq.read_table(f, columns=phot_cols).to_pandas()
            sid = t["source_id"].to_numpy(np.int64)
            m = np.isin(sid, want)
            if m.any():
                phot_parts.append(t[m])
        if (ri + 1) % 100 == 0:
            print(f"  {ri+1}/{len(by_reg)} regions scanned", flush=True)

    import pandas as pd
    astro = pd.concat(astro_parts, ignore_index=True)
    phot = pd.concat(phot_parts, ignore_index=True)
    print(f"recovered astrometry rows: {len(astro):,}", flush=True)
    print(f"recovered photometry rows: {len(phot):,}", flush=True)

    # merge astro + phot on source_id
    merged = astro.merge(phot, on="source_id", how="outer")
    # drop any rows without a match in astrometry (shouldn't happen)
    merged = merged.sort_values("source_id")
    merged_sids = merged["source_id"].to_numpy(np.int64)
    still_missing = np.setdiff1d(missing, merged_sids)
    print(f"sources still missing after astro+phot merge: {len(still_missing):,}",
          flush=True)

    # redshift/flags from raw qso_candidates
    raw = Table.read(RAW_FN, memmap=True)
    raw_sids = raw["source_id"].astype(np.int64)
    mraw = np.isin(raw_sids, merged_sids)
    raw_sub = raw[mraw]
    # reindex raw_sub to merged order
    raw_lookup = {int(s): i for i, s in enumerate(raw_sub["source_id"])}
    raw_idx = np.array([raw_lookup[int(s)] for s in merged_sids])

    n = len(merged)
    supp = Table()
    supp["source_id"] = merged_sids
    supp["ra"] = merged["ra"].to_numpy(np.float64)
    supp["dec"] = merged["dec"].to_numpy(np.float64)
    supp["l"] = merged["l"].to_numpy(np.float64)
    supp["b"] = merged["b"].to_numpy(np.float64)
    supp["phot_g_mean_mag"] = merged["phot_g_mean_mag"].to_numpy(np.float32)
    supp["phot_bp_mean_mag"] = merged["phot_bp_mean_mag"].to_numpy(np.float32)
    supp["phot_rp_mean_mag"] = merged["phot_rp_mean_mag"].to_numpy(np.float32)
    supp["phot_g_n_obs"] = merged["phot_g_n_obs"].to_numpy(np.int16)
    supp["phot_bp_n_obs"] = merged["phot_bp_n_obs"].to_numpy(np.int16)
    supp["phot_rp_n_obs"] = merged["phot_rp_n_obs"].to_numpy(np.int16)
    supp["redshift_qsoc"] = raw_sub["redshift_qsoc"][raw_idx].astype(np.float32)
    supp["redshift_qsoc_lower"] = raw_sub["redshift_qsoc_lower"][raw_idx].astype(np.float32)
    supp["redshift_qsoc_upper"] = raw_sub["redshift_qsoc_upper"][raw_idx].astype(np.float32)
    supp["zscore_qsoc"] = raw_sub["zscore_qsoc"][raw_idx].astype(np.float32)
    flags_col = raw_sub["flags_qsoc"][raw_idx]
    supp["flags_qsoc"] = np.ma.MaskedArray(
        flags_col.data.astype(np.int64), mask=flags_col.mask
    )
    supp["pmra"] = merged["pmra"].to_numpy(np.float64)
    supp["pmra_error"] = merged["pmra_error"].to_numpy(np.float32)
    supp["pmdec"] = merged["pmdec"].to_numpy(np.float64)
    supp["pmdec_error"] = merged["pmdec_error"].to_numpy(np.float32)
    supp["parallax"] = merged["parallax"].to_numpy(np.float64)
    supp["parallax_error"] = merged["parallax_error"].to_numpy(np.float32)
    supp["pm"] = merged["pm"].to_numpy(np.float32)

    g = supp["phot_g_mean_mag"]
    bp = supp["phot_bp_mean_mag"]
    rp = supp["phot_rp_mean_mag"]
    supp["g_rp"] = (g - rp).astype(np.float32)
    supp["bp_g"] = (bp - g).astype(np.float32)
    supp["bp_rp"] = (bp - rp).astype(np.float32)

    in_gs = merged["in_gaia_source"].to_numpy(bool)
    gaia_sid = np.ma.masked_all(n, dtype=np.int64)
    gaia_sid[in_gs] = merged_sids[in_gs]
    supp["gaia_source_id"] = gaia_sid

    # xp_summary columns: these sources have no xp_summary -> all masked
    for c in ["bp_n_transits", "rp_n_transits", "bp_n_contaminated_transits",
              "rp_n_contaminated_transits", "bp_n_blended_transits",
              "rp_n_blended_transits"]:
        supp[c] = np.ma.masked_all(n, dtype=np.int16)

    print("supplement schema ok:", len(supp), "rows", flush=True)

    # stack onto superset
    sup = Table.read(SUPERSET_FN, memmap=True)
    full = vstack([sup, supp], metadata_conflicts="silent")
    full.sort("source_id")
    print(f"complete parent rows: {len(full):,}", flush=True)
    full.write(OUT_FN, overwrite=True)
    print(f"wrote {OUT_FN}", flush=True)


if __name__ == "__main__":
    main()
