import argparse
import glob
import os
import time

import healpy as hp
import numpy as np
import pyarrow.parquet as pq
from astropy.table import Table
from scipy.spatial import cKDTree

"""
make_local_gaia_crossmatch.py

Local cross-match of a query catalog (SDSS DR16Q slim or DESI DR1 agnqso)
against the full gaiadr4.gaia_source held on Oak, instead of the remote Gaia
TAP archive.

Oak layout: /oak/stanford/projects/c4u/data/gaia/dr4/GaiaSource/data/region=*/
The `region` directory name is a variable-length prefix of the per-row
`healpix_id` column, which is the HEALPix NESTED index at order 12 (nside=4096)
written as [face char][12 base-4 digits], with faces 10/11 encoded as A/B.

For each query we compute its order-12 nested cell plus the 8 neighbour cells,
map those cells to their region files, then load each region once and do a
vectorised cKDTree cone match (1 arcsec).  Output is a LEFT JOIN: one row per
query, Gaia columns NaN when there is no match within the radius (matching the
remote `CONTAINS(CIRCLE)` LEFT JOIN semantics).
"""

RADIUS_DEG = 0.00028  # ~1 arcsec
NSIDE = 4096          # healpix order 12
NPIX_FACE = 4 ** 12

GAIA_COLS = [
    'ra', 'dec', 'source_id',
    'phot_g_mean_mag', 'phot_bp_mean_mag', 'phot_rp_mean_mag',
    'phot_bp_n_obs', 'phot_rp_n_obs',
]

# per-which query config: (input fits columns -> output names) for pass-through
SDSS_PASS = {
    'RA': 'ra_sdss', 'DEC': 'dec_sdss', 'OBJID': 'objid',
    'Z': 'z_sdss', 'THING_ID': 'thing_id',
    'u_mag_sdss': 'u_mag_sdss', 'g_mag_sdss': 'g_mag_sdss',
    'r_mag_sdss': 'r_mag_sdss', 'i_mag_sdss': 'i_mag_sdss', 'z_mag_sdss': 'z_mag_sdss',
    'u_mag_err_sdss': 'u_mag_err_sdss', 'g_mag_err_sdss': 'g_mag_err_sdss',
    'r_mag_err_sdss': 'r_mag_err_sdss', 'i_mag_err_sdss': 'i_mag_err_sdss',
    'z_mag_err_sdss': 'z_mag_err_sdss',
}

DESI_PASS = {
    'TARGET_RA': 'ra_desi', 'TARGET_DEC': 'dec_desi', 'TARGETID': 'targetid',
    'Z': 'z_desi', 'ZWARN': 'zwarn', 'SPECTYPE': 'spectype',
}

# generic mode pass-through (star/galaxy etc.): output keeps the input names,
# except a trailing '_sdss' on the coordinate/id columns to match the SDSS
# cross-match convention.
GENERIC_PASS = {
    'RA': 'ra_sdss', 'DEC': 'dec_sdss', 'SPECOBJID': 'specobjid',
}

# module globals populated before the worker pool is created (fork inheritance)
_UNIT_Q = None
_CHORD = None


def base4(n, nd):
    s = ''
    for _ in range(nd):
        s = str(n % 4) + s
        n //= 4
    return s


def face_char(f):
    return str(f) if f < 10 else chr(ord('A') + f - 10)


def hid_of_ipix(ipix):
    return face_char(ipix // NPIX_FACE) + base4(ipix % NPIX_FACE, 12)


def region_of_hid(hid, region_names):
    for L in range(7, 2, -1):
        p = hid[:L]
        if p in region_names:
            return p
    raise KeyError(f'no region found for hid {hid}')


def unit_vectors(ra, dec):
    ra = np.deg2rad(ra)
    dec = np.deg2rad(dec)
    return np.stack([
        np.cos(dec) * np.cos(ra),
        np.cos(dec) * np.sin(ra),
        np.sin(dec),
    ], axis=1)


def discover_regions(base):
    region_files = {}
    for f in glob.glob(os.path.join(base, 'region=*', 'sector_*', '*.parquet')):
        d = os.path.dirname(f)
        region = os.path.basename(os.path.dirname(d))[len('region='):]
        region_files.setdefault(region, []).append(f)
    return region_files


def _process_region(args):
    region, files, qidx = args
    parts = [pq.read_table(f, columns=GAIA_COLS) for f in files]
    ra = np.concatenate([p['ra'].to_numpy() for p in parts])
    dec = np.concatenate([p['dec'].to_numpy() for p in parts])
    sid = np.concatenate([p['source_id'].to_numpy() for p in parts])
    g = np.concatenate([p['phot_g_mean_mag'].to_numpy() for p in parts])
    bp = np.concatenate([p['phot_bp_mean_mag'].to_numpy() for p in parts])
    rp = np.concatenate([p['phot_rp_mean_mag'].to_numpy() for p in parts])
    bpn = np.concatenate([p['phot_bp_n_obs'].to_numpy() for p in parts])
    rpn = np.concatenate([p['phot_rp_n_obs'].to_numpy() for p in parts])

    tree = cKDTree(unit_vectors(ra, dec))
    d, i = tree.query(_UNIT_Q[qidx], k=1, distance_upper_bound=_CHORD)
    n_gaia = len(ra)
    found = i < n_gaia
    qf = qidx[found]
    gf = i[found]
    sep = 2.0 * np.arcsin(np.clip(d[found] / 2.0, 0.0, 1.0)) * 206264.806

    return {
        'qidx': qf,
        'source_id': sid[gf],
        'ra': ra[gf],
        'dec': dec[gf],
        'phot_g_mean_mag': g[gf],
        'phot_bp_mean_mag': bp[gf],
        'phot_rp_mean_mag': rp[gf],
        'phot_bp_n_obs': bpn[gf],
        'phot_rp_n_obs': rpn[gf],
        'sep_arcsec': sep,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--which', choices=['sdss', 'desi', 'generic'], required=True)
    ap.add_argument('fn_query')
    ap.add_argument('fn_out')
    ap.add_argument('--radius-deg', type=float, default=RADIUS_DEG)
    ap.add_argument('--workers', type=int, default=16)
    ap.add_argument('--cache-dir', default=None)
    ap.add_argument('--max-queries', type=int, default=None)
    ap.add_argument('--oak-base',
                    default='/oak/stanford/projects/c4u/data/gaia/dr4/GaiaSource/data')
    args = ap.parse_args()

    global _UNIT_Q, _CHORD
    radius_rad = np.deg2rad(args.radius_deg)
    _CHORD = 2.0 * np.sin(radius_rad / 2.0)

    if args.cache_dir is None:
        args.cache_dir = os.path.join(os.path.dirname(args.fn_out) or '.',
                                      f'_local_cache_{args.which}')
    os.makedirs(args.cache_dir, exist_ok=True)

    pass_map = {'sdss': SDSS_PASS, 'desi': DESI_PASS,
                'generic': GENERIC_PASS}[args.which]

    tab = Table.read(args.fn_query, memmap=True)
    if args.which == 'sdss':
        mask = tab['ZWARNING'] == 0
    elif args.which == 'desi':
        mask = tab['SPECTYPE'] == 'QSO'
    else:
        mask = np.ones(len(tab), dtype=bool)
    tab = tab[mask]
    if args.max_queries is not None:
        tab = tab[:args.max_queries]
    n = len(tab)
    print(f'Loaded {n} {args.which} sources to cross-match', flush=True)

    ra_col = {'sdss': 'RA', 'desi': 'TARGET_RA', 'generic': 'RA'}[args.which]
    dec_col = {'sdss': 'DEC', 'desi': 'TARGET_DEC', 'generic': 'DEC'}[args.which]
    ra = np.asarray(tab[ra_col], dtype=float)
    dec = np.asarray(tab[dec_col], dtype=float)
    _UNIT_Q = unit_vectors(ra, dec)

    region_files = discover_regions(args.oak_base)
    region_names = set(region_files)
    print(f'Discovered {len(region_names)} region dirs, {sum(len(v) for v in region_files.values())} files',
          flush=True)

    ipix = hp.ang2pix(NSIDE, ra, dec, nest=True, lonlat=True)
    hids = [hid_of_ipix(p) for p in ipix]
    own_region = [region_of_hid(h, region_names) for h in hids]

    # assign queries to regions (own cell + 8 neighbours)
    region_qidx = {}
    for i in range(n):
        ip = ipix[i]
        cells = [ip] + [c for c in hp.get_all_neighbours(NSIDE, ip, nest=True) if c >= 0]
        for c in cells:
            r = region_of_hid(hid_of_ipix(c), region_names)
            region_qidx.setdefault(r, []).append(i)

    region_qidx = {r: np.asarray(v, dtype=np.int64) for r, v in region_qidx.items()}
    print(f'{len(region_qidx)} regions to process', flush=True)

    # sort regions descending by number of assigned queries (load balance)
    order = sorted(region_qidx, key=lambda r: len(region_qidx[r]), reverse=True)

    tasks = []
    todo = []
    for r in order:
        cache_fn = os.path.join(args.cache_dir, f'region_{r}.npz')
        if os.path.exists(cache_fn):
            continue
        todo.append(r)
        tasks.append((r, region_files[r], region_qidx[r]))

    print(f'{len(tasks)} regions to process this run (rest cached)', flush=True)
    t0 = time.time()

    from concurrent.futures import ProcessPoolExecutor
    done = 0
    with ProcessPoolExecutor(max_workers=args.workers) as ex:
        for region, res in zip(todo, ex.map(_process_region, tasks, chunksize=1)):
            np.savez_compressed(os.path.join(args.cache_dir, f'region_{region}.npz'), **res)
            done += 1
            if done % 20 == 0:
                print(f'  {done}/{len(tasks)} regions done, {time.time()-t0:.0f}s', flush=True)
    print(f'All regions matched in {time.time()-t0:.0f}s', flush=True)

    # merge: nearest match per query across all regions
    best_sep = np.full(n, np.inf)
    best_float = {k: np.full(n, np.nan) for k in
                  ['ra', 'dec', 'phot_g_mean_mag', 'phot_bp_mean_mag',
                   'phot_rp_mean_mag', 'phot_bp_n_obs', 'phot_rp_n_obs']}
    best_sid = np.zeros(n, dtype=np.int64)
    for fn in glob.glob(os.path.join(args.cache_dir, 'region_*.npz')):
        d = np.load(fn)
        qi = d['qidx']
        s = d['sep_arcsec']
        upd = s < best_sep[qi]
        uq = qi[upd]
        best_sep[uq] = s[upd]
        best_sid[uq] = d['source_id'][upd]
        for k in best_float:
            best_float[k][uq] = d[k][upd]

    matched = np.isfinite(best_sep)

    out = Table()
    for src, dst in pass_map.items():
        out[dst] = tab[src]
    out['ra'] = best_float['ra']
    out['dec'] = best_float['dec']
    out['source_id'] = np.ma.masked_array(best_sid, mask=~matched)
    out['phot_g_mean_mag'] = best_float['phot_g_mean_mag']
    out['phot_bp_mean_mag'] = best_float['phot_bp_mean_mag']
    out['phot_rp_mean_mag'] = best_float['phot_rp_mean_mag']
    out['phot_bp_n_obs'] = best_float['phot_bp_n_obs']
    out['phot_rp_n_obs'] = best_float['phot_rp_n_obs']

    n_match = matched.sum()
    print(f'Matched {n_match}/{n} sources within {args.radius_deg} deg', flush=True)
    out.write(args.fn_out, overwrite=True)
    print(f'Wrote {len(out)} rows to {args.fn_out}', flush=True)


if __name__ == '__main__':
    main()
