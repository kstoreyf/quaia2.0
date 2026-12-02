import argparse
import os
import sys
import time

import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.table import Table, vstack
from astropy.io.votable import from_table

from pyvo.dal import TAPService

"""
make_unwise_crossmatch.py

Cross-match the DR4 quasar-candidate parent table against the unWISE catalog
(IRSA `unwise_2019`, the same catalog as VizieR II/363/unwise) to produce the
DR4 equivalent of gaia_candidates_xunwise_all.csv.

Match radius: 1 arcsec (0.00028 deg), matching the original QUaIA cross-match.
W1/W2 Vega magnitudes are recovered from unWISE fluxes via the zero point
verified against the DR3 catalog:
    mag_w1_vg = 22.5 - 2.5*log10(flux_1)   (flux in nMgy)
    mag_w2_vg = 22.5 - 2.5*log10(flux_2)

Output columns (same as the original CSV):
    t1_ra, t1_dec, t1_source_id, dec, mag_w1_vg, mag_w2_vg, ra, unwise_objid, dist_arcsec
"""

RADIUS_DEG = 0.00028  # ~1 arcsec
ZP = 22.5

TAP_URL = 'https://irsa.ipac.caltech.edu/TAP'


def flux_to_mag(flux):
    mag = np.full_like(np.asarray(flux, dtype=float), np.inf)
    ok = flux > 0
    mag[ok] = ZP - 2.5 * np.log10(flux[ok])
    return mag


def crossmatch_chunk(svc, chunk, tag):
    """Run one async TAP cross-match for a chunk of candidates.

    Returns a table with columns: source_id, unwise_objid, ura, udec,
    flux_1, flux_2 (only matched rows).
    """
    vot = from_table(chunk)
    fn_vot = f'/scratch/users/kstoreyf/quaia2.0/data/tmp_upload_{tag}.vot'
    vot.to_xml(fn_vot)

    q = f"""
    SELECT c.source_id, u.unwise_objid, u.ra AS ura, u.dec AS udec,
           u.flux_1, u.flux_2
    FROM TAP_UPLOAD.cand AS c, unwise_2019 AS u
    WHERE CONTAINS(POINT(u.ra, u.dec), CIRCLE(c.ra, c.dec, {RADIUS_DEG})) = 1
    """
    job = svc.submit_job(q, uploads={'cand': fn_vot})
    job.run()

    while True:
        ph = job.phase
        if ph in ('COMPLETED', 'ERROR', 'ABORTED'):
            break
        time.sleep(30)
    if ph != 'COMPLETED':
        try:
            job.raise_if_error()
        except Exception as e:
            raise RuntimeError(f'chunk {tag} TAP job failed: {e}') from e

    res = job.fetch_result().to_table()
    os.remove(fn_vot)
    return res


def process_matches(parent, matches):
    """Dedupe to nearest neighbor and compute Vega mags, returning one row
    per matched candidate in the original CSV column layout."""
    if len(matches) == 0:
        return Table(names=['t1_ra', 't1_dec', 't1_source_id', 'dec',
                            'mag_w1_vg', 'mag_w2_vg', 'ra', 'unwise_objid',
                            'dist_arcsec'])

    # map candidate source_id -> its ra/dec from the parent
    c_pos = SkyCoord(ra=parent['ra'].value if hasattr(parent['ra'], 'value') else parent['ra'],
                     dec=parent['dec'].value if hasattr(parent['dec'], 'value') else parent['dec'],
                     unit='deg')
    sid_to_idx = {sid: i for i, sid in enumerate(parent['source_id'])}

    u_pos = SkyCoord(ra=matches['ura'], dec=matches['udec'], unit='deg')
    idx = np.array([sid_to_idx[sid] for sid in matches['source_id']])
    seps = c_pos[idx].separation(u_pos).arcsec

    order = np.argsort(seps)
    seen = set()
    keep = []
    for o in order:
        sid = matches['source_id'][o]
        if sid in seen:
            continue
        seen.add(sid)
        keep.append(o)
    keep = np.array(sorted(keep))

    m = matches[keep]
    i = np.array([sid_to_idx[sid] for sid in m['source_id']])

    out = Table()
    out['t1_ra'] = parent['ra'][i]
    out['t1_dec'] = parent['dec'][i]
    out['t1_source_id'] = m['source_id']
    out['dec'] = m['udec']
    out['mag_w1_vg'] = flux_to_mag(m['flux_1'])
    out['mag_w2_vg'] = flux_to_mag(m['flux_2'])
    out['ra'] = m['ura']
    out['unwise_objid'] = m['unwise_objid']
    out['dist_arcsec'] = seps[keep]
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('fn_parent')
    ap.add_argument('fn_out')
    ap.add_argument('--chunk-size', type=int, default=200000)
    ap.add_argument('--max-chunks', type=int, default=None)
    ap.add_argument('--start-chunk', type=int, default=0)
    ap.add_argument('--tmp-dir', default='/scratch/users/kstoreyf/quaia2.0/data')
    args = ap.parse_args()

    parent = Table.read(args.fn_parent, memmap=True)
    n = len(parent)
    print(f'Loaded {n} candidates from {args.fn_parent}')

    svc = TAPService(TAP_URL)
    os.makedirs(args.tmp_dir, exist_ok=True)

    n_chunks = int(np.ceil(n / args.chunk_size))
    if args.max_chunks is not None:
        n_chunks = min(n_chunks, args.max_chunks)

    outs = []
    for ci in range(args.start_chunk, n_chunks):
        fn_chunk = os.path.join(args.tmp_dir, f'xmatch_chunk_{ci:04d}.fits')
        if os.path.exists(fn_chunk):
            print(f'chunk {ci}: already done, loading {fn_chunk}', flush=True)
            outs.append(Table.read(fn_chunk))
            continue

        lo = ci * args.chunk_size
        hi = min(lo + args.chunk_size, n)
        chunk = parent[lo:hi]
        chunk.keep_columns(['source_id', 'ra', 'dec'])
        print(f'chunk {ci}: rows {lo}..{hi} ({hi-lo})', flush=True)

        matches = crossmatch_chunk(svc, chunk, tag=ci)
        print(f'  raw matches: {len(matches)}', flush=True)
        out = process_matches(chunk, matches)
        print(f'  unique matches: {len(out)}', flush=True)
        out.write(fn_chunk, overwrite=True)
        outs.append(out)

    all_out = vstack(outs) if outs else Table()
    all_out.write(args.fn_out, overwrite=True)
    print(f'Wrote {len(all_out)} matches to {args.fn_out}')


if __name__ == '__main__':
    main()
