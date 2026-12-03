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
(IRSA `unwise_2019`) to produce the DR4 equivalent of gaia_candidates_xunwise_all.csv.

Match radius: 1 arcsec (0.00028 deg).

Benchmark (IRSA TAP, cone-only): time grows super-linearly beyond ~20k
candidates per job (20k -> ~111 s, 50k -> >400 s, 250k -> hours).  So we use a
modest chunk size and submit several async TAP jobs concurrently.  Chunks are
taken in source_id order (Gaia source_id is healpix-ordered), so each chunk is
a compact sky region and the spatial index is used efficiently.

W1/W2 Vega magnitudes are recovered from unWISE fluxes via the zero point:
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


def process_matches(parent, matches):
    """Dedupe to nearest neighbor and compute Vega mags, returning one row
    per matched candidate in the original CSV column layout."""
    if len(matches) == 0:
        return Table(names=['t1_ra', 't1_dec', 't1_source_id', 'dec',
                            'mag_w1_vg', 'mag_w2_vg', 'ra', 'unwise_objid',
                            'dist_arcsec'])

    c_pos = SkyCoord(ra=parent['ra'], dec=parent['dec'], unit='deg')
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
    out['unwise_objid'] = np.asarray(m['unwise_objid'], dtype=str)
    out['dist_arcsec'] = seps[keep]
    return out


def submit(svc, chunk, ci, tmp_dir):
    """Submit one async TAP cross-match for a chunk; returns (job, vot_fn)."""
    fn_vot = os.path.join(tmp_dir, f'tmp_upload_{ci}.vot')
    vot = from_table(chunk)
    vot.to_xml(fn_vot)
    q = f"""
    SELECT c.source_id, u.unwise_objid, u.ra AS ura, u.dec AS udec,
           u.flux_1, u.flux_2
    FROM TAP_UPLOAD.cand AS c, unwise_2019 AS u
    WHERE CONTAINS(POINT(u.ra, u.dec), CIRCLE(c.ra, c.dec, {RADIUS_DEG})) = 1
    """
    job = svc.submit_job(q, uploads={'cand': fn_vot})
    job.run()
    return job, fn_vot


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('fn_parent')
    ap.add_argument('fn_out')
    ap.add_argument('--chunk-size', type=int, default=15000)
    ap.add_argument('--concurrency', type=int, default=6)
    ap.add_argument('--max-chunks', type=int, default=None)
    ap.add_argument('--start-chunk', type=int, default=0)
    ap.add_argument('--tmp-dir', default='/scratch/users/kstoreyf/quaia2.0/data')
    args = ap.parse_args()

    parent = Table.read(args.fn_parent, memmap=True)
    n = len(parent)
    print(f'Loaded {n} candidates from {args.fn_parent}', flush=True)

    svc = TAPService(TAP_URL)
    os.makedirs(args.tmp_dir, exist_ok=True)

    n_chunks = int(np.ceil(n / args.chunk_size))
    if args.max_chunks is not None:
        n_chunks = min(n_chunks, args.max_chunks)

    def chunk_out(ci):
        return os.path.join(args.tmp_dir, f'xmatch_chunk_{ci:04d}.csv')

    todo = [ci for ci in range(args.start_chunk, n_chunks)
            if not os.path.exists(chunk_out(ci))]
    print(f'{len(todo)} chunks to process '
          f'(chunk size {args.chunk_size}, concurrency {args.concurrency})',
          flush=True)

    inflight = {}  # job -> (ci, chunk, vot_fn)
    next_i = 0

    def spawn(ci):
        lo = ci * args.chunk_size
        hi = min(lo + args.chunk_size, n)
        chunk = parent[lo:hi]
        chunk.keep_columns(['source_id', 'ra', 'dec'])
        job, vot_fn = submit(svc, chunk, ci, args.tmp_dir)
        inflight[job] = (ci, chunk, vot_fn)
        print(f'  submitted chunk {ci} (rows {lo}..{hi})', flush=True)

    while next_i < len(todo) or inflight:
        for job in list(inflight.keys()):
            ph = job.phase
            if ph not in ('COMPLETED', 'ERROR', 'ABORTED'):
                continue
            ci, chunk, vot_fn = inflight.pop(job)
            os.remove(vot_fn)
            if ph == 'COMPLETED':
                res = job.fetch_result().to_table()
                out = process_matches(chunk, res)
                out.write(chunk_out(ci), overwrite=True)
                print(f'  chunk {ci}: {len(out)} matches', flush=True)
            else:
                print(f'  chunk {ci}: {ph} (will retry)', flush=True)
                try:
                    job.raise_if_error()
                except Exception as e:
                    print(f'    {e}', flush=True)
                # re-queue for retry
                todo.append(ci)

        while next_i < len(todo) and len(inflight) < args.concurrency:
            spawn(todo[next_i])
            next_i += 1

        if inflight:
            time.sleep(5)

    outs = []
    for ci in range(args.start_chunk, n_chunks):
        fn = chunk_out(ci)
        if os.path.exists(fn):
            outs.append(Table.read(fn))
    all_out = vstack(outs) if outs else Table()
    all_out.write(args.fn_out, overwrite=True)
    print(f'Wrote {len(all_out)} matches to {args.fn_out}', flush=True)


if __name__ == '__main__':
    main()
