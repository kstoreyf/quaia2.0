import argparse
import os
import time

import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.table import Table
from astropy.io.votable import from_table
from pyvo.dal import TAPService

"""
benchmark_unwise.py

Benchmark the DESI-DR4-candidates x unWISE cross-match against IRSA TAP, to
choose a chunk size and query shape.  Tests two query forms on small batches:

  1. cone only  (current):
       CONTAINS(POINT(u.ra,u.dec), CIRCLE(c.ra,c.dec,r)) = 1

  2. cone + bounding box:
       same cone, plus u.ra/u.dec constrained to the chunk's bounding box

Runs a few sizes (start tiny, scale up) and prints wall-clock time per query.
"""

TAP_URL = 'https://irsa.ipac.caltech.edu/TAP'
RADIUS_DEG = 0.00028  # 1 arcsec
TMP = '/scratch/users/kstoreyf/quaia2.0/data'


def box_constraint(chunk):
    ra = np.asarray(chunk['ra'], dtype=float)
    dec = np.asarray(chunk['dec'], dtype=float)
    ra_min, ra_max = ra.min(), ra.max()
    dec_min, dec_max = dec.min(), dec.max()
    # pad the box by the search radius
    pad = RADIUS_DEG * 3.0
    ra_min -= pad
    ra_max += pad
    dec_min -= pad
    dec_max += pad
    wrap = ra_min < 0.0 or ra_max > 360.0
    return ra_min, ra_max, dec_min, dec_max, wrap


def build_query(chunk, use_box):
    cone = f"CONTAINS(POINT(u.ra,u.dec), CIRCLE(c.ra,c.dec,{RADIUS_DEG})) = 1"
    where = cone
    if use_box:
        ra_min, ra_max, dec_min, dec_max, wrap = box_constraint(chunk)
        if wrap:
            # split into two RA branches
            lo = ra_min % 360.0
            hi = ra_max % 360.0
            where = (f"({cone} AND ((u.ra >= {lo} OR u.ra <= {hi}) "
                     f"AND u.dec BETWEEN {dec_min} AND {dec_max}))")
        else:
            where = (f"({cone} AND u.ra BETWEEN {ra_min} AND {ra_max} "
                     f"AND u.dec BETWEEN {dec_min} AND {dec_max})")
    return (
        "SELECT c.source_id, u.unwise_objid, u.ra AS ura, u.dec AS udec, "
        "u.flux_1, u.flux_2 "
        "FROM TAP_UPLOAD.cand AS c, unwise_2019 AS u "
        f"WHERE {where}"
    )


def run_query(svc, chunk, use_box, tag):
    vot = from_table(chunk)
    fn = f'{TMP}/bench_upload_{tag}.vot'
    vot.to_xml(fn)
    q = build_query(chunk, use_box)
    t0 = time.time()
    job = svc.submit_job(q, uploads={'cand': fn})
    job.run()
    while True:
        ph = job.phase
        if ph in ('COMPLETED', 'ERROR', 'ABORTED'):
            break
        time.sleep(5)
    dt = time.time() - t0
    n = 0
    if ph == 'COMPLETED':
        n = len(job.fetch_result().to_table())
    os.remove(fn)
    return dt, n, ph


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('fn_parent')
    ap.add_argument('--sizes', nargs='+', type=int,
                    default=[100, 1000, 5000])
    ap.add_argument('--n-test', type=int, default=100000,
                    help='max candidates to slice the test from')
    ap.add_argument('--query', choices=['cone', 'box', 'both'], default='both')
    args = ap.parse_args()

    parent = Table.read(args.fn_parent, memmap=True)
    parent.keep_columns(['source_id', 'ra', 'dec'])
    n_avail = min(args.n_test, len(parent))
    cand = parent[:n_avail]

    svc = TAPService(TAP_URL)

    qmodes = {'cone': (False,), 'box': (True,), 'both': (False, True)}[args.query]
    print(f"{'size':>7} {'query':>8} {'time_s':>8} {'n_match':>8}  phase",
          flush=True)
    for size in args.sizes:
        chunk = cand[:size]
        for use_box in qmodes:
            tag = f"{size}_{'box' if use_box else 'cone'}"
            dt, n, ph = run_query(svc, chunk, use_box, tag)
            print(f"{size:>7} {'box' if use_box else 'cone':>8} "
                  f"{dt:>8.1f} {n:>8}  {ph}", flush=True)


if __name__ == '__main__':
    main()
