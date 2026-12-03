import argparse
import os
import time

import numpy as np
from astropy.table import Table, vstack
from astropy.io.votable import from_table

from astroquery.gaia import Gaia

"""
make_desi_gaia_crossmatch.py

Cross-match the DESI DR1 spectroscopic catalog (agnqso_desi.fits) against
gaiadr4.gaia_source to produce the DESI x Gaia DR4 table (source_id + G/BP/RP
photometry + DESI redshift) — the DESI analog of the SDSS DR16Q cross-match.

By default only SPECTYPE == 'QSO' is selected (pass --spectype GALAXY etc. to
switch). Chunked into async TAP queries to stay under the archive's ~2h
statement timeout; per-chunk checkpointing so a run resumes cleanly.

Auth via ~/.config/gaia_credentials (username / password, two lines).
"""

RADIUS_DEG = 0.00028  # ~1 arcsec

# DESI columns to upload (renamed to lowercase)
UPLOAD_COLS = {
    'TARGET_RA': 'ra', 'TARGET_DEC': 'dec', 'Z': 'z', 'ZWARN': 'zwarn',
    'TARGETID': 'targetid', 'SPECTYPE': 'spectype',
}

QUERY = """
SELECT gaia.ra, gaia.dec, gaia.source_id,
       desi.ra AS ra_desi, desi.dec AS dec_desi, desi.targetid, desi.z AS z_desi,
       desi.zwarn, desi.spectype,
       gaia.phot_g_mean_mag, gaia.phot_bp_mean_mag, gaia.phot_rp_mean_mag,
       gaia.phot_bp_n_obs, gaia.phot_rp_n_obs
FROM TAP_UPLOAD.desi AS desi
LEFT JOIN gaiadr4.gaia_source AS gaia
ON 1 = CONTAINS(POINT('ICRS', desi.ra, desi.dec), CIRCLE('ICRS', gaia.ra, gaia.dec, {radius}))
"""


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('fn_desi')
    ap.add_argument('fn_out')
    ap.add_argument('--spectype', default='QSO')
    ap.add_argument('--chunk-size', type=int, default=30000)
    ap.add_argument('--max-chunks', type=int, default=None)
    ap.add_argument('--start-chunk', type=int, default=0)
    ap.add_argument('--tmp-dir', default='/scratch/users/kstoreyf/quaia2.0/data/desi_xmatch_dr4')
    ap.add_argument('--credentials', default=os.path.expanduser('~/.config/gaia_credentials'))
    ap.add_argument('--timeout', type=int, default=7200)
    args = ap.parse_args()

    for attempt in range(5):
        try:
            Gaia.login(credentials_file=args.credentials)
            break
        except Exception as e:
            print(f'login attempt {attempt+1} failed ({type(e).__name__}); retrying', flush=True)
            time.sleep(10)
    else:
        raise RuntimeError('could not log in to Gaia archive after 5 attempts')

    desi = Table.read(args.fn_desi, memmap=True)
    sel = desi['SPECTYPE'] == args.spectype
    desi = desi[sel]
    n = len(desi)
    print(f'Loaded {n} DESI {args.spectype} sources', flush=True)

    os.makedirs(args.tmp_dir, exist_ok=True)

    n_chunks = int(np.ceil(n / args.chunk_size))
    if args.max_chunks is not None:
        n_chunks = min(n_chunks, args.max_chunks)

    outs = []
    for ci in range(args.start_chunk, n_chunks):
        fn_chunk = os.path.join(args.tmp_dir, f'desi_xmatch_chunk_{ci:04d}.fits')
        if os.path.exists(fn_chunk):
            print(f'chunk {ci}: already done, loading', flush=True)
            outs.append(Table.read(fn_chunk))
            continue

        lo = ci * args.chunk_size
        hi = min(lo + args.chunk_size, n)
        sub = desi[lo:hi]
        up = Table()
        for o, nn in UPLOAD_COLS.items():
            up[nn] = sub[o]
        fn_vot = os.path.join(args.tmp_dir, f'desi_upload_{ci:04d}.vot')
        from_table(up).to_xml(fn_vot)

        print(f'chunk {ci}: rows {lo}..{hi} ({hi-lo})', flush=True)
        t0 = time.time()
        job = Gaia.launch_job_async(
            QUERY.format(radius=RADIUS_DEG),
            upload_resource=fn_vot, upload_table_name='desi',
            output_format='votable', verbose=False, background=True)
        print(f'  submitted jobid={job.jobid}', flush=True)
        while True:
            ph = job.get_phase()
            el = time.time() - t0
            if ph in ('COMPLETED', 'ERROR', 'ABORTED'):
                break
            if el > args.timeout:
                print(f'  chunk {ci}: TIMEOUT after {el:.0f}s (phase={ph})', flush=True)
                break
            if int(el) % 60 == 0:
                print(f'  chunk {ci}: phase={ph} elapsed={el:.0f}s', flush=True)
            time.sleep(15)
        if ph != 'COMPLETED':
            err = ''
            try:
                err = job.get_error() or ''
            except Exception:
                pass
            print(f'  chunk {ci}: {ph}: {str(err)[:300]}', flush=True)
            os.remove(fn_vot)
            continue
        res = job.get_results()
        print(f'  chunk {ci}: {len(res)} rows in {time.time()-t0:.0f}s', flush=True)
        res.write(fn_chunk, overwrite=True)
        os.remove(fn_vot)
        outs.append(res)

    all_out = vstack(outs) if outs else Table()
    all_out.write(args.fn_out, overwrite=True)
    print(f'Wrote {len(all_out)} rows to {args.fn_out}', flush=True)


if __name__ == '__main__':
    main()
