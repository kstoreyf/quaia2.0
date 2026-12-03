import argparse
import os
import time

import numpy as np
from astropy.table import Table, vstack
from astropy.io.votable import from_table

from astroquery.gaia import Gaia

"""
make_sdss_gaia_crossmatch.py

Cross-match the SDSS DR16Q quasar catalog (SDSS_DR16Q_v4_slim.fits) against
gaiadr4.gaia_source to produce the SDSS x Gaia table (the DR4 equivalent of the
`quasars_sdss_xgaiaall.sql` LEFT JOIN result).

Chunked into async TAP queries so each query stays under the Gaia archive's
~2h statement timeout.

Auth: uses a credentials file (two lines: username, password) via
Gaia.login(credentials_file=...). Default path ~/.config/gaia_credentials.
"""

RADIUS_DEG = 0.00028  # ~1 arcsec

# columns to upload from the slim table (renamed to the original query's lowercase)
UPLOAD_COLS = {
    'RA': 'ra', 'DEC': 'dec', 'Z': 'z', 'OBJID': 'objid', 'THING_ID': 'thing_id',
    'ZWARNING': 'zwarning', 'u_mag_sdss': 'u_mag_sdss', 'g_mag_sdss': 'g_mag_sdss',
    'r_mag_sdss': 'r_mag_sdss', 'i_mag_sdss': 'i_mag_sdss', 'z_mag_sdss': 'z_mag_sdss',
    'u_mag_err_sdss': 'u_mag_err_sdss', 'g_mag_err_sdss': 'g_mag_err_sdss',
    'r_mag_err_sdss': 'r_mag_err_sdss', 'i_mag_err_sdss': 'i_mag_err_sdss',
    'z_mag_err_sdss': 'z_mag_err_sdss',
}

QUERY = """
SELECT gaia.ra, gaia.dec, gaia.source_id,
       sdss.ra AS ra_sdss, sdss.dec AS dec_sdss, sdss.objid, sdss.z AS z_sdss,
       sdss.thing_id,
       sdss.u_mag_sdss, sdss.g_mag_sdss, sdss.r_mag_sdss, sdss.i_mag_sdss, sdss.z_mag_sdss,
       sdss.u_mag_err_sdss, sdss.g_mag_err_sdss, sdss.r_mag_err_sdss, sdss.i_mag_err_sdss, sdss.z_mag_err_sdss,
       gaia.phot_g_mean_mag, gaia.phot_bp_mean_mag, gaia.phot_rp_mean_mag,
       gaia.phot_bp_n_obs, gaia.phot_rp_n_obs
FROM TAP_UPLOAD.sdss AS sdss
LEFT JOIN gaiadr4.gaia_source AS gaia
ON 1 = CONTAINS(POINT('ICRS', sdss.ra, sdss.dec), CIRCLE('ICRS', gaia.ra, gaia.dec, {radius}))
WHERE sdss.zwarning = 0
"""


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('fn_sdss')
    ap.add_argument('fn_out')
    ap.add_argument('--chunk-size', type=int, default=50000)
    ap.add_argument('--max-chunks', type=int, default=None)
    ap.add_argument('--start-chunk', type=int, default=0)
    ap.add_argument('--tmp-dir', default='/scratch/users/kstoreyf/quaia2.0/data')
    ap.add_argument('--credentials', default=os.path.expanduser('~/.config/gaia_credentials'))
    ap.add_argument('--timeout', type=int, default=7200, help='per-chunk poll timeout (s)')
    args = ap.parse_args()

    # login with retry (archive can drop the data-server connection transiently)
    for attempt in range(5):
        try:
            Gaia.login(credentials_file=args.credentials)
            break
        except Exception as e:
            print(f'login attempt {attempt+1} failed ({type(e).__name__}); retrying', flush=True)
            time.sleep(10)
    else:
        raise RuntimeError('could not log in to Gaia archive after 5 attempts')

    sdss = Table.read(args.fn_sdss, memmap=True)
    n = len(sdss)
    print(f'Loaded {n} SDSS quasars')

    os.makedirs(args.tmp_dir, exist_ok=True)

    n_chunks = int(np.ceil(n / args.chunk_size))
    if args.max_chunks is not None:
        n_chunks = min(n_chunks, args.max_chunks)

    outs = []
    for ci in range(args.start_chunk, n_chunks):
        fn_chunk = os.path.join(args.tmp_dir, f'sdss_gaia_chunk_{ci:04d}.fits')
        if os.path.exists(fn_chunk):
            print(f'chunk {ci}: already done, loading', flush=True)
            outs.append(Table.read(fn_chunk))
            continue

        lo = ci * args.chunk_size
        hi = min(lo + args.chunk_size, n)
        sub = sdss[lo:hi]
        up = Table()
        for o, nn in UPLOAD_COLS.items():
            up[nn] = sub[o]
        fn_vot = os.path.join(args.tmp_dir, f'sdss_upload_{ci:04d}.vot')
        from_table(up).to_xml(fn_vot)

        print(f'chunk {ci}: rows {lo}..{hi} ({hi-lo})', flush=True)
        t0 = time.time()
        job = Gaia.launch_job_async(
            QUERY.format(radius=RADIUS_DEG),
            upload_resource=fn_vot, upload_table_name='sdss',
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
    print(f'Wrote {len(all_out)} rows to {args.fn_out}')


if __name__ == '__main__':
    main()
