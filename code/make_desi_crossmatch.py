import argparse
import os

import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.table import Table, vstack
from scipy.spatial import cKDTree

"""
make_desi_crossmatch.py

Cross-match the Gaia DR4 quasar-candidate parent table against the DESI DR1
AGN/QSO value-added catalog (Galaxy Quasar Physics DR1 AGN/QSO Summary
Catalog, data.desi.lbl.gov/public/dr1/vac/dr1/agnqso/v1.0/).

QSO sample selection (matches gaia-quasars-lss 2025-11-02_DESI_quantities):
    AGN_MASKBITS has the "QN" (QuasarNet reclassifies as QSO) bit = bit 3
    (value 2**3 = 8).  We match candidates against objects with QN set and
    report their redshift quality via ZWARN (no pre-filter, so the caller
    can apply ZWARN==0 themselves).

Match radius: 1 arcsec (0.00028 deg), matching the QUaIA/unWISE cross-match.

Matching is done with a 3-D cKDTree on unit vectors (chord distance).  For
each candidate the nearest DESI QSO within the radius is kept, along with the
number of DESI QSOs within the radius.

Output columns:
    source_id, ra, dec               (candidate)
    desi_targetid, desi_z, desi_zwarn, desi_spectype, desi_ra, desi_dec
    sep_arcsec, n_match
"""

RADIUS_ARCSEC = 1.0

QN_BIT = 8  # AGN_MASKBITS "QN" = bit 3

DESI_COLS = ['TARGETID', 'Z', 'ZWARN', 'SPECTYPE', 'TARGET_RA', 'TARGET_DEC',
             'AGN_MASKBITS']


def unit_vectors(ra_deg, dec_deg):
    """RA/Dec (deg) -> unit vectors on the unit sphere."""
    c = SkyCoord(ra=ra_deg, dec=dec_deg, unit='deg')
    return np.vstack([c.cartesian.x.value,
                      c.cartesian.y.value,
                      c.cartesian.z.value]).T


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('fn_parent')
    ap.add_argument('fn_desi')
    ap.add_argument('fn_out')
    ap.add_argument('--radius-arcsec', type=float, default=RADIUS_ARCSEC)
    ap.add_argument('--chunk-size', type=int, default=500000)
    ap.add_argument('--tmp-dir',
                    default='/scratch/users/kstoreyf/quaia2.0/data')
    args = ap.parse_args()

    # --- candidates -------------------------------------------------------
    parent = Table.read(args.fn_parent, memmap=True)
    parent.keep_columns(['source_id', 'ra', 'dec'])
    n = len(parent)
    print(f'Loaded {n} candidates from {args.fn_parent}', flush=True)

    # --- DESI QSO catalog -------------------------------------------------
    desi = Table.read(args.fn_desi, memmap=True, hdu=1)
    desi.keep_columns(DESI_COLS)
    print(f'Loaded {len(desi)} DESI rows', flush=True)

    qn = (desi['AGN_MASKBITS'] & QN_BIT) != 0
    desi_qn = desi[qn]
    print(f'  QN (quasar) subset: {len(desi_qn)}', flush=True)

    desi_qn = desi_qn[np.isfinite(desi_qn['TARGET_RA'])
                      & np.isfinite(desi_qn['TARGET_DEC'])]
    print(f'  finite ra/dec: {len(desi_qn)}', flush=True)

    dvec = unit_vectors(np.asarray(desi_qn['TARGET_RA']),
                        np.asarray(desi_qn['TARGET_DEC']))
    tree = cKDTree(dvec)

    # 1 arcsec -> chord distance on unit sphere
    radius_rad = (args.radius_arcsec * u.arcsec).to(u.rad).value
    chord = 2.0 * np.sin(radius_rad / 2.0)

    os.makedirs(args.tmp_dir, exist_ok=True)

    n_chunks = int(np.ceil(n / args.chunk_size))
    outs = []
    for ci in range(n_chunks):
        fn_chunk = os.path.join(args.tmp_dir, f'desi_xmatch_chunk_{ci:04d}.fits')
        if os.path.exists(fn_chunk):
            print(f'chunk {ci}: already done, loading {fn_chunk}', flush=True)
            outs.append(Table.read(fn_chunk))
            continue

        lo = ci * args.chunk_size
        hi = min(lo + args.chunk_size, n)
        chunk = parent[lo:hi]
        print(f'chunk {ci}: rows {lo}..{hi} ({hi - lo})', flush=True)

        cvec = unit_vectors(np.asarray(chunk['ra']),
                            np.asarray(chunk['dec']))
        idx_lists = tree.query_ball_point(cvec, r=chord)

        keep_ci = []
        keep_di = []
        keep_sep = []
        keep_n = []
        for j, idxs in enumerate(idx_lists):
            if not idxs:
                continue
            idxs = np.asarray(idxs)
            # chord -> angular separation (arcsec)
            seps = 2.0 * np.arcsin(
                np.clip(np.linalg.norm(dvec[idxs] - cvec[j], axis=1) / 2.0,
                        0.0, 1.0))
            seps_arcsec = (seps * u.rad).to(u.arcsec).value
            k = np.argmin(seps_arcsec)
            keep_ci.append(j)
            keep_di.append(idxs[k])
            keep_sep.append(seps_arcsec[k])
            keep_n.append(len(idxs))

        ci = np.asarray(keep_ci, dtype=int)
        di = np.asarray(keep_di, dtype=int)

        if len(ci) == 0:
            out = Table(names=['source_id', 'ra', 'dec', 'desi_targetid',
                               'desi_z', 'desi_zwarn', 'desi_spectype',
                               'desi_ra', 'desi_dec', 'sep_arcsec', 'n_match'],
                        dtype=['i8', 'f8', 'f8', 'i8', 'f8', 'i8', 'U5', 'f8',
                               'f8', 'f8', 'i8'])
            print(f'  matches in chunk: 0', flush=True)
            out.write(fn_chunk, overwrite=True)
            outs.append(out)
            continue

        out = Table()
        out['source_id'] = chunk['source_id'][ci]
        out['ra'] = chunk['ra'][ci]
        out['dec'] = chunk['dec'][ci]

        out['desi_targetid'] = desi_qn['TARGETID'][di]
        out['desi_z'] = desi_qn['Z'][di]
        out['desi_zwarn'] = desi_qn['ZWARN'][di]
        out['desi_spectype'] = desi_qn['SPECTYPE'][di]
        out['desi_ra'] = desi_qn['TARGET_RA'][di]
        out['desi_dec'] = desi_qn['TARGET_DEC'][di]
        out['sep_arcsec'] = np.asarray(keep_sep)
        out['n_match'] = np.asarray(keep_n)

        print(f'  matches in chunk: {len(out)}', flush=True)
        out.write(fn_chunk, overwrite=True)
        outs.append(out)

    all_out = vstack(outs) if outs else Table()
    all_out.write(args.fn_out, overwrite=True)
    n_tot = len(all_out)
    n_unique = len(np.unique(all_out['source_id'])) if n_tot else 0
    print(f'Wrote {n_tot} matches ({n_unique} unique candidates) '
          f'to {args.fn_out}')


if __name__ == '__main__':
    main()
