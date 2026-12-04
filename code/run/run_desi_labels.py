import os
import sys

_CODE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, _CODE_DIR)

"""
run_desi_labels.py

Set up the DESI spectroscopic labels for the spec-photoz step (the DESI analog
of run_sdss_labels.py). Take the DESI DR1 QSOs cross-matched to Gaia DR4
(desi_qso_xgaia_dr4.fits), keep good redshifts (ZWARN == 0), dedup to one DESI
match per Gaia source_id, then inner-join to the clean DR4 catalog so they carry
the photometric features + redshift_qsoc, with z_desi as the training label.

The decontamination selection is preserved: the inner join to
gaia_candidates_clean_dr4.fits keeps only DESI quasars whose source_id survives
the (WISE-based) decontamination cuts.
"""

import numpy as np
from astropy.table import Table, join

import utils


def main():
    os.chdir(_CODE_DIR)
    from dustmaps.config import config
    config['data_dir'] = '/scratch/users/kstoreyf/quaia2.0/data/dustmaps'

    fn_desi = '../data/desi_qso_xgaia_dr4.fits'
    fn_desi_nodup = '../data/desi_quasars_xgaia_good_nodup.fits'
    fn_clean = '../data/gaia_candidates_clean_dr4.fits'
    fn_desi_clean = '../data/desi_quasars_clean_dr4.fits'

    x = Table.read(fn_desi, memmap=True)
    x = x[~np.ma.getmaskarray(x['source_id'])]
    x = x[x['zwarn'] == 0]          # good DESI redshifts only
    x = x[x['z_desi'] > 0.01]
    print(f'DESI quasars matched, zwarn==0, z>0.01: {len(x)}')

    # dedup: keep one (first) DESI match per Gaia source_id
    sid = np.asarray(x['source_id'])
    _, first = np.unique(sid, return_index=True)
    x = x[np.sort(first)]
    print(f'after source_id dedup: {len(x)}')

    x.keep_columns(['source_id', 'z_desi'])
    x.write(fn_desi_nodup, overwrite=True)
    print(f'Wrote {fn_desi_nodup} ({len(x)} rows)')

    clean = utils.load_table(fn_clean)
    joined = join(x, clean, join_type='inner', keys='source_id')
    print(f'DESI quasars in clean Gaia sample: N={len(joined)}')
    utils.add_randints_column(joined)
    joined.write(fn_desi_clean, overwrite=True)
    print('done')


if __name__ == '__main__':
    main()
