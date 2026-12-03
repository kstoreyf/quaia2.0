import os
import sys

_CODE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, _CODE_DIR)

import numpy as np
from astropy.table import Table

import decontaminate

"""
run_sdss_labels.py

Set up the SDSS spectroscopic labels for the spec-photoz step (step 4).  This
mirrors decontaminate.apply_to_sdss_quasars: take the SDSS DR16Q quasars that
survive the decontamination cuts (i.e. whose source_id is in the clean DR4
sample) and join them to the clean catalog so they carry the photometric
features + redshift_qsoc, with z_sdss as the training label.

Steps:
  1. Build the SDSS quasar "good_nodup" table (source_id, z_sdss, objid) from
     the local DR4 cross-match, applying the z > 0.01 cut and source_id dedup.
  2. decontaminate.apply_to_sdss_quasars -> quasars_sdss_clean_dr4.fits
"""


def main():
    os.chdir(_CODE_DIR)
    from dustmaps.config import config
    config['data_dir'] = '/scratch/users/kstoreyf/quaia2.0/data/dustmaps'

    fn_x = '../data/quasars_sdss_xgaiaall_dr4.fits'
    fn_sdss = '../data/quasars_sdss_xgaiaall_xunwiseall_good_nodup.fits'
    fn_clean = '../data/gaia_candidates_clean_dr4.fits'
    fn_sdss_clean = '../data/quasars_sdss_clean_dr4.fits'

    x = Table.read(fn_x)
    x = x[~np.ma.getmaskarray(x['source_id'])]
    i_z = x['z_sdss'] > 0.01
    x = x[i_z]
    print(f'SDSS quasars matched + z>0.01: {len(x)}')

    sid = np.asarray(x['source_id'])
    u, c = np.unique(sid, return_counts=True)
    i_uniq = ~np.isin(sid, u[c > 1])
    print(f'removing {np.sum(~i_uniq)} duplicated source_ids')
    x = x[i_uniq]
    x.keep_columns(['source_id', 'z_sdss', 'objid'])
    x.write(fn_sdss, overwrite=True)
    print(f'Wrote {fn_sdss} ({len(x)} rows)')

    decontaminate.apply_to_sdss_quasars(fn_sdss, fn_sdss_clean, fn_clean,
                                        overwrite=True)
    print('done')


if __name__ == '__main__':
    main()
