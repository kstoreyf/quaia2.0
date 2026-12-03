import os
import sys

_CODE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, _CODE_DIR)

import numpy as np
from astropy.table import Table, join

import utils

"""
run_make_catalogs_dr4.py

Build the final DR4 catalogs (pipeline step 5).  Mirrors make_catalogs.py:
merge the decontaminated clean catalog with the spec-photoz redshifts, cut to
G_max, then assemble the public catalog (Quaia 2.0.0) with the standard columns
and units/descriptions.
"""

G_MAXS = [20.0, 20.5]

PUBLIC_COLS = ['source_id', 'unwise_objid',
               'redshift_spz', 'redshift_spz_err',
               'ra', 'dec', 'l', 'b',
               'phot_g_mean_mag', 'phot_bp_mean_mag', 'phot_rp_mean_mag',
               'mag_w1_vg', 'mag_w2_vg',
               'pm', 'pmra', 'pmdec', 'pmra_error', 'pmdec_error']

RENAME = {'redshift_spz': 'redshift_quaia',
          'redshift_spz_err': 'redshift_quaia_err'}


def make_public(tab_gcat, G_max):
    fn_public = f'../data/quaia2.0.0_G{G_max}.fits'
    tab_public = Table()
    tab_public.meta = {'name': r'\emph{Gaia}--\emph{unWISE} Quasar Catalog 2.0',
                       'abbrv': 'Quaia2.0'}
    for cn in PUBLIC_COLS:
        cn_new = RENAME.get(cn, cn)
        tab_public[cn_new] = tab_gcat[cn]
        tab_public[cn_new].info.unit = utils.label2unit_dict[cn_new]
        tab_public[cn_new].info.description = utils.label2description_dict[cn_new]
    tab_public.write(fn_public, overwrite=True)
    print(f'Wrote {len(tab_public)} objects to {fn_public}')


def main():
    os.chdir(_CODE_DIR)
    from dustmaps.config import config
    config['data_dir'] = '/scratch/users/kstoreyf/quaia2.0/data/dustmaps'

    fn_gaia = '../data/gaia_candidates_clean_dr4.fits'
    fn_spz = '../data/redshift_estimates/redshifts_spz_dr4_kNN_K27_std.fits'

    tab_spz = Table.read(fn_spz)
    tab_spz.keep_columns(['source_id', 'redshift_spz', 'redshift_spz_raw',
                          'redshift_spz_err'])

    for G_max in G_MAXS:
        fn_gcat = f'../data/catalog_G{G_max}_dr4.fits'

        tab_gaia = Table.read(fn_gaia)
        i_G = tab_gaia['phot_g_mean_mag'] < G_max
        print(f'G<{G_max}: {np.sum(i_G)} / {len(tab_gaia)} clean sources')
        tab_gaia = tab_gaia[i_G]

        tab_gcat = join(tab_gaia, tab_spz, keys='source_id', join_type='inner')
        utils.add_randints_column(tab_gcat)
        tab_gcat.write(fn_gcat, overwrite=True)
        print(f'Wrote {len(tab_gcat)} objects to {fn_gcat}')

        make_public(tab_gcat, G_max)

        z = np.asarray(tab_gcat['redshift_spz'])
        print(f'  redshift_spz: median={np.median(z):.3f}, '
              f'min={np.min(z):.3f}, max={np.max(z):.3f}, '
              f'N_z>5={np.sum(z>5)}')

    print('done')


if __name__ == '__main__':
    main()
