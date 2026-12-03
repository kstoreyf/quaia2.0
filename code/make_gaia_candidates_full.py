"""Build the combined full DR4 candidate table (v1-style).

Mirrors v1's ``gaia_candidates_plus_info()`` (parent + unWISE left-join), but on
the complete DR4 parent (all 5,370,820 qso_candidates, including those without a
gaia_source / xp_summary row), and adds the two membership flags:

  * ``in_gaia_source``  — source has a ``gaia_source`` entry (the "orig" sample)
  * ``has_xp``          — source has a ``xp_summary`` entry (BP/RP XP spectra)

The unWISE match is saved CSV-style like v1 (columns ``mag_w1_vg``,
``mag_w2_vg``, ``unwise_objid``), but the DR4 match is split across two CSVs:
the gaia_source candidates (``gaia_candidates_xunwise_all.csv``) and the
candidates recovered outside gaia_source (``gaia_candidates_xunwise_new_in_complete.csv``).
"""

import os

import numpy as np
from astropy.table import Table, join, vstack

DATA = '/scratch/users/kstoreyf/quaia2.0/data'

FN_PARENT = f'{DATA}/quaia_dr4_parent_complete-result.fits'
FN_XWISE_ALL = f'{DATA}/gaia_candidates_xunwise_all.csv'
FN_XWISE_NEW = f'{DATA}/gaia_candidates_xunwise_new_in_complete.csv'
FN_OUT = f'{DATA}/gaia_candidates_full.fits'


def main():
    tab = Table.read(FN_PARENT, memmap=True)
    print(f'complete parent: N={len(tab):,}', flush=True)

    # unWISE: combine the two DR4 cross-match CSVs (disjoint, v1-style columns)
    xw = Table.read(FN_XWISE_ALL, format='csv')
    xw_new = Table.read(FN_XWISE_NEW, format='csv')
    xw = vstack([xw, xw_new], metadata_conflicts='silent')
    xw.keep_columns(['t1_source_id', 'mag_w1_vg', 'mag_w2_vg', 'unwise_objid'])
    print(f'unWISE matches (combined): N={len(xw):,}', flush=True)

    # left-join unWISE onto the parent (v1 convention)
    tab = join(tab, xw, keys_left='source_id', keys_right='t1_source_id',
               join_type='left')
    tab.remove_column('t1_source_id')

    # membership flags
    tab['in_gaia_source'] = (~np.ma.getmaskarray(tab['gaia_source_id'])).astype(np.int8)
    tab['has_xp'] = (~np.ma.getmaskarray(tab['bp_n_transits'])).astype(np.int8)

    print(f'in_gaia_source: {tab["in_gaia_source"].sum():,} / {len(tab):,}',
          flush=True)
    print(f'has_xp:         {tab["has_xp"].sum():,} / {len(tab):,}', flush=True)

    tab.write(FN_OUT, overwrite=True)
    print(f'wrote {FN_OUT}', flush=True)


if __name__ == '__main__':
    main()
