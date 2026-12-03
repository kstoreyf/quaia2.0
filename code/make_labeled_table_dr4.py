import os

import numpy as np
from astropy.table import Table, join, vstack

import utils
import make_data_tables as mdt

"""
make_labeled_table_dr4.py

Build the DR4 labeled table (source_id + class) for decontamination, mirroring
the orig `make_labeled_table` / `remove_duplicate_sources` but with DR4 inputs:

- quasars ('q'): SDSS DR16Q x Gaia DR4 (local cross-match), with unWISE joined
  and the z>0.01 cut applied (as in quasars_sdss_xgaiaall_good).
- stars ('s')  : SDSS stars x Gaia DR4 (local cross-match), with the n_obs>=5
  cut applied.
- galaxies ('g'): SDSS galaxies x Gaia DR4 (local cross-match), with the
  n_obs>=5 and stellar-contaminant cuts applied.
- MCs ('m')    : Magellanic-cloud contaminants regenerated from the DR4
  gaia_candidates_plus table.

Output: labeled_superset_dr4.fits = labeled source_ids inner-joined to the DR4
superset (so it carries DR4 colors), the direct input to decontaminate.compute.
"""

def main():
    os.chdir(os.path.dirname(os.path.abspath(__file__)))
    from dustmaps.config import config
    config['data_dir'] = '/scratch/users/kstoreyf/quaia2.0/data/dustmaps'

    # 1. quasars (DR4) -----------------------------------------------------
    q = Table.read('../data/quasars_sdss_xgaiaall_dr4.fits')
    q = q[~np.ma.getmaskarray(q['source_id'])]
    print(f'quasars matched to Gaia: {len(q)}')
    q = mdt.add_unwise(q)
    i_z = q['z_sdss'] > 0.01
    print(f'quasars: {len(q)} -> z>0.01 {np.sum(i_z)}')
    q = q[i_z]
    q['class'] = 'q'
    q.keep_columns(['source_id', 'class'])

    # 2. stars (DR4 local cross-match) -------------------------------------
    s = Table.read('../data/stars_sdss_xgaia_dr4.fits')
    s = s[~np.ma.getmaskarray(s['source_id'])]
    i_nobs = (s['phot_bp_n_obs'] >= 5) & (s['phot_rp_n_obs'] >= 5)
    print(f'stars: matched {len(s)} -> nobs cut {np.sum(i_nobs)}')
    s = s[i_nobs]
    s['class'] = 's'
    s.keep_columns(['source_id', 'class'])

    # 3. galaxies (DR4 local cross-match) -----------------------------------
    g = Table.read('../data/galaxies_sdss_xgaia_dr4.fits')
    g = g[~np.ma.getmaskarray(g['source_id'])]
    i_nobs = (g['phot_bp_n_obs'] >= 5) & (g['phot_rp_n_obs'] >= 5)
    G = g['phot_g_mean_mag']
    BP = g['phot_bp_mean_mag']
    RP = g['phot_rp_mean_mag']
    i_badgal = (G - RP) < (0.3 + 1.1 * (BP - G) - 0.29 * (BP - G) ** 2)
    i_good = i_nobs & ~i_badgal
    print(f'galaxies: matched {len(g)} -> nobs+stellar cut {np.sum(i_good)}')
    g = g[i_good]
    g['class'] = 'g'
    g.keep_columns(['source_id', 'class'])

    # 4. MCs (DR4) ---------------------------------------------------------
    mdt.mcs_xgaia(overwrite=True)
    mcs = Table.read('../data/mcs_xgaia.fits')
    mcs['class'] = 'm'
    mcs.keep_columns(['source_id', 'class'])
    print(f'MCs (DR4): {len(mcs)}')

    # dedup source_ids across q/s/g (MCs excluded, as in the orig pipeline)
    ids = np.concatenate([
        np.asarray(q['source_id']),
        np.asarray(s['source_id']),
        np.asarray(g['source_id']),
    ])
    u, c = np.unique(ids, return_counts=True)
    dup = u[c > 1]
    print(f'duplicated source_ids across q/s/g: {len(dup)}')
    for tab, name in [(q, 'q'), (s, 's'), (g, 'g')]:
        i_dup = np.isin(np.asarray(tab['source_id']), dup)
        print(f'  removing {np.sum(i_dup)} from {name}')
        tab.remove_rows(np.where(i_dup)[0])

    labeled = vstack([q, s, g, mcs], metadata_conflicts='silent')
    print(f'labeled (q+s+g+m) before join: {len(labeled)}')

    # inner join to DR4 superset (carries DR4 colors)
    sup = Table.read('../data/gaia_candidates_superset.fits')
    labeled_sup = join(labeled, sup, keys='source_id', join_type='inner')
    print(f'labeled sources in DR4 superset: {len(labeled_sup)}')

    utils.add_randints_column(labeled_sup)
    labeled_sup.write('../data/labeled_superset_dr4.fits', overwrite=True)
    print(f'Wrote ../data/labeled_superset_dr4.fits ({len(labeled_sup)} rows)')

    # class summary
    for cl in ['q', 's', 'g', 'm']:
        n = np.sum(labeled_sup['class'] == cl)
        print(f'  class {cl}: {n}')


if __name__ == '__main__':
    main()
