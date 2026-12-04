import os
import sys

_CODE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, _CODE_DIR)

"""
run_specphotoz_dr4.py

Run the spec-photoz redshift estimator on the DR4 clean catalog, trained on the
DR4 SDSS spectroscopic labels. `--variant` toggles estimator / scaling / residual
/ feature selection (see VARIANTS below).
"""

K = 27

VARIANTS = {
    'base':         dict(estimator='kNN',     scale='none',          resid=False, drop_wise=False, label='sdss', tag='_kNN_K27_std'),
    'full':         dict(estimator='kNN',     scale='full',          resid=False, drop_wise=False, label='sdss', tag='_kNN_K27_stdactual'),
    'hgboost':      dict(estimator='hgboost', scale='none',          resid=False, drop_wise=False, label='sdss', tag='_hgboost'),
    'resid':        dict(estimator='kNN',     scale='none',          resid=True,  drop_wise=False, label='sdss', tag='_kNN_K27_resid'),
    'robustcolors': dict(estimator='kNN',     scale='robust_colors', resid=False, drop_wise=False, label='sdss', tag='_kNN_K27_robustcolors'),
    'nowise':       dict(estimator='kNN',     scale='none',          resid=False, drop_wise=True,  label='sdss', tag='_kNN_K27_nowise'),
    'desi':         dict(estimator='kNN',     scale='none',          resid=False, drop_wise=False, label='desi', tag='_kNN_K27_desi'),
}

LABEL_FILES = {
    'sdss': '../data/quasars_sdss_clean_dr4.fits',
    'desi': '../data/desi_quasars_clean_dr4.fits',
}

ZLABELS = {'sdss': 'z_sdss', 'desi': 'z_desi'}


def main(variant='base'):
    os.chdir(_CODE_DIR)
    from dustmaps.config import config
    config['data_dir'] = '/scratch/users/kstoreyf/quaia2.0/data/dustmaps'

    import specphotoz

    v = VARIANTS[variant]
    save_tag_model = v['tag']
    zlabel = ZLABELS[v['label']]

    fn_gaia = '../data/gaia_candidates_clean_dr4.fits'
    fn_labeled = LABEL_FILES[v['label']]

    os.makedirs('../data/redshift_estimates', exist_ok=True)
    os.makedirs('../data/redshift_models', exist_ok=True)

    fn_spz = f'../data/redshift_estimates/redshifts_spz_dr4{save_tag_model}.fits'
    fn_spz_labeled = f'../data/redshift_estimates/redshifts_spz_labeled_dr4{save_tag_model}.fits'
    fn_model = f'../data/redshift_models/model_spz_dr4{save_tag_model}.fits'

    specphotoz.run(fn_gaia, fn_labeled, fn_spz, fn_spz_labeled, fn_model,
                   redshift_estimator_name=v['estimator'], K=K, scale=v['scale'],
                   predict_residual=v['resid'], drop_wise=v['drop_wise'],
                   zlabel=zlabel)
    specphotoz.combine_with_gaia_redshifts(fn_spz_labeled)
    specphotoz.combine_with_gaia_redshifts(fn_spz)
    print('done')


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('--variant', default='base', choices=sorted(VARIANTS),
                        help='which spec-photoz variant to run')
    args = parser.parse_args()
    main(variant=args.variant)
