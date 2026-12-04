import os
import sys

_CODE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, _CODE_DIR)

"""
run_specphotoz_dr4.py

Run the spec-photoz (kNN K=27) redshift estimator on the DR4 clean catalog,
trained on the DR4 SDSS spectroscopic labels. Mirrors specphotoz.main() with
DR4 paths.
"""


def main(scale=False):
    os.chdir(_CODE_DIR)
    from dustmaps.config import config
    config['data_dir'] = '/scratch/users/kstoreyf/quaia2.0/data/dustmaps'

    import specphotoz

    K = 27
    if scale:
        save_tag_model = f'_kNN_K{K}_stdactual'
    else:
        save_tag_model = f'_kNN_K{K}_std'

    fn_gaia = '../data/gaia_candidates_clean_dr4.fits'
    fn_labeled = '../data/quasars_sdss_clean_dr4.fits'

    os.makedirs('../data/redshift_estimates', exist_ok=True)
    os.makedirs('../data/redshift_models', exist_ok=True)

    fn_spz = f'../data/redshift_estimates/redshifts_spz_dr4{save_tag_model}.fits'
    fn_spz_labeled = f'../data/redshift_estimates/redshifts_spz_labeled_dr4{save_tag_model}.fits'
    fn_model = f'../data/redshift_models/model_spz_dr4{save_tag_model}.fits'

    specphotoz.run(fn_gaia, fn_labeled, fn_spz, fn_spz_labeled, fn_model, K=K, scale=scale)
    specphotoz.combine_with_gaia_redshifts(fn_spz_labeled)
    specphotoz.combine_with_gaia_redshifts(fn_spz)
    print('done')


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('--scale', action='store_true',
                        help='Use actual feature standardization (tag: stdactual)')
    args = parser.parse_args()
    main(scale=args.scale)
