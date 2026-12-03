import os
import sys

_CODE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, _CODE_DIR)

"""
run_decontamination_dr4.py

Run the DR4 decontamination (color cuts) using the DR4 labeled table, mirroring
decontaminate.main() but with DR4 file paths and the fiducial settings
(tag_decontam = '_mag0.1_lm5_postpm', proper-motion cut on).

Steps:
  1. decontaminate.compute()  -> learn the color cuts from labeled_superset_dr4
  2. decontaminate.make_clean_subsample() -> apply cuts to the DR4 superset
"""


def main():
    os.chdir(_CODE_DIR)
    from dustmaps.config import config
    config['data_dir'] = '/scratch/users/kstoreyf/quaia2.0/data/dustmaps'

    import decontaminate

    fn_labeled = '../data/labeled_superset_dr4.fits'
    fn_conf_mats = '../data/decontamination_models/conf_mats_dr4.npy'
    fn_cuts = '../data/color_cuts_dr4.txt'
    os.makedirs('../data/decontamination_models', exist_ok=True)

    fn_gaia_orig = '../data/gaia_candidates_superset.fits'
    fn_gaia_clean = '../data/gaia_candidates_clean_dr4.fits'

    print('=== compute color cuts ===', flush=True)
    decontaminate.compute(fn_labeled, fn_conf_mats, fn_cuts,
                          overwrite_conf_mats=True, proper_motion_cut=True)

    print('=== apply cuts to superset ===', flush=True)
    decontaminate.make_clean_subsample(fn_gaia_orig, fn_gaia_clean, fn_cuts,
                                       proper_motion_cut=True, overwrite=True)

    print('done', flush=True)


if __name__ == '__main__':
    main()
