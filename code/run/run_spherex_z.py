import os
import sys

import numpy as np
from astropy.table import Table

_CODE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, _CODE_DIR)

"""
run_spherex_z.py

Rerun the fiducial kNN spec-photoz on the G < 20 sample only, then test
incorporating the SPHEREx template redshifts as kNN features.  Train on either
SDSS or DESI spectroscopic labels.

Variants (K=27, no feature scaling, G < 20 only):
  base        - fiducial 8 features (benchmark)
  raw         - + z_spherex as a raw feature (fallback z_quaia where NaN)
  rawflag     - + z_spherex raw feature + use_spherex_z flag
  gated       - + z_spherex where use_spherex_z else z_quaia, + flag
  raw_nowise  - + z_spherex raw feature, WISE colors (g_w1, w1_w2) dropped
  override    - base kNN, then post-hoc override: z = z_spherex where use_spherex_z

The G < 20 labeled sample gets a fresh rand_ints permutation so the train/val/
test split is a proper 70/15/15 on the G < 20 subset (shared across variants).

Usage: run_spherex_z.py [sdss|desi] [variant ...]
  With no args: run the full suite for both labels.
  With a label only: run the full suite for that label.
  With a label + variants: run only those variants.
"""

K = 27
GMAX = 20.0

DATA = '/scratch/users/kstoreyf/quaia2.0/data'
LABEL_FILES = {
    'sdss': f'{DATA}/quasars_sdss_clean_dr4.fits',
    'desi': f'{DATA}/desi_quasars_clean_dr4.fits',
}
ZLABELS = {'sdss': 'z_sdss', 'desi': 'z_desi'}
FN_GAIA = f'{DATA}/gaia_candidates_clean_dr4.fits'
FN_SPHEREX = f'{DATA}/quaia2.0_spherex_updated_redshifts.fits'

# feature variant -> kwargs (override is handled specially)
FEATURES = {
    'base':       dict(extra_features=None),
    'raw':        dict(extra_features=['z_spherex_raw_feat']),
    'rawflag':    dict(extra_features=['z_spherex_raw_feat', 'use_spherex_z']),
    'gated':      dict(extra_features=['z_spherex_gated_feat', 'use_spherex_z']),
    'raw_nowise': dict(extra_features=['z_spherex_raw_feat'], drop_wise=True),
    'override':   dict(extra_features=None),
    'agree':      dict(extra_features=None),
    'agree_raw':  dict(extra_features=None),
    'consensus':  dict(extra_features=None),
}


def variant_name(feat, label):
    return feat if label == 'sdss' else f'{feat}_{label}'


def join_spherex(tab, sx):
    """Left-join z_spherex and use_spherex_z onto tab by source_id."""
    sid = np.asarray(sx['source_id'], dtype=np.int64)
    zs = np.asarray(sx['z_spherex'], dtype=float)
    us = np.asarray(sx['use_spherex_z'], dtype=bool)
    order = np.argsort(sid)
    sid, zs, us = sid[order], zs[order], us[order]

    t_sid = np.asarray(tab['source_id'], dtype=np.int64)
    idx = np.searchsorted(sid, t_sid)
    idx = np.clip(idx, 0, len(sid) - 1)
    matched = sid[idx] == t_sid

    zs_out = np.full(len(tab), np.nan)
    us_out = np.zeros(len(tab), dtype=bool)
    zs_out[matched] = zs[idx[matched]]
    us_out[matched] = us[idx[matched]]

    zq = np.asarray(tab['redshift_qsoc'], dtype=float)
    zs_raw = np.where(np.isfinite(zs_out), zs_out, zq)
    zs_gated = np.where(us_out, zs_out, zq)

    tab['z_spherex'] = zs_out
    tab['use_spherex_z'] = us_out
    tab['z_spherex_raw_feat'] = zs_raw
    tab['z_spherex_gated_feat'] = zs_gated
    return tab


def build_labeled_G20(label):
    import utils

    sx = Table.read(FN_SPHEREX, memmap=True)
    sx.keep_columns(['source_id', 'z_spherex', 'use_spherex_z'])

    labeled = Table.read(LABEL_FILES[label], memmap=True)
    g = np.asarray(labeled['phot_g_mean_mag'], dtype=float)
    labeled = labeled[g < GMAX]
    utils.add_randints_column(labeled)
    labeled = join_spherex(labeled, sx)
    fn_lab = f'{DATA}/redshift_estimates/{label}_clean_dr4_G20_spherex.fits'
    labeled.write(fn_lab, overwrite=True)
    print(f'wrote {fn_lab} (N={len(labeled)})')
    return fn_lab


def build_gaia_G20():
    sx = Table.read(FN_SPHEREX, memmap=True)
    sx.keep_columns(['source_id', 'z_spherex', 'use_spherex_z'])

    gaia = Table.read(FN_GAIA, memmap=True)
    g = np.asarray(gaia['phot_g_mean_mag'], dtype=float)
    gaia = gaia[g < GMAX]
    gaia = join_spherex(gaia, sx)
    fn_gaia = f'{DATA}/gaia_candidates_clean_dr4_G20_spherex.fits'
    gaia.write(fn_gaia, overwrite=True)
    print(f'wrote {fn_gaia} (N={len(gaia)})')
    return fn_gaia


def run_variant(fn_lab, fn_gaia, label, feat):
    import specphotoz

    name = variant_name(feat, label)
    fn_spz = f'{DATA}/redshift_estimates/redshifts_spz_dr4_G20_{name}.fits'
    fn_spz_labeled = f'{DATA}/redshift_estimates/redshifts_spz_labeled_dr4_G20_{name}.fits'
    fn_model = f'{DATA}/redshift_models/model_spz_dr4_G20_{name}.fits'

    specphotoz.run(fn_gaia, fn_lab, fn_spz, fn_spz_labeled, fn_model,
                   redshift_estimator_name='kNN', K=K, scale='none',
                   predict_residual=False, drop_wise=FEATURES[feat].get('drop_wise', False),
                   zlabel=ZLABELS[label], extra_features=FEATURES[feat]['extra_features'])
    specphotoz.combine_with_gaia_redshifts(fn_spz_labeled)
    specphotoz.combine_with_gaia_redshifts(fn_spz)
    print(f'done {name}')


def _align_spherex(tab):
    sx = Table.read(FN_SPHEREX, memmap=True)
    sx.keep_columns(['source_id', 'z_spherex', 'use_spherex_z'])
    return join_spherex(tab, sx)


def run_override(label):
    """Post-hoc override: z = z_spherex wherever use_spherex_z, else base kNN."""
    base_name = variant_name('base', label)
    ov_name = variant_name('override', label)

    fn_base = f'{DATA}/redshift_estimates/redshifts_spz_labeled_dr4_G20_{base_name}.fits'
    base = Table.read(fn_base, memmap=True)
    base = _align_spherex(base)
    z_base = np.asarray(base['redshift_spz'], dtype=float)
    zs = np.asarray(base['z_spherex'], dtype=float)
    us = np.asarray(base['use_spherex_z'], dtype=bool)
    base['redshift_spz'] = np.where(us & np.isfinite(zs), zs, z_base)
    base.remove_columns(['z_spherex', 'use_spherex_z',
                         'z_spherex_raw_feat', 'z_spherex_gated_feat'])
    fn_out = f'{DATA}/redshift_estimates/redshifts_spz_labeled_dr4_G20_{ov_name}.fits'
    base.write(fn_out, overwrite=True)
    print(f'wrote {fn_out}')

    fn_base_full = f'{DATA}/redshift_estimates/redshifts_spz_dr4_G20_{base_name}.fits'
    full = Table.read(fn_base_full, memmap=True)
    full = _align_spherex(full)
    z_base_f = np.asarray(full['redshift_spz'], dtype=float)
    zs_f = np.asarray(full['z_spherex'], dtype=float)
    us_f = np.asarray(full['use_spherex_z'], dtype=bool)
    full['redshift_spz'] = np.where(us_f & np.isfinite(zs_f), zs_f, z_base_f)
    full.remove_columns(['z_spherex', 'use_spherex_z',
                         'z_spherex_raw_feat', 'z_spherex_gated_feat'])
    fn_out_full = f'{DATA}/redshift_estimates/redshifts_spz_dr4_G20_{ov_name}.fits'
    full.write(fn_out_full, overwrite=True)
    print(f'wrote {fn_out_full}')


def agreement_blend(z_quaia, z_spherex, dz_min=0.05, dz_max=0.1):
    """Blend z_spherex toward z_quaia: use z_spherex where they agree
    (|dz|/(1+z) < dz_min), fall back to z_quaia where they disagree
    (> dz_max), linear in between.  Mirrors combine_with_gaia_redshifts."""
    dz = (z_spherex - z_quaia) / (1.0 + z_quaia)
    w = 1.0 - (np.abs(dz) - dz_min) / (dz_max - dz_min)
    w = np.clip(w, 0.0, 1.0)
    w = np.where(np.isfinite(z_spherex), w, 0.0)
    result = z_quaia + w * (z_spherex - z_quaia)
    # NaN z_spherex (no spectrum) -> fall back to z_quaia (avoids 0 * NaN = NaN)
    return np.where(np.isfinite(z_spherex), result, z_quaia)


def three_way(z_quaia, z_qsoc, z_spherex, thresh=0.05):
    """Three-estimate consensus vote anchored on z_quaia.

    a_q = |z_qsoc - z_quaia|/(1+z) < thresh ; a_s = same for z_spherex
      - a_q & ~a_s  -> z_qsoc     (qsoc agrees, spherex is the outlier)
      - a_s & ~a_q  -> z_spherex  (spherex agrees, qsoc is the outlier)
      - ~a_q & ~a_s -> z_quaia    (anchor agrees with neither)
      - a_q & a_s   -> whichever of z_spherex/z_qsoc is closer to z_quaia
    """
    a_q = np.abs(z_qsoc - z_quaia) / (1.0 + z_quaia) < thresh
    a_s = (np.abs(z_spherex - z_quaia) / (1.0 + z_quaia) < thresh) & np.isfinite(z_spherex)

    z_final = z_quaia.copy()
    z_final[a_q & ~a_s] = z_qsoc[a_q & ~a_s]
    z_final[a_s & ~a_q] = z_spherex[a_s & ~a_q]
    both = a_q & a_s
    use_sph = np.abs(z_spherex[both] - z_quaia[both]) < np.abs(z_qsoc[both] - z_quaia[both])
    z_final[both] = np.where(use_sph, z_spherex[both], z_qsoc[both])
    return z_final


def run_agree(label, fallback='base', dz_min=0.05, dz_max=0.1):
    """Agreement-gated blend: use z_spherex where it agrees with the fallback
    kNN z_quaia, else fall back to z_quaia (linear transition dz_min..dz_max)."""
    base_name = variant_name(fallback, label)
    ag_name = variant_name('agree' if fallback == 'base' else f'agree_{fallback}', label)

    fn_base = f'{DATA}/redshift_estimates/redshifts_spz_labeled_dr4_G20_{base_name}.fits'
    base = Table.read(fn_base, memmap=True)
    base = _align_spherex(base)
    z_base = np.asarray(base['redshift_spz'], dtype=float)
    zs = np.asarray(base['z_spherex'], dtype=float)
    base['redshift_spz'] = agreement_blend(z_base, zs, dz_min=dz_min, dz_max=dz_max)
    base.remove_columns(['z_spherex', 'use_spherex_z',
                         'z_spherex_raw_feat', 'z_spherex_gated_feat'])
    fn_out = f'{DATA}/redshift_estimates/redshifts_spz_labeled_dr4_G20_{ag_name}.fits'
    base.write(fn_out, overwrite=True)
    print(f'wrote {fn_out}')

    fn_base_full = f'{DATA}/redshift_estimates/redshifts_spz_dr4_G20_{base_name}.fits'
    full = Table.read(fn_base_full, memmap=True)
    full = _align_spherex(full)
    z_base_f = np.asarray(full['redshift_spz'], dtype=float)
    zs_f = np.asarray(full['z_spherex'], dtype=float)
    full['redshift_spz'] = agreement_blend(z_base_f, zs_f, dz_min=dz_min, dz_max=dz_max)
    full.remove_columns(['z_spherex', 'use_spherex_z',
                         'z_spherex_raw_feat', 'z_spherex_gated_feat'])
    fn_out_full = f'{DATA}/redshift_estimates/redshifts_spz_dr4_G20_{ag_name}.fits'
    full.write(fn_out_full, overwrite=True)
    print(f'wrote {fn_out_full}')


def run_consensus(label, fallback='raw'):
    """Three-way vote: z_qsoc vs z_spherex vs the (fallback) kNN z_quaia."""
    base_name = variant_name(fallback, label)
    c_name = variant_name('consensus', label)

    fn_base = f'{DATA}/redshift_estimates/redshifts_spz_labeled_dr4_G20_{base_name}.fits'
    base = Table.read(fn_base, memmap=True)
    base = _align_spherex(base)
    z_base = np.asarray(base['redshift_spz'], dtype=float)
    z_qsoc = np.asarray(base['redshift_qsoc'], dtype=float)
    zs = np.asarray(base['z_spherex'], dtype=float)
    base['redshift_spz'] = three_way(z_base, z_qsoc, zs)
    base.remove_columns(['z_spherex', 'use_spherex_z',
                         'z_spherex_raw_feat', 'z_spherex_gated_feat'])
    fn_out = f'{DATA}/redshift_estimates/redshifts_spz_labeled_dr4_G20_{c_name}.fits'
    base.write(fn_out, overwrite=True)
    print(f'wrote {fn_out}')

    fn_base_full = f'{DATA}/redshift_estimates/redshifts_spz_dr4_G20_{base_name}.fits'
    full = Table.read(fn_base_full, memmap=True)
    full = _align_spherex(full)
    z_base_f = np.asarray(full['redshift_spz'], dtype=float)
    z_qsoc_f = np.asarray(full['redshift_qsoc'], dtype=float)
    zs_f = np.asarray(full['z_spherex'], dtype=float)
    full['redshift_spz'] = three_way(z_base_f, z_qsoc_f, zs_f)
    full.remove_columns(['z_spherex', 'use_spherex_z',
                         'z_spherex_raw_feat', 'z_spherex_gated_feat'])
    fn_out_full = f'{DATA}/redshift_estimates/redshifts_spz_dr4_G20_{c_name}.fits'
    full.write(fn_out_full, overwrite=True)
    print(f'wrote {fn_out_full}')


def main(labels=('sdss', 'desi'), variants=None):
    os.makedirs(f'{DATA}/redshift_estimates', exist_ok=True)
    os.makedirs(f'{DATA}/redshift_models', exist_ok=True)

    fn_gaia = build_gaia_G20()

    if variants is None:
        variants = ['base', 'raw', 'rawflag', 'gated', 'raw_nowise', 'override', 'agree']

    for label in labels:
        fn_lab = build_labeled_G20(label)
        for feat in variants:
            if feat == 'override':
                run_override(label)
            elif feat == 'agree':
                run_agree(label, fallback='base')
            elif feat == 'agree_raw':
                run_agree(label, fallback='raw', dz_min=0.1, dz_max=0.15)
            elif feat == 'consensus':
                run_consensus(label, fallback='raw')
            else:
                run_variant(fn_lab, fn_gaia, label, feat)

    print('all done')


if __name__ == '__main__':
    import sys
    args = sys.argv[1:]
    if args and args[0] in ('sdss', 'desi'):
        labels = (args[0],)
        variants = args[1:] if len(args) > 1 else None
        main(labels=labels, variants=variants)
    else:
        main()
