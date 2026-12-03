import os

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from astropy.table import Table

"""
make_desi_xmatch_plots.py

Sanity-check plots for the DESI DR1 x Gaia DR4 quasar-candidate cross-match
(gaia_dr4_qso_candidates_xdesi.fits).  Generates PNGs into docs/plots/ and
prints summary statistics to stdout.
"""

DATA = '/scratch/users/kstoreyf/quaia2.0/data'
PLOTS = '/home/users/kstoreyf/quaia2.0/docs/plots'

FN_X = f'{DATA}/gaia_dr4_qso_candidates_xdesi.fits'
FN_PARENT = f'{DATA}/quaia_parent_dr4-result.fits'

# Plotting conventions (docs/PLOTTING.md): Gaia = black, DESI = burnt orange.
GAIA = '#000000'
DESI = '#cc5500'


def load_parent():
    parent = Table.read(FN_PARENT, memmap=True)
    parent.keep_columns(['source_id', 'redshift_qsoc', 'phot_g_mean_mag'])
    sid = np.asarray(parent['source_id'], dtype=np.int64)
    zq = np.asarray(parent['redshift_qsoc'], dtype=float)
    g = np.asarray(parent['phot_g_mean_mag'], dtype=float)
    if not np.all(np.diff(sid) >= 0):
        order = np.argsort(sid)
        sid, zq, g = sid[order], zq[order], g[order]
    return sid, zq, g


def main():
    os.makedirs(PLOTS, exist_ok=True)

    x = Table.read(FN_X)
    n = len(x)
    sep = np.asarray(x['sep_arcsec'], dtype=float)
    z_desi = np.asarray(x['desi_z'], dtype=float)
    zwarn = np.asarray(x['desi_zwarn'], dtype=int)
    nmatch = np.asarray(x['n_match'], dtype=int)
    spectype = np.asarray(x['desi_spectype']).astype('U6')
    ra = np.asarray(x['ra'], dtype=float)
    dec = np.asarray(x['dec'], dtype=float)

    # summary stats ---------------------------------------------------------
    stats = {
        'n_matches': n,
        'sep_median_arcsec': np.median(sep),
        'sep_max_arcsec': sep.max(),
        'frac_multi_match': (nmatch > 1).mean(),
        'frac_zwarn0': (zwarn == 0).mean(),
        'frac_qso': (spectype == 'QSO').mean(),
        'frac_galaxy': (spectype == 'GALAXY').mean(),
        'frac_star': (spectype == 'STAR').mean(),
    }
    for k, v in stats.items():
        print(f'{k} = {v}')

    # 1. separation histogram ---------------------------------------------
    fig, ax = plt.subplots(figsize=(7, 4))
    ax.hist(sep, bins=100, log=True, histtype='step', color=DESI,
            linewidth=1.5)
    ax.axvline(1.0, color='black', ls='--', lw=1)
    ax.set_xlabel('match separation (arcsec)')
    ax.set_ylabel('number of matches')
    ax.set_title(f'DESI x Gaia DR4 candidate separations (N = {n:,})')
    ax.text(0.98, 0.95, f'median = {np.median(sep):.2e}\"',
            transform=ax.transAxes, ha='right', va='top')
    fig.tight_layout()
    fig.savefig(f'{PLOTS}/desi_xmatch_separation.png', dpi=130)
    plt.close(fig)

    # merge parent columns --------------------------------------------------
    sid, zq, gmag = load_parent()
    idx = np.searchsorted(sid, np.asarray(x['source_id'], dtype=np.int64))
    idx = np.clip(idx, 0, len(sid) - 1)
    z_qsoc = zq[idx].astype(float)
    g_arr = gmag[idx].astype(float)
    bad = sid[idx] != np.asarray(x['source_id'], dtype=np.int64)
    z_qsoc[bad] = np.nan
    g_arr[bad] = np.nan

    ok = np.isfinite(z_qsoc) & np.isfinite(z_desi)
    print(f'objects with finite z_qsoc and z_desi: {ok.sum()}')

    # 2. DESI Z vs Gaia redshift_qsoc --------------------------------------
    fig, ax = plt.subplots(figsize=(6, 5.5))
    h = ax.hist2d(z_desi[ok], z_qsoc[ok], bins=120,
                  range=[[0, 5], [0, 5]], cmap='Oranges', cmin=1,
                  norm=matplotlib.colors.LogNorm())
    ax.plot([0, 5], [0, 5], color='black', lw=1, ls='--')
    ax.set_xlabel(r'DESI $z$ (spectroscopic)', color=DESI)
    ax.set_ylabel(r'Gaia $z_{\mathrm{qsoc}}$ (photometric)', color=GAIA)
    ax.set_title('Gaia candidate redshift vs DESI z')
    ax.set_aspect('equal')
    fig.colorbar(h[3], ax=ax, label='log N')
    fig.tight_layout()
    fig.savefig(f'{PLOTS}/desi_xmatch_z_compare.png', dpi=130)
    plt.close(fig)

    # 3. z residual histogram ----------------------------------------------
    dz = z_desi - z_qsoc
    okdz = np.isfinite(dz)
    dz_clip = dz[okdz]
    lo, hi = np.percentile(dz_clip, [0.5, 99.5])
    print(f'dz: median={np.median(dz_clip):.4f}, '
          f'sigma={np.std(dz_clip):.4f}, 0.5-99.5%=[{lo:.3f},{hi:.3f}]')

    fig, ax = plt.subplots(figsize=(7, 4))
    ax.hist(dz_clip, bins=200, range=(-0.5, 0.5), histtype='step',
            color=DESI, linewidth=1.5, log=True)
    ax.axvline(0, color='black', ls='--', lw=1)
    ax.set_xlabel(r'$z_{\mathrm{DESI}} - z_{\mathrm{qsoc}}$')
    ax.set_ylabel('number of matches')
    ax.set_title('Redshift residual (spectroscopic - photometric)')
    fig.tight_layout()
    fig.savefig(f'{PLOTS}/desi_xmatch_dz_hist.png', dpi=130)
    plt.close(fig)

    # 3b. wide residual histogram (full residual range) --------------------
    fig, ax = plt.subplots(figsize=(7, 4))
    ax.hist(dz_clip, bins=400, histtype='step', color=DESI, linewidth=1.5,
            log=True)
    ax.axvline(0, color='black', ls='--', lw=1)
    ax.set_xlabel(r'$z_{\mathrm{DESI}} - z_{\mathrm{qsoc}}$')
    ax.set_ylabel('number of matches')
    ax.set_title('Redshift residual (wide range)')
    fig.tight_layout()
    fig.savefig(f'{PLOTS}/desi_xmatch_dz_hist_wide.png', dpi=130)
    plt.close(fig)

    # 4. outlier fraction ---------------------------------------------------
    # Standard photo-z outlier metric: eta = |z_phot - z_spec| / (1 + z_spec)
    eta = np.abs(z_qsoc - z_desi) / (1.0 + z_desi)
    oketa = np.isfinite(eta)
    dz_threshs = [0.01, 0.1, 0.2]
    print('outlier fractions  eta = |z_qsoc - z_desi| / (1 + z_desi):')
    for t in dz_threshs:
        f = np.mean(eta[oketa] > t)
        print(f'  threshold {t}: f_outlier = {f:.5f} '
              f'({np.sum(eta[oketa] > t)} / {oketa.sum()})')

    # outlier fraction vs cumulative G limit (following the sdss figures nb)
    okG = np.isfinite(eta) & np.isfinite(g_arr)
    G_lo, G_hi = np.percentile(g_arr[okG], [0.5, 99.5])
    G_maxs = np.arange(18.0, 21.01, 0.1)
    lss = ['-', '--', ':']
    fig, ax = plt.subplots(figsize=(7, 4.5))
    for it, t in enumerate(dz_threshs):
        f_out = np.array([np.mean(eta[okG][g_arr[okG] < Gm] > t)
                          for Gm in G_maxs])
        ax.plot(G_maxs, f_out, color=DESI, ls=lss[it], lw=2,
                label=rf'$dz_{{\mathrm{{thresh}}}}={t}$')
    ax.set_xlabel(r'$G_{\mathrm{max}}$')
    ax.set_ylabel('outlier fraction,\n'
                  rf'$f(|z-z_{{\mathrm{{DESI}}}}|/(1+z_{{\mathrm{{DESI}}}}))'
                  rf'>dz_{{\mathrm{{thresh}}}})$')
    ax.set_xlim(G_maxs.min(), G_maxs.max())
    ax.set_ylim(0.0, 0.5)
    ax.legend(frameon=False)
    ax.set_title('Outlier fraction vs cumulative G limit')
    fig.tight_layout()
    fig.savefig(f'{PLOTS}/desi_xmatch_outlier_fraction.png', dpi=130)
    plt.close(fig)

    # 5. sky footprint ------------------------------------------------------
    fig, ax = plt.subplots(figsize=(8, 4.5))
    h = ax.hist2d(ra, dec, bins=[720, 360], range=[[0, 360], [-90, 90]],
                  cmap='Oranges', cmin=1, norm=matplotlib.colors.LogNorm())
    ax.set_xlabel('RA (deg)')
    ax.set_ylabel('Dec (deg)')
    ax.set_title('Matched candidates on the sky')
    fig.colorbar(h[3], ax=ax, label='log N per pixel')
    fig.tight_layout()
    fig.savefig(f'{PLOTS}/desi_xmatch_sky.png', dpi=130)
    plt.close(fig)

    print('done')


if __name__ == '__main__':
    main()
