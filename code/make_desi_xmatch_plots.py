import os

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from astropy.table import Table

"""
make_desi_xmatch_plots.py

Sanity-check plots for the DESI DR1 x Gaia DR4 quasar-candidate cross-match
(gaia_dr4_qso_candidates_xdesi.fits), with the DR3 cross-match
(gaia_dr3_qso_candidates_xdesi.fits) added for comparison.  Generates PNGs
into docs/plots/ and prints summary statistics to stdout.
"""

DATA = '/scratch/users/kstoreyf/quaia2.0/data'
PLOTS = '/home/users/kstoreyf/quaia2.0/docs/plots'

FN_X = f'{DATA}/gaia_dr4_qso_candidates_xdesi.fits'
FN_PARENT = f'{DATA}/quaia_parent_dr4-result.fits'

FN_X3 = f'{DATA}/gaia_dr3_qso_candidates_xdesi.fits'
FN_PARENT3 = f'{DATA}/gaia_dr3_qso_candidates.fits'

FN_XQ = f'{DATA}/quaia_G20.5_xdesi.fits'
FN_QUAIA = f'{DATA}/quaia_G20.5.fits'

# Plotting conventions (docs/PLOTTING.md): Gaia = black, DESI = burnt orange.
GAIA = '#000000'
DESI = '#cc5500'
DR3 = '#1f77b4'   # DR3 comparison line (blue)
QUAIA = '#808080'  # original Quaia (G < 20.5) line (grey)


def merge_parent(xmatch, fn, zcol='redshift_qsoc'):
    """Merge a photometric redshift column and phot_g_mean_mag from `fn` onto
    `xmatch` by source_id.  Returns z_phot, g_arr arrays aligned to xmatch
    rows (NaN where unmatched)."""
    parent = Table.read(fn, memmap=True)
    parent.keep_columns(['source_id', zcol, 'phot_g_mean_mag'])
    sid = np.asarray(parent['source_id'], dtype=np.int64)
    zq = np.asarray(parent[zcol], dtype=float)
    g = np.asarray(parent['phot_g_mean_mag'], dtype=float)
    if not np.all(np.diff(sid) >= 0):
        order = np.argsort(sid)
        sid, zq, g = sid[order], zq[order], g[order]
    idx = np.searchsorted(sid, np.asarray(xmatch['source_id'], dtype=np.int64))
    idx = np.clip(idx, 0, len(sid) - 1)
    bad = sid[idx] != np.asarray(xmatch['source_id'], dtype=np.int64)
    z_phot = zq[idx].astype(float)
    g_arr = g[idx].astype(float)
    z_phot[bad] = np.nan
    g_arr[bad] = np.nan
    return z_phot, g_arr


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
    z_qsoc, g_arr = merge_parent(x, FN_PARENT)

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

    # DR3 comparison
    x3 = Table.read(FN_X3)
    z_qsoc3, g_arr3 = merge_parent(x3, FN_PARENT3)
    z_desi3 = np.asarray(x3['desi_z'], dtype=float)
    eta3 = np.abs(z_qsoc3 - z_desi3) / (1.0 + z_desi3)
    oketa3 = np.isfinite(eta3)

    # Quaia (G < 20.5) comparison, using the specphotoz redshift
    xq = Table.read(FN_XQ)
    z_spz, g_arrq = merge_parent(xq, FN_QUAIA, zcol='redshift_spz')
    z_desiq = np.asarray(xq['desi_z'], dtype=float)
    etaq = np.abs(z_spz - z_desiq) / (1.0 + z_desiq)
    oketaq = np.isfinite(etaq)

    dz_threshs = [0.01, 0.1, 0.2]
    print('outlier fractions  eta = |z_phot - z_desi| / (1 + z_desi):')
    for t in dz_threshs:
        f4 = np.mean(eta[oketa] > t)
        f3 = np.mean(eta3[oketa3] > t)
        fq = np.mean(etaq[oketaq] > t)
        print(f'  threshold {t}: DR4 = {f4:.5f} '
              f'({np.sum(eta[oketa] > t)} / {oketa.sum()}), '
              f'DR3 = {f3:.5f} ({np.sum(eta3[oketa3] > t)} / {oketa3.sum()}), '
              f'Quaia = {fq:.5f} ({np.sum(etaq[oketaq] > t)} / {oketaq.sum()})')

    # outlier fraction vs cumulative G limit (following the sdss figures nb)
    okG = np.isfinite(eta) & np.isfinite(g_arr)
    okG3 = np.isfinite(eta3) & np.isfinite(g_arr3)
    okGq = np.isfinite(etaq) & np.isfinite(g_arrq)
    G_maxs = np.round(np.arange(18.0, 21.01, 0.1), 1)
    G_maxs_q = G_maxs[G_maxs <= 20.5]
    lss = ['-', '--', ':']
    fig, ax = plt.subplots(figsize=(7, 4.5))
    for it, t in enumerate(dz_threshs):
        f4 = np.array([np.mean(eta[okG][g_arr[okG] < Gm] > t)
                       for Gm in G_maxs])
        f3 = np.array([np.mean(eta3[okG3][g_arr3[okG3] < Gm] > t)
                       for Gm in G_maxs])
        fq = np.array([np.mean(etaq[okGq][g_arrq[okGq] < Gm] > t)
                       for Gm in G_maxs_q])
        ax.plot(G_maxs, f4, color=DESI, ls=lss[it], lw=2)
        ax.plot(G_maxs, f3, color=DR3, ls=lss[it], lw=2)
        ax.plot(G_maxs_q, fq, color=QUAIA, ls=lss[it], lw=2)
    ax.set_xlabel(r'$G_{\mathrm{max}}$')
    ax.set_ylabel('outlier fraction,\n'
                  rf'$f(|z-z_{{\mathrm{{DESI}}}}|/(1+z_{{\mathrm{{DESI}}}}))'
                  rf'>dz_{{\mathrm{{thresh}}}})$')
    ax.set_xlim(G_maxs.min(), G_maxs.max())
    ax.set_ylim(0.0, 0.5)
    ax.set_title('Outlier fraction vs cumulative G limit')

    sample_handles = [Line2D([], [], color=DESI, lw=2, label='DR4'),
                      Line2D([], [], color=DR3, lw=2, label='DR3'),
                      Line2D([], [], color=QUAIA, lw=2, label='Quaia')]
    thresh_handles = [Line2D([], [], color='grey', ls=lss[it], lw=2,
                             label=rf'$dz_{{\mathrm{{thresh}}}}={t}$')
                      for it, t in enumerate(dz_threshs)]
    leg1 = ax.legend(handles=sample_handles, loc='upper left', frameon=False)
    ax.add_artist(leg1)
    ax.legend(handles=thresh_handles, loc='upper right', frameon=False)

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
