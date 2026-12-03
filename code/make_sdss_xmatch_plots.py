import os

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from astropy.table import Table
from astropy.coordinates import SkyCoord
from astropy import units as u

"""
make_sdss_xmatch_plots.py

Sanity-check plots for the SDSS DR16Q x Gaia DR4 cross-match
(quasars_sdss_xgaiaall_dr4.fits), with the DR3 cross-match
(quasars_sdss_xgaia.csv) added for comparison.  Generates PNGs into
docs/plots/ and prints summary statistics.

Analogous to make_desi_xmatch_plots.py but for the SDSS spectroscopic
cross-match.
"""

DATA = '/scratch/users/kstoreyf/quaia2.0/data'
PLOTS = '/home/users/kstoreyf/quaia2.0/docs/plots'

FN_X = f'{DATA}/quasars_sdss_xgaiaall_dr4.fits'
FN_PARENT = f'{DATA}/quaia_parent_dr4-result.fits'

FN_X3 = '/home/users/kstoreyf/gaia-quasars-lss/data/quasars_sdss_xgaia.csv'
FN_PARENT3 = f'{DATA}/gaia_dr3_qso_candidates.fits'

# Plotting conventions: Gaia = black, DESI = orange (docs/PLOTTING.md).
# SDSS gets its own color; DR3 comparison line = blue.
GAIA = '#000000'
SDSS = '#2ca02c'
DR3 = '#1f77b4'


def merge_parent(xmatch, fn, zcol='redshift_qsoc'):
    """Merge a photometric redshift + phot_g_mean_mag from `fn` onto `xmatch`
    by source_id.  Returns z_phot, g_arr aligned to xmatch rows (NaN where
    unmatched)."""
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
    z_sdss = np.asarray(x['z_sdss'], dtype=float)
    ra = np.asarray(x['ra'], dtype=float)
    dec = np.asarray(x['dec'], dtype=float)
    ra_sdss = np.asarray(x['ra_sdss'], dtype=float)
    dec_sdss = np.asarray(x['dec_sdss'], dtype=float)
    sid = np.asarray(x['source_id'], dtype=np.int64)
    matched = ~np.ma.getmaskarray(x['source_id'])

    # separation between SDSS and Gaia positions (arcsec)
    sep = np.full(n, np.nan)
    if matched.any():
        c_sdss = SkyCoord(ra_sdss[matched] * u.deg, dec_sdss[matched] * u.deg)
        c_gaia = SkyCoord(ra[matched] * u.deg, dec[matched] * u.deg)
        sep[matched] = c_sdss.separation(c_gaia).arcsec

    n_match = matched.sum()
    print('summary:')
    print(f'  n_total = {n}')
    print(f'  n_matched = {n_match} ({n_match/n:.3f})')
    print(f'  sep median = {np.nanmedian(sep):.3f} arcsec, '
          f'max = {np.nanmax(sep):.3f} arcsec')

    # 1. separation histogram ---------------------------------------------
    fig, ax = plt.subplots(figsize=(7, 4))
    ax.hist(sep[matched], bins=100, log=True, histtype='step', color=SDSS,
            linewidth=1.5)
    ax.axvline(1.0, color='black', ls='--', lw=1)
    ax.set_xlabel('match separation (arcsec)')
    ax.set_ylabel('number of matches')
    ax.set_title(f'SDSS x Gaia DR4 separations (N = {n_match:,})')
    ax.text(0.98, 0.95, f'median = {np.nanmedian(sep):.3f}"',
            transform=ax.transAxes, ha='right', va='top')
    fig.tight_layout()
    fig.savefig(f'{PLOTS}/sdss_xmatch_separation.png', dpi=130)
    plt.close(fig)

    # merge parent columns -------------------------------------------------
    z_qsoc, g_arr = merge_parent(x, FN_PARENT)

    ok = matched & np.isfinite(z_qsoc) & np.isfinite(z_sdss)
    print(f'  objects with finite z_qsoc and z_sdss: {ok.sum()}')

    # 2. SDSS Z vs Gaia redshift_qsoc --------------------------------------
    fig, ax = plt.subplots(figsize=(6, 5.5))
    h = ax.hist2d(z_sdss[ok], z_qsoc[ok], bins=120,
                  range=[[0, 6], [0, 6]], cmap='Greens', cmin=1,
                  norm=matplotlib.colors.LogNorm())
    ax.plot([0, 6], [0, 6], color='black', lw=1, ls='--')
    ax.set_xlabel(r'SDSS $z$ (spectroscopic)', color=SDSS)
    ax.set_ylabel(r'Gaia $z_{\mathrm{qsoc}}$ (photometric)', color=GAIA)
    ax.set_title('Gaia candidate redshift vs SDSS z')
    ax.set_aspect('equal')
    fig.colorbar(h[3], ax=ax, label='log N')
    fig.tight_layout()
    fig.savefig(f'{PLOTS}/sdss_xmatch_z_compare.png', dpi=130)
    plt.close(fig)

    # 3. z residual histogram ----------------------------------------------
    dz = z_sdss - z_qsoc
    okdz = np.isfinite(dz)
    dz_clip = dz[okdz]
    lo, hi = np.percentile(dz_clip, [0.5, 99.5])
    print(f'  dz: median={np.median(dz_clip):.4f}, sigma={np.std(dz_clip):.4f}, '
          f'0.5-99.5%=[{lo:.3f},{hi:.3f}]')

    fig, ax = plt.subplots(figsize=(7, 4))
    ax.hist(dz_clip, bins=200, range=(-0.5, 0.5), histtype='step',
            color=SDSS, linewidth=1.5, log=True)
    ax.axvline(0, color='black', ls='--', lw=1)
    ax.set_xlabel(r'$z_{\mathrm{SDSS}} - z_{\mathrm{qsoc}}$')
    ax.set_ylabel('number of matches')
    ax.set_title('Redshift residual (spectroscopic - photometric)')
    fig.tight_layout()
    fig.savefig(f'{PLOTS}/sdss_xmatch_dz_hist.png', dpi=130)
    plt.close(fig)

    # 4. outlier fraction ---------------------------------------------------
    eta = np.abs(z_qsoc - z_sdss) / (1.0 + z_sdss)
    oketa = np.isfinite(eta)

    # DR3 comparison: the DR3 SDSS x Gaia CSV only carries the SDSS z, so merge
    # the DR3 redshift_qsoc from the DR3 candidates parent by source_id.
    x3 = Table.read(FN_X3)
    z_sdss3 = np.asarray(x3['z'], dtype=float)
    z_qsoc3, g_arr3 = merge_parent(x3, FN_PARENT3)
    eta3 = np.abs(z_qsoc3 - z_sdss3) / (1.0 + z_sdss3)
    oketa3 = np.isfinite(eta3)

    dz_threshs = [0.01, 0.1, 0.2]
    print('outlier fractions  eta = |z_phot - z_sdss| / (1 + z_sdss):')
    for t in dz_threshs:
        f4 = np.mean(eta[oketa] > t)
        f3 = np.mean(eta3[oketa3] > t)
        print(f'  threshold {t}: DR4 = {f4:.5f} ({np.sum(eta[oketa] > t)} / '
              f'{oketa.sum()}), DR3 = {f3:.5f} ({np.sum(eta3[oketa3] > t)} / '
              f'{oketa3.sum()})')

    # outlier fraction vs cumulative G limit
    okG = np.isfinite(eta) & np.isfinite(g_arr)
    okG3 = np.isfinite(eta3) & np.isfinite(g_arr3)
    G_maxs = np.round(np.arange(18.0, 21.01, 0.1), 1)
    lss = ['-', '--', ':']
    fig, ax = plt.subplots(figsize=(7, 4.5))
    for it, t in enumerate(dz_threshs):
        f4 = np.array([np.mean(eta[okG][g_arr[okG] < Gm] > t)
                       for Gm in G_maxs])
        f3 = np.array([np.mean(eta3[okG3][g_arr3[okG3] < Gm] > t)
                       for Gm in G_maxs])
        ax.plot(G_maxs, f4, color=SDSS, ls=lss[it], lw=2)
        ax.plot(G_maxs, f3, color=DR3, ls=lss[it], lw=2)
    ax.set_xlabel(r'$G_{\mathrm{max}}$')
    ax.set_ylabel('outlier fraction,\n'
                  rf'$f(|z-z_{{\mathrm{{SDSS}}}}|/(1+z_{{\mathrm{{SDSS}}}}))'
                  rf'>dz_{{\mathrm{{thresh}}}})$')
    ax.set_xlim(G_maxs.min(), G_maxs.max())
    ax.set_ylim(0.0, 0.5)
    ax.set_title('Outlier fraction vs cumulative G limit')

    sample_handles = [Line2D([], [], color=SDSS, lw=2, label='DR4'),
                      Line2D([], [], color=DR3, lw=2, label='DR3')]
    thresh_handles = [Line2D([], [], color='grey', ls=lss[it], lw=2,
                             label=rf'$dz_{{\mathrm{{thresh}}}}={t}$')
                      for it, t in enumerate(dz_threshs)]
    leg1 = ax.legend(handles=sample_handles, loc='upper left', frameon=False)
    ax.add_artist(leg1)
    ax.legend(handles=thresh_handles, loc='upper right', frameon=False)

    fig.tight_layout()
    fig.savefig(f'{PLOTS}/sdss_xmatch_outlier_fraction.png', dpi=130)
    plt.close(fig)

    # 5. sky footprint ------------------------------------------------------
    fig, ax = plt.subplots(figsize=(8, 4.5))
    h = ax.hist2d(ra_sdss[matched], dec_sdss[matched], bins=[720, 360],
                  range=[[0, 360], [-90, 90]], cmap='Greens', cmin=1,
                  norm=matplotlib.colors.LogNorm())
    ax.set_xlabel('RA (deg)')
    ax.set_ylabel('Dec (deg)')
    ax.set_title('SDSS quasars matched to Gaia on the sky')
    fig.colorbar(h[3], ax=ax, label='log N per pixel')
    fig.tight_layout()
    fig.savefig(f'{PLOTS}/sdss_xmatch_sky.png', dpi=130)
    plt.close(fig)

    print('done')


if __name__ == '__main__':
    main()
