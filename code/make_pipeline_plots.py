import os

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from astropy.table import Table

import utils

"""
make_pipeline_plots.py

Figures for the SDSS-independent parts of the paper, following
notebooks/2023-10-08_paper_figures.ipynb ("Catalog properties" and the
superset row of "Decontamination").  Built from gaia_candidates_superset.fits
(the G<20.6, finite-photometry/redshift/W1/W2 sample with colors).

Figures:
  1. sky density (HEALPix)
  2. redshift distribution (redshift_qsoc; superset vs all candidates)
  3. G-magnitude distribution
  4. color-color (g_w1 vs w1_w2 ; bp_g vs g_rp)

Blocked (SDSS): redshift_spz, SDSS labels, decontamination cuts,
selection-function maps.
"""

DATA = '/scratch/users/kstoreyf/quaia2.0/data'
PLOTS = '/home/users/kstoreyf/quaia2.0/docs/plots'

FN_SUP = f'{DATA}/gaia_candidates_superset.fits'
FN_PARENT = f'{DATA}/quaia_parent_dr4-result.fits'

GAIA = '#000000'
GREY = '#888888'


def main():
    os.makedirs(PLOTS, exist_ok=True)

    sup = Table.read(FN_SUP, memmap=True)
    cols = ['ra', 'dec', 'phot_g_mean_mag', 'redshift_qsoc',
            'g_w1', 'w1_w2', 'bp_g', 'g_rp']
    sup.keep_columns(cols)
    print(f'superset: {len(sup)}', flush=True)

    parent = Table.read(FN_PARENT, memmap=True)
    parent.keep_columns(['ra', 'dec', 'phot_g_mean_mag', 'redshift_qsoc'])
    print(f'all candidates: {len(parent)}', flush=True)

    # 1. sky density (HEALPix) ---------------------------------------------
    import healpy as hp
    NSIDE = 64
    npix = hp.nside2npix(NSIDE)

    def ndens(ra, dec):
        m = np.zeros(npix)
        pix = hp.ang2pix(NSIDE, ra, dec, lonlat=True)
        counts = np.bincount(pix, minlength=npix)
        m = counts / hp.nside2pixarea(NSIDE, degrees=True)
        return m

    map_sup = ndens(np.asarray(sup['ra']), np.asarray(sup['dec']))
    fig = plt.figure(figsize=(3.6, 2.0))
    hp.mollview(map_sup, fig=fig, coord=['C', 'G'], cmap='magma',
                norm='log', title=f'Catalog superset (N = {len(sup):,})',
                unit='deg$^{-2}$', min=np.percentile(map_sup[map_sup > 0], 5),
                max=map_sup.max())
    fig.savefig(f'{PLOTS}/pipeline_superset_skydensity.png', dpi=130,
                bbox_inches='tight')
    plt.close(fig)

    # 2. redshift distribution ---------------------------------------------
    fig, ax = plt.subplots(figsize=(8, 5))
    z_bins = np.linspace(0, 6.5, 100)
    z_sup = np.asarray(sup['redshift_qsoc'])
    z_all = np.asarray(parent['redshift_qsoc'])
    ax.hist(z_sup[np.isfinite(z_sup)], bins=z_bins, histtype='step',
            density=True, color=GAIA, lw=2, label='superset (G<20.6)')
    ax.hist(z_all[np.isfinite(z_all)], bins=z_bins, histtype='step',
            density=True, color=GREY, lw=1.5, label='all candidates')
    ax.set_xlabel(r'$z_{\mathrm{qsoc}}$')
    ax.set_ylabel('normalized counts')
    ax.set_title('Redshift distribution')
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(f'{PLOTS}/pipeline_redshift_dist.png', dpi=130)
    plt.close(fig)

    # 3. G distribution ----------------------------------------------------
    fig, ax = plt.subplots(figsize=(8, 5))
    G_bins = np.arange(5, 22.5 + 0.25, 0.25)
    g_sup = np.asarray(sup['phot_g_mean_mag'])
    g_all = np.asarray(parent['phot_g_mean_mag'])
    ax.hist(g_sup[np.isfinite(g_sup)], bins=G_bins, histtype='step',
            color=GAIA, lw=2, label='superset (G<20.6)')
    ax.hist(g_all[np.isfinite(g_all)], bins=G_bins, histtype='step',
            color=GREY, lw=1.5, label='all candidates')
    ax.set_yscale('log')
    ax.set_xlabel(r'$G$ magnitude')
    ax.set_ylabel('number per 0.25 mag bin')
    ax.set_xlim(5, 22.5)
    ax.set_title('G-magnitude distribution')
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(f'{PLOTS}/pipeline_gmag_dist.png', dpi=130)
    plt.close(fig)

    # 4. color-color -------------------------------------------------------
    fig, axarr = plt.subplots(1, 2, figsize=(12, 5))
    g_w1 = np.asarray(sup['g_w1'])
    w1_w2 = np.asarray(sup['w1_w2'])
    bp_g = np.asarray(sup['bp_g'])
    g_rp = np.asarray(sup['g_rp'])
    ok = (np.isfinite(g_w1) & np.isfinite(w1_w2)
          & np.isfinite(bp_g) & np.isfinite(g_rp))

    cmap_hist = utils.shiftedColorMap(matplotlib.cm.inferno_r, start=0.1,
                                      midpoint=0.55, stop=1.0)

    h0 = axarr[0].hist2d(g_w1[ok], w1_w2[ok], bins=(200, 200), cmin=1,
                         norm='log', cmap=cmap_hist)
    axarr[0].set_xlabel(r'$G - W1$')
    axarr[0].set_ylabel(r'$W1 - W2$')
    axarr[0].set_xlim(-1, 9)
    axarr[0].set_ylim(-1, 2)

    h1 = axarr[1].hist2d(bp_g[ok], g_rp[ok], bins=(200, 200), cmin=1,
                         norm='log', cmap=cmap_hist)
    axarr[1].set_xlabel(r'$G_{\mathrm{BP}} - G$')
    axarr[1].set_ylabel(r'$G - G_{\mathrm{RP}}$')
    axarr[1].set_xlim(-4, 3)
    axarr[1].set_ylim(-1, 6)

    fig.colorbar(h0[3], ax=axarr[0], label='log N')
    fig.colorbar(h1[3], ax=axarr[1], label='log N')
    fig.suptitle('Gaia-unWISE superset', fontsize=14)
    fig.tight_layout()
    fig.savefig(f'{PLOTS}/pipeline_colorcolor.png', dpi=130)
    plt.close(fig)

    print('done', flush=True)


if __name__ == '__main__':
    main()
