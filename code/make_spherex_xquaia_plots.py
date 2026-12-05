import os

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
from matplotlib.lines import Line2D
from astropy.table import Table

"""
make_spherex_xquaia_plots.py

Plots comparing the SPHEREx template-scan redshifts against the Quaia 2.0
redshift for the G < 20.0 sample (quaia2.0_spherex_updated_redshifts.fits).

Generates PNGs into docs/plots/ and prints summary statistics.
"""

DATA = '/scratch/users/kstoreyf/quaia2.0/data'
PLOTS = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                     'docs', 'plots')

FN_SX = f'{DATA}/quaia2.0_spherex_updated_redshifts.fits'
FN_SX7 = f'{DATA}/quaia2.0_spherex_updated_redshifts_SNR7.fits'
FN_CAT = f'{DATA}/quaia2.0.0_G20.0.fits'

# Plotting conventions (docs/PLOTTING.md): Gaia = black, DESI = burnt orange.
# SPHEREx is an infrared mission; give it its own distinct color.
GAIA = '#000000'
SPHEREX = '#9c27b0'
GREY = '#999999'


def merge_gmag(sx, fn):
    """Merge phot_g_mean_mag from the catalog onto the spherex table by
    source_id, aligned to sx rows."""
    cat = Table.read(fn, memmap=True)
    sid = np.asarray(cat['source_id'], dtype=np.int64)
    g = np.asarray(cat['phot_g_mean_mag'], dtype=float)
    order = np.argsort(sid)
    sid, g = sid[order], g[order]
    idx = np.searchsorted(sid, np.asarray(sx['source_id'], dtype=np.int64))
    idx = np.clip(idx, 0, len(sid) - 1)
    g_out = g[idx].astype(float)
    g_out[sid[idx] != np.asarray(sx['source_id'], dtype=np.int64)] = np.nan
    return g_out


def main():
    os.makedirs(PLOTS, exist_ok=True)

    sx = Table.read(FN_SX, memmap=True)
    sx7 = Table.read(FN_SX7, memmap=True)

    zq = np.asarray(sx['z_quaia'], dtype=float)
    zs = np.asarray(sx['z_spherex'], dtype=float)
    use = np.asarray(sx['use_spherex_z'], dtype=bool)
    use7 = np.asarray(sx7['use_spherex_z'], dtype=bool)
    ra = np.asarray(sx['ra'], dtype=float)
    dec = np.asarray(sx['dec'], dtype=float)

    has = np.isfinite(zs)
    g = merge_gmag(sx, FN_CAT)

    n = len(sx)
    n_use = use.sum()
    n_use7 = use7.sum()

    print('summary:')
    print(f'  n_total          = {n}')
    print(f'  n_with_spectrum  = {has.sum()} (finite z_spherex)')
    print(f'  n_no_spectrum    = {(~has).sum()} (NaN z_spherex)')
    print(f'  use_spherex_z    = {n_use} ({n_use/n:.3f})  [main, SNR>=10]')
    print(f'  use_spherex_z    = {n_use7} ({n_use7/n:.3f})  [SNR7]')

    # 1. z_spherex vs z_quaia (2-D density) --------------------------------
    ok = has
    fig, ax = plt.subplots(figsize=(6, 5.5))
    h = ax.hist2d(zq[ok], zs[ok], bins=120, range=[[0, 6], [0, 6]],
                  cmap='Purples', cmin=1, norm=mcolors.LogNorm())
    ax.plot([0, 6], [0, 6], color='black', lw=1, ls='--')
    ax.set_xlabel(r'$z_{\mathrm{Quaia}}$ (photometric)', color=GAIA)
    ax.set_ylabel(r'$z_{\mathrm{SPHEREx}}$ (template scan)', color=SPHEREX)
    ax.set_title(rf'SPHEREx vs Quaia redshift ({has.sum():,} spectra)')
    ax.set_aspect('equal')
    fig.colorbar(h[3], ax=ax, label='log N')
    fig.tight_layout()
    fig.savefig(f'{PLOTS}/spherex_z_compare.png', dpi=130)
    plt.close(fig)

    # 1b. same, highlighting use_spherex_z --------------------------------
    fig, ax = plt.subplots(figsize=(6, 5.5))
    ax.scatter(zq[~use & has], zs[~use & has], s=0.5, color=GREY, alpha=0.25,
               rasterized=True, label='use_spherex_z = False')
    ax.scatter(zq[use], zs[use], s=0.5, color=SPHEREX, alpha=0.4,
               rasterized=True, label='use_spherex_z = True')
    ax.plot([0, 6], [0, 6], color='black', lw=1, ls='--')
    ax.set_xlabel(r'$z_{\mathrm{Quaia}}$ (photometric)', color=GAIA)
    ax.set_ylabel(r'$z_{\mathrm{SPHEREx}}$ (template scan)', color=SPHEREX)
    ax.set_xlim(0, 6)
    ax.set_ylim(0, 6)
    ax.set_title('SPHEREx vs Quaia redshift, flagged sources')
    ax.set_aspect('equal')
    ax.legend(loc='upper left', markerscale=6, frameon=False, fontsize=14)
    fig.tight_layout()
    fig.savefig(f'{PLOTS}/spherex_z_compare_flag.png', dpi=130)
    plt.close(fig)

    # 2. redshift difference histogram -------------------------------------
    eta = (zs - zq) / (1.0 + zq)
    eta_use = eta[use & has]
    eta_not = eta[~use & has]

    fig, ax = plt.subplots(figsize=(7, 4))
    bins = np.linspace(-1, 1, 201)
    ax.hist(eta_not, bins=bins, histtype='step', color=GREY, linewidth=1.5,
            label='use_spherex_z = False', log=True)
    ax.hist(eta_use, bins=bins, histtype='step', color=SPHEREX, linewidth=1.5,
            label='use_spherex_z = True', log=True)
    ax.axvline(0, color='black', ls='--', lw=1)
    ax.set_xlabel(r'$(z_{\mathrm{SPHEREx}} - z_{\mathrm{Quaia}}) / (1 + z_{\mathrm{Quaia}})$')
    ax.set_ylabel('number of spectra')
    ax.set_title('Redshift difference (SPHEREx - Quaia)')
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(f'{PLOTS}/spherex_dz_hist.png', dpi=130)
    plt.close(fig)

    # 3. redshift distributions --------------------------------------------
    fig, ax = plt.subplots(figsize=(7, 4))
    bins = np.linspace(0, 6, 61)
    ax.hist(zq, bins=bins, histtype='step', color=GAIA, linewidth=1.5,
            density=True, label=r'$z_{\mathrm{Quaia}}$ (all)')
    ax.hist(zs[use], bins=bins, histtype='step', color=SPHEREX, linewidth=1.5,
            density=True, label=r'$z_{\mathrm{SPHEREx}}$ (used)')
    ax.set_xlabel('redshift $z$')
    ax.set_ylabel('normalized counts')
    ax.set_title('Redshift distribution: Quaia vs SPHEREx')
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(f'{PLOTS}/spherex_zdist.png', dpi=130)
    plt.close(fig)

    # 4. sky map: fraction flagged per pixel --------------------------------
    nb = [360, 180]
    rng = [[0, 360], [-90, 90]]
    flagged, _, _ = np.histogram2d(ra, dec, bins=nb, range=rng,
                                   weights=use.astype(float))
    total, _, _ = np.histogram2d(ra, dec, bins=nb, range=rng)
    frac = np.zeros_like(flagged)
    frac[total > 0] = flagged[total > 0] / total[total > 0]
    frac[total == 0] = np.nan

    fig, ax = plt.subplots(figsize=(8, 4.5))
    im = ax.imshow(frac.T, origin='lower', extent=[0, 360, -90, 90],
                   aspect='auto', cmap='Purples', vmin=0, vmax=1)
    ax.set_xlabel('RA (deg)')
    ax.set_ylabel('Dec (deg)')
    ax.set_title(r'fraction of sources with use_spherex_z = True')
    fig.colorbar(im, ax=ax, label='fraction')
    fig.tight_layout()
    fig.savefig(f'{PLOTS}/spherex_use_sky.png', dpi=130)
    plt.close(fig)

    # 4b. G magnitude distribution: with vs without spectrum ----------------
    bins = np.linspace(13, 20, 71)
    fig, ax = plt.subplots(figsize=(7, 4.5))
    g_has = g[has & np.isfinite(g)]
    g_no = g[~has & np.isfinite(g)]
    g_all = g[np.isfinite(g)]
    ax.hist(g_all, bins=bins, histtype='step', color=GAIA, lw=2,
            density=False, label=f'Quaia G20.0 ({len(g_all):,})')
    ax.hist(g_has, bins=bins, histtype='step', color=SPHEREX, lw=2,
            density=False, label=f'with SPHEREx spectrum ({len(g_has):,})')
    ax.hist(g_no, bins=bins, histtype='step', color=GREY, lw=2,
            density=False, label=f'no SPHEREx spectrum ({len(g_no):,})')
    ax.set_xlabel(r'$G$ magnitude')
    ax.set_ylabel('number')
    ax.set_yscale('log')
    ax.set_title('G magnitude: with vs without SPHEREx spectrum')
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(f'{PLOTS}/spherex_G_dist.png', dpi=130)
    plt.close(fig)

    # 5. outlier fraction vs G magnitude limit ------------------------------
    eta_abs = np.abs(eta)
    okG = has & np.isfinite(g)
    dz_threshs = [0.01, 0.1, 0.2]
    lss = ['-', '--', ':']
    G_maxs = np.round(np.arange(18.0, 20.01, 0.25), 2)

    fig, ax = plt.subplots(figsize=(7, 4.5))
    for it, t in enumerate(dz_threshs):
        # only "used" sources are claimed to supersede quaia
        m = okG & use
        f = np.array([np.mean(eta_abs[m][g[m] < Gm] > t) for Gm in G_maxs])
        ax.plot(G_maxs, f, color=SPHEREX, ls=lss[it], lw=2)
    ax.set_xlabel(r'$G_{\mathrm{max}}$')
    ax.set_ylabel(r'outlier fraction, $|z_{\mathrm{SPHEREx}}-z_{\mathrm{Quaia}}|/(1+z_{\mathrm{Quaia}})$')
    ax.set_xlim(G_maxs.min(), G_maxs.max())
    ax.set_ylim(0.0, 0.5)
    ax.set_title('SPHEREx redshift outlier fraction vs cumulative G limit')
    thresh_handles = [Line2D([], [], color='grey', ls=lss[it], lw=2,
                             label=rf'$dz_{{\mathrm{{thresh}}}}={t}$')
                      for it, t in enumerate(dz_threshs)]
    ax.legend(handles=thresh_handles, loc='upper left', frameon=False)
    fig.tight_layout()
    fig.savefig(f'{PLOTS}/spherex_outlier_vs_G.png', dpi=130)
    plt.close(fig)

    print('done')


if __name__ == '__main__':
    main()
