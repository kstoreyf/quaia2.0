import os

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from astropy.table import Table

import utils

"""
make_redshift_plots.py

Paper-style redshift-estimation figures, reproducing the redshift block of
notebooks/2023-10-08_paper_figures.ipynb (cells 74-80) with the DR4 data, with
the two z-vs-SDSS panels placed side by side.  Also prints the outlier
fraction table (DR4 vs DR3) for G<20 and G<20.5.
"""

DATA = '/scratch/users/kstoreyf/quaia2.0/data'
PLOTS = '/home/users/kstoreyf/quaia2.0/docs/plots'
DR3 = '/home/users/kstoreyf/gaia-quasars-lss/data'

FN_SPZ_LABELED = f'{DATA}/redshift_estimates/redshifts_spz_labeled_dr4_kNN_K27_std.fits'
FN_SPZ_LABELED_DR3 = f'{DR3}/redshift_estimates/redshifts_spz_labeled_kNN_K27_std.fits'

abbrv_catalog = 'Quaia'
name_zgaia = r'\emph{Gaia} redshift'
abbrv_zgaia = 'z_\\mathrm{Gaia}'
name_zsdss = r'\emph{SDSS} redshift'
abbrv_zsdss = 'z_\\mathrm{SDSS}'
name_zspz = f'{abbrv_catalog} redshift'
abbrv_zspz = f'z_\\mathrm{{{abbrv_catalog}}}'

cmap_hist = utils.shiftedColorMap(matplotlib.cm.inferno_r, start=0.1,
                                  midpoint=0.55, stop=1.0)
color_gaia = 'purple'
G_hi = 20.5
G_lo = 20.0


def outlier_fractions(tab, G_limits, dz_threshs):
    """Return {G: {thresh: frac}} of outlier fraction |dz|/(1+z) > thresh."""
    i_train, i_valid, i_test = utils.split_train_val_test(
        tab['rand_ints'], frac_train=0.7, frac_val=0.15, frac_test=0.15)
    z_sdss = tab['z_sdss'][i_test]
    z_spz = tab['redshift_spz'][i_test]
    G = tab['phot_g_mean_mag'][i_test]
    dz = (z_spz - z_sdss) / (1 + z_sdss)
    out = {}
    for Gl in G_limits:
        sel = G < Gl
        out[Gl] = {t: float(np.mean(np.abs(dz[sel]) > t)) for t in dz_threshs}
    return out


def main():
    os.makedirs(PLOTS, exist_ok=True)

    tab = Table.read(FN_SPZ_LABELED)
    print(f'N labeled (DR4) = {len(tab)}')

    i_train, i_valid, i_test = utils.split_train_val_test(
        tab['rand_ints'], frac_train=0.7, frac_val=0.15, frac_test=0.15)

    idx_Glo_test = tab['phot_g_mean_mag'][i_test] < G_lo
    idx_Ghi_test = tab['phot_g_mean_mag'][i_test] < G_hi

    z_sdss_test = tab['z_sdss'][i_test]
    z_spzraw_test = tab['redshift_spz_raw'][i_test]
    z_spz_test = tab['redshift_spz'][i_test]
    z_gaia_test = tab['redshift_qsoc'][i_test]

    dz_spzraw_test = (z_spzraw_test - z_sdss_test) / (1 + z_sdss_test)
    dz_spz_test = (z_spz_test - z_sdss_test) / (1 + z_sdss_test)
    dz_gaia_test = (z_gaia_test - z_sdss_test) / (1 + z_sdss_test)

    z_bins = np.linspace(0, np.max(z_gaia_test), 200)

    # 1. z scatter, side by side (G < 20.5) --------------------------------
    panels = [(z_gaia_test, dz_gaia_test, name_zgaia, abbrv_zgaia),
              (z_spz_test, dz_spz_test, name_zspz, abbrv_zspz)]
    fig, axarr = plt.subplots(1, 2, figsize=(16, 6.5))
    for ax, (z_arr, dz_arr, z_name, abbrv_z) in zip(axarr, panels):
        h = ax.hist2d(z_sdss_test[idx_Ghi_test], z_arr[idx_Ghi_test],
                      bins=z_bins, cmap=cmap_hist,
                      norm=matplotlib.colors.LogNorm(vmin=1, vmax=3e2))
        cb = fig.colorbar(h[3], ax=ax, extend='max')
        cb.set_label('number per bin', fontsize=16)
        cb.ax.tick_params(labelsize=14)
        ax.plot(z_bins, z_bins, color='grey', lw=0.5)

        mean = np.mean(np.abs(dz_arr))
        p16 = np.percentile(dz_arr, 16)
        p84 = np.percentile(dz_arr, 84)
        sigma = 0.5 * (p84 - p16)
        text = (rf'mean $|\Delta z/(1+z)|$: {mean:.2f}' + '\n'
                + rf'$\sigma_{{68}}$ $|\Delta z/(1+z)|$: {sigma:.2f} ')
        ax.text(2.8, 5.2, text, fontsize=20)

        ax.set_xlabel(rf'${abbrv_zsdss}$, {name_zsdss}', fontsize=22)
        ax.set_ylabel(rf'${abbrv_z}$, {z_name}', fontsize=22)
        ax.tick_params(axis='both', which='major', labelsize=16)
    fig.tight_layout()
    fig.savefig(f'{PLOTS}/redshift_zscatter_sidebyside.png', bbox_inches='tight')
    plt.close(fig)

    # 2. cumulative |dz| error (G < 20.0) ----------------------------------
    dz_bins_log = np.logspace(-4, np.log10(2), 50)

    fig, ax = plt.subplots(figsize=(7, 5))
    ax.set_title(rf'$G<{G_lo}$', fontsize=24)
    lw = 1.5
    ax.hist(abs(dz_spzraw_test[idx_Glo_test]), bins=dz_bins_log,
            histtype='step', cumulative=True, density=True, lw=lw,
            color='grey', label=r'$z=z_\mathrm{kNN}$')
    ax.hist(abs(dz_gaia_test[idx_Glo_test]), bins=dz_bins_log,
            histtype='step', cumulative=True, density=True, lw=lw,
            color=color_gaia, label=rf'$z={abbrv_zgaia}$')
    ax.hist(abs(dz_spz_test[idx_Glo_test]), bins=dz_bins_log,
            histtype='step', cumulative=True, density=True, lw=2,
            color='k', label=rf'$z={abbrv_zspz}$')
    ax.set_xlabel(rf'$|z-{abbrv_zsdss}|/(1+{abbrv_zsdss})$')
    ax.set_ylabel(rf'$p < |z-{abbrv_zsdss}|/(1+{abbrv_zsdss})$')
    ax.set_xscale('log')
    ax.set_xlim(1e-4, 2)
    ax.set_ylim(0, 1)
    ax.legend(loc='lower right')
    fig.tight_layout()
    fig.savefig(f'{PLOTS}/redshift_error_cumulative.png', bbox_inches='tight')
    plt.close(fig)

    # 3. outlier fraction vs G ---------------------------------------------
    fig, ax = plt.subplots(figsize=(8, 6))
    G_arr = tab['phot_g_mean_mag'][i_test]
    G_maxs = np.arange(18.0, 20.501, 0.1)

    dz_threshs = [0.01, 0.1, 0.2]
    lss = ['--', (5, (10, 3)), '-']
    for iz, dz_thresh in enumerate(dz_threshs):
        n_insample = np.empty(len(G_maxs), dtype=int)
        f_outliers_spz = np.empty(len(G_maxs))
        f_outliers_gaia = np.empty(len(G_maxs))
        for i in range(len(G_maxs)):
            i_insample = G_arr < G_maxs[i]
            n_insample[i] = np.sum(i_insample)
            f_outliers_spz[i] = np.sum(np.abs(dz_spz_test[i_insample]) > dz_thresh) / n_insample[i]
            f_outliers_gaia[i] = np.sum(np.abs(dz_gaia_test[i_insample]) > dz_thresh) / n_insample[i]
        ax.plot(G_maxs, f_outliers_spz, color='k', alpha=1, ls=lss[iz], lw=2,
                label=fr'$dz_\mathrm{{thresh}}={dz_thresh}$')
        ax.plot(G_maxs, f_outliers_gaia, color=color_gaia, alpha=1, ls=lss[iz], lw=1)

    ax.set_xlabel('maximum G cut')
    ax.set_ylabel('outlier fraction,\n'
                  rf'$f(|z-{abbrv_zsdss}|/(1+{abbrv_zsdss}))>dz_\mathrm{{thresh}})$')
    ax.set_ylim(0, 0.25)
    ax.set_xlim(np.min(G_maxs), np.max(G_maxs))

    handles, labels = ax.get_legend_handles_labels()
    line_spz = Line2D([], [], color='k', lw=2)
    line_gaia = Line2D([], [], color=color_gaia, lw=1)
    handles.extend([line_spz, line_gaia])
    labels.extend([f'$z={abbrv_zspz}$', f'$z={abbrv_zgaia}$'])
    ax.legend(handles, labels, ncol=2)
    ax.axvline(20.0, color='grey', lw=0.8)
    fig.tight_layout()
    fig.savefig(f'{PLOTS}/redshift_outliers_vs_Gmax.png', bbox_inches='tight')
    plt.close(fig)

    # 4. outlier fraction table (DR4 vs DR3) -------------------------------
    dz_threshs = [0.01, 0.1, 0.2]
    G_limits = [20.0, 20.5]
    dr4 = outlier_fractions(tab, G_limits, dz_threshs)
    print(f'\nDR4 (N_test={np.sum(i_test)}):')
    tab3 = Table.read(FN_SPZ_LABELED_DR3)
    dr3 = outlier_fractions(tab3, G_limits, dz_threshs)
    print(f'DR3 (N={len(tab3)}):')

    print('\nthreshold | G<20 (DR4 / DR3) | G<20.5 (DR4 / DR3)')
    for t in dz_threshs:
        print(f'  {t:>5}   | {dr4[20.0][t]*100:5.1f}% / {dr3[20.0][t]*100:5.1f}%  '
              f'| {dr4[20.5][t]*100:5.1f}% / {dr3[20.5][t]*100:5.1f}%')

    print('done')


if __name__ == '__main__':
    main()
