import os

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.lines as mlines
from astropy.table import Table

import utils

"""
make_decontamination_plots.py

Decontamination figures for the DR4 pipeline, reproduced from the latest
paper-figures notebook (``notebooks/2023-10-08_paper_figures.ipynb``,
"Decontamination" section).  The ``plot_color_cuts`` and
``color_color_plot_row`` helpers are copied verbatim from that notebook; only
the file paths and the (non-masked) unWISE column handling are adapted to DR4.

Figures:
  1. ``decontam_color_color.png`` -- 3-row x 2-col color-color (the notebook's
     ``color_color.png``): "Labeled sources", "Labeled sources x superset",
     "superset" rows, with density histograms, labeled scatter, and the DR4
     color cuts overlaid.
  2. ``decontam_clean_skydensity.png`` -- sky density of the clean sample.
"""

DATA = '/scratch/users/kstoreyf/quaia2.0/data'
PLOTS = '/home/users/kstoreyf/quaia2.0/docs/plots'

FN_LABELED = f'{DATA}/labeled_superset_dr4.fits'
FN_CUTS = f'{DATA}/color_cuts_dr4.txt'
FN_CLEAN = f'{DATA}/gaia_candidates_clean_dr4.fits'
FN_SUP = f'{DATA}/gaia_candidates_superset.fits'

abbrv_catalog = 'Quaia'

rng = np.random.default_rng(seed=42)

cmap_blues = utils.shiftedColorMap(matplotlib.cm.Blues, start=0.2,
                                    midpoint=0.6, stop=1.0)
cmap_hist = utils.shiftedColorMap(matplotlib.cm.inferno_r, start=0.1,
                                  midpoint=0.55, stop=1.0)

# color cuts (DR4)
cuts = np.genfromtxt(FN_CUTS, delimiter=',', names=True)
cut_names = cuts.dtype.names

# color limits / bins (notebook cell 62)
g_w1_lim = (-1, 9)
w1_w2_lim = (-1, 2)
bp_g_lim = (-4, 3)
g_rp_lim = (-1, 6)

bins_g_w1 = np.linspace(*g_w1_lim, 100)
bins_w1_w2 = np.linspace(*w1_w2_lim, 100)
bins_bp_g = np.linspace(*bp_g_lim, 100)
bins_g_rp = np.linspace(*g_rp_lim, 100)


def plot_color_cuts(ax, cuts, cut_names, x_color_name, y_color_name, xlim, ylim,
                    x_orders=None, y_orders=None, zorder=100):
    i_x, i_y = None, None
    if x_color_name in cut_names:
        i_x = cut_names.index(x_color_name)
    if y_color_name in cut_names:
        i_y = cut_names.index(y_color_name)

    color = 'k'
    cuts_toplot = []
    x_orders_toplot = []
    y_orders_toplot = []
    for i, cut_full in enumerate(cuts):
        if i_x is None and i_y is None:
            continue

        intercept = cut_full[cut_names.index('intercept')]
        cut = [cut_full[i_x], cut_full[i_y], intercept]

        if i_y is None:
            cut[1] = 0
        if i_x is None:
            cut[0] = 0
        if cut[0] == 0 and cut[1] == 0:
            continue

        cuts_toplot.append(cut)
        x_orders_toplot.append(x_orders[i])
        y_orders_toplot.append(y_orders[i])

    xlims = [list(xlim) for _ in range(len(cuts_toplot))]
    ylims = [list(ylim) for _ in range(len(cuts_toplot))]

    for ix in range(len(x_orders_toplot) - 1):
        i, j = x_orders_toplot.index(ix), x_orders_toplot.index(ix + 1)
        cut_0, cut_1 = cuts_toplot[i], cuts_toplot[j]
        x_eq = (cut_0[2] * cut_1[1] - cut_1[2] * cut_0[1]) / \
               (cut_0[0] * cut_1[1] - cut_1[0] * cut_0[1])
        xlims[i][1] = x_eq
        xlims[j][0] = x_eq

    for iy in range(len(y_orders_toplot) - 1):
        i, j = y_orders_toplot.index(iy), y_orders_toplot.index(iy + 1)
        cut_0, cut_1 = cuts_toplot[i], cuts_toplot[j]
        y_eq = (cut_0[2] * cut_1[0] - cut_1[2] * cut_0[0]) / \
               (cut_0[1] * cut_1[0] - cut_1[1] * cut_0[0])
        ylims[i][1] = y_eq
        ylims[j][0] = y_eq

    xx_fill = []
    yy_fill_max = []
    lw = 1
    alpha = 1
    color = 'k'
    for i, cut in enumerate(cuts_toplot):
        xx = np.array(xlims[i])
        yy = np.array(ylims[i])

        tol = 1e-8

        if abs(cut[0]) < tol:
            ax.hlines(cut[2], xmin=xx[0], xmax=xx[1], color=color, lw=lw,
                      zorder=zorder, alpha=alpha)
            xx_fill.extend(xx)
            yy_fill_max.extend([cut[2], cut[2]])
        elif abs(cut[1]) < tol:
            ax.vlines(cut[2], *yy, color=color, lw=lw, zorder=zorder,
                      alpha=alpha)
            xx_fill.extend([xlim[0], cut[2]])
            yy_fill_max.extend([ylim[1], ylim[1]])
        else:
            xcut = (cut[2] - cut[1] * yy) / cut[0]
            ax.plot(xcut, yy, color=color, lw=lw, zorder=zorder, alpha=alpha)
            xx_fill.extend(xcut)
            yy_fill_max.extend(yy)

    xx_fill = np.array(xx_fill)
    yy_fill_min = np.full(len(yy_fill_max), ylim[0])
    yy_fill_max = np.array(yy_fill_max)

    i_sort = np.argsort(xx_fill)
    xx_fill = xx_fill[i_sort]
    yy_fill_min = yy_fill_min[i_sort]
    yy_fill_max = yy_fill_max[i_sort]

    ax.fill_between(xx_fill, yy_fill_min, yy_fill_max, color='grey', zorder=0,
                    alpha=0.15)


def color_color_plot_row(ax0, ax1, fig, tabs_scatter=[], colors_scatter=[],
                         labels_scatter=[], zorders_scatter=[],
                         N_subsample=None, tab_hist=None, cmap_hist=None,
                         label_hist=None, cmax_hist=None):
    # histograms
    if tab_hist is not None:
        g_w1 = np.array(tab_hist['phot_g_mean_mag'] - tab_hist['mag_w1_vg'])
        w1_w2 = np.array(tab_hist['mag_w1_vg'] - tab_hist['mag_w2_vg'])
        h = ax0.hist2d(g_w1, w1_w2, bins=(bins_g_w1, bins_w1_w2), cmin=1,
                       cmax=cmax_hist, cmap=cmap_hist, norm='log')

        bp_g = np.array(tab_hist['phot_bp_mean_mag'] - tab_hist['phot_g_mean_mag'])
        g_rp = np.array(tab_hist['phot_g_mean_mag'] - tab_hist['phot_rp_mean_mag'])
        h = ax1.hist2d(bp_g, g_rp, bins=(bins_bp_g, bins_g_rp), cmin=1,
                       cmax=cmax_hist, cmap=cmap_hist, norm='log')

        fig.colorbar(h[3], ax=[ax0, ax1], label=label_hist)

    # scatters
    patches = []
    for i in range(len(tabs_scatter)):
        tab = tabs_scatter[i]
        i_unwise = np.isfinite(tab['mag_w1_vg']) & \
                   np.isfinite(tab['mag_w2_vg'])
        tab_plot = tab[i_unwise]
        if N_subsample is not None and np.sum(i_unwise) > N_subsample:
            i_subsample = rng.choice(np.arange(len(tab[i_unwise])),
                                     size=N_subsample, replace=False)
            tab_plot = tab_plot[i_subsample]

        ax0.scatter(tab_plot['phot_g_mean_mag'] - tab_plot['mag_w1_vg'],
                    tab_plot['mag_w1_vg'] - tab_plot['mag_w2_vg'],
                    color=colors_scatter[i], alpha=0.15, s=0.7,
                    zorder=zorders_scatter[i])

        ax1.scatter(tab_plot['phot_bp_mean_mag'] - tab_plot['phot_g_mean_mag'],
                    tab_plot['phot_g_mean_mag'] - tab_plot['phot_rp_mean_mag'],
                    color=colors_scatter[i], alpha=0.15, s=0.7,
                    zorder=zorders_scatter[i])

        patches.append(mlines.Line2D([], [], ls='None',
                                     color=colors_scatter[i],
                                     label=labels_scatter[i], marker='o'))

    # draw cuts
    plot_color_cuts(ax0, cuts, cut_names, x_color_name='g_w1',
                    y_color_name='w1_w2', xlim=g_w1_lim, ylim=w1_w2_lim,
                    x_orders=[0, 2, None, 1], y_orders=[2, 0, None, 1],
                    zorder=4)
    plot_color_cuts(ax1, cuts, cut_names, x_color_name='bp_g',
                    y_color_name='g_rp', xlim=bp_g_lim, ylim=g_rp_lim,
                    x_orders=[None, None, 0, None],
                    y_orders=[None, None, 0, None], zorder=4)

    # plot settings
    if len(patches) > 0:
        ax1.legend(handles=patches, loc='upper right', fontsize=16)

    ax0.set_xlabel(r'$G-W1$')
    ax0.set_ylabel(r'$W1-W2$')
    ax0.set_xlim(g_w1_lim)
    ax0.set_ylim(w1_w2_lim)

    ax1.set_xlabel(r'$BP-G$')
    ax1.set_ylabel(r'$G-RP$')
    ax1.set_xlim(bp_g_lim)
    ax1.set_ylim(g_rp_lim)


# DR3 unWISE cross-match CSVs (source_id is NOT stable DR3->DR4, so we join the
# static unWISE magnitudes back onto the DR4 labeled tables by SDSS object id).
DR3 = '/home/users/kstoreyf/gaia-quasars-lss/data'
FN_UNWISE_STARS = f'{DR3}/stars_sdss_xgaia_xunwise_all.csv'
FN_UNWISE_GALS = f'{DR3}/galaxies_sdss_xgaia_xunwise_all.csv'
FN_UNWISE_QUAS = f'{DR3}/quasars_sdss_xgaia_xunwise_all.csv'

# DR4 labeled (all sources, not just superset members)
FN_QUAS_ALL = f'{DATA}/quasars_sdss_xgaiaall_dr4.fits'
FN_STARS_ALL = f'{DATA}/stars_sdss_xgaia_dr4.fits'
FN_GALS_ALL = f'{DATA}/galaxies_sdss_xgaia_dr4.fits'
FN_MCS = f'{DATA}/mcs_xgaia.fits'


def key_to_str(arr):
    """Normalize an id column (bytes/float/int/str) to canonical strings."""
    a = np.asarray(arr)
    if a.dtype.kind == 'S':
        return np.array([v.decode().strip() for v in a])
    if a.dtype.kind == 'f':
        return np.array([repr(float(v)) for v in a])
    return np.array([str(v) for v in a])


def join_unwise(tab, csv_path, csv_key, tab_key):
    """Left-join unWISE W1/W2 Vega mags onto ``tab`` keyed on the SDSS object
    id (nearest unWISE match per object)."""
    xw = Table.read(csv_path, format='csv')
    ids = key_to_str(xw[csv_key])
    w1 = np.asarray(xw['mag_w1_vg'], dtype=float)
    w2 = np.asarray(xw['mag_w2_vg'], dtype=float)
    dist = np.asarray(xw['dist_arcsec'], dtype=float)

    order = np.argsort(dist, kind='stable')
    ids_o, w1_o, w2_o = ids[order], w1[order], w2[order]
    uids, first = np.unique(ids_o, return_index=True)
    uw1, uw2 = w1_o[first], w2_o[first]

    lookup_w1 = dict(zip(uids, uw1))
    lookup_w2 = dict(zip(uids, uw2))

    tab_ids = key_to_str(tab[tab_key])
    mag_w1 = np.array([lookup_w1.get(k, np.nan) for k in tab_ids])
    mag_w2 = np.array([lookup_w2.get(k, np.nan) for k in tab_ids])
    tab['mag_w1_vg'] = mag_w1
    tab['mag_w2_vg'] = mag_w2
    return tab


def main():
    os.makedirs(PLOTS, exist_ok=True)

    matplotlib.rcParams['ytick.labelsize'] = 18
    matplotlib.rcParams['xtick.labelsize'] = 18
    matplotlib.rcParams['axes.labelsize'] = 22
    matplotlib.rcParams['axes.titlesize'] = 24
    matplotlib.rcParams['legend.fontsize'] = 18
    matplotlib.rcParams["font.family"] = "sans-serif"

    # labeled table (already x superset) + superset
    labeled = Table.read(FN_LABELED)
    cls = np.asarray(labeled['class']).astype('U1')

    tab_q = labeled[cls == 'q']
    tab_s = labeled[cls == 's']
    tab_g = labeled[cls == 'g']
    tab_m = labeled[cls == 'm']

    tab_gsup = Table.read(FN_SUP, memmap=True)

    colors_sall = ['blue', 'brown', 'orange', 'magenta']
    labels_sall = ['SDSS Quasars', 'SDSS Stars', 'SDSS Galaxies',
                   'MCs $\times$ Gaia\nQuasar Candidates']
    zorders_sall = [1, 3, 4, 2]

    colors_ssup = ['brown', 'orange', 'magenta']
    labels_ssup = ['SDSS stars $\times$ superset',
                   'SDSS galaxies $\times$ superset',
                   'LMC \& SMC stars $\times$ superset']
    zorders_ssup = [3, 2, 1]

    label_shist = 'number of SDSS $\times$ ' + abbrv_catalog + '\nsuperset quasars'
    label_ghist = 'number of ' + abbrv_catalog + '\nsuperset quasars'

    # full labeled tables (all sources, not just superset members) for row 1
    q_all = Table.read(FN_QUAS_ALL, memmap=True)
    q_all = q_all[q_all['z_sdss'] > 0.01]
    q_all = join_unwise(q_all, FN_UNWISE_QUAS, 't1_objid', 'objid')

    s_all = Table.read(FN_STARS_ALL, memmap=True)
    s_all = s_all[(s_all['phot_bp_n_obs'] >= 5)
                  & (s_all['phot_rp_n_obs'] >= 5)]
    s_all = join_unwise(s_all, FN_UNWISE_STARS, 't1_specobjid', 'specobjid')

    g_all = Table.read(FN_GALS_ALL, memmap=True)
    i_nobs = (g_all['phot_bp_n_obs'] >= 5) & (g_all['phot_rp_n_obs'] >= 5)
    G = g_all['phot_g_mean_mag']
    BP = g_all['phot_bp_mean_mag']
    RP = g_all['phot_rp_mean_mag']
    i_badgal = (G - RP) < (0.3 + 1.1 * (BP - G) - 0.29 * (BP - G) ** 2)
    g_all = g_all[i_nobs & ~i_badgal]
    g_all = join_unwise(g_all, FN_UNWISE_GALS, 't1_specobjid', 'specobjid')

    m_all = Table.read(FN_MCS, memmap=True)

    # dedup source_ids across q/s/g (as in the orig remove_duplicate_sources)
    ids_all = np.concatenate([np.asarray(q_all['source_id']),
                              np.asarray(s_all['source_id']),
                              np.asarray(g_all['source_id'])])
    u, c = np.unique(ids_all, return_counts=True)
    dup = u[c > 1]
    for tab in (q_all, s_all, g_all):
        i_dup = np.isin(np.asarray(tab['source_id']), dup)
        tab.remove_rows(np.where(i_dup)[0])

    print(f'all labeled: q={len(q_all)}, s={len(s_all)}, g={len(g_all)}, '
          f'm={len(m_all)}', flush=True)

    # ---- figure: 3-row x 2-col color-color --------------------------------
    tabs_sall = [q_all, s_all, g_all, m_all]
    tabs_ssup = [tab_s, tab_g, tab_m]

    nrows = 3
    fig, axarr = plt.subplots(nrows=nrows, ncols=2, figsize=(12, 5.3 * nrows),
                              constrained_layout=True)
    title_x = 0.46
    fig.text(title_x, 1.01, "Labeled sources", fontsize=22, va="center",
             ha="center")
    fig.text(title_x, 0.665,
             rf"Labeled sources $\times$ {abbrv_catalog} superset",
             fontsize=22, va="center", ha="center")
    fig.text(title_x, 0.32, abbrv_catalog + ' superset', fontsize=22,
             va="center", ha="center")

    color_color_plot_row(axarr[0, 0], axarr[0, 1], fig,
                         tabs_scatter=tabs_sall, colors_scatter=colors_sall,
                         labels_scatter=labels_sall,
                         zorders_scatter=zorders_sall, N_subsample=20000)
    color_color_plot_row(axarr[1, 0], axarr[1, 1], fig,
                         tabs_scatter=tabs_ssup, colors_scatter=colors_ssup,
                         labels_scatter=labels_ssup,
                         zorders_scatter=zorders_ssup, tab_hist=tab_q,
                         cmap_hist=cmap_blues, label_hist=label_shist,
                         cmax_hist=5e4)
    color_color_plot_row(axarr[2, 0], axarr[2, 1], fig, tab_hist=tab_gsup,
                         cmap_hist=cmap_hist, label_hist=label_ghist,
                         cmax_hist=2e5)
    fig.get_layout_engine().set(hspace=0.1, wspace=0.05)
    fig.savefig(f'{PLOTS}/decontam_color_color.png', dpi=130,
                bbox_inches='tight')
    plt.close(fig)

    # ---- figure: clean sample sky density --------------------------------
    import healpy as hp
    clean = Table.read(FN_CLEAN, memmap=True)
    sup = Table.read(FN_SUP, memmap=True)

    NSIDE = 64
    npix = hp.nside2npix(NSIDE)

    def ndens(ra, dec):
        pix = hp.ang2pix(NSIDE, np.asarray(ra), np.asarray(dec), lonlat=True)
        counts = np.bincount(pix, minlength=npix)
        return counts / hp.nside2pixarea(NSIDE, degrees=True)

    fig = plt.figure(figsize=(9, 5))
    m = ndens(clean['ra'], clean['dec'])
    hp.mollview(m, fig=fig, coord=['C', 'G'], cmap='magma', norm='log',
                title=f'Clean sample (N = {len(clean):,})', unit='deg$^{-2}$',
                min=np.percentile(m[m > 0], 5), max=m.max())
    fig.savefig(f'{PLOTS}/decontam_clean_skydensity.png', dpi=130,
                bbox_inches='tight')
    plt.close(fig)

    print(f'superset: {len(sup)}, clean: {len(clean)} '
          f'({100 * len(clean) / len(sup):.1f}% retained)')
    print('done')


if __name__ == '__main__':
    main()
