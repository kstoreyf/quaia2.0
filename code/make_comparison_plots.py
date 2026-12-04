"""Comparison plots across the DR4 candidate samples and spectroscopic
cross-matches, following notebooks/2023-10-08_paper_figures.ipynb
("Catalog properties" — redshift and G distributions).

Samples:
  - Quaia 2.0.0 sample    (redshift_quaia)  — the final DR4 catalog (G<20.5)
  - Full DR4 candidates   (redshift_qsoc)   — all 5,370,820 candidates
  - DR3 candidates        (redshift_qsoc)   — the DR3 candidate table
  - SDSS DR16Q quasars    (z_sdss)
  - DESI DR1 quasars      (z_desi)

Colors follow docs/PLOTTING.md (Gaia → black, DESI → burnt orange) plus the
original notebook's grey/green/cornflowerblue for the other samples.
"""

import os

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from astropy.table import Table

DATA = "/scratch/users/kstoreyf/quaia2.0/data"
PLOTS = "/home/users/kstoreyf/quaia2.0/docs/plots"

QUAIA = "#000000"        # Gaia catalog (spec-photoz) -> black
DR4 = "#808080"          # full DR4 candidates -> grey
DR3 = "#2ca02c"          # DR3 candidates -> green
SDSS = "cornflowerblue"
DESI = "#cc5500"         # burnt orange
KNN = "#9467bd"          # raw kNN spec-photoz -> purple
STDACT = "#e377c2"       # kNN with actual feature scaling -> pink
DESI_TRAIN = "#17becf"   # redshift_quaia trained on DESI spec-zs -> cyan

G_HI = 20.5


def load_col(fn, col, fmt="fits"):
    t = Table.read(fn, memmap=True)
    return np.asarray(t[col], dtype=float)


def main():
    os.makedirs(PLOTS, exist_ok=True)

    # ---- redshift distribution --------------------------------------------
    z_bins = np.linspace(0, 6.5, 100)

    z_quaia = load_col(f"{DATA}/quaia2.0.0_G20.5.fits", "redshift_quaia")
    g_quaia = load_col(f"{DATA}/quaia2.0.0_G20.5.fits", "phot_g_mean_mag")
    ra_quaia = load_col(f"{DATA}/quaia2.0.0_G20.5.fits", "ra")
    dec_quaia = load_col(f"{DATA}/quaia2.0.0_G20.5.fits", "dec")

    z_dr4 = load_col(f"{DATA}/gaia_candidates_full.fits", "redshift_qsoc")
    g_dr4 = load_col(f"{DATA}/gaia_candidates_full.fits", "phot_g_mean_mag")

    z_dr3 = load_col(f"{DATA}/gaia_dr3_qso_candidates.fits", "redshift_qsoc")
    g_dr3 = load_col(f"{DATA}/gaia_dr3_qso_candidates.fits", "phot_g_mean_mag")

    sdss = Table.read(f"{DATA}/quasars_sdss_xgaiaall_dr4.fits", memmap=True)
    z_sdss = np.asarray(sdss["z_sdss"], dtype=float)
    g_sdss = np.asarray(sdss["phot_g_mean_mag"], dtype=float)

    desi = Table.read(f"{DATA}/desi_qso_xgaia_dr4.fits", memmap=True)
    z_desi = np.asarray(desi["z_desi"], dtype=float)
    g_desi = np.asarray(desi["phot_g_mean_mag"], dtype=float)
    # dedupe DESI to one match per source_id
    _, first = np.unique(np.asarray(desi["source_id"], dtype=np.int64),
                         return_index=True)
    z_desi, g_desi = z_desi[first], g_desi[first]

    knn = Table.read(f"{DATA}/redshift_estimates/redshifts_spz_dr4_kNN_K27_std.fits", memmap=True)
    z_knn = np.asarray(knn["redshift_spz_raw"], dtype=float)
    g_knn = np.asarray(knn["phot_g_mean_mag"], dtype=float)

    stdact = Table.read(f"{DATA}/redshift_estimates/redshifts_spz_dr4_kNN_K27_stdactual.fits", memmap=True)
    z_stdact = np.asarray(stdact["redshift_spz"], dtype=float)
    g_stdact = np.asarray(stdact["phot_g_mean_mag"], dtype=float)

    desi_tr = Table.read(f"{DATA}/redshift_estimates/redshifts_spz_dr4_kNN_K27_desi.fits", memmap=True)
    z_desi_tr = np.asarray(desi_tr["redshift_spz"], dtype=float)
    g_desi_tr = np.asarray(desi_tr["phot_g_mean_mag"], dtype=float)

    samples_z = [
        ("Quaia 2.0.0 sample $z$", z_quaia, g_quaia, QUAIA, 2.5),
        ("Quaia 2.0.0 kNN $z$ (raw)", z_knn, g_knn, KNN, 1.5),
        ("Quaia 2.0.0 $z$ (scaled)", z_stdact, g_stdact, STDACT, 1.5),
        ("Quaia 2.0.0 $z$ (DESI-trained)", z_desi_tr, g_desi_tr, DESI_TRAIN, 1.5),
        ("DR4 $z_{qsoc}$", z_dr4, g_dr4, DR4, 1.5),
        ("DR3 $z_{qsoc}$", z_dr3, g_dr3, DR3, 1.5),
        ("SDSS $z_{spec}$", z_sdss, g_sdss, SDSS, 1.5),
        ("DESI $z_{spec}$", z_desi, g_desi, DESI, 1.5),
    ]

    fig, ax = plt.subplots(figsize=(12, 6))
    for label, z, g, color, lw in samples_z:
        cut = (g < G_HI) & np.isfinite(z)
        zc = z[cut]
        ns, bs, _ = ax.hist(zc, bins=z_bins, histtype="step", color=color,
                            lw=lw, density=True, label=label)
        zmed = np.median(zc)
        bb = np.clip(np.digitize(zmed, bs) - 1, 0, len(ns) - 1)
        nval = ns[bb]
        ax.plot([zmed, zmed], [nval - 0.05, nval + 0.05], lw=0.7, color=color)
        ax.plot(zmed, nval, marker="d", color=color)
    ax.set_xlabel(r"redshift $z$")
    ax.set_ylabel("normalized number of objects")
    ax.set_xlim(0, 6.2)
    ax.set_title(rf"Redshift distribution ($G < {G_HI}$)")
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(f"{PLOTS}/comparison_redshift_dist.png", dpi=130)
    plt.close(fig)

    # ---- G distribution ---------------------------------------------------
    xlim = (5, 22.5)
    g_bins = np.arange(xlim[0], xlim[1] + 0.25, 0.25)

    samples_g = [
        ("Quaia 2.0.0 sample", g_quaia, QUAIA, 2.5),
        ("DR4 candidates", g_dr4, DR4, 1.5),
        ("DR3 candidates", g_dr3, DR3, 1.5),
        ("SDSS quasars", g_sdss, SDSS, 1.5),
        ("DESI quasars", g_desi, DESI, 1.5),
    ]

    fig, ax = plt.subplots(figsize=(8, 6))
    for label, g, color, lw in samples_g:
        g_ = g[np.isfinite(g)]
        ax.hist(g_, bins=g_bins, histtype="step", color=color, lw=lw,
                label=label)
    ax.set_yscale("log")
    ax.set_xlabel(r"$G$ magnitude")
    ax.set_ylabel("number per 0.25 mag bin")
    ax.set_xlim(xlim)
    ax.set_title("G-magnitude distribution")
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(f"{PLOTS}/comparison_gmag_dist.png", dpi=130)
    plt.close(fig)

    # ---- sky projection of the final sample -------------------------------
    import healpy as hp
    NSIDE = 64
    npix = hp.nside2npix(NSIDE)
    pix = hp.ang2pix(NSIDE, ra_quaia, dec_quaia, lonlat=True)
    counts = np.bincount(pix, minlength=npix)
    dens = counts / hp.nside2pixarea(NSIDE, degrees=True)

    fig = plt.figure(figsize=(9, 5))
    hp.mollview(dens, fig=fig, coord=['C', 'G'], cmap='magma', norm='log',
                title=f'Quaia 2.0.0 sample (N = {len(ra_quaia):,})',
                unit='deg$^{-2}$', min=np.percentile(dens[dens > 0], 5),
                max=dens.max())
    fig.savefig(f"{PLOTS}/comparison_projection.png", dpi=130,
                bbox_inches='tight')
    plt.close(fig)

    print("done", flush=True)


if __name__ == "__main__":
    main()
