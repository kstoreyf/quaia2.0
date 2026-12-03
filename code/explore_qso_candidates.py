"""Basic exploratory plots of the DR4 QSO candidates.

Uses the parent table (candidates JOIN gaia_source), since the raw
qso_candidates table carries no coordinates or Gaia photometry. Generates
redshift_qsoc, G magnitude, and all-sky density plots into docs/plots/.
"""
import warnings
warnings.filterwarnings("ignore")

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import healpy as hp
from astropy.table import Table

DATA = "/scratch/users/kstoreyf/quaia2.0/data"
OUT = "/home/users/kstoreyf/quaia2.0/docs/plots"
PARENT_FN = f"{DATA}/quaia_parent_dr4-result.fits"


def main():
    t = Table.read(PARENT_FN, memmap=True)
    z = np.asarray(t["redshift_qsoc"], dtype=np.float64)
    g = np.asarray(t["phot_g_mean_mag"], dtype=np.float64)
    ra = np.asarray(t["ra"], dtype=np.float64)
    dec = np.asarray(t["dec"], dtype=np.float64)

    z = z[np.isfinite(z)]
    g = g[np.isfinite(g)]

    # --- redshift histogram -----------------------------------------------
    fig, ax = plt.subplots(figsize=(7, 4.5))
    ax.hist(z, bins=np.linspace(0, 6.5, 66), histtype="step", color="black", lw=1.5)
    ax.set_xlabel("Redshift $z_\\mathrm{QSOC}$")
    ax.set_ylabel("Number of candidates")
    ax.set_title(f"DR4 QSO candidates — redshift ({len(z):,} with z)")
    fig.tight_layout()
    fig.savefig(f"{OUT}/qso_candidates_redshift.png", dpi=150, bbox_inches="tight")
    plt.close(fig)

    # --- G magnitude histogram --------------------------------------------
    # 0.1-mag bins aligned to multiples of 0.1, so edges fall exactly on the
    # G = 20.0 and G = 20.5 catalog cuts.
    g_lo = np.floor(g.min() * 10) / 10
    g_hi = np.ceil(g.max() * 10) / 10
    g_bins = np.arange(g_lo, g_hi + 0.1, 0.1)
    fig, ax = plt.subplots(figsize=(7, 4.5))
    ax.hist(g, bins=g_bins, histtype="step", color="black", lw=1.5)
    ax.set_yscale("log")
    ax.set_xlabel("$G$ (phot_g_mean_mag)")
    ax.set_ylabel("Number of candidates")
    ax.set_title(f"DR4 QSO candidates — G magnitude ({len(g):,})")
    fig.tight_layout()
    fig.savefig(f"{OUT}/qso_candidates_gmag.png", dpi=150, bbox_inches="tight")
    plt.close(fig)

    # --- all-sky density (healpy) -----------------------------------------
    nside = 64
    npix = hp.nside2npix(nside)
    ipix = hp.ang2pix(nside, ra, dec, lonlat=True, nest=True)
    counts = np.bincount(ipix, minlength=npix).astype(np.float64)
    counts = np.where(counts > 0, counts, hp.UNSEEN)

    fig = plt.figure(figsize=(9, 4.8))
    hp.mollview(
        counts, coord="C", nest=True, norm="log", cmap="viridis",
        title="DR4 QSO candidates — all-sky density", hold=True,
        min=1, max=counts[counts != hp.UNSEEN].max(),
    )
    hp.graticule()
    fig.savefig(f"{OUT}/qso_candidates_skydensity.png", dpi=150, bbox_inches="tight")
    plt.close(fig)

    print(f"redshift: N={len(z):,}  z in [{z.min():.3f}, {z.max():.3f}]")
    print(f"G:        N={len(g):,}  G in [{g.min():.2f}, {g.max():.2f}]")
    print("wrote qso_candidates_{redshift,gmag,skydensity}.png")


if __name__ == "__main__":
    main()
