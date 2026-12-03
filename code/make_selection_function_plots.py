"""Selection-function docs figures: the zodi fit for both G cuts, the random
catalog density maps drawn from them, and the fractional residual of the GP
model against the actual catalog.

Layout (arranged in docs/index.html, 2x3 grid):
  [ sel G < 20.0 ] [ sel G < 20.5 ]
  [ rand G < 20.0 ] [ rand G < 20.5 ]
  [ res G < 20.0 ] [ res G < 20.5 ]
"""

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib as mpl
import healpy as hp
import numpy as np
from astropy.table import Table

SELFCUNCS = "/scratch/users/kstoreyf/quaia2.0/data/selfuncs"
SELFCUNC_YPREDS = "/scratch/users/kstoreyf/quaia2.0/data/selfunc_ypreds"
CAT = "/scratch/users/kstoreyf/quaia2.0/data"
OUT = "/home/users/kstoreyf/quaia2.0/docs/plots"

NSIDE = 64
CMAP_SEL = "plasma"
CMAP_RESID = "coolwarm_r"
VMAX_SEL = 1.0
VMAX_RESID = 0.5


def _save_mollview(m, fn, title, cmap, vmin, vmax, unit):
    fig = plt.figure(figsize=(7, 4))
    norm = mpl.colors.Normalize(vmin=vmin, vmax=vmax)
    hp.mollview(m, fig=fig, coord=["C", "G"], cmap=cmap, norm=norm,
                min=vmin, max=vmax, title=title, unit=unit, hold=True)
    hp.graticule()
    fig.savefig(fn, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print("wrote", fn)


def _save_mollview_log(m, fn, title, cmap, unit):
    fig = plt.figure(figsize=(7, 4))
    hp.mollview(m, fig=fig, coord=["C", "G"], cmap=cmap, norm="log",
                title=title, unit=unit, hold=True)
    hp.graticule()
    fig.savefig(fn, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print("wrote", fn)


def selection_functions():
    for gcut in ("20.0", "20.5"):
        m = hp.read_map(f"{SELFCUNCS}/selection_function2.0.0_NSIDE64_G{gcut}.fits")
        _save_mollview(
            m, f"{OUT}/selection_function_G{gcut}.png",
            title=f"Selection function — G < {gcut}",
            cmap=CMAP_SEL, vmin=0.0, vmax=VMAX_SEL, unit="completeness",
        )


def random_densities():
    npix = hp.nside2npix(NSIDE)
    area = hp.nside2pixarea(NSIDE, degrees=True)  # deg^2 per pixel
    for gcut in ("20.0", "20.5"):
        t = Table.read(f"{CAT}/randoms/random2.0.0_G{gcut}_10x.fits", memmap=True)
        pix = hp.ang2pix(NSIDE, np.asarray(t["ra"]), np.asarray(t["dec"]),
                         lonlat=True)
        counts = np.bincount(pix, minlength=npix).astype(float)
        dens = counts / area  # per deg^2
        dens = np.where(dens > 0, dens, hp.UNSEEN)
        _save_mollview_log(
            dens, f"{OUT}/selection_function_randoms_G{gcut}.png",
            title=f"Random catalog density (10x) — G < {gcut}",
            cmap=CMAP_SEL, unit="deg$^{-2}$",
        )


def residuals():
    npix = hp.nside2npix(NSIDE)
    for gcut in ("20.0", "20.5"):
        cat = Table.read(f"{CAT}/quaia2.0.0_G{gcut}.fits", memmap=True)
        pix = hp.ang2pix(NSIDE, np.asarray(cat["ra"]), np.asarray(cat["dec"]),
                         lonlat=True)
        data = np.bincount(pix, minlength=npix).astype(float)
        ypred = hp.read_map(f"{SELFCUNC_YPREDS}/y_pred_selection_function2.0.0_NSIDE64_G{gcut}.fits")

        resid = np.full(npix, hp.UNSEEN, dtype=float)
        ok = data > 0
        resid[ok] = ypred[ok] / data[ok] - 1.0

        _save_mollview(
            resid, f"{OUT}/selection_function_residual_G{gcut}.png",
            title=f"Residual — (model − data) / data, G < {gcut}",
            cmap=CMAP_RESID, vmin=-VMAX_RESID, vmax=VMAX_RESID,
            unit="(y_pred / data) − 1",
        )


if __name__ == "__main__":
    selection_functions()
    random_densities()
    residuals()
