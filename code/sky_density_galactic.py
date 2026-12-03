"""All-sky density of DR4 QSO candidates, in Galactic coordinates."""
import warnings
warnings.filterwarnings("ignore")

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import healpy as hp
from astropy.table import Table
from astropy.coordinates import SkyCoord
import astropy.units as u

DATA = "/scratch/users/kstoreyf/quaia2.0/data"
OUT = "/home/users/kstoreyf/quaia2.0/docs/plots"
PARENT_FN = f"{DATA}/quaia_parent_dr4-result.fits"


def main():
    t = Table.read(PARENT_FN, memmap=True)
    ra = np.asarray(t["ra"], dtype=np.float64)
    dec = np.asarray(t["dec"], dtype=np.float64)
    n = len(ra)

    c = SkyCoord(ra=ra * u.deg, dec=dec * u.deg, frame="icrs")
    gal = c.galactic
    l = gal.l.deg
    b = gal.b.deg

    nside = 64
    npix = hp.nside2npix(nside)
    ipix = hp.ang2pix(nside, l, b, lonlat=True, nest=True)
    counts = np.bincount(ipix, minlength=npix).astype(np.float64)
    counts = np.where(counts > 0, counts, hp.UNSEEN)

    fig = plt.figure(figsize=(9, 4.8))
    hp.mollview(
        counts, coord="G", nest=True, norm="log", cmap="plasma",
        title="DR4 QSO candidates — all-sky density (Galactic)",
        hold=True, min=1, max=counts[counts != hp.UNSEEN].max(),
    )
    hp.graticule()
    cax = next(a for a in fig.axes if a.get_label() == "<colorbar>")
    cax.set_xlabel("log$_{10}$ objects per pixel")
    vmin, vmax = 1.0, counts[counts != hp.UNSEEN].max()
    k0, k1 = int(np.floor(np.log10(vmin))), int(np.ceil(np.log10(vmax)))
    majors = [10.0 ** k for k in range(k0, k1 + 1)]
    minors = []
    for k in range(k0, k1):
        for s in range(2, 10):
            v = s * 10.0 ** k
            if vmin <= v <= vmax:
                minors.append(v)
    cax.set_xticks(majors)
    cax.set_xticks(minors, minor=True)
    cax.tick_params(which="minor", length=3)
    fig.savefig(f"{OUT}/qso_candidates_skydensity_galactic.png",
                dpi=150, bbox_inches="tight")
    plt.close(fig)

    print(f"wrote qso_candidates_skydensity_galactic.png  (N={n:,})")


if __name__ == "__main__":
    main()
