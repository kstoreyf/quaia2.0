"""XP spectra sample: a random set of G > 19 quasars from quaia2.0.0.

Samples a fixed number of quasars with 19 < G < 20.5 from the quaia2.0.0
catalog, pulls their pre-calibrated BP/RP mean spectra straight from the
calibrated XP flux catalog (``quaia2.0_xp_flux.h5``, built by
``calibrate_xp_spectra.py``), and plots them in a grid. No on-the-fly
calibration is needed.
"""

import os

import numpy as np
import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from astropy.table import Table

FLUX_PATH = "/scratch/users/kstoreyf/quaia2.0/data/quaia2.0_xp_flux.h5"
CAT_PATH = "/scratch/users/kstoreyf/quaia2.0/data/quaia2.0.0_G20.5.fits"
OUT_PNG = "/home/users/kstoreyf/quaia2.0/docs/plots/xp_spectra_sample.png"

N_SAMPLE = 10
G_LO = 19.0
G_HI = 20.5
SEED = 42

# Rest wavelengths (Å) of standard quasar emission lines.
LINES = [
    ("Lyα", 1215.67), ("N V", 1240.14), ("Si IV", 1397.61),
    ("C IV", 1549.06), ("He II", 1640.42), ("C III]", 1908.73),
    ("Mg II", 2798.75), ("[O II]", 3727.09), ("[Ne III]", 3868.76),
    ("Hβ", 4861.33), ("[O III]", 5006.84), ("Hα", 6562.80),
]


def main():
    with h5py.File(FLUX_PATH, "r") as f:
        sid_flux = f["meta"]["source_id"][:]
        wave = f["spectra"]["wave"][:]
        flux = f["spectra"]["flux"]
        print(f"loaded {len(sid_flux):,} calibrated spectra "
              f"({wave[0]:.0f}–{wave[-1]:.0f} nm, {len(wave)} bins)", flush=True)

        cat = Table.read(CAT_PATH, memmap=True)
        g = np.asarray(cat["phot_g_mean_mag"], dtype=np.float64)
        z = np.asarray(cat["redshift_quaia"], dtype=np.float64)
        sid = np.asarray(cat["source_id"], dtype=np.int64)

        mask = (~np.isnan(g)) & (g > G_LO) & (g < G_HI) & (~np.isnan(z)) & (z > 0)
        idx = np.where(mask)[0]
        print(f"{len(idx):,} sources with {G_LO} < G < {G_HI} and z > 0", flush=True)

        rng = np.random.default_rng(SEED)
        sampled = rng.choice(idx, size=min(N_SAMPLE * 3, len(idx)), replace=False)

        rows = []  # (source_id, redshift, gmag, flux_row_index)
        for i in sampled:
            s = int(sid[i])
            pos = np.searchsorted(sid_flux, s)
            if pos >= len(sid_flux) or sid_flux[pos] != s:
                continue
            rows.append((s, float(z[i]), float(g[i]), pos))
            if len(rows) == N_SAMPLE:
                break

        print(f"got {len(rows)} spectra from the flux catalog", flush=True)
        if not rows:
            print("no spectra found", flush=True)
            return

        positions = np.array([r[3] for r in rows])
        order = np.argsort(positions)          # h5py needs increasing indices
        sorted_flux = flux[positions[order]]   # read only the selected rows
        flux_rows = np.empty_like(sorted_flux)
        flux_rows[order] = sorted_flux         # restore sample order

    nrow = (len(rows) + 1) // 2
    fig, axes = plt.subplots(nrow, 2, figsize=(11, 2.9 * nrow))
    axes = np.atleast_2d(axes)
    for k, (s, zz, gg, _) in enumerate(rows):
        ax = axes.flat[k]
        ax.plot(wave, flux_rows[k], lw=1.0, color="black")
        for name, rest in LINES:
            x = rest / 10.0 * (1.0 + zz)
            if wave.min() <= x <= wave.max():
                ax.axvline(x, color="grey", lw=0.6, ls="--", alpha=0.7, zorder=1)
                ax.text(x, 0.96, name, transform=ax.get_xaxis_transform(),
                        rotation=90, fontsize=6, color="grey",
                        va="top", ha="right")
        ax.set_title(f"{s}\nz = {zz:.3f}   G = {gg:.1f}", fontsize=8)
        ax.tick_params(labelsize=7)
        ax.grid(alpha=0.25)
        ax.set_xlabel("wavelength (nm)", fontsize=7)
        ax.set_ylabel("flux (W nm$^{-1}$ m$^{-2}$)", fontsize=7)

    for k in range(len(rows), axes.size):
        axes.flat[k].axis("off")

    fig.suptitle(f"Gaia DR4 calibrated XP spectra — random G > {G_LO:.0f} "
                 f"quasars from quaia2.0.0", fontsize=12)
    fig.tight_layout(rect=[0, 0, 1, 0.97])
    os.makedirs(os.path.dirname(OUT_PNG), exist_ok=True)
    fig.savefig(OUT_PNG, dpi=150)
    print("saved", OUT_PNG, flush=True)

    for s, zz, gg, _ in rows:
        print(f"  source_id={s}  z={zz:.3f}  G={gg:.2f}", flush=True)


if __name__ == "__main__":
    main()
