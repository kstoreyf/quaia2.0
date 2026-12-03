"""Rebuild the XP spectra figure (Figure 12) directly from the in-progress
``xp_chunks/chunk_*.parquet`` files written by ``build_xp.py``.

Unlike ``extract_and_plot.py`` (which reads the Oak ``XpContinuousMeanSpectrum``
mirror), this pulls the BP/RP coefficients out of the chunks themselves, to
verify that the chunked output is readable and calibratable. Because the build
is still sweeping across the sky in source_id (healpix) order, only candidates
in the already-processed region are available; we pick the 10 brightest
(G < 19) candidates that are actually present in the chunks.
"""

import glob
import os

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
import pyarrow.parquet as pq
from gaiaxpy import calibrate

CHUNK_DIR = "/scratch/users/kstoreyf/quaia2.0/data/xp_chunks"
INFO_PATH = "/scratch/users/kstoreyf/quaia2.0/data/parent_info.npz"
OUT_PNG = "/home/users/kstoreyf/quaia2.0/docs/plots/xp_spectra_bright.png"

COLS = [
    "source_id", "solution_id",
    "bp_n_parameters", "rp_n_parameters",
    "bp_n_relevant_bases", "rp_n_relevant_bases",
    "bp_coefficients", "rp_coefficients",
    "bp_coefficient_errors", "rp_coefficient_errors",
    "bp_coefficient_correlations", "rp_coefficient_correlations",
    "bp_standard_deviation", "rp_standard_deviation",
]

# Rest wavelengths (Å) of standard quasar emission lines.
LINES = [
    ("Lyα", 1215.67), ("N V", 1240.14), ("Si IV", 1397.61),
    ("C IV", 1549.06), ("He II", 1640.42), ("C III]", 1908.73),
    ("Mg II", 2798.75), ("[O II]", 3727.09), ("[Ne III]", 3868.76),
    ("Hβ", 4861.33), ("[O III]", 5006.84), ("Hα", 6562.80),
]


def index_chunks():
    """Map every source_id in the chunks to its chunk file."""
    chunks = sorted(glob.glob(os.path.join(CHUNK_DIR, "chunk_*.parquet")))
    sid_to_chunk = {}
    for c in chunks:
        t = pq.read_table(c, columns=["source_id"])
        for s in t["source_id"].to_numpy():
            sid_to_chunk[int(s)] = c
    print(f"indexed {len(sid_to_chunk):,} source_ids from {len(chunks):,} chunks",
          flush=True)
    return sid_to_chunk


def read_source_coeffs(chunk_path, sid):
    """Read the full coefficient row for one source_id from its chunk."""
    t = pq.read_table(chunk_path, columns=COLS)
    arr = t["source_id"].to_numpy()
    hit = np.flatnonzero(arr == sid)
    if hit.size == 0:
        return None
    return {n: t[n][hit[0]].as_py() for n in COLS}


def main():
    sid_to_chunk = index_chunks()

    d = np.load(INFO_PATH)
    sid_all = d["source_id"]
    g = d["phot_g_mean_mag"]
    z = d["redshift_qsoc"]

    mask = (~np.isnan(g)) & (g < 19) & (~np.isnan(z)) & (z > 0)
    idx = np.where(mask)[0]
    bright = idx[np.argsort(g[idx])]  # brightest first

    rows = []  # (source_id, redshift, gmag, coeff dict)
    for i in bright:
        s = int(sid_all[i])
        if s not in sid_to_chunk:
            continue
        coeffs = read_source_coeffs(sid_to_chunk[s], s)
        if coeffs is None:
            continue
        rows.append((s, float(z[i]), float(g[i]), coeffs))
        if len(rows) == 10:
            break

    print(f"got {len(rows)} bright spectra from chunks", flush=True)
    if not rows:
        print("no bright candidates found in the processed region yet", flush=True)
        return

    rows.sort(key=lambda r: r[2])  # order by G magnitude (brightest first)
    df = pd.DataFrame([r[3] for r in rows])
    print("calibrating (DR4) ...", flush=True)
    spectra, wl = calibrate(df, release="dr4", input_correction=True,
                             save_file=False)

    flux_map = {int(row["source_id"]): np.asarray(row["flux"])
                for _, row in spectra.iterrows()}

    fig, axes = plt.subplots(5, 2, figsize=(11, 14.4))
    for k, (s, zz, gg, _) in enumerate(rows):
        ax = axes.flat[k]
        ax.plot(wl, flux_map[s], lw=1.0, color="black")
        for name, rest in LINES:
            x = rest / 10.0 * (1.0 + zz)
            if wl.min() <= x <= wl.max():
                ax.axvline(x, color="grey", lw=0.6, ls="--", alpha=0.7, zorder=1)
                ax.text(x, 0.96, name, transform=ax.get_xaxis_transform(),
                        rotation=90, fontsize=6, color="grey",
                        va="top", ha="right")
        ax.set_title(f"{s}\nz_qsoc = {zz:.3f}   G = {gg:.1f}", fontsize=8)
        ax.tick_params(labelsize=7)
        ax.grid(alpha=0.25)
        ax.set_xlabel("wavelength (nm)", fontsize=7)
        ax.set_ylabel("flux (W nm$^{-1}$ m$^{-2}$)", fontsize=7)

    fig.suptitle("Gaia DR4 calibrated XP spectra — 10 bright (G < 19) quasar "
                 "candidates (from in-progress chunks)", fontsize=12)
    fig.tight_layout(rect=[0, 0, 1, 0.97])
    os.makedirs(os.path.dirname(OUT_PNG), exist_ok=True)
    fig.savefig(OUT_PNG, dpi=150)
    print("saved", OUT_PNG, flush=True)

    for s, zz, gg, _ in rows:
        print(f"  source_id={s}  z={zz:.3f}  G={gg:.2f}", flush=True)


if __name__ == "__main__":
    main()
