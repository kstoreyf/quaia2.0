"""XP spectra sample: a random set of G > 19 quasars from quaia2.0.0.

Samples a fixed number of quasars with 19 < G < 20.5 from the quaia2.0.0
catalog, reads their BP/RP coefficients (+ correlations) out of the DR4 XP
chunk files, calibrates them with gaiaxpy, and plots them in a grid.
"""

import glob
import os

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
import pyarrow.parquet as pq
from astropy.table import Table
from gaiaxpy import calibrate

CHUNK_DIR = "/scratch/users/kstoreyf/quaia2.0/data/xp_chunks_corr_old"
CAT_PATH = "/scratch/users/kstoreyf/quaia2.0/data/quaia2.0.0_G20.5.fits"
OUT_PNG = "/home/users/kstoreyf/quaia2.0/docs/plots/xp_spectra_sample.png"

N_SAMPLE = 10
G_LO = 19.0
G_HI = 20.5
SEED = 42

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


def build_index():
    """Map source_id -> chunk file via per-chunk source_id min/max metadata."""
    chunks = sorted(glob.glob(os.path.join(CHUNK_DIR, "chunk_*.parquet")))
    mins, maxs, paths = [], [], []
    dropped = 0
    for c in chunks:
        pf = pq.ParquetFile(c)
        md = pf.metadata
        mn, mx = None, None
        for j in range(md.num_row_groups):
            rg = md.row_group(j)
            for i in range(rg.num_columns):
                col = rg.column(i)
                if col.path_in_schema == "source_id" and col.statistics is not None \
                        and col.statistics.has_min_max:
                    mn = col.statistics.min if mn is None else min(mn, col.statistics.min)
                    mx = col.statistics.max if mx is None else max(mx, col.statistics.max)
        if mn is None or mx is None:
            dropped += 1
            continue
        mins.append(mn)
        maxs.append(mx)
        paths.append(c)
    mins = np.array(mins, dtype=np.int64)
    maxs = np.array(maxs, dtype=np.int64)
    paths = np.array(paths, dtype=object)
    order = np.argsort(mins, kind="stable")
    print(f"indexed {len(paths):,} chunks ({dropped} dropped, no stats)", flush=True)
    return mins[order], maxs[order], paths[order]


def find_chunk(sid, mins, maxs, paths):
    idx = np.searchsorted(mins, sid, side="right") - 1
    if idx < 0 or idx >= len(paths):
        return None
    if mins[idx] <= sid <= maxs[idx]:
        return paths[idx]
    return None


def read_coeffs(chunk_path, sid):
    t = pq.read_table(chunk_path, columns=COLS,
                      filters=[("source_id", "==", sid)])
    if t.num_rows == 0:
        return None
    return {n: t[n][0].as_py() for n in COLS}


def main():
    cat = Table.read(CAT_PATH, memmap=True)
    g = np.asarray(cat["phot_g_mean_mag"], dtype=np.float64)
    z = np.asarray(cat["redshift_quaia"], dtype=np.float64)
    sid = np.asarray(cat["source_id"], dtype=np.int64)

    mask = (~np.isnan(g)) & (g > G_LO) & (g < G_HI) & (~np.isnan(z)) & (z > 0)
    idx = np.where(mask)[0]
    print(f"{len(idx):,} sources with {G_LO} < G < {G_HI} and z > 0", flush=True)

    rng = np.random.default_rng(SEED)
    sampled = rng.choice(idx, size=min(N_SAMPLE * 3, len(idx)), replace=False)

    mins, maxs, paths = build_index()

    rows = []  # (source_id, redshift, gmag, coeff dict)
    for i in sampled:
        s = int(sid[i])
        cp = find_chunk(s, mins, maxs, paths)
        if cp is None:
            continue
        coeffs = read_coeffs(cp, s)
        if coeffs is None:
            continue
        rows.append((s, float(z[i]), float(g[i]), coeffs))
        if len(rows) == N_SAMPLE:
            break

    print(f"got {len(rows)} spectra", flush=True)
    if not rows:
        print("no spectra found", flush=True)
        return

    df = pd.DataFrame([r[3] for r in rows])
    print("calibrating (DR4) ...", flush=True)
    spectra, wl = calibrate(df, release="dr4", input_correction=True,
                             save_file=False)

    flux_map = {int(row["source_id"]): np.asarray(row["flux"])
                for _, row in spectra.iterrows()}

    nrow = (len(rows) + 1) // 2
    fig, axes = plt.subplots(nrow, 2, figsize=(11, 2.9 * nrow))
    axes = np.atleast_2d(axes)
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
