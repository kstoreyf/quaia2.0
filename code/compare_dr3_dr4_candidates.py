"""Compare Gaia DR3 and DR4 quasar candidate tables.

Reads the DR3 and DR4 qso_candidates tables, computes their counts, the
source_id overlap, and their redshift distributions, and writes a summary
figure to docs/plots/.
"""
import warnings
warnings.filterwarnings("ignore")

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from astropy.table import Table

DATA = "/scratch/users/kstoreyf/quaia2.0/data"
OUT = "/home/users/kstoreyf/quaia2.0/docs/plots"

DR3_FN = f"{DATA}/gaia_dr3_qso_candidates.fits.gz"
DR4_FN = f"{DATA}/gaia_dr4_qso_candidates.fits"


def load(path):
    t = Table.read(path, memmap=True)
    sid = np.asarray(t["source_id"], dtype=np.int64)
    z = np.asarray(t["redshift_qsoc"], dtype=np.float64)
    return sid, z


def main():
    sid3, z3 = load(DR3_FN)
    sid4, z4 = load(DR4_FN)

    n3 = len(sid3)
    n4 = len(sid4)

    z3f = z3[np.isfinite(z3)]
    z4f = z4[np.isfinite(z4)]

    common, i3, i4 = np.intersect1d(sid3, sid4, return_indices=True)
    n_overlap = len(common)

    n3_only = n3 - n_overlap
    n4_only = n4 - n_overlap

    print(f"DR3 candidates        : {n3:,}")
    print(f"DR4 candidates        : {n4:,}")
    print(f"Overlap (source_id)   : {n_overlap:,}")
    print(f"DR3 only              : {n3_only:,}")
    print(f"DR4 only              : {n4_only:,}")
    print(f"DR3 redshift (finite) : {len(z3f):,}  z in [{z3f.min():.3f}, {z3f.max():.3f}]")
    print(f"DR4 redshift (finite) : {len(z4f):,}  z in [{z4f.min():.4f}, {z4f.max():.3f}]")

    zmin, zmax = 0.0, 6.5
    bins = np.linspace(zmin, zmax, 66)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5.2))

    ax1.hist(
        z3f, bins=bins, histtype="step", lw=2.0, color="#d1495b",
        label=f"DR3 (N = {n3:,})", density=False,
    )
    ax1.hist(
        z4f, bins=bins, histtype="step", lw=2.0, color="#0072b2",
        label=f"DR4 (N = {n4:,})", density=False,
    )
    ax1.set_yscale("log")
    ax1.set_xlabel("Redshift $z_\\mathrm{QSOC}$")
    ax1.set_ylabel("Number of candidates")
    ax1.set_title("Redshift distribution")
    ax1.legend(frameon=False, fontsize=10)
    ax1.set_xlim(zmin, zmax)

    labels = ["DR3 only", "Overlap", "DR4 only"]
    counts = [n3_only, n_overlap, n4_only]
    colors = ["#d1495b", "#8a5aa0", "#0072b2"]
    bars = ax2.bar(labels, counts, color=colors, edgecolor="black", lw=0.6)
    for b, c in zip(bars, counts):
        ax2.text(
            b.get_x() + b.get_width() / 2, b.get_height(),
            f"{c:,}", ha="center", va="bottom", fontsize=10,
        )
    ax2.set_ylabel("Number of candidates")
    ax2.set_title("Source-id overlap")
    ax2.ticklabel_format(axis="y", style="sci", scilimits=(0, 0))

    fig.suptitle("Gaia quasar candidates: DR3 vs DR4", fontsize=14, y=0.99)
    fig.tight_layout(rect=[0, 0, 1, 0.96])

    out_png = f"{OUT}/dr3_dr4_candidates_comparison.png"
    fig.savefig(out_png, dpi=150, bbox_inches="tight")
    print(f"Wrote {out_png}")


if __name__ == "__main__":
    main()
