"""Compare Gaia DR3 and DR4 quasar candidate tables.

Reads the DR3 and DR4 qso_candidates tables, computes their counts, their
source-level overlap, and their redshift distributions, and writes a summary
figure to docs/plots/.

Important: Gaia ``source_id`` is *not* stable across data releases (identifiers
can be merged, split, or reassigned). The authoritative cross-match is the
``gaiadr4.dr3_neighbourhood`` table. If the corresponding result file (produced
by ``queries/dr3_neighbourhood.sql``) is present, the overlap is computed from
it; otherwise the script falls back to a raw ``source_id`` intersection and
prints a warning that the numbers should not be trusted.
"""
import os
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
XMATCH_FN = f"{DATA}/dr3_neighbourhood_candidates-result.fits"


def load_sid(path):
    t = Table.read(path, memmap=True)
    sid = np.asarray(t["source_id"], dtype=np.int64)
    z = np.asarray(t["redshift_qsoc"], dtype=np.float64)
    return sid, z


def overlap_from_xmatch(xm, sid3_sorted):
    """Return (n_dr4_matched, n_dr3_matched, n_pairs) for probable matches.

    ``xm`` may contain DR3 neighbours that are not themselves DR3 candidates
    (e.g. when produced by extract_dr3_neighbourhood.py, which only filters the
    DR4 side). We therefore restrict to DR3 neighbours that are DR3 candidates.
    """
    pm = np.asarray(xm["probable_match"], dtype=bool)
    dr4 = np.asarray(xm["dr4_source_id"], dtype=np.int64)[pm]
    dr3 = np.asarray(xm["dr3_source_id"], dtype=np.int64)[pm]
    in_dr3 = np.isin(dr3, sid3_sorted)
    dr4_m = np.unique(dr4[in_dr3])
    dr3_m = np.unique(dr3[in_dr3])
    return len(dr4_m), len(dr3_m), int(in_dr3.sum())


def main():
    sid3, z3 = load_sid(DR3_FN)
    sid4, z4 = load_sid(DR4_FN)

    n3 = len(sid3)
    n4 = len(sid4)

    z3f = z3[np.isfinite(z3)]
    z4f = z4[np.isfinite(z4)]

    # ---- overlap ---------------------------------------------------------
    method = None
    if os.path.exists(XMATCH_FN):
        xm = Table.read(XMATCH_FN, memmap=True)
        n4_match, n3_match, n_pairs = overlap_from_xmatch(xm, np.sort(sid3))
        n_overlap = n3_match
        method = "dr3_neighbourhood (probable_match)"
        print(f"Xmatch pairs (probable) : {n_pairs:,}")
        print(f"DR4 candidates matched  : {n4_match:,}")
        print(f"DR3 candidates matched  : {n3_match:,}")
    else:
        common = np.intersect1d(sid3, sid4)
        n_overlap = len(common)
        method = "source_id intersection (FALLBACK — NOT reliable)"
        warnings.warn(
            "No dr3_neighbourhood xmatch result found; using raw source_id "
            "intersection. source_id is not stable across Gaia releases, so "
            "the overlap is unreliable. Run queries/dr3_neighbourhood.sql."
        )

    n3_only = n3 - n_overlap
    n4_only = n4 - n_overlap

    print(f"Method                : {method}")
    print(f"DR3 candidates        : {n3:,}")
    print(f"DR4 candidates        : {n4:,}")
    print(f"Overlap               : {n_overlap:,}")
    print(f"DR3 only              : {n3_only:,}")
    print(f"DR4 only              : {n4_only:,}")
    print(f"DR3 redshift (finite) : {len(z3f):,}  z in [{z3f.min():.3f}, {z3f.max():.3f}]")
    print(f"DR4 redshift (finite) : {len(z4f):,}  z in [{z4f.min():.4f}, {z4f.max():.3f}]")

    # ---- plot ------------------------------------------------------------
    zmin, zmax = 0.0, 6.5
    bins = np.linspace(zmin, zmax, 66)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5.2))

    ax1.hist(
        z3f, bins=bins, histtype="step", lw=2.0, color="#d1495b",
        label=f"DR3 (N = {n3:,})",
    )
    ax1.hist(
        z4f, bins=bins, histtype="step", lw=2.0, color="#0072b2",
        label=f"DR4 (N = {n4:,})",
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
    ax2.set_title(f"Source-level overlap\n({method})")
    ax2.ticklabel_format(axis="y", style="sci", scilimits=(0, 0))

    fig.suptitle("Gaia quasar candidates: DR3 vs DR4", fontsize=14, y=0.99)
    fig.tight_layout(rect=[0, 0, 1, 0.96])

    out_png = f"{OUT}/dr3_dr4_candidates_comparison.png"
    fig.savefig(out_png, dpi=150, bbox_inches="tight")
    print(f"Wrote {out_png}")


if __name__ == "__main__":
    main()
