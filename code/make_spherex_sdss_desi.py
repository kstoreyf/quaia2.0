"""SDSS vs DESI: spectroscopic-truth consistency and training comparison.

Two parts:

1. Truth vs truth (G < 20.5): for sources with both an SDSS and a DESI
   spectroscopic redshift, compare z_sdss vs z_desi (scatter + residual +
   inconsistency as a function of G).  This sets the floor on how different two
   models trained on the two label sets could possibly be.

2. Cross-evaluation of the fiducial kNN (G < 20): evaluate the SDSS-trained and
   DESI-trained fiducial models against BOTH truth sets.  The diagonal
   (model trained on X, evaluated on X) is tautological; the off-diagonal
   (model trained on X, evaluated on Y) is the fair comparison.
"""

import os

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from astropy.table import Table

DATA = "/scratch/users/kstoreyf/quaia2.0/data"
PLOTS = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                     "docs", "plots")

SDSS = "#000000"      # SDSS (Gaia convention: black)
DESI = "#cc5500"      # DESI (burnt orange)


def load_labels(label):
    fn = {"sdss": "quasars_sdss_clean_dr4.fits",
          "desi": "desi_quasars_clean_dr4.fits"}[label]
    return Table.read(f"{DATA}/{fn}", memmap=True)


def align_by_source_id(ref_sid, tab, col):
    """Return tab[col] aligned to ref_sid (NaN where unmatched)."""
    sid = np.asarray(tab["source_id"], dtype=np.int64)
    vals = np.asarray(tab[col], dtype=float)
    order = np.argsort(sid)
    sid, vals = sid[order], vals[order]
    idx = np.searchsorted(sid, ref_sid)
    idx = np.clip(idx, 0, len(sid) - 1)
    out = vals[idx].astype(float)
    out[sid[idx] != ref_sid] = np.nan
    return out


def truth_vs_truth():
    sdss = load_labels("sdss")
    desi = load_labels("desi")

    sid_s = np.asarray(sdss["source_id"], dtype=np.int64)
    sid_d = np.asarray(desi["source_id"], dtype=np.int64)
    overlap = np.intersect1d(sid_s, sid_d)

    z_sdss = align_by_source_id(overlap, sdss, "z_sdss")
    z_desi = align_by_source_id(overlap, desi, "z_desi")
    G = align_by_source_id(overlap, sdss, "phot_g_mean_mag")

    ok = np.isfinite(z_sdss) & np.isfinite(z_desi) & np.isfinite(G)
    g205 = G < 20.5
    sel = ok & g205
    print(f"\n=== truth vs truth ===")
    print(f"overlap sources (both spec-z) = {overlap.size}")
    print(f"  G < 20.5 = {sel.sum()}")

    zs, zd, gg = z_sdss[sel], z_desi[sel], G[sel]
    dz = (zd - zs) / (1 + zs)
    nmad = 1.4826 * np.median(np.abs(dz - np.median(dz)))
    for t in [0.01, 0.1, 0.2]:
        print(f"  |z_desi - z_sdss|/(1+z_sdss) > {t}: "
              f"{np.mean(np.abs(dz) > t):.4f}")
    print(f"  sigmaNMAD = {nmad:.4f}, bias = {np.mean(dz):+.4f}")

    # scatter
    fig, ax = plt.subplots(figsize=(6.5, 6))
    h = ax.hist2d(zs, zd, bins=150, range=[[0, 6.2], [0, 6.2]], cmap="magma",
                  norm=matplotlib.colors.LogNorm())
    ax.plot([0, 6.2], [0, 6.2], color="white", lw=1, ls="--")
    ax.set_xlabel("SDSS $z_{spec}$", color=SDSS)
    ax.set_ylabel("DESI $z_{spec}$", color=DESI)
    ax.set_xlim(0, 6.2)
    ax.set_ylim(0, 6.2)
    ax.set_aspect("equal")
    ax.set_title(f"SDSS vs DESI spectroscopic redshifts (G < 20.5, N = {sel.sum():,})")
    fig.colorbar(h[3], ax=ax, label="log density")
    fig.tight_layout()
    fig.savefig(f"{PLOTS}/spherex_sdss_desi_z_compare.png", dpi=130)
    plt.close(fig)
    print(f"wrote {PLOTS}/spherex_sdss_desi_z_compare.png")

    # residual histogram
    fig, ax = plt.subplots(figsize=(7, 4))
    ax.hist(dz, bins=np.linspace(-0.3, 0.3, 121), histtype="step",
            color=DESI, linewidth=1.5, log=True)
    ax.axvline(0, color="black", ls="--", lw=1)
    ax.set_xlabel(r"$(z_{\rm DESI} - z_{\rm SDSS})/(1+z_{\rm SDSS})$")
    ax.set_ylabel("number")
    ax.set_title(f"SDSS vs DESI redshift residual (median {np.median(dz):.4f})")
    fig.tight_layout()
    fig.savefig(f"{PLOTS}/spherex_sdss_desi_dz_hist.png", dpi=130)
    plt.close(fig)
    print(f"wrote {PLOTS}/spherex_sdss_desi_dz_hist.png")

    # inconsistency vs G
    G_maxs = np.round(np.arange(17.0, 20.51, 0.25), 2)
    fig, ax = plt.subplots(figsize=(7, 4.5))
    for t, ls in [(0.01, "--"), (0.1, (0, (10, 3))), (0.2, "-")]:
        f = np.array([np.mean(np.abs(dz[gg < Gm]) > t) for Gm in G_maxs])
        ax.plot(G_maxs, f, color=DESI, ls=ls, lw=2, label=f"$dz_{{thresh}}={t}$")
    ax.set_xlabel("maximum G cut")
    ax.set_ylabel(r"fraction inconsistent, $|z_{\rm DESI}-z_{\rm SDSS}|/(1+z_{\rm SDSS})$")
    ax.set_xlim(G_maxs.min(), G_maxs.max())
    ax.set_ylim(0, None)
    ax.set_title("SDSS vs DESI inconsistency vs G")
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(f"{PLOTS}/spherex_sdss_desi_inconsist_vs_G.png", dpi=130)
    plt.close(fig)
    print(f"wrote {PLOTS}/spherex_sdss_desi_inconsist_vs_G.png")


def load_model_full(label):
    name = "base" if label == "sdss" else "base_desi"
    fn = f"{DATA}/redshift_estimates/redshifts_spz_dr4_G20_{name}.fits"
    return Table.read(fn, memmap=True)


def load_g20_label(label):
    fn = f"{DATA}/redshift_estimates/{label}_clean_dr4_G20_spherex.fits"
    return Table.read(fn, memmap=True)


def cross_eval():
    """Fiducial kNN (G<20): SDSS-trained vs DESI-trained, against both truths."""
    model_sdss = load_model_full("sdss")   # SDSS-trained predictions (full G<20)
    model_desi = load_model_full("desi")   # DESI-trained predictions (full G<20)

    sdss_g20 = load_g20_label("sdss")      # re-permuted rand_ints + z_sdss
    desi_g20 = load_g20_label("desi")      # re-permuted rand_ints + z_desi

    rows = []
    for truth_label, truth_tab, truth_col in [("sdss", sdss_g20, "z_sdss"),
                                              ("desi", desi_g20, "z_desi")]:
        rand = np.asarray(truth_tab["rand_ints"], dtype=int)
        N = len(truth_tab)
        i_test = rand >= int(0.85 * N)
        test_ids = np.asarray(truth_tab["source_id"], dtype=np.int64)[i_test]
        z_truth = np.asarray(truth_tab[truth_col], dtype=float)[i_test]

        for model_label, model_tab in [("sdss", model_sdss), ("desi", model_desi)]:
            z_mod = align_by_source_id(test_ids, model_tab, "redshift_spz")
            ok = np.isfinite(z_mod) & np.isfinite(z_truth)
            dz = (z_mod[ok] - z_truth[ok]) / (1 + z_truth[ok])
            o001 = np.mean(np.abs(dz) > 0.01)
            o1 = np.mean(np.abs(dz) > 0.1)
            o2 = np.mean(np.abs(dz) > 0.2)
            nmad = 1.4826 * np.median(np.abs(dz - np.median(dz)))
            rows.append((model_label, truth_label, o001, o1, o2, nmad, np.mean(dz)))

    print(f"\n=== cross-evaluation (fiducial kNN, G<20) ===")
    print(f"{'model vs truth':20s} {'outlier>0.01':>13s} {'outlier>0.1':>12s} "
          f"{'outlier>0.2':>12s} {'sigmaNMAD':>10s} {'bias':>9s}")
    for (m, t, o001, o1, o2, nmad, bias) in rows:
        print(f"{m+'-trained vs '+t:20s} {o001:13.4f} {o1:12.4f} {o2:12.4f} "
              f"{nmad:10.4f} {bias:9.4f}")

    # save for the doc
    with open(f"{PLOTS}/spherex_sdss_desi_crosseval.txt", "w") as f:
        f.write("model_trained\ttruth\toutlier>0.01\toutlier>0.1\toutlier>0.2\t"
                "sigmaNMAD\tbias\n")
        for (m, t, o001, o1, o2, nmad, bias) in rows:
            f.write(f"{m}\t{t}\t{o001:.4f}\t{o1:.4f}\t{o2:.4f}\t{nmad:.4f}\t{bias:.4f}\n")
    print(f"wrote {PLOTS}/spherex_sdss_desi_crosseval.txt")


def main():
    truth_vs_truth()
    cross_eval()
    print("done")


if __name__ == "__main__":
    main()
