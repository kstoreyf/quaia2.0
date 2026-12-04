"""Redshift checks on the held-out SDSS test set.

For the 15% held-out SDSS quasars (never used in training), compare the
redshift distribution of every estimate we have for Quaia 2.0.0 against the
spectroscopic truth:

  - z_sdss              (truth)
  - redshift_qsoc       (Gaia DR4)
  - redshift_quaia      (final catalog; = smoothed kNN, no feature scaling)
  - redshift_spz_raw    (raw kNN, no feature scaling)
  - redshift_spz scaled (smoothed kNN with actual feature scaling, 'stdactual')

Colors match docs/PLOTTING.md + the comparison plot (SDSS=blue, Gaia=black).
"""

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from astropy.table import Table

DATA = "/scratch/users/kstoreyf/quaia2.0/data"
PLOTS = "/home/users/kstoreyf/quaia2.0/docs/plots"

TRUTH = "cornflowerblue"   # SDSS spec-z (z_sdss)
QSOC = "#808080"           # Gaia redshift_qsoc
QUAIA = "#000000"          # redshift_quaia (SDSS-trained fiducial)
DESI = "#cc5500"           # redshift_quaia (DESI-trained fiducial, burnt orange)
SCALED = "#e377c2"         # redshift_quaia (full feature scaling)
HGB = "#17becf"            # redshift_quaia (HGBoost)
RESID = "#d62728"          # redshift_quaia (residual prediction)
ROBUST = "#bcbd22"         # redshift_quaia (robust colors)
NOWISE = "#8c564b"         # redshift_quaia (no WISE)
KNN_SDSS = "#9467bd"       # raw kNN, SDSS-trained (pre-combine)
KNN_DESI = "#e69f00"       # raw kNN, DESI-trained (pre-combine)


def load_labeled(suffix):
    fn = f"{DATA}/redshift_estimates/redshifts_spz_labeled_dr4{suffix}.fits"
    return Table.read(fn, memmap=True)


def align_z(tab, source_id, col="redshift_spz"):
    sid = np.asarray(tab["source_id"], dtype=np.int64)
    z = np.asarray(tab[col], dtype=float)
    order = {s: i for i, s in enumerate(sid)}
    return np.array([z[order[s]] for s in source_id], dtype=float)


def main():
    std = load_labeled("_kNN_K27_std")              # SDSS-trained fiducial (production)
    stdact = load_labeled("_kNN_K27_stdactual")     # full feature scaling
    hgb = load_labeled("_hgboost")                  # gradient boosting
    resid = load_labeled("_kNN_K27_resid")          # residual prediction
    robust = load_labeled("_kNN_K27_robustcolors")  # robust color-only scaling
    nowise = load_labeled("_kNN_K27_nowise")        # WISE colors dropped

    # production (SDSS-trained) columns
    source_id = np.asarray(std["source_id"], dtype=np.int64)
    rand_ints = np.asarray(std["rand_ints"], dtype=int)
    z_sdss = np.asarray(std["z_sdss"], dtype=float)
    z_qsoc = np.asarray(std["redshift_qsoc"], dtype=float)
    z_quaia = np.asarray(std["redshift_spz"], dtype=float)
    z_raw = np.asarray(std["redshift_spz_raw"], dtype=float)

    z_scaled = align_z(stdact, source_id)
    z_hgb = align_z(hgb, source_id)
    z_resid = align_z(resid, source_id)
    z_robust = align_z(robust, source_id)
    z_nowise = align_z(nowise, source_id)

    # DESI-trained predictions (post-combine + raw) for the SDSS sample
    desi_full = Table.read(f"{DATA}/redshift_estimates/redshifts_spz_dr4_kNN_K27_desi.fits", memmap=True)
    z_desi_train = align_z(desi_full, source_id, col="redshift_spz")
    z_desi_raw = align_z(desi_full, source_id, col="redshift_spz_raw")

    # held-out test split (15%): rand_ints >= 0.85 * N
    N = len(source_id)
    i_test = rand_ints >= int(0.85 * N)

    samples = [
        ("SDSS $z_{spec}$ (truth)", z_sdss, TRUTH, 2.5),
        ("Gaia $z_{qsoc}$", z_qsoc, QSOC, 1.5),
        ("$z_{quaia}$ (SDSS-trained)", z_quaia, QUAIA, 2.5),
        ("$z_{quaia}$ (scaled)", z_scaled, SCALED, 1.5),
        ("$z_{quaia}$ (HGBoost)", z_hgb, HGB, 1.5),
        ("$z_{quaia}$ (residual)", z_resid, RESID, 1.5),
        ("$z_{quaia}$ (robust colors)", z_robust, ROBUST, 1.5),
        ("$z_{quaia}$ (no WISE)", z_nowise, NOWISE, 1.5),
        ("$z_{quaia}$ (DESI-trained)", z_desi_train, DESI, 1.5),
        ("kNN $z$ (SDSS)", z_raw, KNN_SDSS, 1.5),
        ("kNN $z$ (DESI)", z_desi_raw, KNN_DESI, 1.5),
    ]

    # ---- metrics (outlier fraction + sigma_NMAD) vs truth ----
    print(f"test-set N = {i_test.sum()}")
    print(f"{'estimate':24s} {'outlier>0.01':>13s} {'outlier>0.1':>12s} {'outlier>0.2':>12s} {'sigmaNMAD':>10s}")
    for label, z, color, lw in samples:
        zc = z[i_test]
        if label.endswith("(truth)"):
            continue
        dz = (zc - z_sdss[i_test]) / (1 + z_sdss[i_test])
        dz = dz[np.isfinite(dz)]
        o001 = np.mean(np.abs(dz) > 0.01)
        o1 = np.mean(np.abs(dz) > 0.1)
        o2 = np.mean(np.abs(dz) > 0.2)
        nmad = 1.4826 * np.median(np.abs(dz - np.median(dz)))
        print(f"{label:24s} {o001:13.4f} {o1:12.4f} {o2:12.4f} {nmad:10.4f}")

    # ---- distribution plot ----
    bins = np.linspace(0, 6.5, 100)
    fig, ax = plt.subplots(figsize=(10, 6))
    for label, z, color, lw in samples:
        zc = z[i_test]
        zc = zc[np.isfinite(zc)]
        ax.hist(zc, bins=bins, histtype="step", color=color, lw=lw,
                density=True, label=label)
    ax.set_xlabel("redshift $z$")
    ax.set_ylabel("normalized number (test set)")
    ax.set_xlim(0, 6.2)
    ax.set_title("Quaia 2.0.0 — held-out SDSS test set (15%)")
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(f"{PLOTS}/redshift_checks_testset.png", dpi=130)
    plt.close(fig)

    print(f"wrote {PLOTS}/redshift_checks_testset.png")

    # ---- full-catalog redshift distribution: SDSS-trained vs DESI-trained ----
    std_full = Table.read(f"{DATA}/redshift_estimates/redshifts_spz_dr4_kNN_K27_std.fits", memmap=True)
    desi_full2 = Table.read(f"{DATA}/redshift_estimates/redshifts_spz_dr4_kNN_K27_desi.fits", memmap=True)
    z_std_f = np.asarray(std_full["redshift_spz"], dtype=float)
    z_desi_f = np.asarray(desi_full2["redshift_spz"], dtype=float)
    g_f = np.asarray(std_full["phot_g_mean_mag"], dtype=float)
    cut_f = (g_f < 20.5) & np.isfinite(z_std_f) & np.isfinite(z_desi_f)

    bins = np.linspace(0, 6.5, 100)
    fig, ax = plt.subplots(figsize=(10, 6))
    ax.hist(z_std_f[cut_f], bins=bins, histtype="step", color=QUAIA, lw=2.5,
            density=True, label="$z_{quaia}$ (SDSS-trained)")
    ax.hist(z_desi_f[cut_f], bins=bins, histtype="step", color=DESI, lw=2.5,
            density=True, label="$z_{quaia}$ (DESI-trained)")
    ax.set_xlabel("redshift $z$")
    ax.set_ylabel("normalized number ($G < 20.5$)")
    ax.set_xlim(0, 6.2)
    ax.set_title("Full-catalog redshift distribution — SDSS vs DESI training")
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(f"{PLOTS}/redshift_checks_full_zdist.png", dpi=130)
    plt.close(fig)
    print(f"wrote {PLOTS}/redshift_checks_full_zdist.png")

    # ---- scatter: DESI-trained vs SDSS-trained z_quaia ----
    fig, ax = plt.subplots(figsize=(7, 7))
    h = ax.hist2d(z_std_f[cut_f], z_desi_f[cut_f], bins=200,
                  range=[[0, 6.2], [0, 6.2]], cmap="magma",
                  norm=matplotlib.colors.LogNorm())
    ax.plot([0, 6.2], [0, 6.2], color="white", lw=1, ls="--")
    ax.set_xlabel("$z_{quaia}$ (SDSS-trained)")
    ax.set_ylabel("$z_{quaia}$ (DESI-trained)")
    ax.set_xlim(0, 6.2)
    ax.set_ylim(0, 6.2)
    ax.set_title("DESI-trained vs SDSS-trained $z_{quaia}$")
    fig.colorbar(h[3], ax=ax, label="log density")
    fig.tight_layout()
    fig.savefig(f"{PLOTS}/redshift_checks_scatter.png", dpi=130)
    plt.close(fig)
    print(f"wrote {PLOTS}/redshift_checks_scatter.png")


if __name__ == "__main__":
    main()
