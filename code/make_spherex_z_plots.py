"""SPHEREx-in-redshift-estimation checks (SDSS- and DESI-trained).

On the held-out G<20 test set (from the label sample's own spec-z set), compare
every kNN variant we tried against the spectroscopic truth:

  - z_spec    (truth: z_sdss or z_desi)
  - z_qsoc    (Gaia DR4, reference)
  - base      (fiducial 8-feature kNN -- benchmark)
  - raw       (+ z_spherex as a raw feature)
  - rawflag   (+ z_spherex raw feature + use_spherex_z flag)
  - gated     (+ gated z_spherex where use_spherex_z + the flag)
  - raw_nowise (+ z_spherex raw feature, WISE colors dropped)
  - override  (base kNN, then z = z_spherex where use_spherex_z)

Produces a test-set redshift distribution, scatter plots vs truth, an
outlier-fraction-vs-G plot, and an outlier-fraction table, for each label.
"""

import os

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from astropy.table import Table

DATA = "/scratch/users/kstoreyf/quaia2.0/data"
DR3 = "/home/users/kstoreyf/gaia-quasars-lss/data"
PLOTS = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                     "docs", "plots")

TRUTH = "cornflowerblue"   # spec-z (z_sdss / z_desi)
QSOC = "#808080"           # Gaia redshift_qsoc
BASE = "#000000"           # fiducial kNN (benchmark)
RAW = "#9c27b0"            # + raw z_spherex feature (SPHEREx purple)
RAWFLAG = "#ff7f0e"        # + raw z_spherex + flag
GATED = "#1f77b4"          # + gated z_spherex + flag
NOWISE = "#8c564b"         # + raw z_spherex, WISE dropped
OVERRIDE = "#d62728"       # post-hoc override
AGREE = "#2ca02c"          # agreement-gated blend (base fallback)
AGREE_RAW = "#a1006b"      # z_queerexia -- final agreement blend (deep magenta)
SPHERE_ALONE = "#1f77b4"   # z_spherex taken directly (blue)

ZLABELS = {"sdss": "z_sdss", "desi": "z_desi"}
TRUTH_NAME = {"sdss": "SDSS", "desi": "DESI"}

# feature variant -> (display label, color, linewidth)
VARIANTS = [
    ("base",       "fiducial kNN (base)",               BASE, 2.5),
    ("raw",        r"+ $z_{\rm SPHEREx}$ feature",      RAW, 1.5),
    ("rawflag",    r"+ $z_{\rm SPHEREx}$ + flag",       RAWFLAG, 1.5),
    ("gated",      r"+ gated $z_{\rm SPHEREx}$ + flag", GATED, 1.5),
    ("raw_nowise", r"+ $z_{\rm SPHEREx}$, no WISE",     NOWISE, 1.5),
    ("override",   "override (supersede)",              OVERRIDE, 1.5),
    ("agree",      "agreement blend (base fallback)",   AGREE, 1.5),
    ("agree_raw",  "agreement blend (raw, 0.1/0.15)",  AGREE_RAW, 2.5),
    ("consensus",  "3-way consensus vote",             "#17becf", 1.5),
]


def variant_name(feat, label):
    return feat if label == "sdss" else f"{feat}_{label}"


def load_labeled(label, feat):
    name = variant_name(feat, label)
    fn = f"{DATA}/redshift_estimates/redshifts_spz_labeled_dr4_G20_{name}.fits"
    return Table.read(fn, memmap=True)


def load_quaia_v1_z(source_id):
    """Return Quaia v1 (DR3) redshift_quaia aligned to DR4 source_id, NaN where
    no probable DR4->DR3 match or the source is absent from the v1 catalog."""
    xm = Table.read(f"{DATA}/dr3_neighbourhood_candidates-result.fits", memmap=True)
    pm = np.asarray(xm["probable_match"], dtype=bool)
    dr4 = np.asarray(xm["dr4_source_id"], dtype=np.int64)[pm]
    dr3 = np.asarray(xm["dr3_source_id"], dtype=np.int64)[pm]
    order = np.argsort(dr4)
    dr4, dr3 = dr4[order], dr3[order]
    idx = np.searchsorted(dr4, source_id)
    idx = np.clip(idx, 0, len(dr4) - 1)
    dr3_of = np.full(len(source_id), -1, dtype=np.int64)
    matched = dr4[idx] == source_id
    dr3_of[matched] = dr3[idx[matched]]

    v1 = Table.read(f"{DR3}/quaia_G20.0.fits", memmap=True)
    sid1 = np.asarray(v1["source_id"], dtype=np.int64)
    z1 = np.asarray(v1["redshift_quaia"], dtype=np.float64)
    order1 = np.argsort(sid1)
    sid1, z1 = sid1[order1], z1[order1]
    idx1 = np.searchsorted(sid1, dr3_of)
    idx1 = np.clip(idx1, 0, len(sid1) - 1)
    z_v1 = np.full(len(source_id), np.nan)
    valid = (dr3_of >= 0) & (sid1[idx1] == dr3_of)
    z_v1[valid] = z1[idx1[valid]]
    return z_v1


def analyze(label, make_plots=True):
    truth_col = ZLABELS[label]
    tname = TRUTH_NAME[label]
    suf = "" if label == "sdss" else "_desi"

    base = load_labeled(label, "base")
    N = len(base)
    source_id = np.asarray(base["source_id"], dtype=np.int64)
    rand_ints = np.asarray(base["rand_ints"], dtype=int)
    z_truth = np.asarray(base[truth_col], dtype=float)
    z_qsoc = np.asarray(base["redshift_qsoc"], dtype=float)
    z_base = np.asarray(base["redshift_spz"], dtype=float)

    zs = {"base": z_base}
    for feat, _, _, _ in VARIANTS[1:]:
        t = load_labeled(label, feat)
        zs[feat] = np.asarray(t["redshift_spz"], dtype=float)

    # raw SPHEREx redshift itself, for reference
    sx = Table.read(f"{DATA}/quaia2.0_spherex_updated_redshifts.fits", memmap=True)
    sid_sx = np.asarray(sx["source_id"], dtype=np.int64)
    zs_sx = np.asarray(sx["z_spherex"], dtype=float)
    order = {s: i for i, s in enumerate(sid_sx)}
    z_spherex = np.array([zs_sx[order[s]] for s in source_id], dtype=float)

    i_test = rand_ints >= int(0.85 * N)
    print(f"\n=== {label} ===")
    print(f"test-set N = {i_test.sum()} (of {N} G<20 labeled)")

    models = [("Gaia $z_{qsoc}$", z_qsoc, QSOC, 1.5)]
    for feat, dlabel, color, lw in VARIANTS:
        models.append((dlabel, zs[feat], color, lw))

    # ---- outlier-fraction table vs truth ----
    print(f"{'model':30s} {'outlier>0.01':>13s} {'outlier>0.1':>12s} "
          f"{'outlier>0.2':>12s} {'sigmaNMAD':>10s} {'bias':>9s}")
    metrics = {}
    for mlabel, z, color, lw in models:
        zc = z[i_test]
        dz = (zc - z_truth[i_test]) / (1 + z_truth[i_test])
        dz = dz[np.isfinite(dz)]
        o001 = np.mean(np.abs(dz) > 0.01)
        o1 = np.mean(np.abs(dz) > 0.1)
        o2 = np.mean(np.abs(dz) > 0.2)
        nmad = 1.4826 * np.median(np.abs(dz - np.median(dz)))
        bias = np.mean(dz)
        metrics[mlabel] = (o001, o1, o2, nmad, bias)
        print(f"{mlabel:30s} {o001:13.4f} {o1:12.4f} {o2:12.4f} {nmad:10.4f} {bias:9.4f}")

    dz = (z_spherex[i_test] - z_truth[i_test]) / (1 + z_truth[i_test])
    dz = dz[np.isfinite(dz)]
    print(f"{'z_SPHEREx (raw, no kNN)':30s} "
          f"{np.mean(np.abs(dz)>0.01):13.4f} {np.mean(np.abs(dz)>0.1):12.4f} "
          f"{np.mean(np.abs(dz)>0.2):12.4f} "
          f"{1.4826*np.median(np.abs(dz-np.median(dz))):10.4f} {np.mean(dz):9.4f}")

    # ---- save metric table as text ----
    fn_txt = f"{PLOTS}/spherex_z_est_metrics{suf}.txt"
    with open(fn_txt, "w") as f:
        f.write("model\toutlier>0.01\toutlier>0.1\toutlier>0.2\tsigmaNMAD\tbias\n")
        for mlabel, (o001, o1, o2, nmad, bias) in metrics.items():
            f.write(f"{mlabel}\t{o001:.4f}\t{o1:.4f}\t{o2:.4f}\t{nmad:.4f}\t{bias:.4f}\n")
    print(f"wrote {fn_txt}")

    if not make_plots:
        return metrics

    # ---- 3-panel scatter: key estimates vs truth ----
    key_scatter = [
        (r"$z_{\rm quaia}$", zs["base"]),
        (r"$z_{\rm spherex}$", z_spherex),
        (r"$z_{\rm queerexia}$", zs["agree_raw"]),
    ]
    zt2 = z_truth[i_test]
    vmax = 1
    for (title, z_mod) in key_scatter:
        zc = z_mod[i_test]
        ok = np.isfinite(zc) & np.isfinite(zt2)
        counts, _, _ = np.histogram2d(zt2[ok], zc[ok], bins=120,
                                      range=[[0, 6.2], [0, 6.2]])
        vmax = max(vmax, counts.max())
    norm = matplotlib.colors.LogNorm(vmin=1, vmax=max(vmax, 1))

    fig, axes = plt.subplots(1, 3, figsize=(18, 6))
    for ax, (title, z_mod) in zip(axes, key_scatter):
        zc = z_mod[i_test]
        ok = np.isfinite(zc) & np.isfinite(zt2)
        h = ax.hist2d(zt2[ok], zc[ok], bins=120, range=[[0, 6.2], [0, 6.2]],
                      cmap="magma", norm=norm)
        ax.plot([0, 6.2], [0, 6.2], color="white", lw=1, ls="--")
        ax.set_xlabel(r"$z_{\rm desi}$", fontsize=20)
        ax.set_ylabel("estimated $z$", fontsize=20)
        ax.set_xlim(0, 6.2)
        ax.set_ylim(0, 6.2)
        ax.set_aspect("equal")
        ax.set_title(title, fontsize=22)
        ax.tick_params(labelsize=15)
    fig.suptitle(f"Estimated redshift vs {tname} (held-out test set, G < 20)",
                 fontsize=22)
    fig.subplots_adjust(left=0.07, right=0.88, top=0.92, bottom=0.11, wspace=0.3)
    cbar_ax = fig.add_axes([0.90, 0.15, 0.015, 0.7])
    cbar = fig.colorbar(h[3], cax=cbar_ax)
    cbar.set_label("log density", fontsize=18)
    cbar.ax.tick_params(labelsize=15)
    fig.savefig(f"{PLOTS}/spherex_z_est_scatter{suf}.png", dpi=130, bbox_inches="tight")
    plt.close(fig)
    print(f"wrote {PLOTS}/spherex_z_est_scatter{suf}.png")

    # ---- outlier fraction vs G (side by side) ----
    G = np.asarray(base["phot_g_mean_mag"], dtype=float)
    G_maxs = np.round(np.arange(18.0, 20.01, 0.1), 1)
    dz_threshs = [0.01, 0.1]
    ylims = [0.16, 0.06]

    model_lines = [
        (r"$z_{\rm quaia}$", zs["base"], BASE, "-"),
        (r"$z_{\rm spherex}$", z_spherex, SPHERE_ALONE, "-"),
        (r"$z_{\rm queerexia}$", zs["agree_raw"], AGREE_RAW, "-"),
    ]
    z_v1 = load_quaia_v1_z(source_id)
    v1_line = (r"Quaia v1", z_v1, "#000000", "--")

    zt = z_truth[i_test]
    G_t = G[i_test]

    def _draw(lines, fname):
        fig, axes = plt.subplots(1, 2, figsize=(11, 6.0))
        for ax, dz_thresh, ylim in zip(axes, dz_threshs, ylims):
            for (mlabel, z_mod, mcolor, mls) in lines:
                dz = (z_mod[i_test] - zt) / (1 + zt)
                finite = np.isfinite(dz)
                f_out = np.array([np.mean(np.abs(dz[(G_t < Gm) & finite]) > dz_thresh)
                                  for Gm in G_maxs])
                ax.plot(G_maxs, f_out, color=mcolor, ls=mls, lw=2)
            ax.set_ylim(0, ylim)
            ax.set_xlim(G_maxs.min(), G_maxs.max())
            ax.set_xlabel("maximum G cut", fontsize=12)
            ax.text(0.03, 0.93, rf"$dz_\mathrm{{thresh}}={dz_thresh}$",
                    transform=ax.transAxes, va="top", ha="left", fontsize=13)
            ax.tick_params(labelsize=11)

        axes[0].set_ylabel("outlier fraction,\n"
                           r"$f(|z-z_{\rm desi}|/(1+z_{\rm desi})>dz_{\rm thresh})$",
                           fontsize=13)
        fig.suptitle(f"Outlier fraction vs G — {tname} test set", fontsize=15)

        handles = [Line2D([], [], color=mcolor, ls=mls, lw=2)
                   for (_, _, mcolor, mls) in lines]
        labels = [mlabel for (mlabel, _, _, _) in lines]
        fig.legend(handles=handles, labels=labels, loc="lower center",
                   ncol=len(lines), frameon=False, fontsize=12)

        fig.tight_layout(rect=[0, 0.08, 1, 0.95])
        fig.savefig(fname, dpi=130)
        plt.close(fig)
        print(f"wrote {fname}")

    _draw(model_lines, f"{PLOTS}/spherex_z_est_outlier_vs_G{suf}.png")
    _draw(model_lines + [v1_line], f"{PLOTS}/spherex_z_est_outlier_vs_G_v1{suf}.png")

    return metrics


def make_full_zdist():
    """Whole-sample redshift distribution (all G < 20 sources)."""
    base_full = Table.read(f"{DATA}/redshift_estimates/redshifts_spz_dr4_G20_base_desi.fits", memmap=True)
    agree_full = Table.read(f"{DATA}/redshift_estimates/redshifts_spz_dr4_G20_agree_raw_desi.fits", memmap=True)
    z_qsoc = np.asarray(base_full["redshift_qsoc"], dtype=float)
    z_quaia = np.asarray(base_full["redshift_spz"], dtype=float)
    z_queerexia = np.asarray(agree_full["redshift_spz"], dtype=float)
    sid = np.asarray(base_full["source_id"], dtype=np.int64)

    sx = Table.read(f"{DATA}/quaia2.0_spherex_updated_redshifts.fits", memmap=True)
    sid_sx = np.asarray(sx["source_id"], dtype=np.int64)
    zs_sx = np.asarray(sx["z_spherex"], dtype=float)
    order = {s: i for i, s in enumerate(sid_sx)}
    z_spherex = np.array([zs_sx[order[s]] for s in sid], dtype=float)

    bins = np.linspace(0, 6.5, 100)
    fig, ax = plt.subplots(figsize=(8, 4.1))
    for zlabel, z, color in [
        (r"$z_{\rm qsoc}$", z_qsoc, QSOC),
        (r"$z_{\rm quaia}$", z_quaia, BASE),
        (r"$z_{\rm spherex}$", z_spherex, SPHERE_ALONE),
        (r"$z_{\rm queerexia}$", z_queerexia, AGREE_RAW),
    ]:
        zc = z[np.isfinite(z)]
        ax.hist(zc, bins=bins, histtype="step", color=color, lw=2.0,
                density=False, label=zlabel)
    ax.set_xlabel("redshift $z$", fontsize=14)
    ax.set_ylabel("number", fontsize=14)
    ax.set_xlim(0, 6.2)
    ax.set_title("Redshift distribution — full G < 20 sample", fontsize=15)
    ax.tick_params(labelsize=12)
    ax.legend(frameon=False, fontsize=12)
    fig.tight_layout()
    fig.savefig(f"{PLOTS}/spherex_z_est_zdist_desi.png", dpi=130)
    plt.close(fig)
    print(f"wrote {PLOTS}/spherex_z_est_zdist_desi.png")


def main():
    analyze("sdss", make_plots=False)
    analyze("desi", make_plots=True)
    make_full_zdist()
    print("done")


if __name__ == "__main__":
    main()
