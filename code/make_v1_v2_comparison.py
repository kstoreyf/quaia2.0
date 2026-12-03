"""Compare Quaia 2.0.0 (DR4) against Quaia v1 (orig, DR3) at the same
magnitude cuts (G < 20.0 and G < 20.5).

Produces:
  - overlapping / non-overlapping source counts (via the DR4->DR3
    ``dr3_neighbourhood`` cross-match, since Gaia ``source_id`` is unstable
    across releases), printed to stdout and written to a summary text file.
  - redshift-distribution step histograms (``redshift_quaia``) of the two
    catalogs at each magnitude cut.
  - outlier-fraction plots of ``redshift_quaia`` against SDSS DR16Q
    spectroscopic redshifts (|z - z_sdss| / (1 + z_sdss)), both as a function
    of cumulative G limit and at fixed thresholds.

Colors follow docs/PLOTTING.md: Quaia 2.0.0 (this work) -> black, Quaia v1
(DR3) -> green (the DR3 comparison colour used in make_comparison_plots.py).
"""

import os

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from astropy.table import Table

DATA = "/scratch/users/kstoreyf/quaia2.0/data"
PLOTS = "/home/users/kstoreyf/quaia2.0/docs/plots"
DR3 = "/home/users/kstoreyf/gaia-quasars-lss/data"

XMATCH_FN = f"{DATA}/dr3_neighbourhood_candidates-result.fits"

SDSS_DR4_FN = f"{DATA}/quasars_sdss_xgaiaall_dr4.fits"
SDSS_DR3_FN = f"{DR3}/quasars_sdss_xgaia.csv"

V2 = "#000000"        # Quaia 2.0.0 (this work) -> black
V1 = "#2ca02c"        # Quaia v1 (orig, DR3) -> green

MAG_CUTS = [20.0, 20.5]


def load_catalog(glabel, v2=True):
    """Return (source_id, redshift_quaia, g) for a catalog at G < glabel."""
    base = "quaia2.0.0" if v2 else "quaia"
    fn = f"{DATA}/{base}_G{glabel}.fits" if v2 else f"{DR3}/quaia_G{glabel}.fits"
    t = Table.read(fn, memmap=True)
    sid = np.asarray(t["source_id"], dtype=np.int64)
    z = np.asarray(t["redshift_quaia"], dtype=np.float64)
    g = np.asarray(t["phot_g_mean_mag"], dtype=np.float64)
    return sid, z, g


def load_dr3_mapping():
    """Return arrays (dr4_sid, dr3_sid) for probable DR4->DR3 matches."""
    xm = Table.read(XMATCH_FN, memmap=True)
    pm = np.asarray(xm["probable_match"], dtype=bool)
    dr4 = np.asarray(xm["dr4_source_id"], dtype=np.int64)[pm]
    dr3 = np.asarray(xm["dr3_source_id"], dtype=np.int64)[pm]
    return dr4, dr3


def merge_sdss_z(sid, zcol="z_sdss", v2=True):
    """Return z_sdss aligned to `sid` (NaN where no SDSS match), for the DR4
    or DR3 SDSS cross-match."""
    fn = SDSS_DR4_FN if v2 else SDSS_DR3_FN
    t = Table.read(fn) if not v2 else Table.read(fn, memmap=True)
    s = np.asarray(t["source_id"], dtype=np.int64)
    zs = np.asarray(t[zcol], dtype=np.float64)
    order = np.argsort(s)
    s, zs = s[order], zs[order]
    idx = np.searchsorted(s, sid)
    idx = np.clip(idx, 0, len(s) - 1)
    bad = s[idx] != sid
    out = zs[idx].astype(np.float64)
    out[bad] = np.nan
    return out


def main():
    os.makedirs(PLOTS, exist_ok=True)

    dr4_map, dr3_map = load_dr3_mapping()
    dr3_map_sorted = np.sort(np.unique(dr3_map))

    summary_lines = ["Quaia 2.0.0 (DR4) vs Quaia v1 (DR3) — source-level comparison\n"]

    for glabel in MAG_CUTS:
        sid2, z2, g2 = load_catalog(glabel, v2=True)
        sid1, z1, g1 = load_catalog(glabel, v2=False)

        n2 = len(sid2)
        n1 = len(sid1)

        # DR4 -> DR3 mapping for v2 sources, then membership in v1 catalog.
        order = np.argsort(dr4_map)
        d4s = dr4_map[order]
        d3s = dr3_map[order]
        p = np.searchsorted(d4s, sid2)
        p = np.clip(p, 0, len(d4s) - 1)
        ok = d4s[p] == sid2
        matched_dr3 = d3s[p].copy()
        matched_dr3[~ok] = -1

        in_v1 = np.isin(matched_dr3, np.asarray(sid1, dtype=np.int64)) & ok
        n_overlap_v2 = int(in_v1.sum())
        n_v2_only = n2 - n_overlap_v2

        # v1 sources whose DR3 id is reached by some v2 source (overlap from v1 side)
        reached_dr3 = np.unique(matched_dr3[ok])
        n_overlap_v1 = int(np.isin(np.asarray(sid1, dtype=np.int64), reached_dr3).sum())
        n_v1_only = n1 - n_overlap_v1

        summary_lines.append(
            f"G < {glabel}:\n"
            f"  Quaia v1 (DR3)       : {n1:>9,}\n"
            f"  Quaia 2.0.0 (DR4)    : {n2:>9,}\n"
            f"  overlap              : {n_overlap_v2:>9,}\n"
            f"  v1 only              : {n_v1_only:>9,}\n"
            f"  v2 only              : {n_v2_only:>9,}\n"
        )

        # ---- redshift distribution ---------------------------------------
        fig, ax = plt.subplots(figsize=(8, 5))
        zbins = np.linspace(0, 6.5, 100)
        z2f = z2[np.isfinite(z2)]
        z1f = z1[np.isfinite(z1)]
        ax.hist(z1f, bins=zbins, histtype="step", color=V1, lw=2.0,
                density=True, label=f"Quaia v1 (N = {n1:,})")
        ax.hist(z2f, bins=zbins, histtype="step", color=V2, lw=2.0,
                density=True, label=f"Quaia 2.0.0 (N = {n2:,})")
        ax.set_xlabel(r"redshift $z_{\mathrm{quaia}}$")
        ax.set_ylabel("normalized number of objects")
        ax.set_xlim(0, 6.2)
        ax.set_title(rf"Redshift distribution ($G < {glabel}$)")
        ax.legend(frameon=False)
        fig.tight_layout()
        fig.savefig(f"{PLOTS}/v1v2_redshift_dist_G{glabel}.png", dpi=130)
        plt.close(fig)

        # ---- outlier fraction vs SDSS ------------------------------------
        z_sdss2 = merge_sdss_z(sid2, zcol="z_sdss", v2=True)
        z_sdss1 = merge_sdss_z(sid1, zcol="z", v2=False)

        eta2 = np.abs(z2 - z_sdss2) / (1.0 + z_sdss2)
        eta1 = np.abs(z1 - z_sdss1) / (1.0 + z_sdss1)
        ok2 = np.isfinite(eta2)
        ok1 = np.isfinite(eta1)

        dz_threshs = [0.01, 0.1, 0.2]
        for t in dz_threshs:
            f2 = np.mean(eta2[ok2] > t)
            f1 = np.mean(eta1[ok1] > t)
            summary_lines.append(
                f"    eta>{t}: v1={f1*100:5.2f}%  v2={f2*100:5.2f}%"
            )
        summary_lines.append("")

        # vs cumulative G limit
        G_maxs = np.round(np.arange(18.0, glabel + 0.011, 0.1), 1)
        lss = ["-", "--", ":"]
        fig, ax = plt.subplots(figsize=(7, 4.5))
        for it, t in enumerate(dz_threshs):
            f2 = np.array([np.mean(eta2[ok2][g2[ok2] < Gm] > t) for Gm in G_maxs])
            f1 = np.array([np.mean(eta1[ok1][g1[ok1] < Gm] > t) for Gm in G_maxs])
            ax.plot(G_maxs, f2, color=V2, ls=lss[it], lw=2)
            ax.plot(G_maxs, f1, color=V1, ls=lss[it], lw=2)
        ax.set_xlabel(r"$G_{\mathrm{max}}$")
        ax.set_ylabel("outlier fraction,\n"
                      rf"$f(|z-z_{{\mathrm{{SDSS}}}}|/(1+z_{{\mathrm{{SDSS}}}}))"
                      rf">dz_{{\mathrm{{thresh}}}})$")
        ax.set_xlim(G_maxs.min(), G_maxs.max())
        ax.set_ylim(0.0, 0.5)
        ax.set_title(rf"Outlier fraction vs cumulative G limit ($G < {glabel}$)")

        sample_handles = [Line2D([], [], color=V2, lw=2, label="Quaia 2.0.0 (DR4)"),
                          Line2D([], [], color=V1, lw=2, label="Quaia v1 (DR3)")]
        thresh_handles = [Line2D([], [], color="grey", ls=lss[it], lw=2,
                                 label=rf"$dz_{{\mathrm{{thresh}}}}={t}$")
                          for it, t in enumerate(dz_threshs)]
        leg1 = ax.legend(handles=sample_handles, loc="upper left", frameon=False)
        ax.add_artist(leg1)
        ax.legend(handles=thresh_handles, loc="upper right", frameon=False)

        fig.tight_layout()
        fig.savefig(f"{PLOTS}/v1v2_outlier_fraction_G{glabel}.png", dpi=130)
        plt.close(fig)

    text = "\n".join(summary_lines)
    print(text)
    with open(f"{PLOTS}/v1v2_comparison.txt", "w") as fh:
        fh.write(text)

    print("done")


if __name__ == "__main__":
    main()
