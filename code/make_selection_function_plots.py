"""Selection-function maps: zodi vs no-zodi, for both G cuts (2x2)."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib as mpl
import healpy as hp

DATA = "/scratch/users/kstoreyf/quaia2.0/data/maps"
OUT = "/home/users/kstoreyf/quaia2.0-selfunc-docs/docs/plots"

CMAP = "plasma"
VMIN, VMAX = 0.0, 1.0


def main():
    panels = [
        ("20.0", ""),
        ("20.0", "_nozodi"),
        ("20.5", ""),
        ("20.5", "_nozodi"),
    ]

    norm = mpl.colors.Normalize(vmin=VMIN, vmax=VMAX)
    cmap = plt.get_cmap(CMAP)

    fig = plt.figure(figsize=(12, 7))
    for i, (gcut, tag) in enumerate(panels):
        fn = f"{DATA}/selection_function_NSIDE64_G{gcut}{tag}.fits"
        m = hp.read_map(fn)
        label = f"G < {gcut}" + (" (no zodi)" if tag else " (zodi)")
        hp.mollview(
            m, fig=fig, sub=(2, 2, i + 1), coord=["C", "G"],
            cmap=cmap, norm=norm, min=VMIN, max=VMAX,
            title=label, cbar=False,
        )
        hp.graticule()

    cax = fig.add_axes([0.93, 0.11, 0.02, 0.77])
    sm = mpl.cm.ScalarMappable(cmap=cmap, norm=norm)
    sm.set_array([])
    cb = fig.colorbar(sm, cax=cax)
    cb.set_label("completeness")

    fig.savefig(f"{OUT}/selection_function_grid.png", dpi=150,
                bbox_inches="tight")
    plt.close(fig)
    print(f"wrote selection_function_grid.png")


if __name__ == "__main__":
    main()
