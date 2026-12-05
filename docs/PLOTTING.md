# Plotting conventions

Check this file before making any new plot.

## Colors

| Quantity | Color | Hex |
|----------|-------|-----|
| Gaia     | black | `#000000` |
| DESI     | burnt orange | `#cc5500` |
| SPHEREx  | purple | `#9c27b0` |

- Anything representing **Gaia** data (candidates, photometry, redshifts) → **black**.
- Anything representing **DESI** data (spectra, spectroscopic redshifts, footprint) → **burnt orange** `#cc5500`.
- In a two-population figure (e.g. Gaia vs DESI redshift comparison), color the
  axis labels/legend the same way: Gaia axis → black, DESI axis → purple.

## Histograms

Always use **step histograms** (no fill): `histtype='step'` (or `ax.step`).

## Example

```python
GAIA = '#000000'
DESI = '#cc5500'

ax.hist(desi_vals, bins=..., histtype='step', color=DESI, linewidth=1.5)
ax.hist(gaia_vals, bins=..., histtype='step', color=GAIA, linewidth=1.5)
```

## Decontamination plots

Style copied from the latest paper-figures notebook (now kept in this repo at
`notebooks/2023-10-08_paper_figures.ipynb`, "Decontamination" section). Match
these plots exactly once SDSS labels are available (see PIPELINE.md).

**Colors** (scatter populations):

| Population | Color |
|------------|-------|
| SDSS quasars | blue |
| SDSS stars | brown |
| SDSS galaxies | orange |
| MCs × Gaia candidates | magenta |

**Colormaps** (via `utils.shiftedColorMap`):

```python
cmap_blues = utils.shiftedColorMap(matplotlib.cm.Blues,      start=0.2, midpoint=0.6,  stop=1.0)
cmap_hist  = utils.shiftedColorMap(matplotlib.cm.inferno_r,  start=0.1, midpoint=0.55, stop=1.0)
cmap_anim  = utils.shiftedColorMap(matplotlib.cm.plasma_r,   start=0.2, midpoint=0.6,  stop=1.0)
```

**Font sizes** (`matplotlib.rcParams`): ticks 18, axis labels 22, titles 24,
legend 18, sans-serif, `usetex=True`.

**Scatter**: `alpha=0.15, s=0.7`.

**Two figures** (both 3 rows of panels):
1. `G_pm.png` — proper motion vs G (log pm), one column; pm cut drawn as a black
   line with grey `fill_between(alpha=0.15)` above it.
2. `color_color.png` — two columns: `G-W1` vs `W1-W2` (left), `BP-G` vs `G-RP`
   (right); color cuts drawn black with grey fill.

Row layout for both: (1) labeled sources, (2) labeled sources × superset,
(3) superset density only.
