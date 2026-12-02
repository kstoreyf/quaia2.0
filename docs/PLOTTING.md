# Plotting conventions

Check this file before making any new plot.

## Colors

| Quantity | Color | Hex |
|----------|-------|-----|
| Gaia     | black | `#000000` |
| DESI     | burnt orange | `#cc5500` |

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
