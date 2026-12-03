"""Split each Quaia 2.0.0 catalog (G < 20.0, G < 20.5) into two tomographic
bins at the median redshift, writing two sub-catalogs per magnitude cut.

Output naming:
  quaia2.0.0_G<cut>_zbin0.fits  (z < median)
  quaia2.0.0_G<cut>_zbin1.fits  (z >= median)
"""
import os

import numpy as np
from astropy.table import Table

DATA = "/scratch/users/kstoreyf/quaia2.0/data"

MAG_CUTS = [20.0, 20.5]


def main():
    for gcut in MAG_CUTS:
        fn = f"{DATA}/quaia2.0.0_G{gcut}.fits"
        t = Table.read(fn, memmap=True)
        z = np.asarray(t["redshift_quaia"], dtype=np.float64)
        med = np.median(z[np.isfinite(z)])
        bin0 = z < med
        bin1 = ~bin0

        for i, mask in enumerate([bin0, bin1]):
            out = f"{DATA}/quaia2.0.0_G{gcut}_zbin{i}.fits"
            t[mask].write(out, overwrite=True)
            print(f"G < {gcut}: median z = {med:.4f}; "
                  f"zbin{i} N = {int(mask.sum()):,} -> {os.path.basename(out)}")


if __name__ == "__main__":
    main()
