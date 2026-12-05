"""Build quaia2.0.1_G20.0.fits.

The Quaia 2.0.0 G < 20 catalog with the SPHEREx redshifts added as new columns:
  - z_spherex     : SPHEREx template-scan redshift (NaN where no spectrum)
  - use_spherex_z : flag, True where the SPHEREx line detection is confident
  - z_queerexia   : two-step agreement blend (DESI-trained) of z_qsoc + z_spherex

All three inputs share the same 791,303 source_ids (the G < 20 clean catalog).
"""

import numpy as np
from astropy.table import Table

DATA = "/scratch/users/kstoreyf/quaia2.0/data"
FN_BASE = f"{DATA}/quaia2.0.0_G20.0.fits"
FN_SPHEREX = f"{DATA}/quaia2.0_spherex_updated_redshifts.fits"
FN_BASE_DESI = f"{DATA}/redshift_estimates/redshifts_spz_dr4_G20_base_desi.fits"
FN_AGREE = f"{DATA}/redshift_estimates/redshifts_spz_dr4_G20_agree_raw_desi.fits"
FN_OUT = f"{DATA}/quaia2.0.1_G20.0.fits"


def align_to(ref_sid, tab, col):
    """Return tab[col] aligned to ref_sid order (fill NaN/False where unmatched)."""
    sid = np.asarray(tab["source_id"], dtype=np.int64)
    vals = np.asarray(tab[col])
    order = np.argsort(sid)
    sid, vals = sid[order], vals[order]
    idx = np.searchsorted(sid, ref_sid)
    idx = np.clip(idx, 0, len(sid) - 1)
    out = vals[idx].copy()
    bad = sid[idx] != ref_sid
    if bad.any():
        if out.dtype.kind == "b":
            out[bad] = False
        else:
            out[bad] = np.nan
    return out


def main():
    base = Table.read(FN_BASE)
    sid = np.asarray(base["source_id"], dtype=np.int64)

    # DESI-trained z_quaia (replaces the SDSS-trained redshift_quaia)
    base_desi = Table.read(FN_BASE_DESI, memmap=True)
    base["redshift_quaia"] = align_to(sid, base_desi, "redshift_spz").astype(float)
    base["redshift_quaia_err"] = align_to(sid, base_desi, "redshift_spz_err").astype(float)

    sx = Table.read(FN_SPHEREX, memmap=True)
    z_spherex = align_to(sid, sx, "z_spherex").astype(float)
    use_flag = align_to(sid, sx, "use_spherex_z").astype(bool)

    agree = Table.read(FN_AGREE, memmap=True)
    z_queerexia = align_to(sid, agree, "redshift_spz").astype(float)

    base["z_spherex"] = z_spherex
    base["use_spherex_z"] = use_flag
    base["z_queerexia"] = z_queerexia

    base.write(FN_OUT, overwrite=True)
    print(f"wrote {FN_OUT}")
    print(f"  rows = {len(base)}, columns = {list(base.colnames)}")
    print(f"  z_spherex finite = {np.isfinite(z_spherex).sum()} / {len(z_spherex)}")
    print(f"  use_spherex_z True = {use_flag.sum()}")


if __name__ == "__main__":
    main()
