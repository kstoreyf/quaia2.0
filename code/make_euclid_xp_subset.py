"""Package BP/RP XP spectra for the Euclid DR1-matched Gaia sources.

Reads the Euclid cross-match CSV and produces two files, both keyed by
``gaia_source_id`` in the CSV's original row order (Euclid columns appended):

  1. ``quaia2.0_euclid_xp_coeffs.parquet`` -- raw BP/RP coefficients + errors
     (NO correlation matrices), subset from ``gaia_dr4_qso_xp.parquet``.
  2. ``quaia2.0_euclid_xp_flux.h5`` -- calibrated flux + flux_error + wave,
     subset from ``quaia2.0_xp_flux.h5`` / ``quaia2.0_xp_flux_error.h5``.

No re-calibration is performed; both inputs are already complete for the full
candidate set.
"""

import numpy as np
import h5py
import pandas as pd
import pyarrow.parquet as pq

CSV = "/scratch/users/kstoreyf/quaia2.0/data/gaia_dr4_ids_with_euclid_dr1_spectrum.csv"
PARQUET = "/scratch/users/kstoreyf/quaia2.0/data/gaia_dr4_qso_xp.parquet"
FLUX = "/scratch/users/kstoreyf/quaia2.0/data/quaia2.0_xp_flux.h5"
ERR = "/scratch/users/kstoreyf/quaia2.0/data/quaia2.0_xp_flux_error.h5"
OUT_PARQUET = "/scratch/users/kstoreyf/quaia2.0/data/quaia2.0_euclid_xp_coeffs.parquet"
OUT_H5 = "/scratch/users/kstoreyf/quaia2.0/data/quaia2.0_euclid_xp_flux.h5"

# XP columns (everything gaia_dr4_qso_xp.parquet stores; correlations are not
# present in that file and are intentionally excluded).
XP_COLS = [
    "source_id", "solution_id",
    "bp_basis_function_id", "rp_basis_function_id",
    "bp_n_parameters", "rp_n_parameters",
    "bp_n_relevant_bases", "rp_n_relevant_bases",
    "bp_coefficients", "rp_coefficients",
    "bp_coefficient_errors", "rp_coefficient_errors",
    "bp_standard_deviation", "rp_standard_deviation",
    "spec_proc_flag",
]


def main():
    df_csv = pd.read_csv(CSV)
    ids = df_csv["gaia_source_id"].astype(np.int64).to_numpy()
    print(f"euclid sources: {len(ids)}", flush=True)

    # ---- 1. raw coefficients + errors ----
    tbl = pq.read_table(PARQUET, columns=XP_COLS,
                        filters=[("source_id", "in", ids.tolist())])
    dfp = tbl.to_pandas()
    print(f"parquet subset rows: {len(dfp)}", flush=True)
    assert len(dfp) == len(ids), \
        f"parquet subset {len(dfp)} != {len(ids)} euclid ids"

    pos = {int(s): i for i, s in enumerate(dfp["source_id"])}
    rowidx = np.array([pos[int(s)] for s in ids], dtype=np.int64)
    dfp = dfp.iloc[rowidx].reset_index(drop=True)
    for c in ["euclid_source_id", "ra", "dec", "sep_arcsec"]:
        dfp[c] = df_csv[c].to_numpy()
    dfp.to_parquet(OUT_PARQUET, compression="zstd", index=False)
    print(f"wrote {OUT_PARQUET} ({len(dfp)} rows)", flush=True)

    # ---- 2. calibrated flux + error ----
    with h5py.File(FLUX, "r") as f:
        sid_flux = f["meta"]["source_id"][:]
        wave = f["spectra"]["wave"][:]
        posf = np.searchsorted(sid_flux, ids)
        assert (sid_flux[posf] == ids).all(), "flux source_id mismatch"
        s = np.argsort(posf, kind="stable")
        flux_sub = f["spectra"]["flux"][posf[s]]  # increasing indices
        inv = np.empty_like(s)
        inv[s] = np.arange(len(s))
        flux_out = flux_sub[inv]
        nw = flux_out.shape[1]

    with h5py.File(ERR, "r") as f:
        err_out = f["spectra"]["flux_error"][posf[s]][inv]

    with h5py.File(OUT_H5, "w") as f:
        meta = f.create_group("meta")
        meta.create_dataset("source_id", data=ids)
        meta.create_dataset("euclid_source_id",
                            data=df_csv["euclid_source_id"].astype(np.int64).to_numpy())
        meta.create_dataset("ra", data=df_csv["ra"].astype(np.float64).to_numpy())
        meta.create_dataset("dec", data=df_csv["dec"].astype(np.float64).to_numpy())
        meta.create_dataset("sep_arcsec",
                            data=df_csv["sep_arcsec"].astype(np.float64).to_numpy())
        spec = f.create_group("spectra")
        spec.create_dataset("wave", data=wave)
        spec.create_dataset("flux", data=flux_out, chunks=(256, nw),
                            compression="gzip")
        spec.create_dataset("flux_error", data=err_out, chunks=(256, nw),
                            compression="gzip")
    print(f"wrote {OUT_H5} (flux+error {flux_out.shape}, wave {nw})", flush=True)


if __name__ == "__main__":
    main()
