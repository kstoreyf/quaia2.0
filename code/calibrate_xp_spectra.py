#!/usr/bin/env python3
"""Calibrate DR4 XP coefficients -> flux on the fly, saving only the result.

Reads the BP/RP coefficients + errors + correlations + std directly from the Oak
``XpContinuousMeanSpectrum`` mirror, calibrates each source with gaiaxpy, and
writes only the calibrated flux and flux_error (float32) to two separate HDF5
files.  The correlation matrices are used transiently and never written to disk.

Output:
  quaia2.0_xp_flux.h5        /meta/source_id, /spectra/wave, /spectra/flux
  quaia2.0_xp_flux_error.h5  /meta/source_id, /spectra/flux_error

Both files share the same source_id order, so they can be joined independently.

Resumable: re-running skips source_ids already present in the flux file.
"""

import argparse
import glob
import os

import numpy as np
import h5py
import pandas as pd
import pyarrow.parquet as pq
from gaiaxpy import calibrate

BASE = "/oak/stanford/projects/c4u/data/gaia/dr4/Spectroscopy/XpContinuousMeanSpectrum/data"
CAND_PATH = "/scratch/users/kstoreyf/quaia2.0/data/candidate_source_ids.npy"
OUT_FLUX = "/scratch/users/kstoreyf/quaia2.0/data/quaia2.0_xp_flux.h5"
OUT_ERR = "/scratch/users/kstoreyf/quaia2.0/data/quaia2.0_xp_flux_error.h5"

COLS = [
    "source_id", "solution_id",
    "bp_n_parameters", "rp_n_parameters",
    "bp_n_relevant_bases", "rp_n_relevant_bases",
    "bp_coefficients", "rp_coefficients",
    "bp_coefficient_errors", "rp_coefficient_errors",
    "bp_coefficient_correlations", "rp_coefficient_correlations",
    "bp_standard_deviation", "rp_standard_deviation",
]

DEFAULT_BATCH = 2000


def file_minmax(path):
    pf = pq.ParquetFile(path)
    md = pf.metadata
    mn, mx = None, None
    for j in range(md.num_row_groups):
        rg = md.row_group(j)
        for i in range(rg.num_columns):
            c = rg.column(i)
            if c.path_in_schema == "source_id":
                if c.statistics is not None and c.statistics.has_min_max:
                    mn = c.statistics.min if mn is None else min(mn, c.statistics.min)
                    mx = c.statistics.max if mx is None else max(mx, c.statistics.max)
                else:
                    return None, None
    return mn, mx


def load_done(fn):
    if not os.path.exists(fn):
        return set()
    with h5py.File(fn, "r") as f:
        return set(f["meta"]["source_id"][:].tolist())


def init_outputs(sampling):
    wave = np.asarray(sampling, dtype=np.float64)
    nw = len(wave)

    with h5py.File(OUT_FLUX, "w") as f:
        meta = f.create_group("meta")
        meta.create_dataset("source_id", shape=(0,), maxshape=(None,),
                            dtype=np.int64)
        spec = f.create_group("spectra")
        spec.create_dataset("wave", data=wave)
        spec.create_dataset("flux", shape=(0, nw), maxshape=(None, nw),
                            dtype=np.float32, chunks=(256, nw),
                            compression="gzip")

    with h5py.File(OUT_ERR, "w") as f:
        meta = f.create_group("meta")
        meta.create_dataset("source_id", shape=(0,), maxshape=(None,),
                            dtype=np.int64)
        spec = f.create_group("spectra")
        spec.create_dataset("flux_error", shape=(0, nw), maxshape=(None, nw),
                            dtype=np.float32, chunks=(256, nw),
                            compression="gzip")


def append_batch(sids, flux, flux_err):
    sids = np.asarray(sids, dtype=np.int64)
    flux = np.asarray(flux, dtype=np.float32)
    flux_err = np.asarray(flux_err, dtype=np.float32)

    with h5py.File(OUT_FLUX, "a") as f:
        n = f["meta"]["source_id"].shape[0]
        f["meta"]["source_id"].resize(n + len(sids), axis=0)
        f["meta"]["source_id"][n:] = sids
        f["spectra"]["flux"].resize(n + len(sids), axis=0)
        f["spectra"]["flux"][n:] = flux

    with h5py.File(OUT_ERR, "a") as f:
        n = f["meta"]["source_id"].shape[0]
        f["meta"]["source_id"].resize(n + len(sids), axis=0)
        f["meta"]["source_id"][n:] = sids
        f["spectra"]["flux_error"].resize(n + len(sids), axis=0)
        f["spectra"]["flux_error"][n:] = flux_err


def main():
    global OUT_FLUX, OUT_ERR
    ap = argparse.ArgumentParser()
    ap.add_argument("--batch-size", type=int, default=DEFAULT_BATCH)
    ap.add_argument("--limit", type=int, default=None,
                    help="process at most this many candidates (for testing)")
    ap.add_argument("--out-flux", default=OUT_FLUX)
    ap.add_argument("--out-err", default=OUT_ERR)
    args = ap.parse_args()
    OUT_FLUX, OUT_ERR = args.out_flux, args.out_err

    print("loading candidates", flush=True)
    cand = np.sort(np.load(CAND_PATH))

    print("building file index", flush=True)
    files = sorted(glob.glob(os.path.join(BASE, "region=*", "*", "*.parquet")))
    mins, maxs, paths = [], [], []
    dropped = 0
    for f in files:
        mn, mx = file_minmax(f)
        if mn is None or mx is None:
            dropped += 1
            continue
        mins.append(mn)
        maxs.append(mx)
        paths.append(f)
    mins = np.array(mins, dtype=np.int64)
    maxs = np.array(maxs, dtype=np.int64)
    paths = np.array(paths, dtype=object)
    order = np.argsort(mins)
    mins, maxs, paths = mins[order], maxs[order], paths[order]
    print(f"files: {len(paths)}, dropped(no stats): {dropped}", flush=True)

    print("mapping candidates -> files", flush=True)
    idx = np.searchsorted(mins, cand, side="right") - 1
    idx = np.clip(idx, 0, len(paths) - 1)
    valid = (cand >= mins[idx]) & (cand <= maxs[idx])
    file_ids = idx[valid]
    valid_cand = cand[valid]
    print(f"candidates within a file range: {valid.sum():,}", flush=True)

    sort = np.argsort(file_ids, kind="stable")
    file_ids = file_ids[sort]
    valid_cand = valid_cand[sort]

    done = load_done(OUT_FLUX)
    if done:
        keep = ~np.isin(valid_cand, list(done))
        file_ids = file_ids[keep]
        valid_cand = valid_cand[keep]
        print(f"resuming: skipped {len(done):,} done, "
              f"{len(valid_cand):,} remaining", flush=True)

    if args.limit is not None:
        file_ids = file_ids[:args.limit]
        valid_cand = valid_cand[:args.limit]
        print(f"limit: processing {len(valid_cand):,} candidates", flush=True)

    boundaries = np.searchsorted(file_ids, np.arange(len(paths) + 1))

    # process files in order, batching candidates for calibration
    buffer = []
    initialized = False
    n_done = 0

    def calibrate_and_append(df):
        nonlocal initialized, n_done
        print(f"calibrating {len(df)} sources ...", flush=True)
        spec, sampling = calibrate(df, release="dr4",
                                   input_correction=True, save_file=False)
        if not os.path.exists(OUT_FLUX):
            init_outputs(sampling)
            initialized = True
        sids = np.asarray(spec["source_id"], dtype=np.int64)
        flux = np.vstack([np.asarray(x) for x in spec["flux"]])
        flux_err = np.vstack([np.asarray(x) for x in spec["flux_error"]])
        append_batch(sids, flux, flux_err)
        n_done += len(sids)
        print(f"  appended {len(sids)} (total {n_done:,})", flush=True)

    for f in range(len(paths)):
        lo, hi = boundaries[f], boundaries[f + 1]
        if lo == hi:
            continue
        want = valid_cand[lo:hi]
        tbl = pq.read_table(paths[f], columns=COLS,
                            filters=[("source_id", "in", want.tolist())])
        if tbl.num_rows == 0:
            continue
        buffer.append(tbl.to_pandas())

        if sum(len(r) for r in buffer) >= args.batch_size:
            df = pd.concat(buffer, ignore_index=True)
            keep = df.iloc[args.batch_size:]
            buffer = [keep] if len(keep) else []
            calibrate_and_append(df.iloc[:args.batch_size])

    if buffer:
        calibrate_and_append(pd.concat(buffer, ignore_index=True))

    print(f"DONE. calibrated {n_done:,} sources -> "
          f"{OUT_FLUX} / {OUT_ERR}", flush=True)


if __name__ == "__main__":
    main()
