"""Assemble a reduced XP parquet (coefficients + errors, NO correlations) from
the chunk files written by build_xp.py.

Reads only the spec/error columns out of each chunk (skipping the large
correlation arrays), and writes them into a single parquet. This is a fast
"initial build" of the spectra while the full (correlation-including) build is
still running.
"""
import glob
import os

import pyarrow.parquet as pq

CHUNK_DIR = "/scratch/users/kstoreyf/quaia2.0/data/xp_chunks"
OUT = "/scratch/users/kstoreyf/quaia2.0/data/gaia_dr4_qso_xp_spec.parquet"

# Everything build_xp.py stores except the correlation matrices.
COLS = [
    "source_id",
    "solution_id",
    "bp_basis_function_id",
    "rp_basis_function_id",
    "bp_n_parameters",
    "rp_n_parameters",
    "bp_n_relevant_bases",
    "rp_n_relevant_bases",
    "bp_coefficients",
    "rp_coefficients",
    "bp_coefficient_errors",
    "rp_coefficient_errors",
    "bp_standard_deviation",
    "rp_standard_deviation",
    "spec_proc_flag",
]


def main():
    chunks = sorted(glob.glob(os.path.join(CHUNK_DIR, "chunk_*.parquet")))
    print(f"found {len(chunks)} chunks", flush=True)

    tmp = OUT + ".tmp"
    writer = None
    total = 0
    for i, c in enumerate(chunks):
        t = pq.read_table(c, columns=COLS)
        if writer is None:
            writer = pq.ParquetWriter(tmp, t.schema, compression="zstd")
        writer.write_table(t)
        total += t.num_rows
        if (i + 1) % 2000 == 0:
            print(f"  {i + 1}/{len(chunks)} chunks, {total:,} rows", flush=True)

    assert writer is not None, "no chunks found"
    writer.close()
    os.replace(tmp, OUT)
    print(f"done: {total:,} rows -> {OUT}", flush=True)


if __name__ == "__main__":
    main()
