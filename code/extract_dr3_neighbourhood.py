"""Extract the DR4->DR3 source mapping for the DR4 quasar candidates.

Reads the local Gaia DR4 mirror of the ``gaiadr4.dr3_neighbourhood`` table
(partitioned parquet on Oak) and keeps only the rows whose ``source_id`` is one
of the DR4 quasar candidates. The result is written as a FITS table to
``data/dr3_neighbourhood_candidates-result.fits`` and is consumed by
``compare_dr3_dr4_candidates.py``.

Why this exists: Gaia ``source_id`` is not stable across releases, so the DR3/DR4
overlap must be computed via ``dr3_neighbourhood``, not a raw source_id
intersection.
"""
import glob
import sys

import numpy as np
import pyarrow.parquet as pq
from astropy.table import Table

DATA = "/scratch/users/kstoreyf/quaia2.0/data"
MIRROR = "/oak/stanford/projects/c4u/data/gaia/dr4/Cross_match/Dr3Neighbourhood/data"
CAND_SID_FN = f"{DATA}/candidate_source_ids.npy"
OUT_FN = f"{DATA}/dr3_neighbourhood_candidates-result.fits"


def main():
    cand = np.sort(np.load(CAND_SID_FN).astype(np.int64))
    print(f"DR4 candidate source_ids: {len(cand):,}", flush=True)

    files = sorted(
        glob.glob(f"{MIRROR}/**/*.parquet", recursive=True)
    )
    print(f"parquet files: {len(files)}", flush=True)

    chunks = []
    n_kept = 0
    for i, f in enumerate(files):
        t = pq.read_table(
            f, columns=["source_id", "dr3_source_id", "probable_match"]
        )
        sid = t["source_id"].to_numpy()
        mask = np.isin(sid, cand)
        if mask.any():
            d3 = t["dr3_source_id"].to_numpy()[mask]
            pm = t["probable_match"].to_numpy()[mask]
            chunks.append(
                (sid[mask].astype(np.int64), d3.astype(np.int64), pm.astype(bool))
            )
            n_kept += int(mask.sum())
        if (i + 1) % 200 == 0:
            print(f"  {i+1}/{len(files)} files, kept {n_kept:,} rows", flush=True)

    print(f"total kept rows: {n_kept:,}", flush=True)

    dr4 = np.concatenate([c[0] for c in chunks])
    dr3 = np.concatenate([c[1] for c in chunks])
    pm = np.concatenate([c[2] for c in chunks])

    out = Table(
        {
            "dr4_source_id": dr4,
            "dr3_source_id": dr3,
            "probable_match": pm,
        }
    )
    out.write(OUT_FN, overwrite=True)
    print(f"wrote {OUT_FN}", flush=True)


if __name__ == "__main__":
    main()
