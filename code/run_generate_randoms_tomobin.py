"""Generate 10x random catalogs for each tomographic-bin selection function."""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import generate_random as gr

DATA = "/scratch/users/kstoreyf/quaia2.0/data"
RAND_DIR = f"{DATA}/randoms"
os.makedirs(RAND_DIR, exist_ok=True)

for gcut in ("20.0", "20.5"):
    for zbin in (0, 1):
        fn_selfunc = f"{DATA}/selfuncs/selection_function2.0.0_NSIDE64_G{gcut}_zbin{zbin}.fits"
        fn_catalog = f"{DATA}/quaia2.0.0_G{gcut}_zbin{zbin}.fits"
        fn_rand = f"{RAND_DIR}/random2.0.0_G{gcut}_zbin{zbin}_10x.fits"
        print(f"\n===== G < {gcut}  zbin {zbin} =====", flush=True)
        gr.run(fn_selfunc, 64, fn_rand, fn_catalog=fn_catalog, fac_rand=10)

print("\nDone generating tomographic-bin randoms.")
