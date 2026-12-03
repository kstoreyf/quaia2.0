import os
import sys

_CODE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, _CODE_DIR)

# make_data_tables.py uses '../data/...' relative paths, so run from code/.
os.chdir(_CODE_DIR)

# Point dustmaps at our symlinked CSFD/SFD maps. utils.fetch_dustmap only sets
# config['data_dir'] when it actually downloads, so pre-set it here.
from dustmaps.config import config
config['data_dir'] = '/scratch/users/kstoreyf/quaia2.0/data/dustmaps'

import make_data_tables as mdt

print("=== gaia_candidates_plus_info ===", flush=True)
mdt.gaia_candidates_plus_info(overwrite=True)

print("=== gaia_candidates_superset ===", flush=True)
mdt.gaia_candidates_superset(overwrite=True)

print("done", flush=True)
