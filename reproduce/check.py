"""Compare recomputed statistics with the expected values."""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

KEY = ["figure", "item", "statistic"]
if len(sys.argv) != 2:
    sys.exit("python -IB reproduce/check.py results/statistics.tsv")
found = pd.read_csv(sys.argv[1], sep="\t", dtype={"figure": str})
expected = pd.read_csv(
    Path(__file__).resolve().parent / "expected_statistics.tsv", sep="\t", dtype={"figure": str}
)
both = expected.merge(found, on=KEY, how="outer", suffixes=("_expected", "_found"), validate="one_to_one")
wrong = both[~np.isclose(both.value_expected, both.value_found, rtol=1e-6, atol=1e-12)]
if len(wrong):
    sys.exit("Different from the expected values:\n" + wrong.to_string(index=False))
print(f"All {len(expected)} statistics match.")
