"""Compare the example output with the frozen values."""

import csv
import hashlib
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
SHA256 = "0077366ad25bfd9ad9d395e64ee6a45fa9f10adda85dff3feb326f84b656ce9a"


def rows(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


if len(sys.argv) != 3:
    sys.exit("python -IB example/check.py results-example.tsv results-tiles")
if hashlib.sha256((HERE / "C3L-00004-21.h5").read_bytes()).hexdigest() != SHA256:
    sys.exit("Unexpected feature file. Check the official archive and its member.")
[found] = rows(Path(sys.argv[1]))
local = [
    float(r["local_five_gene_score"])
    for r in rows(Path(sys.argv[2]) / "C3L-00004-21.tsv")
    if r["local_five_gene_score"]
]
found["scored_tiles"], found["mean_local_score"] = len(local), sum(local) / len(local)
[expected] = rows(HERE / "expected.tsv")
wrong = []
for key, value in expected.items():
    if key in ("patient_id", "group"):
        same, shown = found[key] == value, found[key]
    else:
        same, shown = abs(float(found[key]) - float(value)) <= 1e-6, f"{float(found[key]):.8f}"
    print(f"{key:20s}{shown:>14s}  {'ok' if same else 'expected ' + value}")
    wrong += [] if same else [key]
sys.exit("Different from the frozen values: " + ", ".join(wrong) if wrong else 0)
