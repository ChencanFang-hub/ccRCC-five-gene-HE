"""Five-gene score from an expression matrix, genes in rows and patients in columns.

python -IB scoring/rna.py expression.tsv scores.tsv          log-scale values
python -IB scoring/rna.py expression.tsv scores.tsv --tpm    TPM, transformed to log2(TPM + 1)
"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

RES = Path(__file__).resolve().parents[1] / "resources"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("expression", type=Path)
    ap.add_argument("output", type=Path)
    ap.add_argument("--tpm", action="store_true")
    args = ap.parse_args()
    weights = pd.read_csv(RES / "coefficients.tsv", sep="\t", index_col="gene").coefficient
    x = pd.read_csv(args.expression, sep="\t", index_col=0)
    if not x.index.is_unique or not set(weights.index) <= set(x.index) or x.shape[1] < 2:
        ap.error("Expected unique gene symbols, all five genes and at least two patients")
    x = x.loc[weights.index].astype(float)
    if args.tpm:
        x = np.log2(x + 1)
    if not np.isfinite(x.to_numpy()).all() or (x.std(axis=1, ddof=1) == 0).any():
        ap.error("Expected finite values that vary between patients")
    z = x.sub(x.mean(axis=1), axis=0).div(x.std(axis=1, ddof=1), axis=0).T
    out = z.add_prefix("RNA_")
    out["RNA_five_gene_score"] = z @ weights
    out.to_csv(args.output, sep="\t", index_label="patient_id", mode="x")


if __name__ == "__main__":
    main()
