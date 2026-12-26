"""Predict five genes and their weighted score per patient from UNI2-h tile features.

python -IB scoring/slides.py manifest.tsv scores.tsv
python -IB scoring/slides.py manifest.tsv scores.tsv --tiles folder    also score single tiles
"""

import argparse
import csv
import hashlib
import json
from pathlib import Path

import h5py
import numpy as np
from scipy.stats import norm

RES = Path(__file__).resolve().parents[1] / "resources"
REG = json.loads((RES / "model_registry.json").read_text())

# Tissue groups: 0 tumour, 1 mixed tumour, 2 stroma, 3 kidney, 4 background or necrosis.
# A scope keeps every group below its limit. Quantile sampling follows this order.
LIMIT = {"all": 5, "tissue": 4, "tumour": 1, "tumour_broad": 2, "tumour_stroma": 3}
# A scope with fewer than 200 tiles in a patient is replaced by the next one.
WIDER = ["tumour", "tumour_broad", "tumour_stroma", "tissue", "all"]


def coefficients():
    with (RES / "coefficients.tsv").open(newline="") as f:
        return {r["gene"]: float(r["coefficient"]) for r in csv.DictReader(f, delimiter="\t")}


def arrays(name):
    path = RES / "models" / name
    if hashlib.sha256(path.read_bytes()).hexdigest() != REG["sha256"][name]:
        raise ValueError(f"Unexpected checksum for {name}")
    with np.load(path, allow_pickle=False) as z:
        return dict(z)


def manifest(path):
    patients, slides = {}, set()
    with path.open(newline="", encoding="utf-8-sig") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            patient, slide = row["patient_id"], row["slide_id"]
            if not patient or not slide or slide in slides or not row["features"]:
                raise ValueError("Missing input or duplicate slide")
            slides.add(slide)
            patients.setdefault(patient, []).append((slide, path.parent / row["features"]))
    if not patients:
        raise ValueError("Empty manifest")
    return patients


def read_slide(path):
    """Tile features and, where the file holds them, tile coordinates."""
    with h5py.File(path) as f:
        x = f["features"][:].astype(np.float32, copy=False)
        xy = f["coords"][:] if "coords" in f else None
    if x.ndim == 3 and x.shape[0] == 1:
        x = x[0]
    if xy is not None and xy.ndim == 3:
        xy = xy[0]
    if x.ndim != 2 or x.shape[1] != 1536 or not len(x) or not np.isfinite(x).all():
        raise ValueError("Expected finite tile features of shape N by 1536")
    return x, xy


def from_normal(value, quantiles):
    """Undo the rank-based normal transform of the training target."""
    u = norm.cdf(value)
    y = np.interp(u, np.linspace(0, 1, len(quantiles)), quantiles)
    return np.where(u < 1e-7, quantiles[0], np.where(u > 1 - 1e-7, quantiles[-1], y))


class Reader:
    def __init__(self):
        classifier = arrays("tissue_classifier.npz")
        self.tissue = {k: v.astype("d") if v.dtype.kind == "f" else v for k, v in classifier.items()}
        self.scaling = arrays("feature_scaling.npz")
        self.weights = coefficients()
        self.models = {g: arrays(f"{g}.npz") for g in self.weights}
        # Folds and seeds that selected the same settings share one array.
        self.distinct = {(h["gene"], h["array"]): h for h in REG["heads"]}
        if {g: sum(h["gene"] == g for h in REG["heads"]) for g in self.weights} != dict.fromkeys(
            self.weights, 15
        ):
            raise ValueError("Expected 15 models per gene")

    def groups(self, x):
        """Tissue group of the nearest centre. Double precision settles near ties the same way everywhere."""
        t = self.tissue
        found = []
        for start in range(0, len(x), 8192):
            a = x[start : start + 8192].astype("d")
            size = np.linalg.norm(a, axis=1, keepdims=True)
            z = (a / np.where(size > 0, size, 1) - t["pca_mean"]) @ t["pca_components"].T
            nearest = np.argmin((t["centers"] ** 2).sum(1) - 2 * z @ t["centers"].T, axis=1)
            found.append(t["groups"][t["mapping"][nearest]])
        return np.concatenate(found)

    def summarize(self, x, groups, slide):
        """Mean, SD and 10th, 50th and 90th percentiles of the tiles in each scope."""
        rng = np.random.default_rng(20261105 + int(hashlib.sha256(slide.encode()).hexdigest()[:8], 16))
        center, spread = x.mean(0, dtype="d"), x.std(0, dtype="d")
        spread[spread == 0] = 1
        record = {}
        for scope, limit in LIMIT.items():
            a = x[groups < limit]
            record[scope, "n"] = len(a)
            if not len(a):
                continue
            sample = a[rng.choice(len(a), min(len(a), 512), replace=False)]
            mean, sd = a.mean(0, dtype="d"), a.std(0, dtype="d")
            q = np.quantile(sample, [0.1, 0.5, 0.9], axis=0)
            record[scope, "raw"] = np.vstack([mean, sd, q]).astype("f")
            record[scope, "slidez"] = np.vstack(
                [(mean - center) / spread, sd / spread, (q - center) / spread]
            ).astype("f")
        return record

    def route(self, records):
        """Scope that stands in for each requested scope in this patient."""
        enough = {s: s == "all" or sum(r[s, "n"] for r in records) >= 200 for s in WIDER}
        return {s: next(w for w in WIDER[WIDER.index(s) :] if enough[w]) for s in LIMIT}

    def decode(self, value, gene, i):
        m, h = self.models[gene], self.distinct[gene, i]
        if h["target_transform"] == "standard":
            return value * m["target_scale"][i] + m["target_mean"][i]
        return from_normal(value, m[f"quantiles_{i}"])

    def linear(self, gene, i):
        """Weights on the unscaled statistics, one row per statistic, and the intercept."""
        m, h = self.models[gene], self.distinct[gene, i]
        key = f"{h['scope']}_{h['flavor']}_{h['pooling']}"
        w = m[f"coef_{i}"] / self.scaling[key + "__scale"]
        return w.reshape(-1, 1536), m["intercept"][i] - self.scaling[key + "__mean"] @ w

    def combine(self, values):
        """Median of three seeds within each fold, median of five folds, then the weighted sum."""
        genes = {}
        for g in self.weights:
            folds = {}
            for h in REG["heads"]:
                if h["gene"] == g:
                    folds.setdefault(h["fold"], []).append(values[g, h["array"]])
            genes[g] = np.median([np.median(v, axis=0) for v in folds.values()], axis=0)
        return genes, sum(self.weights[g] * genes[g] for g in genes)

    def patient(self, records):
        """Average the slide summaries of one patient and apply the models."""
        route, values = self.route(records), {}
        for (gene, i), h in self.distinct.items():
            use = route[h["scope"]], h["flavor"]
            pooled = np.mean([r[use] for r in records if use in r], axis=0).astype("d")
            w, intercept = self.linear(gene, i)
            values[gene, i] = self.decode((pooled[: len(w)] * w).sum() + intercept, gene, i)
        return self.combine(values)

    def tiles(self, x, groups, route):
        """Local score of the tiles that every model accepts.

        The tile replaces the mean and the percentiles. The SD comes from the slide.
        """
        keep = groups < min(LIMIT[route[h["scope"]]] for h in self.distinct.values())
        score = np.full(len(x), np.nan)
        if not keep.any():
            return score
        center, spread = x.mean(0, dtype="d"), x.std(0, dtype="d")
        spread[spread == 0] = 1
        spreads = {s: x[groups < LIMIT[s]].std(0, dtype="d") for s in set(route.values())}
        values = {}
        for (gene, i), h in self.distinct.items():
            w, intercept = self.linear(gene, i)
            own, sd = w[0], spreads[route[h["scope"]]]
            if h["pooling"] != "mean":
                own = w[[0, 2, 3, 4]].sum(0)
            if h["flavor"] == "slidez":
                own, sd = own / spread, sd / spread
                intercept -= center @ own
            if h["pooling"] != "mean":
                intercept += sd @ w[1]
            values[gene, i] = self.decode(x[keep] @ own + intercept, gene, i)
        score[keep] = self.combine(values)[1]
        return score


def write_tiles(path, xy, groups, score):
    with path.open("x", newline="") as f:
        out = csv.writer(f, delimiter="\t", lineterminator="\n")
        out.writerow(["tile", "x", "y", "tissue_group", "local_five_gene_score"])
        for i, (g, s) in enumerate(zip(groups, score)):
            place = xy[i] if xy is not None else ("", "")
            out.writerow([i, *place, g, "" if np.isnan(s) else s])


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("manifest", type=Path)
    ap.add_argument("output", type=Path)
    ap.add_argument("--tiles", type=Path, metavar="FOLDER", help="write one table of local scores per slide")
    args = ap.parse_args()
    patients, reader = manifest(args.manifest), Reader()
    if args.tiles:
        args.tiles.mkdir(parents=True, exist_ok=True)
    with args.output.open("x", newline="") as f:
        out = csv.writer(f, delimiter="\t", lineterminator="\n")
        out.writerow(
            ["patient_id", "slides", *(f"HE_{g}" for g in reader.weights), "HE_five_gene_score", "group"]
        )
        for patient, slides in patients.items():
            records = []
            for name, path in slides:
                x, _ = read_slide(path)
                records.append(reader.summarize(x, reader.groups(x), name))
            genes, score = reader.patient(records)
            out.writerow(
                [patient, len(slides), *genes.values(), score, "high" if score > REG["high_above"] else "low"]
            )
            for name, path in slides if args.tiles else []:
                x, xy = read_slide(path)
                groups = reader.groups(x)
                write_tiles(
                    args.tiles / f"{name}.tsv", xy, groups, reader.tiles(x, groups, reader.route(records))
                )


if __name__ == "__main__":
    main()
