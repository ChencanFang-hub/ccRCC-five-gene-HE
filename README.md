# Five-gene score from H&E slides in clear cell renal cell carcinoma

Frozen slide models, a scoring tool, one public example and the source data for the figures.

The score is a weighted sum of five genes. The coefficients were fixed before any slide model was trained.

| Gene | Coefficient |
| --- | ---: |
| *INTS3* | 0.035606 |
| *PPP2R5C* | −0.038789 |
| *RCAN1* | −0.148441 |
| *SQSTM1* | 0.129996 |
| *WDR26* | 0.081870 |

- **RNA score.** Each gene is standardized across the patients of one cohort. The five values are multiplied by the coefficients and added.
- **H&E score.** Separate models predict the standardized expression of each gene from the slide. The five predictions are combined with the same coefficients.

For research use. The score was associated with survival in the study cohorts. It does not estimate treatment benefit or the risk of an individual patient.

## Contents

| Path | Purpose |
| --- | --- |
| [`scoring/slides.py`](scoring/slides.py) | Score patients and single tiles from slide features |
| [`scoring/rna.py`](scoring/rna.py) | Score patients from an expression matrix |
| [`resources/`](resources/) | Coefficients, 75 frozen models, feature scaling and tissue classifier |
| [`example/`](example/) | One public slide with its expected scores |
| [`reproduce/`](reproduce/README.md) | Source data and scripts for the figures |
| [`ACCESS.md`](ACCESS.md) | Where to obtain slides, features and cohort data |

## Environment

Run all commands from the repository root. Tested with Python 3.11.16 on Linux.

```sh
python3.11 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
```

## Score one public slide

The example is slide **C3L-00004-21** from [CPTAC-CCRCC](https://www.cancerimagingarchive.net/collection/cptac-ccrcc/). Request access to the [official UNI2-h features](https://huggingface.co/datasets/MahmoodLab/UNI2-h-features) with your own account, and extract the member `C3L-00004-21.h5` of `cptac_ccrcc.tar.gz` into `example/`. Its SHA-256 is `0077366ad25bfd9ad9d395e64ee6a45fa9f10adda85dff3feb326f84b656ce9a`.

```sh
python -IB scoring/slides.py example/input.tsv results-example.tsv --tiles results-tiles
python -IB example/check.py results-example.tsv results-tiles
```

The expected five-gene score is −0.01720953. Of the 2,793 tiles, 2,581 are tumour tiles with a local score. The check compares the score, the five gene predictions and the local scores with [the frozen values](example/expected.tsv) and allows a difference of 0.000001.

## Score your own slides

1. Divide each tumour section into nonoverlapping tiles of about 128 × 128 μm, resize them to 256 × 256 pixels and extract features with [UNI2-h](https://huggingface.co/MahmoodLab/UNI2-h) as its developers describe. Store them as the dataset `features` in one HDF5 file per slide, N × 1,536 or 1 × N × 1,536. An optional dataset `coords` holds the tile positions.
2. List the slides in a tab-separated manifest with the columns `patient_id`, `slide_id` and `features`, as in [the example](example/input.tsv). Paths are relative to the manifest. Repeat the patient identifier for patients with several slides. Keep slide identifiers and tile order unchanged between runs, because the identifier seeds the quantile sampling.
3. Run the tool. Output files must not exist yet.

```sh
python -IB scoring/slides.py manifest.tsv scores.tsv
```

The output holds one row per patient: the predicted expression of the five genes, the five-gene score and a group. A score above 0.0413637 is `high`. This cut point was chosen on overall survival in TCGA-KIRC and applied unchanged to CPTAC. It has not been calibrated for other scanners or staining protocols.

With `--tiles`, the tool also writes one table per slide with the tissue group and local score of each tile. Tissue groups are 0 tumour, 1 mixed tumour, 2 stroma, 3 kidney and 4 background or necrosis. A local score uses the features of one tile in place of the slide averages, so it shows where in the slide the score is high or low. It is not a measurement of expression in that tile.

## Score RNA data

The input is a tab-separated matrix with gene symbols in the first column and one patient per further column. Score each cohort on its own, because the genes are standardized across its patients.

```sh
python -IB scoring/rna.py expression.tsv scores.tsv          # log-scale values
python -IB scoring/rna.py expression.tsv scores.tsv --tpm    # TPM, transformed to log2(TPM + 1)
```

## Models

The slide models were trained in TCGA-KIRC on 495 patients with H&E slides and RNA sequencing. Tiles were assigned to tissue groups, and the tile features of each patient were summarized by the mean alone or by the mean, SD and 10th, 50th and 90th percentiles. Cross-validation used five fixed folds. In each fold, the tissue scope, summary, target transform and penalty of a ridge or elastic-net model were selected by threefold cross-validation among the training patients, once for each of three random seeds.

The 75 released models (five genes, five folds, three seeds) were refitted with the selected settings on all 495 patients. Predictions are combined by the median of the seeds and then the median of the folds. Models that selected the same settings share one array. [`model_registry.json`](resources/model_registry.json) lists every model. In it, `scope` names the tissue groups that enter the summary, and `slidez` marks features standardized to all tiles of the slide.

Figures 01 and 02 in [`reproduce/`](reproduce/README.md) compare predicted with measured values. TCGA results in the figures come from the held-out folds. The released models have seen all 495 patients, so scoring these patients again does not reproduce the held-out values.

## Reproduce the figures

```sh
bash reproduce/run.sh
```

The script draws every panel as a separate PDF in `results/`, recomputes the statistics and compares them with the expected values. It needs no slides, features or downloads. See the [guide](reproduce/README.md) for the content of each figure and source table.

## License and citation

Code, model weights and source data in this repository are released under the [MIT license](LICENSE). Encoders, features, slides and cohort data remain under the terms of their providers. The manuscript is in preparation. Until it is published, please cite this repository.
