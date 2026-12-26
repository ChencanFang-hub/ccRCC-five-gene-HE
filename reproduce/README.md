# Source data and figures

Run `bash reproduce/run.sh` from the repository root in the [documented environment](../README.md#environment). It draws one PDF per panel in `results/`, writes `results/statistics.tsv` and compares it with [`expected_statistics.tsv`](expected_statistics.tsv). To draw selected figures, add their numbers: `python -IB reproduce/figures.py results 03 06`. The panels use Arial where it is installed and a similar font otherwise.

## Figures

| No. | Output folder | Content | Source table |
| --- | --- | --- | --- |
| 01 | `01_score_correlation` | H&E score against RNA score | `scores.tsv` |
| 02 | `02_gene_accuracy` | Predicted against measured expression of the five genes | `scores.tsv` |
| 03 | `03_survival_tertiles` | Overall survival by H&E score tertile | `survival.tsv` |
| 04 | `04_progression_tertiles` | Progression by H&E score tertile | `survival.tsv` |
| 05 | `05_hazard_ratios` | Hazard ratios per SD of the H&E and RNA scores | `survival.tsv` |
| 06 | `06_survival_two_groups` | Overall survival, high and low H&E score | `survival.tsv` |
| 07 | `07_progression_two_groups` | Progression, high and low H&E score | `survival.tsv` |
| 08 | `08_TIDE_correlation` | H&E score against TIDE score | `tide.tsv` |
| 09 | `09_TIDE_prediction` | H&E score by TIDE-predicted response | `tide.tsv` |
| 10 | `10_TIDE_response_by_tertile` | TIDE-predicted response by H&E score tertile | `tide.tsv` |
| 11 | `11_nivolumab_response` | Objective response by RNA score tertile | `nivolumab_response.tsv` |
| 12 | `12_trial_hazard_ratios` | Hazard ratios per SD of the RNA score by trial arm | `trials.tsv` |
| 13 | `13_local_scores` | Local scores in four slides, eosinophilic tiles by tertile, scores by tissue type | `local_scores.tsv.gz`, `eosinophilic_fraction.tsv`, `scores_by_tissue.tsv` |

## Source tables

Rows are patients without identifiers unless stated otherwise. They are sorted by score, so their order carries no other information.

- **`scores.tsv`** RNA and H&E five-gene scores, and the measured and predicted value of each gene. 495 patients in TCGA-KIRC, 189 in CPTAC.
- **`survival.tsv`** One block per endpoint, with follow-up in months, event indicator, H&E score, RNA score per SD, tertile and high or low group. Overall survival covers 495 (TCGA) and 189 (CPTAC) patients. Progression covers 393 TCGA patients without metastasis at diagnosis and 168 CPTAC patients with stage I–III disease.
- **`tide.tsv`** H&E score, TIDE score and TIDE prediction.
- **`nivolumab_response.tsv`** Patient counts by RNA score tertile and best response, for 172 evaluable patients treated with nivolumab in CheckMate 009, 010 and 025.
- **`trials.tsv`** Cox estimates per SD of the RNA score by trial arm, and the interaction of score and treatment. Individual records are available from the [original publications](../ACCESS.md#expression-and-outcomes).
- **`local_scores.tsv.gz`** One row per tile of four slides: position and size in millimetres, tissue type and local score. `shown` numbers the tiles displayed beside the map. The published panels lay the same scores over the H&E image, which is not included here.
- **`eosinophilic_fraction.tsv`** Share of eosinophilic tiles among the clear-cell and eosinophilic tiles of each patient. 487 patients in TCGA, 186 in CPTAC.
- **`scores_by_tissue.tsv`** Mean local score of the clear-cell and of the eosinophilic tiles, for patients with at least 20 tiles of each type. 175 patients in TCGA, 38 in CPTAC.
- **`cutoffs_and_scales.tsv`** One row per cohort: SD of each score with the number of patients it comes from, tertile limits of the H&E score, the cut point between high and low scores, and the cut-point-adjusted *P* value.

## Statistics

- Correlations are Spearman's ρ. Two groups are compared with the Mann–Whitney test, and proportions with Pearson's χ² test without continuity correction. All tests are two-sided.
- Hazard ratios come from univariable Cox models with Efron's method for ties. H&E scores are divided by the SD of the cohort. Survival curves are compared with the log-rank test.
- Tertile limits are those of each cohort. The cut point between high and low scores was chosen in TCGA by the maximally selected log-rank statistic and applied unchanged to CPTAC and to progression. The adjusted *P* value accounts for that selection. [`cutpoint.R`](cutpoint.R) repeats this step and is the only script that needs R.
- Error bars in figure 13 are 95% bootstrap intervals from 4,000 resamples of patients.
- The maps in figure 13 smooth the tile scores with a Gaussian of 0.2 mm SD for display.
