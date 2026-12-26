# Data and model access

This repository contains processed source data without patient identifiers. It does not contain slides, tile features, encoder weights or patient records from the trials. Obtain those from the providers below and follow their terms.

## Slides and features

| Resource | Access |
| --- | --- |
| [UNI2-h encoder](https://huggingface.co/MahmoodLab/UNI2-h) | Request individual access. Academic, noncommercial use, CC BY-NC-ND 4.0 and the provider's conditions. |
| [UNI2-h features for TCGA and CPTAC](https://huggingface.co/datasets/MahmoodLab/UNI2-h-features) | Request individual access under the same terms. The [example](README.md#score-one-public-slide) needs one file of the CPTAC-CCRCC archive. |
| TCGA-KIRC slides | [Genomic Data Commons](https://portal.gdc.cancer.gov/projects/TCGA-KIRC) |
| CPTAC-CCRCC slides | [The Cancer Imaging Archive](https://www.cancerimagingarchive.net/collection/cptac-ccrcc/) |

Do not redistribute the encoder or the features. The files in `resources/models/` are the study's own regression weights, scaling constants and tissue classifier.

## Expression and outcomes

| Cohort | Source |
| --- | --- |
| TCGA-KIRC | [Genomic Data Commons](https://portal.gdc.cancer.gov/projects/TCGA-KIRC) |
| CPTAC clear cell renal cell carcinoma | [Genomic Data Commons](https://portal.gdc.cancer.gov/) and [Proteomic Data Commons](https://pdc.cancer.gov/) |
| CheckMate 009, 010 and 025 | Supplementary data of [Braun et al., *Nature Medicine* 2020](https://doi.org/10.1038/s41591-020-0839-y) |
| JAVELIN Renal 101 | Supplementary data of [Motzer et al., *Nature Medicine* 2020](https://doi.org/10.1038/s41591-020-1044-8) |

For TCGA and CPTAC, the source tables hold scores, follow-up times and events without identifiers. For the trials, they hold counts and model estimates only. TIDE scores were computed with [TIDE](http://tide.dfci.harvard.edu/) from the RNA data of TCGA-KIRC and CPTAC.
