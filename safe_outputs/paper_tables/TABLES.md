# Current manuscript and supplementary table mapping

All values are aggregate and reflect the S4-excluded analysis. Site S14 is
retained. REST-meta-MDD totals are 1,256 participants across 14 sites: 690 MDD
and 566 controls. C190 contains 570 participants and C230 contains 686.

## Main Table 3 - cohort summary

Source: `MainTable3_cohort_summary.csv`.

| Dataset | Cohort | N | Cases | Controls | Sites | Timepoints |
|---|---|---:|---:|---:|---:|---:|
| REST-meta-MDD | C190 | 570 | 303 | 267 | 7 | 190 |
| REST-meta-MDD | C230 | 686 | 387 | 299 | 7 | 230 |
| ABIDE-I | pooled | 641 | 292 | 349 | 13 | 151-295 |

## Main Table 4 - naive and corrected counts

Source: `MainTable4_naive_corrected_counts.csv`. The CSV retains separate REST
cohort rows; the manuscript compacts identical or adjacent cohort values into
ranges. Values are median (IQR).

| Dataset/condition | Naive | Pooled Q0.95 | Pooled Q0.99 | Pooled global max |
|---|---:|---:|---:|---:|
| REST C190, non-GSR, AAL-116 | 8 (7-8) | 6 (5-7) | 4 (3-5) | 3 (3-4) |
| REST C230, non-GSR, AAL-116 | 8 (7-9) | 6 (5-7) | 4 (3-5) | 3 (3-4) |
| REST, GSR, AAL-116 | 9-10 | 8 (7-9) | 6 (5-7) | 5 (4-6) |
| REST, non-GSR, Power-264 | 13-14 | 10-11 | 7 (6-7) | 5 (4-6) |
| ABIDE-I, non-GSR, AAL-116 | 7 (6-8) | 6 (4-6) | 4 (3-5) | 3 (2-4) |
| ABIDE-I, GSR, AAL-116 | 10 (9-11) | 8 (7-9) | 6 (5-7) | 5 (4-6) |

## Supplementary Table S1 - null controls

Source: `SupplementaryTableS1_null_controls.csv`.

| Null | Source | Naive | Corrected |
|---|---|---:|---:|
| i.i.d. Gaussian | control | 0 | 1 |
| AR(1) temporal | control | 6 | 2 |
| AR(1) pure noise | parallel analysis | 22 | 0 |

## Supplementary Table S2 - maximum-statistic comparator

Source: `SupplementaryTableS2_maximum_statistic_comparator.csv`, derived from
`safe_outputs/aggregate/part1_rankwise_summary.json`.

| Condition | n | Pooled Q0.99 | K_FWER |
|---|---:|---:|---:|
| AAL-116 non-GSR | 293 | 4 (1) | 4 (1) |
| AAL-116 GSR | 289 | 6 (1) | 5 (1) |
| Power-264 non-GSR | 290 | 7 (1) | 5 (2) |

## Supplementary Table S3 - effective sample size

Source: `SupplementaryTableS3_effective_sample_size_comparison.csv`, derived
from `safe_outputs/aggregate/part2_effdof_summary.json`.

| Condition | n | rho | T_eff edge | T_eff xDF | nominal T |
|---|---:|---:|---:|---:|---:|
| AAL-116 non-GSR | 1,256 | 0.76 | 60 | 44 | 230 |
| Power-264 non-GSR | 1,169 | 0.92 | 73 | 46 | 230 |
| AAL-116 GSR | 1,256 | 0.89 | 72 | 46 | 230 |
| Pooled | 3,681 | 0.83 | - | - | - |

## Supplementary Table S4 - scan-length sensitivity

Source: `SupplementaryTableS4_scan_length_sensitivity.csv`.

| Dataset | n | Mean delta (95% CI) |
|---|---:|---:|
| REST-meta-MDD, C230 to 190 | 686 | -0.36 [-0.41, -0.31] |
| ABIDE-I, truncate to 150 | 284 | -0.87 [-0.98, -0.75] |

## Supplementary Table S5 - site/diagnosis variance

Source: `SupplementaryTableS5_site_diagnosis_variance.csv`.

| Dataset | eta2 site | omega2 site | eta2 diagnosis | omega2 diagnosis | permutation p |
|---|---:|---:|---:|---:|---:|
| REST-meta-MDD (non-GSR) | 0.077 | 0.067 | 0.0071 | 0.0063 | 0.010 |
| ABIDE-I (non-GSR) | 0.199 | 0.184 | 0.0006 | <0 | 0.61 |
| ABIDE-I (GSR) | 0.436 | - | 0.0012 | - | - |

## Supplementary Table S6 - ABIDE directional comparison

Source: `SupplementaryTableS6_abide_directional_comparison.csv`.

| Finding | REST-meta-MDD | ABIDE-I |
|---|---:|---:|
| Corrected dimensionality (median) | 4 | 4 |
| Corrected reduction (%) | 46.1 | 50.4 |
| eta2 site | 0.077 | 0.199 |
| eta2 diagnosis | 0.0071 | 0.0006 |
| Shorter to fewer modes | yes | yes |

`sitewise_participant_counts.csv` is an additional DUA-safe aggregate audit
table; it is not assigned a manuscript table number.
