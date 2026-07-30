# PAPER TABLES (locked; all values computed from result files)


## Table 1. Datasets and cohorts

| Dataset       | Cohort      |   N |   Patients_MDD |   Controls |   Sites | Timepoints   | Atlas   | Pipelines     |
|:--------------|:------------|----:|---------------:|-----------:|--------:|:-------------|:--------|:--------------|
| REST-meta-MDD | C190        | 618 |            327 |        291 |       8 | 190          | AAL-116 | non-GSR + GSR |
| REST-meta-MDD | C230        | 686 |            387 |        299 |       7 | 230          | AAL-116 | non-GSR + GSR |
| ABIDE-I       | pooled (QC) | 641 |            292 |        349 |      13 | 151-295      | AAL-116 | non-GSR + GSR |

## Table 2. Naive vs autocorrelation-corrected signal-mode counts [median (IQR)]

| Dataset       | Pipeline   | Atlas     | Cohort   | Naive_MP   | Corrected_99   | Corrected_95   | Corrected_max   |
|:--------------|:-----------|:----------|:---------|:-----------|:---------------|:---------------|:----------------|
| REST-meta-MDD | non-GSR    | AAL-116   | C190     | 8 (7-8)    | 4 (4-5)        | 6 (5-7)        | 3 (3-4)         |
| REST-meta-MDD | non-GSR    | AAL-116   | C230     | 8 (7-9)    | 4 (3-5)        | 6 (5-7)        | 3 (3-4)         |
| REST-meta-MDD | GSR        | AAL-116   | C190     | 9 (9-10)   | 6 (5-6)        | 8 (7-8)        | 5 (4-5)         |
| REST-meta-MDD | GSR        | AAL-116   | C230     | 10 (10-11) | 6 (6-7)        | 8 (7-9)        | 5 (5-6)         |
| REST-meta-MDD | non-GSR    | Power-264 | C190     | 13 (12-14) | 7 (6-7)        | 10 (10-11)     | 5 (4-6)         |
| REST-meta-MDD | non-GSR    | Power-264 | C230     | 14 (13-15) | 7 (6-7)        | 11 (10-11)     | 5 (4-6)         |
| ABIDE-I       | non-GSR    | AAL-116   | pooled   | 7 (6-8)    | 4 (3-5)        | 6 (4-6)        | 3 (2-4)         |
| ABIDE-I       | GSR        | AAL-116   | pooled   | 10 (9-11)  | 6 (5-7)        | 8 (7-9)        | 5 (4-6)         |

## Table 3. Null-control false-positive modes

| Null                        | Source                   |   Naive_modes | Corrected_modes    | Note                                            |
|:----------------------------|:-------------------------|--------------:|:-------------------|:------------------------------------------------|
| i.i.d. Gaussian             | ABIDE control            |             0 | 1                  | corrected ~ naive; no false modes               |
| AR(1) temporal              | ABIDE control            |             6 | 2                  | naive fabricates modes; corrected rejects       |
| AR(1) pure noise (rho=0.78) | Parallel Analysis sanity |            22 | phase=0.0, AR1=0.0 | iid-null PA fabricates ~22; autocorr-aware PA=0 |

## Table 4. Scan-length sensitivity (within-subject, bootstrap 95% CI)

| Dataset           | Analysis                                   |   N |   Mean_delta_modes | CI95           |   Frac_fewer | Across_subj_rho_count_vs_T   |
|:------------------|:-------------------------------------------|----:|-------------------:|:---------------|-------------:|:-----------------------------|
| REST-meta-MDD     | within-subject 230->190 (first-190 window) | 686 |              -0.36 | [-0.41, -0.31] |         0.37 | n/a (fixed T per cohort)     |
| ABIDE-I (non-GSR) | within-subject truncate->150 TR            | 284 |              -0.87 | [-0.98, -0.75] |         0.64 | 0.19                         |

## Table 5. Variance explained (eta^2): site vs diagnosis

| Dataset                 |   eta2_site |   eta2_diagnosis |   eta2_dx_within_site |
|:------------------------|------------:|-----------------:|----------------------:|
| REST-meta-MDD (non-GSR) |       0.076 |           0.0065 |                0.0041 |
| ABIDE-I (non-GSR)       |       0.199 |           0.0006 |                0.0032 |
| ABIDE-I (GSR)           |       0.436 |           0.0012 |                0.0072 |

## Table 6. External replication on ABIDE (non-GSR)

| Claim                                      | REST_meta_MDD     | ABIDE                   |
|:-------------------------------------------|:------------------|:------------------------|
| Corrected dimensionality (median, non-GSR) | 4                 | 4                       |
| Naive over-count (%, non-GSR)              | 46.0              | 50.0                    |
| eta2 site (non-GSR)                        | 0.076             | 0.199                   |
| eta2 diagnosis (non-GSR)                   | 0.0065            | 0.0006                  |
| Scan-length: shorter -> fewer modes        | yes (within-subj) | yes (within-subj + rho) |


_Footnote: corrected count reported as a range across thresholds (99th/95th/max), atlases (AAL-116/Power-264) and pipelines (non-GSR/GSR). Acquisition TR varied across sites (predominantly ~2000 ms for REST-meta-MDD; ~2000-2500 ms across ABIDE sites); per-site parameters to be completed in Supp. Table S1 from consortium documentation._
