# Reproducibility package for "Autocorrelation-Aware Estimation of Resolvable Graph-Spectral Dimensionality in Multi-Site Resting-State fMRI"

Version **v1.0.1** is the submission-aligned reproducibility package for the
manuscript of the title quoted above. The software creators are Pavithra N. and
N. Jaisankar. This patch release synchronizes the public package with the final
manuscript and supplement; it does not change the scientific methodology,
reported numerical results, cohort correction, or conclusions.

The primary estimator replaces the temporally independent Marchenko-Pastur
reference edge with a participant-matched threshold: per-ROI Fourier phase
randomization preserves each ROI's temporal spectrum while disrupting systematic
cross-ROI phase coupling, and the pooled 99th percentile of the surrogate FC
eigenvalues defines the operational threshold. A per-surrogate maximum-statistic
threshold is retained as the formal family-wise-error comparator.

## Locked cohort state

Site S4 was excluded before cohort construction because the data provider identified it as a duplicate of Site S14.
Site S14 remains included.

| Condition | Current value |
|---|---:|
| REST-meta-MDD participants | 1,256 |
| REST-meta-MDD sites | 14 |
| MDD | 690 |
| Controls | 566 |
| C190 | 570 |
| C230 | 686 |
| Power-264 | 1,169 |

## Environment

- Current 64-bit CPython 3.10 or later.
- Install the declared dependencies with `python -m pip install -r requirements.txt`.
- `requirements.txt` records the supported minimum versions.
- `requirements-tested.txt` records the exact environment used for the v1.0.1
  public smoke and figure-regeneration verification.
- Master random seed: `20260629`.

## Repository structure

```text
src/            FC construction, surrogate thresholds, comparators,
                effective-DOF bridge, verification, and site/diagnosis statistics
simulations/    synthetic null and planted-rank experiments
figures/        current figure-generation workflow and DUA-safe final figure PDFs
safe_outputs/   permitted aggregate summaries, current tables, and verification files
docs/           full execution order and protected-input boundary
tests/          public smoke test
```

## Public verification and synthetic analyses

These commands require no protected source data:

```bash
python tests/test_smoke.py
python simulations/sim_min.py
python simulations/sim_signal.py
python figures/regenerate_manuscript_figures.py \
  --project-root . --figures all-public
```

`all-public` regenerates current Figures 1, 2, 3, and 6. Outputs default to
`run/figures/`, so the archived reference PDFs are not overwritten.

## Current figure mapping

| Manuscript item | Public archive file | Regeneration boundary |
|---|---|---|
| Fig. 1 - framework pipeline | `figures/final/Fig01_framework_pipeline.pdf` | Public; code-only |
| Fig. 2 - autocorrelation/noise-spectrum mechanism | `figures/final/Fig02_autocorrelation_noise_spectrum_mechanism.pdf` | Public; code-only |
| Fig. 3 - null controls and estimator comparison | `figures/final/Fig03_null_controls_estimator_comparison.pdf` | Public aggregate/synthetic inputs |
| Fig. 4 - representative eigenspectrum | Not distributed | Requires authorized participant-level source data |
| Fig. 5 - naive/corrected distributions | `figures/final/Fig05_naive_corrected_distributions.pdf` | PDF is non-identifying; regeneration needs protected inputs |
| Fig. 6 - simulation calibration/rank recovery | `figures/final/Fig06_simulation_calibration_rank_recovery.pdf` | Public synthetic inputs |
| Fig. 7 - scan-length dependence | `figures/final/Fig07_scan_length_dependence.pdf` | PDF is non-identifying; regeneration needs protected inputs |
| Fig. 8 - site versus diagnosis | `figures/final/Fig08_site_vs_diagnosis.pdf` | PDF is non-identifying; regeneration needs protected inputs |
| Fig. 9 - ABIDE-I comparison | `figures/final/Fig09_abide_comparison.pdf` | PDF is non-identifying; regeneration needs provider source data |
| Fig. S1 - effective sample size/rank-wise sensitivity | `figures/final/FigS1_effective_sample_size_rankwise_sensitivity.pdf` | PDF is non-identifying; panel A needs protected inputs |
| Fig. S2 - percentage-reduction robustness | `figures/final/FigS2_corrected_reduction_robustness.pdf` | PDF is non-identifying; regeneration needs protected inputs |

The representative spectrum used in Figure 4 is a participant-level
REST-meta-MDD derivative. Neither its input CSV nor its rendered PDF is included
in this public software archive. Authorized users can regenerate it locally by
the deterministic rule documented in the supplement.

## Current table mapping

| Manuscript item | Public aggregate file |
|---|---|
| Main Table 3 - cohort summary | `safe_outputs/paper_tables/MainTable3_cohort_summary.csv` |
| Main Table 4 - naive/corrected counts | `safe_outputs/paper_tables/MainTable4_naive_corrected_counts.csv` |
| Supplementary Table S1 - null controls | `safe_outputs/paper_tables/SupplementaryTableS1_null_controls.csv` |
| Supplementary Table S2 - maximum-statistic comparator | `safe_outputs/paper_tables/SupplementaryTableS2_maximum_statistic_comparator.csv` |
| Supplementary Table S3 - effective sample size | `safe_outputs/paper_tables/SupplementaryTableS3_effective_sample_size_comparison.csv` |
| Supplementary Table S4 - scan length | `safe_outputs/paper_tables/SupplementaryTableS4_scan_length_sensitivity.csv` |
| Supplementary Table S5 - site/diagnosis variance | `safe_outputs/paper_tables/SupplementaryTableS5_site_diagnosis_variance.csv` |
| Supplementary Table S6 - ABIDE directional comparison | `safe_outputs/paper_tables/SupplementaryTableS6_abide_directional_comparison.csv` |

`safe_outputs/paper_tables/TABLES.md` gives the exact displayed values and
explains where a public CSV contains more detailed aggregate rows than the
compact manuscript table.

## Analyses requiring authorized source data

REST-meta-MDD participant-level data and participant-level derivatives are not
redistributed under the applicable Data Use Agreement. After obtaining the source
data through the R-fMRI Maps Project/DIRECT Consortium approved-access process:

```bash
export MDD_FC_RESULTS_ROOT=/path/to/REST-meta-MDD/Results
export MDD_FC_RUN_DIR=./run

python src/rmt_corrected.py
python src/part1_rankwise.py
python src/part2_effdof.py
python src/stats_site_dx.py
python src/revision_verify.py
```

ABIDE-I analyses requiring source data use provider-authorized derivatives from
the Preprocessed Connectomes Project. See `docs/EXECUTION_ORDER.md` for the exact
order and expected local inputs.

Paths are configured through environment variables; repository-relative defaults
are used apart from protected source-data roots:

| Variable | Meaning | Default |
|---|---|---|
| `MDD_FC_RESULTS_ROOT` | REST-meta-MDD `Results` directory | unset; required for protected-data steps |
| `MDD_FC_DATA_DIR` | non-GSR ROI-signal directory | `$MDD_FC_RESULTS_ROOT/ROISignals_FunImgARCWF` |
| `MDD_FC_ABIDE_DIR` | ABIDE derived-results directory | `run/abide` |
| `MDD_FC_RUN_DIR` | working/output directory | `run` |
| `MDD_FC_CORR_DIR` | participant-level corrected outputs | `$MDD_FC_RUN_DIR/01_results` |
| `MDD_FC_FIGURE_INPUT_DIR` | local protected figure inputs | `$MDD_FC_RUN_DIR/figure_inputs` |

## Data and redistribution boundary

The package contains source code, simulations, configuration, environment
information, permitted non-identifying aggregate/statistical summaries,
group-level tables, and non-identifying figure PDFs. It contains no REST-meta-MDD
participant identifiers, phenotypic rows, ROI time series, FC matrices,
participant eligibility lists, representative participant spectrum data, or
participant-level output tables.

Protected source data must be obtained from the original providers under their
approved access procedures. Provider-delivered source files need not be deleted
locally: the code excludes S4 before cohort construction and verifies that S14
remains present.

## Citation and license

See `CITATION.cff` for the creators and ORCIDs. The software is licensed under
the MIT License; no restricted source data are licensed or redistributed here.
