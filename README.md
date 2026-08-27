# Reproducibility package for "Autocorrelation-Aware Estimation of Resolvable Graph-Spectral Dimensionality in Multi-Site Resting-State fMRI"

Version **v1.0.2** is aligned with the frozen Array manuscript and supplement.
This provenance/alignment release removes the withdrawn Figure 3 control-panel
presentation, restores the verified single-panel estimator comparison, aligns
figure and supplementary-table numbering, and refreshes documentation and
verification metadata. No scientific analysis, validated numerical result,
method, cohort correction, conclusion, or manuscript file was changed.

The primary estimator replaces the temporally independent Marchenko--Pastur
reference edge with a participant-matched threshold. Per-ROI Fourier phase
randomisation preserves each ROI's temporal spectrum while disrupting
systematic cross-ROI phase coupling; the pooled 99th percentile of surrogate FC
eigenvalues is the operational threshold. A per-surrogate maximum-statistic
threshold is the formal family-wise-error comparator.

## Locked cohort state

Site S4 was excluded before cohort construction because the data provider
identified it as a duplicate of Site S14. Site S14 remains included.

| Condition | Final value |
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
- Install dependencies with `python -m pip install -r requirements.txt`.
- `requirements.txt` records supported minimum versions.
- `requirements-tested.txt` records the exact Windows environment used for the
  v1.0.2 public smoke and figure-regeneration verification.
- Master random seed: `20260629`.

## Repository structure

```text
src/            FC construction, surrogate thresholds, supported comparators,
                effective-DOF bridge, verification, and site/diagnosis statistics
simulations/    synthetic null and planted-rank experiments
figures/        current figure-generation workflow and DUA-safe final figure PDFs
safe_outputs/   permitted aggregate summaries, tables, and verification files
docs/           execution order, release notes, and protected-input boundary
tests/          public smoke test
```

## Public verification and synthetic analyses

These commands require no governed source data and write only under `run/`:

```bash
python tests/test_smoke.py
python simulations/sim_min.py
python simulations/sim_signal.py
python figures/regenerate_manuscript_figures.py \
  --project-root . --figures all-public
```

`all-public` regenerates current Figures 1, 2, 3, and 4. Archived reference
PDFs under `figures/final/` are not overwritten.

## Final figure mapping

| Manuscript item | Public archive file | Regeneration boundary |
|---|---|---|
| Fig. 1 - participant-matched surrogate workflow | `figures/final/Fig01_framework_pipeline.pdf` | Public; code-only |
| Fig. 2 - temporal autocorrelation/noise-spectrum mechanism | `figures/final/Fig02_autocorrelation_noise_spectrum_mechanism.pdf` | Public; code-only |
| Fig. 3 - single-panel real-data estimator comparison | `figures/final/Fig03_estimator_comparison.pdf` | Public verified aggregate input |
| Fig. 4 - simulation calibration, planted-rank recovery, and B-stability | `figures/final/Fig04_simulation_calibration_rank_recovery_stability.pdf` | Public synthetic input |
| Fig. 5 - representative eigenspectrum | Not distributed | Governed participant-level derivative |
| Fig. 6 - REST-meta-MDD count distributions | `figures/final/Fig06_rest_meta_mdd_count_distributions.pdf` | PDF is non-identifying; regeneration needs governed inputs |
| Fig. 7 - record-length effects | `figures/final/Fig07_scan_length_dependence.pdf` | PDF is non-identifying; regeneration needs governed inputs |
| Fig. 8 - site versus diagnosis | `figures/final/Fig08_site_vs_diagnosis.pdf` | PDF is non-identifying; regeneration needs governed inputs |
| Fig. 9 - ABIDE-I directional comparison | `figures/final/Fig09_abide_comparison.pdf` | PDF is non-identifying; regeneration needs provider-authorized inputs |
| Fig. S1 - effective sample size/rank-wise sensitivity | `figures/final/FigS1_effective_sample_size_rankwise_sensitivity.pdf` | PDF is non-identifying; panel A needs governed inputs |
| Fig. S2 - percentage-reduction robustness | `figures/final/FigS2_corrected_reduction_robustness.pdf` | PDF is non-identifying; regeneration needs governed inputs |

The Figure 3 aggregate source is
`safe_outputs/aggregate/figure3_estimator_comparison_summary.json`. It records
REST-meta-MDD C190, AAL-116 non-GSR, `n=570`, medians 8/10/6/5/4 for naive MP,
PA-iid, PA-phase, PA-AR1, and surrogate Q0.99, plus the verified IQRs. It contains
no participant rows or identifiers.

Figure 5 is deliberately omitted. Authorized users reproduce it from the
AAL-116/non-GSR C190 results by retaining participants with the cohort-median
corrected count (`K_corr=4`), selecting the row whose corrected threshold is
closest to the cohort-median corrected threshold, and using the private
participant identifier only as an internal tie-breaker. The governed local
input filename is `fig05_representative_spectrum.csv`; neither it nor the
rendered participant-level spectrum is included publicly.

## Final table mapping

| Manuscript item | Public aggregate file |
|---|---|
| Main Table 3 - cohort summary | `safe_outputs/paper_tables/MainTable3_cohort_summary.csv` |
| Main Table 4 - naive/corrected counts | `safe_outputs/paper_tables/MainTable4_naive_corrected_counts.csv` |
| Supplementary Table S1 - maximum-statistic comparator | `safe_outputs/paper_tables/SupplementaryTableS1_maximum_statistic_comparator.csv` |
| Supplementary Table S2 - effective sample size | `safe_outputs/paper_tables/SupplementaryTableS2_effective_sample_size_comparison.csv` |
| Supplementary Table S3 - record length | `safe_outputs/paper_tables/SupplementaryTableS3_record_length_sensitivity.csv` |
| Supplementary Table S4 - site/diagnosis variance | `safe_outputs/paper_tables/SupplementaryTableS4_site_diagnosis_variance.csv` |
| Supplementary Table S5 - cross-consortium directional comparison | `safe_outputs/paper_tables/SupplementaryTableS5_abide_directional_comparison.csv` |

The pure-noise PA sanity check is supplementary prose, not a table. Its verified
aggregate (`T=230`, `N=116`, `rho=0.78`; PA-iid/PA-phase/PA-AR1 = 22/0/0) is in
`safe_outputs/aggregate/pa_pure_noise_sanity_check.json`.

## Analyses requiring authorized source data

REST-meta-MDD participant-level data and participant-level derivatives are not
redistributed. After approved access through the R-fMRI Maps Project/DIRECT
Consortium, configure protected roots and run only in an authorized workspace:

```bash
export MDD_FC_RESULTS_ROOT=/path/to/REST-meta-MDD/Results
export MDD_FC_RUN_DIR=./run

python src/rmt_corrected.py
python src/part1_rankwise.py
python src/part2_effdof.py
python src/stats_site_dx.py
python src/revision_verify.py
```

`analytic_corrected_edge()` in `src/rmt_corrected.py` is retained only as a
clearly marked historical/internal development helper. It is not called by the
public reproduction workflow and is not a numerical comparator evaluated or
reported by the final manuscript.

ABIDE-I analyses requiring source data use provider-authorized derivatives from
the Preprocessed Connectomes Project. See `docs/EXECUTION_ORDER.md` for the
expected local inputs and exact order.

Paths use environment variables and repository-relative defaults:

| Variable | Meaning | Default |
|---|---|---|
| `MDD_FC_RESULTS_ROOT` | REST-meta-MDD `Results` directory | unset; required for governed steps |
| `MDD_FC_DATA_DIR` | non-GSR ROI-signal directory | `$MDD_FC_RESULTS_ROOT/ROISignals_FunImgARCWF` |
| `MDD_FC_ABIDE_DIR` | ABIDE derived-results directory | `run/abide` |
| `MDD_FC_RUN_DIR` | working/output directory | `run` |
| `MDD_FC_CORR_DIR` | participant-level corrected outputs | `$MDD_FC_RUN_DIR/01_results` |
| `MDD_FC_FIGURE_INPUT_DIR` | local governed figure inputs | `$MDD_FC_RUN_DIR/figure_inputs` |

## Data and redistribution boundary

The public package contains code, simulations, configuration, environment
information, permitted non-identifying aggregate/statistical summaries,
group-level tables, and non-identifying figure PDFs. It contains no governed
participant rows, identifiers, phenotypic rows, ROI time series, FC matrices,
eligibility lists, representative-spectrum data, private S4/S14 maps,
credentials, or local private paths.

Protected source data must be obtained from the original providers under their
approved procedures. Provider-delivered source files need not be deleted
locally: the code excludes S4 before cohort construction and verifies that S14
remains present.

## Citation and license

See `CITATION.cff` for creators and ORCIDs. Cite the versioned Zenodo release
for the exact package used. The software is licensed under the MIT License; no
restricted source data are licensed or redistributed.
