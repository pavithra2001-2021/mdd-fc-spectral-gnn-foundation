# Execution order for v1.0.2

This workflow corresponds to the frozen final manuscript and supplement. Site
S4 is excluded before cohort construction because it duplicates Site S14; Site
S14 is retained. Master seed: `20260629`.

Participant-level REST-meta-MDD data and derived participant-level outputs are
not distributed. Governed-data steps may be run only after approved access from
the original providers.

## 1. Environment and public smoke test

```bash
python -m pip install -r requirements.txt
python tests/test_smoke.py
```

The smoke test covers FC construction, the naive MP reference edge, Fourier
phase randomisation, the pooled surrogate threshold, and explicit S4 exclusion
with S14 retention.

## 2. Public synthetic analyses

```bash
python simulations/sim_min.py
python simulations/sim_signal.py
python simulations/sim_R100.py
python simulations/sim_validation.py
python src/part3_calibration.py
```

These scripts produce synthetic null calibration, planted-rank recovery,
surrogate-count sensitivity, and rank-wise sensitivity outputs. The reduced
`sim_min`/`sim_signal` runs are quick validation checks; the locked Figure 4
display values remain the verified 100-replicate results.

## 3. Figures reproducible from public material

```bash
python figures/regenerate_manuscript_figures.py \
  --project-root . --figures all-public
```

This writes current Figures 1-4 to `run/figures/`:

- Figure 1: participant-matched surrogate workflow.
- Figure 2: temporal autocorrelation/noise-spectrum mechanism.
- Figure 3: final single-panel estimator comparison from permitted aggregates.
- Figure 4: synthetic calibration, planted-rank recovery, and B-stability.

The command never writes into `figures/final/` and cannot regenerate the
withdrawn provenance-deficient Figure 3 control panels.

## 4. Governed REST-meta-MDD participant-level analysis

```bash
export MDD_FC_RESULTS_ROOT=/path/to/REST-meta-MDD/Results
export MDD_FC_RUN_DIR=./run

python src/rmt_corrected.py
```

The analysis enumerates source files, excludes every S4 path before cohort
construction, verifies that S14 remains, constructs participant FC matrices,
and writes participant-level results under `$MDD_FC_RUN_DIR`. Do not add these
outputs to the public repository.

The `analytic_corrected_edge()` helper is historical/internal only. It is not a
final evaluated comparator and is not called by this execution order.

## 5. Supported comparators and effective-sample-size bridge

```bash
python src/part1_rankwise.py
python src/part2_effdof.py
```

- `part1_rankwise.py` reproduces the maximum-statistic comparator samples with
  S4 rows removed, yielding `n=293/289/290` for AAL-116 non-GSR, AAL-116 GSR,
  and Power-264 non-GSR.
- `part2_effdof.py` produces participant-level effective-sample-size results;
  only its aggregate summary is public.

## 6. Site, diagnosis, record length, robustness, and ABIDE-I

```bash
python src/stats_site_dx.py
python src/revision_verify.py
```

These commands produce site/diagnosis summaries, mixed-model and permutation
checks, within-participant record-length analyses, ABIDE-I directional
comparison, motion sensitivity, and atlas/preprocessing robustness summaries.
ABIDE-I source derivatives must be obtained from the Preprocessed Connectomes
Project under its provider terms.

## 7. Current figures requiring governed inputs

Prepare `run/figure_inputs/` from the preceding authorized-data steps. Depending
on the requested figures, the workflow expects:

```text
fig05_representative_spectrum.csv
corrected_per_subject_AAL_nonGSR.csv
corrected_per_subject_AAL116_GSR.csv
corrected_per_subject_Power264_nonGSR.csv
corrected_within_subject_230to190_AAL_nonGSR.csv
abide_per_subject_nonGSR.csv
abide_per_subject_GSR.csv
abide_summary.json
stats_site_dx.json
part2_effective_dof.csv
```

Then run:

```bash
python figures/regenerate_manuscript_figures.py \
  --project-root . \
  --protected-input-dir run/figure_inputs \
  --figures 5,6,7,8,9,S1,S2
```

Figure 5 and its participant-level input remain local and must not be
redistributed. The other authoritative DUA-safe group-level renderings are
included under `figures/final/`.

## 8. Final table mapping

| Current item | File |
|---|---|
| Main Table 3 | `MainTable3_cohort_summary.csv` |
| Main Table 4 | `MainTable4_naive_corrected_counts.csv` |
| Supplementary Table S1 | `SupplementaryTableS1_maximum_statistic_comparator.csv` |
| Supplementary Table S2 | `SupplementaryTableS2_effective_sample_size_comparison.csv` |
| Supplementary Table S3 | `SupplementaryTableS3_record_length_sensitivity.csv` |
| Supplementary Table S4 | `SupplementaryTableS4_site_diagnosis_variance.csv` |
| Supplementary Table S5 | `SupplementaryTableS5_abide_directional_comparison.csv` |

The pure-noise PA sanity check (22/0/0) is prose in Supplementary Section S2
and is represented by a permitted aggregate JSON, not a supplementary table.

## 9. Public-release boundary

Before publishing, exclude participant rows, identifiers, representative
spectrum data, ROI time series, FC matrices, phenotypic rows, eligibility
lists, private S4/S14 mappings, provider source files, credentials, local paths,
backups, manuscript drafts, caches, and hidden Git metadata. Publish only files
listed in the audited release manifest.
