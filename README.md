# Autocorrelation-Aware Estimation of Resolvable Graph-Spectral Dimensionality in Multi-Site Resting-State fMRI

Analysis and figure-generation code for the manuscript of the same title
(Pavithra N. and Jaisankar N., Vellore Institute of Technology, India).

The Marchenko–Pastur upper edge assumes temporally independent samples. BOLD time
series are autocorrelated, so the effective sample size is smaller than the scan
length and the naive edge sits too low. This code estimates an autocorrelation-aware
edge as the pooled 99th percentile of eigenvalues from per-ROI Fourier
phase-randomized surrogates, alongside a formal per-surrogate-maximum comparator and
the null, simulation, and robustness controls reported in the paper.

## Cohort correction: Site S4 exclusion

Site S4 was excluded before cohort construction because the data provider identified it as a duplicate of Site S14.
Site S14 remains included. The corrected REST-meta-MDD cohort contains 1,256
participants from 14 sites (690 MDD, 566 controls): C190 contains 570
participants and C230 contains 686. The Power-264 condition contains 1,169
participants.

## Installation

```bash
pip install -r requirements.txt
```

Python 3.10 or later.

## Repository structure

```
src/            FC construction, MP edges, surrogates and the corrected edge,
                max-statistic comparator, effective DOF, site/diagnosis statistics
src/gnn/        secondary untrained spectral-GNN stability probe
simulations/    null-control and planted-rank simulations (synthetic data only)
figures/        figure-generation scripts and DUA-compliant manuscript figure PDFs;
                the participant-level representative spectrum figure is not distributed
safe_outputs/   aggregate results, paper tables, figure verification files
docs/           the full pipeline in execution order
tests/          smoke test
```

## Reproducing the results

Steps 1–3 need no raw data and run in a few minutes.

```bash
# 1. check that the modules import and the estimator behaves as expected
python tests/test_smoke.py

# 2. synthetic null and planted-rank simulations
python simulations/sim_min.py
python simulations/sim_signal.py

# 3. Figures 1, 2, 5, and 6 from the bundled aggregate and synthetic outputs
python figures/regenerate_review_figures_20260729.py \
    --project-root . --output-dir figures/out --report-dir figures/out --figures 1,2,5,6
```

Figure 3 is not bundled because its representative eigenspectrum is a
participant-level REST-meta-MDD derivative. Authorized users regenerate that spectrum
locally through the supplied analysis and figure pipeline after obtaining the source
data through the approved access process.

The remaining steps need the consortium derivatives described below.

```bash
export MDD_FC_RESULTS_ROOT=/path/to/REST-meta-MDD/Results
export MDD_FC_RUN_DIR=./run

python src/rmt_corrected.py     # per-subject naive and corrected counts
python src/part1_rankwise.py    # fixed comparator subsamples; S4 rows removed without replacement
python src/part2_effdof.py      # effective-DOF bridge
python src/stats_site_dx.py     # site versus diagnosis
```

Master seed `20260629`. `docs/EXECUTION_ORDER.md` gives the full pipeline, including
the GNN probe and the remaining verification scripts.

Paths come from environment variables, all of which have repository-relative defaults
apart from the data roots:

| Variable | Meaning | Default |
|---|---|---|
| `MDD_FC_RESULTS_ROOT` | REST-meta-MDD `Results` directory | unset; required for the raw-data steps |
| `MDD_FC_DATA_DIR` | non-GSR ROI-signal directory | `$MDD_FC_RESULTS_ROOT/ROISignals_FunImgARCWF` |
| `MDD_FC_ABIDE_DIR` | ABIDE derived-results directory | `run/abide` |
| `MDD_FC_RUN_DIR` | working and output directory | `run` |
| `MDD_FC_CORR_DIR` | per-subject corrected CSVs | `$MDD_FC_RUN_DIR/01_results` |
| `MDD_FC_FIG_OUT` | figure output directory | `figures` |

## Data access

Participant-level REST-meta-MDD data and derived participant-level outputs are not
distributed because redistribution is prohibited by the applicable Data Use
Agreement. Authorized users can regenerate these outputs locally by running the
supplied code on data obtained through the approved access process.

The analysis code applies the S4 exclusion before cohort construction and retains S14.
Authorized users may therefore keep provider-delivered source files unchanged locally;
the public code omits S4 from every current analysis output.

The package contains source code, simulation materials, aggregate results, group-level
tables, and non-identifying figures. It contains no REST-meta-MDD participant
identifiers, phenotypic records, ROI time series, functional-connectivity matrices,
participant eligibility lists, or per-participant REST-meta-MDD output tables. The
removed representative spectrum and its Figure 3 rendering are regenerated locally by
the analysis and figure pipeline and must not be redistributed as public package files.

Aggregate ABIDE-I outputs remain included. No participant-level ABIDE-I table is
distributed. Analyses requiring source data can be reproduced after obtaining the data
under the respective provider access conditions: REST-meta-MDD through the R-fMRI Maps
Project and DIRECT consortium approved-access process, and ABIDE-I through the
Preprocessed Connectomes Project.

What that leaves is a clean split. The synthetic simulations, null controls, smoke test,
Figures 1, 2, 5, and 6, and every summary value in `safe_outputs/paper_tables/`
reproduce from this package alone. Figure 3 and the participant-level cohort analyses
— per-subject counts, effective DOF, scan length, site versus diagnosis, motion, and
the GNN probe — depend on locally regenerated restricted outputs and need authorized
source-data access first. Figures 4 and 7–12 likewise depend on per-subject analysis
outputs and are included only as non-identifying manuscript figures.

`safe_outputs/` holds aggregate results only: no REST-meta-MDD participant identifiers,
participant filenames, phenotypic records, representative participant spectra, or
per-subject tables.

## Citation

See `CITATION.cff`. Licence: MIT (`LICENSE`).
