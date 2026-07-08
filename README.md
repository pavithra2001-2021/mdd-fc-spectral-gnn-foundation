# Reproducibility package — v1.0.0

This package supports the manuscript:

> **"Autocorrelation-Aware Spectral Dimensionality of Functional Connectivity in Major
> Depressive Disorder: A Reliability Foundation for Spectral Graph Neural Networks"**
> Pavithra N and Jaisankar N, Vellore Institute of Technology, India.

## Data availability (important)
- Raw **REST-meta-MDD** and **ABIDE-I** neuroimaging data are **NOT redistributed** in this package.
- Users must obtain the raw datasets from their original sources under the respective data-use terms:
  - REST-meta-MDD — R-fMRI Maps Project / DIRECT consortium (qualified-researcher access).
  - ABIDE-I — Autism Brain Imaging Data Exchange / Preprocessed Connectomes Project.
- **No subject-level identifiers and no raw neuroimaging files are included.** Per-subject derived
  files were intentionally excluded; per-subject counts are reproducible by running the code on the
  raw data obtained from source.

## Contents
This package contains the code, scripts, figure-generation materials, derived (aggregate) outputs,
summary tables, final figures, and the manuscript source/PDF needed for reproducibility:
- `manuscript/` — final manuscript PDF and LaTeX source.
- `figures/` — final manuscript figures (PDF).
- `code/` — analysis and figure-generation scripts.
- `results_summary/` — aggregate derived outputs (JSON/CSV) and the paper's summary tables
  (`results_summary/paper_tables/`).
- `requirements.txt` — Python environment.
- `LICENSE`, `CITATION.cff`, `metadata_zenodo.txt`.

## Analyses included
- Marchenko–Pastur baseline thresholding (`code/rmt_fc.py`).
- Phase-randomized surrogate correction; pooled 99th-percentile corrected edge (`code/rmt_corrected.py`).
- Null controls (i.i.d. and AR(1)) and a simulation grid with known ground truth
  (`code/sim_validation.py`, `code/sim_min.py`, `code/sim_signal.py`).
- Scan-length sensitivity.
- Site/diagnosis analysis: one-way eta^2, bias-adjusted omega^2/epsilon^2, random-intercept mixed
  model, and within-site permutation (`code/stats_site_dx.py`).
- Effective-degrees-of-freedom bridge (`code/part2_effdof.py`, `code/novelty_lib.py`).
- Supplementary FDR/FWER rank-wise sensitivity (`code/part1_rankwise.py`, `code/novelty_lib.py`).
- Calibration on synthetic data (`code/part3_calibration.py`).
- Supplementary untrained spectral-GNN stability probe (see manuscript Supplementary Fig. S2).
- Figure generation (`code/make_fig1.py`, `code/make_sim_fig.py`, `code/part4_figure_report.py`).

## Reproduce
```bash
pip install -r requirements.txt

# uses only synthetic data / provided summaries (no raw data needed):
python code/sim_min.py
python code/sim_signal.py
python code/part3_calibration.py

# needs the raw datasets (obtain from source; set the data paths inside each script):
python code/stats_site_dx.py
python code/part1_rankwise.py
python code/part2_effdof.py
```
Master seed: `20260629` (deterministic per-subject seeding).

## License
Code is released under the MIT License (see `LICENSE`). Derived outputs and figures are provided
for reproducibility.

## Citation
See `CITATION.cff`. A Zenodo DOI will be added on deposit (see `metadata_zenodo.txt`).
