# Execution order

Participant-level REST-meta-MDD data and derived participant-level outputs are not
distributed because redistribution is prohibited by the applicable Data Use Agreement.
Authorized users can regenerate these outputs locally using the supplied code and data
obtained through the approved access process.

Site S4 was excluded before cohort construction because the data provider identified it
as a duplicate of Site S14. Site S14 is retained. The exclusion is implemented in the
file-listing and downstream table-loading steps, so provider-delivered source files do
not need to be deleted locally.

The full pipeline, in order. `README.md` covers the short version. Master seed
`20260629` throughout; steps 1–3 need no raw data.

## 1. Environment

```bash
pip install -r requirements.txt
python tests/test_smoke.py
```

The smoke test covers the MP edges, FC construction, and phase randomization, and checks
that under AR(1) noise the corrected edge lands above the naive edge.

## 2. Synthetic simulations

| Script | Produces |
|---|---|
| `simulations/sim_min.py` | null and planted-rank grid, `sim_min_results.json` |
| `simulations/sim_signal.py` | planted-signal recovery, `sim_signal_results.json` |
| `simulations/sim_R100.py` | expanded R=100 grid |
| `simulations/sim_validation.py` | null-control validation stream |
| `src/part3_calibration.py` | Gaussian-tail rank-wise BH calibration grid |

## 3. Figures from bundled aggregate and synthetic outputs

```bash
python figures/regenerate_review_figures_20260729.py \
    --project-root . --output-dir figures/out --report-dir figures/out --figures 1,2,5,6
```

Figures 1, 2, 5, and 6 regenerate from the public package. Figure 3 uses a
representative participant-level REST-meta-MDD eigenspectrum and is deliberately not
distributed; authorized users regenerate its input locally after step 4 and then run
`figures/generate_fig03_fig05_clear_ieee.py`. Figures 4 and 7–12 need the per-subject
tables written in step 4.

## 4. Per-subject analysis

Requires the consortium derivatives.

```bash
export MDD_FC_RESULTS_ROOT=/path/to/REST-meta-MDD/Results
export MDD_FC_RUN_DIR=./run
python src/rmt_corrected.py
```

Writes the per-subject naive and corrected counts to `$MDD_FC_CORR_DIR`, which defaults
to `$MDD_FC_RUN_DIR/01_results`.

## 5. Comparators, bridges, and statistics

```bash
python src/part1_rankwise.py      # original fixed samples; S4 removed, yielding n=293/290/289
python src/part2_effdof.py        # effective-DOF bridge
python src/stats_site_dx.py       # site vs diagnosis: eta2, omega2, mixed model, permutation
python src/revision_verify.py     # ABIDE truncation eligibility, reduction %, ICCs, motion
```

## 6. Secondary GNN probe

Optional. The probe is untrained: it reports perturbation sensitivity, not classification
or generalization performance.

```bash
python src/gnn/driver_gnn.py
python src/gnn/gnn_summary.py
```
