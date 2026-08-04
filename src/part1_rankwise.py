"""Rank-wise calibrated estimator (K_FDR, K_FWER) against the pooled 99th percentile,
across AAL-116, Power-264, and the GSR pipeline.
Deterministic subsample per condition; B=200 phase-randomized surrogates; incremental CSV."""
import os, re, sys, csv, time, json
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rmt_corrected as RC
import novelty_lib as NL

RUN = os.environ.get("MDD_FC_RUN_DIR", "run")
CORR = os.environ.get("MDD_FC_CORR_DIR", os.path.join(RUN, "01_results"))
OUT = os.path.join(RUN, "01_results", "part1_rankwise_per_subject.csv")
B = 200; N_SUB = 300; SEED = NL.SEED
CONDS = [("AAL116", "nonGSR", "corrected_per_subject_AAL_nonGSR.csv"),
         ("Power264", "nonGSR", "corrected_per_subject_Power264_nonGSR.csv"),
         ("AAL116", "GSR", "corrected_per_subject_AAL116_GSR.csv")]
# Reconstructed from the locked 900-row output and the original source-row order.
# These explicit condition seeds replace Python's process-salted hash() so the
# archived 300-participant selection can be reproduced across Python sessions.
# The legacy per-participant surrogate seed below also used hash(subj), but the
# original PYTHONHASHSEED was not recorded. Therefore the locked 900-row CSV is
# authoritative for the published comparator values; the selection is exactly
# reproducible, whereas the original surrogate draws are not bit-reconstructible
# from the retained environment record and must not be silently overwritten.
CONDITION_SEEDS = {
    ("AAL116", "nonGSR"): 20271063,
    ("Power264", "nonGSR"): 20308698,
    ("AAL116", "GSR"): 20352861,
}
EXCLUDED_SUBJECT_PREFIXES = ("S4-",)
EXPECTED_RETAINED_SAMPLE_SIZES = {
    ("AAL116", "nonGSR"): 293,
    ("Power264", "nonGSR"): 290,
    ("AAL116", "GSR"): 289,
}

def is_excluded_subject(value):
    return str(value).startswith(EXCLUDED_SUBJECT_PREFIXES)

def subj_of(f):
    m = re.match(r"ROISignals_(S\d+-\d+-\d+)", os.path.basename(f)); return m.group(1) if m else None
def filemap(pipe):
    d = {}
    for T in (190, 230):
        for f in RC.list_files(pipe, T): d[subj_of(f)] = f
    return d

HEADER = ["atlas", "pipeline", "subj", "cohort", "N", "T", "K_FDR", "K_FDR_emp", "K_FWER",
          "pooled99", "pooled95", "pooledmax", "naive"]

def main():
    done = set()
    if os.path.exists(OUT):
        try:
            existing = pd.read_csv(OUT)
            existing = existing.loc[~existing["subj"].map(is_excluded_subject)].copy()
            existing.to_csv(OUT, index=False)
            done = set((r.atlas, r.pipeline, r.subj) for r in existing.itertuples())
        except Exception: done = set()
    mode = "a" if done else "w"
    fh = open(OUT, mode, newline=""); w = csv.DictWriter(fh, fieldnames=HEADER)
    if mode == "w": w.writeheader()
    t0 = time.time()
    for atlas, pipe, csvf in CONDS:
        cols = RC.ATLASES[atlas]; df = pd.read_csv(os.path.join(CORR, csvf))
        fmap = filemap(pipe)
        rng = np.random.default_rng(CONDITION_SEEDS[(atlas, pipe)])
        idx = np.sort(rng.choice(len(df), size=min(N_SUB, len(df)), replace=False))
        sub = df.iloc[idx]
        input_contains_s4 = df["subj"].map(is_excluded_subject).any()
        sub = sub.loc[~sub["subj"].map(is_excluded_subject)].copy()
        if input_contains_s4:
            expected = EXPECTED_RETAINED_SAMPLE_SIZES[(atlas, pipe)]
            if len(sub) != expected:
                raise RuntimeError(f"fixed post-exclusion sample has {len(sub)} rows; expected {expected}")
        n = 0
        for _, r in sub.iterrows():
            subj = r["subj"]
            if (atlas, pipe, subj) in done: continue
            f = fmap.get(subj)
            if f is None: continue
            ts = RC.load_block(f, cols)
            obs, keep = NL.observed_desc(ts)
            M = NL.surrogate_rank_matrix(ts, keep, B, seed=NL.SEED + (abs(hash(subj)) % 100000))
            kc = NL.rankwise_counts(obs, M)
            w.writerow(dict(atlas=atlas, pipeline=pipe, subj=subj, cohort=r["cohort"],
                            N=int(keep.sum()), T=int(r["T"]),
                            K_FDR=kc["K_FDR"], K_FDR_emp=kc["K_FDR_emp"], K_FWER=kc["K_FWER"],
                            pooled99=int(r["signal_corr99"]), pooled95=int(r["signal_corr95"]),
                            pooledmax=int(r["signal_corrmax"]), naive=int(r["signal_naive"])))
            fh.flush(); n += 1
        print(f"[{atlas}/{pipe}] {n} new subjects done ({(time.time()-t0)/60:.1f} min)", flush=True)
    fh.close()
    # summary
    d = pd.read_csv(OUT)
    def disp(x):
        x = x.dropna()
        return dict(median=float(x.median()), iqr=float(x.quantile(.75) - x.quantile(.25)),
                    mean=float(x.mean()), sd=float(x.std()),
                    cv=float(x.std() / x.mean()) if x.mean() else np.nan)
    summ = {}
    for (a, p), g in d.groupby(["atlas", "pipeline"]):
        summ[f"{a}_{p}"] = {k: disp(g[k]) for k in ["K_FDR", "K_FWER", "pooled99", "pooled95", "pooledmax", "naive"]}
        summ[f"{a}_{p}"]["n"] = int(len(g))
    # cross-condition stability of the MEDIAN estimate (how much the central estimate moves)
    meds = {est: [summ[c][est]["median"] for c in summ if "_" in c] for est in ["K_FDR", "K_FWER", "pooled99"]}
    summ["cross_condition_median_spread"] = {est: {"medians": v, "range": float(max(v) - min(v)),
                                                   "cv": float(np.std(v) / np.mean(v)) if np.mean(v) else np.nan}
                                             for est, v in meds.items()}
    json.dump(summ, open(os.path.join(RUN, "01_results", "part1_rankwise_summary.json"), "w"), indent=2)
    print("SUMMARY written. Cross-condition median spread:",
          json.dumps(summ["cross_condition_median_spread"], indent=2), flush=True)

if __name__ == "__main__":
    main()
