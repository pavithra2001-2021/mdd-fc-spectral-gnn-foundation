"""Effective-DOF bridge: T_eff implied by the corrected edge against an xDF-style T_eff
derived from each ROI's autocorrelation function."""
import os, re, sys, time, json
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rmt_corrected as RC
import novelty_lib as NL
from scipy.stats import spearmanr

RUN = os.environ.get("MDD_FC_RUN_DIR", "run")
CORR = os.environ.get("MDD_FC_CORR_DIR", os.path.join(RUN, "01_results"))
CONDS = [("AAL116", "nonGSR", "corrected_per_subject_AAL_nonGSR.csv"),
         ("Power264", "nonGSR", "corrected_per_subject_Power264_nonGSR.csv"),
         ("AAL116", "GSR", "corrected_per_subject_AAL116_GSR.csv")]

def subj_of(fname):
    m = re.match(r"ROISignals_(S\d+-\d+-\d+)", os.path.basename(fname))
    return m.group(1) if m else None

def filemap(pipe):
    d = {}
    for T in (190, 230):
        for f in RC.list_files(pipe, T):
            d[subj_of(f)] = f
    return d

rows = []
t0 = time.time()
for atlas, pipe, csv in CONDS:
    cols = RC.ATLASES[atlas]
    df = pd.read_csv(os.path.join(CORR, csv))
    if "site" in df.columns:
        df = df.loc[~df["site"].astype(str).eq("S4")].copy()
    elif "subj" in df.columns:
        df = df.loc[~df["subj"].astype(str).str.startswith("S4-")].copy()
    fmap = filemap(pipe)
    n = 0
    for _, r in df.iterrows():
        subj = r["subj"]; f = fmap.get(subj)
        if f is None:
            continue
        edge = float(r["surr_edge99"]); n_eff = int(r["n_eff"])
        te_edge = NL.teff_from_edge(edge, n_eff)
        ts = RC.load_block(f, cols)
        _, keep = RC.corr_eigvals(ts)
        te_xdf, _ = NL.xdf_teff(ts, keep)
        rows.append(dict(atlas=atlas, pipeline=pipe, subj=subj, cohort=r["cohort"],
                         N=n_eff, T=int(r["T"]), edge=edge,
                         q_eff=NL.qeff_from_edge(edge), T_eff_edge=te_edge, T_eff_xdf=te_xdf))
        n += 1
    print(f"[{atlas}/{pipe}] {n} subjects  ({(time.time()-t0)/60:.1f} min)", flush=True)

out = pd.DataFrame(rows)
out.to_csv(os.path.join(RUN, "01_results", "part2_effective_dof.csv"), index=False)
summ = {}
for (atlas, pipe), d in out.groupby(["atlas", "pipeline"]):
    dd = d.dropna(subset=["T_eff_edge", "T_eff_xdf"])
    rho, p = spearmanr(dd.T_eff_edge, dd.T_eff_xdf)
    summ[f"{atlas}_{pipe}"] = dict(n=int(len(dd)), spearman_rho=float(rho), spearman_p=float(p),
                                   T_eff_edge_median=float(dd.T_eff_edge.median()),
                                   T_eff_xdf_median=float(dd.T_eff_xdf.median()),
                                   T_nominal_median=float(dd["T"].median()))
# pooled
dd = out.dropna(subset=["T_eff_edge", "T_eff_xdf"])
rho, p = spearmanr(dd.T_eff_edge, dd.T_eff_xdf)
summ["pooled"] = dict(n=int(len(dd)), spearman_rho=float(rho), spearman_p=float(p))
json.dump(summ, open(os.path.join(RUN, "01_results", "part2_effdof_summary.json"), "w"), indent=2)
print(json.dumps(summ, indent=2))
