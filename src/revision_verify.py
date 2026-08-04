"""Verification pass over the per-subject outputs: ABIDE truncation eligibility (n=284),
subject-wise reduction percentages, random-intercept mixed models and site ICCs, and the
ABIDE motion sensitivity check."""
import os, json, numpy as np, pandas as pd
from scipy.stats import spearmanr
import statsmodels.formula.api as smf

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "results_summary", "revision")
os.makedirs(OUT, exist_ok=True)
ABD = os.environ.get("MDD_FC_ABIDE_DIR", os.path.join("run", "abide"))
REST = os.environ.get("MDD_FC_CORR_DIR", os.path.join("run", "01_results"))
SEED = 20260629
rng = np.random.default_rng(SEED)
res = {}

def boot_ci(x, nb=5000, seed=SEED):
    r = np.random.default_rng(seed); x = np.asarray(x, float)
    m = np.array([x[r.integers(0, len(x), len(x))].mean() for _ in range(nb)])
    return float(x.mean()), [float(np.percentile(m, 2.5)), float(np.percentile(m, 97.5))]

# ---------- load ----------
ab = pd.read_csv(os.path.join(ABD, "01_results", "abide_per_subject_nonGSR.csv"))
ph = pd.read_csv(os.path.join(ABD, "00_audit", "abide_phenotypic.csv"))
ph["SUB_ID"] = ph["SUB_ID"].astype(str); ab["SUB_ID"] = ab["SUB_ID"].astype(str)
ab = ab.merge(ph[["SUB_ID", "AGE_AT_SCAN", "SEX", "func_mean_fd"]], on="SUB_ID", how="left")
rest = pd.read_csv(os.path.join(REST, "corrected_per_subject_AAL_nonGSR.csv"))
rest = rest.loc[~rest["site"].astype(str).eq("S4")].copy()
if not rest["site"].astype(str).eq("S14").any():
    raise RuntimeError("S14 must remain after excluding duplicate Site S4")

# ================= PHASE 1: ABIDE n=284 eligibility =================
ab["truncation_eligible"] = ab["T"] >= 200
ab["reason"] = np.where(ab["truncation_eligible"],
                        "T>=200: truncate-to-150 is a >=50-sample shortening -> enters paired subset",
                        "T<200: truncation to 150 not a well-separated pair -> excluded from paired subset")
elig = ab[["SUB_ID", "SITE_ID", "T", "diag", "DX_GROUP", "n_eff", "q",
           "truncation_eligible", "reason", "corr99", "corr99_trunc150"]].copy()
elig["QC_status"] = "quality_checked (pcp)"
elig["rank_control"] = np.where((elig["T"] >= 150) & (elig["q"] <= 0.77), "pass (T>=150,q<=0.77)", "excluded")
elig.to_csv(os.path.join(OUT, "abide_truncation_eligibility.csv"), index=False)
paired = ab[ab["truncation_eligible"]].dropna(subset=["corr99_trunc150"])
d = (paired["corr99_trunc150"] - paired["corr99"]).values
m, ci = boot_ci(d)
res["phase1_abide_truncation"] = dict(
    rule="original T >= 200 (truncate-to-150 requires >=50-sample margin); code TRUNC_ELIGIBLE=200",
    n_total=int(len(ab)), n_paired=int(len(paired)),
    mean_delta=round(m, 3), ci95=[round(ci[0], 3), round(ci[1], 3)],
    matches_manuscript=(len(paired) == 284))

# ================= PHASE 2: reduction % =================
def reductions(naive, corr, tag):
    naive = np.asarray(naive, float); corr = np.asarray(corr, float)
    mean_red = 100 * (naive.mean() - corr.mean()) / naive.mean()
    med_red = 100 * (np.median(naive) - np.median(corr)) / np.median(naive)
    pw = 100 * (naive - corr) / np.where(naive > 0, naive, np.nan)   # subject-wise paired
    pw = pw[np.isfinite(pw)]
    m_pw, ci_pw = boot_ci(pw)
    overcount = 100 * (naive - corr) / np.where(corr > 0, corr, np.nan)
    overcount = overcount[np.isfinite(overcount)]
    return dict(tag=tag, mean_naive=round(naive.mean(), 2), mean_corr=round(corr.mean(), 2),
                median_naive=int(np.median(naive)), median_corr=int(np.median(corr)),
                reduction_from_means_pct=round(mean_red, 1),
                reduction_from_medians_pct=round(med_red, 1),
                paired_reduction_mean_pct=round(m_pw, 1), paired_reduction_ci=[round(ci_pw[0], 1), round(ci_pw[1], 1)],
                paired_reduction_median_pct=round(float(np.median(pw)), 1),
                relative_overcount_mean_pct=round(float(np.mean(overcount)), 1))
res["phase2_reduction"] = {
    "REST_AAL_nonGSR": reductions(rest["signal_naive"], rest["signal_corr99"], "REST"),
    "ABIDE_nonGSR": reductions(ab["naive_MP"], ab["corr99"], "ABIDE")}

# ================= PHASE 3: mixed models / ICC =================
def mixed(df, dcol, sitecol, ycol, covars=None):
    d = df[[ycol, dcol, sitecol] + (covars or [])].dropna().copy()
    d["dx"] = (d[dcol].isin(["MDD", "autism"])).astype(float)   # patient=1
    d = d.rename(columns={ycol: "y", sitecol: "site"})
    out = {}
    # intercept-only for ICC
    try:
        m0 = smf.mixedlm("y ~ 1", d, groups=d["site"]).fit(reml=True)
        gv = float(m0.cov_re.iloc[0, 0]); rv = float(m0.scale)
        out["ICC_site"] = round(gv / (gv + rv), 4); out["site_var"] = round(gv, 4); out["resid_var"] = round(rv, 4)
    except Exception as e:
        out["ICC_site"] = None; out["icc_err"] = str(e)[:80]
    # diagnosis fixed effect + random site intercept (+ covars)
    rhs = "dx" + ("".join(" + " + c for c in (covars or [])))
    try:
        m1 = smf.mixedlm(f"y ~ {rhs}", d, groups=d["site"]).fit(reml=False)
        out["beta_dx"] = round(float(m1.params["dx"]), 3); out["p_dx"] = round(float(m1.pvalues["dx"]), 4)
    except Exception as e:
        out["beta_dx"] = None; out["mm_err"] = str(e)[:80]
    out["n"] = int(len(d)); return out

res["phase3_mixed"] = {
    "REST_C190": mixed(rest[rest.cohort == "C190"], "diag", "site", "signal_corr99"),
    "REST_C230": mixed(rest[rest.cohort == "C230"], "diag", "site", "signal_corr99"),
    "REST_pooled": mixed(rest, "diag", "site", "signal_corr99"),
    "ABIDE_unadj": mixed(ab, "diag", "SITE_ID", "corr99"),
    "ABIDE_adj_age_sex_fd": mixed(ab, "diag", "SITE_ID", "corr99", covars=["AGE_AT_SCAN", "SEX", "func_mean_fd"])}

# ================= PHASE 6: motion sensitivity (ABIDE) =================
mm = ab.dropna(subset=["func_mean_fd", "corr99"]).copy()
rho_u, p_u = spearmanr(mm["func_mean_fd"], mm["corr99"])
# within-site partial (residualize both on site means) Spearman
mm["fd_r"] = mm["func_mean_fd"] - mm.groupby("SITE_ID")["func_mean_fd"].transform("mean")
mm["k_r"] = mm["corr99"] - mm.groupby("SITE_ID")["corr99"].transform("mean")
rho_ws, p_ws = spearmanr(mm["fd_r"], mm["k_r"])
# diagnosis-adjusted: mixed model corr99 ~ fd + dx + (1|site)
mm["dx"] = (mm["diag"] == "autism").astype(float)
try:
    mfd = smf.mixedlm("corr99 ~ func_mean_fd + dx", mm, groups=mm["SITE_ID"]).fit(reml=False)
    beta_fd = round(float(mfd.params["func_mean_fd"]), 3); p_fd = round(float(mfd.pvalues["func_mean_fd"]), 4)
except Exception as e:
    beta_fd = None; p_fd = None
hi = mm[mm["func_mean_fd"] > mm["func_mean_fd"].median()]["corr99"]
lo = mm[mm["func_mean_fd"] <= mm["func_mean_fd"].median()]["corr99"]
res["phase6_motion"] = dict(n=int(len(mm)),
    spearman_unadj=round(float(rho_u), 3), p_unadj=round(float(p_u), 4),
    spearman_within_site=round(float(rho_ws), 3), p_within_site=round(float(p_ws), 4),
    mixed_beta_fd=beta_fd, mixed_p_fd=p_fd,
    median_corr99_hi_motion=float(hi.median()), median_corr99_lo_motion=float(lo.median()),
    fd_median=round(float(mm["func_mean_fd"].median()), 3))

json.dump(res, open(os.path.join(OUT, "revision_verification.json"), "w"), indent=2)
print(json.dumps(res, indent=2))
