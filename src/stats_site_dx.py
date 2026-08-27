import numpy as np, pandas as pd, json, warnings, time
warnings.filterwarnings("ignore")
import statsmodels.formula.api as smf
import os
BASE = os.environ.get("MDD_FC_CORR_DIR", os.path.join("run", "01_results"))
rng=np.random.default_rng(20260629)
t0=time.time()

def eff_sizes(y, g):
    y=np.asarray(y,float); g=np.asarray(g)
    grand=y.mean(); groups=np.unique(g); k=len(groups); n=len(y)
    ssb=sum((g==u).sum()*(y[g==u].mean()-grand)**2 for u in groups)
    ssw=sum(((y[g==u]-y[g==u].mean())**2).sum() for u in groups)
    sst=((y-grand)**2).sum(); dfb=k-1; dfw=n-k; msw=ssw/dfw
    return dict(k=int(k),eta2=float(ssb/sst),omega2=float((ssb-dfb*msw)/(sst+msw)),
                eps2=float((ssb-dfb*msw)/sst),F=float((ssb/dfb)/msw))

def perm_diag_np(y, diag, site, nperm=2000):
    y=np.asarray(y,float); n=len(y)
    d0=(np.asarray(diag)==np.unique(diag)[0]).astype(int)  # binary indicator
    sites=np.unique(site); site_idx=[np.where(np.asarray(site)==s)[0] for s in sites]
    gm=y.mean()
    def F(mask):
        n1=mask.sum(); n0=n-n1
        if n1==0 or n0==0: return 0.0
        m1=y[mask==1].mean(); m0=y[mask==0].mean()
        ssb=n1*(m1-gm)**2+n0*(m0-gm)**2
        ssw=((y[mask==1]-m1)**2).sum()+((y[mask==0]-m0)**2).sum()
        return (ssb/1)/(ssw/(n-2))
    obs=F(d0); cnt=0
    for _ in range(nperm):
        p=d0.copy()
        for ii in site_idx: p[ii]=rng.permutation(d0[ii])
        if F(p)>=obs: cnt+=1
    return float(obs),(cnt+1)/(nperm+1)

def icc_site(df, method=None):
    fit_args = {"method": method} if method else {}
    m=smf.mixedlm("Y ~ 1", df, groups=df["site"]).fit(reml=True, **fit_args)
    vs=float(m.cov_re.iloc[0,0]); ve=float(m.scale); return vs/(vs+ve)

out={}
# REST
r=pd.read_csv(f"{BASE}/RMT_FC_CORRECTED_2026-06-29_1634/01_results/corrected_per_subject_AAL_nonGSR.csv")
r=r.rename(columns={"signal_corr99":"corr99","signal_naive":"naive","signal_corr95":"corr95","signal_corrmax":"corrmax"})
r["site"]=r["site"].astype(str)
r=r.loc[~r["site"].eq("S4")].copy()
if not r["site"].eq("S14").any():
    raise RuntimeError("S14 must remain after excluding duplicate Site S4")
def med_iqr(s): s=np.asarray(s,float); return f"{int(np.median(s))} ({int(np.percentile(s,25))}-{int(np.percentile(s,75))})"
out["Table3_REST_cohort_split"]={coh:{**{c:med_iqr(sub[c]) for c in ["naive","corr99","corr95","corrmax"]},"n":int(len(sub))} for coh,sub in r.groupby("cohort")}
rest={}
for coh,sub in list(r.groupby("cohort"))+[("POOLED",r)]:
    y=sub["corr99"].astype(float).values; site=sub["site"].values; diag=sub["diag"].values
    es_s=eff_sizes(y,site); es_d=eff_sizes(y,diag)
    d=sub.copy(); d["Y"]=y; icc=icc_site(d)
    mm=smf.mixedlm("Y ~ C(diag)", d, groups=d["site"]).fit(reml=False)
    dc=[p for p in mm.params.index if p.startswith("C(diag)")][0]
    obsF,pp=perm_diag_np(y,diag,site,2000)
    rest[coh]=dict(n=int(len(sub)),n_sites=es_s["k"],
        eta2_site=round(es_s["eta2"],4),omega2_site=round(es_s["omega2"],4),eps2_site=round(es_s["eps2"],4),
        eta2_diag=round(es_d["eta2"],4),omega2_diag=round(es_d["omega2"],4),ICC_site=round(icc,4),
        diag_beta=round(float(mm.params[dc]),4),diag_p_mixed=round(float(mm.pvalues[dc]),4),diag_perm_p=round(pp,4))
out["REST_site_vs_diag"]=rest
# ABIDE
a=pd.read_csv(f"{BASE}/ABIDE_RMT_2026-07-02_0919/01_results/abide_per_subject_nonGSR.csv")
ph=pd.read_csv(f"{BASE}/ABIDE_RMT_2026-07-02_0919/00_audit/abide_phenotypic.csv")
key="SUB_ID" if "SUB_ID" in ph.columns else "subject"
cov=ph[[key,"AGE_AT_SCAN","SEX","func_mean_fd"]].rename(columns={key:"SUB_ID"})
a=a.merge(cov,on="SUB_ID",how="left"); a["site"]=a["SITE_ID"].astype(str); a["Y"]=a["corr99"].astype(float); a["diag"]=a["diag"].astype(str)
es_s=eff_sizes(a["Y"].values,a["site"].values); es_d=eff_sizes(a["Y"].values,a["diag"].values); icc=icc_site(a, method="lbfgs")
mm=smf.mixedlm("Y ~ C(diag)", a, groups=a["site"]).fit(reml=False,method="lbfgs")
dc=[p for p in mm.params.index if p.startswith("C(diag)")][0]
ac=a.dropna(subset=["AGE_AT_SCAN","SEX","func_mean_fd"]).copy()
mmc=smf.mixedlm("Y ~ C(diag)+AGE_AT_SCAN+C(SEX)+func_mean_fd", ac, groups=ac["site"]).fit(reml=False,method="lbfgs")
dcc=[p for p in mmc.params.index if p.startswith("C(diag)")][0]
obsF,pp=perm_diag_np(a["Y"].values,a["diag"].values,a["site"].values,2000)
out["ABIDE_site_vs_diag"]=dict(n=int(len(a)),n_cov=int(len(ac)),n_sites=es_s["k"],
    eta2_site=round(es_s["eta2"],4),omega2_site=round(es_s["omega2"],4),eps2_site=round(es_s["eps2"],4),
    eta2_diag=round(es_d["eta2"],4),omega2_diag=round(es_d["omega2"],4),ICC_site=round(icc,4),
    diag_beta=round(float(mm.params[dc]),4),diag_p_mixed=round(float(mm.pvalues[dc]),4),
    diag_beta_adj=round(float(mmc.params[dcc]),4),diag_p_adj=round(float(mmc.pvalues[dcc]),4),
    diag_perm_p=round(pp,4),motion_p=round(float(mmc.pvalues["func_mean_fd"]),4),age_p=round(float(mmc.pvalues["AGE_AT_SCAN"]),4))
out["_runtime_s"]=round(time.time()-t0,1)
_out_dir = os.environ.get("MDD_FC_RUN_DIR", "run")
os.makedirs(_out_dir, exist_ok=True)
json.dump(out, open(os.path.join(_out_dir, "stats_site_dx.json"), "w"), indent=2)
print("DONE", out["_runtime_s"])
