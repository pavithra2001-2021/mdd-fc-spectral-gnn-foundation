"""GNN-stability run over AAL-116 non-GSR, using the same participants as the corrected run.
Rows are written and flushed one at a time so a long run survives interruption."""
import os, csv, json, time, platform
import numpy as np, scipy
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
import gnnlib as G, rmt_corrected as RC, rmt_fc as R

PRIOR = os.environ.get(
    "MDD_FC_PRIOR_CSV",
    os.path.join(os.environ.get("MDD_FC_CORR_DIR", os.path.join("run", "01_results")),
                 "corrected_per_subject_AAL_nonGSR.csv"),
)
RUN = os.environ.get("MDD_FC_GNN_RUN_DIR", os.path.join("run", "gnn"))
RES, AUDIT = os.path.join(RUN, "01_results"), os.path.join(RUN, "00_audit")
OUT = os.path.join(RES, "gnn_stability_per_subject.csv")

def file_map():
    m = {}
    for f in RC.list_files("nonGSR", 190) + RC.list_files("nonGSR", 230):
        m[R.parse_id(f)["subj"]] = f
    return m

def main():
    import pandas as pd
    prior = pd.read_csv(PRIOR)
    if "site" in prior.columns:
        prior = prior.loc[~prior["site"].astype(str).eq("S4")].copy()
    elif "subj" in prior.columns:
        prior = prior.loc[~prior["subj"].astype(str).str.startswith("S4-")].copy()
    fmap = file_map()
    kcols = [f"instab_edge_lip_k{k}" for k in G.K_LIST]
    bcols = [f"instab_boot_lip_k{k}" for k in G.K_LIST]
    header = (["subject_id", "cohort", "N", "T", "q", "reliable_k", "gap_at_boundary",
               "eps_mean", "eps_sd", "instab_edge_lip_full", "instab_edge_sharp_full",
               "instab_boot_lip_full"] + kcols + bcols)
    with open(os.path.join(AUDIT, "audit_gnn.json"), "w") as fh:
        json.dump({"run": RUN, "prior": PRIOR, "atlas": "AAL116", "pipeline": "nonGSR",
                   "gso": "sym-normalized Laplacian of abs(Pearson FC), zero diag, nonneg",
                   "model": "untrained 2-layer spectral GNN, identity feats, N_SEED=%d random-weight avg" % G.N_SEED,
                   "filters": "LIP=heat(t=2) integral-Lipschitz (k-sweep); SHARP=logistic(beta=50,mu0=1) non-Lipschitz (full-rank)",
                   "perturb_primary": "edge-noise mult-symmetric clip>=0, sigma=0.10 (eps~0.018), R=3",
                   "perturb_robust": "moving-block bootstrap 20TR, R=3",
                   "reliable_k": "signal_corr99 (corrected-MP reliable-mode count)",
                   "master_seed": R.MASTER_SEED, "k_list": [min(G.K_LIST), max(G.K_LIST)],
                   "timestamp": time.strftime("%Y-%m-%d %H:%M:%S"),
                   "versions": {"python": platform.python_version(), "numpy": np.__version__,
                                "scipy": scipy.__version__}}, fh, indent=2)
    # resume: skip subjects already written (death/error-resilient)
    done = set()
    if os.path.exists(OUT):
        try:
            done = set(pd.read_csv(OUT)["subject_id"].astype(str))
        except Exception:
            done = set()
    mode = "a" if done else "w"
    print(f"resuming: {len(done)} subjects already done", flush=True)
    t0 = time.time(); n = 0
    with open(OUT, mode, newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=header)
        if mode == "w":
            w.writeheader()
        for _, r in prior.iterrows():
            subj = r["subj"]; f = fmap.get(subj)
            if f is None or subj in done:
                continue
            ts = RC.load_block(f, RC.ATLASES["AAL116"])
            res = G.run_subject(ts, subj=subj)
            rk = int(r["signal_corr99"])
            row = {"subject_id": subj, "cohort": r["cohort"], "N": res["N"], "T": res["T"],
                   "q": res["N"] / res["T"], "reliable_k": rk,
                   "gap_at_boundary": G.gap_at(res["mu"], rk),
                   "eps_mean": res["eps_mean"], "eps_sd": res["eps_sd"],
                   "instab_edge_lip_full": res["instab_edge_lip_full"],
                   "instab_edge_sharp_full": res["instab_edge_sharp_full"],
                   "instab_boot_lip_full": res["instab_boot_lip_full"]}
            for k in G.K_LIST:
                row[f"instab_edge_lip_k{k}"] = res["instab_edge_lip"][k]
                row[f"instab_boot_lip_k{k}"] = res["instab_boot_lip"][k] if res["instab_boot_lip"] else np.nan
            w.writerow(row); fh.flush(); n += 1
            if n % 100 == 0:
                print(f"  {n} subjects, {(time.time()-t0)/60:.1f} min", flush=True)
    print(f"DONE: {n} subjects in {(time.time()-t0)/60:.1f} min -> {os.path.basename(OUT)}", flush=True)

if __name__ == "__main__":
    main()
