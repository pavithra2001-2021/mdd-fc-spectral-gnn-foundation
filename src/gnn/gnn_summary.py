"""Aggregates gnn_stability_per_subject.csv into the summary statistics and figures."""
import os, json
import numpy as np, pandas as pd
from scipy.stats import wilcoxon, spearmanr
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

RUN = os.environ.get("MDD_FC_GNN_RUN_DIR", os.path.join("run", "gnn"))
RES, FIG = os.path.join(RUN, "01_results"), os.path.join(RUN, "02_figs")
KMAX = 30
df = pd.read_csv(os.path.join(RES, "gnn_stability_per_subject.csv"))
lipk = [f"instab_edge_lip_k{k}" for k in range(1, KMAX + 1)]
bootk = [f"instab_boot_lip_k{k}" for k in range(1, KMAX + 1)]

def below_above(row, kcols):
    rk = int(max(row["reliable_k"], 1))
    below = np.nanmean([row[f"{kcols}_k{k}"] for k in range(1, rk + 1)])
    hi = [row[f"{kcols}_k{k}"] for k in range(rk + 1, min(rk + 5, KMAX) + 1)]
    above = np.nanmean(hi) if hi else np.nan
    return below, above

for tag, base in [("edge", "instab_edge_lip"), ("boot", "instab_boot_lip")]:
    ba = df.apply(lambda r: below_above(r, base), axis=1, result_type="expand")
    df[f"below_{tag}"], df[f"above_{tag}"] = ba[0], ba[1]

df["eps_over_gap"] = df["eps_mean"] / df["gap_at_boundary"].replace(0, np.nan)
df.to_csv(os.path.join(RES, "gnn_stability_per_subject_derived.csv"), index=False)

def stat_block(d):
    b = d["below_edge"].dropna(); a = d["above_edge"].dropna()
    m = d.dropna(subset=["below_edge", "above_edge"])
    Wp = wilcoxon(m["below_edge"], m["above_edge"]) if len(m) > 10 else (np.nan, np.nan)
    lipf = d["instab_edge_lip_full"].dropna(); shf = d["instab_edge_sharp_full"].dropna()
    mf = d.dropna(subset=["instab_edge_lip_full", "instab_edge_sharp_full"])
    Wf = wilcoxon(mf["instab_edge_lip_full"], mf["instab_edge_sharp_full"]) if len(mf) > 10 else (np.nan, np.nan)
    dk = d.dropna(subset=["above_edge", "eps_over_gap"])
    rho, prho = spearmanr(dk["above_edge"], dk["eps_over_gap"]) if len(dk) > 10 else (np.nan, np.nan)
    # bootstrap robustness
    mb = d.dropna(subset=["below_boot", "above_boot"])
    Wb = wilcoxon(mb["below_boot"], mb["above_boot"]) if len(mb) > 10 else (np.nan, np.nan)
    return {
        "n": int(len(d)),
        "median_reliable_k": float(d["reliable_k"].median()),
        "instab_below_median": float(b.median()), "instab_below_iqr": [float(b.quantile(.25)), float(b.quantile(.75))],
        "instab_above_median": float(a.median()), "instab_above_iqr": [float(a.quantile(.25)), float(a.quantile(.75))],
        "below_vs_above_wilcoxon_p": float(Wp[1]),
        "frac_below_lt_above": float((m["below_edge"] < m["above_edge"]).mean()),
        "lip_full_median": float(lipf.median()), "sharp_full_median": float(shf.median()),
        "lip_vs_sharp_wilcoxon_p": float(Wf[1]),
        "frac_lip_lt_sharp": float((mf["instab_edge_lip_full"] < mf["instab_edge_sharp_full"]).mean()),
        "davis_kahan_spearman_rho": float(rho), "davis_kahan_spearman_p": float(prho),
        "boot_below_median": float(mb["below_boot"].median()) if len(mb) else np.nan,
        "boot_above_median": float(mb["above_boot"].median()) if len(mb) else np.nan,
        "boot_below_vs_above_wilcoxon_p": float(Wb[1]),
    }

summary = {"overall": stat_block(df)}
for coh, d in df.groupby("cohort"):
    summary[coh] = stat_block(d)

# pre-specified decision
ov = summary["overall"]
dec_a = ov["below_vs_above_wilcoxon_p"] < 0.05 and ov["instab_below_median"] < ov["instab_above_median"]
dec_b = ov["lip_vs_sharp_wilcoxon_p"] < 0.05 and ov["lip_full_median"] < ov["sharp_full_median"]
dec_c = ov["davis_kahan_spearman_rho"] > 0 and ov["davis_kahan_spearman_p"] < 0.05
summary["DECISION"] = {
    "(a)_below<above": bool(dec_a), "(b)_lipschitz<nonlipschitz": bool(dec_b),
    "(c)_instab~eps/gap": bool(dec_c),
    "SUPPORTS_IMPLICATION": bool(dec_a and dec_b and dec_c)}
with open(os.path.join(RES, "gnn_stability_summary.json"), "w") as fh:
    json.dump(summary, fh, indent=2)

# ---- Fig 1: instab vs k, reliable boundary marked ----
fig, axes = plt.subplots(1, 2, figsize=(13, 5))
for ax, coh in zip(axes, ["C190", "C230"]):
    d = df[df.cohort == coh]
    M = d[lipk].to_numpy()
    med = np.nanmedian(M, axis=0); q1 = np.nanpercentile(M, 25, axis=0); q3 = np.nanpercentile(M, 75, axis=0)
    ks = np.arange(1, KMAX + 1)
    ax.plot(ks, med, "-o", ms=3, color="#1f618d", label="median instab (LIP)")
    ax.fill_between(ks, q1, q3, alpha=0.25, color="#1f618d", label="IQR")
    rk = d["reliable_k"].median()
    ax.axvline(rk, color="red", ls="--", lw=2, label=f"median reliable-mode boundary = {rk:.0f}")
    ax.set_xlabel("k (leading spectral modes used)"); ax.set_ylabel("representation instability")
    ax.set_title(f"{coh} (n={len(d)}): instab low below boundary, rises above"); ax.legend(fontsize=8)
fig.suptitle("Fig 1. Untrained spectral-GNN instability vs #modes, with RMT reliable-mode boundary")
fig.tight_layout(); fig.savefig(os.path.join(FIG, "gnn_instability_vs_k.png"), dpi=130); plt.close(fig)

# ---- Fig 2: Lipschitz vs non-Lipschitz (full rank) ----
fig, ax = plt.subplots(figsize=(8, 5))
data, labels, pos = [], [], []
for i, coh in enumerate(["C190", "C230"]):
    d = df[df.cohort == coh]
    data += [d["instab_edge_lip_full"].dropna(), d["instab_edge_sharp_full"].dropna()]
    labels += [f"{coh}\nLIP", f"{coh}\nSHARP"]; pos += [i * 2 + 0.8, i * 2 + 1.2]
parts = ax.violinplot(data, positions=pos, widths=0.35, showmedians=True)
for j, pc in enumerate(parts["bodies"]):
    pc.set_facecolor("#27ae60" if j % 2 == 0 else "#c0392b"); pc.set_alpha(0.6)
ax.set_xticks(pos); ax.set_xticklabels(labels)
ax.set_ylabel("full-rank representation instability")
ax.set_title("Fig 2. Integral-Lipschitz (heat) vs non-Lipschitz (logistic) filter stability")
fig.tight_layout(); fig.savefig(os.path.join(FIG, "lipschitz_vs_nonlipschitz.png"), dpi=130); plt.close(fig)

print(json.dumps(summary, indent=2))
