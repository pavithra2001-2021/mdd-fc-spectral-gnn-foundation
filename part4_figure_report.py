"""Part 4: 2-panel figure (eff-DOF bridge + calibration) and Methods/Results draft + verdict."""
import os, json, numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import spearmanr

RUN = r"D:\Ph.D\June Paper\RMT_NOVELTY_2026-07-07"
RES = os.path.join(RUN, "01_results"); FIG = os.path.join(RUN, "02_figs")
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "DejaVu Sans"],
                     "axes.spines.top": False, "axes.spines.right": False,
                     "axes.titlesize": 11, "axes.titleweight": "bold", "axes.labelsize": 10})
TEAL = "#2a9d8f"; NAVY = "#1f3a5f"; AMBER = "#e9a13b"; RED = "#c56b78"; PURPLE = "#7b4fa3"

p2 = pd.read_csv(os.path.join(RES, "part2_effective_dof.csv"))
p3 = pd.read_csv(os.path.join(RES, "part3_calibration.csv"))
p1 = pd.read_csv(os.path.join(RES, "part1_rankwise_per_subject.csv"))
p1sum = json.load(open(os.path.join(RES, "part1_rankwise_summary.json")))

fig, axes = plt.subplots(1, 2, figsize=(11, 4.6))

# --- Panel A: effective-DOF bridge ---
ax = axes[0]
colmap = {"AAL116_nonGSR": NAVY, "Power264_nonGSR": AMBER, "AAL116_GSR": TEAL}
d = p2.dropna(subset=["T_eff_edge", "T_eff_xdf"])
for (a, pl), g in d.groupby(["atlas", "pipeline"]):
    ax.scatter(g.T_eff_xdf, g.T_eff_edge, s=10, alpha=0.4,
               color=colmap.get(f"{a}_{pl}", "0.5"), label=f"{a}/{pl}")
rho, pval = spearmanr(d.T_eff_xdf, d.T_eff_edge)
lo = min(d.T_eff_xdf.min(), d.T_eff_edge.min()); hi = max(d.T_eff_xdf.quantile(.99), d.T_eff_edge.quantile(.99))
ax.plot([lo, hi], [lo, hi], "k--", lw=1, alpha=0.6)
ax.set_xlabel("xDF-style $T_{\\mathrm{eff}}$ (from ROI autocorrelation)")
ax.set_ylabel("$T_{\\mathrm{eff}}$ implied by corrected edge")
ax.set_title(f"A  Effective-DOF bridge (Spearman $\\rho$={rho:.2f})", loc="left")
ax.legend(frameon=False, fontsize=8)

# --- Panel B: calibration curve ---
ax = axes[1]
ax.plot(p3.rho, p3.sig_recovered_median, "-o", color=PURPLE, label="recovered rank (planted=5)")
ax.axhline(p3.r_planted.iloc[0], ls=":", color=PURPLE, alpha=0.6)
ax.fill_between(p3.rho, p3.sig_recovered_mean - p3.sig_recovered_sd,
                p3.sig_recovered_mean + p3.sig_recovered_sd, color=PURPLE, alpha=0.12)
ax.set_xlabel("AR(1) $\\rho$"); ax.set_ylabel("recovered rank ($K_{\\mathrm{FDR}}$)", color=PURPLE)
ax.set_ylim(0, p3.r_planted.iloc[0] + 3)
ax2 = ax.twinx(); ax2.spines["top"].set_visible(False)
ax2.plot(p3.rho, p3.null_fpr, "-s", color=RED, label="null false-positive rate")
ax2.axhline(0.05, ls=":", color=RED, alpha=0.6)
ax2.set_ylabel("null false-positive rate", color=RED); ax2.set_ylim(0, max(0.2, p3.null_fpr.max() * 1.3 + 0.02))
ax.set_title("B  Calibration across autocorrelation", loc="left")
l1, la1 = ax.get_legend_handles_labels(); l2, la2 = ax2.get_legend_handles_labels()
ax.legend(l1 + l2, la1 + la2, frameon=False, fontsize=8, loc="center right")

fig.tight_layout()
for ext in ("png", "pdf", "svg"):
    fig.savefig(os.path.join(FIG, f"rmt_novelty_2panel.{ext}"), dpi=300, bbox_inches="tight")
plt.close(fig)

# --- stability comparison (Part 1) ---
def line(cond):
    s = p1sum[cond]
    return (f"  {cond}: K_FDR med={s['K_FDR']['median']:.0f} IQR={s['K_FDR']['iqr']:.0f} CV={s['K_FDR']['cv']:.2f} | "
            f"K_FWER med={s['K_FWER']['median']:.0f} IQR={s['K_FWER']['iqr']:.0f} | "
            f"pooled99 med={s['pooled99']['median']:.0f} IQR={s['pooled99']['iqr']:.0f} CV={s['pooled99']['cv']:.2f}")
conds = [c for c in p1sum if c.endswith("nonGSR") or c.endswith("GSR")]
xspread = p1sum["cross_condition_median_spread"]

report = []
report.append("=== PART 1: rank-wise vs pooled-99th (per-condition dispersion) ===")
for c in conds: report.append(line(c))
report.append("\ncross-condition median spread (lower = more stable across atlas/pipeline):")
for est, v in xspread.items():
    report.append(f"  {est}: medians={['%.0f'%m for m in v['medians']]} range={v['range']:.0f} CV={v['cv']:.2f}")
report.append(f"\n=== PART 2: effective-DOF bridge: Spearman rho={rho:.2f} (p={pval:.1e}, n={len(d)}) ===")
report.append(f"  T_eff(edge) median={d.T_eff_edge.median():.0f}, xDF T_eff median={d.T_eff_xdf.median():.0f}, nominal T median={d['T'].median():.0f}")
report.append("\n=== PART 3: calibration ===")
for _, r in p3.iterrows():
    report.append(f"  rho={r.rho}: null_FPR={r.null_fpr:.2f} (mean K={r.null_mean_K:.2f}), recovered={r.sig_recovered_median:.0f}/{int(r.r_planted)}")
txt = "\n".join(report)
open(os.path.join(RES, "novelty_summary.txt"), "w").write(txt)
print(txt)
