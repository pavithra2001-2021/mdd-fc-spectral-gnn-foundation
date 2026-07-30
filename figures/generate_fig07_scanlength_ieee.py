"""Redraw the scan-length sensitivity figure (compiled Figure 7).

Nothing is re-simulated. The plotted values are read back out of the vector
paths of an earlier version of the figure, calibrated against the axis
tick-label positions in the same PDF, and re-plotted:

  Panel A: within-subject truncation bars (fewer/more modes at T=190).
  Panel B: the 641 (scan length, corrected count) pairs as a binned box plot
           over five scan-length bins, with the individual points faint
           behind it and the Spearman trend in the title.

Recomputing Spearman rho on the recovered points reproduces the reported
rho=0.19 (non-GSR) to within extraction and jitter noise.

Requires the source PDF named in SRC below, which is not distributed with
this repository.
"""
import numpy as np
import fitz
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import spearmanr

SRC = "PAPER_FIGURES_ORIGINAL_BACKUP/Fig06_scan_length.pdf"

C_FEWER = "#2A9D8F"   # teal: direction consistent with the corrected/reliable count
C_MORE = "#D55E00"    # vermillion: opposite (rarer) direction
C_PTS = "#8FA6AE"     # muted slate for background scatter
C_TREND = "#1F3A5F"   # navy trend line
C_AXIS = "#222222"

plt.rcParams.update({
    "font.size": 10,
    "axes.edgecolor": C_AXIS,
    "text.color": C_AXIS,
    "axes.labelcolor": C_AXIS,
    "xtick.color": C_AXIS,
    "ytick.color": C_AXIS,
    "axes.grid": False,
    "savefig.bbox": "tight",
    "font.family": "DejaVu Sans",
    "pdf.fonttype": 42,
})


# ---------------- extract Panel A bar values ----------------
def extract_panel_a(doc):
    page = doc[0]
    words = page.get_text("words")
    ys_pix, ys_val = [], []
    for w in words:
        x0, y0, x1, y1, text = w[0], w[1], w[2], w[3], w[4]
        if x0 < 40 and text.replace(".", "").isdigit():
            ys_pix.append(y0)
            ys_val.append(float(text))
    order = np.argsort(ys_pix)
    ys_pix = np.array(ys_pix)[order]
    ys_val = np.array(ys_val)[order]
    coef = np.polyfit(ys_pix, ys_val, 1)
    def yval(py):
        return coef[0] * py + coef[1]

    bars = []
    for d in page.get_drawings():
        r = d.get("rect")
        if r is None:
            continue
        w_, h_ = r.x1 - r.x0, r.y1 - r.y0
        # real bars sit on the axis baseline (y1 ~ 265.8); legend swatches float and don't
        if 10 < w_ < 60 and h_ > 5 and r.x0 < 370 and r.y1 > 260:
            bars.append((r.x0, yval(r.y0), d.get("fill")))
    bars.sort()
    # 3 groups (first/middle/last 190), each with a teal "fewer" and amber "more" bar
    groups = ["first 190", "middle 190", "last 190"]
    fewer, more = [], []
    for i in range(3):
        pair = bars[2 * i:2 * i + 2]
        pair.sort(key=lambda b: b[2][0])  # lower red-channel fill = teal ("fewer")
        fewer.append(pair[0][1])
        more.append(pair[1][1])
    return groups, fewer, more


# ---------------- extract Panel B scatter points ----------------
def extract_panel_b(doc):
    page = doc[0]
    words = page.get_text("words")
    xs_pix, xs_val, ys_pix, ys_val = [], [], [], []
    for w in words:
        x0, y0, x1, y1, text = w[0], w[1], w[2], w[3], w[4]
        if y0 > 265 and x0 > 400 and text.isdigit() and len(text) == 3:
            xs_pix.append(x0); xs_val.append(float(text))
        if x0 < 410 and x0 > 400 and text.isdigit() and len(text) == 1:
            ys_pix.append(y0); ys_val.append(float(text))
    cx = np.polyfit(xs_pix, xs_val, 1)
    cy = np.polyfit(ys_pix, ys_val, 1)
    def xval(px): return cx[0] * px + cx[1]
    def yval(py): return cy[0] * py + cy[1]

    pts = []
    for d in page.get_drawings():
        r = d.get("rect")
        if r is None:
            continue
        if r.x0 > 400 and r.x1 < 748 and r.y1 < 266:
            w_, h_ = r.x1 - r.x0, r.y1 - r.y0
            if 0 < w_ < 10 and 0 < h_ < 10 and abs(w_ - 2.83) < 0.15:
                ptx = (r.x0 + r.x1) / 2
                pty = (r.y0 + r.y1) / 2
                pts.append((xval(ptx), yval(pty)))
    return np.array(pts)


doc = fitz.open(SRC)
groups, fewer, more = extract_panel_a(doc)
pts = extract_panel_b(doc)
doc.close()

T = pts[:, 0]
K = np.round(pts[:, 1]).astype(int)  # corrected count is integer-valued; recover from jitter
rho, pval = spearmanr(T, K)
print(f"Panel A fewer%={fewer}, more%={more}")
print(f"Panel B n={len(pts)}, recovered Spearman rho={rho:.3f} (paper reports 0.19)")

# ---------------- Panel B binning ----------------
n_bins = 5
edges = np.quantile(T, np.linspace(0, 1, n_bins + 1))
edges[0] -= 1e-6
bin_idx = np.digitize(T, edges) - 1
bin_idx = np.clip(bin_idx, 0, n_bins - 1)
box_data = [K[bin_idx == i] for i in range(n_bins)]
bin_centers = [T[bin_idx == i].mean() for i in range(n_bins)]
bin_labels = [f"{edges[i]:.0f}–{edges[i+1]:.0f}\n(n={len(box_data[i])})" for i in range(n_bins)]

# ---------------- figure ----------------
fig, ax = plt.subplots(1, 2, figsize=(9.6, 3.7))
fig.subplots_adjust(wspace=0.32, top=0.82, bottom=0.20, left=0.08, right=0.98)

# Panel A
a0 = ax[0]
x = np.arange(3)
w = 0.34
a0.bar(x - w / 2, fewer, w, color=C_FEWER, label="fewer modes at T=190")
a0.bar(x + w / 2, more, w, color=C_MORE, label="more modes at T=190")
a0.set_xticks(x)
a0.set_xticklabels(groups)
a0.set_ylabel("% of C230 subjects")
a0.set_title("A", fontsize=12, fontweight="bold", loc="left", pad=22)
a0.text(0.08, 1.10, r"Within-subject 230$\rightarrow$190 truncation", transform=a0.transAxes,
        fontsize=9.5, ha="left", va="bottom")
a0.set_ylim(0, max(fewer) * 1.35)
a0.legend(frameon=False, fontsize=8.5, loc="upper right")
for xi, v in zip(x - w / 2, fewer):
    a0.text(xi, v + 0.8, f"{v:.0f}", ha="center", fontsize=8)
for xi, v in zip(x + w / 2, more):
    a0.text(xi, v + 0.8, f"{v:.0f}", ha="center", fontsize=8)

# Panel B: binned box summary + faint raw points + trend
a1 = ax[1]
jitter = (np.random.default_rng(0).uniform(-0.4, 0.4, size=len(T)))
a1.scatter(bin_idx + 1 + jitter, K, s=7, color=C_PTS, alpha=0.35, linewidths=0, zorder=1)
bp = a1.boxplot(box_data, positions=np.arange(1, n_bins + 1), widths=0.5, patch_artist=True,
                 showfliers=False, zorder=3)
for patch in bp["boxes"]:
    patch.set_facecolor(C_FEWER)
    patch.set_alpha(0.55)
    patch.set_edgecolor(C_AXIS)
for med in bp["medians"]:
    med.set_color(C_AXIS)
    med.set_linewidth(1.6)
# trend line through bin medians
bin_medians = [np.median(b) for b in box_data]
a1.plot(np.arange(1, n_bins + 1), bin_medians, "-", color=C_TREND, lw=1.8, zorder=4,
        marker="D", ms=4, label="bin median")
a1.set_xticks(np.arange(1, n_bins + 1))
a1.set_xticklabels(bin_labels, fontsize=7.6)
a1.set_xlabel("scan length $T$ (volumes), quantile bins")
a1.set_ylabel("corrected count")
a1.set_title("B", fontsize=12, fontweight="bold", loc="left", pad=22)
a1.text(0.09, 1.10, rf"ABIDE non-GSR: Spearman $\rho$={rho:.2f} (trunc$\rightarrow$150 $\Delta$=$-$0.87 [$-$0.98, $-$0.75])",
        transform=a1.transAxes, fontsize=8.6, ha="left", va="bottom")
a1.legend(frameon=False, fontsize=8, loc="upper left")
a1.set_ylim(0, 9)

for a in ax:
    a.spines["top"].set_visible(False)
    a.spines["right"].set_visible(False)
    a.tick_params(labelsize=9)

fig.savefig("PAPER_FIGURES/Fig07_scanlength_ieee.pdf")
fig.savefig("PAPER_FIGURES/Fig07_scanlength_ieee.png", dpi=200)
print("saved PAPER_FIGURES/Fig07_scanlength_ieee.pdf")
