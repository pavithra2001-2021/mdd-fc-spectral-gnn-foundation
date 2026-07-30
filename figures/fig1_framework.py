import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
plt.rcParams.update({"font.family": "DejaVu Sans"})

fig, ax = plt.subplots(figsize=(9.8, 5.0))
ax.set_xlim(0, 100)
ax.set_ylim(0, 60)
ax.axis("off")

def box(x, y, w, h, title, sub, fc, ec="#3a3a3a", tc="#111", fs=8.6, subfs=6.9):
    ax.add_patch(FancyBboxPatch((x, y), w, h,
        boxstyle="round,pad=0.25,rounding_size=1.2", fc=fc, ec=ec, lw=1.1))
    nlines = title.count("\n") + 1
    ax.text(x + w/2, y + h - 2.6, title, ha="center", va="top",
            fontsize=fs, fontweight="bold", color=tc, linespacing=1.15)
    if sub:
        ax.text(x + w/2, y + h - 2.6 - nlines*3.1 - 1.4, sub, ha="center", va="top",
                fontsize=subfs, color="#333", linespacing=1.3)

def arrow(x0, y0, x1, y1, color="#555", lw=1.3):
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>",
        mutation_scale=12, lw=lw, color=color, shrinkA=1, shrinkB=1))

B  = "#dfe7f2"; O = "#f6ead2"; G = "#e2efe3"; GR = "#ededed"

# region 2 highlight band (behind boxes)
ax.add_patch(FancyBboxPatch((28.5, 25.5), 46.5, 30.0,
    boxstyle="round,pad=0.3,rounding_size=1.6", fc="#fdf6e6", ec="#d98a1f", lw=2.0))
ax.text(28.5 + 46.5/2, 59.2, "PROPOSED AUTOCORRELATION-AWARE CORRECTION",
        ha="center", va="top", fontsize=8.3, fontweight="bold", color="#b5711a")
ax.text(14.3, 59.2, "INPUT & FC CONSTRUCTION", ha="center", va="top",
        fontsize=8.3, fontweight="bold", color="#2c4a73")
ax.text(87.5, 59.2, "EVALUATION & CONTEXT", ha="center", va="top",
        fontsize=8.3, fontweight="bold", color="#3f6b45")

# region 1
box(1.5, 34, 12.0, 17, "Input",
    r"ROI time series" + "\n" + r"$X\in\mathbb{R}^{T\times N}$" +
    "\nREST-meta-MDD,\nABIDE; AAL-116 /\nPower-264", B)
box(15.0, 34, 12.0, 17, "FC\nconstruction",
    "standardize;\nPearson FC $C$;\neigenvalue spectrum\n" + r"$\lambda_1\geq\cdots\geq\lambda_N$", B)

# region 2 (proposed)
box(29.5, 43.5, 15.5, 10.5, "Naive MP edge",
    r"$\lambda_+^{\mathrm{naive}}=(1+\sqrt{q})^2$", O, subfs=7.8)
box(29.5, 27.0, 15.5, 13.5, "Phase-randomized\nsurrogate null",
    "preserves per-ROI\nautocorrelation;\nbreaks cross-ROI\ncoupling", O)
box(47.5, 33.0, 12.5, 15.0, "Corrected\nspectral edge",
    "pooled 99th\npercentile of\nsurrogate\neigenvalues", O)
box(61.5, 33.0, 12.5, 15.0, "Corrected\nresolvable-mode\ncount",
    r"$K_{\mathrm{corr}}$", O, subfs=8.4)

# region 3 (evaluation + downstream)
box(77.0, 33.0, 21.0, 15.0, "Evaluation",
    "null controls,\nplanted-rank simulation,\neffective-DOF, scan length,\nsite vs diagnosis, motion", G, subfs=6.7)
box(58.5, 6.0, 18.5, 13.0, "External directional\ncomparison",
    "ABIDE-I\n(different disorder)", GR, ec="#8a8a8a", tc="#333")
box(79.5, 6.0, 19.0, 13.0, "Secondary untrained\nspectral-GNN\nstability probe",
    "not a classifier", GR, ec="#8a8a8a", tc="#444")

# arrows
arrow(13.5, 42.5, 15.0, 42.5)
arrow(27.0, 42.5, 29.5, 48.7)
arrow(27.0, 42.5, 29.5, 33.5)
arrow(45.0, 48.7, 47.5, 42.0)
arrow(45.0, 33.5, 47.5, 38.0)
arrow(60.0, 40.5, 61.5, 40.5)
arrow(74.0, 40.5, 77.0, 40.5)
arrow(66.0, 33.0, 66.0, 19.2, color="#8a8a8a")
arrow(70.0, 33.0, 88.0, 19.2, color="#8a8a8a")

import os
_out = os.environ.get("MDD_FC_FIG_OUT", "figures")
os.makedirs(_out, exist_ok=True)
fig.savefig(os.path.join(_out, "Fig01_architecture_pipeline.pdf"), bbox_inches="tight")
fig.savefig(os.path.join(_out, "Fig01_preview.png"), dpi=150, bbox_inches="tight")
print("saved Fig01")
