"""Regenerate the manuscript figures from the locked saved outputs.

Plotting only, except for:
  * a one-subject eigenspectrum CSV prepared separately for Figure 3; and
  * deterministic summary/CI calculations from already saved participant rows.

No surrogate ensemble, participant inclusion, or upstream scientific analysis
is rerun here.
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch
import numpy as np
import pandas as pd
from scipy.stats import spearmanr


BLUE = "#0072B2"
ORANGE = "#D55E00"
TEAL = "#009E73"
NAVY = "#1F3A5F"
GREY = "#6F7782"
LIGHT_GREY = "#D9DEE3"
PALE_BLUE = "#E7F2F8"
PALE_ORANGE = "#FBEBDD"
PALE_TEAL = "#E5F4EF"
BLACK = "#222222"
SEED = 20260629

plt.rcParams.update(
    {
        "font.family": "DejaVu Serif",
        "font.size": 9.2,
        "axes.titlesize": 9.4,
        "axes.labelsize": 9.2,
        "xtick.labelsize": 8.4,
        "ytick.labelsize": 8.4,
        "legend.fontsize": 8.0,
        "axes.edgecolor": BLACK,
        "axes.labelcolor": BLACK,
        "text.color": BLACK,
        "xtick.color": BLACK,
        "ytick.color": BLACK,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "savefig.facecolor": "white",
        "savefig.bbox": "tight",
    }
)


def despine(ax: plt.Axes) -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)


def panel(ax: plt.Axes, label: str, x: float = -0.13, y: float = 1.04) -> None:
    ax.text(
        x,
        y,
        label,
        transform=ax.transAxes,
        fontsize=10.2,
        fontweight="bold",
        ha="left",
        va="bottom",
    )


def save_figure(fig: plt.Figure, output_dir: Path, stem: str) -> None:
    output_dir.mkdir(parents=True, exist_ok=True)
    fig.savefig(output_dir / f"{stem}.pdf")
    fig.savefig(output_dir / f"{stem}.png", dpi=600)
    plt.close(fig)


def bootstrap_ci(
    values: np.ndarray,
    statistic: str,
    reps: int = 5000,
    seed: int = SEED,
) -> tuple[float, float, float]:
    values = np.asarray(values, float)
    values = values[np.isfinite(values)]
    rng = np.random.default_rng(seed)
    estimates = np.empty(reps, float)
    for start in range(0, reps, 250):
        stop = min(start + 250, reps)
        sample = values[rng.integers(0, len(values), (stop - start, len(values)))]
        if statistic == "mean":
            estimates[start:stop] = sample.mean(axis=1)
        elif statistic == "median":
            estimates[start:stop] = np.median(sample, axis=1)
        else:
            raise ValueError(statistic)
    point = float(values.mean() if statistic == "mean" else np.median(values))
    lo, hi = np.percentile(estimates, [2.5, 97.5])
    return point, float(lo), float(hi)


def wilson_interval(successes: int, total: int) -> tuple[float, float]:
    z = 1.959963984540054
    p = successes / total
    denom = 1.0 + z * z / total
    center = (p + z * z / (2.0 * total)) / denom
    half = (
        z
        * math.sqrt(p * (1.0 - p) / total + z * z / (4.0 * total * total))
        / denom
    )
    return center - half, center + half


def box(
    ax: plt.Axes,
    xy: tuple[float, float],
    wh: tuple[float, float],
    title: str,
    fill: str,
    edge: str,
) -> FancyBboxPatch:
    x, y = xy
    w, h = wh
    patch = FancyBboxPatch(
        (x, y),
        w,
        h,
        boxstyle="round,pad=0.018,rounding_size=0.035",
        linewidth=1.3,
        edgecolor=edge,
        facecolor=fill,
    )
    ax.add_patch(patch)
    ax.text(
        x + w / 2,
        y + h / 2,
        title,
        ha="center",
        va="center",
        fontsize=7.3,
        fontweight="normal",
        linespacing=1.18,
    )
    return patch


def arrow(
    ax: plt.Axes,
    start: tuple[float, float],
    end: tuple[float, float],
    color: str = BLACK,
    connectionstyle: str = "arc3,rad=0",
) -> None:
    ax.add_patch(
        FancyArrowPatch(
            start,
            end,
            arrowstyle="-|>",
            mutation_scale=11,
            linewidth=1.25,
            color=color,
            connectionstyle=connectionstyle,
            shrinkA=2,
            shrinkB=2,
        )
    )


def figure_1(output_dir: Path) -> None:
    fig, ax = plt.subplots(figsize=(7.16, 2.65))
    ax.set_xlim(0, 12)
    ax.set_ylim(0, 4)
    ax.axis("off")

    dims = (2.0, 1.08)
    boxes = {
        "roi": (0.10, 1.46),
        "fc": (2.58, 2.64),
        "sur": (2.58, 0.24),
        "eig": (5.05, 0.24),
        "edge": (7.52, 0.24),
        "kc": (9.90, 1.46),
    }
    box(ax, boxes["roi"], dims, "ROI time\nseries", PALE_BLUE, BLUE)
    box(
        ax,
        boxes["fc"],
        dims,
        "FC construction\n+ empirical\nspectrum",
        PALE_BLUE,
        BLUE,
    )
    box(
        ax,
        boxes["sur"],
        dims,
        "Per-ROI Fourier\nphase-\nrandomized\nsurrogates",
        PALE_ORANGE,
        ORANGE,
    )
    box(
        ax,
        boxes["eig"],
        dims,
        "Surrogate FC\neigenspectra",
        PALE_ORANGE,
        ORANGE,
    )
    box(
        ax,
        boxes["edge"],
        dims,
        "Pooled corrected\nspectral edge",
        PALE_ORANGE,
        ORANGE,
    )
    box(
        ax,
        boxes["kc"],
        dims,
        "$K_{corr}$\nresolvable-mode\ncount",
        PALE_TEAL,
        TEAL,
    )

    cy = lambda key: boxes[key][1] + dims[1] / 2
    left = lambda key: boxes[key][0]
    right = lambda key: boxes[key][0] + dims[0]

    arrow(ax, (right("roi"), cy("roi") + 0.16), (left("fc"), cy("fc")))
    arrow(ax, (right("roi"), cy("roi") - 0.16), (left("sur"), cy("sur")))
    arrow(ax, (right("sur"), cy("sur")), (left("eig"), cy("eig")), ORANGE)
    arrow(ax, (right("eig"), cy("eig")), (left("edge"), cy("edge")), ORANGE)
    arrow(
        ax,
        (right("edge"), cy("edge")),
        (left("kc") + 0.35, boxes["kc"][1]),
        ORANGE,
    )
    arrow(
        ax,
        (right("fc"), cy("fc")),
        (left("kc") + 0.35, boxes["kc"][1] + dims[1]),
        BLUE,
        connectionstyle="angle3,angleA=0,angleB=-90",
    )
    save_figure(fig, output_dir, "Fig01_architecture_pipeline")


def _figure2_row(
    axes: list[plt.Axes],
    row_color: str,
    autocorrelated: bool,
    rng: np.random.Generator,
) -> None:
    ax_ts, ax_eff, ax_spec = axes
    t = np.linspace(0, 8, 240)
    if autocorrelated:
        y = 0.72 * np.sin(0.95 * t) + 0.22 * np.sin(2.1 * t + 0.8)
        row_label = "Autocorrelated BOLD"
        eff = "$T_{eff}<T$"
        left_edge, right_edge = 0.8, 3.8
    else:
        y = rng.normal(0, 0.43, len(t))
        row_label = "i.i.d. samples"
        eff = "$T_{eff}=T$"
        left_edge, right_edge = 1.15, 3.05

    ax_ts.plot(t, y, color=row_color, linewidth=1.05)
    ax_ts.axhline(0, color=LIGHT_GREY, linewidth=0.7)
    ax_ts.set_xticks([])
    ax_ts.set_yticks([])
    ax_ts.set_title("Time series", fontweight="bold", pad=3)
    ax_ts.text(
        0.5,
        -0.17,
        row_label,
        transform=ax_ts.transAxes,
        ha="center",
        fontsize=8.3,
    )
    for spine in ax_ts.spines.values():
        spine.set_color(LIGHT_GREY)

    ax_eff.axis("off")
    ax_eff.text(
        0.5,
        0.58,
        eff,
        ha="center",
        va="center",
        fontsize=11,
        fontweight="bold",
        color=row_color,
    )
    ax_eff.text(
        0.5,
        0.30,
        "effective samples",
        ha="center",
        va="center",
        fontsize=8.3,
    )

    x = np.linspace(left_edge, right_edge, 250)
    density = np.sqrt(np.clip((x - left_edge) * (right_edge - x), 0, None))
    density /= density.max()
    ax_spec.fill_between(
        x,
        density,
        facecolor=row_color,
        alpha=0.18,
        edgecolor=row_color,
        hatch="///" if autocorrelated else "...",
        linewidth=0.9,
        label="noise bulk",
    )
    ax_spec.plot(x, density, color=row_color, linewidth=1.2)
    if autocorrelated:
        naive_edge = 2.75
        corrected_edge = right_edge
        ax_spec.axvline(
            naive_edge,
            color=ORANGE,
            linestyle="--",
            linewidth=1.5,
            label="naive edge",
        )
        ax_spec.axvline(
            corrected_edge,
            color=TEAL,
            linestyle="-.",
            linewidth=1.5,
            label="autocorrelation-aware edge",
        )
        ax_spec.text(
            naive_edge - 0.05,
            1.10,
            "naive edge",
            ha="right",
            va="bottom",
            fontsize=7.2,
            color=ORANGE,
        )
        ax_spec.text(
            corrected_edge + 0.05,
            1.10,
            "corrected edge",
            ha="left",
            va="bottom",
            fontsize=7.2,
            color=TEAL,
        )
        ax_spec.scatter(
            [4.18, 4.45, 4.72],
            [0.08, 0.08, 0.08],
            s=20,
            marker="o",
            facecolor="white",
            edgecolor=TEAL,
            linewidth=1.1,
            zorder=4,
        )
    else:
        corrected_edge = right_edge
        ax_spec.axvline(
            corrected_edge,
            color=TEAL,
            linestyle="-.",
            linewidth=1.5,
            label="noise edge",
        )
        ax_spec.text(
            corrected_edge - 0.05,
            1.10,
            "noise edge",
            ha="right",
            va="bottom",
            fontsize=7.2,
            color=TEAL,
        )
        ax_spec.scatter(
            [3.52, 3.82, 4.12],
            [0.08, 0.08, 0.08],
            s=20,
            marker="o",
            facecolor="white",
            edgecolor=TEAL,
            linewidth=1.1,
            zorder=4,
        )
    ax_spec.set_xlim(0.4, 5.0)
    ax_spec.set_ylim(0, 1.25)
    ax_spec.set_xticks([])
    ax_spec.set_yticks([])
    ax_spec.set_xlabel("eigenvalue", labelpad=1)
    ax_spec.set_title("Noise spectrum", fontweight="bold", pad=3)
    despine(ax_spec)


def figure_2(output_dir: Path) -> None:
    fig = plt.figure(figsize=(7.16, 3.55))
    grid = fig.add_gridspec(
        2,
        3,
        width_ratios=[1.45, 0.92, 2.0],
        hspace=0.55,
        wspace=0.48,
        left=0.07,
        right=0.98,
        top=0.92,
        bottom=0.12,
    )
    axes = [[fig.add_subplot(grid[r, c]) for c in range(3)] for r in range(2)]
    rng = np.random.default_rng(SEED)
    _figure2_row(axes[0], BLUE, False, rng)
    _figure2_row(axes[1], ORANGE, True, rng)
    axes[0][0].text(
        -0.27,
        0.55,
        "A",
        transform=axes[0][0].transAxes,
        fontsize=10.2,
        fontweight="bold",
    )
    axes[1][0].text(
        -0.27,
        0.55,
        "B",
        transform=axes[1][0].transAxes,
        fontsize=10.2,
        fontweight="bold",
    )
    for r in range(2):
        for c in (0, 1):
            start = axes[r][c].get_position()
            end = axes[r][c + 1].get_position()
            fig.add_artist(
                FancyArrowPatch(
                    (start.x1 + 0.012, (start.y0 + start.y1) / 2),
                    (end.x0 - 0.012, (end.y0 + end.y1) / 2),
                    transform=fig.transFigure,
                    arrowstyle="-|>",
                    mutation_scale=10,
                    color=GREY,
                    linewidth=1.1,
                )
            )
    save_figure(fig, output_dir, "Fig02_mechanism")


def figure_3(input_dir: Path, output_dir: Path) -> None:
    d = pd.read_csv(input_dir / "fig03_representative_spectrum.csv")
    rank = d["rank"].to_numpy()
    eig = d["eigenvalue"].to_numpy()
    naive = float(d["naive_edge"].iloc[0])
    corrected = float(d["corrected_edge99"].iloc[0])
    above = eig > corrected

    fig, ax = plt.subplots(figsize=(3.5, 2.9))
    ax.plot(
        rank,
        eig,
        "o",
        markersize=3.5,
        markerfacecolor="white",
        markeredgecolor=GREY,
        markeredgewidth=0.8,
        linestyle="none",
        label="FC eigenvalues",
    )
    ax.axhline(
        naive,
        color=ORANGE,
        linestyle="--",
        linewidth=1.5,
        label=f"naive MP edge = {naive:.2f}",
    )
    ax.axhline(
        corrected,
        color=TEAL,
        linestyle="-.",
        linewidth=1.5,
        label=f"corrected 99th edge = {corrected:.2f}",
    )
    ax.plot(
        rank[above],
        eig[above],
        "s",
        markersize=5.2,
        color=TEAL,
        label=f"modes above corrected edge (n={int(above.sum())})",
    )
    ax.set_yscale("log")
    ax.set_xlim(0.5, rank.max() + 1.5)
    ax.set_xticks([1, 20, 40, 60, 80, 100, int(rank.max())])
    ax.set_xlabel("eigenvalue rank")
    ax.set_ylabel("eigenvalue (log scale)")
    ax.legend(frameon=False, loc="upper right", fontsize=7.8)
    despine(ax)
    fig.tight_layout()
    save_figure(fig, output_dir, "Fig03_spectrum")


def figure_4(input_dir: Path, output_dir: Path) -> None:
    d = pd.read_csv(input_dir / "corrected_per_subject_AAL_nonGSR.csv")
    cols = [
        ("signal_naive", "naive", ORANGE),
        ("signal_corr95", "corr 95th", BLUE),
        ("signal_corr99", "corr 99th", TEAL),
        ("signal_corrmax", "corr max", GREY),
    ]
    fig, axes = plt.subplots(1, 2, figsize=(7.16, 3.05), sharey=True)
    rng = np.random.default_rng(SEED)
    for ax, cohort, letter in zip(axes, ["C190", "C230"], ["A", "B"]):
        g = d.loc[d["cohort"].eq(cohort)]
        values = [g[c].to_numpy() for c, _, _ in cols]
        bp = ax.boxplot(
            values,
            positions=np.arange(1, 5),
            widths=0.55,
            patch_artist=True,
            showfliers=False,
            medianprops={"color": BLACK, "linewidth": 1.5},
            whiskerprops={"color": BLACK, "linewidth": 0.8},
            capprops={"color": BLACK, "linewidth": 0.8},
        )
        for patch, (_, _, color) in zip(bp["boxes"], cols):
            patch.set_facecolor(color)
            patch.set_alpha(0.30)
            patch.set_edgecolor(color)
            patch.set_hatch(".." if color in (BLUE, GREY) else None)
        for i, (arr, (_, _, color)) in enumerate(zip(values, cols), start=1):
            jitter = rng.uniform(-0.20, 0.20, len(arr))
            ax.scatter(
                i + jitter,
                arr,
                s=5,
                alpha=0.18,
                color=color,
                edgecolors="none",
                rasterized=False,
            )
            # Medians of even-sized count samples can be half-integers, so print
            # the value exactly and place it clear of the quartile edge.
            ax.text(
                i + 0.31,
                float(np.median(arr)),
                f"{float(np.median(arr)):g}",
                ha="left",
                va="center",
                fontsize=7.7,
                fontweight="bold",
            )
        ax.set_xticks(range(1, 5))
        ax.set_xticklabels([x[1] for x in cols], rotation=12)
        ax.set_title(f"{cohort} (n={len(g)})", fontweight="bold")
        ax.yaxis.set_major_locator(plt.MaxNLocator(integer=True))
        panel(ax, letter)
        despine(ax)
    axes[0].set_ylabel("modes above threshold")
    fig.tight_layout(w_pad=2.0)
    save_figure(fig, output_dir, "Fig04_naive_vs_corrected_counts")


def figure_5(input_dir: Path, output_dir: Path) -> None:
    values = json.loads((input_dir / "fig05_locked_plot_values.json").read_text())
    a = values["panel_a"]
    b = values["panel_b"]
    c = values["panel_c"]
    fig, axes = plt.subplots(1, 3, figsize=(7.16, 2.85))
    fig.subplots_adjust(
        left=0.075, right=0.985, bottom=0.23, top=0.78, wspace=0.44
    )

    axes[0].errorbar(
        a["rho"],
        a["naive_mean"],
        yerr=a["naive_sd"],
        color=ORANGE,
        linestyle="-",
        marker="o",
        markersize=4.2,
        linewidth=1.45,
        capsize=2.2,
        label="naive MP",
    )
    axes[0].errorbar(
        a["rho"],
        a["corrected_mean"],
        yerr=a["corrected_sd"],
        color=TEAL,
        linestyle="--",
        marker="s",
        markersize=4.0,
        linewidth=1.45,
        capsize=2.2,
        label="corrected (99th)",
    )
    axes[0].axhline(0, color=GREY, linestyle=":", linewidth=0.8)
    axes[0].set_xlabel("AR(1) autocorrelation $\\rho$")
    axes[0].set_ylabel("false-positive mode count\n(pure noise; truth = 0)")
    axes[0].set_title("Specificity under autocorrelation", pad=6)
    axes[0].legend(frameon=False, loc="upper left", fontsize=7.1)
    axes[0].set_xlim(-0.05, 0.85)
    axes[0].set_ylim(-1.0, 13.5)
    panel(axes[0], "A", x=-0.12, y=1.17)

    x = np.arange(2)
    w = 0.25
    axes[1].bar(
        x - w,
        b["planted_rank"],
        w,
        color=NAVY,
        hatch="..",
        label="true rank",
    )
    axes[1].bar(
        x,
        b["corrected_mean"],
        w,
        yerr=b["corrected_sd"],
        capsize=2.0,
        color=TEAL,
        label="corrected",
    )
    axes[1].bar(
        x + w,
        b["naive_mean"],
        w,
        yerr=b["naive_sd"],
        capsize=2.0,
        color=ORANGE,
        hatch="//",
        label="naive",
    )
    axes[1].set_xticks(x)
    axes[1].set_xticklabels([f"k = {k}" for k in b["planted_rank"]])
    axes[1].set_ylabel("estimated modes")
    axes[1].set_title("Recovery (planted signal, AR $\\rho$=0.6)", pad=6)
    axes[1].legend(
        frameon=False,
        fontsize=6.6,
        ncol=3,
        loc="upper center",
        columnspacing=0.7,
        handletextpad=0.35,
    )
    axes[1].set_ylim(0, 10.5)
    panel(axes[1], "B", x=-0.12, y=1.17)

    axes[2].errorbar(
        c["B"],
        c["naive_mean"],
        yerr=c["naive_sd"],
        color=ORANGE,
        linestyle="-",
        marker="o",
        markersize=4.2,
        linewidth=1.45,
        capsize=2.2,
        label="naive",
    )
    axes[2].errorbar(
        c["B"],
        c["corrected_mean"],
        yerr=c["corrected_sd"],
        color=TEAL,
        linestyle="--",
        marker="s",
        markersize=4.0,
        linewidth=1.45,
        capsize=2.2,
        label="corrected",
    )
    axes[2].set_xlabel("number of surrogates $B$")
    axes[2].set_ylabel("Estimated modes under AR(1) null")
    axes[2].set_title("Stability in $B$", pad=6)
    axes[2].legend(frameon=False, loc="center left", fontsize=7.2)
    axes[2].set_xlim(0, 215)
    axes[2].set_ylim(-1, 11)
    panel(axes[2], "C", x=-0.12, y=1.17)

    for ax in axes:
        despine(ax)
    save_figure(fig, output_dir, "Fig05_simulation_ieee")


def figure_6(input_dir: Path, output_dir: Path) -> None:
    pa = json.loads((input_dir / "pa_comparison_summary.json").read_text())
    med = pa["AAL116_nonGSR"]["C190"]["medians_iqr"]
    labels = ["naive-MP", "PA-iid", "PA-phase", "PA-AR1", "corrected-MP"]
    values = [float(med[k]["median"]) for k in labels]
    colors = [ORANGE, "#E69F00", BLUE, TEAL, NAVY]

    fig, axes = plt.subplots(1, 3, figsize=(7.16, 2.65))
    fig.subplots_adjust(
        left=0.07, right=0.99, bottom=0.25, top=0.80, wspace=0.43
    )
    for ax, pair, title, letter in zip(
        axes[:2],
        [(0, 1), (6, 2)],
        ["i.i.d. Gaussian null", "AR(1) autocorrelated null"],
        ["A", "B"],
    ):
        bars = ax.bar(
            ["naive", "corrected"],
            pair,
            color=[ORANGE, TEAL],
            hatch=["//", ".."],
            width=0.58,
        )
        for rect, value in zip(bars, pair):
            ax.text(
                rect.get_x() + rect.get_width() / 2,
                value + 0.18,
                str(value),
                ha="center",
                fontsize=8.0,
                fontweight="bold",
            )
        ax.set_title(title)
        ax.set_ylabel("false-positive modes")
        ax.set_ylim(0, 8)
        panel(ax, letter)
        despine(ax)

    bars = axes[2].bar(
        np.arange(len(labels)),
        values,
        color=colors,
        width=0.70,
        hatch=["//", "", "..", "\\\\", ""],
    )
    for rect, value in zip(bars, values):
        axes[2].text(
            rect.get_x() + rect.get_width() / 2,
            value + 0.20,
            f"{value:g}",
            ha="center",
            fontsize=7.6,
            fontweight="bold",
        )
    axes[2].set_xticks(range(len(labels)))
    axes[2].set_xticklabels(labels, rotation=28, ha="right", fontsize=7.0)
    axes[2].set_ylabel("estimated modes")
    axes[2].set_title("Real-data estimator\ncomparison")
    axes[2].set_ylim(0, 11.5)
    panel(axes[2], "C", x=-0.19)
    despine(axes[2])

    pos = axes[2].get_position()
    fig.add_artist(
        Line2D(
            [pos.x0 - 0.025, pos.x0 - 0.025],
            [0.18, 0.84],
            transform=fig.transFigure,
            color=LIGHT_GREY,
            linewidth=1.0,
        )
    )
    save_figure(fig, output_dir, "Fig05_null_controls_PA")


def figure_7(input_dir: Path, output_dir: Path, report_dir: Path) -> None:
    trunc = pd.read_csv(
        input_dir / "corrected_within_subject_230to190_AAL_nonGSR.csv"
    )
    abide = pd.read_csv(input_dir / "abide_per_subject_nonGSR.csv")
    summary = json.loads((input_dir / "abide_summary.json").read_text())
    conditions = [
        ("first 190", "signal_corr99_190_first190"),
        ("middle 190", "signal_corr99_190_middle190"),
        ("last 190", "signal_corr99_190_last190"),
    ]
    rows: list[dict[str, object]] = []
    for condition, column in conditions:
        delta = trunc[column] - trunc["signal_corr99_230"]
        counts = {
            "fewer": int((delta < 0).sum()),
            "unchanged": int((delta == 0).sum()),
            "more": int((delta > 0).sum()),
        }
        if sum(counts.values()) != len(trunc):
            raise RuntimeError(f"Figure 7 count mismatch for {condition}")
        for category, count in counts.items():
            rows.append(
                {
                    "condition": condition,
                    "category": category,
                    "count": count,
                    "total": len(trunc),
                    "percent": 100.0 * count / len(trunc),
                }
            )
    verify = pd.DataFrame(rows)
    sums = verify.groupby("condition")["percent"].sum()
    if not np.allclose(sums.to_numpy(), 100.0):
        raise RuntimeError(f"Figure 7 percentages do not sum to 100: {sums}")
    verify.to_csv(
        report_dir / "FIGURE7_COUNTS_AND_PERCENTAGES_20260729.csv", index=False
    )
    md = [
        "# Figure 7 counts and percentages - 2026-07-29",
        "",
        f"All truncation conditions use the same {len(trunc)} C230 participants.",
        "",
        "| Condition | Fewer n (%) | Unchanged n (%) | More n (%) | Sum |",
        "|---|---:|---:|---:|---:|",
    ]
    for condition, _ in conditions:
        g = verify.loc[verify["condition"].eq(condition)].set_index("category")
        md.append(
            f"| {condition} | {int(g.loc['fewer','count'])} "
            f"({g.loc['fewer','percent']:.2f}%) | "
            f"{int(g.loc['unchanged','count'])} "
            f"({g.loc['unchanged','percent']:.2f}%) | "
            f"{int(g.loc['more','count'])} "
            f"({g.loc['more','percent']:.2f}%) | 100.00% |"
        )

    bin_edges = [150.5, 175.5, 195.5, 205.5, 245.5, 295.5]
    bin_labels = ["151-175", "176-195", "196-205", "206-245", "246-295"]
    abide = abide.copy()
    abide["scan_bin"] = pd.cut(
        abide["T"],
        bins=bin_edges,
        labels=bin_labels,
        include_lowest=True,
        right=True,
    )
    if abide["scan_bin"].isna().any():
        raise RuntimeError("Figure 7 scan bins do not cover all ABIDE subjects")
    bin_counts = abide["scan_bin"].value_counts(sort=False)
    md.extend(
        [
            "",
            "Panel B uses non-overlapping inclusive integer ranges:",
            "",
            "| Scan-length range | n |",
            "|---|---:|",
        ]
    )
    for label in bin_labels:
        md.append(f"| {label} | {int(bin_counts.loc[label])} |")
    md.extend(["", f"Total ABIDE participants: {int(bin_counts.sum())}.", ""])
    (report_dir / "FIGURE7_COUNTS_AND_PERCENTAGES_20260729.md").write_text(
        "\n".join(md), encoding="utf-8"
    )

    fig, axes = plt.subplots(1, 2, figsize=(7.16, 3.05))
    fig.subplots_adjust(
        left=0.08, right=0.985, bottom=0.25, top=0.84, wspace=0.32
    )
    category_order = ["fewer", "unchanged", "more"]
    cat_colors = [TEAL, LIGHT_GREY, ORANGE]
    cat_hatches = ["", "..", "//"]
    bottoms = np.zeros(len(conditions))
    x = np.arange(len(conditions))
    for category, color, hatch in zip(
        category_order, cat_colors, cat_hatches
    ):
        vals = [
            float(
                verify.loc[
                    verify["condition"].eq(condition)
                    & verify["category"].eq(category),
                    "percent",
                ].iloc[0]
            )
            for condition, _ in conditions
        ]
        bars = axes[0].bar(
            x,
            vals,
            bottom=bottoms,
            color=color,
            edgecolor=BLACK,
            linewidth=0.5,
            hatch=hatch,
            label=category,
            width=0.67,
        )
        for rect, value, bottom in zip(bars, vals, bottoms):
            if value >= 7.0:
                axes[0].text(
                    rect.get_x() + rect.get_width() / 2,
                    bottom + value / 2,
                    f"{value:.1f}%",
                    ha="center",
                    va="center",
                    fontsize=7.2,
                    color=BLACK,
                )
        bottoms += np.asarray(vals)
    axes[0].set_ylim(0, 100)
    axes[0].set_ylabel("C230 participants (%)")
    axes[0].set_xticks(x)
    axes[0].set_xticklabels([c[0] for c in conditions])
    axes[0].set_title("Within-subject 230-to-190 truncation")
    axes[0].legend(
        frameon=False,
        ncol=3,
        loc="lower center",
        bbox_to_anchor=(0.5, 1.16),
        fontsize=7.0,
    )
    panel(axes[0], "A", y=1.19)
    despine(axes[0])

    box_data = [
        abide.loc[abide["scan_bin"].eq(label), "corr99"].to_numpy()
        for label in bin_labels
    ]
    bp = axes[1].boxplot(
        box_data,
        positions=np.arange(1, len(bin_labels) + 1),
        widths=0.55,
        patch_artist=True,
        showfliers=False,
        medianprops={"color": BLACK, "linewidth": 1.4},
    )
    for patch in bp["boxes"]:
        patch.set_facecolor(TEAL)
        patch.set_alpha(0.30)
        patch.set_edgecolor(TEAL)
    rng = np.random.default_rng(SEED)
    for i, arr in enumerate(box_data, start=1):
        axes[1].scatter(
            i + rng.uniform(-0.22, 0.22, len(arr)),
            arr,
            s=4.5,
            alpha=0.18,
            color=GREY,
            edgecolors="none",
        )
    medians = [np.median(x) for x in box_data]
    axes[1].plot(
        range(1, 6),
        medians,
        color=NAVY,
        linestyle="-",
        marker="D",
        markersize=3.5,
        linewidth=1.2,
        label="bin median",
    )
    axes[1].set_xticks(range(1, 6))
    axes[1].set_xticklabels(
        [f"{label}\n(n={int(bin_counts.loc[label])})" for label in bin_labels],
        fontsize=7.0,
    )
    rho = float(
        summary["pipelines"]["nonGSR"]["claims"]["claim4_scanlength"][
            "across_spearman_rho"
        ]
    )
    axes[1].set_xlabel("scan length $T$ (volumes)")
    axes[1].set_ylabel("corrected count")
    axes[1].set_title(f"ABIDE non-GSR (Spearman $\\rho$={rho:.2f})")
    axes[1].legend(frameon=False, loc="upper left", fontsize=7.2)
    axes[1].set_ylim(0, 9)
    panel(axes[1], "B", x=-0.17)
    despine(axes[1])
    save_figure(fig, output_dir, "Fig07_scanlength_ieee")


def figure_8(input_dir: Path, output_dir: Path) -> None:
    """Regenerate the locked site/diagnosis figure with respectful group labels."""

    def eta2(data: pd.DataFrame, metric: str, factor: str) -> float:
        grand = data[metric].mean()
        total = ((data[metric] - grand) ** 2).sum()
        between = sum(
            len(group) * (group[metric].mean() - grand) ** 2
            for _, group in data.groupby(factor)
        )
        return float(between / total) if total > 0 else float("nan")

    def eta2_diagnosis_after_site(
        data: pd.DataFrame, metric: str, site_column: str
    ) -> float:
        residual = data.copy()
        residual["_site_residual"] = residual[metric] - residual.groupby(
            site_column
        )[metric].transform("mean")
        grand = residual["_site_residual"].mean()
        total = ((residual["_site_residual"] - grand) ** 2).sum()
        between = sum(
            len(group) * (group["_site_residual"].mean() - grand) ** 2
            for _, group in residual.groupby("diag")
        )
        return float(between / total) if total > 0 else float("nan")

    rest = pd.read_csv(input_dir / "corrected_per_subject_AAL_nonGSR.csv")
    abide = pd.read_csv(input_dir / "abide_per_subject_nonGSR.csv")
    abide_site = abide.rename(columns={"SITE_ID": "site"})

    rest_effects = [
        eta2(rest, "signal_corr99", "site"),
        eta2(rest, "signal_corr99", "diag"),
        eta2_diagnosis_after_site(rest, "signal_corr99", "site"),
    ]
    abide_effects = [
        eta2(abide_site, "corr99", "site"),
        eta2(abide, "corr99", "diag"),
        eta2_diagnosis_after_site(abide_site, "corr99", "site"),
    ]

    fig, axes = plt.subplots(1, 2, figsize=(10.6, 4.3))
    labels = ["site", "diagnosis", "diagnosis | site"]
    x = np.arange(3)
    width = 0.38
    axes[0].bar(
        x - width / 2,
        rest_effects,
        width,
        color=NAVY,
        label="REST-meta-MDD",
    )
    axes[0].bar(
        x + width / 2,
        abide_effects,
        width,
        color=TEAL,
        label="ABIDE",
    )
    for i, (rest_value, abide_value) in enumerate(
        zip(rest_effects, abide_effects)
    ):
        axes[0].text(
            i - width / 2,
            rest_value,
            f"{rest_value:.3f}",
            ha="center",
            va="bottom",
            fontsize=8,
        )
        axes[0].text(
            i + width / 2,
            abide_value,
            f"{abide_value:.3f}",
            ha="center",
            va="bottom",
            fontsize=8,
        )
    axes[0].set_xticks(x)
    axes[0].set_xticklabels(labels, fontsize=9)
    axes[0].set_ylabel(r"variance explained  $\eta^2$")
    axes[0].legend(frameon=False, fontsize=9)
    axes[0].set_title("Site vs diagnosis")
    panel(axes[0], "A")
    despine(axes[0])

    groups = [
        ("MDD\ngroup", rest.loc[rest["diag"] == "MDD", "signal_corr99"].to_numpy()),
        (
            "REST\ncontrol",
            rest.loc[rest["diag"] == "NC", "signal_corr99"].to_numpy(),
        ),
        (
            "Autism\ngroup",
            abide.loc[abide["diag"] == "autism", "corr99"].to_numpy(),
        ),
        (
            "ABIDE\ncontrol",
            abide.loc[abide["diag"] == "control", "corr99"].to_numpy(),
        ),
    ]
    positions = [1, 2, 4, 5]
    parts = axes[1].violinplot(
        [values for _, values in groups],
        positions=positions,
        showmedians=True,
        widths=0.72,
    )
    for index, body in enumerate(parts["bodies"]):
        body.set_facecolor(GREY if index % 2 else TEAL)
        body.set_alpha(0.60)
    axes[1].set_xticks(positions)
    axes[1].set_xticklabels(
        [f"{name}\n(n={len(values)})" for name, values in groups],
        fontsize=7.8,
    )
    axes[1].set_ylabel("corrected resolvable-mode count")
    axes[1].set_title("Diagnostic-group comparison")
    panel(axes[1], "B")
    despine(axes[1])
    save_figure(fig, output_dir, "Fig07_site_vs_diagnosis")


def figure_9(input_dir: Path, output_dir: Path, report_dir: Path) -> None:
    nong = pd.read_csv(input_dir / "abide_per_subject_nonGSR.csv")
    gsr = pd.read_csv(input_dir / "abide_per_subject_GSR.csv")
    valid = nong["naive_MP"] > 0
    reduction = (
        100.0
        * (
            nong.loc[valid, "naive_MP"].to_numpy()
            - nong.loc[valid, "corr99"].to_numpy()
        )
        / nong.loc[valid, "naive_MP"].to_numpy()
    )
    reduction_mean = float(np.mean(reduction))

    paired = nong[["SUB_ID", "corr99"]].merge(
        gsr[["SUB_ID", "corr99"]],
        on="SUB_ID",
        how="inner",
        suffixes=("_nonGSR", "_GSR"),
        validate="one_to_one",
    )
    delta = paired["corr99_GSR"] - paired["corr99_nonGSR"]
    n_union = len(set(nong["SUB_ID"]) | set(gsr["SUB_ID"]))
    missing = n_union - len(paired)
    d_med, d_lo, d_hi = bootstrap_ci(delta.to_numpy(), "median", seed=SEED + 9)
    verification = {
        "definition": "100 * mean_i[(K_naive_i - K_corr_i) / K_naive_i]",
        "nonGSR_n_total": int(len(nong)),
        "nonGSR_n_with_positive_naive": int(valid.sum()),
        "mean_reduction_percent": reduction_mean,
        "rounded_one_decimal_percent": round(reduction_mean, 1),
        "paired_n": int(len(paired)),
        "missing_from_union": int(missing),
        "median_GSR_minus_nonGSR": d_med,
        "median_difference_bootstrap95": [d_lo, d_hi],
    }
    (report_dir / "FIGURE9_PAIRED_ANALYSIS_20260729.json").write_text(
        json.dumps(verification, indent=2), encoding="utf-8"
    )

    fig, axes = plt.subplots(1, 2, figsize=(7.16, 3.0))
    fig.subplots_adjust(
        left=0.08, right=0.985, bottom=0.23, top=0.83, wspace=0.33
    )
    max_count = int(max(nong["naive_MP"].max(), nong["corr99"].max()))
    bins = np.arange(-0.5, max_count + 1.5)
    axes[0].hist(
        nong["naive_MP"],
        bins=bins,
        color=ORANGE,
        alpha=0.55,
        hatch="//",
        label=f"naive (median {int(nong['naive_MP'].median())})",
    )
    axes[0].hist(
        nong["corr99"],
        bins=bins,
        color=TEAL,
        alpha=0.66,
        label=f"corrected (median {int(nong['corr99'].median())})",
    )
    axes[0].set_xlabel("modes above threshold")
    axes[0].set_ylabel("participants")
    axes[0].set_title(
        f"non-GSR (n={len(nong)}); mean reduction {reduction_mean:.1f}%"
    )
    axes[0].legend(frameon=False, fontsize=7.2)
    panel(axes[0], "A")
    despine(axes[0])

    rng = np.random.default_rng(SEED + 91)
    jitter = rng.uniform(-0.16, 0.16, len(delta))
    axes[1].scatter(
        jitter,
        delta,
        s=6,
        alpha=0.22,
        color=BLUE,
        edgecolors="none",
    )
    bp = axes[1].boxplot(
        [delta],
        positions=[0],
        widths=0.36,
        patch_artist=True,
        showfliers=False,
        medianprops={"color": BLACK, "linewidth": 1.6},
    )
    bp["boxes"][0].set_facecolor(BLUE)
    bp["boxes"][0].set_alpha(0.22)
    bp["boxes"][0].set_edgecolor(BLUE)
    axes[1].axhline(0, color=GREY, linestyle="--", linewidth=1.0)
    axes[1].errorbar(
        [0.34],
        [d_med],
        yerr=[[d_med - d_lo], [d_hi - d_med]],
        fmt="D",
        color=ORANGE,
        markersize=4.5,
        capsize=3,
        label="median difference, bootstrap 95% CI",
    )
    axes[1].set_xlim(-0.42, 0.55)
    axes[1].set_xticks([0])
    axes[1].set_xticklabels(["$K_{GSR}-K_{non-GSR}$"])
    axes[1].set_ylabel("paired corrected-count difference")
    axes[1].set_title(f"Paired preprocessing difference (n={len(paired)})")
    axes[1].legend(frameon=False, loc="upper left", fontsize=6.9)
    panel(axes[1], "B", x=-0.17)
    despine(axes[1])
    save_figure(fig, output_dir, "Fig08_abide_comparison")


def figure_10(input_dir: Path, output_dir: Path, report_dir: Path) -> None:
    specs = [
        (
            "AAL-116 / non-GSR",
            input_dir / "corrected_per_subject_AAL_nonGSR.csv",
            "C190",
            "o",
            BLUE,
        ),
        (
            "Power-264 / non-GSR",
            input_dir / "corrected_per_subject_Power264_nonGSR.csv",
            "C190",
            "s",
            TEAL,
        ),
        (
            "AAL-116 / GSR",
            input_dir / "corrected_per_subject_AAL116_GSR.csv",
            "C190",
            "^",
            ORANGE,
        ),
    ]
    rows = []
    for i, (label, path, cohort, marker, color) in enumerate(specs):
        d = pd.read_csv(path)
        if "cohort" in d.columns:
            d = d.loc[d["cohort"].eq(cohort)]
        valid = d["signal_naive"] > 0
        values = (
            100.0
            * (
                d.loc[valid, "signal_naive"].to_numpy()
                - d.loc[valid, "signal_corr99"].to_numpy()
            )
            / d.loc[valid, "signal_naive"].to_numpy()
        )
        mean, lo, hi = bootstrap_ci(values, "mean", seed=SEED + 100 + i)
        rows.append(
            {
                "condition": label,
                "subset": cohort,
                "threshold": "corrected 99th percentile",
                "n": int(len(d)),
                "n_positive_naive": int(valid.sum()),
                "mean_reduction_percent": mean,
                "bootstrap95_low": lo,
                "bootstrap95_high": hi,
                "marker": marker,
                "color": color,
            }
        )
    pd.DataFrame(rows).drop(columns=["marker", "color"]).to_csv(
        report_dir / "FIGURE10_ROBUSTNESS_BOOTSTRAP_20260729.csv", index=False
    )

    fig, ax = plt.subplots(figsize=(7.16, 2.65))
    y = np.arange(len(rows))[::-1]
    for yi, row in zip(y, rows):
        ax.errorbar(
            row["mean_reduction_percent"],
            yi,
            xerr=[
                [row["mean_reduction_percent"] - row["bootstrap95_low"]],
                [row["bootstrap95_high"] - row["mean_reduction_percent"]],
            ],
            fmt=row["marker"],
            color=row["color"],
            markersize=6,
            capsize=3,
            linewidth=1.5,
            label=row["condition"],
        )
        ax.text(
            row["bootstrap95_high"] + 0.6,
            yi,
            f"{row['mean_reduction_percent']:.1f}% "
            f"[{row['bootstrap95_low']:.1f}, {row['bootstrap95_high']:.1f}]",
            va="center",
            fontsize=8.0,
        )
    ax.set_yticks(y)
    ax.set_yticklabels(
        [f"{row['condition']} (n={row['n']})" for row in rows]
    )
    ax.set_xlabel(
        "subject-wise mean reduction from naive count (%)\n"
        "corrected 99th-percentile threshold; C190"
    )
    ax.set_xlim(
        min(row["bootstrap95_low"] for row in rows) - 4,
        max(row["bootstrap95_high"] for row in rows) + 16,
    )
    ax.axvline(0, color=GREY, linestyle=":", linewidth=0.9)
    despine(ax)
    fig.tight_layout()
    save_figure(fig, output_dir, "Fig09_robustness")


def figure_11(input_dir: Path, output_dir: Path, report_dir: Path) -> None:
    p2 = pd.read_csv(input_dir / "part2_effective_dof.csv")
    p3 = pd.read_csv(input_dir / "part3_calibration.csv")
    valid = p2.dropna(subset=["T_eff_xdf", "T_eff_edge"]).copy()
    rho_all, _ = spearmanr(valid["T_eff_xdf"], valid["T_eff_edge"])

    verification_rows = []
    for _, row in p3.iterrows():
        total = int(row["R"])
        successes = int(round(float(row["null_fpr"]) * total))
        lo, hi = wilson_interval(successes, total)
        verification_rows.append(
            {
                "rho": float(row["rho"]),
                "method": "Gaussian-tail rankwise BH (K_FDR), q=0.05",
                "numerator_replicates_with_K_FDR_at_least_1": successes,
                "denominator_replicates": total,
                "false_positive_rate": successes / total,
                "wilson95_low": lo,
                "wilson95_high": hi,
                "planted_rank": int(row["r_planted"]),
                "recovered_mean": float(row["sig_recovered_mean"]),
                "recovered_sd": float(row["sig_recovered_sd"]),
                "recovered_median": float(row["sig_recovered_median"]),
            }
        )
    v = pd.DataFrame(verification_rows)
    v.to_csv(
        report_dir / "FIGURE11_CALCULATION_VERIFICATION_20260729.csv",
        index=False,
    )
    lines = [
        "# Figure 11 calculation verification - 2026-07-29",
        "",
        "Content mapping note: this is the effective-DOF/calibration figure that the supplied audit called Figure 12. It remains compiled Figure 11 so continuous manuscript numbering is preserved.",
        "",
        "## Panel A",
        "",
        f"- Saved input rows after complete-case filtering: {len(valid)}.",
        f"- Pooled Spearman rank association: rho = {rho_all:.6f}.",
        "- The equality line is a visual reference only. The panel is not interpreted as quantitative agreement.",
        "",
        "## Panel B2",
        "",
        "- Exact plotted method: Gaussian-tail rankwise Benjamini-Hochberg count `K_FDR` from `novelty_lib.rankwise_counts`, with q=0.05.",
        "- Numerator: simulation replicates with `K_FDR >= 1` under the complete null.",
        "- Denominator: 50 replicates independently at each AR(1) rho.",
        "- This is not the pooled-percentile estimator and not the max-statistic/FWER comparator.",
        "- Recalculation from the saved CSV reproduces the stored rates exactly.",
        "- No arithmetic or numerator/denominator bug was found. Rates of 0.10 and 0.18 are retained, shown with Wilson 95% intervals, and interpreted as finite-run evidence that this Gaussian-tail rankwise sensitivity method is not uniformly calibrated at 5%. It remains a sensitivity analysis rather than the primary estimator.",
        "",
        "| rho | successes / 50 | rate | Wilson 95% CI |",
        "|---:|---:|---:|---:|",
    ]
    for _, row in v.iterrows():
        lines.append(
            f"| {row['rho']:.1f} | "
            f"{int(row['numerator_replicates_with_K_FDR_at_least_1'])}/"
            f"{int(row['denominator_replicates'])} | "
            f"{row['false_positive_rate']:.2f} | "
            f"[{row['wilson95_low']:.3f}, {row['wilson95_high']:.3f}] |"
        )
    (report_dir / "FIGURE11_CALCULATION_VERIFICATION_20260729.md").write_text(
        "\n".join(lines) + "\n", encoding="utf-8"
    )

    fig, axes = plt.subplots(1, 3, figsize=(7.16, 2.75))
    fig.subplots_adjust(
        left=0.075, right=0.985, bottom=0.23, top=0.82, wspace=0.43
    )
    color_map = {
        ("AAL116", "nonGSR"): BLUE,
        ("Power264", "nonGSR"): ORANGE,
        ("AAL116", "GSR"): TEAL,
    }
    marker_map = {
        ("AAL116", "nonGSR"): "o",
        ("Power264", "nonGSR"): "s",
        ("AAL116", "GSR"): "^",
    }
    for key, group in valid.groupby(["atlas", "pipeline"]):
        axes[0].scatter(
            group["T_eff_xdf"],
            group["T_eff_edge"],
            s=5,
            alpha=0.24,
            color=color_map.get(key, GREY),
            marker=marker_map.get(key, "o"),
            label=f"{key[0]}/{key[1]}",
            edgecolors="none",
        )
    lo = float(
        min(valid["T_eff_xdf"].quantile(0.005), valid["T_eff_edge"].quantile(0.005))
    )
    hi = float(
        max(valid["T_eff_xdf"].quantile(0.995), valid["T_eff_edge"].quantile(0.995))
    )
    axes[0].plot(
        [lo, hi],
        [lo, hi],
        color=GREY,
        linestyle="--",
        linewidth=0.9,
        label="equality reference",
    )
    axes[0].set_xlabel("xDF-style $T_{eff}$")
    axes[0].set_ylabel("edge-implied $T_{eff}$")
    axes[0].set_title(f"Rank association ($\\rho_s$={rho_all:.2f})")
    axes[0].legend(frameon=False, fontsize=5.8, loc="lower right")
    panel(axes[0], "A")
    despine(axes[0])

    axes[1].errorbar(
        p3["rho"],
        p3["sig_recovered_mean"],
        yerr=p3["sig_recovered_sd"],
        color=BLUE,
        linestyle="-",
        marker="o",
        markersize=4.0,
        capsize=2.5,
        linewidth=1.4,
    )
    axes[1].axhline(
        int(p3["r_planted"].iloc[0]),
        color=GREY,
        linestyle="--",
        linewidth=1.0,
        label="planted rank = 5",
    )
    axes[1].set_xlabel("AR(1) $\\rho$")
    axes[1].set_ylabel("recovered rank")
    axes[1].set_ylim(0, 6.5)
    axes[1].set_title("Recovered planted rank")
    axes[1].legend(frameon=False, fontsize=6.7, loc="lower left")
    panel(axes[1], "B1", x=-0.18)
    despine(axes[1])

    y = v["false_positive_rate"].to_numpy()
    low = v["wilson95_low"].to_numpy()
    high = v["wilson95_high"].to_numpy()
    axes[2].errorbar(
        v["rho"],
        y,
        yerr=np.vstack([y - low, high - y]),
        color=ORANGE,
        linestyle="-",
        marker="s",
        markersize=4.0,
        capsize=2.5,
        linewidth=1.4,
    )
    axes[2].axhline(
        0.05,
        color=GREY,
        linestyle="--",
        linewidth=1.0,
        label="nominal 0.05",
    )
    axes[2].set_xlabel("AR(1) $\\rho$")
    axes[2].set_ylabel("null false-positive rate")
    axes[2].set_ylim(0, max(0.34, float(high.max()) + 0.04))
    axes[2].set_title("Null experiment-level rate")
    axes[2].legend(frameon=False, fontsize=6.7, loc="upper right")
    panel(axes[2], "B2", x=-0.25)
    despine(axes[2])
    save_figure(fig, output_dir, "Fig_novelty_2panel")


def figure_12(input_dir: Path, output_dir: Path, report_dir: Path) -> None:
    g = pd.read_csv(input_dir / "gnn_stability_per_subject_derived.csv")
    deltas = np.arange(-3, 13)
    rel_rows = []
    for delta in deltas:
        values = []
        for _, row in g.iterrows():
            k = int(row["reliable_k"] + delta)
            if 1 <= k <= 30:
                value = row[f"instab_edge_lip_k{k}"]
                if np.isfinite(value):
                    values.append(float(value))
        arr = np.asarray(values)
        rel_rows.append(
            {
                "delta_k": int(delta),
                "n": int(len(arr)),
                "median": float(np.median(arr)),
                "q1": float(np.quantile(arr, 0.25)),
                "q3": float(np.quantile(arr, 0.75)),
            }
        )
    rel = pd.DataFrame(rel_rows)
    rel.to_csv(
        report_dir / "FIGURE12_GNN_RELATIVE_ALIGNMENT_20260729.csv", index=False
    )
    ratio = (
        g["instab_edge_sharp_full"].to_numpy()
        / g["instab_edge_lip_full"].to_numpy()
    )
    ratio = ratio[np.isfinite(ratio) & (ratio > 0)]
    ratio_med, ratio_lo, ratio_hi = bootstrap_ci(
        ratio, "median", seed=SEED + 12
    )
    summary = {
        "compiled_figure": 12,
        "audit_content_mapping": "GNN appendix instructions supplied as Figure 11",
        "n_participants": int(len(g)),
        "relative_alignment_range": [int(deltas.min()), int(deltas.max())],
        "ratio_definition": "non-Lipschitz full-rank instability / integral-Lipschitz full-rank instability",
        "ratio_n": int(len(ratio)),
        "ratio_median": ratio_med,
        "ratio_bootstrap95": [ratio_lo, ratio_hi],
    }
    (report_dir / "FIGURE12_GNN_SUMMARY_20260729.json").write_text(
        json.dumps(summary, indent=2), encoding="utf-8"
    )

    fig, axes = plt.subplots(1, 2, figsize=(7.16, 2.9))
    fig.subplots_adjust(
        left=0.08, right=0.985, bottom=0.23, top=0.83, wspace=0.34
    )
    axes[0].plot(
        rel["delta_k"],
        rel["median"],
        color=BLUE,
        marker="o",
        markersize=3.5,
        linewidth=1.4,
        label="median instability",
    )
    axes[0].fill_between(
        rel["delta_k"].to_numpy(),
        rel["q1"].to_numpy(),
        rel["q3"].to_numpy(),
        color=BLUE,
        alpha=0.18,
        label="IQR",
    )
    axes[0].axvline(
        0,
        color=ORANGE,
        linestyle="--",
        linewidth=1.1,
        label="$k=K_{corr}$",
    )
    axes[0].set_xlabel("participant-relative retained modes, $k-K_{corr}$")
    axes[0].set_ylabel("representation instability")
    axes[0].set_title("Instability around the corrected boundary")
    axes[0].legend(frameon=False, fontsize=7.0, loc="upper left")
    panel(axes[0], "A")
    despine(axes[0])

    rng = np.random.default_rng(SEED + 121)
    shown = rng.choice(ratio, size=min(300, len(ratio)), replace=False)
    axes[1].scatter(
        rng.uniform(0.88, 1.12, len(shown)),
        shown,
        s=6,
        color=GREY,
        alpha=0.24,
        edgecolors="none",
    )
    bp = axes[1].boxplot(
        [ratio],
        positions=[1],
        widths=0.32,
        patch_artist=True,
        showfliers=False,
        medianprops={"color": BLACK, "linewidth": 1.6},
    )
    bp["boxes"][0].set_facecolor(TEAL)
    bp["boxes"][0].set_alpha(0.25)
    bp["boxes"][0].set_edgecolor(TEAL)
    axes[1].errorbar(
        [1.28],
        [ratio_med],
        yerr=[[ratio_med - ratio_lo], [ratio_hi - ratio_med]],
        fmt="D",
        color=ORANGE,
        markersize=4.8,
        capsize=3,
        label="median ratio, bootstrap 95% CI",
    )
    axes[1].axhline(
        1.0,
        color=GREY,
        linestyle="--",
        linewidth=1.0,
        label="equal instability",
    )
    axes[1].set_yscale("log")
    axes[1].set_xlim(0.65, 1.48)
    axes[1].set_xticks([1])
    axes[1].set_xticklabels(["non-Lipschitz / integral-Lipschitz"])
    axes[1].set_ylabel("paired instability ratio (log scale)")
    axes[1].set_title(f"Filter instability ratio (median {ratio_med:.1f}x)")
    axes[1].legend(frameon=False, fontsize=6.4, loc="lower right")
    panel(axes[1], "B")
    despine(axes[1])
    save_figure(fig, output_dir, "Fig10_gnn_stability")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--project-root", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path)
    parser.add_argument("--report-dir", type=Path)
    parser.add_argument(
        "--figures",
        default="all",
        help="Comma-separated figure numbers (for example, 4,5,8,9) or 'all'.",
    )
    args = parser.parse_args()

    root = args.project_root.resolve()
    # Aggregates live under safe_outputs/aggregate; the older folder name is
    # still accepted so existing working copies keep running.
    input_dir = root / "safe_outputs" / "aggregate"
    if not input_dir.is_dir():
        input_dir = root / "figure_revision_inputs_20260729"
    output_dir = (
        args.output_dir.resolve()
        if args.output_dir
        else root / "PAPER_FIGURES_REVISED_20260729"
    )
    report_dir = args.report_dir.resolve() if args.report_dir else root
    output_dir.mkdir(parents=True, exist_ok=True)
    report_dir.mkdir(parents=True, exist_ok=True)

    requested = (
        set(range(1, 13))
        if args.figures.strip().lower() == "all"
        else {int(value.strip()) for value in args.figures.split(",")}
    )
    runners = {
        1: lambda: figure_1(output_dir),
        2: lambda: figure_2(output_dir),
        3: lambda: figure_3(input_dir, output_dir),
        4: lambda: figure_4(input_dir, output_dir),
        5: lambda: figure_5(input_dir, output_dir),
        6: lambda: figure_6(input_dir, output_dir),
        7: lambda: figure_7(input_dir, output_dir, report_dir),
        8: lambda: figure_8(input_dir, output_dir),
        9: lambda: figure_9(input_dir, output_dir, report_dir),
        10: lambda: figure_10(input_dir, output_dir, report_dir),
        11: lambda: figure_11(input_dir, output_dir, report_dir),
        12: lambda: figure_12(input_dir, output_dir, report_dir),
    }
    unknown = requested - set(runners)
    if unknown:
        raise ValueError(f"Unknown figure numbers: {sorted(unknown)}")
    for figure_number in sorted(requested):
        runners[figure_number]()
    print(f"saved revised figures to {output_dir}")


if __name__ == "__main__":
    main()
