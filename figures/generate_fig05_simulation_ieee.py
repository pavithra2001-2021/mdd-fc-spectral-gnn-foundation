"""Regenerate the ground-truth simulation figure (compiled Figure 5).

Reproduces the exact deterministic simulation used throughout the paper
(fixed seed = 20260629, identical cell definitions to sim_min.py /
sim_signal.py) and re-plots it with IEEE-style, color-blind-safe styling:
wider panel spacing, non-colliding bar labels, and the paper's house
palette (naive = muted red-orange, corrected = teal). Only layout and
color differ from the earlier version of this figure; no plotted value
changes.
"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

SEED = 20260629

# ---- house palette (matches the rest of the paper's figures) ----
C_NAIVE = "#D55E00"   # muted red-orange (Okabe-Ito vermillion)
C_CORR = "#2A9D8F"    # teal
C_TRUE = "#1F3A5F"    # navy (neutral ground-truth reference, not naive/corrected)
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


def phase_randomize(x, rng):
    T, N = x.shape
    Xf = np.fft.rfft(x, axis=0)
    amp = np.abs(Xf)
    ph = rng.uniform(0, 2 * np.pi, size=Xf.shape)
    ph[0] = 0
    if T % 2 == 0:
        ph[-1] = 0
    return np.fft.irfft(amp * np.exp(1j * ph), n=T, axis=0)


def corr_eig(x):
    s = x.std(0, ddof=1)
    keep = s > 1e-10
    z = (x[:, keep] - x[:, keep].mean(0)) / s[keep]
    return np.linalg.eigvalsh(np.corrcoef(z, rowvar=False))


def naive_edge(N, T):
    c = N / T
    return (1 + np.sqrt(c)) ** 2


def corr_edges(x, B, rng):
    pool = np.concatenate([corr_eig(phase_randomize(x, rng)) for _ in range(B)])
    return np.percentile(pool, 95), np.percentile(pool, 99), pool.max()


def ar1(T, N, rho, rng):
    e = rng.standard_normal((T, N))
    x = np.empty((T, N))
    x[0] = e[0]
    s = np.sqrt(1 - rho ** 2)
    for t in range(1, T):
        x[t] = rho * x[t - 1] + s * e[t]
    return x


def cell_noise(T, N, rho, R, B, seed):
    rng = np.random.default_rng(seed)
    e0 = naive_edge(N, T)
    KN, K99 = [], []
    for _ in range(R):
        x = ar1(T, N, rho, rng)
        eig = corr_eig(x)
        _, e99, _ = corr_edges(x, B, rng)
        KN.append((eig > e0).sum())
        K99.append((eig > e99).sum())
    return float(np.mean(KN)), float(np.mean(K99))


def cell_signal(T, N, rho, k, amp, R, B, seed):
    rng = np.random.default_rng(seed)
    e0 = naive_edge(N, T)
    KN, K99 = [], []
    for _ in range(R):
        x = ar1(T, N, rho, rng)
        F = ar1(T, k, rho, rng)
        V = rng.standard_normal((k, N))
        x = x + amp * (F @ V)
        eig = corr_eig(x)
        e99 = corr_edges(x, B, rng)[1]
        KN.append((eig > e0).sum())
        K99.append((eig > e99).sum())
    return round(float(np.mean(KN)), 2), round(float(np.mean(K99)), 2)


def cell_bsens(T, N, rho, B, R, seed):
    rng = np.random.default_rng(seed)
    e0 = naive_edge(N, T)
    KN, K99 = [], []
    for _ in range(R):
        x = ar1(T, N, rho, rng)
        eig = corr_eig(x)
        _, e99, _ = corr_edges(x, B, rng)
        KN.append((eig > e0).sum())
        K99.append((eig > e99).sum())
    return float(np.mean(KN)), float(np.mean(K99))


# ---- Panel A: specificity under autocorrelation (noise grid, T=190 N=116) ----
grid_ix = {0.0: 0, 0.4: 1, 0.6: 2, 0.8: 3}
rhos = [0.0, 0.4, 0.6, 0.8]
naive_a, corr_a = [], []
for i, rho in enumerate(rhos):
    n, c = cell_noise(190, 116, rho, R=12, B=40, seed=SEED + i)
    naive_a.append(n)
    corr_a.append(c)

# ---- Panel B: planted-rank recovery at amp=0.25, rho=0.6 (matches sim_signal.py) ----
ks = [3, 5]
naive_b, corr_b = [], []
for k in ks:
    n, c = cell_signal(190, 116, 0.6, k, 0.25, R=12, B=40, seed=SEED + k * 10 + int(0.25 * 100))
    naive_b.append(n)
    corr_b.append(c)

# ---- Panel C: stability across surrogate count B ----
Bvals = [20, 50, 100, 200]
naive_c, corr_c = [], []
for B2 in Bvals:
    n, c = cell_bsens(190, 116, 0.6, B2, R=12, seed=SEED + 99)
    naive_c.append(n)
    corr_c.append(c)

print("Panel A naive:", naive_a, "corrected:", corr_a)
print("Panel B naive:", naive_b, "corrected:", corr_b, "true:", ks)
print("Panel C naive:", naive_c, "corrected:", corr_c)

# ---------------- figure ----------------
fig, ax = plt.subplots(1, 3, figsize=(10.2, 3.4))
fig.subplots_adjust(wspace=0.42, top=0.82, bottom=0.20, left=0.07, right=0.98)

# Panel A
a0 = ax[0]
a0.axhline(0, color="#999999", lw=1, ls=":", zorder=1)
a0.plot(rhos, naive_a, "-o", color=C_NAIVE, label="naive MP", ms=6, lw=2, zorder=3)
a0.plot(rhos, corr_a, "-s", color=C_CORR, label="corrected (99th)", ms=6, lw=2, zorder=3)
a0.set_xlabel(r"AR(1) autocorrelation $\rho$")
a0.set_ylabel("false signal modes\n(pure noise; truth = 0)")
a0.set_title("A", fontsize=12, fontweight="bold", loc="left", pad=22)
a0.text(0.14, 1.10, "Specificity under autocorrelation", transform=a0.transAxes,
        fontsize=9.5, ha="left", va="bottom")
a0.legend(frameon=False, fontsize=8.5, loc="upper left")
a0.set_ylim(-1.3, 13.5)
a0.set_xlim(-0.05, 0.85)

# Panel B
a1 = ax[1]
x = np.arange(len(ks))
w = 0.26
bars_true = a1.bar(x - w, ks, w, color=C_TRUE, label="true rank")
bars_corr = a1.bar(x, corr_b, w, color=C_CORR, label="corrected")
bars_naive = a1.bar(x + w, naive_b, w, color=C_NAIVE, label="naive")
a1.set_xticks(x)
a1.set_xticklabels([f"k = {k}" for k in ks])
a1.set_ylabel("estimated signal modes")
a1.set_title("B", fontsize=12, fontweight="bold", loc="left", pad=22)
a1.text(0.10, 1.10, r"Recovery (planted signal, AR $\rho$=0.6)", transform=a1.transAxes,
        fontsize=9.5, ha="left", va="bottom")
ymax_b = max(max(ks), max(corr_b), max(naive_b))
a1.set_ylim(0, ymax_b * 1.75)
for bars, vals, fmt in ((bars_true, ks, "{:d}"), (bars_corr, corr_b, "{:.1f}"), (bars_naive, naive_b, "{:.1f}")):
    for rect, v in zip(bars, vals):
        a1.text(rect.get_x() + rect.get_width() / 2, rect.get_height() + ymax_b * 0.035,
                 fmt.format(v), ha="center", va="bottom", fontsize=8)
a1.legend(frameon=False, fontsize=8.5, loc="upper center", ncol=3,
          bbox_to_anchor=(0.5, 1.0), columnspacing=1.0, handletextpad=0.5)

# Panel C
a2 = ax[2]
a2.plot(Bvals, naive_c, "-o", color=C_NAIVE, label="naive", ms=6, lw=2)
a2.plot(Bvals, corr_c, "-s", color=C_CORR, label="corrected", ms=6, lw=2)
a2.set_xlabel("number of surrogates $B$")
a2.set_ylabel("signal modes (AR pure noise)")
a2.set_title("C", fontsize=12, fontweight="bold", loc="left", pad=22)
a2.text(0.14, 1.10, "Stability in $B$", transform=a2.transAxes,
        fontsize=9.5, ha="left", va="bottom")
a2.set_ylim(-1, 11)
a2.set_xlim(0, 215)
a2.legend(frameon=False, fontsize=8.5, loc="center left")

for a in ax:
    a.spines["top"].set_visible(False)
    a.spines["right"].set_visible(False)
    a.tick_params(labelsize=9)

fig.savefig("PAPER_FIGURES/Fig05_simulation_ieee.pdf")
fig.savefig("PAPER_FIGURES/Fig05_simulation_ieee.png", dpi=200)
print("saved PAPER_FIGURES/Fig05_simulation_ieee.pdf")
