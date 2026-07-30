"""Regenerate Fig05_simulation_ieee with R=100 replicates and mean+-SD error bars.
Same panels/palette as generate_fig05_simulation_ieee.py; numbers verified against sim_R100 / sim_signal_R100."""
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
SEED = 20260629; R = 100; B = 100
C_NAIVE = "#D55E00"; C_CORR = "#2A9D8F"; C_TRUE = "#1F3A5F"; C_AXIS = "#222222"
plt.rcParams.update({"font.size": 10, "axes.edgecolor": C_AXIS, "text.color": C_AXIS,
                     "axes.labelcolor": C_AXIS, "xtick.color": C_AXIS, "ytick.color": C_AXIS,
                     "font.family": "DejaVu Sans", "pdf.fonttype": 42, "savefig.bbox": "tight"})

def pr(x, rng):
    T, N = x.shape; Xf = np.fft.rfft(x, axis=0); amp = np.abs(Xf); ph = rng.uniform(0, 2*np.pi, size=Xf.shape); ph[0] = 0
    if T % 2 == 0: ph[-1] = 0
    return np.fft.irfft(amp*np.exp(1j*ph), n=T, axis=0)
def ce(x):
    s = x.std(0, ddof=1); k = s > 1e-10; z = (x[:, k]-x[:, k].mean(0))/s[k]; return np.linalg.eigvalsh(np.corrcoef(z, rowvar=False))
def ne(N, T): c = N/T; return (1+np.sqrt(c))**2
def e99f(x, rng): return np.percentile(np.concatenate([ce(pr(x, rng)) for _ in range(B)]), 99)
def ar1(T, N, rho, rng):
    e = rng.standard_normal((T, N)); x = np.empty((T, N)); x[0] = e[0]; s = np.sqrt(1-rho**2)
    for t in range(1, T): x[t] = rho*x[t-1]+s*e[t]
    return x
def cn(T, N, rho, k, amp, seed):
    rng = np.random.default_rng(seed); e0 = ne(N, T); KN = []; K9 = []
    for _ in range(R):
        x = ar1(T, N, rho, rng)
        if k > 0:
            F = ar1(T, k, rho, rng); V = rng.standard_normal((k, N)); x = x + amp*(F@V)
        eig = ce(x); e9 = e99f(x, rng); KN.append(int((eig > e0).sum())); K9.append(int((eig > e9).sum()))
    return np.array(KN), np.array(K9)

rhos = [0.0, 0.4, 0.6, 0.8]
A = [cn(190, 116, r, 0, 0, SEED+i) for i, r in enumerate(rhos)]
na, nas = [a[0].mean() for a in A], [a[0].std(ddof=1) for a in A]
ca, cas = [a[1].mean() for a in A], [a[1].std(ddof=1) for a in A]
ks = [3, 5]
Bc = [cn(190, 116, 0.6, k, 0.25, SEED+k*10+25) for k in ks]
nb, nbs = [b[0].mean() for b in Bc], [b[0].std(ddof=1) for b in Bc]
cb, cbs = [b[1].mean() for b in Bc], [b[1].std(ddof=1) for b in Bc]
Bvals = [20, 50, 100, 200]
Cc = []
for B2 in Bvals:
    Bsave = B; globals()['B'] = B2; Cc.append(cn(190, 116, 0.6, 0, 0, SEED+99)); globals()['B'] = Bsave
nc, ncs = [c[0].mean() for c in Cc], [c[0].std(ddof=1) for c in Cc]
cc, ccs = [c[1].mean() for c in Cc], [c[1].std(ddof=1) for c in Cc]

fig, ax = plt.subplots(1, 3, figsize=(10.2, 3.4)); fig.subplots_adjust(wspace=0.42, top=0.82, bottom=0.20, left=0.07, right=0.98)
a0 = ax[0]; a0.axhline(0, color="#999999", lw=1, ls=":", zorder=1)
a0.errorbar(rhos, na, yerr=nas, fmt="-o", color=C_NAIVE, label="naive MP", ms=6, lw=2, capsize=3, zorder=3)
a0.errorbar(rhos, ca, yerr=cas, fmt="-s", color=C_CORR, label="corrected (99th)", ms=6, lw=2, capsize=3, zorder=3)
a0.set_xlabel(r"AR(1) autocorrelation $\rho$"); a0.set_ylabel("false signal modes\n(pure noise; truth = 0)")
a0.set_title("A", fontsize=12, fontweight="bold", loc="left", pad=22)
a0.text(0.14, 1.10, "Specificity under autocorrelation", transform=a0.transAxes, fontsize=9.5, ha="left", va="bottom")
a0.legend(frameon=False, fontsize=8.5, loc="upper left"); a0.set_ylim(-1.3, 13.5); a0.set_xlim(-0.05, 0.85)
a1 = ax[1]; x = np.arange(len(ks)); w = 0.26
a1.bar(x-w, ks, w, color=C_TRUE, label="true rank")
a1.bar(x, cb, w, yerr=cbs, color=C_CORR, label="corrected", capsize=3, error_kw=dict(lw=1))
a1.bar(x+w, nb, w, yerr=nbs, color=C_NAIVE, label="naive", capsize=3, error_kw=dict(lw=1))
a1.set_xticks(x); a1.set_xticklabels([f"k = {k}" for k in ks]); a1.set_ylabel("estimated signal modes")
a1.set_title("B", fontsize=12, fontweight="bold", loc="left", pad=22)
a1.text(0.10, 1.10, r"Recovery (planted signal, AR $\rho$=0.6)", transform=a1.transAxes, fontsize=9.5, ha="left", va="bottom")
ymax = max(max(ks), max(cb), max(nb)); a1.set_ylim(0, ymax*1.75)
a1.legend(frameon=False, fontsize=8.5, loc="upper center", ncol=3, bbox_to_anchor=(0.5, 1.0), columnspacing=1.0, handletextpad=0.5)
a2 = ax[2]
a2.errorbar(Bvals, nc, yerr=ncs, fmt="-o", color=C_NAIVE, label="naive", ms=6, lw=2, capsize=3)
a2.errorbar(Bvals, cc, yerr=ccs, fmt="-s", color=C_CORR, label="corrected", ms=6, lw=2, capsize=3)
a2.set_xlabel("number of surrogates $B$"); a2.set_ylabel("signal modes (AR pure noise)")
a2.set_title("C", fontsize=12, fontweight="bold", loc="left", pad=22)
a2.text(0.14, 1.10, "Stability in $B$", transform=a2.transAxes, fontsize=9.5, ha="left", va="bottom")
a2.set_ylim(-1, 11); a2.set_xlim(0, 215); a2.legend(frameon=False, fontsize=8.5, loc="center left")
for a in ax:
    a.spines["top"].set_visible(False); a.spines["right"].set_visible(False); a.tick_params(labelsize=9)
import os
for base in [os.environ.get("MDD_FC_FIG_OUT", "figures"),
             os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "PAPER_FIGURES")]:
    os.makedirs(base, exist_ok=True); fig.savefig(os.path.join(base, "Fig05_simulation_ieee.pdf"))
print("A naive:", [round(v, 2) for v in na], "corr:", [round(v, 2) for v in ca])
print("B k=3,5 corr:", [round(v, 2) for v in cb], "+-", [round(v, 2) for v in cbs])
print("saved Fig05_simulation_ieee.pdf (R=100, error bars)")
