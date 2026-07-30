"""Expanded simulation grid: R=100 replicates, B=100 surrogates, fixed seed 20260629.
Reports mean, SD, median, and IQR per cell."""
import numpy as np, json, time, os
SEED = 20260629; t0 = time.time()
OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "results_summary", "revision")
os.makedirs(OUT, exist_ok=True)

def pr(x, rng):
    T, N = x.shape; Xf = np.fft.rfft(x, axis=0); amp = np.abs(Xf); ph = rng.uniform(0, 2*np.pi, size=Xf.shape); ph[0] = 0
    if T % 2 == 0: ph[-1] = 0
    return np.fft.irfft(amp*np.exp(1j*ph), n=T, axis=0)
def ce(x):
    s = x.std(0, ddof=1); k = s > 1e-10; z = (x[:, k]-x[:, k].mean(0))/s[k]; return np.linalg.eigvalsh(np.corrcoef(z, rowvar=False))
def ne(N, T): c = N/T; return (1+np.sqrt(c))**2
def edges(x, B, rng):
    p = np.concatenate([ce(pr(x, rng)) for _ in range(B)]); return np.percentile(p, 95), np.percentile(p, 99), p.max()
def ar1(T, N, rho, rng):
    e = rng.standard_normal((T, N)); x = np.empty((T, N)); x[0] = e[0]; s = np.sqrt(1-rho**2)
    for t in range(1, T): x[t] = rho*x[t-1]+s*e[t]
    return x
def stat(a): a = np.asarray(a, float); return dict(mean=round(a.mean(), 2), sd=round(a.std(ddof=1), 2),
    median=float(np.median(a)), iqr=[float(np.percentile(a, 25)), float(np.percentile(a, 75))],
    ci95=[round(float(np.percentile(a, 2.5)), 2), round(float(np.percentile(a, 97.5)), 2)])
def cell(T, N, rho, k, amp, R, B, seed):
    rng = np.random.default_rng(seed); e0 = ne(N, T); KN = []; K99 = []
    for _ in range(R):
        x = ar1(T, N, rho, rng)
        if k > 0:
            F = ar1(T, k, rho, rng); V = rng.standard_normal((k, N)); V /= np.linalg.norm(V, axis=1, keepdims=True); x = x + amp*(F@V)
        eig = ce(x); e95, e99, em = edges(x, B, rng)
        KN.append(int((eig > e0).sum())); K99.append(int((eig > e99).sum()))
    return dict(T=T, N=N, rho=rho, k_true=k, B=B, R=R, naive=stat(KN), corr99=stat(K99),
                corr99_recover_exact=round(float((np.array(K99) == k).mean()), 2))

R = 100; B = 100; res = []
grid = [("noise", 190, 116, 0.0, 0, 0), ("noise", 190, 116, 0.4, 0, 0), ("noise", 190, 116, 0.6, 0, 0), ("noise", 190, 116, 0.8, 0, 0),
        ("noise", 190, 264, 0.6, 0, 0), ("noise", 230, 116, 0.6, 0, 0),
        ("signal", 190, 116, 0.6, 3, 0.35), ("signal", 190, 116, 0.6, 5, 0.35)]
for i, (blk, T, N, rho, k, amp) in enumerate(grid):
    r = cell(T, N, rho, k, amp, R, B, SEED+i); r["block"] = blk; res.append(r)
    print(f"{blk} T{T} N{N} rho{rho} k{k}: naive={r['naive']['mean']}+-{r['naive']['sd']} corr99={r['corr99']['mean']}+-{r['corr99']['sd']} exact={r['corr99_recover_exact']} [{(time.time()-t0)/60:.1f}m]", flush=True)
bs = []
for B2 in [20, 50, 100, 200]:
    r = cell(190, 116, 0.6, 0, 0, R, B2, SEED+99); bs.append({"B": B2, "corr99_mean": r["corr99"]["mean"], "corr99_sd": r["corr99"]["sd"]})
out = {"grid": res, "bsens": bs, "R": R, "B": B, "seed": SEED, "runtime_s": round(time.time()-t0, 1)}
json.dump(out, open(os.path.join(OUT, "sim_R100_results.json"), "w"), indent=1)
print("DONE", out["runtime_s"], "s", flush=True)
