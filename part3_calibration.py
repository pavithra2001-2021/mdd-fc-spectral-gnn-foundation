"""Part 3: calibration of the rank-wise estimator across AR(1) rho.
Null (pure AR(1) noise): false-positive rate must stay near nominal.
Signal (r planted latent modes + AR(1) noise): estimator must recover r."""
import os, sys, json, time
import numpy as np
sys.path.insert(0, r"D:\Ph.D\June Paper\code_release")
import novelty_lib as NL

RUN = r"D:\Ph.D\June Paper\RMT_NOVELTY_2026-07-07"
T, N, B, R = 190, 116, 200, 50
RHOS = [0.0, 0.2, 0.4, 0.6, 0.8]
R_PLANT = 5
SEED = NL.SEED

def ar1(T, N, rho, rng):
    e = rng.standard_normal((T, N)); x = np.empty((T, N)); x[0] = e[0]
    s = np.sqrt(1 - rho ** 2)
    for t in range(1, T):
        x[t] = rho * x[t - 1] + s * e[t]
    return x

def planted(T, N, rho, r, rng, snr=2.2):
    """r shared latent AR(1) factors + AR(1) noise."""
    noise = ar1(T, N, rho, rng)
    L = ar1(T, r, rho, rng)                       # latent factors (same autocorr)
    W = rng.standard_normal((r, N)) * (rng.random((r, N)) < 0.5)   # sparse loadings
    sig = L @ W
    sig *= snr * np.sqrt(noise.var() / max(sig.var(), 1e-12))
    return noise + sig

def kfdr_of(x, seed):
    obs = np.sort(np.linalg.eigvalsh(np.corrcoef(((x - x.mean(0)) / x.std(0, ddof=1)), rowvar=False)))[::-1]
    keep = np.ones(x.shape[1], bool)
    M = NL.surrogate_rank_matrix(x, keep, B, seed)
    return NL.rankwise_counts(obs, M)

def main():
    t0 = time.time(); rows = []
    rng = np.random.default_rng(SEED)
    for rho in RHOS:
        null_k, sig_k = [], []
        for rep in range(R):
            xn = ar1(T, N, rho, rng)
            null_k.append(kfdr_of(xn, seed=SEED + rep)["K_FDR"])
            xs = planted(T, N, rho, R_PLANT, rng)
            sig_k.append(kfdr_of(xs, seed=SEED + 10000 + rep)["K_FDR"])
        null_k = np.array(null_k); sig_k = np.array(sig_k)
        rows.append(dict(rho=rho, R=R, r_planted=R_PLANT,
                         null_fpr=float((null_k >= 1).mean()),          # fraction with >=1 false positive
                         null_mean_K=float(null_k.mean()), null_max_K=int(null_k.max()),
                         sig_recovered_median=float(np.median(sig_k)),
                         sig_recovered_mean=float(sig_k.mean()), sig_recovered_sd=float(sig_k.std())))
        print(f"rho={rho}: null_FPR={rows[-1]['null_fpr']:.2f} null_meanK={rows[-1]['null_mean_K']:.2f} "
              f"sig_recovered={rows[-1]['sig_recovered_median']:.1f} (planted {R_PLANT})  [{(time.time()-t0)/60:.1f} min]", flush=True)
    import pandas as pd
    pd.DataFrame(rows).to_csv(os.path.join(RUN, "01_results", "part3_calibration.csv"), index=False)
    json.dump(rows, open(os.path.join(RUN, "01_results", "part3_calibration.json"), "w"), indent=2)
    print("Part 3 done.", flush=True)

if __name__ == "__main__":
    main()
