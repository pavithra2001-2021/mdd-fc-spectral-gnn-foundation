"""Rank-wise calibrated RMT estimator and the effective-DOF bridge, built on rmt_corrected."""
import os, sys, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rmt_corrected as RC
from scipy import stats

SEED = 20260629

# ---------------- rank-wise surrogate null ----------------
def surrogate_rank_matrix(ts, keep, B, seed):
    """(B x N_eff) matrix of surrogate eigenvalues sorted DESC within each surrogate."""
    rng = np.random.default_rng(seed)
    xk = ts[:, keep]
    out = np.empty((B, int(keep.sum())))
    for b in range(B):
        xs = RC.phase_randomize(xk, rng)
        z = (xs - xs.mean(0)) / xs.std(0, ddof=1)
        C = np.corrcoef(z, rowvar=False)
        out[b] = np.sort(np.linalg.eigvalsh(C))[::-1]
    return out

def observed_desc(ts):
    eigs, keep = RC.corr_eigvals(ts)
    return np.sort(eigs)[::-1], keep

def bh_reject(pvals, q=0.05):
    """Benjamini-Hochberg; return number rejected (step-up)."""
    p = np.asarray(pvals); m = len(p)
    order = np.argsort(p)
    thr = (np.arange(1, m + 1) / m) * q
    passed = p[order] <= thr
    return int(np.where(passed)[0].max() + 1) if passed.any() else 0

def rankwise_counts(obs, M, q=0.05, alpha=0.05):
    """obs: (N,) desc observed eigs. M: (B,N) surrogate desc eigs.
    Returns dict with K_FDR (z-parametric, primary), K_FDR_emp (empirical p),
    K_FWER (max-statistic), and per-mode p (z)."""
    B, N = M.shape
    mu = M.mean(0); sd = M.std(0, ddof=1); sd = np.where(sd < 1e-12, 1e-12, sd)
    z = (obs - mu) / sd
    p_z = stats.norm.sf(z)                                   # one-sided Gaussian-tail
    p_emp = (1.0 + (M >= obs[None, :]).sum(0)) / (B + 1.0)   # empirical (floored at 1/(B+1))
    tau = np.percentile(M[:, 0], 100 * (1 - alpha))          # max-statistic threshold
    return dict(K_FDR=bh_reject(p_z, q), K_FDR_emp=bh_reject(p_emp, q),
                K_FWER=int((obs > tau).sum()), tau_maxstat=float(tau),
                z_top=z[:min(8, N)].tolist(), p_z=p_z)

# ---------------- effective-DOF bridge ----------------
def qeff_from_edge(edge):
    """Solve (1+sqrt(q_eff))^2 = edge -> q_eff."""
    if edge is None or edge <= 1:
        return np.nan
    return float((np.sqrt(edge) - 1.0) ** 2)

def teff_from_edge(edge, n_eff):
    q = qeff_from_edge(edge)
    return float(n_eff / q) if (q and q > 0) else np.nan

def xdf_teff(ts, keep, max_lag=None):
    """xDF-style marginal effective sample size (Afyouni et al. 2019) from ROI autocorrelations:
    ESS_i = T / (1 + 2 sum_k (1-k/T) rho_{i,k}^2), Bartlett-tapered; return median across ROIs."""
    x = ts[:, keep].astype(float)
    T, N = x.shape
    if max_lag is None:
        max_lag = T - 1
    xc = x - x.mean(0)
    var = (xc ** 2).sum(0)
    var = np.where(var < 1e-12, 1e-12, var)
    # FFT-based autocovariance per column
    nfft = 1
    while nfft < 2 * T:
        nfft *= 2
    F = np.fft.rfft(xc, n=nfft, axis=0)
    acov = np.fft.irfft(np.abs(F) ** 2, n=nfft, axis=0)[:T]   # (T, N)
    rho = acov / acov[0]                                       # normalized ACF, lag 0..T-1
    lags = np.arange(1, max_lag + 1)
    taper = (1.0 - lags / T)[:, None]
    s = (taper * rho[1:max_lag + 1] ** 2).sum(0)               # sum_k (1-k/T) rho_k^2  per ROI
    ess = T / (1.0 + 2.0 * s)
    return float(np.median(ess)), ess
