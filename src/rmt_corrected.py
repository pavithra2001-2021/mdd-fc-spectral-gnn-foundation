"""Corrected (autocorrelation-aware) RMT noise line for REST-meta-MDD FC.

Primary null = per-ROI INDEPENDENT phase-randomization surrogate: preserves each ROI's
power spectrum (hence its temporal autocorrelation) but destroys cross-ROI correlation.
Corrected edge = upper percentile of pooled surrogate eigenvalues. Signal modes = real
eigenvalues exceeding the corrected edge. Reuses validated FC/eig code from rmt_fc.

Refs the surrogate operationalizes: correlated-sample MP (Burda et al. 2021;
Potters & Bouchaud 2005); per-edge effective-DOF correction (Afyouni et al. 2019, xDF).
"""
import os, glob, hashlib
import numpy as np
import scipy.io as sio
import rmt_fc as R

RESULTS_ROOT = os.environ.get("MDD_FC_RESULTS_ROOT", "")
PIPELINES = {"nonGSR": "ROISignals_FunImgARCWF", "GSR": "ROISignals_FunImgARglobalCWF"}
ATLASES = {"AAL116": (0, 116), "Power264": (1569, 1833)}   # verified column ranges
B_SURR = 100

# ----------------------------------------------------------------------------
def load_block(path, cols):
    a, b = cols
    return sio.loadmat(path)["ROISignals"][:, a:b].astype(float)

def list_files(pipeline, T_target, include_excluded=False):
    """List cohort files, excluding provider-identified duplicate sites by default."""
    d = os.path.join(RESULTS_ROOT, PIPELINES[pipeline])
    out = []
    for f in sorted(glob.glob(os.path.join(d, "ROISignals_S*.mat"))):
        if not include_excluded and R.is_excluded_file(f):
            continue
        info = {n: s for n, s, _ in sio.whosmat(f)}
        if info["ROISignals"][0] == T_target:
            out.append(f)
    return out

# ----------------------------------------------------------------------------
def phase_randomize(x, rng):
    """Independent per-column Fourier phase randomization.
    Preserves each column's amplitude spectrum (autocorrelation); destroys cross-column
    phase coherence (cross-correlation). x: T x N."""
    T, N = x.shape
    Xf = np.fft.rfft(x, axis=0)
    amp = np.abs(Xf)
    nf = Xf.shape[0]
    ph = rng.uniform(0, 2 * np.pi, size=(nf, N))
    ph[0] = 0.0                       # keep DC real
    if T % 2 == 0:
        ph[-1] = 0.0                  # keep Nyquist real
    xs = np.fft.irfft(amp * np.exp(1j * ph), n=T, axis=0)
    return xs

def corr_eigvals(x):
    keep = x.std(0, ddof=1) > 1e-10
    z = (x[:, keep] - x[:, keep].mean(0)) / x[:, keep].std(0, ddof=1)
    C = np.corrcoef(z, rowvar=False)
    return np.linalg.eigvalsh(C), keep

def surrogate_pool(ts, keep, B, seed):
    """Pooled eigenvalues of B independent phase-randomized surrogates (kept cols)."""
    rng = np.random.default_rng(seed)
    xk = ts[:, keep]
    pool = []
    for _ in range(B):
        xs = phase_randomize(xk, rng)
        z = (xs - xs.mean(0)) / xs.std(0, ddof=1)
        C = np.corrcoef(z, rowvar=False)
        pool.append(np.linalg.eigvalsh(C))
    return np.concatenate(pool)

# ----------------------------------------------------------------------------
def analyze_corrected(ts, subj="x", B=B_SURR, seed=None, zero_tol=1e-6):
    """Full corrected per-subject analysis on a (T x N) block."""
    T = ts.shape[0]
    eigs, _, _, keep = R.corr_and_eig(ts)
    n_eff = int(keep.sum())
    c = n_eff / T

    if seed is None:
        seed = R.seed_from(subj, "surr", R.MASTER_SEED)
    pool = surrogate_pool(ts, keep, B, seed)

    edge99 = float(np.percentile(pool, 99))
    edge95 = float(np.percentile(pool, 95))
    edgemax = float(pool.max())
    # naive MP upper edge (sigma2=1) for comparison (works for c<1 and c>1)
    lp_naive = R.mp_edges(1.0, c)[1]

    sig99 = int((eigs > edge99).sum())
    sig95 = int((eigs > edge95).sum())
    sigmax = int((eigs > edgemax).sum())
    sig_naive = int((eigs > lp_naive).sum())

    # KS of real bulk vs surrogate / vs naive MP, on the autocorrelation-relevant region
    # (eigs above the near-zero low-rank pile, below the corrected edge)
    rb = np.sort(eigs[(eigs > zero_tol) & (eigs <= edge99)])
    sb = np.sort(pool[(pool > zero_tol) & (pool <= edge99)])
    ks_surr = _ks_two(rb, sb)
    ks_naive = _ks_vs_mp(rb, 1.0, c)

    return dict(
        T=T, n_eff=n_eff, c=c,
        lambda_max=float(eigs[-1]), eig_sum=float(eigs.sum()),
        surr_edge99=edge99, surr_edge95=edge95, surr_edgemax=edgemax,
        lp_naive=lp_naive,
        signal_corr99=sig99, signal_corr95=sig95, signal_corrmax=sigmax,
        signal_naive=sig_naive,
        ks_bulk_surrogate=ks_surr, ks_bulk_naiveMP=ks_naive,
        surr_eig_mean=float(pool.mean()), surr_eig_p50=float(np.percentile(pool, 50)),
    ), eigs

def _ks_two(a, b):
    if len(a) < 5 or len(b) < 5:
        return np.nan
    grid = np.sort(np.concatenate([a, b]))
    Fa = np.searchsorted(a, grid, side="right") / len(a)
    Fb = np.searchsorted(b, grid, side="right") / len(b)
    return float(np.max(np.abs(Fa - Fb)))

def _ks_vs_mp(a, sigma2, c):
    if len(a) < 5:
        return np.nan
    a = np.sort(a)
    ecdf = np.arange(1, len(a) + 1) / len(a)
    return float(np.max(np.abs(ecdf - R.mp_cdf(a, sigma2, c))))

# ----------------------------------------------------------------------------
# Historical/internal development helper for a directional large-draw AR(1)
# comparison. This helper is not a final manuscript comparator, is not called by
# the public reproduction workflow, and produced no reported numerical result.
# ----------------------------------------------------------------------------
def ar1_series(T, N, rho, rng):
    e = rng.standard_normal((T, N))
    x = np.empty((T, N))
    x[0] = e[0]
    s = np.sqrt(1 - rho ** 2)
    for t in range(1, T):
        x[t] = rho * x[t - 1] + s * e[t]
    return x

def analytic_corrected_edge(c, rho, pct=99, Nbig=1200, reps=3, seed=0):
    """Legacy internal AR(1) edge approximation; not a reported evaluation."""
    rng = np.random.default_rng(seed)
    Tbig = int(round(Nbig / c))
    vals = []
    for _ in range(reps):
        x = ar1_series(Tbig, Nbig, rho, rng)
        w, _ = corr_eigvals(x)
        vals.append(np.percentile(w, pct))
        vmax = w.max()
    return float(np.mean(vals))
