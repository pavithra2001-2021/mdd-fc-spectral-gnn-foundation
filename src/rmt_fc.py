"""
RMT analysis of REST-meta-MDD AAL-116 functional connectivity.
Descriptive, accuracy-independent. Marchenko-Pastur separation of signal vs noise,
within-subject scan-length law, AR(1)-corrected MP, RMT-stability link.

"""
import os, re, glob, json, time, hashlib, platform
import numpy as np
import pandas as pd
import scipy.io as sio
from scipy import stats

N_ROI = 116
DATA_DIR = os.environ.get(
    "MDD_FC_DATA_DIR",
    os.path.join(os.environ.get("MDD_FC_RESULTS_ROOT", ""), "ROISignals_FunImgARCWF"),
)
MASTER_SEED = 20260629

# cohorts are defined by exact scan length T
COHORTS = {"C190": 190, "C230": 230}
EXCLUDED_SITES = {"S4"}

# ----------------------------------------------------------------------------
# I/O and FC construction
# ----------------------------------------------------------------------------
def parse_id(fname):
    m = re.match(r"ROISignals_S(\d+)-(\d+)-(\d+)", os.path.basename(fname))
    site, grp, sid = m.group(1), m.group(2), m.group(3)
    diag = {"1": "MDD", "2": "NC"}.get(grp, grp)
    return {"site": "S" + site, "group": grp, "diag": diag,
            "subj": f"S{site}-{grp}-{sid}"}

def is_excluded_file(path):
    """Return True for provider-identified duplicate sites excluded a priori."""
    return parse_id(path)["site"] in EXCLUDED_SITES

def load_roi(path, n=N_ROI):
    return sio.loadmat(path)["ROISignals"][:, :n].astype(float)

def corr_and_eig(ts):
    """ts: T x n. Drop zero-variance ROIs. Return eigs(asc), eigenvectors, C, keep, n_eff."""
    sd = ts.std(0, ddof=1)
    keep = sd > 1e-10
    x = ts[:, keep]
    z = (x - x.mean(0)) / x.std(0, ddof=1)
    C = np.corrcoef(z, rowvar=False)
    w, v = np.linalg.eigh(C)        # ascending, C symmetric real
    return w, v, C, keep

# ----------------------------------------------------------------------------
# Marchenko-Pastur
# ----------------------------------------------------------------------------
def mp_edges(sigma2, c):
    s = np.sqrt(c)
    return sigma2 * (1 - s) ** 2, sigma2 * (1 + s) ** 2

def mp_pdf(x, sigma2, c):
    x = np.asarray(x, float)
    lm, lp = mp_edges(sigma2, c)
    out = np.zeros_like(x)
    m = (x > lm) & (x < lp)
    xx = x[m]
    out[m] = np.sqrt((lp - xx) * (xx - lm)) / (2 * np.pi * sigma2 * c * xx)
    return out

def _mp_grid(sigma2, c, ngrid=4000):
    """Numeric CDF of MP law. Handles c>1 (atom of mass 1-1/c at zero).
    Returns (grid, cdf) where cdf already includes the zero atom for c>1."""
    lm, lp = mp_edges(sigma2, c)
    g = np.linspace(lm, lp, ngrid)
    pdf = mp_pdf(g, sigma2, c)
    cont = np.concatenate([[0.0], np.cumsum((pdf[1:] + pdf[:-1]) / 2 * np.diff(g))])
    atom = max(0.0, 1.0 - cont[-1])      # ~0 for c<=1, ~1-1/c for c>1
    cdf = atom + cont
    cdf = np.clip(cdf, 0.0, 1.0)
    # prepend the atom region [0, lm)
    g = np.concatenate([[0.0], g])
    cdf = np.concatenate([[atom], cdf])
    return g, cdf, atom

def mp_cdf(xs, sigma2, c, ngrid=4000):
    g, cdf, atom = _mp_grid(sigma2, c, ngrid)
    xs = np.asarray(xs, float)
    out = np.interp(xs, g, cdf, left=0.0, right=1.0)
    out[xs < 0] = 0.0
    return out

def mp_median(sigma2, c):
    g, cdf, atom = _mp_grid(sigma2, c)
    if atom >= 0.5:
        return 0.0
    return float(np.interp(0.5, cdf, g))

# --- sigma^2 estimators -----------------------------------------------------
def sigma2_iterative(eigs, c, tol=1e-9, maxit=500, floor=1e-3):
    """(P) Iterative bulk fit: remove eigs above lambda+, set sigma2=mean(bulk), iterate.
    Returns (sigma2, converged). converged=False if it collapses toward 0 (no nontrivial
    fixed point) or fails to settle -- this happens when the empirical bulk is non-MP."""
    sigma2 = 1.0
    converged = False
    for _ in range(maxit):
        _, lp = mp_edges(sigma2, c)
        bulk = eigs[eigs <= lp]
        if bulk.size == 0:
            break
        new = float(bulk.mean())
        if abs(new - sigma2) < tol:
            sigma2 = new
            converged = True
            break
        sigma2 = new
    if sigma2 < floor:               # collapsed to ~0 -> degenerate, not a real fit
        converged = False
    return sigma2, converged

def sigma2_unit():
    """S1: pure-correlation-noise assumption (sigma2=1, the natural correlation-matrix norm)."""
    return 1.0

def sigma2_median_matched(eigs, c):
    """S2: match empirical bulk median to MP median, using a FIXED sigma2=1 provisional
    edge to define the bulk (robust; avoids the iterative collapse)."""
    _, lp = mp_edges(1.0, c)
    bulk = eigs[eigs <= lp]
    if bulk.size == 0:
        return np.nan
    emp_med = float(np.median(bulk))
    std_med = mp_median(1.0, c)     # MP median at sigma2=1
    if std_med <= 0:
        return np.nan
    return emp_med / std_med

# --- AR(1) effective length -------------------------------------------------
def ar1_rho(ts, keep):
    x = ts[:, keep]
    x = x - x.mean(0)
    num = (x[1:] * x[:-1]).sum(0)
    den = (x * x).sum(0)
    den[den <= 0] = np.nan
    rhos = num / den
    return float(np.nanmedian(rhos)), rhos

def t_eff(T, rho):
    rho = min(max(rho, 0.0), 0.999)
    return T * (1.0 - rho) / (1.0 + rho)

# --- goodness of fit --------------------------------------------------------
def bulk_ks(eigs, sigma2, c):
    """KS distance between empirical bulk CDF and MP CDF (bulk = eigs <= lambda+)."""
    _, lp = mp_edges(sigma2, c)
    bulk = np.sort(eigs[eigs <= lp])
    n = bulk.size
    if n < 5:
        return np.nan, n
    ecdf = (np.arange(1, n + 1)) / n
    mcdf = mp_cdf(bulk, sigma2, c)
    ks = float(np.max(np.abs(ecdf - mcdf)))
    return ks, n

# ----------------------------------------------------------------------------
# Per-subject analysis
# ----------------------------------------------------------------------------
def analyze_subject(ts, near_zero_tol=1e-6):
    """Full per-subject MP analysis on a (T x N_ROI) time series block.

    Operative noise model is sigma2=1 (S1), the natural correlation-matrix
    normalization and the standard FC denoising threshold; it is stable.
    The iterative estimator (P) is reported with a convergence flag because it
    collapses on the (non-MP) empirical bulk -- itself a structured-deviation signal.
    """
    T = ts.shape[0]
    eigs, vecs, C, keep = corr_and_eig(ts)
    n_eff = int(keep.sum())
    c = n_eff / T

    # effective rank / near-zero pile (signature of low effective dof)
    eff_rank = int((eigs > near_zero_tol).sum())
    frac_near_zero = float((eigs <= near_zero_tol).mean())
    c_rank = n_eff / eff_rank if eff_rank > 0 else np.inf

    # sigma^2 estimators (naive c = N/T)
    s2_iter, iter_conv = sigma2_iterative(eigs, c)
    s2_unit = sigma2_unit()
    s2_med = sigma2_median_matched(eigs, c)

    # AR(1) effective-length correction
    rho, _ = ar1_rho(ts, keep)
    Te = t_eff(T, rho)
    c_eff = n_eff / Te
    s2_iter_eff, iter_conv_eff = sigma2_iterative(eigs, c_eff)

    # --- edges + signal counts ---
    # PRIMARY operative: sigma2=1 at naive c
    _, lp_unit = mp_edges(s2_unit, c)
    sig_unit = int((eigs > lp_unit).sum())
    # iterative-naive (may be degenerate)
    _, lp_iter = mp_edges(s2_iter, c)
    sig_iter = int((eigs > lp_iter).sum())
    # AR(1)-corrected (sigma2 from iterative under c_eff, which converges)
    _, lp_corr = mp_edges(s2_iter_eff, c_eff)
    sig_corr = int((eigs > lp_corr).sum())

    # goodness of fit of empirical bulk: naive (sigma2=1, c) vs corrected (s2_iter_eff, c_eff)
    ks_naive, _ = bulk_ks(eigs, s2_unit, c)
    ks_corr, _ = bulk_ks(eigs, s2_iter_eff, c_eff)
    better = "corrected" if (np.isfinite(ks_corr) and
                             (not np.isfinite(ks_naive) or ks_corr < ks_naive)) else "naive"
    if better == "corrected":
        sig_best, lp_best = sig_corr, lp_corr
    else:
        sig_best, lp_best = sig_unit, lp_unit

    return dict(
        T=T, n_eff=n_eff, c=c, c_eff=c_eff, c_rank=c_rank, rho=rho, T_eff=Te,
        eff_rank=eff_rank, frac_near_zero=frac_near_zero,
        sigma2_iter=s2_iter, iter_converged=iter_conv,
        sigma2_unit=s2_unit, sigma2_med=s2_med,
        sigma2_iter_eff=s2_iter_eff, iter_eff_converged=iter_conv_eff,
        lambda_plus_unit=lp_unit, lambda_plus_iter=lp_iter,
        lambda_plus_corr=lp_corr, lambda_plus_best=lp_best,
        signal_unit=sig_unit, signal_iter=sig_iter,
        signal_corr=sig_corr, signal_best=sig_best,
        ks_naive=ks_naive, ks_corr=ks_corr, better_fit=better,
        lambda_max=float(eigs[-1]), lambda_min=float(eigs[0]),
        eig_sum=float(eigs.sum()),
    ), eigs

# ----------------------------------------------------------------------------
# cohort file listing
# ----------------------------------------------------------------------------
# ----------------------------------------------------------------------------
# Stage 2: eigenvalue spacing / unfolding
# ----------------------------------------------------------------------------
def unfold_spacings(eigs, lp, zero_tol=1e-6, method="poly", deg=6):
    """Unfold BULK eigenvalues (exclude near-zero pile and signal outliers > lp),
    return normalized nearest-neighbour spacings (mean 1)."""
    b = np.sort(eigs[(eigs > zero_tol) & (eigs <= lp)])
    n = b.size
    if n < 8:
        return np.array([])
    count = np.arange(1, n + 1, dtype=float)          # empirical staircase
    if method == "poly":
        coef = np.polyfit(b, count, deg)
        unf = np.polyval(coef, b)
    elif method == "kde":
        from scipy.stats import gaussian_kde
        kde = gaussian_kde(b)
        grid = np.linspace(b[0], b[-1], 2000)
        dens = kde(grid)
        cdf = np.concatenate([[0.0], np.cumsum((dens[1:] + dens[:-1]) / 2 * np.diff(grid))])
        cdf /= cdf[-1]
        unf = n * np.interp(b, grid, cdf)
    else:
        raise ValueError(method)
    s = np.diff(unf)
    s = s[s > 0]
    if s.size == 0:
        return s
    return s / s.mean()

def wigner_goe_cdf(s):
    return 1.0 - np.exp(-np.pi * s ** 2 / 4.0)

def poisson_cdf(s):
    return 1.0 - np.exp(-s)

def ks_to(s, cdf_fun):
    s = np.sort(s)
    n = s.size
    if n < 5:
        return np.nan
    ecdf = np.arange(1, n + 1) / n
    return float(np.max(np.abs(ecdf - cdf_fun(s))))

# ----------------------------------------------------------------------------
# Stage 2: block-bootstrap eigenvector stability
# ----------------------------------------------------------------------------
def circular_block_idx(T, block, rng):
    idx = []
    while len(idx) < T:
        start = int(rng.integers(0, T))
        idx.extend(((start + np.arange(block)) % T).tolist())
    return np.array(idx[:T])

def subspace_overlap(U, V):
    """mean squared canonical correlation between subspaces spanned by columns of U,V
    (orthonormal). 1 = identical subspace, 0 = orthogonal."""
    M = U.T @ V
    sv = np.linalg.svd(M, compute_uv=False)
    sv = np.clip(sv, 0, 1)
    return float(np.mean(sv ** 2))

def bootstrap_eigvec_stability(ts, k_signal, block=20, B=20, seed=0):
    """Compare drift of SIGNAL subspace (top-k) vs a matched BULK subspace
    (next-k below it) under circular block bootstrap. Returns dict of overlaps."""
    eigs0, vecs0, _, keep = corr_and_eig(ts)
    order = np.argsort(eigs0)[::-1]            # descending
    vecs0 = vecs0[:, order]
    n = vecs0.shape[1]
    k = max(1, min(k_signal, n // 3))
    sig_idx = np.arange(0, k)                  # top-k signal
    bulk_idx = np.arange(k, 2 * k)             # next-k bulk (matched size)
    U_sig0 = vecs0[:, sig_idx]
    U_bulk0 = vecs0[:, bulk_idx]
    rng = np.random.default_rng(seed)
    ov_sig, ov_bulk = [], []
    Tn = ts.shape[0]
    for _ in range(B):
        idx = circular_block_idx(Tn, block, rng)
        e, v, _, _ = corr_and_eig(ts[idx])
        o = np.argsort(e)[::-1]
        v = v[:, o]
        ov_sig.append(subspace_overlap(U_sig0, v[:, sig_idx]))
        ov_bulk.append(subspace_overlap(U_bulk0, v[:, bulk_idx]))
    return dict(k=k, overlap_signal=float(np.mean(ov_sig)),
                overlap_bulk=float(np.mean(ov_bulk)),
                drift_signal=float(1 - np.mean(ov_sig)),
                drift_bulk=float(1 - np.mean(ov_bulk)))

def list_cohort_files(T_target):
    files = sorted(glob.glob(os.path.join(DATA_DIR, "ROISignals_S*.mat")))
    out = []
    for f in files:
        if is_excluded_file(f):
            continue
        info = {n: s for n, s, _ in sio.whosmat(f)}
        if info["ROISignals"][0] == T_target:
            out.append(f)
    return out

def seed_from(*parts):
    h = hashlib.sha256("_".join(str(p) for p in parts).encode()).hexdigest()
    return int(h[:8], 16)

if __name__ == "__main__":
    print("module ok", platform.python_version())
