"""Untrained spectral-GNN representation-stability on real FC graphs.

Graph shift operator: symmetric normalized Laplacian of A=|Pearson FC| (zero diagonal, nonneg
No density threshold here, so the leading Laplacian modes correspond to the correlation-matrix signal
modes counted by RMT (reliable_k = signal_corr99).

Untrained 2-layer polynomial spectral GNN, identity node features, random Gaussian weights averaged
over >=10 seeds. Representation truncated to the leading k spectral modes (k smallest Laplacian
eigenvalues). Two filters: integral-Lipschitz heat(t=2) vs non-Lipschitz logistic(beta=50).
Stability = ||H_pert - H_orig||_F / ||H_orig||_F. Reuses loaders from rmt_corrected / rmt_fc.
"""
import numpy as np
import rmt_corrected as RC
import rmt_fc as R

N_HID = 16
N_SEED = 10
K_LIST = list(range(1, 31))
HEAT_T = 2.0
LOG_BETA = 50.0
LOG_MU0 = 1.0

# ----------------------------------------------------------------------------
def fc_abs(ts):
    """Pearson FC with a guard for constant (zero-variance) ROIs: their correlations are set to 0
    (uncorrelated / isolated node), keeping N fixed. Matches the corrected run's drop-then-ignore
    in effect while preserving the 116-node graph."""
    sd = ts.std(0, ddof=1)
    z = (ts - ts.mean(0)) / np.where(sd > 0, sd, 1.0)
    C = np.corrcoef(z, rowvar=False)
    C = np.nan_to_num(C, nan=0.0)
    np.fill_diagonal(C, 1.0)
    return C

def adjacency(ts):
    C = fc_abs(ts)
    N = C.shape[0]
    assert C.shape == (N, N) and N in (116, 264) and N != ts.shape[0], \
        f"orientation/shape guard failed: C{C.shape} T={ts.shape[0]}"
    A = np.abs(C)
    np.fill_diagonal(A, 0.0)
    return A

def gso_laplacian(A):
    """Symmetric normalized Laplacian L = I - D^-1/2 A D^-1/2. Returns (mu asc, V, L)."""
    d = A.sum(1)
    dinv = 1.0 / np.sqrt(np.clip(d, 1e-12, None))
    S = (dinv[:, None] * A) * dinv[None, :]
    S = 0.5 * (S + S.T)
    L = np.eye(A.shape[0]) - S
    mu, V = np.linalg.eigh(L)          # ascending; leading modes = smallest mu
    return mu, V, L

# --- perturbations ----------------------------------------------------------
def edge_noise(A, sigma, seed):
    """Multiplicative symmetric noise on existing edges: w*(1+sigma*z), clipped at zero."""
    N = A.shape[0]
    iu = np.triu_indices(N, 1)
    w = A[iu]
    rng = np.random.default_rng(seed)
    mask = w > 0
    neww = np.where(mask, np.clip(w * (1 + sigma * rng.standard_normal(len(w))), 0.0, None), 0.0)
    Ap = np.zeros_like(A)
    Ap[iu] = neww
    return Ap + Ap.T

def bootstrap_ts(ts, block, seed):
    idx = R.circular_block_idx(ts.shape[0], block, np.random.default_rng(seed))
    return ts[idx]

# --- filters (on Laplacian eigenvalue mu) -----------------------------------
def g_lip(mu):      # integral-Lipschitz smooth low-pass (heat kernel)
    return np.exp(-HEAT_T * mu)

def g_sharp(mu):    # non-Lipschitz, high-derivative logistic band edge
    return 1.0 / (1.0 + np.exp(-LOG_BETA * (mu - LOG_MU0)))

# --- untrained GNN forward, vectorized over seeds ---------------------------
def make_weights(N, nseed, seed0):
    rng = np.random.default_rng(seed0)
    W0 = rng.standard_normal((nseed, N, N_HID)) / np.sqrt(N)
    W1 = rng.standard_normal((nseed, N_HID, N_HID)) / np.sqrt(N_HID)
    return W0, W1

def forward(Mk, W0, W1):
    """2-layer spectral GNN with identity features: H = relu(Mk relu(Mk W0) W1). (nseed,N,H)."""
    Z1 = np.einsum('ij,sjh->sih', Mk, W0)
    H1 = np.maximum(Z1, 0.0)
    Z2 = np.einsum('ij,sjh->sih', Mk, H1)
    Z2 = np.einsum('sih,shg->sig', Z2, W1)
    return np.maximum(Z2, 0.0)

def filtered_ops(mu, V, gfun, klist):
    """Cumulative rank-k filtered operators M_k = sum_{i<=k} g(mu_i) v_i v_i^T for k in klist."""
    gvals = gfun(mu)
    ops = {}
    M = np.zeros((V.shape[0], V.shape[0]))
    kset = set(klist)
    for i in range(max(klist)):
        vi = V[:, i]
        M = M + gvals[i] * np.outer(vi, vi)
        if (i + 1) in kset:
            ops[i + 1] = M.copy()
    return ops

# ----------------------------------------------------------------------------
def run_subject(ts, subj="x", sigma_primary=0.10, R_edge=3, R_boot=3, block=20,
                seed_w=None, klist=K_LIST):
    """LIP (integral-Lipschitz heat) filter is used for the k-truncation sweep + RMT link
    (nonzero across the retained low-mu band). The filter comparison (integral-Lipschitz vs
    non-Lipschitz) is done at FULL rank, where the SHARP logistic filter is active on the
    high-mu bulk it is designed to amplify. Returns per-k LIP instab + full-rank LIP & SHARP
    instab, for edge-noise (primary) and moving-block bootstrap (robustness)."""
    if seed_w is None:
        seed_w = R.seed_from(subj, "gnn_w", R.MASTER_SEED)
    A = adjacency(ts)
    Nf = A.shape[0]
    mu, V, L = gso_laplacian(A)
    Lnorm = np.linalg.norm(L, 2)
    W0, W1 = make_weights(Nf, N_SEED, seed_w)
    ksweep = sorted(set(klist) | {Nf})     # include full rank

    def build_H0():
        lip = filtered_ops(mu, V, g_lip, ksweep)
        sharp_full = filtered_ops(mu, V, g_sharp, [Nf])[Nf]
        H0 = {("lip", k): forward(lip[k], W0, W1) for k in ksweep}
        H0[("sharp", Nf)] = forward(sharp_full, W0, W1)
        nrm0 = {key: np.linalg.norm(H, axis=(1, 2)) for key, H in H0.items()}
        return H0, nrm0
    H0, nrm0 = build_H0()

    def rel(Hp, key):
        d = np.linalg.norm(Hp - H0[key], axis=(1, 2)); n0 = nrm0[key]
        return np.where(n0 > 1e-9, d / np.where(n0 > 1e-9, n0, 1.0), np.nan)

    def accumulate(perturbed_A_list):
        acc = {key: [] for key in H0}; eps = []
        for Ap in perturbed_A_list:
            mup, Vp, Lp = gso_laplacian(Ap)
            eps.append(np.linalg.norm(Lp - L, 2) / (Lnorm + 1e-12))
            lipp = filtered_ops(mup, Vp, g_lip, ksweep)
            sharpp = filtered_ops(mup, Vp, g_sharp, [Nf])[Nf]
            for k in ksweep:
                acc[("lip", k)].append(rel(forward(lipp[k], W0, W1), ("lip", k)))
            acc[("sharp", Nf)].append(rel(forward(sharpp, W0, W1), ("sharp", Nf)))
        out = {key: (float(np.nanmean(v)) if np.any(np.isfinite(v)) else np.nan) for key, v in acc.items()}
        return out, float(np.mean(eps)), float(np.std(eps))

    edge_As = [edge_noise(A, sigma_primary, R.seed_from(subj, f"edge{r}", R.MASTER_SEED)) for r in range(R_edge)]
    ie, eps_mean, eps_sd = accumulate(edge_As)
    boot_As = [adjacency(bootstrap_ts(ts, block, R.seed_from(subj, f"boot{r}", R.MASTER_SEED)))
               for r in range(R_boot)] if R_boot > 0 else []
    ib = accumulate(boot_As)[0] if boot_As else {}

    def lipcurve(d):  # k -> instab (LIP), only the requested klist
        return {k: d[("lip", k)] for k in klist}
    return dict(mu=mu, N=Nf, T=ts.shape[0], eps_mean=eps_mean, eps_sd=eps_sd,
                instab_edge_lip=lipcurve(ie),
                instab_edge_lip_full=ie[("lip", Nf)], instab_edge_sharp_full=ie[("sharp", Nf)],
                instab_boot_lip=(lipcurve(ib) if ib else None),
                instab_boot_lip_full=(ib[("lip", Nf)] if ib else np.nan))

def gap_at(mu, k):
    """Laplacian eigengap just above rank k (mu ascending): mu[k] - mu[k-1] (1-indexed boundary)."""
    if k < 1 or k >= len(mu):
        return np.nan
    return float(mu[k] - mu[k - 1])
