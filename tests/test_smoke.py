"""Smoke test on synthetic data; needs no raw data and runs in seconds.

Covers the Marchenko-Pastur and FC helpers, checks that phase randomization
preserves each ROI's amplitude spectrum, and confirms that under AR(1) noise the
corrected edge lands above the naive edge -- the paper's central mechanism.
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "src"))

import rmt_fc as R          # noqa: E402
import rmt_corrected as RC  # noqa: E402


def ar1(T, N, rho, rng):
    e = rng.standard_normal((T, N))
    x = np.empty((T, N))
    x[0] = e[0]
    s = np.sqrt(1 - rho ** 2)
    for t in range(1, T):
        x[t] = rho * x[t - 1] + s * e[t]
    return x


def main():
    rng = np.random.default_rng(20260629)
    T, N = 190, 116

    lo, hi = R.mp_edges(1.0, N / T)
    assert hi > lo > 0, "MP edges malformed"
    assert abs(hi - (1 + np.sqrt(N / T)) ** 2) < 1e-9, "MP upper edge incorrect"
    print("MP edges                 OK   lambda+ = %.4f" % hi)

    assert R.is_excluded_file("ROISignals_S4-1-0001.mat")
    assert not R.is_excluded_file("ROISignals_S14-1-0001.mat")
    assert RC.list_files.__defaults__ == (False,)
    print("S4 exclusion / S14 keep  OK")

    x = ar1(T, N, 0.6, rng)
    eigs, vecs, C, keep = R.corr_and_eig(x)
    assert eigs.size == int(keep.sum()) == N
    assert abs(np.trace(C) - N) < 1e-6, "correlation matrix must have unit diagonal"
    assert np.all(np.diff(eigs) >= -1e-9), "eigenvalues must be ascending"
    print("FC construction          OK   trace = %.1f, n_eff = %d" % (np.trace(C), N))

    xs = RC.phase_randomize(x[:, keep], rng)
    assert xs.shape == x.shape, "surrogate shape must match input"
    assert np.isrealobj(xs), "surrogate must be real-valued"
    a0 = np.abs(np.fft.rfft(x[:, 0]))
    a1 = np.abs(np.fft.rfft(xs[:, 0]))
    assert np.allclose(a0, a1, rtol=1e-8, atol=1e-8), "amplitude spectrum must be preserved"
    print("phase randomization      OK   amplitude spectrum preserved")

    pooled = []
    for _ in range(20):
        s = RC.phase_randomize(x[:, keep], rng)
        z = (s - s.mean(0)) / s.std(0, ddof=1)
        pooled.append(np.linalg.eigvalsh(np.corrcoef(z, rowvar=False)))
    pooled = np.concatenate(pooled)
    corrected_edge = float(np.percentile(pooled, 99))
    naive_edge = hi
    assert corrected_edge > naive_edge, (
        "under AR(1) noise the corrected edge must exceed the naive MP edge "
        "(got %.4f vs %.4f)" % (corrected_edge, naive_edge))
    k_naive = int((eigs > naive_edge).sum())
    k_corr = int((eigs > corrected_edge).sum())
    assert k_corr <= k_naive, "corrected count must not exceed the naive count"
    print("corrected > naive edge   OK   %.4f > %.4f (K_naive=%d, K_corr=%d)"
          % (corrected_edge, naive_edge, k_naive, k_corr))

    print("\nall smoke checks passed")


if __name__ == "__main__":
    main()
