"""P14b: same exact decomposition, m in log2 bins out to 8192 (+ rest), to find where the cancellation lives."""
import os
os.environ.setdefault("NUMBA_NUM_THREADS", "12")
import time
import numpy as np
from numba import njit, prange
import sieves
from p14_pointwise import resid, X0, X1, DX

NB = 13  # bins [2^b, 2^(b+1)), b = 0..12; col NB = m >= 8192


@njit(parallel=True, cache=True)
def decompose_bins(xs, steps):
    n = len(xs)
    J = np.zeros((n, NB + 2), dtype=np.int64)
    for i in prange(n):
        c = xs[i] // 2
        for k in steps:
            if k > c:
                break
            dl = c // k
            for b in range(NB):
                lo = 1 << b
                hi = (1 << (b + 1)) - 1
                if dl < lo:
                    break
                J[i, b + 1] += (dl if dl < hi else hi) - lo + 1
            if dl >= (1 << NB):
                J[i, NB + 1] += dl - (1 << NB) + 1
            c -= dl
        J[i, 0] = c
    return J


if __name__ == "__main__":
    t0 = time.time()
    steps = sieves.lucky(10**8)[1:].astype(np.int64)
    xs = np.arange(X0, X1 + 1, DX, dtype=np.int64)
    decompose_bins(xs[:2], steps[:10])
    J = decompose_bins(xs, steps)
    assert np.array_equal(xs // 2 - J[:, 1:].sum(1), J[:, 0])
    assert np.array_equal(J[:, 0], np.load("p7_counts.npz")["lucky"][xs // 1000 - 1])
    x = xs.astype(float)
    E = resid(x, J[:, 0].astype(float))
    e = np.array([resid(x, J[:, b].astype(float)) for b in range(1, NB + 2)])
    labels = [f"[{1 << b},{(1 << (b + 1)) - 1}]" for b in range(NB)] + [f">={1 << NB}"]
    print(f"({time.time() - t0:.0f}s) validated. rms E = {E.std():.1f}; sqrt(rank) at 3e8 ~ {np.sqrt(1.5e7):.0f}")
    print(f"{'m bin':<14}{'rms piece':>10}{'rms partial sum (bins <= this)':>32}{'corr(piece, rest-of-E)':>24}")
    for b in range(NB + 1):
        part = e[: b + 1].sum(0)
        other = e.sum(0) - e[b]
        print(f"{labels[b]:<14}{e[b].std():>10.1f}{part.std():>32.1f}{np.corrcoef(e[b], other)[0, 1]:>+24.3f}")
    print(f"sum Var(bins)/Var(E) = {(e**2).mean(1).sum() / E.var():.2f}")
    sm = e[:7].sum(0); lg = e[7:].sum(0)
    print(f"m < 128: rms {sm.std():.1f};  m >= 128: rms {lg.std():.1f};  corr {np.corrcoef(sm, lg)[0, 1]:+.3f};  total {E.std():.1f}")
