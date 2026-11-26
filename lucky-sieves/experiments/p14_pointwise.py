"""P14 (#33): the pointwise error E(x), split exactly by multiple index m.
Coherent lucky sieve on the odds: C(x) = x/2 - sum_m J_m(x), J_m(x) = #{steps j : m*k_j <= c_{j-1}(x)}.
Every J_m is detrended with the same linear basis {x, x/u, x/u^2, x/u^3, x/u^4, 1} (u = ln x), so the residuals add up
exactly: E = -(sum_m e_m + e_rest). Question: do the e_m cancel (Var E << sum Var e_m), and where?"""
import os

os.environ.setdefault("NUMBA_NUM_THREADS", "12")
import sys
import time

import numpy as np
from numba import njit, prange

import sieves

M = 32
X0, X1, DX = 10**8, 10**9, 5 * 10**4


@njit(parallel=True, cache=True)
def decompose(xs, steps, M):
    n = len(xs)
    J = np.zeros((n, M + 2), dtype=np.int64)  # col 1..M: J_m, col M+1: sum over m > M; col 0: final count
    for i in prange(n):
        c = xs[i] // 2
        for k in steps:
            if k > c:
                break
            dl = c // k
            top = dl if dl < M else M
            for m in range(1, top + 1):
                J[i, m] += 1
            if dl > M:
                J[i, M + 1] += dl - M
            c -= dl
        J[i, 0] = c
    return J


def resid(x, y):
    u = np.log(x)
    A = np.stack([x, x / u, x / u**2, x / u**3, x / u**4, np.ones_like(x)], 1)
    sc = np.abs(A).max(0)
    coef, *_ = np.linalg.lstsq(A / sc, y, rcond=None)
    return y - (A / sc) @ coef


if __name__ == "__main__":
    t0 = time.time()
    steps = sieves.lucky(10**8)[1:].astype(np.int64)
    decompose(np.array([1000, 2000], dtype=np.int64), steps[:10], M)  # compile
    xs = np.arange(X0, X1 + 1, DX, dtype=np.int64)
    if len(sys.argv) > 1 and sys.argv[1] == "bench":
        t1 = time.time(); decompose(xs[::200], steps, M); print(f"bench {len(xs[::200])} pts: {time.time() - t1:.1f}s"); sys.exit()
    J = decompose(xs, steps, M)
    print(f"({time.time() - t0:.0f}s) {len(xs)} points on [1e8, 1e9]")
    # validate against the real lucky counts (p7: #lucky <= x at multiples of 1000)
    ref = np.load("p7_counts.npz")["lucky"]
    assert np.array_equal(J[:, 0], ref[xs // 1000 - 1]), "rank recursion != lucky counts"
    assert np.array_equal(xs // 2 - J[:, 1:].sum(1), J[:, 0]), "identity C = x/2 - sum J_m fails"
    print("validated: C(x) == real lucky counts; identity C = x/2 - sum_m J_m exact")
    x = xs.astype(float)
    E = resid(x, J[:, 0].astype(float))
    e = np.array([resid(x, J[:, m].astype(float)) for m in range(1, M + 2)])  # e[0] = m=1 ... e[M] = rest
    print(f"check E = -sum e_m: max |E + sum e| = {np.abs(E + e.sum(0)).max():.2e}")
    vE = E.var()
    print(f"\nrms E = {np.sqrt(vE):.1f}   (P7 local fit on [1e8,1e9]: 51.0)")
    print("rms of e_m:  " + "  ".join(f"m={m}:{np.sqrt(e[m - 1].var()):.1f}" for m in (1, 2, 3, 4, 6, 8, 12, 16, 24, 32))
          + f"  rest(m>{M}):{np.sqrt(e[M].var()):.1f}")
    sv = (e**2).mean(1).sum()
    print(f"sum of Var(e_m) (all {M + 1} pieces) / Var(E) = {sv / vE:.1f}   (1 = independent; >> 1 = cancellation)")
    print("partial sums: rms of sum_{m<=K} e_m:  " + "  ".join(
        f"K={K}:{np.sqrt(e[:K].sum(0).var()):.1f}" for K in (1, 2, 4, 8, 16, 32)) + f"  all:{np.sqrt(vE):.1f}")
    C = np.corrcoef(e)
    print("corr(e_m, e_m+1), m=1..8: " + " ".join(f"{C[m - 1, m]:+.2f}" for m in range(1, 9)))
    print("corr(e_1, e_m), m=2..8:   " + " ".join(f"{C[0, m - 1]:+.2f}" for m in range(2, 9)))
    print(f"corr(sum_{{m<=8}} e_m, sum_{{m>8}} e_m) = {np.corrcoef(e[:8].sum(0), e[8:].sum(0))[0, 1]:+.3f}")
    # increments at lag L (window-level hypothesis)
    for L in (6 * 10**5, 10**7):
        s = L // DX
        de = e[:, s:] - e[:, :-s]
        Cd = np.corrcoef(de)
        dE = E[s:] - E[:-s]
        print(f"lag L = {L:.0e}: Var(dE)/sum Var(de_m) = {dE.var() / (de**2).mean(1).sum():.3f}; "
              f"corr(de_m, de_m+1) m=1..6: " + " ".join(f"{Cd[m - 1, m]:+.2f}" for m in range(1, 7)))
    np.savez_compressed("p14_decomp.npz", xs=xs, J=J)
    print(f"({time.time() - t0:.0f}s total)")
