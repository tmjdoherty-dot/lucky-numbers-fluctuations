"""P19: numerical check of every step of the inheritance theorem on the real lucky sieve.
 (A) exact recursion: J_m = G(y_m), y_m = (c0 - T_{m+1})/m, G(y) = #{j : k_j + j - 1 <= y}, when J_{m+1} < J_m
 (B) non-degeneracy J_{m+1} < J_m for m <= M
 (C) propagation: |C - A_hat| <= |T_{M+1} - F| + sum_{m<=M} |G - G~|(y_m), and |T_{M+1} - F| <= 2 #small steps
     (A_hat: smooth recursion with G~ started from the fluid small-step sum F)."""
import os
os.environ["NUMBA_NUM_THREADS"] = "8"
import time
import numpy as np
from numba import njit
import sieves
from p14_pointwise import decompose


@njit(cache=True)
def fluid_small(c0, steps, M):
    """F = sum_j (c/k_j - M)_+ along the fluid evolution c <- c(1 - 1/k); also counts the small steps"""
    c = float(c0)
    F = 0.0
    n = 0
    for k in steps:
        if k * M >= c:
            break
        F += max(c / k - M - 0.5, 0.0)
        n += 1
        c -= c / k - 0.5
    return F, n


@njit(cache=True)
def actual_small(c0, steps, M):
    c = c0
    T = 0
    n = 0
    for k in steps:
        if k * M > c:
            break
        dl = c // k
        if dl > M:
            T += dl - M
        n += 1
        c -= dl
    return T, n


if __name__ == "__main__":
    t0 = time.time()
    steps = sieves.lucky(10**8)[1:].astype(np.int64)
    g = steps + np.arange(len(steps))  # g_j = k_j + j - 1 (j from 1)
    Gf = lambda y: np.searchsorted(g, np.floor(y), side="right")
    # (A) on the saved P14 decomposition (18001 points, m <= 32)
    d = np.load("p14_decomp.npz"); xs = d["xs"]; J = d["J"]
    c0 = xs // 2
    tail = np.cumsum(J[:, :0:-1], axis=1)[:, ::-1]  # tail[:, m-1] = sum_{m' >= m} J_m'
    okA, nondeg = 0, 0
    for m in range(1, 33):
        T_next = tail[:, m]
        y = (c0 - T_next) / m
        nd = J[:, m + 1] < J[:, m] if m < 32 else np.ones(len(xs), bool)
        nondeg += nd.sum()
        okA += np.sum((Gf(y) == J[:, m]) & nd)
    print(f"(A) J_m == G(y_m) at {okA} of {nondeg} non-degenerate (point, m) pairs, m <= 32 ({time.time() - t0:.0f}s)")
    # smooth G~: fit G on [1e3, 6e7]
    ys = np.unique(np.logspace(3, np.log10(6e7), 4000).astype(np.int64)).astype(float)
    u = np.log(ys)
    A = np.stack([ys / u**k for k in range(1, 7)] + [ys, np.ones_like(ys)], 1); sc = np.abs(A).max(0)
    coef, *_ = np.linalg.lstsq(A / sc, Gf(ys).astype(float), rcond=None)
    def Gs(y):
        y = np.atleast_1d(np.asarray(y, float)); uu = np.log(y)
        B = np.stack([y / uu**k for k in range(1, 7)] + [y, np.ones_like(y)], 1)
        return (B / sc) @ coef
    sl = np.diff(Gs(ys)) / np.diff(ys)
    print(f"G~ slope range on [1e3,6e7]: {sl.min():.4f} .. {sl.max():.4f} (theorem needs 0 <= slope <= 1)")
    # (B), (C) at 200 points, several M
    pts = np.linspace(1e8, 1e9, 200).astype(np.int64) // 2 * 2
    MM = 2048
    Jb = decompose(pts, steps, MM)
    C = Jb[:, 0]; c0p = pts // 2
    tailb = np.cumsum(Jb[:, :0:-1], axis=1)[:, ::-1]
    for M in (32, 128, 512, 2048):
        nd = np.all(Jb[:, 2:M + 1] < Jb[:, 1:M], axis=1)
        T_M1 = tailb[:, M] if M < MM else Jb[:, MM + 1]
        lhs, b1, b2, nsm, viol = [], [], [], [], 0
        for i in range(len(pts)):
            F, nf = fluid_small(c0p[i], steps, M)
            Ta, na = actual_small(c0p[i], steps, M)
            assert Ta == T_M1[i], "T_{M+1} formula mismatch"
            # actual y_m and the error terms e_m
            mm = np.arange(1, M + 1)
            Tn = np.append(tailb[i, 1:M], Jb[i, MM + 1] if M == MM else tailb[i, M])
            yv = (c0p[i] - Tn) / mm
            e = np.abs(Gf(yv) - Gs(yv)).sum()
            Th = F
            for m in range(M, 0, -1):
                Th += float(Gs((c0p[i] - Th) / m)[0])
            Ahat = c0p[i] - Th
            lhs.append(abs(C[i] - Ahat)); b1.append(abs(Ta - F)); b2.append(e); nsm.append(na)
            if abs(C[i] - Ahat) > abs(Ta - F) + e + 1e-6:
                viol += 1
        lhs, b1, b2, nsm = map(np.array, (lhs, b1, b2, nsm))
        print(f"M={M:>4}: non-degenerate at {nd.mean() * 100:.0f}% of points; |C - A_hat| mean {lhs.mean():8.1f} max {lhs.max():8.1f}; "
              f"|T_M+1 - F| mean {b1.mean():8.1f} (<= 2*#small = {2 * nsm.mean():.0f}); sum|e_m| mean {b2.mean():8.1f}; "
              f"inequality violated at {viol} points")
    print(f"({time.time() - t0:.0f}s)")
