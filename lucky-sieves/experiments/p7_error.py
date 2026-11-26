"""P7: the error term of the counting function, up to 1e9, and its link to #29.
For each sequence: counting function C(x) on a grid (step 1000). E(x) = C(x) - smooth fit,
fit form: x/ln x * (a0 + a1/u + a2/u^2 + a3/u^3) + c, u = ln x.
  (1) rms of E on [X/10, X] for X = 1e5..1e9, fit on [1e4, X] (global fit) and fit on [X/10, X] only (local)
  (2) D(L) = rms over x in [1e8, 1e9] of E(x+L) - E(x) (= sqrt of number variance, no detrending), L = 1e3..1e8:
      saturates at sqrt(2) * rms(E) once L passes the correlation length of E."""
import os

os.environ.setdefault("OMP_NUM_THREADS", "1")
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from numba import njit

NMAX = 10**9
STEP = 1000
GRID = np.arange(STEP, NMAX + 1, STEP, dtype=np.int64)


@njit(cache=True)
def hawkins_counts(n_max, step, seed):
    """Hawkins sieve on all integers >= 2 (as sieves.hawkins with mod 1, a = 1): counts at multiples of step."""
    np.random.seed(seed)
    out = np.zeros(n_max // step, dtype=np.int64)
    c = 0
    P = 1.0
    for n in range(2, n_max + 1):
        if np.random.random() < P:
            c += 1
            P *= 1.0 - 1.0 / n
        if n % step == 0:
            out[n // step - 1] = c
    return out


def counts(name):
    t0 = time.time()
    if name == "primes":
        import sieves
        p = sieves.primes(NMAX)
        C = np.searchsorted(p, GRID, side="right")
    elif name.startswith("hawkins"):
        C = hawkins_counts(NMAX, STEP, int(name[-1]))
    else:
        import hybrid
        import sieves
        st = sieves.lucky(NMAX // 10)[1:].astype(np.int64)
        mode = {"lucky": 0, "random-phase": 1, "delayed-phase": 2}[name]
        seq = hybrid.positional_mixed(NMAX, st, 10**9, mode, mode, 1)
        assert np.all(np.diff(seq) > 0) and seq[0] >= 1 and seq[-1] <= NMAX
        if name == "lucky":
            assert np.array_equal(seq[:609237], sieves.lucky(10**7))  # cross-check vs the validated sieve
        C = np.searchsorted(seq, GRID, side="right")
    return name, C, time.time() - t0


def fit_resid(x, C, lo, hi):
    sel = (x >= lo) & (x <= hi)
    xs = x[sel].astype(float)
    u = np.log(xs)
    A = np.stack([xs / u, xs / u**2, xs / u**3, xs / u**4, np.ones_like(xs)], 1)
    sc = np.abs(A).max(0)
    coef, *_ = np.linalg.lstsq(A / sc, C[sel].astype(float), rcond=None)
    return xs, C[sel] - (A / sc) @ coef


if __name__ == "__main__":
    t0 = time.time()
    names = ["lucky", "random-phase", "delayed-phase", "primes", "hawkins0", "hawkins1"]
    if len(sys.argv) > 1 and sys.argv[1] == "bench":
        import hybrid, sieves
        hybrid.positional_mixed(1000, np.array([3, 7], dtype=np.int64), 1, 0, 0, 0)
        hawkins_counts(10**4, 1000, 0)
        t1 = time.time(); hawkins_counts(10**8, STEP, 0); print(f"hawkins 1e8: {time.time() - t1:.1f}s")
        sys.exit()
    import hybrid
    hybrid.positional_mixed(1000, np.array([3, 7], dtype=np.int64), 1, 0, 0, 0)  # compile before the pool
    hawkins_counts(10**4, 1000, 0)
    with ProcessPoolExecutor(max_workers=6) as pool:
        res = list(pool.map(counts, names))
    print(f"({time.time() - t0:.0f}s) per-sequence seconds: " + ", ".join(f"{n} {t:.0f}" for n, _, t in res))
    x = GRID
    print("\n(1) rms of E on [X/10, X]: global fit on [1e4, X] (global fit) | local fit on [X/10, X]")
    Xs = [10**5, 10**6, 10**7, 10**8, 10**9]
    print(f"{'':<15}" + "".join(f"{'X=' + f'{X:.0e}':>18}" for X in Xs) + f"{'exp (glob)':>12}{'exp (loc)':>11}")
    for name, C, _ in res:
        g, l = [], []
        for X in Xs:
            xs, r = fit_resid(x, C, 10**4, X)
            g.append(np.sqrt(np.mean(r[xs >= X / 10] ** 2)))
            xs, r = fit_resid(x, C, X // 10, X)
            l.append(np.sqrt(np.mean(r**2)))
        eg = np.polyfit(np.log(Xs[1:]), np.log(g[1:]), 1)[0]
        el = np.polyfit(np.log(Xs[1:]), np.log(l[1:]), 1)[0]
        print(f"{name:<15}" + "".join(f"{a:>9.1f} |{b:>7.1f}" for a, b in zip(g, l)) + f"{eg:>12.2f}{el:>11.2f}")

    print("\n(2) D(L) = rms of E(x+L) - E(x), x in [1e8, 1e9-L] (E from the local fit on [1e8, 1e9]); "
          "plateau = sqrt(2) rms(E)")
    Ls = [10**3, 10**4, 10**5, 10**6, 10**7, 3 * 10**7, 10**8]
    print(f"{'':<15}{'rms(E)':>8}{'sqrt2*rms':>10}" + "".join(f"{'L=' + f'{L:.0e}':>10}" for L in Ls))
    for name, C, _ in res:
        xs, r = fit_resid(x, C, 10**8, 10**9)
        rms = np.sqrt(np.mean(r**2))
        row = []
        for L in Ls:
            s = L // STEP
            row.append(np.sqrt(np.mean((r[s:] - r[:-s]) ** 2)))
        print(f"{name:<15}{rms:>8.1f}{np.sqrt(2) * rms:>10.1f}" + "".join(f"{d:>10.1f}" for d in row))
    np.savez_compressed("p7_counts.npz", **{n: C for n, C, _ in res})
