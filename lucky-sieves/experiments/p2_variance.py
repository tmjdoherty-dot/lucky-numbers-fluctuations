"""P2: predict the measured number-variance ratios (U7/U8, N = 1e8, windows on [1e7, 1e8]) from the
one-step theorems.

  random step, keep-prob q:            Var' = q^2 Var + q(1-q) mean           (exact)
  positional step k, offset uniform:   N' = N - D,  D|N = floor(N/k) + Bernoulli({N/k})   (exact given the model)

Markov chain on the window count N through the actual step list. Measured statistic detrends with a
41-window running mean, which gives  r_meas ~= r(L) - r(41 L)/41  (exact for the variance algebra if
the covariance across the 41-block is what V(41L) says)."""
import os

os.environ.setdefault("OMP_NUM_THREADS", "1")
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np

N_MAX = 10**8
XS = np.linspace(1.2e7, 9.8e7, 10)  # window positions, uniform in x like the measured statistic
LS = [1000, 10**4, 10**5]


def chain(x, L, steps):
    """Exact distribution of the window count at [x, x+L) under independent uniform offsets.
    Start: odd numbers (count L/2, L even). Step k acts if k <= current rank of x."""
    lo = int(L // 2)
    w = np.ones(1)
    R = x / 2.0  # current rank of x
    for k in steps:
        if k > R:
            break
        n = lo + np.arange(len(w))
        a = n - n // k
        f = (n % k) / k
        base = a[0] - 1
        new = np.bincount(a - base, weights=w * (1 - f), minlength=a[-1] - base + 1)
        new += np.bincount(a - 1 - base, weights=w * f, minlength=a[-1] - base + 1)
        nz = np.nonzero(new > 1e-17)[0]
        w = new[nz[0]: nz[-1] + 1]
        w /= w.sum()
        lo = base + nz[0]
        R *= 1 - 1 / k
    n = lo + np.arange(len(w))
    mu = float((w * n).sum())
    var = float((w * (n - mu) ** 2).sum())
    return mu, var


def task(args):
    name, x, L, steps = args
    t0 = time.time()
    mu, var = chain(x, L, steps)
    return name, x, L, mu, var, time.time() - t0


def pooled(res, name, L):
    rows = [r for r in res if r[0] == name and r[2] == L]
    return sum(r[4] for r in rows) / sum(r[3] for r in rows)


if __name__ == "__main__":
    import sieves

    t0 = time.time()
    lucky_steps = sieves.lucky(N_MAX // 10)[1:].astype(np.int64)  # 3, 7, 9, ... (same as U8)
    h = sieves.hawkins(N_MAX // 10, 1, np.array([0]), 7, 1.0)
    hawk_steps = h[h >= 3].astype(np.int64)  # same as U8 'hawkins' (seed 7)
    if len(sys.argv) > 1 and sys.argv[1] == "bench":
        for L in (10**5, 41 * 10**5):
            r = task(("lucky", XS[-1], L, lucky_steps))
            print(f"bench L={L}: {r[5]:.1f}s  r = {r[4] / r[3]:.4f}")
        sys.exit()
    tasks = [(nm, x, L, st) for nm, st in (("lucky", lucky_steps), ("hawk", hawk_steps))
             for L in sorted(set(LS + [41 * l for l in LS])) for x in XS]
    with ProcessPoolExecutor(max_workers=12) as pool:
        res = list(pool.map(task, tasks))
    print(f"chain runs: {len(res)}, ({time.time() - t0:.0f}s, slowest task {max(r[5] for r in res):.0f}s)")

    measured = {"lucky": {1000: (0.584, 0.586), 10**4: (0.459, 0.464), 10**5: (0.323, 0.355)},
                "hawk": {1000: (0.592, 0.596), 10**4: (0.478, 0.471), 10**5: (0.338, 0.331)}}
    print("\nPOSITIONAL, independent uniform offsets (U8 'random' phase), N = 1e8, windows on [1e7, 1e8]")
    print(f"{'steps':<8}{'L':>8}{'r(L) model':>12}{'r(41L)':>9}{'predicted meas':>16}{'measured (2 seeds)':>22}")
    for nm in ("lucky", "hawk"):
        for L in LS:
            rL, r41 = pooled(res, nm, L), pooled(res, nm, 41 * L)
            print(f"{nm:<8}{L:>8}{rL:>12.3f}{r41:>9.3f}{rL - r41 / 41:>16.3f}{str(measured[nm][L]):>22}")

    # --- random sieves: exact one-step identity iterated => r = 1 - rho (+ initial-variance term)
    print("\nRANDOM (probabilistic) sieves")
    hw = sieves.hawkins(N_MAX, 1, np.array([0]), 0, 1.0)
    sel = hw[(hw >= 10**7) & (hw < N_MAX)]
    # pooled ratio = sum var / sum mean over x: with rho(x) the realized density (all integers, start at 2)
    block = 10**5
    cnt, _ = np.histogram(sel, bins=np.arange(10**7, N_MAX + 1, block))
    rho = cnt / block
    r_hawk = float(np.sum(rho * (1 - rho)) / np.sum(rho))
    print(f"Hawkins (all integers): predicted r = 1 - rho = {r_hawk:.4f}; x 40/41 detrend = {r_hawk * 40 / 41:.4f}"
          f"   measured 0.925 0.926 0.926 0.934 0.920 0.932 0.902 (L = 10 ... 1e5)")
    luck = sieves.lucky(N_MAX)
    cl, _ = np.histogram(luck[(luck >= 10**7)], bins=np.arange(10**7, N_MAX + 1, block))
    p = (cl / block) * 3  # keep-prob on the support {1,3 mod 6}, density 1/3
    for L in (10, 46, 1000):
        # support count in a window of length L at a uniformly random start: mean L/3, variance from L mod 6
        starts = np.arange(6)
        c0 = np.array([sum(1 for n in range(s, s + L) if n % 6 in (1, 3)) for s in starts], float)
        v0 = c0.var()
        mu = p * L / 3
        V = p**2 * v0 + p * (1 - p) * L / 3
        r = float(V.sum() / mu.sum())
        print(f"Null A Bernoulli on 1,3 mod 6, L = {L}: predicted {r:.4f} x 40/41 = {r * 40 / 41:.4f}")
    print("   measured null A: 0.834 (L=10), 0.825 (46), 0.824 (215), 0.825 (1000)")
    print(f"({time.time() - t0:.0f}s total)")
