"""P5a (#28): the independent-offset chain, but over ALL steps until k exceeds the total count, as the
random-phase sieve does (start uniform in 1..k can delete ranks below k, so late steps still hit a window at
x with probability N/k). p2_variance.py stopped at k > rank(x), which is right for coherent/delayed grids."""
import os

os.environ.setdefault("OMP_NUM_THREADS", "1")
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np

from p2_variance import LS, N_MAX, XS, pooled


def chain_all(x, L, steps, stop_at_rank):
    lo = int(L // 2)
    w = np.ones(1)
    R = x / 2.0
    C = N_MAX / 2.0
    for k in steps:
        if k > C or (stop_at_rank and k > R):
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
        C *= 1 - 1 / k
    n = lo + np.arange(len(w))
    mu = float((w * n).sum())
    return mu, float((w * (n - mu) ** 2).sum())


def task(args):
    name, x, L, steps = args
    mu, var = chain_all(x, L, steps, stop_at_rank=False)
    return name, x, L, mu, var


if __name__ == "__main__":
    import sieves
    t0 = time.time()
    lucky_steps = sieves.lucky(N_MAX // 10)[1:].astype(np.int64)
    h = sieves.hawkins(N_MAX // 10, 1, np.array([0]), 7, 1.0)
    hawk_steps = h[h >= 3].astype(np.int64)
    tasks = [(nm, x, L, st) for nm, st in (("lucky", lucky_steps), ("hawk", hawk_steps))
             for L in sorted(set(LS + [41 * l for l in LS])) for x in XS]
    with ProcessPoolExecutor(max_workers=12) as pool:
        res = list(pool.map(task, tasks))
    print(f"({time.time() - t0:.0f}s)  chain over ALL steps (k <= total count)")
    old = {"lucky": (0.567, 0.438, 0.307), "hawk": (0.570, 0.439, 0.308)}
    meas = {"lucky": ((0.584, 0.586), (0.459, 0.464), (0.323, 0.355)),
            "hawk": ((0.592, 0.596), (0.478, 0.471), (0.338, 0.331))}
    print(f"{'steps':<7}{'L':>8}{'old chain':>11}{'all-steps chain':>17}{'measured random phase':>24}")
    for nm in ("lucky", "hawk"):
        for i, L in enumerate(LS):
            pred = pooled(res, nm, L) - pooled(res, nm, 41 * L) / 41
            print(f"{nm:<7}{L:>8}{old[nm][i]:>11.3f}{pred:>17.3f}{str(meas[nm][i]):>24}")
