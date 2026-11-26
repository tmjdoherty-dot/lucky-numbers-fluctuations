"""P9: where does each sieve's window-count variance come from, by step-size band?
Exact rank recursion on window endpoints (no sieve array): coherent  c -> c - floor(c/k)   (Lean: cnt_step)
                                                            delayed   c -> c - #{r <= c : r >= s, r = s mod k}, s in [k, 2k)
For each window [x, x+L) in [1e7, 1e8): deletions per band of k (powers of 4). Reports, per band, mean, variance
(detrended like U7: 41-window running mean) and variance/mean (1 = Poisson), and the covariance budget."""
import sys
import time

import numpy as np

import sieves

N = 10**8
LO = 10**7
RELATIVE = '--relative' in sys.argv


def detrend(c, k=41):
    tr = np.convolve(c, np.ones(k) / k, mode="valid")
    return c[k // 2: -(k // 2)] - tr, tr


def run(L, mode, seed=1):
    steps = sieves.lucky(N // 10)[1:].astype(np.int64)
    x = np.arange(LO, N + 1, L, dtype=np.int64)
    c = x // 2  # odd numbers below x
    total = N // 2
    nb = int(np.ceil(np.log(steps.max()) / np.log(4))) + 1
    D = np.zeros((nb, len(x) - 1))
    rng = np.random.default_rng(seed)
    for k in steps:
        if k > total:
            break
        if mode == "coherent":
            dl = c // k
            total -= total // k
        else:
            s = k + rng.integers(k)
            dl = np.where(c >= s, (c - s) // k + 1, 0)
            total -= max(0, (total - s) // k + 1)
        if RELATIVE:  # band by A/k (A = rank of the window start at this stage): ~ how many multiples of k lie below
            b = np.clip((np.log(np.maximum(c[:-1], 1) / k) / np.log(4)).astype(np.int64) + 1, 0, nb - 1)
            b[c[:-1] < k] = 0
            np.add.at(D, (b, np.arange(len(b))), np.diff(dl))
        else:
            D[int(np.log(k) / np.log(4))] += np.diff(dl)
        c = c - dl
    return x, c, D


if __name__ == "__main__":
    t0 = time.time()
    L = int(sys.argv[1]) if len(sys.argv) > 1 else 10**4
    luck = sieves.lucky(N)
    for mode in ("coherent", "delayed"):
        x, c, D = run(L, mode)
        cnt = np.diff(c)
        if mode == "coherent":  # validate against the real lucky numbers
            real = np.diff(np.searchsorted(luck, x))
            assert np.array_equal(cnt, real), "rank recursion != lucky sieve"
        d, tr = detrend(cnt.astype(float))
        mu = tr.mean()
        print(f"\n{mode}, L = {L}: windows {len(cnt)}, mean {mu:.1f}, var/mean {d.var() / mu:.3f}"
              + ("   (recursion == real lucky counts: True)" if mode == "coherent" else ""))
        print(f"  {'band of k':<18}{'mean del':>10}{'var/mean':>10}{'var share':>11}")
        tot_var = d.var()
        dev = []
        for b in range(D.shape[0]):
            if D[b].sum() == 0:
                continue
            db, tb = detrend(D[b])
            dev.append(db)
            lab = (f"A/k in [4^{b - 1},4^{b})" if b else "A/k < 1") if RELATIVE else f"[4^{b}, 4^{b + 1})"
            print(f"  {lab:<18}{tb.mean():>10.2f}{db.var() / max(tb.mean(), 1e-9):>10.3f}"
                  f"{db.var() / tot_var:>11.3f}")
        dev = np.array(dev)
        diag = (dev**2).mean(1).sum()
        print(f"  sum of band variances / total variance = {diag / tot_var:.2f}  "
              f"(> 1 means bands cancel each other; total = diag + 2*cov)")
    print(f"({time.time() - t0:.0f}s)")
