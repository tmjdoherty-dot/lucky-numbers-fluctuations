"""P8 (#29 mechanism test): with a common origin, late steps hit a window at rank A iff the step size lies in
(A/m, (A+N)/m] for some m, so the variance they add is the step list's OWN count variance in those intervals
(random offsets: Poisson). Test: same density as lucky, different regularity of the step list.
  smooth-W : lucky steps smoothed by a running mean over W neighbours, rounded to odd, strictly increasing
  jitter   : lucky steps + random even jitter (rougher than lucky)
  bernoulli: odd numbers kept independently with the lucky step density (Poisson-like)
each with coherent grids (start = k) and random grids (start in 1..k). N = 1e8, stats on [1e7, 1e8]."""
import os

os.environ.setdefault("OMP_NUM_THREADS", "1")
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np

import hybrid
import sieves
from u7_checks import stats

N = 10**8


def make_steps(kind, seed=0):
    base = sieves.lucky(N // 10)[1:].astype(np.int64)
    rng = np.random.default_rng(seed)
    if kind == "lucky":
        st = base
    elif kind.startswith("smooth"):
        W = int(kind.split("-")[1])
        pad = np.concatenate([np.full(W // 2, base[0]), base, np.full(W // 2, base[-1])]).astype(float)
        sm = np.convolve(pad, np.ones(W) / W, mode="valid")[: len(base)]
        sm[: 50] = base[: 50]  # keep the first steps exact (3, 7, 9, ...): they set the residue structure
        st = 2 * np.round((sm - 1) / 2).astype(np.int64) + 1
    elif kind == "jitter":
        st = base + 2 * rng.integers(-3, 4, len(base))
        st[: 50] = base[: 50]
    elif kind == "bernoulli":
        odd = np.arange(3, N // 10, 2)
        dens = np.interp(odd, base, np.arange(len(base))) / np.arange(1, len(odd) + 1)  # running count / index
        keep = np.gradient(np.interp(odd, base, np.arange(len(base))))  # local steps per odd number
        st = odd[rng.random(len(odd)) < keep]
        st = np.concatenate([base[:50], st[st > base[49]]])
    st = np.unique(st[st >= 3])
    return st


def task(args):
    kind, mode, seed = args
    st = make_steps(kind, seed)
    seq = hybrid.positional_mixed(N, st, 10**9, mode, mode, seed + 11)
    bad = int(((seq < 1) | (seq > N)).sum()) + int((np.diff(seq) <= 0).sum())
    if bad:
        return kind, mode, seed, {"error": f"{bad} bad"}, None
    # number variance of the step list itself near the relevant ranks (counts per 1000 / per 100 in [1e5, 2e6])
    s = st[(st >= 10**5) & (st < 2 * 10**6)]
    sr = []
    for L in (100, 1000, 10000):
        c = np.bincount((s - 10**5) // L)[:-1]
        k = 41
        tr = np.convolve(c, np.ones(k) / k, mode="valid")
        d = c[k // 2: -(k // 2)] - tr
        sr.append(float(d.var() / tr.mean()))
    return kind, mode, seed, stats(seq, N), (len(st), sr)


if __name__ == "__main__":
    t0 = time.time()
    hybrid.positional_mixed(1000, np.array([3, 7], dtype=np.int64), 1, 0, 0, 0)
    kinds = ["lucky", "smooth-11", "smooth-101", "jitter", "bernoulli"]
    tasks = [(k, m, s) for k in kinds for m in (0, 1) for s in ((0,) if (k == "lucky" and m == 0) else (0, 1))]
    if len(sys.argv) > 1 and sys.argv[1] == "check":
        for k in kinds:
            st = make_steps(k)
            base = make_steps("lucky")
            print(k, len(st), st[:12], "len ratio vs lucky", round(len(st) / len(base), 4))
        sys.exit()
    with ProcessPoolExecutor(max_workers=12) as pool:
        res = list(pool.map(task, tasks))
    print(f"({time.time() - t0:.0f}s) N = 1e8, stats on [1e7, 1e8]. Step-list variance ratio at L = 100/1000/10000 "
          "(in [1e5, 2e6])")
    Ls = [r for r in res if "error" not in r[3]][0][3]["L"]
    idx = [int(np.argmin(abs(Ls - w))) for w in (1000, 10000, 100000)]
    print(f"{'steps':<12}{'grids':<10}{'seed':>5}{'#steps':>9}{'steps r(100,1e3,1e4)':>24}"
          + "".join(f"{'L=' + str(Ls[i]):>10}" for i in idx) + f"{'rep10':>8}")
    for kind, mode, seed, o, extra in res:
        if "error" in o:
            print(kind, mode, seed, o); continue
        n, sr = extra
        print(f"{kind:<12}{('coherent' if mode == 0 else 'random'):<10}{seed:>5}{n:>9}"
              f"{'  '.join(f'{v:.3f}' for v in sr):>24}" + "".join(f"{o['ratio'][i]:>10.3f}" for i in idx)
              + f"{o['rep10']:>8.4f}")
