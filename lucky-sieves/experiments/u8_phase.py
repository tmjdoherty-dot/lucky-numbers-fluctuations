"""U8: why does the lucky sieve's own phase add order?
Fix the step list and vary only where each deletion starts. Hypothesis: what matters is that every
step's deletion grid shares a common origin (coherent), not the specific alignment."""
import os

os.environ.setdefault("OMP_NUM_THREADS", "1")

import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np

import sieves
from u7_checks import stats

N = 10**8
PHASES = {0: "aligned: rank k (origin 0)", 3: "first: rank 1 (origin 1)", 4: "constant: rank c0", 5: "rank k-1 (origin -1)",
          2: "half: rank k/2 (no common origin)", 1: "random"}


def step_list(name):
    if name == "lucky":
        return sieves.lucky(N // 10)[1:]
    h = sieves.hawkins(N // 10, 1, np.array([0]), 7, 1.0)
    h = h[h >= 3]
    return h[h % 2 == 1] if name == "hawkins-odd" else h


def task(args):
    steps_name, phase, seed, c0, checksum = args
    t0 = time.time()
    steps = step_list(steps_name)
    if int(steps.sum() % 1_000_000_007) != checksum:
        return steps_name, phase, seed, c0, {"error": "step list checksum mismatch"}, None
    seq = sieves.positional_phase(N, steps, phase, seed, c0)
    bad = int(((seq < 1) | (seq > N)).sum()) + int((np.diff(seq) <= 0).sum())
    if bad:
        return steps_name, phase, seed, c0, {"error": f"{bad} bad entries"}, None
    same = bool(np.array_equal(seq, sieves.lucky(N))) if (steps_name == "lucky" and phase == 0) else None
    return steps_name, phase, seed, c0, stats(seq, N), same


if __name__ == "__main__":
    t0 = time.time()
    # compile everything here first, so the workers only read a finished cache
    sieves.lucky(1000); sieves.positional_phase(1000, np.array([3, 7]), 0); sieves.hawkins(1000, 1, np.array([0]), 0, 1.0)
    sums = {n: int(step_list(n).sum() % 1_000_000_007) for n in ("lucky", "hawkins", "hawkins-odd")}
    tasks = [("lucky", p, 0, 3, sums["lucky"]) for p in (0, 3, 5, 2)]
    tasks += [("lucky", 4, 0, c, sums["lucky"]) for c in (3, 5)]
    tasks += [("lucky", 1, s, 3, sums["lucky"]) for s in (1, 2)]
    for hn in ("hawkins", "hawkins-odd"):
        tasks += [(hn, 0, 0, 3, sums[hn]), (hn, 3, 0, 3, sums[hn])] + [(hn, 1, s, 3, sums[hn]) for s in (1, 2)]
    with ProcessPoolExecutor(max_workers=12) as pool:
        res = list(pool.map(task, tasks))
    print(f"({time.time() - t0:.0f}s)  N = {N:.0e}, statistics on [1e7, 1e8]\n")
    good = [r for r in res if "error" not in r[4]]
    Ls = good[0][4]["L"]
    idx = [int(np.argmin(abs(Ls - w))) for w in (1000, 10000, 100000)]
    print(f"{'steps':<13}{'phase':<36}" + "".join(f"{'L=' + str(Ls[i]):>10}" for i in idx) + f"{'rep10':>9}{'corr1':>9}")
    for steps_name, phase, seed, c0, st, same in res:
        tag = PHASES[phase] + (f" #{seed}" if phase == 1 else "") + (f" = {c0}" if phase == 4 else "")
        if "error" in st:
            print(f"{steps_name:<13}{tag:<36} ERROR: {st['error']}")
            continue
        print(f"{steps_name:<13}{tag:<36}" + "".join(f"{st['ratio'][i]:>10.3f}" for i in idx)
              + f"{st['rep10']:>9.4f}{st['corr1']:>+9.4f}" + (f"   identical to lucky: {same}" if same is not None else ""))
