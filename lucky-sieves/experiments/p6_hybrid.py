"""P5b + P6: where does the lucky sieve's extra order come from?
Lucky step list fixed (as U8). Coherent grids for the first K steps and delayed-random after (and the reverse).
Also: all-random and all-delayed (P5b). N = 1e8, statistics on [1e7, 1e8] (same stats() as U7/U8)."""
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
KS = [1, 3, 10, 30, 100, 300, 1000, 3000, 10000, 30000, 100000]


def steps_lucky():
    return sieves.lucky(N // 10)[1:].astype(np.int64)


def task(args):
    tag, K, mb, ma, seed, checksum = args
    st = steps_lucky()
    if int(st.sum() % 1_000_000_007) != checksum:
        return tag, K, seed, {"error": "checksum"}
    seq = hybrid.positional_mixed(N, st, K, mb, ma, seed)
    bad = int(((seq < 1) | (seq > N)).sum()) + int((np.diff(seq) <= 0).sum())
    if bad:
        return tag, K, seed, {"error": f"{bad} bad"}
    out = stats(seq, N)
    if tag == "coherent":
        out["same_as_lucky"] = bool(np.array_equal(seq, sieves.lucky(N)))
    return tag, K, seed, out


if __name__ == "__main__":
    t0 = time.time()
    st = steps_lucky()
    hybrid.positional_mixed(1000, st[:5], 2, 0, 2, 0)  # compile in the main process first
    ck = int(st.sum() % 1_000_000_007)
    big = 10**9
    tasks = [("coherent", big, 0, 0, 0, ck)]
    tasks += [("random", 0, 1, 1, s, ck) for s in (1, 2)]
    tasks += [("delayed", 0, 2, 2, s, ck) for s in (1, 2)]
    tasks += [("coh-first-K", K, 0, 2, s, ck) for K in KS for s in (1, 2)]
    tasks += [("delayed-first-K", K, 2, 0, s, ck) for K in KS for s in (1, 2)]
    if len(sys.argv) > 1 and sys.argv[1] == "bench":
        r = task(("delayed", 0, 2, 2, 1, ck))
        print(f"bench one run: {time.time() - t0:.1f}s; {len(tasks)} tasks"); sys.exit()
    with ProcessPoolExecutor(max_workers=12) as pool:
        res = list(pool.map(task, tasks))
    print(f"({time.time() - t0:.0f}s) N = 1e8, statistics on [1e7, 1e8]; lucky step list, k_K = step size at index K")
    Ls = [r for r in res if "error" not in r[3]][0][3]["L"]
    idx = [int(np.argmin(abs(Ls - w))) for w in (1000, 10000, 100000)]
    print(f"{'variant':<17}{'K':>7}{'k_K':>8}{'seed':>5}" + "".join(f"{'L=' + str(Ls[i]):>10}" for i in idx)
          + f"{'rep10':>8}{'corr1':>9}")
    for tag, K, seed, o in res:
        kK = int(st[K]) if K < len(st) else -1
        if "error" in o:
            print(f"{tag:<17}{K:>7} ERROR {o['error']}"); continue
        extra = f"   identical to lucky: {o['same_as_lucky']}" if "same_as_lucky" in o else ""
        print(f"{tag:<17}{K:>7}{kK:>8}{seed:>5}" + "".join(f"{o['ratio'][i]:>10.3f}" for i in idx)
              + f"{o['rep10']:>8.4f}{o['corr1']:>+9.4f}{extra}")
