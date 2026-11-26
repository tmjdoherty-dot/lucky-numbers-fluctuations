"""P18: is lucky's exponent a fossil of its first steps? Self-referential same-start sieve on the odds where the first
K steps are forced and every later step is the value of the current i-th survivor (lucky's rule)."""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
import time
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from numba import njit
from sieves import _bit_add, _bit_build, _bit_kth, tree_total
from p7_error import fit_resid

NMAX = 10**9


@njit(cache=True)
def selfref(n_max, forced):
    m = (n_max + 1) // 2
    tree = _bit_build(m)
    alive = np.ones(m + 1, dtype=np.bool_)
    alive[0] = False
    count = m
    i = 2
    while True:
        if i - 2 < len(forced):
            k = forced[i - 2]
        else:
            if i > count:
                break
            k = 2 * _bit_kth(tree, m, i) - 1
        i += 1
        if k > count:
            break
        last = (count // k) * k
        r = last
        while r >= k:
            s = _bit_kth(tree, m, r)
            _bit_add(tree, m, s, -1)
            alive[s] = False
            r -= k
        count = tree_total(tree, m)
    out = np.empty(count, dtype=np.int64)
    c = 0
    for s in range(1, m + 1):
        if alive[s]:
            out[c] = 2 * s - 1
            c += 1
    return out


def odd_primes(n):
    out, q = [], 3
    while len(out) < n:
        if all(q % p for p in range(3, int(q**0.5) + 1, 2)):
            out.append(q)
        q += 2
    return out


VARIANTS = {
    "lucky (no forcing)": [],
    "V1 primes x20": odd_primes(20),
    "V2 odds 3..101": list(range(3, 102, 2)),
    "V3 lucky minus 7": [3, 9, 13, 15, 21, 25, 31, 33, 37, 43, 49, 51, 63, 67, 69, 73, 75, 79, 87, 93],
}


def run(name):
    t0 = time.time()
    seq = selfref(NMAX, np.array(VARIANTS[name], dtype=np.int64))
    grid = np.arange(1000, NMAX + 1, 1000, dtype=np.int64)
    C = np.searchsorted(seq, grid, side="right")
    rms = []
    for X in (10**5, 10**6, 10**7, 10**8, 10**9):
        _, r = fit_resid(grid, C, X // 10, X)
        rms.append(np.sqrt(np.mean(r**2)))
    return name, seq[:12], len(seq), rms, time.time() - t0


if __name__ == "__main__":
    t0 = time.time()
    selfref(1000, np.array([3, 7], dtype=np.int64)); selfref(1000, np.zeros(0, dtype=np.int64))
    with ProcessPoolExecutor(max_workers=4) as pool:
        res = list(pool.map(run, list(VARIANTS)))
    import sieves
    assert np.array_equal(selfref(10**7, np.zeros(0, dtype=np.int64)), sieves.lucky(10**7)), "unforced != lucky"
    print(f"({time.time() - t0:.0f}s) unforced reproduces lucky to 1e7: True")
    print(f"{'variant':<20}{'first terms':<44}{'C(1e9)':>10}  rms E per decade 1e5..1e9      decade slopes")
    for name, head, n, rms, t in res:
        sl = [np.log(rms[i + 1] / rms[i]) / np.log(10) for i in range(4)]
        print(f"{name:<20}{str(list(head))[:42]:<44}{n:>10}  " + " ".join(f"{v:6.1f}" for v in rms)
              + "   " + " ".join(f"{v:.2f}" for v in sl))
