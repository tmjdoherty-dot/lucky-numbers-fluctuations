"""P23: quench test of the attractor. Self-referential sieve whose steps up to y0 = 1e6 are forced from a designed list
with exponent h far from the fixed point (0.5 or 0.15, clean taper 1e3); afterwards k_i = current i-th survivor.
If the fixed point attracts, the exponent relaxes back toward ~0.35 in the decades that no longer feel the forcing."""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
import time
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import sieves
from numba import njit
from sieves import _bit_add, _bit_build, _bit_kth, tree_total


@njit(cache=True)
def selfref_handoff(n_max, forced):
    """forced steps first; then k = value of the i-th survivor, where i starts at the first survivor whose value
    exceeds the last forced step (keeps the step sequence increasing: a continuous handoff)"""
    m = (n_max + 1) // 2
    tree = _bit_build(m)
    alive = np.ones(m + 1, dtype=np.bool_)
    alive[0] = False
    count = m
    for k in forced:
        if k > count:
            break
        r = (count // k) * k
        while r >= k:
            s = _bit_kth(tree, m, r); _bit_add(tree, m, s, -1); alive[s] = False; r -= k
        count = tree_total(tree, m)
    last = forced[-1]
    lo, hi = 1, count  # first index with value > last
    while lo < hi:
        mid = (lo + hi) // 2
        if 2 * _bit_kth(tree, m, mid) - 1 > last:
            hi = mid
        else:
            lo = mid + 1
    i = lo
    while i <= count:
        k = 2 * _bit_kth(tree, m, i) - 1
        i += 1
        if k > count:
            break
        r = (count // k) * k
        while r >= k:
            s = _bit_kth(tree, m, r); _bit_add(tree, m, s, -1); alive[s] = False; r -= k
        count = tree_total(tree, m)
    out = np.empty(count, dtype=np.int64)
    c = 0
    for s in range(1, m + 1):
        if alive[s]:
            out[c] = 2 * s - 1; c += 1
    return out


from p7_error import fit_resid
from p17_designed import smooth_S0
from p21_taper import designed_steps_t

Y0 = 10**6
NMAX = 10**9


def run(args):
    name, forced = args
    t0 = time.time()
    seq = selfref_handoff(NMAX, np.asarray(forced, dtype=np.int64))
    grid = np.arange(1000, NMAX + 1, 1000, dtype=np.int64)
    C = np.searchsorted(seq, grid, side="right")
    rms = []
    for X in (10**5, 10**6, 10**7, 10**8, 10**9):
        _, r = fit_resid(grid, C, X // 10, X)
        rms.append(np.sqrt(np.mean(r**2)))
    return name, rms, time.time() - t0


if __name__ == "__main__":
    t0 = time.time()
    luck = sieves.lucky(10**8).astype(np.int64)
    S0 = smooth_S0(luck)
    jobs = []
    jobs.append(("control: lucky steps to 1e6", luck[1:][luck[1:] <= Y0]))
    for h in (0.5, 0.15):
        st = designed_steps_t(S0, luck, h, 1, 1e3)
        jobs.append((f"forced h={h} up to 1e6", st[st <= Y0]))
    selfref_handoff(1000, np.array([3, 7], dtype=np.int64))
    ref = selfref_handoff(10**7, luck[1:51].copy())
    assert np.array_equal(ref, sieves.lucky(10**7)), "handoff with lucky's own first 50 steps != lucky"
    with ProcessPoolExecutor(max_workers=3) as pool:
        res = list(pool.map(run, jobs))
    print(f"({time.time() - t0:.0f}s)  decades 1e5..1e9 (rms E, local fits) and slopes; lucky for reference: 0.31 0.32 0.29 0.36")
    for name, rms, t in res:
        sl = [np.log(rms[i + 1] / rms[i]) / np.log(10) for i in range(4)]
        print(f"{name:<24}" + " ".join(f"{v:7.1f}" for v in rms) + "   slopes " + " ".join(f"{v:.3f}" for v in sl))
