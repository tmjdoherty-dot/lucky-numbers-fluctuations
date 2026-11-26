"""P20 (#36): is the self-referential exponent (~0.35) universal? New self-referential same-start sieves:
  ludic (A003309): integers >= 2; take head k, delete ranks 1, 1+k, 1+2k, ... (head included, recorded as ludic)
  even lucky (A045954): evens, k = i-th survivor (i >= 2), delete ranks k, 2k, ...
  lucky k+1: odds, k = i-th survivor, delete ranks (k+1), 2(k+1), ...
  lucky 1 mod 3: numbers = 1 mod 3, k = i-th survivor, delete ranks k, 2k, ...
Stage 1: generate each sequence to 1e9 (Fenwick). Stage 2: exact pointwise counts on 9000-point grids per decade
1e5..1e10 (needs the sequence only up to its rank at 1e10), validated against stage 1 below 1e9. rms error per decade
(local smooth fit), decade slopes."""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("NUMBA_NUM_THREADS", "12")
import sys, time
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from numba import njit, prange
from sieves import _bit_add, _bit_build, _bit_kth, tree_total
from p14_pointwise import resid
from p15_decades import grid

NGEN = 10**9


@njit(cache=True)
def selfref_general(n_max, a, b, off):
    """base values a*s + b (s = 1..m, all <= n_max); k = value of the i-th survivor (i = 2, 3, ...);
    delete ranks (k+off), 2(k+off), ..."""
    m = (n_max - b) // a
    tree = _bit_build(m)
    alive = np.ones(m + 1, dtype=np.bool_)
    alive[0] = False
    count = m
    i = 2
    while i <= count:
        k = a * _bit_kth(tree, m, i) + b + off
        i += 1
        if k > count:
            break
        r = (count // k) * k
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
            out[c] = a * s + b
            c += 1
    return out


@njit(cache=True)
def ludic(n_max):
    m = n_max - 1  # slot s <-> value s + 1
    tree = _bit_build(m)
    count = m
    heads = np.empty(m + 1, dtype=np.int64)
    h = 0
    heads[h] = 1; h += 1
    while count > 0:
        s0 = _bit_kth(tree, m, 1)
        k = s0 + 1
        if k >= count:  # only the head itself would be deleted from now on: all remaining are ludic
            for s in range(1, m + 1):
                pass
            break
        heads[h] = k; h += 1
        r = 1 + ((count - 1) // k) * k
        while r >= 1:
            s = _bit_kth(tree, m, r)
            _bit_add(tree, m, s, -1)
            r -= k
        count -= (count - 1) // k + 1
    # remaining survivors are ludic too
    rem = np.empty(count, dtype=np.int64)
    c = 0
    # walk the tree: survivors are slots with prefix-sum increments; use kth repeatedly
    for j in range(1, count + 1):
        rem[c] = _bit_kth(tree, m, j) + 1
        c += 1
    out = np.concatenate((heads[:h], rem))
    return np.sort(out)


# ---------- exact pointwise counts ----------
@njit(parallel=True, cache=True)
def count_samestart(xs, steps, a, b, off):
    n = len(xs)
    out = np.zeros(n, dtype=np.int64)
    for i in prange(n):
        c = (xs[i] - b) // a  # base elements <= x
        for k in steps:
            kk = k + off
            if kk > c:
                break
            c -= c // kk
        out[i] = c
    return out


@njit(parallel=True, cache=True)
def count_ludic(xs, steps):
    """steps = ludic numbers >= 2 in order; returns #ludic <= x (including 1)"""
    n = len(xs)
    out = np.zeros(n, dtype=np.int64)
    for i in prange(n):
        c = xs[i] - 1
        L = 1
        for k in steps:
            if c <= 0:
                break
            if (c - 1) // k == 0:
                L += c
                c = 0
                break
            c -= (c - 1) // k + 1
            L += 1
        out[i] = L + c  # (c is 0 here unless steps ran out)
    return out


VARIANTS = {
    "ludic": ("ludic", None),
    "even lucky": ("gen", (2, 0, 0)),
    "lucky k+1": ("gen", (2, -1, 1)),
    "lucky 1 mod 3": ("gen", (3, -2, 0)),
}
OEIS = {"ludic": [1, 2, 3, 5, 7, 11, 13, 17, 23, 25, 29, 37, 41, 43, 47, 53, 61, 67, 71, 77],
        "even lucky": [2, 4, 6, 10, 12, 18, 20, 22, 26, 34, 36, 42, 44, 50, 52, 54, 58, 68, 70, 76]}


def gen(name):
    t0 = time.time()
    kind, p = VARIANTS[name]
    seq = ludic(NGEN) if kind == "ludic" else selfref_general(NGEN, *p)
    np.save(f"p20_{name.replace(' ', '_')}.npy", seq)
    return name, len(seq), list(seq[:20]), time.time() - t0


if __name__ == "__main__":
    t0 = time.time()
    selfref_general(1000, 2, -1, 0); ludic(1000)
    names = list(VARIANTS)
    if not (len(sys.argv) > 1 and sys.argv[1] == "skipgen"):
        with ProcessPoolExecutor(max_workers=4) as pool:
            for name, n, head, t in pool.map(gen, names):
                tag = ("matches OEIS" if head == OEIS[name] else "MISMATCH vs OEIS") if name in OEIS else ""
                print(f"{name:<15} {n} terms <= 1e9 ({t:.0f}s); first {head[:12]} {tag}", flush=True)
    count_samestart(np.array([1000], dtype=np.int64), np.array([3], dtype=np.int64), 2, -1, 0)
    count_ludic(np.array([1000], dtype=np.int64), np.array([2], dtype=np.int64))
    print(f"\n{'sieve':<15}" + "".join(f"{'1e' + str(e) + '-' + str(e + 1):>9}" for e in range(5, 10)) + "   decade slopes")
    for name in names:
        t1 = time.time()
        seq = np.load(f"p20_{name.replace(' ', '_')}.npy")
        kind, p = VARIANTS[name]
        rms = []
        for e in range(5, 10):
            xs = grid(10**e, 10**(e + 1))
            if kind == "ludic":
                C = count_ludic(xs, seq[1:])
            else:
                a, b, off = p
                C = count_samestart(xs, seq[1:], a, b, off)
            ok = xs <= seq[-1]
            assert np.array_equal(C[ok], np.searchsorted(seq, xs[ok], side="right")), f"{name}: recursion != sieve"
            rms.append(resid(xs.astype(float), C.astype(float)).std())
        sl = [np.log(rms[i + 1] / rms[i]) / np.log(10) for i in range(4)]
        print(f"{name:<15}" + "".join(f"{v:>9.1f}" for v in rms) + "   " + " ".join(f"{v:.3f}" for v in sl)
              + f"   ({time.time() - t1:.0f}s)", flush=True)
    print(f"({time.time() - t0:.0f}s total)")
