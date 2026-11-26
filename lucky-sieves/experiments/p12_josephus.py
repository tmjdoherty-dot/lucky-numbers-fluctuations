"""P12: Flavius Josephus sieve (steps 2, 3, 4, ... from rank k; on the odds = steps 3, 4, 5, ...).
(1) coherent vs random vs delayed offsets: counting error growth (local fits per decade) and number variance at matched
    mean count mu; (2) out-of-sample test of the P13 fixed-point chain: step list = integers, so step-list count noise
    over an interval of length lam is f(1-f)/lam (f = frac(lam)); no lucky input."""
import os

os.environ.setdefault("OMP_NUM_THREADS", "1")
import math
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np

import hybrid

NMAX = 10**9
STEP = 1000
GRID = np.arange(STEP, NMAX + 1, STEP, dtype=np.int64)
JSTEPS = np.arange(3, 2 * 10**6, dtype=np.int64)
OEIS = [1, 3, 7, 13, 19, 27, 39, 49, 63, 79, 91, 109, 133, 147, 181, 207, 223, 253, 289, 307]


def run(mode):
    t0 = time.time()
    seq = hybrid.positional_mixed(NMAX, JSTEPS, 10**9, mode, mode, 5)
    return mode, seq, time.time() - t0


def fit_resid(x, C, lo, hi):
    sel = (x >= lo) & (x <= hi)
    xs = x[sel].astype(float)
    A = np.stack([np.sqrt(xs), xs**0.25, np.ones_like(xs), xs**-0.25], 1)
    sc = np.abs(A).max(0)
    coef, *_ = np.linalg.lstsq(A / sc, C[sel].astype(float), rcond=None)
    return xs, C[sel] - (A / sc) @ coef


def detr_ratio(seq, lo, hi, L):
    nb = int((hi - lo) // L)
    c = np.bincount(((seq[(seq >= lo) & (seq < lo + nb * L)] - lo) // L).astype(np.int64), minlength=nb)[:nb].astype(float)
    tr = np.convolve(c, np.ones(41) / 41, mode="valid")
    d = c[20:-20] - tr
    return d.var() / tr.mean(), tr.mean(), nb


if __name__ == "__main__":
    t0 = time.time()
    hybrid.positional_mixed(1000, JSTEPS[:5], 1, 0, 0, 0)
    with ProcessPoolExecutor(max_workers=3) as pool:
        res = {m: (s, t) for m, s, t in pool.map(run, [0, 1, 2])}
    names = {0: "coherent (Josephus)", 1: "random offsets", 2: "delayed offsets"}
    coh = res[0][0]
    assert list(coh[:20]) == OEIS, coh[:20]
    print(f"({time.time() - t0:.0f}s) Josephus coherent matches OEIS A000960 (first 20): True; count to 1e9 = {len(coh)} "
          f"(2 sqrt(x/pi) = {2 * math.sqrt(1e9 / math.pi):.0f})")
    print("\n(1) rms counting error on [X/10, X] (local fit a sqrt x + b x^1/4 + c + d x^-1/4)")
    Xs = [10**6, 10**7, 10**8, 10**9]
    for m in (0, 1, 2):
        seq = res[m][0]
        C = np.searchsorted(seq, GRID, side="right")
        rms = []
        for X in Xs:
            _, r = fit_resid(GRID, C, X // 10, X)
            rms.append(np.sqrt(np.mean(r**2)))
        e = np.polyfit(np.log(Xs), np.log(rms), 1)[0]
        print(f"  {names[m]:<22}" + "".join(f"{v:>8.2f}" for v in rms) + f"   exponent {e:.2f}  (x^(1/6) bound -> 0.167)")
    print("\n(2) number variance / mean on [1e8, 1e9] at matched mean count (41-window detrend)")
    dens = 1 / math.sqrt(math.pi * 4e8)
    print(f"  {'':<22}" + "".join(f"{'mu~' + str(mu):>10}" for mu in (1, 3, 10, 30)))
    for m in (0, 1, 2):
        row = ""
        for mu in (1, 3, 10, 30):
            r, mean, nb = detr_ratio(res[m][0], 10**8, 10**9, int(mu / dens))
            row += f"{r:>10.3f}"
        print(f"  {names[m]:<22}" + row)
    print(f"  (lucky at mu ~ 1/3/10/30 on [1e8,1e9]: ~0.84 (L=10, mu 0.5) ... see U7; matched-mu values below)")
    # (3) fixed-point chain predictions (no lucky input)
    from p13_fixedpoint import LG, HG, chain
    lam = np.exp(LG)
    f = lam - np.floor(lam)
    rint = np.where(lam >= 1, f * (1 - f) / lam, 1 - lam)  # integers: count in an interval of length lam
    tab = np.repeat(rint[:, None], len(HG), axis=1)
    ones = np.ones_like(tab)
    xs = np.linspace(1.2e8, 9.8e8, 10)
    print("\n(3) fixed-point chain, pooled over [1e8,1e9] (raw ratio; measured above is detrended)")
    for mu in (1, 3, 10, 30):
        L = mu / dens
        pc = sum(chain(x, L, JSTEPS, 1, tab, LG, HG)[1] for x in xs) / sum(chain(x, L, JSTEPS, 1, tab, LG, HG)[0] for x in xs)
        pi = sum(chain(x, L, JSTEPS, 0, ones, LG, HG)[1] for x in xs) / sum(chain(x, L, JSTEPS, 0, ones, LG, HG)[0] for x in xs)
        print(f"  mu ~ {mu:>3}: coherent prediction {pc:.3f}   independent-offset prediction {pi:.3f}")
    print(f"({time.time() - t0:.0f}s total)")
