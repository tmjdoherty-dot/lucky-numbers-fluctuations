"""P22: the clean designed-list map h -> f(h) with error bars (taper 1e3, 8 h values x 4 seeds), its fixed point,
and P24: the same lists with random offsets (start in [k, 2k), fixed per step), whose fixed point should be ~1/2."""
import os
os.environ.setdefault("NUMBA_NUM_THREADS", "12")
import time
import numpy as np
from numba import njit, prange
import sieves
from p14_pointwise import decompose, resid
from p15_decades import grid
from p17_designed import smooth_S0, YMAX, DECS
from p21_taper import designed_steps_t

HS = [0.2, 0.25, 0.3, 1 / 3, 0.36, 0.4, 0.45, 0.5]
SEEDS = [1, 2, 3, 4]


@njit(parallel=True, cache=True)
def count_randoff(xs, steps, offs):
    out = np.zeros(len(xs), dtype=np.int64)
    for i in prange(len(xs)):
        c = xs[i] // 2
        for j in range(len(steps)):
            k = steps[j]
            if k > c:
                break
            s = offs[j]
            if c >= s:
                c -= (c - s) // k + 1
        out[i] = c
    return out


def exponents(st, counter):
    lx = [grid(10**e, 10**(e + 1)) for e in range(4, 7)]
    lrms = [resid(g.astype(float), np.searchsorted(st, g, side="right").astype(float)).std() for g in lx]
    hl = np.polyfit(np.log([10**4.5, 10**5.5, 10**6.5]), np.log(lrms), 1)[0]
    rms = []
    for lo, hi in DECS:
        xs = grid(lo, hi)
        rms.append(resid(xs.astype(float), counter(xs).astype(float)).std())
    sl = [np.log(rms[i + 1] / rms[i]) / np.log(10) for i in range(3)]
    return hl, sl


if __name__ == "__main__":
    t0 = time.time()
    luck = sieves.lucky(10**8).astype(np.int64)
    S0 = smooth_S0(luck)
    decompose(np.array([1000, 2000], dtype=np.int64), luck[1:20], 1)
    count_randoff(np.array([1000], dtype=np.int64), np.array([3], dtype=np.int64), np.array([4], dtype=np.int64))
    rows = []
    for h in HS:
        for sd in SEEDS:
            st = designed_steps_t(S0, luck, h, sd, 1e3)
            st = st[st <= YMAX].astype(np.int64)
            hl, sl = exponents(st, lambda xs: decompose(xs, st, 1)[:, 0])
            rows.append((h, sd, hl, *sl))
            print(f"h={h:.3f} seed {sd}: list exp {hl:.3f}  sieve slopes " + " ".join(f"{v:.3f}" for v in sl), flush=True)
    R = np.array(rows)
    np.save("p22_rows.npy", R)
    rng = np.random.default_rng(0)
    print("\nfixed point h* of f (linear fit f = a + s*h_list), bootstrap over (h, seed) rows:")
    for col, lab in ((5, "top decade (1e7-8 -> 1e8-9)"), (None, "mean of last two slopes")):
        y = R[:, 5] if col else R[:, 4:6].mean(1)
        x = R[:, 2]
        def fit(ix):
            s, a = np.polyfit(x[ix], y[ix], 1); return s, a / (1 - s)
        s0, hs0 = fit(np.arange(len(x)))
        bs = np.array([fit(rng.integers(0, len(x), len(x))) for _ in range(2000)])
        print(f"  {lab}: slope s = {s0:.3f} [{np.percentile(bs[:, 0], 16):.3f}, {np.percentile(bs[:, 0], 84):.3f}],  "
              f"h* = {hs0:.3f} [{np.percentile(bs[:, 1], 16):.3f}, {np.percentile(bs[:, 1], 84):.3f}]")
    print("  universal self-referential sieves, same decade (1e8->1e9): lucky .356 ludic .363 even .371 1mod3 .353 "
          "V1 .36 V2 .35 V3 .35 -> mean 0.358 +- 0.003")
    # P24: random offsets on the same kind of lists
    print("\nP24 random offsets (start uniform in [k, 2k), fixed per step):")
    for h in (0.2, 0.5):
        st = designed_steps_t(S0, luck, h, 1, 1e3)
        st = st[st <= YMAX].astype(np.int64)
        offs = st + np.random.default_rng(7).integers(0, st)
        hl, sl = exponents(st, lambda xs: count_randoff(xs, st, offs))
        print(f"  h={h}: list exp {hl:.3f}  random-offset sieve slopes " + " ".join(f"{v:.3f}" for v in sl), flush=True)
    print(f"({time.time() - t0:.0f}s)")
