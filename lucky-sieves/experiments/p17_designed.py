"""P17: the renormalization map h -> f(h). Step lists with a designed counting error D(y) ~ a*y^h*Z(y)
(Z: unit Gaussian process, correlation length 0.04*y/ln y like lucky's E), on top of a smooth fit S0 of lucky's counting
function. Steps = odd integers where floor(S0 + D) increases (first 50 lucky steps kept). Coherent sieve over the odds,
exact rank recursion on 9000 points per decade 1e5..1e9. Measure: the list's own error exponent (should be h) and the
sieve's error exponent f(h)."""
import os
os.environ.setdefault("NUMBA_NUM_THREADS", "12")
import sys, time
import numpy as np
import sieves
from p14_pointwise import decompose, resid
from p15_decades import grid

YMAX = 5 * 10**7
DECS = [(10**e, 10**(e + 1)) for e in range(5, 9)]


def smooth_S0(luck):
    ys = np.unique(np.logspace(1, np.log10(YMAX), 3000).astype(np.int64))
    C = np.searchsorted(luck, ys, side="right").astype(float)
    y = ys.astype(float); u = np.log(y)
    A = np.stack([y / u**k for k in range(1, 7)] + [y, np.ones_like(y)], 1)
    w = 1 / np.sqrt(C)
    sc = np.abs(A).max(0)
    coef, *_ = np.linalg.lstsq((A / sc) * w[:, None], C * w, rcond=None)
    def S0(yy):
        yy = yy.astype(float); uu = np.log(yy)
        B = np.stack([yy / uu**k for k in range(1, 7)] + [yy, np.ones_like(yy)], 1)
        return (B / sc) @ coef
    return S0


def designed_steps(S0, luck, h, seed, amp_at_1e5=5.0):
    rng = np.random.default_rng(seed)
    # cell boundaries with spacing 0.04 y / ln y
    b = [3.0]
    while b[-1] < YMAX:
        y = b[-1]; b.append(y + max(1.0, 0.04 * y / np.log(max(y, 3))))
    b = np.array(b); Z = rng.standard_normal(len(b))
    y = np.arange(3, YMAX + 1, 2, dtype=np.int64)
    yf = y.astype(float)
    a = amp_at_1e5 / (1e5) ** h
    D = a * yf**h * np.minimum(1.0, yf / 1e4) * np.interp(yf, b, Z)
    S = S0(y) + D
    fl = np.floor(S)
    inc = np.diff(fl) > 0
    st = y[1:][inc]
    st = st[st > luck[50]]
    st = np.concatenate([luck[1:51], st])
    return np.unique(st)


def err_exponent(xs_list, counts_list):
    rms = []
    for xs, C in zip(xs_list, counts_list):
        rms.append(resid(xs.astype(float), C.astype(float)).std())
    rms = np.array(rms)
    slopes = np.log(rms[1:] / rms[:-1]) / np.log(10)
    return rms, slopes


if __name__ == "__main__":
    t0 = time.time()
    luck = sieves.lucky(10**8).astype(np.int64)
    S0 = smooth_S0(luck)
    decompose(np.array([1000, 2000], dtype=np.int64), luck[1:20], 1)
    lists = [("lucky", None, None)] + [(f"h={h:.2f} s{sd}", h, sd) for h in (0.0, 0.2, 1 / 3, 0.4, 0.5) for sd in (1, 2)]
    print(f"setup {time.time() - t0:.0f}s", flush=True)
    print(f"{'step list':<14}{'#steps<=5e7':>12} | list's own error: rms @1e5..1e7, exponent | "
          f"sieve error rms per decade 1e5..1e9 | decade slopes | fit slope f(h)")
    for name, h, sd in lists:
        t1 = time.time()
        st = luck[1:] if h is None else designed_steps(S0, luck, h, sd)
        st = st[st <= YMAX]
        # the list's own counting error, decades 1e4..1e7 (local fits)
        lx = [grid(10**e, 10**(e + 1)) for e in range(4, 7)]
        lc = [np.searchsorted(st, g, side="right") for g in lx]
        lrms, _ = err_exponent(lx, lc)
        hl = np.polyfit(np.log([10**4.5, 10**5.5, 10**6.5]), np.log(lrms), 1)[0]
        # the sieve's counting error
        xs_list = [grid(lo, hi) for lo, hi in DECS]
        cnt = [decompose(xs, st.astype(np.int64), 1)[:, 0] for xs in xs_list]
        if h is None:
            assert np.array_equal(cnt[0], np.searchsorted(luck, xs_list[0], side="right"))
        rms, slopes = err_exponent(xs_list, cnt)
        f = np.polyfit(np.log([10**(e + 0.5) for e in range(5, 9)]), np.log(rms), 1)[0]
        print(f"{name:<14}{len(st):>12} | " + " ".join(f"{v:6.1f}" for v in lrms) + f"  -> {hl:+.2f} | "
              + " ".join(f"{v:6.1f}" for v in rms) + " | " + " ".join(f"{v:.2f}" for v in slopes)
              + f" | {f:.3f}   ({time.time() - t1:.0f}s)", flush=True)
    print(f"({time.time() - t0:.0f}s total)")
