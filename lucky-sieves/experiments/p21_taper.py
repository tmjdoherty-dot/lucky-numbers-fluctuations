"""P21: is the low-height overshoot of the designed-list map f_x(h) an artifact of the noise taper?
Same as P17 but the designed noise is switched on fully from y = taper (1e4 in P17; here 1e3 and 1e5)."""
import os
os.environ.setdefault("NUMBA_NUM_THREADS", "12")
import time
import numpy as np
import sieves
from p14_pointwise import decompose, resid
from p15_decades import grid
from p17_designed import smooth_S0, YMAX, DECS


def designed_steps_t(S0, luck, h, seed, taper, amp_at_1e5=5.0):
    rng = np.random.default_rng(seed)
    b = [3.0]
    while b[-1] < YMAX:
        y = b[-1]; b.append(y + max(1.0, 0.04 * y / np.log(max(y, 3))))
    b = np.array(b); Z = rng.standard_normal(len(b))
    y = np.arange(3, YMAX + 1, 2, dtype=np.int64); yf = y.astype(float)
    D = amp_at_1e5 / 1e5**h * yf**h * np.minimum(1.0, yf / taper) * np.interp(yf, b, Z)
    fl = np.floor(S0(y) + D)
    st = y[1:][np.diff(fl) > 0]
    st = np.concatenate([luck[1:51], st[st > luck[50]]])
    return np.unique(st)


if __name__ == "__main__":
    t0 = time.time()
    luck = sieves.lucky(10**8).astype(np.int64)
    S0 = smooth_S0(luck)
    decompose(np.array([1000, 2000], dtype=np.int64), luck[1:20], 1)
    print("decade slopes of the sieve error (1e5..1e9); list's own exponent on 1e4..1e7")
    for taper in (1e3, 1e4, 1e5):
        for h in (0.2, 1 / 3, 0.4, 0.5):
            st = designed_steps_t(S0, luck, h, 1, taper)
            st = st[st <= YMAX]
            lx = [grid(10**e, 10**(e + 1)) for e in range(4, 7)]
            lrms = [resid(g.astype(float), np.searchsorted(st, g, side="right").astype(float)).std() for g in lx]
            hl = np.polyfit(np.log([10**4.5, 10**5.5, 10**6.5]), np.log(lrms), 1)[0]
            rms = []
            for lo, hi in DECS:
                xs = grid(lo, hi)
                rms.append(resid(xs.astype(float), decompose(xs, st.astype(np.int64), 1)[:, 0].astype(float)).std())
            sl = [np.log(rms[i + 1] / rms[i]) / np.log(10) for i in range(3)]
            print(f"taper {taper:.0e}  h={h:.2f}  list exp {hl:+.2f}  sieve slopes " + " ".join(f"{v:.2f}" for v in sl), flush=True)
    print(f"({time.time() - t0:.0f}s)")
