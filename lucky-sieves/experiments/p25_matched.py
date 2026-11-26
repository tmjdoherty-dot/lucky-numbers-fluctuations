"""P25: (1) the designed-list map with list exponents measured at MATCHED heights (sieve decade [10^e, 10^(e+1)] is fed
by list heights ~ [10^e, 10^(e+1)] / ln x), fixed point h*(x) per decade pair vs the universal self-referential sieves;
(2) mean-square contraction hypothesis on lucky: cross terms E[(1-lam_m) D_{m+1} e_m] vs E[e_m^2] in the exact recursion."""
import os
os.environ.setdefault("NUMBA_NUM_THREADS", "12")
import time
import numpy as np
import sieves
from p14_pointwise import resid, decompose
from p15_decades import grid
from p17_designed import smooth_S0, YMAX
from p21_taper import designed_steps_t
from p22_map import HS, SEEDS

UNIVERSAL = {0: 0.314, 1: 0.319, 2: 0.358}  # 7-sieve means per decade pair (1e5-6->1e6-7, ->1e7-8, ->1e8-9)


def list_rms_matched(st, e):
    lam = np.log(10 ** (e + 0.5))
    lo, hi = int(10**e / lam), int(min(10 ** (e + 1) / lam, YMAX))
    g = grid(lo, hi)
    return resid(g.astype(float), np.searchsorted(st, g, side="right").astype(float)).std(), np.sqrt(lo * hi)


if __name__ == "__main__":
    t0 = time.time()
    luck = sieves.lucky(10**8).astype(np.int64)
    S0 = smooth_S0(luck)
    import sys
    PART2 = 'part2' in sys.argv
    R = np.load("p22_rows.npy")  # h, seed, hl(1e4-1e7), s1, s2, s3
    hm = np.zeros((len(R), 3))
    for r, (h, sd) in ([] if PART2 else list(zip(range(len(R)), zip(R[:, 0], R[:, 1])))):
        h, sd = sd
        st = designed_steps_t(S0, luck, h, int(sd), 1e3)
        st = st[st <= YMAX]
        vals = [list_rms_matched(st, e) for e in range(5, 9)]
        for p in range(3):
            (r0, c0), (r1, c1) = vals[p], vals[p + 1]
            hm[r, p] = np.log(r1 / r0) / np.log(c1 / c0)
    for r, (h, sd) in []:  # (old loop disabled)
        pass
    if False:
      for r, (h, sd) in enumerate(zip(R[:, 0], R[:, 1])):
        st = designed_steps_t(S0, luck, h, int(sd), 1e3)
        st = st[st <= YMAX]
        vals = [list_rms_matched(st, e) for e in range(5, 9)]
        for p in range(3):
            (r0, c0), (r1, c1) = vals[p], vals[p + 1]
            hm[r, p] = np.log(r1 / r0) / np.log(c1 / c0)
    print(f"matched list exponents computed ({time.time() - t0:.0f}s)")
    rng = np.random.default_rng(0)
    print("decade pair            map slope s [16,84]       fixed point h* [16,84]        universal (7 sieves)")
    labels = ["1e5-6 -> 1e6-7", "1e6-7 -> 1e7-8", "1e7-8 -> 1e8-9"]
    for p in ([] if PART2 else range(3)):
        x, y = hm[:, p], R[:, 3 + p]
        def fit(ix):
            s, a = np.polyfit(x[ix], y[ix], 1); return s, a / (1 - s)
        s0, h0 = fit(np.arange(len(x)))
        bs = np.array([fit(rng.integers(0, len(x), len(x))) for _ in range(2000)])
        print(f"{labels[p]:<22}{s0:.3f} [{np.percentile(bs[:,0],16):.3f},{np.percentile(bs[:,0],84):.3f}]     "
              f"{h0:.3f} [{np.percentile(bs[:,1],16):.3f},{np.percentile(bs[:,1],84):.3f}]          {UNIVERSAL[p]:.3f}")
    # pooled over the last two pairs
    x = hm[:, 1:].ravel(); y = R[:, 4:6].ravel()
    s0, a0 = np.polyfit(x, y, 1) if not PART2 else (0.0, 0.0)
    if not PART2: print(f"pooled last two pairs: s = {s0:.3f}, h* = {a0 / (1 - s0):.3f}  (universal mean of those pairs 0.339)")
    if not PART2: print("  matched vs unmatched list exponent (mean over lists): " + " ".join(f"{hm[:, p].mean():.3f}" for p in range(3))
          + f" vs {R[:, 2].mean():.3f}")

    # (2) mean-square cross terms on lucky, M = 128, 200 points on [1e8, 1e9]
    steps = luck[1:]
    g = steps + np.arange(len(steps))
    Gf = lambda y: np.searchsorted(g, np.floor(y), side="right")
    ys = np.unique(np.logspace(3, np.log10(6e7), 4000).astype(np.int64)).astype(float); u = np.log(ys)
    A = np.stack([ys / u**k for k in range(1, 7)] + [ys, np.ones_like(ys)], 1); sc = np.abs(A).max(0)
    coef, *_ = np.linalg.lstsq(A / sc, Gf(ys).astype(float), rcond=None)
    def Gs(y):
        y = np.atleast_1d(np.asarray(y, float)); uu = np.log(y)
        return (np.stack([y / uu**k for k in range(1, 7)] + [y, np.ones_like(y)], 1) / sc) @ coef
    from p19_theorem_check import fluid_small
    M = 128
    pts = np.linspace(1e8, 1e9, 200).astype(np.int64) // 2 * 2
    Jb = decompose(pts, steps, M)
    tail = np.cumsum(Jb[:, :0:-1], axis=1)[:, ::-1]
    c0 = (pts // 2).astype(float)
    D = np.zeros((len(pts), M + 2)); E2 = np.zeros((len(pts), M + 1)); X = np.zeros((len(pts), M + 1))
    for i in range(len(pts)):
        F, _ = fluid_small(int(c0[i]), steps, M)
        Th = F; T = float(Jb[i, M + 1])
        D[i, M + 1] = T - Th
        for m in range(M, 0, -1):
            T_next = float(tail[i, m]) if m < M else float(Jb[i, M + 1])
            y = (c0[i] - T_next) / m; yh = (c0[i] - Th) / m
            e = float(Gf(y)) - Gs(y)[0]
            dG = Gs(y)[0] - Gs(yh)[0]
            Dn = T_next - Th
            X[i, m] = (Dn + dG) * e          # (1 - lam) D_{m+1} * e_m
            E2[i, m] = e * e
            Th = Th + Gs(yh)[0]
            D[i, m] = (T_next + float(Gf(y))) - Th
    cross = X[:, 1:].mean(0); ee = E2[:, 1:].mean(0)
    print(f"\n(2) lucky, M = {M}, 200 points on [1e8,1e9]: sum_m E[e_m^2] = {ee.sum():.0f}; sum_m 2E[(1-lam)D e] = {2 * cross.sum():.0f}; "
          f"E[D_1^2] = {np.mean(D[:, 1]**2):.0f}, E[D_(M+1)^2] = {np.mean(D[:, M + 1]**2):.0f}")
    print(f"    cross terms <= 0 for {np.mean(cross <= 0) * 100:.0f}% of m; mean-square identity check: "
          f"E[D_1^2] = E[D_(M+1)^2] + sum(E e^2 + 2 cross) + sum(lam terms) -> "
          f"{np.mean(D[:, M + 1]**2) + ee.sum() + 2 * cross.sum():.0f} (upper estimate without lam^2 terms)")
    print(f"({time.time() - t0:.0f}s)")
