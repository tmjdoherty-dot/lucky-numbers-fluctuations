"""P16: what sets m*? Per decade 1e5..1e10 (9000 points), individual pieces m <= 1024 + rest.
 (a) m*_ps: smallest K with rms(sum_{m<=K} e_m) >= rms(E); m*_eff as in P15; block-bootstrap CIs; fit vs ln x
 (b) R = sum Var(pieces)/Var(E) with CI; fits R = 1 + a x^-b vs R = c + a x^-b
 (c) corr(e_m, S_low) by octave for m > m*: where the anticorrelation sits, vs sqrt(rank) and (ln x)^2"""
import os
os.environ.setdefault("NUMBA_NUM_THREADS", "12")
import sys, time
import numpy as np
import sieves
from p14_pointwise import decompose, resid
from p15_decades import grid, DECADES

M = 1024
NBOOT, BLOCK = 200, 200


def stats_from(e, E, idx):
    """e: pieces (M+1, n) incl rest as last row; E: (n,). idx: rows (sample indices)."""
    ee = e[:, idx]; EE = E[idx]
    vE = EE.var()
    part = np.cumsum(ee[:M], axis=0)
    rp = part.std(axis=1)
    K_ps = int(np.argmax(rp >= np.sqrt(vE))) + 1 if rp.max() >= np.sqrt(vE) else np.nan
    v = ee.var(axis=1)
    cum = np.cumsum(v[:M])
    K_eff = int(np.argmax(cum >= vE)) + 1 if cum[-1] >= vE else np.nan
    return K_ps, K_eff, v.sum() / vE, np.sqrt(vE)


if __name__ == "__main__":
    t0 = time.time()
    steps = sieves.lucky(45 * 10**7)[1:].astype(np.int64)
    decompose(np.array([1000, 2000], dtype=np.int64), steps[:10], M)
    if len(sys.argv) > 1 and sys.argv[1] == "bench":
        xs = grid(10**9, 10**10)[::100]; t1 = time.time(); decompose(xs, steps, M); print(f"bench {len(xs)}: {time.time()-t1:.1f}s"); sys.exit()
    rng = np.random.default_rng(0)
    rows = []
    for lo, hi in DECADES:
        t1 = time.time()
        xs = grid(lo, hi); J = decompose(xs, steps, M)
        assert np.array_equal(xs // 2 - J[:, 1:].sum(1), J[:, 0])
        x = xs.astype(float)
        E = resid(x, J[:, 0].astype(float))
        e = np.array([resid(x, J[:, m].astype(float)) for m in range(1, M + 2)])
        n = len(E); nb = n // BLOCK
        full = stats_from(e, E, np.arange(n))
        boot = []
        for _ in range(NBOOT):
            b = rng.integers(0, nb, nb)
            idx = (b[:, None] * BLOCK + np.arange(BLOCK)[None, :]).ravel()
            boot.append(stats_from(e, E, idx))
        boot = np.array(boot, dtype=float)
        # (c) where the anticorrelation sits: corr of octave sums beyond K_ps with S_low = sum_{m<=K_ps} e_m
        Kps = full[0] if not np.isnan(full[0]) else M
        S_low = e[: int(Kps)].sum(0)
        rank = J[:, 0].mean()
        octs = []
        b = int(Kps)
        while b < M:
            hi_b = min(2 * b, M)
            octs.append((b + 1, hi_b, np.corrcoef(e[b:hi_b].sum(0), S_low)[0, 1], e[b:hi_b].sum(0).std()))
            b = hi_b
        octs.append((M + 1, -1, np.corrcoef(e[M], S_low)[0, 1], e[M].std()))
        lnx = np.log(np.sqrt(lo * hi))
        rows.append((lnx, full, boot, rank, octs))
        q = lambda c: np.nanpercentile(boot[:, c], [16, 84])
        print(f"[{lo:.0e},{hi:.0e}] rms E {full[3]:.1f}  m*_ps {full[0]} [{q(0)[0]:.0f},{q(0)[1]:.0f}]  "
              f"m*_eff {full[1]} [{q(1)[0]:.0f},{q(1)[1]:.0f}]  R {full[2]:.2f} [{q(2)[0]:.2f},{q(2)[1]:.2f}]  "
              f"sqrt(rank) {np.sqrt(rank):.0f}  (ln x)^2 {lnx**2:.0f}  ({time.time()-t1:.0f}s)", flush=True)
        print("   corr(octave sum beyond m*, S_low): " + "  ".join(
            f"m{a}-{b if b > 0 else 'inf'}:{c:+.2f}(rms {s:.0f})" for a, b, c, s in octs))
    # fits
    lnx = np.array([r[0] for r in rows]); L = np.log(lnx)
    for col, name in ((0, "m*_ps"), (1, "m*_eff")):
        y = np.log([r[1][col] for r in rows])
        sd = np.array([np.nanstd(np.log(r[2][:, col])) for r in rows])
        w = 1 / np.maximum(sd, 1e-3) ** 2
        A = np.stack([L, np.ones_like(L)], 1)
        cov = np.linalg.inv(A.T @ (A * w[:, None])); g, c0 = cov @ (A.T @ (w * y))
        chi2_free = np.sum(w * (y - (g * L + c0)) ** 2)
        c2 = np.sum(w * (y - 2 * L)) / np.sum(w); chi2_2 = np.sum(w * (y - 2 * L - c2) ** 2)
        print(f"\n{name}: gamma = {g:.2f} +- {np.sqrt(cov[0, 0]):.2f}  (chi2 free {chi2_free:.1f} on 3 dof; forced gamma=2: chi2 {chi2_2:.1f} on 4 dof)"
              f"  -> beta = gamma/(2(1+gamma)) = {g / (2 * (1 + g)):.3f}  (gamma=2 -> 1/3)")
    R = np.array([r[1][2] for r in rows]); Rsd = np.array([np.nanstd(r[2][:, 2]) for r in rows])
    from scipy.optimize import curve_fit
    try:
        p1, c1 = curve_fit(lambda t, a, b: 1 + a * np.exp(-b * t), lnx, R, p0=(30, 0.15), sigma=Rsd)
        p2, c2_ = curve_fit(lambda t, c, a, b: c + a * np.exp(-b * t), lnx, R, p0=(1.5, 50, 0.2), sigma=Rsd, maxfev=20000)
        r1 = np.sum(((R - (1 + p1[0] * np.exp(-p1[1] * lnx))) / Rsd) ** 2)
        r2 = np.sum(((R - (p2[0] + p2[1] * np.exp(-p2[2] * lnx))) / Rsd) ** 2)
        print(f"R fits: R = 1 + a x^-b: b = {p1[1]:.3f}, chi2 {r1:.1f}; R = c + a x^-b: c = {p2[0]:.2f} +- {np.sqrt(c2_[0, 0]):.2f}, b = {p2[2]:.3f}, chi2 {r2:.1f}")
    except Exception as ex:
        print("R fit failed:", ex)
    print(f"({time.time() - t0:.0f}s total)")
