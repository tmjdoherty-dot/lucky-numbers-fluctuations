"""P11: decompose each window's deletions into (a) small steps (k <= window count) and (b) late steps, labelled by
which deletion of that step hits (m = index of the deletion: rank s + (m-1)k; coherent s = k so it is the m-th multiple).
Exact rank recursion (validated against real lucky counts). Report per-m var/mean, independence across m, and the
small/late covariance. Coherent (lucky) vs delayed-random offsets."""
import sys
import time

import numpy as np

import sieves

N = 10**8
LO = 10**7
MMAX = 24


def detrend(c, k=41):
    tr = np.convolve(c, np.ones(k) / k, mode="valid")
    return c[k // 2: -(k // 2)] - tr, tr


def run(L, mode, seed=1):
    steps = sieves.lucky(N // 10)[1:].astype(np.int64)
    x = np.arange(LO, N + 1, L, dtype=np.int64)
    W = len(x) - 1
    c = x // 2
    total = N // 2
    H = np.zeros((MMAX + 2, W))  # rows 1..MMAX: late hits by deletion index m; row MMAX+1: m > MMAX
    small = np.zeros(W)
    idx = np.arange(W)
    rng = np.random.default_rng(seed)
    for k in steps:
        if k > total:
            break
        s = k if mode == "coherent" else k + rng.integers(k)
        dl = np.where(c >= s, (c - s) // k + 1, 0)  # deletions at ranks <= c
        total -= max(0, (total - s) // k + 1)
        d = np.diff(dl)
        cnt = np.diff(c)
        late = k > cnt
        # small steps: everything they delete
        small[~late] += d[~late]
        # late steps: at most one hit; its deletion index m = dl(b) (number of deletions up to and including it)
        hit = late & (d > 0)
        if hit.any():
            m = np.minimum(dl[1:][hit], MMAX + 1)
            H[m, idx[hit]] += 1
        c = c - dl
    return x, c, H, small


if __name__ == "__main__":
    t0 = time.time()
    L = int(sys.argv[1]) if len(sys.argv) > 1 else 10**4
    luck = sieves.lucky(N)
    for mode in ("coherent", "delayed"):
        x, c, H, small = run(L, mode)
        cnt = np.diff(c)
        if mode == "coherent":
            assert np.array_equal(cnt, np.diff(np.searchsorted(luck, x))), "recursion != lucky"
        dc, tc = detrend(cnt.astype(float))
        mu = tc.mean()
        late_tot = H[1:].sum(0)
        dl_, tl = detrend(late_tot)
        ds, ts = detrend(small)
        print(f"\n{mode}, L = {L}: mean count {mu:.1f}, var/mean {dc.var() / mu:.3f}"
              + ("   (recursion == lucky: True)" if mode == "coherent" else ""))
        rows = []
        for m in range(1, MMAX + 2):
            dm, tm = detrend(H[m])
            rows.append(dm)
            if m <= 8 or m in (12, 16, 24) or m == MMAX + 1:
                lab = f"m={m}" if m <= MMAX else f"m>{MMAX}"
                print(f"  {lab:<7} mean {tm.mean():8.2f}  var/mean {dm.var() / max(tm.mean(), 1e-9):6.3f}")
        rows = np.array(rows)
        sumvar = (rows**2).mean(1).sum()
        print(f"  late total: mean {tl.mean():.1f}, var/mean {dl_.var() / tl.mean():.3f};  "
              f"Var(sum over m) / sum of Var = {dl_.var() / sumvar:.3f}  (1 = independent, <1 = cancel)")
        cov_sl = np.mean(ds * dl_)
        print(f"  small steps: mean {ts.mean():.1f}, var/mean {ds.var() / ts.mean():.4f};  "
              f"corr(small, late) = {cov_sl / np.sqrt(ds.var() * dl_.var()):+.3f}")
        # adjacent-m correlations
        cm = [np.corrcoef(rows[i], rows[i + 1])[0, 1] for i in range(6)]
        print("  corr(H_m, H_m+1), m = 1..6: " + " ".join(f"{v:+.3f}" for v in cm))
        print(f"  check: Var(count) = Var(small + late) -> {np.var(ds + dl_) / mu:.3f} x mean")
    print(f"({time.time() - t0:.0f}s)")
