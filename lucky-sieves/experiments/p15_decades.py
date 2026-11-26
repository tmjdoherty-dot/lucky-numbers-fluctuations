"""P15: per decade 1e5..1e10, exact pointwise decomposition (9000 points): rms E (local fit), local slopes,
per-m piece variances (m <= 256) and the effective cutoff m*_eff (smallest K with sum_{m<=K} Var e_m >= Var E)."""
import os
os.environ.setdefault("NUMBA_NUM_THREADS", "12")
import sys
import time
import numpy as np
import sieves
from p14_pointwise import decompose, resid

M = 256
DECADES = [(10**e, 10**(e + 1)) for e in range(5, 10)]


def grid(lo, hi, n=9000):
    step = max(2, ((hi - lo) // n) // 2 * 2)
    return np.arange(lo, hi + 1, step, dtype=np.int64)


if __name__ == "__main__":
    t0 = time.time()
    steps = sieves.lucky(45 * 10**7)[1:].astype(np.int64)
    print(f"step list: {len(steps)} lucky numbers <= 4.5e8 ({time.time() - t0:.0f}s)", flush=True)
    decompose(np.array([1000, 2000], dtype=np.int64), steps[:10], M)
    if len(sys.argv) > 1 and sys.argv[1] == "bench":
        xs = grid(10**9, 10**10)[::100]
        t1 = time.time(); decompose(xs, steps, M); print(f"bench 1e10 decade, {len(xs)} pts: {time.time() - t1:.1f}s"); sys.exit()
    luck = np.concatenate([[1], steps])
    out = []
    for lo, hi in DECADES:
        t1 = time.time()
        xs = grid(lo, hi)
        J = decompose(xs, steps, M)
        ok = xs <= luck[-1]
        assert np.array_equal(J[ok, 0], np.searchsorted(luck, xs[ok], side="right")), "recursion != lucky"
        assert np.array_equal(xs // 2 - J[:, 1:].sum(1), J[:, 0])
        x = xs.astype(float)
        E = resid(x, J[:, 0].astype(float))
        half = x < np.sqrt(lo * hi)
        v = np.array([resid(x, J[:, m].astype(float)).var() for m in range(1, M + 2)])
        cum = np.cumsum(v[:M])
        K = int(np.argmax(cum >= E.var())) + 1 if cum[-1] >= E.var() else None
        out.append((lo, hi, E.std(), E[half].std(), E[~half].std(), K, v, v.sum() / E.var()))
        print(f"[{lo:.0e},{hi:.0e}] rms E {E.std():7.2f} (halves {E[half].std():.2f}, {E[~half].std():.2f})  "
              f"m*_eff {K}  sumVar/VarE {v.sum() / E.var():.2f}  rms e_1 {np.sqrt(v[0]):.2f}  ({time.time() - t1:.0f}s)", flush=True)
    print("\nlocal slopes d ln rms(E) / d ln x:")
    r = [o[2] for o in out]
    print("  decade-to-decade: " + "  ".join(f"{np.log(r[i + 1] / r[i]) / np.log(10):.3f}" for i in range(len(r) - 1)))
    hv = [h for o in out for h in (o[3], o[4])]
    print("  half-decade:      " + "  ".join(f"{np.log(hv[i + 1] / hv[i]) / np.log(10**0.5):.2f}" for i in range(len(hv) - 1)))
    print("\nm*_eff by decade: " + "  ".join(f"{o[0]:.0e}:{o[5]}" for o in out))
    print("Var(e_m) * m^0.6 / Var(e_1) (flat = m^-0.6 law), m = 1,2,4,8,16,32,64,128,256:")
    for o in out:
        v = o[6]
        print(f"  [{o[0]:.0e}] " + " ".join(f"{v[m - 1] * m**0.6 / v[0]:.2f}" for m in (1, 2, 4, 8, 16, 32, 64, 128, 256)))
    np.savez("p15_out.npz", rms=np.array(r), K=np.array([o[5] or -1 for o in out]), v=np.array([o[6] for o in out]))
    print(f"({time.time() - t0:.0f}s total)")
