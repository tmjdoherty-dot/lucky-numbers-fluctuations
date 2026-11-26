"""P28: quench to 1e10 with one bump-insensitive pipeline for all three sieves. Generate each sieve to 4.5e8 (its own
step list), then exact pointwise counts on 9000-point grids per decade 1e5..1e10; rms after one fit per decade and after
10 sub-window fits per decade."""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("NUMBA_NUM_THREADS", "12")
import time
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import sieves
from p23_quench import selfref_handoff, Y0
from p17_designed import smooth_S0
from p21_taper import designed_steps_t
from p14_pointwise import decompose, resid
from p15_decades import grid

NG = 45 * 10**7


def gen(forced):
    return selfref_handoff(NG, np.asarray(forced, dtype=np.int64))


def measures(xs, C):
    full = resid(xs.astype(float), C.astype(float)).std()
    edges = np.linspace(xs[0], xs[-1], 11)
    rs = []
    for a, b in zip(edges[:-1], edges[1:]):
        sel = (xs >= a) & (xs <= b)
        rs.append(resid(xs[sel].astype(float), C[sel].astype(float)))
    return full, np.sqrt(np.mean(np.concatenate(rs) ** 2))


if __name__ == "__main__":
    t0 = time.time()
    luck = sieves.lucky(NG).astype(np.int64)
    S0 = smooth_S0(luck[luck <= 10**8])
    forced = {h: (lambda st: st[st <= Y0])(designed_steps_t(S0, luck[luck <= 10**8], h, 1, 1e3)) for h in (0.15, 0.5)}
    selfref_handoff(1000, np.array([3, 7], dtype=np.int64))
    with ProcessPoolExecutor(max_workers=2) as pool:
        seqs = dict(zip((0.15, 0.5), pool.map(gen, [forced[0.15], forced[0.5]])))
    print(f"generated ({time.time() - t0:.0f}s)", flush=True)
    sieve_steps = {"control (lucky)": luck[1:]}
    for h in (0.15, 0.5):
        f = forced[h]; s = seqs[h]
        sieve_steps[f"quench h={h}"] = np.concatenate([f, s[s > f[-1]]]).astype(np.int64)
    decompose(np.array([1000, 2000], dtype=np.int64), luck[1:20], 1)
    for name, st in sieve_steps.items():
        full, sub = [], []
        for e in range(5, 10):
            xs = grid(10**e, 10**(e + 1))
            C = decompose(xs, st, 1)[:, 0]
            if e <= 7:
                ref = luck if name.startswith("control") else seqs[float(name.split("=")[1])]
                ok = xs <= ref[-1]
                assert np.array_equal(C[ok], np.searchsorted(ref, xs[ok], side="right")), f"{name}: pointwise != sieve"
            a, b = measures(xs, C); full.append(a); sub.append(b)
        sf = [np.log(full[i + 1] / full[i]) / np.log(10) for i in range(4)]
        ss = [np.log(sub[i + 1] / sub[i]) / np.log(10) for i in range(4)]
        print(f"{name:<18} one-fit slopes " + " ".join(f"{v:.3f}" for v in sf) + "  | sub-window slopes "
              + " ".join(f"{v:.3f}" for v in ss) + f"   ({time.time() - t0:.0f}s)", flush=True)
