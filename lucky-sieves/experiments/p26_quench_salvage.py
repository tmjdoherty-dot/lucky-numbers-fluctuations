"""P26: salvage the quench from below. Same three runs as P23 v2 (control, h=0.5, h=0.15 forced to 1e6), but the error
is measured after a local smooth fit on each TENTH of a decade: smooth bumps on the scale of x (like the density kink at
the handoff) are removed, while E (memory ~0.004x) is kept. Calibrated on the lucky control."""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
import time
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import sieves
from p23_quench import selfref_handoff, Y0, NMAX
from p17_designed import smooth_S0
from p21_taper import designed_steps_t
from p7_error import fit_resid


def subwindow_rms(grid, C, X):
    """rms of residuals after fitting the 5-term smooth form separately on 10 linear sub-windows of [X/10, X]"""
    edges = np.linspace(X / 10, X, 11)
    res = []
    for a, b in zip(edges[:-1], edges[1:]):
        _, r = fit_resid(grid, C, a, b)
        res.append(r)
    return np.sqrt(np.mean(np.concatenate(res) ** 2))


def run(args):
    name, forced = args
    seq = selfref_handoff(NMAX, np.asarray(forced, dtype=np.int64))
    grid = np.arange(1000, NMAX + 1, 1000, dtype=np.int64)
    C = np.searchsorted(seq, grid, side="right")
    full = [np.sqrt(np.mean(fit_resid(grid, C, X // 10, X)[1] ** 2)) for X in (10**6, 10**7, 10**8, 10**9)]
    sub = [subwindow_rms(grid, C, X) for X in (10**6, 10**7, 10**8, 10**9)]
    return name, full, sub


if __name__ == "__main__":
    t0 = time.time()
    luck = sieves.lucky(10**8).astype(np.int64)
    S0 = smooth_S0(luck)
    jobs = [("control (lucky)", luck[1:][luck[1:] <= Y0])]
    for h in (0.5, 0.15):
        st = designed_steps_t(S0, luck, h, 1, 1e3)
        jobs.append((f"forced h={h}", st[st <= Y0]))
    selfref_handoff(1000, np.array([3, 7], dtype=np.int64))
    with ProcessPoolExecutor(max_workers=3) as pool:
        res = list(pool.map(run, jobs))
    print(f"({time.time() - t0:.0f}s) decades [1e5,1e6]..[1e8,1e9]: rms with one fit per decade | with 10 sub-window fits")
    for name, full, sub in res:
        sf = [np.log(full[i + 1] / full[i]) / np.log(10) for i in range(3)]
        ss = [np.log(sub[i + 1] / sub[i]) / np.log(10) for i in range(3)]
        print(f"{name:<18} full " + " ".join(f"{v:7.1f}" for v in full) + "  slopes " + " ".join(f"{v:.3f}" for v in sf)
              + "  | sub " + " ".join(f"{v:6.1f}" for v in sub) + "  slopes " + " ".join(f"{v:.3f}" for v in ss))
