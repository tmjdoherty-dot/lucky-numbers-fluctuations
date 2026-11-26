"""P3c: (1) does the crossover p* move when deeper sieve steps (13, 15, 21) are included?
(2) which value gaps carry the excess (exact gap distribution of periodic stage + Bernoulli thinning)?"""
import time
from math import gcd

import numpy as np

from p3_sign import positional_stage

t0 = time.time()


def gap_dist(P, res, p, gmax=400):
    """P(gap = g) for consecutive survivors, exact up to truncation at j where (1-p)^j < 1e-15."""
    m = len(res)
    jmax = int(np.ceil(np.log(1e-15) / np.log(1 - p))) if p < 1 else 1
    idx = np.arange(m)
    out = np.zeros(gmax + 1)
    res = np.array(res)
    for j in range(1, jmax + 1):
        g = P * ((idx + j) // m) + res[(idx + j) % m] - res
        w = p * (1 - p) ** (j - 1) / m
        g = g[g <= gmax]
        np.add.at(out, g, w)
    return out


def rep10(P, res, p):
    d = gap_dist(P, res, p, gmax=4000)
    return d[::10].sum()


if __name__ == "__main__":
    stages = {s: positional_stage(list(s), n_periods_check=6) for s in [(3,), (3, 7, 9), (3, 7, 9, 13), (3, 7, 9, 13, 15)]}
    dens = {s: len(r) / P for s, (P, r) in stages.items()}
    print("stage            period  residues  density")
    for s, (P, r) in stages.items():
        print(f"{str(s):<18}{P:>7}{len(r):>9}{dens[s]:>10.5f}")
    rho_true = [0.0660, 0.0572, 0.0496, 0.02, 0.01, 0.005]  # lucky density per integer (1e6, 1e7, 1e8, then far out)
    print("\nrep10 at equal TRUE density rho (keep-prob p = rho / stage density):")
    print("rho      " + "".join(f"{str(s):>20}" for s in stages))
    for rho in rho_true:
        print(f"{rho:<9}" + "".join(f"{rep10(P, r, rho / dens[s]):>20.5f}" for s, (P, r) in stages.items()))
    # crossover in rho for each depth (model vs support null), by bisection on floats
    null = stages[(3,)]
    for s in list(stages)[1:]:
        f = lambda rho: rep10(*stages[s], rho / dens[s]) - rep10(*null, rho / dens[(3,)])
        lo, hi = 0.001, 0.05
        if f(lo) * f(hi) > 0:
            print(f"{s}: no sign change in rho in [{lo},{hi}] (f(lo)={f(lo):+.5f}, f(hi)={f(hi):+.5f})"); continue
        for _ in range(40):
            mid = (lo + hi) / 2
            lo, hi = (mid, hi) if (f(mid) > 0) == (f(lo) > 0) else (lo, mid)
        print(f"depth {s}: crossover at true density rho* = {lo:.5f} -> ln x ~ {0.913 / lo:.0f} (rho ~ 0.913/ln x)")

    # gap decomposition at rho = 0.0496 (x ~ 1e8)
    rho = 0.0496
    dm = gap_dist(*stages[(3, 7, 9)], rho / dens[(3, 7, 9)])
    dn = gap_dist(*null, rho / dens[(3,)])
    print(f"\ngap decomposition at rho = {rho} (x ~ 1e8): excess = model - null, in % of all gaps")
    print("  multiples of 10 (these ARE the repeats):  " + "  ".join(f"{g}:{100 * (dm[g] - dn[g]):+.3f}" for g in range(10, 101, 10)))
    print(f"  total over g = 0 mod 10: {100 * (dm[::10].sum() - dn[::10].sum()):+.3f} pts")
    print("  small gaps: " + "  ".join(f"{g}:{100 * (dm[g] - dn[g]):+.3f}" for g in (2, 4, 6, 8, 12, 14, 16, 18, 24, 36)))
    mean_m = (np.arange(len(dm)) * dm).sum() / dm.sum(); mean_n = (np.arange(len(dn)) * dn).sum() / dn.sum()
    print(f"  mean gap model {mean_m:.3f}, null {mean_n:.3f}")
    # which differences never occur between consecutive elements of S4 (p = 1)?
    P4, r4 = stages[(3, 7, 9)]
    d1 = sorted(set(np.diff(np.array(r4 + [r4[0] + P4]))))
    print(f"\nS4 consecutive differences (p=1): {d1};  support: 2, 4")
    print(f"({time.time() - t0:.1f}s)")
