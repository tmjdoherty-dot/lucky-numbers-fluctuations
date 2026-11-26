"""U2: sieve-depth spectrum. For each statistic, how deep must a random sieve model go before it
matches the real sequence?
  primes: sieve by all primes <= z, then thin at random to the real local density
  lucky:  run Ulam's lucky sieve for only k steps, then thin at random to the real local density
Statistics are measured on n in [1e6, 1e7] only (avoids small-n artifacts)."""
import os

os.environ.setdefault("OMP_NUM_THREADS", "1")

import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np

N = 10_000_000
LO = 1_000_000
BLOCK = 50_000
SEEDS = 4
Z_LIST = [1, 2, 3, 5, 7, 11, 13, 17, 23, 31, 47, 61, 97, 131, 199, 293, 499, 997]
K_LIST = [0, 1, 2, 3, 4, 6, 10, 20, 50, 150, 500, 2000, 10_000]  # lucky sieve steps after removing evens


def primes_upto(n):
    s = np.ones(n + 1, dtype=bool)
    s[:2] = False
    for q in range(2, int(n**0.5) + 1):
        if s[q]:
            s[q * q::q] = False
    return np.nonzero(s)[0]


def lucky_snapshots(n, ks):
    arr = np.arange(1, n + 1, 2)
    snaps = {0: arr.copy()}
    i, step = 1, 0
    while i < len(arr) and arr[i] <= len(arr):
        k = arr[i]
        arr = np.delete(arr, np.s_[k - 1::k])
        i += 1
        step += 1
        if step in ks:
            snaps[step] = arr.copy()
    snaps["full"] = arr
    return snaps


def stats(seq):
    seq = seq[seq >= LO]
    g = np.diff(seq)
    gf = g.astype(float)
    out = {}
    for m in (10, 3, 4, 7):
        r = seq % m
        out[f"rep{m}"] = float((r[:-1] == r[1:]).mean())
    out["corr1"] = float(np.corrcoef(gf[:-1], gf[1:])[0, 1])
    out["corr2"] = float(np.corrcoef(gf[:-2], gf[2:])[0, 1])
    out["gap2"] = float((g == 2).mean())
    out["gaps"] = np.bincount(np.minimum(g, 61), minlength=62)[:62] / len(g)
    return out


def thin(base, real, seed):
    """Keep elements of `base` at random so the local density matches `real` (blocks of BLOCK)."""
    rng = np.random.default_rng(seed)
    edges = np.arange(0, N + BLOCK + 1, BLOCK)
    want, _ = np.histogram(real, bins=edges)
    have, _ = np.histogram(base, bins=edges)
    p = np.where(have > 0, np.minimum(want / np.maximum(have, 1), 1.0), 0)
    pb = p[base // BLOCK]
    return base[rng.random(len(base)) < pb]


def prime_model(task):
    z, seed, real = task
    n = np.arange(N + 1)
    alive = n >= 2
    for q in [q for q in range(2, z + 1) if all(q % r for r in range(2, int(q**0.5) + 1))]:
        alive &= n % q != 0
    return z, seed, stats(thin(np.nonzero(alive)[0], real, seed))


def lucky_pass(_):
    return lucky_snapshots(N, set(K_LIST))


if __name__ == "__main__":
    t0 = time.time()
    P = primes_upto(N)
    with ProcessPoolExecutor(max_workers=12) as pool:
        fut_lucky = pool.submit(lucky_pass, None)
        pres = list(pool.map(prime_model, [(z, s, P) for z in Z_LIST for s in range(SEEDS)]))
        snaps = fut_lucky.result()
    L = snaps["full"]
    print(f"models done ({time.time() - t0:.0f}s)")
    lres = []
    for k in K_LIST:
        if k in snaps:
            for s in range(SEEDS):
                lres.append((k, s, stats(thin(snaps[k], L, s))))
    print(f"lucky thinning done ({time.time() - t0:.0f}s)\n")

    keys = ["rep10", "rep3", "rep4", "rep7", "corr1", "corr2", "gap2"]
    for title, real, res, depths, label in [("PRIMES (sieve by primes <= z)", stats(P), pres, Z_LIST, "z"),
                                            ("LUCKY (lucky sieve stopped after k steps)", stats(L), lres, [k for k in K_LIST if k in snaps], "k")]:
        print(title)
        print(f"   {label:>6}" + "".join(f"{k:>9}" for k in keys))
        print(f"   {'real':>6}" + "".join(f"{real[k]:>9.4f}" for k in keys))
        conv = {}
        rows = {}
        for d in depths:
            vals = {k: np.array([r[k] for (dd, s, r) in res if dd == d]) for k in keys}
            rows[d] = vals
            print(f"   {d:>6}" + "".join(f"{vals[k].mean():>9.4f}" for k in keys))
        # converged depth: smallest depth from which every deeper model is within 3 sd (+ small floor) of real
        print(f"   {'depth':>6}", end="")
        for k in keys:
            ok = [abs(rows[d][k].mean() - real[k]) <= 3 * rows[d][k].std(ddof=1) + 2e-4 for d in depths]
            dep = next((d for i, d in enumerate(depths) if all(ok[i:])), None)
            conv[k] = dep
            print(f"{str(dep):>9}", end="")
        print("\n")
    # which gap sizes drive the lucky last-digit attraction? compare with the shallowest model that has the right mod-6 support
    real = stats(L)
    base = np.mean([r["gaps"] for (k, s, r) in lres if k == 1], axis=0)
    print("LUCKY gap sizes, real vs k=1 model (support 1,3 mod 6), excess in % of all gaps:")
    for g in (2, 4, 6, 8, 10, 12, 14, 18, 20, 24, 30, 36, 40, 42, 48, 60):
        print(f"   gap {g:>2}: real {real['gaps'][g] * 100:6.3f}%  model {base[g] * 100:6.3f}%  excess {(real['gaps'][g] - base[g]) * 100:+.3f}")
    print(f"\n({time.time() - t0:.0f}s total)")
