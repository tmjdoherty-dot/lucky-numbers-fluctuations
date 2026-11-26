"""U7: checks on the lucky-number results.
  (a) reversed conspiracy vs two different nulls: A = independent Bernoulli on the same mod-6 support
      and local density; B = Hawkins random sieve on the same support, tuned and thinned to the same density
  (b) number variance vs window size L (25 sizes), N up to 1e9; primes checked against Montgomery-Soundararajan
  (c) next step #1: is positional deletion always hyperuniform-like? positional variants vs Hawkins"""
import os

os.environ.setdefault("OMP_NUM_THREADS", "1")

import math
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np

import sieves

B_MS = 1 - 0.5772156649 - math.log(2 * math.pi)


def match_density(seq, ref, n_max, seed, block=None):
    """Thin seq at random so its local density matches ref (blockwise); never adds points."""
    block = block or max(n_max // 2000, 1000)
    rng = np.random.default_rng(seed)
    edges = np.arange(0, n_max + block + 1, block)
    want, _ = np.histogram(ref, bins=edges)
    have, _ = np.histogram(seq, bins=edges)
    p = np.where(have > 0, np.minimum(want / np.maximum(have, 1), 1.0), 0)
    return seq[rng.random(len(seq)) < p[seq // block]]


def bernoulli_support(ref, n_max, mod, residues, seed, block=None):
    block = block or max(n_max // 2000, 1000)
    rng = np.random.default_rng(seed)
    out = []
    for s in range(0, n_max, block):
        e = min(s + block, n_max + 1)
        n = np.arange(s, e)
        n = n[np.isin(n % mod, residues)]
        want = np.count_nonzero((ref >= s) & (ref < e)) if False else None
        out.append(n)
    cand = np.concatenate(out)
    edges = np.arange(0, n_max + block + 1, block)
    want, _ = np.histogram(ref, bins=edges)
    have, _ = np.histogram(cand, bins=edges)
    p = np.where(have > 0, want / np.maximum(have, 1), 0)
    return cand[rng.random(len(cand)) < p[cand // block]]


def stats(seq, n_max):
    lo = n_max // 10
    s = seq[(seq >= lo) & (seq < n_max)]
    g = np.diff(s).astype(float)
    out = {"n": len(s)}
    for m in (10, 3):
        r = s % m
        out[f"rep{m}"] = float((r[:-1] == r[1:]).mean())
    out["corr1"] = float(np.corrcoef(g[:-1], g[1:])[0, 1])
    Ls = np.unique(np.logspace(1, math.log10(n_max / 1000), 25).astype(np.int64))
    ratios = []
    for L in Ls:
        c = np.bincount((s - lo) // L)[: (n_max - lo) // L]
        k = 41
        trend = np.convolve(c, np.ones(k) / k, mode="valid")
        d = c[k // 2: -(k // 2)] - trend
        ratios.append(float(d.var() / trend.mean()))
    out["L"] = Ls
    out["ratio"] = np.array(ratios)
    out["X"] = math.sqrt(lo * n_max)
    return out


def task(args):
    name, kind, n_max, seed = args
    t0 = time.time()
    if kind == "lucky":
        seq = sieves.lucky(n_max)
    elif kind == "primes":
        seq = sieves.primes(n_max)
    elif kind == "nullA_lucky":
        ref = sieves.lucky(n_max)
        seq = bernoulli_support(ref, n_max, 6, [1, 3], seed)
    elif kind == "nullB_lucky":
        ref = sieves.lucky(n_max)
        raw = sieves.hawkins(n_max, 6, np.array([1, 3]), seed, 0.8)
        seq = match_density(raw, ref, n_max, seed)
    elif kind == "nullB_primes":
        ref = sieves.primes(n_max)
        raw = sieves.hawkins(n_max, 30, np.array([1, 7, 11, 13, 17, 19, 23, 29]), seed, 0.9)
        seq = match_density(raw, ref, n_max, seed)
    elif kind == "lucky_random_phase":
        seq = sieves.lucky_random_phase(n_max, seed)
    elif kind == "positional_hawkins_steps":
        steps = sieves.hawkins(n_max // 10, 1, np.array([0]), seed, 1.0)
        steps = steps[steps >= 3]
        seq = sieves.positional_with_steps(n_max, steps)
    elif kind == "positional_odd_steps":
        seq = sieves.positional_with_steps(n_max, np.arange(3, n_max // 50, 2))
    elif kind == "hawkins_plain":
        seq = sieves.hawkins(n_max, 1, np.array([0]), seed, 1.0)
    else:
        raise ValueError(kind)
    seq = np.asarray(seq, dtype=np.int64)
    bad = int(((seq < 1) | (seq > n_max)).sum()) + int((np.diff(seq) <= 0).sum())
    if bad:
        return name, n_max, seed, {"error": f"{bad} bad entries, max {seq.max()}, len {len(seq)}"}, time.time() - t0
    return name, n_max, seed, stats(seq, n_max), time.time() - t0


if __name__ == "__main__":
    t0 = time.time()
    big = [("lucky", "lucky", 10**9, 0), ("primes", "primes", 10**9, 0)]
    mid = [("lucky", "lucky", 10**8, 0), ("primes", "primes", 10**8, 0)]
    mid += [("null A (Bernoulli)", "nullA_lucky", 10**8, s) for s in range(4)]
    mid += [("null B (Hawkins)", "nullB_lucky", 10**8, s) for s in range(4)]
    mid += [("primes null B (Hawkins)", "nullB_primes", 10**8, s) for s in range(2)]
    mid += [("pos: lucky steps, random phase", "lucky_random_phase", 10**8, s) for s in range(2)]
    mid += [("pos: Hawkins-sequence steps", "positional_hawkins_steps", 10**8, s) for s in range(2)]
    mid += [("pos: odd steps 3,5,7,...", "positional_odd_steps", 10**8, 0)]
    mid += [("Hawkins (not positional)", "hawkins_plain", 10**8, s) for s in range(2)]
    with ProcessPoolExecutor(max_workers=12) as pool:
        res = list(pool.map(task, big + mid))
    print(f"({time.time() - t0:.0f}s)  per-task seconds: " + ", ".join(f"{r[0][:12]}@{r[1]:.0e} {r[4]:.0f}" for r in res[:4]))
    errs = [r for r in res if "error" in r[3]]
    for r in errs:
        print(f"   ERROR in {r[0]} (N={r[1]:.0e}, seed {r[2]}): {r[3]['error']}")
    res = [r for r in res if "error" not in r[3]]

    def agg(name, n_max):
        rs = [r[3] for r in res if r[0] == name and r[1] == n_max]
        return rs

    print("\n(a) REVERSED CONSPIRACY at N = 1e8 (statistics on [1e7, 1e8])")
    real = agg("lucky", 10**8)[0]
    for null in ("null A (Bernoulli)", "null B (Hawkins)"):
        rs = agg(null, 10**8)
        line = f"   {null:<22}"
        for key in ("rep10", "rep3", "corr1"):
            v = np.array([r[key] for r in rs])
            z = (real[key] - v.mean()) / max(v.std(ddof=1), 1e-12)
            line += f"  {key}: lucky {real[key]:.4f} vs {v.mean():.4f}±{v.std(ddof=1):.4f} (z={z:+.0f})"
        print(line)
    preal = agg("primes", 10**8)[0]
    rs = agg("primes null B (Hawkins)", 10**8)
    print("   primes vs Hawkins null B: " + "  ".join(
        f"{k}: {preal[k]:.4f} vs {np.mean([r[k] for r in rs]):.4f}" for k in ("rep10", "rep3", "corr1")))
    print(f"   lucky at N=1e9 (on [1e8,1e9]): rep10 {agg('lucky', 10**9)[0]['rep10']:.4f}, rep3 {agg('lucky', 10**9)[0]['rep3']:.4f}, corr1 {agg('lucky', 10**9)[0]['corr1']:+.4f}")

    print("\n(b) NUMBER VARIANCE / MEAN vs window L (Poisson = 1)")
    for n_max in (10**9, 10**8):
        print(f"   N = {n_max:.0e}")
        names = ["primes", "lucky"] if n_max == 10**9 else [
            "primes", "lucky", "null A (Bernoulli)", "null B (Hawkins)", "pos: lucky steps, random phase",
            "pos: Hawkins-sequence steps", "pos: odd steps 3,5,7,...", "Hawkins (not positional)"]
        Ls = agg("lucky", n_max)[0]["L"]
        show = [0, 4, 8, 12, 16, 20, len(Ls) - 1]
        print(f"   {'L':<32}" + "".join(f"{Ls[i]:>10}" for i in show) + f"{'log slope':>11}{'power exp':>11}")
        for name in names:
            rs = agg(name, n_max)
            r = np.mean([x["ratio"] for x in rs], axis=0)
            lnL = np.log(Ls.astype(float))
            fit = slice(2, len(Ls) - 2)
            slope = np.polyfit(lnL[fit], r[fit], 1)[0]
            pexp = np.polyfit(lnL[fit], np.log(r[fit]), 1)[0]
            print(f"   {name:<32}" + "".join(f"{r[i]:>10.3f}" for i in show) + f"{slope:>11.4f}{pexp:>11.3f}")
        X = agg("primes", n_max)[0]["X"]
        ms = [(math.log(X / L) + B_MS) / math.log(X) for L in Ls]
        print(f"   {'Montgomery-Soundararajan (primes)':<32}" + "".join(f"{ms[i]:>10.3f}" for i in show)
              + f"{-1 / math.log(X):>11.4f}")
