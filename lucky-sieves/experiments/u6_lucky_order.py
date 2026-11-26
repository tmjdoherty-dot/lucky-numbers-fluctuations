"""U6: do lucky numbers hide long-range order (like primes' dense Bragg peaks)?
  1. Bragg weight at k = a/q: B(q) = sum over a coprime-ish of |mean_j exp(2 pi i a x_j / q)|^2 (residue imbalance mod q)
  2. Number variance in windows of length L (density trend removed): Poisson-like ~ L, hyperuniform grows slower.
Compared: primes, lucky numbers, and random-thinning models with the same density."""
import time

import numpy as np

from u2_depth import lucky_snapshots, primes_upto, thin

N = 10_000_000
LO = 1_000_000


def bragg(seq, q):
    r = np.bincount(seq % q, minlength=q) / len(seq)
    f = np.fft.fft(r)  # f[a] = mean exp(-2 pi i a x / q)
    return float((abs(f[1:]) ** 2).sum())


def number_variance(seq, L):
    edges = np.arange(LO, N - L, L)
    c, _ = np.histogram(seq, bins=np.append(edges, edges[-1] + L))
    # remove the slow density trend with a running mean over 41 windows
    k = 41
    trend = np.convolve(c, np.ones(k) / k, mode="same")
    d = (c - trend)[k:-k]
    return float(d.var()), float(trend[k:-k].mean())


if __name__ == "__main__":
    t0 = time.time()
    snaps = lucky_snapshots(N, {1, 3, 10_000})
    Lk = snaps["full"]
    P = primes_upto(N)
    print(f"lucky sieve done ({time.time() - t0:.0f}s)")
    rng_models = {"lucky thinned k=3": thin(snaps[3], Lk, 0), "lucky thinned k=10000": thin(snaps[10_000], Lk, 0)}
    sets = {"primes": P, "lucky": Lk, **rng_models}
    sets = {k: v[(v >= LO) & (v < N)] for k, v in sets.items()}
    noise = {k: 1 / len(v) for k, v in sets.items()}

    print("\n1. Bragg weight B(q) / finite-sample noise level (q-1)/n  (>> 1 means a real peak)")
    qs = [2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 18, 21, 25, 27, 30, 42, 49, 63, 81]
    print(f"   {'q':<24}" + "".join(f"{q:>7}" for q in qs))
    for name, s in sets.items():
        print(f"   {name:<24}" + "".join(f"{bragg(s, q) / ((q - 1) * noise[name]):>7.0f}" for q in qs))

    print("\n2. Number variance / mean count in windows of length L (Poisson = 1, decreasing with L = hyperuniform-like)")
    Ls = [30, 100, 300, 1000, 3000, 10000]
    print(f"   {'L':<24}" + "".join(f"{L:>9}" for L in Ls))
    for name, s in sets.items():
        vals = [number_variance(s, L) for L in Ls]
        print(f"   {name:<24}" + "".join(f"{v / m:>9.3f}" for v, m in vals))
    print(f"\n({time.time() - t0:.0f}s)")
