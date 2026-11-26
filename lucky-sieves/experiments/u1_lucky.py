"""U1: do lucky numbers have a 'prime conspiracy'?
Ulam's lucky sieve deletes by POSITION (every k-th survivor), never by divisibility.
Compare consecutive-residue repeat rates with random models that share the density and the
residues the sequence can take (primes: coprime to 30; lucky: 1 or 3 mod 6)."""
import math
import time

import numpy as np

N = 10_000_000


def lucky(n):
    arr = np.arange(1, n + 1, 2)
    i = 1
    while i < len(arr) and arr[i] <= len(arr):
        k = arr[i]
        arr = np.delete(arr, np.s_[k - 1::k])
        i += 1
    return arr


def primes(n):
    s = np.ones(n + 1, dtype=bool)
    s[:2] = False
    for q in range(2, int(n**0.5) + 1):
        if s[q]:
            s[q * q::q] = False
    return np.nonzero(s)[0]


def stats(seq, mods=(10, 3, 7)):
    seq = seq[seq > 30]
    g = np.diff(seq).astype(float)
    out = {"corr": float(np.corrcoef(g[:-1], g[1:])[0, 1]), "n": len(seq)}
    for m in mods:
        r = seq % m
        out[m] = float((r[:-1] == r[1:]).mean())
    return out


def control(seq, allowed_mod, allowed, seed):
    """Random model: keep numbers in the allowed residue classes with the sequence's local density."""
    rng = np.random.default_rng(seed)
    n = np.arange(N + 1)
    ok = np.isin(n % allowed_mod, allowed)
    # local density of the real sequence, smoothed over blocks of 50,000
    edges = np.arange(0, N + 50_001, 50_000)
    counts, _ = np.histogram(seq, bins=edges)
    avail, _ = np.histogram(n[ok], bins=edges)
    p_block = np.where(avail > 0, counts / np.maximum(avail, 1), 0)
    p = p_block[np.minimum(n // 50_000, len(p_block) - 1)]
    keep = ok & (rng.random(N + 1) < p)
    return np.nonzero(keep)[0]


if __name__ == "__main__":
    t0 = time.time()
    L = lucky(N)
    print(f"lucky sieve: {len(L):,} lucky numbers below {N:,} ({time.time() - t0:.0f}s); first: {L[:12].tolist()}")
    P = primes(N)
    print(f"residues present: lucky mod 6 {sorted(set((L[L > 6] % 6).tolist()))}, "
          f"lucky mod 10 {sorted(set((L % 10).tolist()))}, lucky mod 7 {sorted(set((L % 7).tolist()))}")
    sets = {"primes": (P, 30, [1, 7, 11, 13, 17, 19, 23, 29]), "lucky": (L, 6, [1, 3])}
    for name, (seq, M, allowed) in sets.items():
        real = stats(seq)
        ctr = [stats(control(seq, M, allowed, s)) for s in range(5)]
        print(f"\n{name} ({real['n']:,} terms). control = random, same density, residues mod {M} in {allowed}")
        for key, label in [(10, "last digit repeats"), (3, "mod-3 repeats"), (7, "mod-7 repeats"), ("corr", "neighbour-gap corr")]:
            c = np.array([x[key] for x in ctr])
            z = (real[key] - c.mean()) / max(c.std(ddof=1), 1e-12)
            fmt = (lambda v: f"{v * 100:6.2f}%") if key != "corr" else (lambda v: f"{v:+.4f}")
            print(f"   {label:<20} real {fmt(real[key])}   control {fmt(c.mean())} ± {fmt(c.std(ddof=1)).strip()}   z = {z:+.1f}")
    print(f"\n({time.time() - t0:.0f}s total)")
