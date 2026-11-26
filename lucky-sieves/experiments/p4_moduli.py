"""P4 (#3): which moduli q do lucky numbers attract / avoid on consecutive residues?
Step 1 ('predict'): exact periodic-stage model (depth 4/5/6) + Bernoulli thinning at the true local density,
vs the support null {1,3 mod 6}. Writes predictions. Step 2 ('measure'): real lucky numbers on [1e7, 1e8]."""
import sys
import time
from math import gcd

import numpy as np

from p3_sign import positional_stage

t0 = time.time()
QS = [3, 4, 5, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 20, 21, 22, 30]
STAGES = [(3, 7, 9), (3, 7, 9, 13), (3, 7, 9, 13, 15)]
N = 10**8
BLOCK = 10**5


def coeffs(P, res, q):
    """c_j (fraction of phases i with s_{i+j} = s_i mod q), j = 1..M, period M in j"""
    res = np.array(res, dtype=np.int64)
    m = len(res)
    M = (q // gcd(P, q)) * m
    i = np.arange(m)
    c = np.empty(M)
    for j in range(1, M + 1):
        nxt = P * ((i + j) // m) + res[(i + j) % m]
        c[j - 1] = np.mean((nxt - res) % q == 0)
    return c, M


def rate(c, M, p):
    """R(p) = sum_j c_j x^(j-1) / sum_{j<M} x^j, vectorized over p"""
    p = np.atleast_1d(p)[:, None]
    x = 1 - p
    pw = x ** np.arange(M)[None, :]
    return (pw * c[None, :]).sum(1) / pw.sum(1)


def local_density():
    import sieves
    luck = sieves.lucky(N)
    cnt, _ = np.histogram(luck, bins=np.arange(0, N + 1, BLOCK))
    return luck, cnt


def predict(cnt, P, res, q, lo=10**7, hi=10**8):
    sl = slice(lo // BLOCK, hi // BLOCK)
    w = cnt[sl].astype(float)
    p = cnt[sl] / BLOCK * P / len(res)
    c, M = coeffs(P, res, q)
    return float((w * rate(c, M, p)).sum() / w.sum())


if __name__ == "__main__":
    mode = sys.argv[1]
    luck, cnt = local_density()
    stages = {s: positional_stage(list(s), n_periods_check=4) for s in [(3,)] + STAGES}
    if mode == "predict":
        print(f"PREDICTIONS (model, written before measuring), consecutive-residue repeat rate on [1e7,1e8]")
        print(f"{'q':>4}{'null (support)':>16}" + "".join(f"{'depth ' + str(len(s) + 1):>12}" for s in STAGES)
              + f"{'excess d6':>11}  call")
        for q in QS:
            nl = predict(cnt, *stages[(3,)], q)
            ms = [predict(cnt, *stages[s], q) for s in STAGES]
            ex = ms[-1] - nl
            spread = max(ms) - min(ms)
            call = "ATTRACT" if ex > 2 * spread + 1e-4 else ("AVOID" if ex < -(2 * spread + 1e-4) else "unclear")
            print(f"{q:>4}{nl:>16.4f}" + "".join(f"{m:>12.4f}" for m in ms) + f"{ex:>+11.4f}  {call}")
    else:
        s = luck[(luck >= 10**7) & (luck < N)]
        print("MEASURED real lucky, [1e7, 1e8]")
        for q in QS:
            r = s % q
            print(f"{q:>4}{np.mean(r[1:] == r[:-1]):>10.4f}")
    print(f"({time.time() - t0:.0f}s)")
