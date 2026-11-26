"""P3b: exact certificate for the sign of R_model(p) - R_null(16p/21), plus predictions vs measured data.
Root isolation by Descartes' rule of signs after mapping [a,b] -> (0, inf) (Vincent / Collins-Akritas):
zero sign variations => no root in (a, b); one variation => exactly one root. Integer arithmetic only."""
import sys
import time
from fractions import Fraction as F
from math import lcm

import numpy as np

from p3_sign import positional_stage, rate, repeat_poly

t0 = time.time()


def poly_mul(a, b):
    out = [F(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                out[i + j] += x * y
    return out


def horner_poly(c, M, scale):
    """coefficients (ascending in p) of A(x)=sum c_j x^j and B(x)=sum_{j<M} x^j, x = 1 - scale*p"""
    x = [F(1), -scale]
    A, B = [F(0)], [F(0)]
    for cj in reversed(c):
        A = poly_mul(A, x); A[0] += cj
    for _ in range(M):
        B = poly_mul(B, x); B[0] += 1
    return A, B


def taylor_shift(c, a):
    """coeffs of q(u) = poly(u + a)"""
    c = list(c)
    n = len(c)
    for i in range(n):
        for j in range(n - 2, i - 1, -1):
            c[j] += a * c[j + 1]
    return c


def variations_on(c, a, b):
    """Descartes sign variations of poly on (a, b) via p = a + (b-a)/(1+t)... standard map."""
    # q(u) = poly(a + (b-a) u), u in (0,1)
    q = taylor_shift(c, a)
    s = b - a
    q = [x * s**i for i, x in enumerate(q)]
    # r(t) = (1+t)^d q(1/(1+t)) : reverse, then shift by 1
    r = taylor_shift(list(reversed(q)), 1)
    signs = [1 if x > 0 else -1 for x in r if x != 0]
    return sum(1 for i in range(len(signs) - 1) if signs[i] != signs[i + 1])


def evalp(c, x):
    v = F(0)
    for a in reversed(c):
        v = v * x + a
    return v


if __name__ == "__main__":
    P4, R4 = positional_stage([3, 7, 9]); P2, R2 = positional_stage([3])
    c4, M4 = repeat_poly(P4, R4); c2, M2 = repeat_poly(P2, R2)
    ratio = F(16, 21)
    A4, B4 = horner_poly(c4, M4, F(1)); A2, B2 = horner_poly(c2, M2, ratio)
    Q = [x - y for x, y in zip(*(lambda u, v: (u + [F(0)] * (len(v) - len(u)), v + [F(0)] * (len(u) - len(v))))(poly_mul(A4, B2), poly_mul(A2, B4)))]
    while Q and Q[-1] == 0:
        Q.pop()
    # sanity against the direct rational-function evaluation
    for pv in (F(1, 4), F(1, 50), F(9, 10)):
        assert evalp(Q, pv) / (evalp(B4, pv) * evalp(B2, pv)) == rate(c4, M4, pv) - rate(c2, M2, ratio * pv)
    # factor out p^m (root at p = 0: both rates -> 1/5)
    mult0 = 0
    while Q[0] == 0:
        Q = Q[1:]; mult0 += 1
    den = lcm(*[x.denominator for x in Q])
    Qi = [int(x * den) for x in Q]
    print(f"Q = p^{mult0} * Q1(p), deg Q1 = {len(Qi) - 1}, Q1(0) = {Qi[0]:+.3e} (sign {'+' if Qi[0] > 0 else '-'})")
    # Taylor near 0: R - N ~ Q1(0) p^mult0 / (B4(0) B2(0))
    lead = F(Qi[0], den) / (evalp(B4, 0) * evalp(B2, 0))
    print(f"small p:  R_model - R_null = {float(lead):+.5f} * p^{mult0} + ...")

    # locate the root(s) in (0, 1] by bisection on a fine grid, then certify
    grid = [F(i, 1000) for i in range(1, 1001)]
    vals = [evalp(Qi, g) for g in grid]
    ch = [i for i in range(len(grid) - 1) if (vals[i] > 0) != (vals[i + 1] > 0)]
    print(f"sign changes on the 1/1000 grid: {[(float(grid[i]), float(grid[i + 1])) for i in ch]}")
    lo, hi = grid[ch[0]], grid[ch[0] + 1]
    for _ in range(40):
        mid = (lo + hi) / 2
        if (evalp(Qi, mid) > 0) == (evalp(Qi, lo) > 0):
            lo = mid
        else:
            hi = mid
    pstar = float((lo + hi) / 2)
    print(f"p* = {pstar:.8f}")
    # certificate: split (0,1] at rationals just around p*
    a_ = F(round(pstar * 10**6) - 1, 10**6); b_ = F(round(pstar * 10**6) + 1, 10**6)
    v_left = variations_on(Qi, F(0), a_)
    v_mid = variations_on(Qi, a_, b_)
    v_right = variations_on(Qi, b_, F(1))
    print(f"Descartes variations: (0,{a_}) -> {v_left}, ({a_},{b_}) -> {v_mid}, ({b_},1) -> {v_right}")
    print(f"signs: Q1 at {float(a_)/2:.4f}: {'+' if evalp(Qi, a_ / 2) > 0 else '-'}, "
          f"at 0.5: {'+' if evalp(Qi, F(1, 2)) > 0 else '-'}, Q1(1) {'+' if evalp(Qi, F(1)) > 0 else '-'}")
    print(f"({time.time() - t0:.1f}s certificate)")

    # --- relevant range: actual lucky local density -> p = density / (16/63)
    import sieves
    N = 10**8
    luck = sieves.lucky(N)
    block = 10**5
    edges = np.arange(0, N + 1, block)
    cnt, _ = np.histogram(luck, bins=edges)
    dens = cnt / block
    pblk = dens * 63 / 16
    for x in (10**6, 10**7, 10**8 - block):
        print(f"x = {x:.0e}: lucky density {dens[x // block]:.5f}, p = {pblk[x // block]:.4f}")
    rho_e = dens[-1] * np.log(N)
    print(f"density*ln x at 1e8 = {rho_e:.3f}; p falls below p* when ln x > {rho_e * 63 / 16 / pstar:.0f} (if density ~ c/ln x)")

    # --- predictions vs measured, averaged over pairs (weight = count) on a range
    def predict(lo_x, hi_x, fn):
        sl = slice(lo_x // block, hi_x // block)
        w = cnt[sl].astype(float)
        return float(np.sum(w * np.array([fn(F(pp).limit_denominator(10**6)) for pp in pblk[sl]])) / w.sum())
    # vectorized float version of the rational function (fast)
    def rate_f(c, M, pv):
        x = 1 - pv
        return sum(float(cj) * x**j for j, cj in enumerate(c)) / sum(x**j for j in range(M))
    def predict_f(lo_x, hi_x, c, M, scale):
        sl = slice(lo_x // block, hi_x // block)
        w = cnt[sl].astype(float); pp = pblk[sl] * scale
        return float(np.sum(w * rate_f(c, M, pp)) / w.sum())
    for lo_x, hi_x, meas in ((10**6, 10**7, "u2 depth-3 model 0.1459, k=1 null 0.1370, real 0.1465"),
                             (10**7, 10**8, "u7 null A 0.1439, null B 0.1441, real 0.1533")):
        m = predict_f(lo_x, hi_x, c4, M4, 1.0); n = predict_f(lo_x, hi_x, c2, M2, 16 / 21)
        print(f"[{lo_x:.0e},{hi_x:.0e}] theory: model {m:.4f}, null {n:.4f}, diff {m - n:+.4f}   | measured: {meas}")
    print(f"({time.time() - t0:.1f}s total)")
