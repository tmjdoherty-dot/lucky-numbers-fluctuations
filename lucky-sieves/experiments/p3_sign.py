"""P3: sign of the lucky last-digit effect, exactly.
Model: the lucky sieve stopped after its first steps (2, 3, 7, 9) is a periodic set S; then keep each element
independently with probability p. Null: the same thinning applied to the support {1,3 mod 6} (= sieve after 2, 3)
at the same density. Repeat rate R(p) = P(consecutive survivors share their last digit), as an exact rational
function of p. Then: exact (Sturm) root count of R - N on the relevant p range."""
import sys
import time
from fractions import Fraction as F
from math import gcd

import sympy as sp

t0 = time.time()


def positional_stage(steps, n_periods_check=40):
    """Odd numbers, then for each k delete ranks k, 2k, ... (common origin, as in the lucky sieve).
    Returns (P, residues) and checks periodicity on a long range."""
    P, m = 2, 1
    for k in steps:  # period bookkeeping: shifting by P adds m to every rank
        t = k // gcd(m, k)
        P, m = P * t, m * t - (m * t) // k
    n = P * n_periods_check
    seq = list(range(1, n + 1, 2))
    for k in steps:
        seq = [v for i, v in enumerate(seq, 1) if i % k]
    res = sorted({v % P for v in seq})
    assert len(res) == m, (len(res), m)
    assert all((v % P in res) for v in seq) and len(seq) == m * n_periods_check, "not periodic"
    return P, res


def repeat_poly(P, res, mod=10):
    """R(p) = A(x)/B(x), x = 1-p, B(x) = 1 + x + ... + x^(M-1). Exact coefficients."""
    m = len(res)
    t = mod // gcd(P, mod)  # s_{i+m} = s_i + P, so residues mod 10 repeat after t*m elements
    M = t * m
    elems = [P * (j // m) + res[j % m] for j in range(2 * M + 1)]
    c = [F(sum(1 for i in range(m) if (elems[i + j] - elems[i]) % mod == 0), m) for j in range(1, M + 1)]
    # R = sum_j p x^(j-1) c_j summed over all j (c periodic) = p * sum_{j<=M} c_j x^(j-1) / (1 - x^M)
    #   = sum_{j<=M} c_j x^(j-1) / (1 + x + ... + x^(M-1))
    return c, M


def rate(c, M, p):
    x = 1 - p
    return sum(cj * x**j for j, cj in enumerate(c)) / sum(x**j for j in range(M))


p = sp.symbols("p")


def rate_sym(c, M, scale):
    """A(x), B(x) as exact Polys in p, with x = 1 - scale*p (Horner, so it stays fast)."""
    x = sp.Poly(1 - sp.Rational(scale.numerator, scale.denominator) * p, p, domain="QQ")
    A = sp.Poly(0, p, domain="QQ")
    for cj in reversed(c):
        A = A * x + sp.Rational(cj.numerator, cj.denominator)
    B = sp.Poly(0, p, domain="QQ")
    for _ in range(M):
        B = B * x + 1
    return A, B


if __name__ == "__main__":
    P4, R4 = positional_stage([3, 7, 9])
    P2, R2 = positional_stage([3])
    print(f"stage after 2,3,7,9: period {P4}, {len(R4)} residues: {R4}")
    print(f"stage after 2,3    : period {P2}, residues {R2}")
    dens4, dens2 = F(len(R4), P4), F(len(R2), P2)
    ratio = dens4 / dens2  # null keep-probability = ratio * p
    print(f"densities {dens4} vs {dens2}; null keep-prob p' = {ratio} p")
    digits4 = [sum(1 for r in range(P4 * 5) if (r % P4) in R4 and r % 10 == d) for d in range(10)]
    print("last-digit counts of S4 over one period of 630:", {d: digits4[d] for d in range(10) if digits4[d]})

    c4, M4 = repeat_poly(P4, R4)
    c2, M2 = repeat_poly(P2, R2)
    print(f"\nc_j (S4, j=1..12): {[str(x) for x in c4[:12]]}   period in j: {M4}")
    print(f"c_j (null support, j=1..10): {[str(x) for x in c2]}")

    print("\n   p      R_model(p)   R_null(p')   diff")
    for pv in [F(1), F(1, 2), F(3, 10), F(1, 4), F(1, 5), F(3, 20), F(1, 10), F(1, 20), F(1, 100)]:
        a, b = rate(c4, M4, pv), rate(c2, M2, ratio * pv)
        print(f"{float(pv):6.3f}   {float(a):.6f}     {float(b):.6f}    {float(a - b):+.6f}")
    a0, b0 = rate(c4, M4, F(0)), rate(c2, M2, F(0))
    print(f" p->0   {a0} = {float(a0):.6f}   {b0}")

    # exact sign analysis
    A4, B4 = rate_sym(c4, M4, F(1))
    A2, B2 = rate_sym(c2, M2, ratio)
    Q = A4 * B2 - A2 * B4  # sign(R - N) = sign(Q) since B4, B2 > 0 on [0, 1]
    # sanity: Q/(B4 B2) at p = 1/4 must equal the Fraction computation
    q4 = F(1, 4)
    chk = sp.Rational(1, 4)
    lhs = Q.eval(chk) / (B4.eval(chk) * B2.eval(chk))
    rhs = rate(c4, M4, q4) - rate(c2, M2, ratio * q4)
    assert lhs == sp.Rational(rhs.numerator, rhs.denominator), "poly != direct"
    print(f"\nnumerator Q(p): degree {Q.degree()}")
    roots01 = Q.count_roots(0, 1)
    print(f"real roots of Q in [0,1] (Sturm, exact): {roots01}")
    if roots01:
        iv = Q.intervals(inf=0, sup=1, eps=sp.Rational(1, 10**8))
        print("isolating intervals:", [(float(a), float(b)) for (a, b), _ in iv])
    print(f"Q(0) = {Q.eval(0)}, Q(1/4) sign = {sp.sign(Q.eval(sp.Rational(1, 4)))}")
    print(f"({time.time() - t0:.1f}s)")
