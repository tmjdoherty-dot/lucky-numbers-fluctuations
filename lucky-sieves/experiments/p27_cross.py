"""P27: where does the negative cross term come from? Lucky, M = 128, 2000 points on [1e8, 1e9], vectorized.
cross_m = E[(1-lam_m) D_{m+1} e_m] = E[D_{m+1} e_m] + E[dG_m e_m]   (dG_m = Gs(y) - Gs(yh) = -lam_m D_{m+1})
D_{m+1} ~ D_{M+1} + sum_{m'>m} e_{m'} (lam ~ 0): split E[D_{m+1} e_m] into small-step part S and late-late part LL."""
import os
os.environ.setdefault("NUMBA_NUM_THREADS", "12")
import time
import numpy as np
import sieves
from p14_pointwise import decompose
from p19_theorem_check import fluid_small

t0 = time.time()
luck = sieves.lucky(10**8).astype(np.int64)
steps = luck[1:]
g = steps + np.arange(len(steps))
Gf = lambda y: np.searchsorted(g, np.floor(y), side="right").astype(float)
ys = np.unique(np.logspace(3, np.log10(6e7), 4000).astype(np.int64)).astype(float); u = np.log(ys)
A = np.stack([ys / u**k for k in range(1, 7)] + [ys, np.ones_like(ys)], 1); sc = np.abs(A).max(0)
coef, *_ = np.linalg.lstsq(A / sc, Gf(ys), rcond=None)
def Gs(y):
    uu = np.log(y)
    return (np.stack([y / uu**k for k in range(1, 7)] + [y, np.ones_like(y)], 1) / sc) @ coef
M = 128
pts = np.linspace(1e8, 1e9, 2000).astype(np.int64) // 2 * 2
Jb = decompose(pts, steps, M)
tail = np.cumsum(Jb[:, :0:-1], axis=1)[:, ::-1]
c0 = (pts // 2).astype(float)
F = np.array([fluid_small(int(c), steps, M)[0] for c in c0])
Th = F.copy()
DM1 = Jb[:, M + 1] - F
E = np.zeros((M + 1, len(pts))); Dn = np.zeros((M + 1, len(pts))); dGs = np.zeros((M + 1, len(pts)))
for m in range(M, 0, -1):
    T_next = (tail[:, m] if m < M else Jb[:, M + 1]).astype(float)
    y = (c0 - T_next) / m; yh = (c0 - Th) / m
    E[m] = Gf(y) - Gs(y)
    Dn[m] = T_next - Th
    dGs[m] = Gs(y) - Gs(yh)
    Th = Th + Gs(yh)
D1 = (c0 - Jb[:, 0]) - Th  # T_1 - T^_1
cross = sum(np.mean((Dn[m] + dGs[m]) * E[m]) for m in range(1, M + 1))
lam_part = sum(np.mean(dGs[m] * E[m]) for m in range(1, M + 1))
S = sum(np.mean(DM1 * E[m]) for m in range(1, M + 1))
cum = np.zeros(len(pts)); LL = 0.0
for m in range(M, 0, -1):
    LL += np.mean(cum * E[m]); cum += E[m]
resid = (cross - lam_part) - S - LL
ee = sum(np.mean(E[m] ** 2) for m in range(1, M + 1))
print(f"({time.time() - t0:.0f}s) M={M}, {len(pts)} points: sum E[e^2] = {ee:.0f}; cross total = {cross:.0f} "
      f"(check E[D1^2] = {np.mean(D1**2):.0f} <= {np.mean(DM1**2) + ee + 2 * cross:.0f} + lam^2 terms)")
print(f"  lambda-feedback part      : {lam_part:8.0f}  ({lam_part / cross * 100:5.1f}% of cross)")
print(f"  small-step part S         : {S:8.0f}  ({S / cross * 100:5.1f}%)")
print(f"  late-late part LL         : {LL:8.0f}  ({LL / cross * 100:5.1f}%)")
print(f"  remainder (lam inside D)  : {resid:8.0f}  ({resid / cross * 100:5.1f}%)")
c = lambda a, b: np.mean((a - a.mean()) * (b - b.mean()))
Sc = sum(c(DM1, E[m]) for m in range(1, M + 1))
cum = np.zeros(len(pts)); LLc = 0.0
for m in range(M, 0, -1):
    LLc += c(cum, E[m]); cum += E[m]
print(f"  centred: S {Sc:.0f}, LL {LLc:.0f};  corr(D_(M+1), sum_m e_m) = {np.corrcoef(DM1, E[1:].sum(0))[0, 1]:+.3f}; "
      f"means: E[D_(M+1)] = {DM1.mean():.1f}, mean of sum e_m = {E[1:].sum(0).mean():.1f}")
