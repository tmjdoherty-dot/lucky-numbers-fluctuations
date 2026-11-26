"""P30: linear response of the pieces J_m to a single-step perturbation of the lucky step list (insert or delete one
step at a random height), at fixed x = 5e8 (c0 = 2.5e8), exact recursion. Does one bump move J_m and J_2m oppositely?"""
import numpy as np, time
from numba import njit
import sieves

M = 64


@njit(cache=True)
def pieces(c0, steps, M):
    J = np.zeros(M + 2, dtype=np.int64)
    c = c0
    for k in steps:
        if k > c:
            break
        dl = c // k
        top = dl if dl < M else M
        for m in range(1, top + 1):
            J[m] += 1
        if dl > M:
            J[M + 1] += dl - M
        c -= dl
    J[0] = c
    return J


t0 = time.time()
luck = sieves.lucky(10**8).astype(np.int64)
steps = luck[1:]
c0 = 250_000_000
base = pieces(c0, steps, M)
rng = np.random.default_rng(1)
lo, hi = int(c0 / 200 / 16), int(1.6e7)  # heights from ~ y_200 to ~ y_1
R = []
for trial in range(4000):
    if trial % 2 == 0:  # insert an odd number not in the list
        k = int(rng.integers(lo, hi)) | 1
        if steps[np.searchsorted(steps, k)] == k:
            continue
        st = np.insert(steps, np.searchsorted(steps, k), k)
    else:  # delete a random list element in range
        i = int(rng.integers(np.searchsorted(steps, lo), np.searchsorted(steps, hi)))
        k = int(steps[i]); st = np.delete(steps, i)
    J = pieces(c0, st, M)
    R.append(np.concatenate([[k, trial % 2], (J - base)[1:M + 1]]))
R = np.array(R, dtype=float)
dJ = R[:, 2:]
print(f"({time.time() - t0:.0f}s) {len(R)} perturbations at x = 5e8")
mean_ins = dJ[R[:, 1] == 0].mean(0); mean_del = dJ[R[:, 1] == 1].mean(0)
print("mean response dJ_m (insert) m=1..8: " + " ".join(f"{v:+.2f}" for v in mean_ins[:8]))
print("mean response dJ_m (delete) m=1..8: " + " ".join(f"{v:+.2f}" for v in mean_del[:8]))
C = (dJ.T @ dJ) / len(dJ)  # linear-response covariance (uncentred over the perturbation ensemble)
pairs = [(m, 2 * m) for m in range(1, 33)]
adj = [(m, m + 1) for m in range(1, 33)]
corr = lambda a, b: C[a - 1, b - 1] / np.sqrt(C[a - 1, a - 1] * C[b - 1, b - 1])
print("response corr (m, 2m):  " + " ".join(f"{corr(a,b):+.2f}" for a, b in pairs[:12]))
print("response corr (m, m+1): " + " ".join(f"{corr(a,b):+.2f}" for a, b in adj[:12]))
opp = np.mean([(dJ[:, a - 1] * dJ[:, b - 1] < 0).sum() / max(((dJ[:, a - 1] != 0) & (dJ[:, b - 1] != 0)).sum(), 1) for a, b in pairs[:16]])
print(f"fraction of perturbations moving J_m and J_2m in OPPOSITE directions (when both move), m<=16: {opp:.2f}")
# where opposite-sign responses come from: inserted step height relative to y_m boundaries
