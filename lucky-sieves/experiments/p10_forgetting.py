"""P10 (#31): how far does the counting-function error remember? Per decade [X/10, X], local smooth fit (as P7),
autocorrelation rho_E(L) = 1 - D(L)^2 / (2 Var E), and the lag L_half where it falls to 1/2.
Prediction: L_half / x constant across decades for lucky (self-similar feeding), not ~ x/ln x."""
import numpy as np

from p7_error import GRID, STEP, fit_resid

d = np.load("p7_counts.npz")
decades = [(10**6, 10**7), (10**7, 10**8), (10**8, 10**9)]
lags = np.unique(np.round(np.logspace(0, np.log10(3 * 10**5), 80)).astype(int))  # in grid steps of 1000


def lhalf(name, lo, hi):
    xs, r = fit_resid(GRID, d[name], lo, hi)
    v = r.var()
    rho = np.array([1 - np.mean((r[s:] - r[:-s]) ** 2) / (2 * v) if s < len(r) // 3 else np.nan for s in lags])
    i = np.argmax(rho < 0.5) if np.any(rho < 0.5) else None
    if i is None or i == 0:
        return np.nan, rho
    # log-linear interpolation between lags[i-1], lags[i]
    l0, l1, r0, r1 = lags[i - 1], lags[i], rho[i - 1], rho[i]
    L = np.exp(np.log(l0) + (0.5 - r0) / (r1 - r0) * (np.log(l1) - np.log(l0))) * STEP
    return L, rho


print(f"{'sequence':<15}" + "".join(f"{f'[{lo:.0e},{hi:.0e}]':>26}" for lo, hi in decades))
print(f"{'':<15}" + "".join(f"{'L_half':>10}{'L/x':>8}{'L/(x/lnx)':>8}" for _ in decades))
for name in ["lucky", "random-phase", "delayed-phase", "primes", "hawkins0", "hawkins1"]:
    row = ""
    for lo, hi in decades:
        L, _ = lhalf(name, lo, hi)
        x = np.sqrt(lo * hi)
        row += f"{L:>10.3g}{L / x:>8.4f}{L / (x / np.log(x)):>8.3f}"
    print(f"{name:<15}" + row)
