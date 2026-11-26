"""P13: fixed-point equation for the variance ratio r(lambda, h) of lucky windows (value length lambda, height h).
Moment chain over the real step list (mean mu, variance V of the window count), q = 1 - 1/k:
   mu' = q mu,  V' = q^2 V + g
   small/intermediate steps: g = E[{N/k}(1-{N/k})] (Fourier series, N Gaussian)  -- theorem 2c
   late steps (k > mu + 4 sd): g = (mu/k - (mu^2+V)/k^2) * r_s,  where
       r_s = 1                                  (independent offsets: Poisson hits)
       r_s = r(mu/m, R/m),  m = floor(R/k) + 1   (common origin: hits = step-list count in (R/m, (R+mu)/m])
Stages: A) r_s = 1 (must reproduce the old chain); B) r_s from MEASURED lucky r; C) self-consistent r_s from the
model itself, built upward in height (the step list is the sequence itself)."""
import math
import sys
import time

import numpy as np
from numba import njit

import sieves

N_MAX = 10**8
XS = np.linspace(1.2e7, 9.8e7, 10)
LS = [1000, 10**4, 10**5]
LG = np.linspace(np.log(0.5), np.log(5e6), 46)   # log lambda grid
HG = np.linspace(np.log(10.0), np.log(3e7), 36)  # log height grid


@njit(cache=True)
def interp2(tab, lg, hg, ll, lh):
    """bilinear in (log lambda, log h), clamped; tab NaN-free"""
    i = (ll - lg[0]) / (lg[1] - lg[0])
    j = (lh - hg[0]) / (hg[1] - hg[0])
    i = min(max(i, 0.0), len(lg) - 1.000001)
    if j < 0.0:
        return 1.0  # below the grid: tiny heights, Poisson
    j = min(j, len(hg) - 1.000001)
    i0 = int(i); j0 = int(j); fi = i - i0; fj = j - j0
    return ((1 - fi) * (1 - fj) * tab[i0, j0] + fi * (1 - fj) * tab[i0 + 1, j0]
            + (1 - fi) * fj * tab[i0, j0 + 1] + fi * fj * tab[i0 + 1, j0 + 1])


@njit(cache=True)
def chain(x, L, steps, mode, tab, lg, hg):
    mu = L / 2.0
    fr = mu - math.floor(mu)
    V = fr * (1 - fr)
    R = x / 2.0
    for k in steps:
        if k > R:
            break
        sd = math.sqrt(V)
        if k > mu + 4 * sd + 1:
            g = mu / k - (mu * mu + V) / (k * k)
            if mode == 1:
                m = math.floor(R / k) + 1.0
                lam = mu / m
                if lam > 0:
                    g *= interp2(tab, lg, hg, math.log(lam), math.log(R / m))
        else:
            u = mu / k
            if V / (k * k) > 0.05:
                g = 1.0 / 6.0
                for jj in range(1, 4):
                    g -= math.cos(2 * math.pi * jj * u) * math.exp(-2 * math.pi**2 * jj * jj * V / (k * k)) / (math.pi**2 * jj * jj)
            else:
                g = 1.0 / 6.0
                for jj in range(1, 60):
                    g -= math.cos(2 * math.pi * jj * u) * math.exp(-2 * math.pi**2 * jj * jj * V / (k * k)) / (math.pi**2 * jj * jj)
        q = 1.0 - 1.0 / k
        V = q * q * V + g
        mu = q * mu
        R = q * R
    if mode >= 1:  # common origin: steps with k in (R, R+N] delete rank k itself (the m = 1 hits)
        Wd = max(mu, R / 20.0)  # local step density over a window of at least R/20
        i0 = np.searchsorted(steps, R, side="right")
        i1 = np.searchsorted(steps, R + Wd, side="right")
        sig = min((i1 - i0) / Wd, 0.5)
        n1 = sig * mu
        if n1 > 0 and mu > 0:
            rs = interp2(tab, lg, hg, math.log(mu), math.log(R)) if mode == 1 else 1.0
            V = (1 - sig) ** 2 * V + rs * n1
            mu = (1 - sig) * mu
    return mu, V


def pooled_r(steps, mode, tab, L, xs=XS):
    mus, Vs = zip(*[chain(x, L, steps, mode, tab, LG, HG) for x in xs])
    return sum(Vs) / sum(mus)


def predict(steps, mode, tab, xs=XS, Ls=LS):
    return [pooled_r(steps, mode, tab, L, xs) - pooled_r(steps, mode, tab, 41 * L, xs) / 41 for L in Ls]


def detrended_r(seq, lo, hi, lam):
    """variance ratio of counts in windows of length lam within [lo, hi) (41-window running-mean detrend)"""
    nb = int((hi - lo) // lam)
    if nb < 60:
        return np.nan
    c = np.bincount(((seq[(seq >= lo) & (seq < lo + nb * lam)] - lo) // lam).astype(np.int64), minlength=nb)[:nb]
    c = c.astype(float)
    tr = np.convolve(c, np.ones(41) / 41, mode="valid")
    d = c[20:-20] - tr
    return d.var() / tr.mean() if tr.mean() > 0 else np.nan


def data_table(luck):
    tab = np.full((len(LG), len(HG)), np.nan)
    for j, lh in enumerate(HG):
        h = math.exp(lh)
        lo, hi = h / 10**0.3, h * 10**0.3
        for i, ll in enumerate(LG):
            lam = max(1, int(round(math.exp(ll))))
            tab[i, j] = detrended_r(luck, lo, hi, lam)
    # fill NaN (too few windows) by nearest valid lambda at the same height, else 1
    for j in range(len(HG)):
        col = tab[:, j]
        ok = np.where(~np.isnan(col))[0]
        if len(ok) == 0:
            tab[:, j] = 1.0
            continue
        for i in range(len(LG)):
            if np.isnan(col[i]):
                col[i] = col[ok[np.argmin(abs(ok - i))]]
    return tab


def model_table(steps):
    """self-consistent: fill heights in increasing order, each column uses only lower heights (via interp2)"""
    tab = np.ones((len(LG), len(HG)))
    for j, lh in enumerate(HG):
        h = math.exp(lh)
        for i, ll in enumerate(LG):
            lam = math.exp(ll)
            if lam > h:
                tab[i, j] = tab[i - 1, j] if i else 1.0
                continue
            # windows at height h (value), length lam: pool over [h/2, 2h]
            xs = h * np.array([0.6, 0.85, 1.2, 1.6])
            mus, Vs = zip(*[chain(x, lam, steps, 1, tab, LG, HG) for x in xs])
            tab[i, j] = sum(Vs) / sum(mus)
    return tab


if __name__ == "__main__":
    t0 = time.time()
    luck = sieves.lucky(N_MAX)
    steps = sieves.lucky(N_MAX)[1:].astype(np.int64)
    ones = np.ones((len(LG), len(HG)))
    print("measured on [1e7,1e8]: coherent lucky 0.510 / 0.298 / 0.114 ; delayed-random 0.573 / 0.437-0.450 / 0.283-0.302"
          " ; old exact chain 0.567 / 0.438 / 0.307")
    A = predict(steps, 0, ones)
    print(f"A) r_s = 1 (independent)          : " + " / ".join(f"{v:.3f}" for v in A) + f"   ({time.time() - t0:.0f}s)")
    A2 = predict(steps, 2, ones)
    print(f"A2) coherent, Poisson step list   : " + " / ".join(f"{v:.3f}" for v in A2) + "   (P8 measured Bernoulli steps, coherent: 0.573-0.582 / 0.452-0.459 / 0.320-0.341)")
    tab_d = data_table(luck)
    B = predict(steps, 1, tab_d)
    print(f"B) r_s = measured lucky r(lam,h)  : " + " / ".join(f"{v:.3f}" for v in B) + f"   ({time.time() - t0:.0f}s)")
    tab_m = model_table(steps)
    C = predict(steps, 1, tab_m)
    print(f"C) self-consistent                : " + " / ".join(f"{v:.3f}" for v in C) + f"   ({time.time() - t0:.0f}s)")
    np.savez("p13_tables.npz", data=tab_d, model=tab_m, LG=LG, HG=HG)
    # model vs data table at a few heights
    print("\nr(lambda, h): model | data (data detrended over 41 windows; model raw)")
    for h in (1e4, 1e5, 1e6, 1e7):
        j = int(np.argmin(abs(HG - math.log(h))))
        row = []
        for lam in (10, 100, 1000, 1e4, 1e5):
            i = int(np.argmin(abs(LG - math.log(lam))))
            if lam < h / 20:
                row.append(f"{lam:>7.0e}: {tab_m[i, j]:.3f}|{tab_d[i, j]:.3f}")
        print(f"  h = {h:.0e}  " + "  ".join(row))
    # higher band [1e8, 1e9] for the self-consistent model (no data table needed)
    xs9 = np.linspace(1.2e8, 9.8e8, 10)
    L9 = [464, 3162, 21544, 146779, 10**6]
    steps9 = sieves.lucky(2 * 10**8)[1:].astype(np.int64)
    C9 = predict(steps9, 1, tab_m, xs=xs9, Ls=L9)
    A9 = predict(steps9, 0, ones, xs=xs9, Ls=L9)
    print(f"\n[1e8,1e9], L = {L9}: measured lucky 0.626 / 0.493 / 0.341 / 0.183 / 0.071")
    print("  C) self-consistent: " + " / ".join(f"{v:.3f}" for v in C9))
    print("  A) independent    : " + " / ".join(f"{v:.3f}" for v in A9))
    print(f"({time.time() - t0:.0f}s total)")
