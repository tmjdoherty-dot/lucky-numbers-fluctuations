"""P29: is the late-late anticorrelation 'source nesting'? Piece m = lucky's error at y_m contains -(lucky's error at its
own sources ~ C(y_m)/j). Prediction: Cov(e_m, e_m') is most negative where y_m' ~ C(y_m)/j (j = 1, 2, ...)."""
import os
os.environ.setdefault("NUMBA_NUM_THREADS", "12")
import numpy as np
exec(open("p27_cross.py", encoding="utf-8").read().split("D1 = (c0")[0])  # reuse setup: E[m], pts, Jb, tail, c0, luck
Y = np.zeros((M + 1, len(pts)))
for m in range(1, M + 1):
    T_next = (tail[:, m] if m < M else Jb[:, M + 1]).astype(float)
    Y[m] = (c0 - T_next) / m
Ec = E[1:] - E[1:].mean(1, keepdims=True)
cov = Ec @ Ec.T / len(pts)
var = np.diag(cov).copy()
Cy = np.searchsorted(luck, Y[1:].mean(1), side="right").astype(float)  # C(y_m): lucky count at the piece's height
ym = Y[1:].mean(1)
inband_neg, out_neg, inband_n, out_n = 0.0, 0.0, 0, 0
print(" m   y_m       C(y_m)   m' with most negative cov   y_m'      y_m'/C(y_m)   corr")
for m in range(1, 17):
    row = cov[m - 1].copy(); row[:m] = np.inf  # only m' > m
    mp = int(np.argmin(row)) + 1
    print(f"{m:>2}  {ym[m-1]:9.3g}  {Cy[m-1]:9.3g}   {mp:>4}                         {ym[mp-1]:9.3g}   {ym[mp-1]/Cy[m-1]:7.3f}   "
          f"{cov[m-1, mp-1]/np.sqrt(var[m-1]*var[mp-1]):+.3f}")
for m in range(1, M + 1):
    for mp in range(m + 1, M + 1):
        ratio = ym[mp - 1] / Cy[m - 1]
        j = 1 / ratio
        near = abs(j - round(j)) < 0.15 and 1 <= round(j) <= 8
        if near:
            inband_neg += cov[m - 1, mp - 1]; inband_n += 1
        else:
            out_neg += cov[m - 1, mp - 1]; out_n += 1
print(f"\nsum of pair covariances: 'source band' (y_m' ~ C(y_m)/j, j=1..8): {inband_neg:.0f} over {inband_n} pairs "
      f"(mean {inband_neg/max(inband_n,1):.2f}); elsewhere {out_neg:.0f} over {out_n} pairs (mean {out_neg/max(out_n,1):.3f})")
print(f"total pair covariance {inband_neg + out_neg:.0f} (P27 centred LL: -886)")
