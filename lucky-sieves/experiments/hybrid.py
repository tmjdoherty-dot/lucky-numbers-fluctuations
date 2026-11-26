"""Positional sieve over the odd numbers with a per-step choice of where each deletion grid starts.
mode 0: coherent (start = k, the lucky convention, common origin)
mode 1: random   (start uniform in 1..k)          -> can hit ranks < k (late steps touch everything)
mode 2: delayed  (start uniform in k..2k-1)       -> never touches ranks < k, like coherent
Steps with index < K use mode_before, the rest mode_after."""
import numpy as np
from numba import njit

from sieves import _bit_add, _bit_build, _bit_kth, tree_total


@njit(cache=True)
def positional_mixed(n_max, steps, K, mode_before, mode_after, seed):
    np.random.seed(seed)
    m = (n_max + 1) // 2
    tree = _bit_build(m)
    alive = np.ones(m + 1, dtype=np.bool_)
    alive[0] = False
    count = m
    for e in range(len(steps)):
        k = steps[e]
        if k > count:
            break
        if k < 2:
            continue
        mode = mode_before if e < K else mode_after
        if mode == 0:
            start = k
        elif mode == 1:
            start = 1 + np.random.randint(k)
        else:
            start = k + np.random.randint(k)
        if start > count:
            continue
        last = start + ((count - start) // k) * k
        r = last
        while r >= start:
            s = _bit_kth(tree, m, r)
            _bit_add(tree, m, s, -1)
            alive[s] = False
            r -= k
        count = tree_total(tree, m)
    out = np.empty(count, dtype=np.int64)
    c = 0
    for s in range(1, m + 1):
        if alive[s]:
            out[c] = 2 * s - 1
            c += 1
    return out
