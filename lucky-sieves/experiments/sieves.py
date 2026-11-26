"""Fast sieves (Numba). Positional sieves use a Fenwick tree over the odd numbers so that
'delete every k-th survivor' costs O(log N) per deletion."""
import numpy as np
from numba import njit


@njit(cache=True)
def _bit_build(m):
    tree = np.zeros(m + 1, dtype=np.int32)
    for i in range(1, m + 1):
        tree[i] += 1
        j = i + (i & -i)
        if j <= m:
            tree[j] += tree[i]
    return tree


@njit(cache=True)
def _bit_add(tree, m, i, v):
    while i <= m:
        tree[i] += v
        i += i & -i


@njit(cache=True)
def _bit_kth(tree, m, k):
    """1-based slot of the k-th surviving element."""
    pos = 0
    step = 1
    while step * 2 <= m:
        step *= 2
    while step > 0:
        nxt = pos + step
        if nxt <= m and tree[nxt] < k:
            pos = nxt
            k -= tree[nxt]
        step //= 2
    return pos + 1


@njit(cache=True)
def _positional(n_max, mode, seed, ext_steps):
    """mode 0: lucky (k = value of the next survivor, delete ranks k, 2k, ...)
       mode 1: lucky step sizes, random phase (delete ranks r, r+k, ... with r random in 1..k)
       mode 2: step sizes taken from ext_steps (an external increasing sequence), phase 0"""
    np.random.seed(seed)
    m = (n_max + 1) // 2  # slot s <-> value 2s - 1
    tree = _bit_build(m)
    alive = np.ones(m + 1, dtype=np.bool_)
    alive[0] = False
    count = m
    i = 2
    e = 0
    while True:
        if mode == 2:
            if e >= len(ext_steps):
                break
            k = ext_steps[e]
            e += 1
        else:
            if i > count:
                break
            k = 2 * _bit_kth(tree, m, i) - 1
            i += 1
        if k > count or k < 2:
            if mode == 2 and k < 2:
                continue
            break
        start = k if mode != 1 else 1 + np.random.randint(k)
        last = start + ((count - start) // k) * k
        r = last
        while r >= start:  # delete from the top so lower ranks stay valid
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


@njit(cache=True)
def tree_total(tree, m):
    tot = 0
    i = m
    while i > 0:
        tot += tree[i]
        i -= i & -i
    return tot


@njit(cache=True)
def _positional_ext(n_max, steps, phase_mode, seed, c0=3):
    """Delete with an external list of step sizes k. Each step deletes ranks start, start+k, ...
    phase_mode 0: start = k (lucky alignment), 1: random in 1..k, 2: start = (k+1)//2, 3: start = 1."""
    np.random.seed(seed)
    m = (n_max + 1) // 2
    tree = _bit_build(m)
    alive = np.ones(m + 1, dtype=np.bool_)
    alive[0] = False
    count = m
    for k in steps:
        if k > count:
            break
        if k < 2:
            continue
        if phase_mode == 0:
            start = k
        elif phase_mode == 1:
            start = 1 + np.random.randint(k)
        elif phase_mode == 2:
            start = (k + 1) // 2
        elif phase_mode == 4:
            start = min(c0, k)  # common origin at rank c0
        elif phase_mode == 5:
            start = k - 1  # common origin at rank -1
        else:
            start = 1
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


def positional_phase(n_max, steps, phase_mode, seed=0, c0=3):
    return _positional_ext(n_max, np.asarray(steps, dtype=np.int64), phase_mode, seed, c0)


def lucky(n_max):
    return _positional(n_max, 0, 0, np.zeros(1, dtype=np.int64))


def lucky_random_phase(n_max, seed):
    return _positional(n_max, 1, seed, np.zeros(1, dtype=np.int64))


def positional_with_steps(n_max, steps):
    return _positional(n_max, 2, 0, np.asarray(steps, dtype=np.int64))


@njit(cache=True)
def hawkins(n_max, mod, residues, seed, a=1.0):
    """Hawkins random sieve on the integers whose residue mod `mod` is in `residues`.
    Each candidate survives with probability prod(1 - a/X) over earlier survivors X."""
    np.random.seed(seed)
    ok = np.zeros(mod, dtype=np.bool_)
    for r in residues:
        ok[r] = True
    out = np.empty(n_max // 2 + 10, dtype=np.int64)
    c = 0
    P = 1.0
    for n in range(2, n_max + 1):
        if not ok[n % mod]:
            continue
        if np.random.random() < P:
            out[c] = n
            c += 1
            P *= 1.0 - a / n
    return out[:c]


def primes(n_max):
    s = np.ones(n_max + 1, dtype=bool)
    s[:2] = False
    for q in range(2, int(n_max**0.5) + 1):
        if s[q]:
            s[q * q::q] = False
    return np.nonzero(s)[0]
