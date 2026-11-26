# Lucky numbers: a reversed "prime conspiracy" and extra hidden order

Ulam's lucky numbers come from a sieve that deletes by **position**: start with the odd numbers, then repeatedly take the next survivor k and delete every k-th remaining number. No divisibility is involved, but the result looks a lot like the primes (the n-th lucky number is ~ n log n). The questions asked here sit next door to two known prime results: the last-digit "conspiracy" and hidden order (diffraction, hyperuniformity).

## Findings

**1. The conspiracy is reversed for last digits.** Consecutive primes avoid repeating their last digit (Lemke Oliver & Soundararajan 2016). Consecutive lucky numbers **prefer** to repeat it:

| on [10⁷, 10⁸] | lucky | random null A | random null B |
|---|---|---|---|
| last digit repeats | **15.33%** | 14.39% (z = +90) | 14.41% (z = +185) |
| mod-3 repeats | 44.98% | 45.77% (avoided, z = −56) | 45.77% |
| neighbouring-gap correlation | −0.041 | +0.000 | −0.000 |

Mod 3 and the gap anticorrelation go the same way as for primes. The last digit goes the opposite way.

**2. The reversal is shallow.** The sieve stopped after 3 steps (delete every 3rd, 7th, 9th survivor), then thinned at random, already gives the attraction (14.59% vs 14.65%, at N = 10⁷). It comes from specific gap sizes: gap 6 is suppressed by 1.8 points, while gaps 18, 20 and 30 are boosted. Gap-to-gap correlations are the opposite: deep. They still aren't reproduced after 10,000 sieve steps.

**3. Diffraction peaks only at "their own" denominators.** Primes have Bragg peaks at every squarefree denominator. Lucky numbers have peaks only at denominators built from their early sieve steps (2, 3, 6, 7, 14, 21, 42, …). There are none at 5, 11 or 25, and only a faint one at 13 that comes from deep steps. The first 3 steps reproduce the big peaks to within 0.02%.

**4. Stronger suppression of large-scale fluctuations than primes.** Number variance/mean in windows of length L, on [10⁸, 10⁹]:

| L | 10 | 464 | 21,544 | 10⁶ |
|---|---|---|---|---|
| primes | 0.84 | 0.61 | 0.43 | 0.25 |
| Montgomery–Soundararajan formula | 0.81 | 0.61 | 0.42 | 0.22 |
| **lucky** | 0.84 | 0.63 | 0.34 | **0.07** |

At small L lucky numbers decay like primes (slope ≈ −1/ln X). Past L ≈ 10³ they fall away faster.

**5. Deleting by position is what does it, and coherence adds more.**
- Positional sieves all show a falling variance ratio (0.02–0.33 at L = 10⁵, N = 10⁸). A probabilistic sieve (Hawkins) with the same density stays flat at 0.90.
- With the lucky step sizes held fixed, **any common origin** for the deletion grids gives the full extra order: starting every step at rank k, 1, k−1, 3 or 5 all give 0.113–0.119.
- A phase that differs per step (k/2, or random) loses it (0.32–0.36).
- Coherence only helps with the sieve's **own** step sizes. Coherent grids with Hawkins-sequence step sizes gain little (0.28 vs 0.33).

## How it was tested
- Lucky sieve in Numba (Fenwick tree), checked against a slow direct implementation (identical 609,237 numbers below 10⁷; identical again at 10⁸ through a separate code path). Run up to N = 10⁹.
- Two different random nulls with the same density and allowed residues (lucky numbers are always 1 or 3 mod 6):
  - **A:** independent Bernoulli.
  - **B:** Hawkins random sieve.

  Both give the same baseline to within 0.0002.
- "Depth" models: stop the real sieve after k steps, then thin at random to the true local density.
- Number variance at 25 window sizes. The density trend is removed with a running mean. The pipeline is validated by primes matching Montgomery–Soundararajan (e.g. 0.518 vs 0.516 at L = 3162, N = 10⁹).
- 12 cores; every output is validated (sorted, in range), and step lists are checksummed. A Numba cache race once produced garbage; it was caught and fixed by compiling before launching workers.

## What's known vs new

**Known (with sources)**
- Lucky numbers, the sieve, and the observation that they resemble primes: Gardiner, Lazarus, Metropolis & Ulam, *Math. Mag.* 29 (1956) 117–122 ([Wikipedia summary](https://en.wikipedia.org/wiki/Lucky_number)).
- n-th lucky number ~ n log n: Hawkins & Briggs (1957). Explicit bounds: [Sanna, arXiv:2604.07142](https://arxiv.org/abs/2604.07142). Exact formula, Bertrand analogue, and the open question of lucky numbers in progressions: [arXiv:2511.11657](https://arxiv.org/abs/2511.11657).
- General positional ("sieve-generated") sequences: Erdős & Jabotinsky 1958 ([pdf](https://users.renyi.hu/~p_erdos/1958-08.pdf)), who already remark on the "great regularity of the process" compared with Eratosthenes; Briggs, *Duke Math. J.* 30 (1963) 297–312; Wunderlich and follow-ups in *Canad. J. Math.* ([sieve-generated sequences](https://cambridge.org/core/journals/canadian-journal-of-mathematics/article/sievegenerated-sequences/57EE1EC682802781AA93CFAF235E3DC5), [with translated intervals](https://www.cambridge.org/core/journals/canadian-journal-of-mathematics/article/sievegenerated-sequences-with-translated-intervals/D2B8C0AD6B39AFD33DA55639ED43F49A)); [Baum, arXiv:1709.01146](https://arxiv.org/abs/1709.01146).
- Hawkins random sieve: Riemann hypothesis analogue (Neudecker & Williams, [Compositio 1974](https://www.numdam.org/item/CM_1974__29_2_197_0)), twins (Wunderlich 1974), k-tuples ([Bui & Keating, arXiv:math/0607196](https://arxiv.org/abs/math/0607196)).
- Twin lucky numbers occur about as often as twin primes (heuristic only): [OEIS wiki](https://oeis.org/wiki/Lucky_numbers). OEIS also lists lucky numbers in each residue class: by last digit A032585–A032589, mod 6 [A137165](https://oeis.org/A137165), and many gap-size sequences (e.g. [A031886](https://oeis.org/A031886)).
- The prime results this builds on: [Lemke Oliver & Soundararajan, arXiv:1603.03720](https://arxiv.org/abs/1603.03720); prime diffraction and hyperuniformity when windows are comparable to the position, [Torquato, Zhang & de Courcy-Ireland, arXiv:1804.06279](https://arxiv.org/abs/1804.06279); prime number variance in short windows (Montgomery & Soundararajan 2004).

**Not found anywhere in the search (candidate new)**
- Consecutive-residue statistics of lucky numbers, including the **reversed** last-digit preference and the mod-3 avoidance.
- The gap anticorrelation of lucky numbers (−0.041) and how deep it sits in the sieve.
- Lucky-number diffraction, and its restriction to denominators from early sieve steps.
- Number variance of lucky numbers in short windows falling faster than primes and than Montgomery–Soundararajan.
- Positional vs probabilistic sieving as the switch for that suppression, and "coherent grids + the sieve's own step sizes" as the source of the extra order.

**Honest limits**
- The literature check was about 15 web searches, not an expert review. Round 3 read Wunderlich (1966) and Buschman–Wunderlich (1967, "translated intervals" = all deletions start later by α_n) in full. Both are only about the size of the n-th term (a_n ~ n log n and second terms), nothing on fluctuations, intervals or residues. Briggs (Duke 1963) and Wunderlich–Briggs (Illinois 1966) are still unread; their citations describe asymptotic terms only.
- Strict hyperuniformity is **not** claimed (variance/L → 0 as L → ∞). What is shown is a variance ratio that keeps falling up to L = 10⁶ at N = 10⁹, clearly below primes.
- The z-scores measure distance from random models. They are not a probability that this is unpublished.
- The full-sieve results are numerical. Partial theory is in [proofs.md](proofs.md):
  - Lean proofs of the one-step ±1 lemma, the offset-averaged variance and the periodic stage.
  - An exact formula for the last-digit rate: 15.32% vs the observed 15.33%, with the sign certified for p > 0.0354.
  - Exact predictions of the Hawkins and null variance ratios.

  The common-origin extra order (0.11) now has a numerical mechanism (logbook P5–P9, proofs.md 2d):
  - late sieve steps hit a window only when a step size falls in (rank/m, (rank + count)/m], so the sieve inherits its
    step list's own regularity;
  - lucky's step list is lucky numbers, so the order feeds on itself;
  - the same effect makes the counting-function error small and short-memory (rms ≈ x^0.32, against x^0.44–0.47 for
    primes, Hawkins and random-offset sieves).

  Round 3:
  - A self-consistent equation, with no fitted parameters, reproduces lucky's whole variance curve within 0.01–0.03
    (0.134 vs 0.114 at L = 10⁵; 0.084 vs 0.071 at L = 10⁶).
  - It does not yet produce the levelling-off at L ≈ 0.03x, or the x^0.32 exponent.
  - Lucky's error forgets after L½ ≈ 0.038·x/ln x, which is 10–40× shorter than for primes, Hawkins or random offsets.
  - Round 4: the pointwise error satisfies E(x) ≈ −Σ_m E(rank_m(x)/m) (each piece correlates 0.92–0.98 with
    lucky's own error at its source). Each piece inherits its source's short memory, which explains the levelling-off;
    the exponent is still open.
  - One-page overview: [status.md](status.md).

Code: `sieves.py`, `u1_lucky.py`, `u2_depth.py`, `u6_lucky_order.py`, `u7_checks.py`, `u8_phase.py`. Results: the matching `*_results.txt` files.
