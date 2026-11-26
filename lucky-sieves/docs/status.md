# Fluctuations of lucky numbers and same-start positional sieves: status (2026-11-26)

**Summary.**
- **Setting.** Ulam's lucky numbers come from a positional sieve: at each step, delete every k-th survivor, where k is
  the sieve's own next survivor and every deletion grid starts at the same place. Their fine-scale
  statistics were studied numerically up to 10⁹–10¹⁰, and as much as possible was then proven.
- **Proven** (mostly in Lean 4/Mathlib):
  - exact one-step identities: the ±1 window lemma and the offset-averaged mean and variance;
  - the exact periodic structure of the first four sieve steps, which with an explicit rational-function model gives
    the sign of a last-digit effect;
  - an exact decomposition of the counting function, with a rigorous "inheritance" upper bound: the sieve's counting
    error is controlled by its step list's discrepancy, |E| ≤ K·x^{1/(2−h)} when that discrepancy is ≤ y^h.
- **Measured, robust under controls:**
  - consecutive lucky numbers *prefer* to repeat their last digit, the opposite of the Lemke Oliver–Soundararajan bias
    for primes;
  - lucky numbers have a much smaller and shorter-memory counting error than primes or random sieves
    (rms ≈ x^{0.32–0.36}, against x^{0.44–0.47});
  - across several self-referential same-start sieves (lucky, ludic, even lucky, lucky on 1 mod 3), the error exponent
    is attracted into a band of roughly 0.30–0.37. Convergence to one value has not been shown: the two-decade mean is
    0.349 ± 0.005, and 1/3 is not excluded.
- **Open:**
  - the value of that exponent;
  - a lemma that the pieces of the decomposition are negatively correlated in aggregate (measured: −18% of their
    variance), which would make a mean-square bound rigorous;
  - everything about the infinite sieve beyond these finite-stage and model results.
- **Literature.** The literature on sieve-generated sequences (Hawkins–Briggs, Briggs, Wunderlich, Buschman–Wunderlich)
  treats first and second asymptotic terms only. Nothing was found on these fluctuation questions, but Briggs (1963) is
  still unread.

Details: `proofs.md` (theorems, models, open lemmas), `logbook.md` (every run, prediction and miss),
`lucky_numbers.md` (the original numerical results), `lean/LuckyProofs/` (formal proofs).

## Setting and notation

Base set: the odd numbers, with c₀(x) = #{odd n ≤ x}.

- **Same-start step k:** delete the elements of current rank k, 2k, 3k, …. So the count below x becomes
  c ↦ c − ⌊c/k⌋.
- **Step list S = (k_j):**
  - lucky: k_j = the current j-th survivor (self-referential);
  - designed: a prescribed list.
- **Counting functions:** C(x) = #{sieve elements ≤ x}, and E(x) = C(x) minus a smooth main term. Exponents below are
  growth rates of rms E over decades (local smooth fits; controls in `logbook.md`).
- **Decomposition:**
  - J_m(x) = #{j : m·k_j ≤ c_{j−1}(x)}: the steps whose m-th multiple falls below x's current rank.
  - T_m = Σ_{m′≥m} J_{m′}.
  - G(y) = #{j : k_j + j − 1 ≤ y}.

## Proven

| statement | status |
|---|---|
| ⌊b/k⌋ − ⌊a/k⌋ is within 1 of ⌊(b−a)/k⌋; one step keeps exactly m − ⌊m/k⌋ of the first m elements; every window's count becomes (1 − 1/k)·(before), error < 1 | Lean |
| averaged over the step's offset, a window of N loses exactly N/k on average, with variance exactly f(1−f) ≤ 1/4, f = {N/k} | Lean |
| one same-start step, and hence any finite sieve, is monotone and 1-Lipschitz in the count (errors never amplify) | Lean |
| the lucky sieve after its steps 2, 3, 7, 9 is exactly 32 residues mod 126, for every n (plus enumeration, digit balance, coefficient table) | Lean (`decide`, no `native_decide`) |
| periodic stage + independent thinning: the last-digit repeat rate is an explicit rational function R(p), and R(p) exceeds the support-matched null iff p > 0.035434… | exact rational arithmetic + Descartes certificate |
| C = c₀ − T₁; J_m = G((c₀ − T_{m+1})/m) whenever J_{m+1} < J_m | paper; checked exactly at 576,032 of 576,032 cases |
| **inheritance bound**: \|C(x) − Â_M(x)\| ≤ N_M + Σ_{m≤M} \|G − G̃\|((c₀ − T_{m+1})/m), with Â_M an explicit noise-free approximant (smooth recursion + fluid small-step phase), N_M = #small steps; corollary \|E\| ≤ K·x^{1/(2−h)} if \|G − G̃\| ≤ A·y^h | inequality in Lean; small-step lemma on paper; **non-degeneracy (a step-gap condition) only sketched** |
| mean-square form: E[Δ₁²] ≤ E[Δ_{M+1}²] + Σ E[e_m²] + 2 Σ E[(1−λ_m)Δ_{m+1}e_m] | Lean (per point; averaging is linear) |

## Measured (numerical, with controls; not theorems)

**Residues.**
- On [10⁷, 10⁸], consecutive lucky numbers repeat their last digit 15.33% of the time, against 14.39–14.41% for two
  support-matched random models (z ≈ +90 to +185). Mod-3 repeats are avoided, and consecutive gaps correlate at −0.041.
- The periodic-stage formula gives 15.32%.
- Predictions made *before* measuring got the sign right for 8 of 8 independent moduli.

**Number variance.**
- Variance/mean of counts in windows of length L falls faster than for primes: 0.07 vs 0.25 at L = 10⁶ on [10⁸, 10⁹].
- With a common deletion origin, the order follows the step list's own regularity (smoothed lists are more ordered,
  Poisson lists not at all). With random offsets, every list behaves the same.
- A parameter-free self-consistent variance equation reproduces lucky's curve within 0.01–0.03 (a model, not a theorem).

**Counting error.**
- rms E per decade 10⁵ → 10¹⁰: 5.5 / 11.6 / 22.5 / 51 / 117 (local slopes 0.33, 0.29, 0.36, 0.36).
- For comparison: primes 0.44, Hawkins random sieve 0.46, and the lucky step list with random offsets 0.41.
- The error forgets after a lag of about 0.038·x/ln x, 10–40× sooner than for primes or random sieves, and the window
  variance levels off at 2·Var(E).
- Pointwise, each piece of the decomposition correlates 0.92–0.98 with lucky's own error at its source height. That gives
  a self-similar relation, E(x) ≈ −Σ_m E(c_m(x)/m) + (small-step part).

**Inheritance and universality.**
- Designed step lists with discrepancy ~ y^h give sieves with exponent ≈ h, and the map h ↦ f(h) has slope 0.75–0.80
  (bootstrap). Its fixed point is ≈ 0.37 ± 0.03, the uncertainty being systematic (which list heights feed the sieve).
- Self-referential sieves with different starts or rules (lucky; altered first 20–50 steps; ludic; even lucky; lucky on
  1 mod 3) differ in density by up to 24%, but all land in the band 0.30–0.37.
- "Quenched" sieves, forced from h = 0.15 or h = 0.5 up to 10⁶, are pulled into that band by 10¹⁰ but do not settle on
  one value at the ±0.03 decade-to-decade noise.
- So: **attraction into a band, not convergence to a precise value.**

**Josephus sieve (steps 2, 3, 4, …).** F(x) − 2√(x/π) stays in [−2.7, +1.8] for all x ≤ 10⁹, with standard deviation
0.57 → 0.66 per decade. This supports the O(1) conjecture of Li (arXiv:2608.17517, §8), whose own data goes to about
5·10⁷. Proven: O(x^{1/6}) (Andersson 1998).

## Open problems (precise)

1. **The exponent.** Is the lucky error exponent a true constant, and is it 1/3?
   - The effective number m\* of independent pieces fits 0.1·(ln x)² (γ = 2.06 ± 0.22), which is consistent with
     β = 1/3 through the self-consistency relation 2β/(1−2β) = γ.
   - But m\* ∝ x^{0.12} fits equally well on 10⁵–10¹⁰.
2. **Cross-term lemma** (`proofs.md` §4c). Over dyadic ranges, Σ_{m<m′≤M} Cov(e_m, e_{m′}) ≤ 0.
   - Measured on lucky: −18% of Σ Var(e_m), almost entirely among the late pieces. The strongest pairs are m′ ≈ 2m.
   - Ruled out as mechanisms: the recursion's slope feedback, the small steps, "source nesting", E's own scale
     correlations, and single-bump linear response (which is positive).
   - Under this lemma and a small-step variance bound, the mean-square theorem gives rms |E| ≲ x^{1/(4(1−h))} (0.375 at
     h = 1/3). That is an invariance statement: exponents ≤ 1/2 are self-consistent. It is not a proven ceiling.
3. **Non-degeneracy** (`proofs.md` §4, L4). A gap bound for the step list ensuring J_{m+1} < J_m for m ≤ M. Needs gap
   results for lucky numbers (Dreeckmeier 2025 has some; not read).
4. **The full infinite sieve.** No theorem for any of the measured statistics. For primes, the analogues rest on
   Hardy–Littlewood-type conjectures.
5. **Oddities without explanation:**
   - lucky's error is self-similar under exact doubling (corr(E(y), E(y/2)) = +0.20, ≈ 0 at nearby ratios);
   - diffraction peaks only at denominators built from the early steps (2, 3, 7, …).

## Literature (checked) and gaps

**Checked:**
- Lucky numbers: Gardiner–Lazarus–Metropolis–Ulam (1956); aₙ ~ n log n: Hawkins–Briggs (1957/58); explicit bounds:
  Sanna (arXiv:2604.07142); exact formula and gaps: Dreeckmeier (arXiv:2511.11657).
- Sieve-generated sequences: Wunderlich (Canad. J. Math. 18, 1966) and Buschman–Wunderlich (19, 1967), read in full.
  First and second asymptotic terms only; same error recurrence as used here; nothing on fluctuations.
- Prime analogues: Lemke Oliver–Soundararajan (last-digit bias); Montgomery–Soundararajan (number variance); Torquato,
  Zhang and de Courcy-Ireland (primes hyperuniform class II, conditional on Hardy–Littlewood).
- Josephus: Andersson (Acta Arith. 85, 1998); Li (arXiv:2608.17517).

**Gap:**
- **Briggs, Duke Math. J. 30 (1963) 297–312 could not be accessed.** Later papers cite it only for asymptotic terms.
- Wunderlich–Briggs (Illinois J. Math. 10, 1966) is also unread.

An expert with library access should check both before anything is published.
