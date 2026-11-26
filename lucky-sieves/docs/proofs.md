# Proofs: what one sieve step does, and why lucky numbers repeat last digits

Three targets, in order: (1) the ±1 lemma for one positional step, (2) what one step does to the
variance-to-mean ratio of window counts, (3) the sign of the reversed last-digit effect.

| # | statement | status |
|---|---|---|
| 1a | ⌊b/k⌋ − ⌊a/k⌋ is within 1 of ⌊(b−a)/k⌋ | **Lean** `div_sub_div_bounds` |
| 1b | one step keeps exactly m − ⌊m/k⌋ of the first m elements | **Lean** `cnt_step` |
| 1c | after one step every window count is (1 − 1/k)·before, error < 1 | **Lean** `window_step_pm_one` |
| 2a | random step: r′ = q·r + (1 − q), so r → 1 − ρ | paper proof (textbook thinning identity) |
| 2b | positional step, any window: sd′ = q·sd ± 1 | paper proof (from 1c) |
| 2c | positional step, averaged over its offset: mean exactly N/k, variance exactly f(1−f) ≤ 1/4 | **Lean** `offset_mean`, `offset_var`, `offset_var_le` |
| 2d | iterating 2c over the real step list (independent-offset model) | exact Markov chain, numbers only |
| 3a | lucky sieve after steps 2, 3, 7, 9 = 32 residues mod 126, for all n | **Lean** `S3_iff`, `S3_periodic`, `s_spec`, all n |
| 3b | the coefficient table of the repeat-rate formula, and last-digit balance | **Lean** `cTab_values`, `digits_balanced` (`decide`) |
| 3c | R(p) as an exact rational function; R(p) > null ⇔ p > p\* = 0.035434… | exact rational arithmetic + Descartes certificate (Python, no floats) |

Every Lean theorem uses only the standard axioms (propext, Classical.choice, Quot.sound); none uses
`sorry` or `native_decide`. The finite checks use plain `decide`, checked by the kernel.

---

## Setup

A sorted sequence is a set S of natural numbers. `cnt S n` is the number of elements of S below n, so an
element n of S has rank `cnt S n + 1`. **One positional step of size k** deletes the elements of rank k, 2k, 3k, …,
which is exactly what the lucky sieve does at each step.

A **window** is a value interval [x, y). Because S is sorted, the elements in a window are the ranks (a, b]
with a = cnt S x and b = cnt S y. So everything about value windows reduces to rank intervals.

The **variance-to-mean ratio** r of a window count N (over many windows of the same length) is Var N / E N.
Poisson gives r = 1. Smaller r means more regular.

---

## Target 1: the ±1 lemma

**1a (Lemma 1).** For k > 0 and a ≤ b: ⌊(b−a)/k⌋ ≤ ⌊b/k⌋ − ⌊a/k⌋ ≤ ⌊(b−a)/k⌋ + 1.

*In plain English:* the number of multiples of k in a stretch of length d is ⌊d/k⌋ or one more. It never
depends on where the stretch starts by more than one.

*Proof.* Write b = a + d. Division with remainder gives ⌊(a+d)/k⌋ = ⌊a/k⌋ + ⌊d/k⌋ + [a mod k + d mod k ≥ k],
and the bracket is 0 or 1. ∎

**1b (survivor count).** After one step of size k, exactly m − ⌊m/k⌋ of the first m elements survive.

*In plain English:* among ranks 1…m, the deleted ones are k, 2k, …, and there are ⌊m/k⌋ of them.

*Proof.* Induction on n. Moving n past one more element of S raises m to m + 1, and that element is deleted
exactly when k divides m + 1, which is also exactly when ⌊(m+1)/k⌋ = ⌊m/k⌋ + 1. ∎

**1c (window ±1).** For any window holding N = b − a elements before the step, the count after is
N′ = (b − ⌊b/k⌋) − (a − ⌊a/k⌋), and |N′ − (1 − 1/k)·N| < 1.

*In plain English:* one positional step thins **every** window by exactly the factor 1 − 1/k, up to less than
one element. A random step with the same rate would miss by about √(N/k).

*Proof.* The exact formula is 1b applied at both ends. Then N′ − (1 − 1/k)N = N/k − (⌊b/k⌋ − ⌊a/k⌋).
From k⌊n/k⌋ ≤ n < k⌊n/k⌋ + k at n = a and n = b, this lies strictly between −1 and 1. ∎

Lean: `lean/LuckyProofs/Basic.lean`.

---

## Target 2: variance-to-mean ratio, one step at a time

### 2a. Random step (keep each element independently with probability q)

**Theorem.** Var N′ = q²·Var N + q(1−q)·E N and E N′ = q·E N, so

  **r′ = q·r + (1 − q)**, i.e. r′ − 1 = q·(r − 1).

*In plain English:* every random step pulls the ratio toward 1 (Poisson) by the factor q. So r = 1 is the only
fixed point, and it attracts.

*Proof.* Given N, N′ is Binomial(N, q). By the law of total variance,
Var N′ = E[Nq(1−q)] + Var(qN). ∎ (This is the standard thinning identity for point processes. It's **known**.)

**Iterated.** After steps with keep-probabilities q₁, …, qₙ, r − 1 = (∏qᵢ)(r₀ − 1), i.e.
**r = 1 − ρ + ρ·r₀**, where ρ = ∏qᵢ is the surviving fraction.

**Hawkins sieve.** Each probability depends on the earlier survivors X < x. Conditioned on those, a window far
above them is thinned independently. Its own internal deletions change things only by O(L/x). So in one
realization the window counts across x have ratio 1 − ρ(x), where ρ is the density relative to the starting set.

**Comparison with the data.** The measured statistic subtracts a 41-window running mean. For a ratio that
doesn't depend on L, that multiplies it by exactly 40/41.

| | prediction | measured (U7, N = 10⁸) |
|---|---|---|
| Hawkins on all integers | (1 − ρ)·40/41 = **0.921** | 0.920–0.934 over L = 10…10⁵ |
| null A (Bernoulli on 1, 3 mod 6), L = 10 / 46 / 1000 | 1 − p + p·Var₀/μ₀, × 40/41 = **0.834 / 0.826 / 0.823** | 0.834 / 0.825 / 0.825 |

So the Hawkins sieve stays flat because each step contracts r toward 1. Its value is 1 − ρ ≈ 0.94 (×40/41 ≈ 0.92),
not exactly 1. The "0.90" quoted before was the noisiest point (L = 10⁵, only 900 windows). The other six
L values give 0.92–0.93.

### 2b. Positional step, any window (deterministic)

**Theorem.** Over any family of windows, |sd(N′) − q·sd(N)| ≤ 1 and |E N′ − q·E N| < 1, with q = 1 − 1/k.
So r′ = q·r + O(√(r/μ) + 1/μ), where μ = E N.

*Proof.* By 1c, N′ = qN + θ with |θ| < 1 for every window. The standard deviation is a norm (on centered
variables), so sd(N′) ≤ q·sd(N) + sd(θ) ≤ q·sd(N) + 1, and the same bound holds the other way round. ∎

*In plain English:* a positional step can add at most one element's worth of spread per window, whatever the
window size. A random step adds √(μ(1−q)), which grows with the window.

### 2c. Positional step, averaged over its offset (exact)

Suppose the step deletes the ranks i with k | i + r, and the offset r is spread evenly over its k values. (As a
window slides through a long sequence, its starting rank mod k does exactly that.)

**Theorem (Lean).** For a window holding N consecutive ranks:
- each offset deletes ⌊N/k⌋ or ⌊N/k⌋ + 1 elements (`del_cases`);
- the average deleted is **exactly N/k** (`offset_mean`; each rank is hit by exactly one offset);
- the variance over offsets is **exactly f(1 − f)** with f = (N mod k)/k (`offset_var`), so at most 1/4 (`offset_var_le`).

**Corollary.** If the offset is independent of the window count, then E[N′|N] = qN exactly and

  **r′ = q·r + E[f(1−f)] / (q·μ)**,

compared with r′ = q·r + 1/k for a random step.

*In plain English:* small steps (k much less than the window count) add essentially no randomness, at most
1/4 of a squared element. Large steps (k bigger than the window count) delete 0 or 1 element with
probability N/k, which is almost exactly what a random step does. **The switch happens at k ≈ window count.**
This explains positional vs random in one line: a random sieve pays 1/k of shot noise at every step, and a
positional sieve pays it only for steps bigger than the window.

### 2d. Iterating 2c over the real step list

The corollary turns into an exact Markov chain on the window count: N → N − ⌊N/k⌋ − Bernoulli(f). Running it
through the actual steps (lucky steps 3, 7, 9, …, or the Hawkins-sequence steps), for windows across
[10⁷, 10⁸] (script `p2_variance.py`, 154 s on 12 cores) gives:

| steps, independent offsets | L = 10³ | L = 10⁴ | L = 10⁵ |
|---|---|---|---|
| lucky steps: chain prediction | 0.567 | 0.438 | 0.307 |
| lucky steps: measured (U8 "random", 2 seeds) | 0.584, 0.586 | 0.459, 0.464 | 0.323, 0.355 |
| Hawkins steps: chain prediction | 0.570 | 0.439 | 0.308 |
| Hawkins steps: measured | 0.592, 0.596 | 0.478, 0.471 | 0.338, 0.331 |
| lucky's own sieve (common origin): measured | 0.510 | 0.298 | **0.114** |

The chain gets the level and the slope right, and the lucky and Hawkins step lists give the same answer,
as measured. It runs **0.02–0.03 low** at every L (see weird list).

**Closed-form heuristic.** If each step with k above the current window count μ adds 1/k and the smaller steps
add nothing, the sum telescopes to **r ≈ 1 − ρ_end/ρ_J**, where J is the first step with k > μ. For densities
that decay like 1/log, that is about **log(X/L)/log X**: the Montgomery–Soundararajan leading term, without its
constant. Numbers: 0.62 / 0.49 / 0.36 (heuristic) vs 0.60 / 0.47 / 0.33 (log formula) vs 0.57 / 0.44 / 0.31 (exact chain).

**What 2c–2d do not explain.** Lucky numbers themselves (all steps start at a common rank) reach 0.11 at L = 10⁵,
3× lower than any independent-offset model. There is no theorem for this.

The mechanism (round 2, numerical only, see logbook P5–P9). A step k with k > window count N can hit a window at
rank A only through a multiple m·k in (A, A+N]. With a common origin that happens exactly when k ∈ (A/m, (A+N)/m].
So the late-step noise in a window is the number of **step sizes** in those intervals, i.e. the step list's own count
fluctuations. With random offsets, each hit is an independent coin flip (Poisson). Four checks:
- **Same density, different step list (common origin, L = 10⁵):** Poisson-like steps 0.33 (no gain), lucky 0.114,
  lucky smoothed over 11 neighbours 0.079, over 101 neighbours 0.039. With random offsets, every list gives 0.31–0.36.
- **Late-step hit counts per window:** var/mean 0.20–0.33 with a common origin vs 0.84–1.02 with random offsets (L = 10⁵).
- **Hybrid sieves:** randomizing only the first 300 steps changes nothing. Coherence is needed for every step above a
  threshold that falls as L grows.
- **Where #28 came from:** the 0.02–0.03 shortfall of the 2d chain came from random offsets letting steps larger than x's rank
  still hit windows near x. Iterating the chain over all steps matches to 0.01.

For lucky numbers the step list is the sequence itself, so this is self-referential: their order at scale L is fed by their
own order at the smaller scales N/m.

**A self-consistent equation (round 3, numerical, `p13_fixedpoint.py`).** Track the window count's mean μ and
variance V through the real step list. Small steps add the theorem-2c variance f(1−f). A late step's hit variance is
multiplied by r_s = the sequence's own variance ratio at length μ/m and height R/m, with m = ⌊R/k⌋ + 1. Also include
the m = 1 hits: steps whose size lies inside the window's own rank range delete that rank. r_s is the model's own output
at lower heights, built upward, so no lucky data and no fitted parameters go in.

| L | 10³ | 10⁴ | 10⁵ | (on [10⁸, 10⁹]) 464 | 3162 | 21544 | 146779 | 10⁶ |
|---|---|---|---|---|---|---|---|---|
| lucky, measured | 0.510 | 0.298 | 0.114 | 0.626 | 0.493 | 0.341 | 0.183 | 0.071 |
| self-consistent equation | 0.519 | 0.324 | 0.134 | 0.617 | 0.496 | 0.355 | 0.204 | 0.084 |
| same equation, Poisson noise | 0.567 | 0.438 | 0.307 | 0.651 | 0.559 | 0.464 | 0.367 | 0.270 |

With Poisson noise it reproduces the exact independent chain (validation). The self-consistent version is within
0.01–0.03 everywhere (at most 18% at the largest windows).

Limits:
- It does not produce the levelling-off of the variance at L ≈ 0.03x, so the error-term growth x^0.32 is not yet
  an output. Read off at L = 0.03x, it gives 5.5 / 11.6 / 26 / 63 against the measured 5.5 / 11.6 / 22 / 51.
- Out of sample, on the Josephus sieve (regular steps 3, 4, 5, …), it gets the regime right (bounded variance, r ∝ 1/μ)
  but the size is about 2× low. There the steps are dense, so the small-density approximation behind the equation fails.
- It is a closure (Gaussian moments, independent m-terms, which P11 checked), not a theorem.

**Pointwise version (round 4, `p14_pointwise.py`).** The exact identity C(x) = x/2 − Σ_m J_m(x), where J_m counts the
steps whose m-th multiple lies below x's rank, splits the counting error into pieces e_m.

What was measured:
- Each piece is lucky's own error at a lower height: e_m(x) ≈ E(c_m(x)/m), where c_m = x/2 − m·J_m − Σ_{m′>m} J_{m′}
  is the rank count at the stage when those multiples act. The correlation is 0.92–0.98 for m = 1…32 and the sizes agree
  within 5%.
- So E(x) ≈ −Σ_m E(c_m(x)/m) + (small-step part), with the terms nearly independent.
- Each piece inherits its source's short memory, so all pieces forget together at L ∼ x/ln x. That is why the window
  variance levels off (weird #33) and why the forgetting length scales like x/ln x.

What is not derived: the growth exponent. Measured to 1e10, the local slopes are 0.33, 0.29, 0.36, 0.36, and the effective cutoff m* (the number of pieces whose variances add up to Var E) grows like (ln x)^2.4, not √rank. With piece variances ∝ m^−0.6 at every height, that gives β ≈ 0.35, consistent with the data, but nothing yet says why m* grows that way. Round 6: m* ∝ (ln x)^{2.06±0.22}, which is compatible with exactly (ln x)² and hence β = 1/3. But a small power x^{0.12} (β → 1/2) fits equally well on 1e5–1e10, so whether β is a true exponent is open.

Lean: `lean/LuckyProofs/Offsets.lean`.

---

## Target 3: the sign of the last-digit effect

### 3a. The periodic stage (Lean, all n)

Stopping the lucky sieve after its steps 2, 3, 7, 9 (odd numbers, then deleting every 3rd, 7th and 9th survivor)
leaves a set S with

  **n ∈ S ⇔ n mod 126 ∈ {1, 3, 7, 9, 13, 15, 21, 25, 31, 33, 37, 43, 45, 49, 51, 55, 63, 67, 69, 73, 75, 79, 85, 87, 93, 97, 99, 105, 109, 111, 115, 117}**

(32 residues, density 16/63).

*In plain English:* the first four sieve steps produce a pattern that repeats exactly every 126.

*Proof (Lean, `Periodic.lean`).* By 1b, the counting functions have closed forms: c₀ = ⌊n/2⌋, c₁ = c₀ − ⌊c₀/3⌋,
c₂ = c₁ − ⌊c₁/7⌋, c₃ = c₂ − ⌊c₂/9⌋. Shifting n by 126 shifts these by 63, 42, 36 and 32, which are multiples of
3, 7 and 9 where needed. So membership is periodic for every n (`omega`, no enumeration). The 32 residues are
then a finite check (`decide`). Lean also proves:
- s(i) = 126⌊i/32⌋ + R[i mod 32] is exactly the element of rank i + 1 (`s_spec`);
- each last digit 1, 3, 5, 7, 9 occurs exactly 32 times per 630 (`digits_balanced`).

(The general rule behind this: if S has period P with m elements per period, one step of size k gives period
P·k/gcd(m, k). So 2 → 6 → 42 → 126.)

### 3b–3c. The repeat rate, exactly

**Model.** Keep each element of S independently with probability p. **Null:** the same thinning applied to the
support {1, 3 mod 6} (the sieve after steps 2 and 3, which is what lucky numbers live on) at the same density,
i.e. keep-probability 16p/21.

**Theorem (formula).** The long-run fraction of consecutive survivors with the same last digit is

  **R(p) = Σⱼ₌₁¹⁶⁰ cⱼ xʲ⁻¹ / Σⱼ₌₀¹⁵⁹ xʲ**, x = 1 − p,

where cⱼ = (1/32)·#{i < 32 : s(i+j) ≡ s(i) mod 10} (table proved in Lean, `cTab_values`). The null is the same
formula with period 10 and c = (0, 0, ½, 0, 0, 0, ½, 0, 0, 1).

*Proof.* Every phase i survives with the same probability, so the left element of a consecutive pair has a
uniformly random phase. Given s(i) survives, the next survivor is s(i+j) with probability p(1−p)ʲ⁻¹. The cⱼ repeat
with period 160 because s(i + 160) = s(i) + 630 (Lean, `s_shift160`). Summing the geometric series gives the
formula. The ergodic step (long-run fraction = expectation) is the standard renewal-reward argument. ∎

**Theorem (sign).** R(p) > R_null(16p/21) **if and only if p > p\* = 0.0354341…**. For p < p\*, the inequality
reverses, with R − R_null ≈ −0.095·p as p → 0. At p → 0 both rates tend to 1/5, because the last digits are balanced.

*Proof (exact, `p3b_certify.py`).* Clearing the positive denominators turns R − R_null into p·Q₁(p), where Q₁ is
a polynomial of degree 166 with rational coefficients. Using integer arithmetic only, Descartes' rule of signs
after mapping each interval to (0, ∞) shows:
- Q₁ has no root in (0, 0.035433);
- Q₁ has exactly one root in (0.035433, 0.035435);
- Q₁ has no root in (0.035435, 1).

The signs at sample points finish the argument. ∎ (This is exact computer arithmetic in Python, not Lean.)

**Relevant range.** Real lucky density is 0.066, 0.057 and 0.050 at x = 10⁶, 10⁷ and 10⁸. That means
**p = 0.26, 0.23 and 0.20**, far above p\*. For density ~0.91/ln x, p only drops below p\* around ln x ≈ 100.

**Prediction vs measurement** (rates averaged over the true local density):

| range | model R | measured | null formula | measured null |
|---|---|---|---|---|
| [10⁶, 10⁷] | 0.1463 | 0.1459 (depth-3 sim), 0.1465 (real lucky) | 0.1371 | 0.1370 |
| [10⁷, 10⁸] | **0.1532** | **0.1533 (real lucky)** | 0.1441 | 0.1439 / 0.1441 |

The four-step periodic stage plus random thinning reproduces the real lucky repeat rate to within 0.0002.

**Why the sign is positive (mechanism).** A positional step of size k makes elements exactly k places apart
survive or die **together**. Those pairs come out over-represented.
- In the support {1, 3 mod 6}, 7 places apart is a value gap of 20 or 22. Step 7 boosts both: the pair
  correlation is 1.72 vs 1.50.
- At the next stage, 9 places apart is about 30–34: 30 goes 3.20 vs 3.00, and 32 and 34 go 1.60 vs 1.50.
- Gaps that are not a multiple of 7 or 9 places lose out (6: 2.71 vs 3.00; 14, 16: 1.35 vs 1.50).
- **20 and 30 end in 0**, so the boost lands on last-digit repeats. That's the whole +0.9 points. At x ≈ 10⁸
  the excess is gap 20 +0.55, 30 +0.30, 10 +0.14, and gap 6 −1.15 pushes mass toward the longer gaps.

So the sign is a coincidence of the first two step sizes: 7 places ≈ 20 apart and 9 places ≈ 30 apart. Primes have
no such echo: their sieve removes residue classes, which is why their consecutive pairs avoid repeats.

**Depth check (numerical).** Adding steps 13 and 15 changes the rate at x ≈ 10⁸ by less than 0.0005
(0.1554 → 0.1557 → 0.1550). So the stage after steps 2, 3, 7, 9 is what sets the effect. The crossover p\* does **not** survive deeper
steps: it moves from ln x ≈ 101 to 93 to 76. So the model predicts nothing reliable about the sign at astronomically large x.

---

## What is proven, what is a model, what is numerical

**Proven (Lean, all n):** the ±1 lemma; exact survivor and window counts for one positional step; the offset-average
mean and variance identity; the periodic stage after steps 2, 3, 7, 9, its enumeration, digit balance and the
coefficient table.

**Proven (paper, elementary):** the random-step identity r′ = q·r + (1 − q) (textbook); sd′ = q·sd ± 1 for one
positional step; the formula for R(p).

**Proven (exact computation, Python rationals):** R(p) > R_null ⇔ p > 0.035434… for the depth-4 model.

**Model, not theorem:**
- "periodic stage + independent thinning" as a stand-in for the lucky sieve's later steps;
- "offsets independent of counts" in 2c–2d.

Both models match the data closely: within 0.0002 for the repeat rate, and 0.02–0.03 for the variance ratio.

**Numerical only:**
- everything about the **full infinite** lucky sieve: its repeat rate, its gap correlation, and its variance ratio
  of 0.11 at L = 10⁵;
- whether the attraction persists as x → ∞.

A proof for the full sieve would need control of all the deep steps at once. For primes, the analogous statements
are still conjectural: Lemke Oliver–Soundararajan rest on Hardy–Littlewood, and Montgomery–Soundararajan on
similar hypotheses.

---

## Files
- Lean: `lean/LuckyProofs/Basic.lean` (target 1), `Offsets.lean` (2c), `Periodic.lean` (3a–3b). Build with
  `cd lean && lake build` (~45 s with the prebuilt Mathlib cache). `lean/AxiomCheck.lean` prints the axioms.
- Python: `p3_sign.py` (periodic stage, exact R(p)), `p3b_certify.py` (sign certificate + predictions),
  `p3c_depth_gaps.py` (depth check, gap decomposition), `p2_variance.py` (Markov chain, Hawkins/null predictions).


---

## Target 4: the inheritance law, upper bound (round 8)

**Setting.** Base set = odd numbers, c₀(x) = ⌊(x+1)/2⌋. Steps k₁ < k₂ < … (k₁ ≥ 2), same start (step j deletes
ranks k_j, 2k_j, …). c_j(x) is the count below x after j steps, and C(x) is the final count.

Notation:
- J_m(x) = #{j : m·k_j ≤ c_{j−1}(x)}: the number of steps whose m-th multiple falls below x's rank.
- T_m = Σ_{m′≥m} J_{m′}.
- g_j = k_j + j − 1, and G(y) = #{j : g_j ≤ y}.

| statement | status |
|---|---|
| **L1 (no amplification).** c ↦ c − ⌊c/k⌋ is monotone and 1-Lipschitz, so a whole sieve is too | **Lean** `step_mono`, `step_lip`, `sieveCount_mono`, `sieveCount_lip` |
| **L2 (exact identity).** C = c₀ − T₁, and c_{j−1} = c₀ − Σ_{m′} min(J_{m′}, j−1) | paper (two-line double count); checked exactly to 1e9 |
| **L3 (exact late recursion).** If J_{m+1} < J_m, then J_m = G((c₀ − T_{m+1})/m) | paper; checked at **576,032 of 576,032** non-degenerate (x, m) pairs, m ≤ 32, x ∈ [1e8, 1e9] |
| **L4 (non-degeneracy).** J_{m+1} < J_m for all m ≤ M if every gap between consecutive steps in [C/(M+1), c₀] is ≤ C/(M(M+1)) − 2 | paper **sketch** (inequality chain not written out in full); holds at 100% of points for M ≤ 128, 96% at M = 512, 0% at M = 2048 on [1e8, 1e9] |
| **L5 (small steps).** With the fluid F_M (c ← c − c/k + ½, summing (c/k − M − ½)₊ over steps with kM < c): \|T_{M+1} − F_M\| ≤ N_M = #{steps with kM < c} | paper (per step error ≤ ½ + dev/k, with dev ≤ j/2 ≤ k/2) |
| **Theorem (late-phase inheritance).** If G̃ is monotone with slope ≤ 1 and Â_M = c₀ − T̂₁ (where T̂_{M+1} = F_M and T̂_m = T̂_{m+1} + G̃((c₀ − T̂_{m+1})/m)), then under L4: **\|C(x) − Â_M(x)\| ≤ N_M + Σ_{m=1}^{M} \|G − G̃\|((c₀ − T_{m+1})/m)** | **Lean** for the inequality (`contract_step`, `late_phase_bound`); L3 + L5 on paper |

**Proof idea, in words.** Run the true recursion and the smooth one side by side. At each m the difference becomes
(1 − λ)·(old difference) + (list discrepancy at the source height), with λ ∈ [0, 1/m]. That holds because a larger
deletion count lowers the next argument, and G̃ has slope at most 1. So differences never grow; they only accumulate the
step list's own discrepancies at the heights (c₀ − T_{m+1})/m ≤ c₀/m. This is the "inheritance" mechanism, made rigorous.

**Why Â_M counts as noise-free.** It is built from c₀(x), the fluid evolution through the small steps (continuous and
piecewise linear in c₀), and the smooth G̃. It contains the list's early history (its density constant) but no rounding
noise.

**Corollary (explicit exponent).** If |G − G̃|(y) ≤ A·y^h (0 ≤ h < 1), N_M ≤ σc₀/M + O(1), and L4 holds at
M ≈ c₀^{(1−h)/(2−h)}, then **|C(x) − Â(x)| ≤ K·x^{1/(2−h)}**.
- h = 0, 1/3, 1/2 give 0.5, 0.6, 0.667, against measured exponents ≈ h. So the proven δ is 1/(2−h) − h (0.27 at h = 1/3).
- The trivial bound is about x/ln²x, so this is a genuine power saving.
- The loss is the triangle inequality: at M = 128 the bound's Σ|e_m| averages 590, while |C − Â| averages 37 (about the
  size of the true error, rms 51).
- (|G − G̃| ≤ |S − S̃| + 1, where S is the step list's own counting function: a sketch, since G counts k_j + j − 1.)

**Numerical check (`p19_theorem_check.py`, 200 points on [1e8, 1e9]):**

| M | non-degenerate | mean \|C − Â\| | mean \|T_{M+1} − F\| (proven ≤ N_M) | mean Σ\|e_m\| | violations |
|---|---|---|---|---|---|
| 32 | 100% | 70 | 85 (≤ 69,930) | 222 | 0 |
| 128 | 100% | 37 | 23 (≤ 21,258) | 590 | 0 |
| 512 | 96% | 50 | 14 (≤ 6,598) | 1,521 | 0 |

**Josephus (h = 0) as a test case.** The bound is trivial there. Josephus's count is ~√x and almost all of its steps are
"small" relative to c₀ = x, so N_M ≥ x/M already exceeds C(x). Andersson's O(x^{1/6}) (which exploits the integer step
list) is far better, and Li (2026, §8) conjectures O(1). The argument is built for sparse step lists (density → 0); it
says nothing new about Josephus.

**Gaps, plainly:**
- L4 is a sketch.
- L2, L3 and L5 are paper proofs, not Lean, though L2 and L3 are checked exactly on the data.
- The exponent 1/(2−h) is far from the measured h. Closing the gap needs the cancellation among the pieces e_m that the
  data shows, which the triangle inequality throws away.
- Gap conditions for the actual lucky numbers (needed for L4) are not proven. Dreeckmeier (2025) has gap results that have
  not been read.

**Fossil test (round 8).** Self-referential sieves with altered first steps have very different densities (C(1e9) from
35.6M to 48.0M), but the same top-decade exponent: 0.36 / 0.36 / 0.35 / 0.35 for lucky / odd primes ×20 / odds 3..101 /
lucky minus 7. So the self-referential exponent is not a fossil of the start; something selects it.


### Target 4b: mean-square version (round 11)

**Proven (Lean `sq_step`, `sq_telescope`; per point, then averaged):**

  E[Δ₁²] ≤ E[Δ_{M+1}²] + Σ_{m≤M} E[e_m²] + 2 Σ_{m≤M} E[(1−λ_m) Δ_{m+1} e_m],

with λ_m ∈ [0, 1] as in Target 4.

**Hypotheses (not proven; measured on lucky at M = 128 on [1e8, 1e9]):**
- (H) the aggregate cross term is ≤ 0. Measured: −2547, against Σ E[e_m²] = 4990.
- (H2) E[Δ_{M+1}²] ≲ N_M. Measured: 891, against N_M ≈ 10⁴.

**Conditional corollary.** Under (H), (H2) and E[e_m²] ≤ A(c₀/m)^{2h}, optimizing M gives
rms |C − Â| ≲ x^{1/(4(1−h))}: 0.375 at h = 1/3, versus 0.6 for the worst-case Target 4. Under (H) alone (worst-case
small steps), the exponent is h + (1−h)(1−2h)/(3−2h), which is 0.43 at h = 1/3.

**Limit (an invariance statement, not a ceiling).** The bound map θ(h) = 1/(4(1−h)) satisfies
θ(h) − h = (1−2h)²/(4(1−h)) ≥ 0, with its only fixed point at 1/2.
- **What it says:** exponents ≤ 1/2 are self-consistent, since θ(h) ≤ 1/2 iff h ≤ 1/2.
- **What it does not say:** it does not pull a weak bound down. For h > 1/2, θ(h) > h (h = 0.9 → 2.5).
- **What a bootstrap would need:** an independent starting bound below 1/2, which is not available.
- It cannot explain the measured 0.35 selection. That needs the cross-term cancellation (about −50% of the piece
  variance on lucky) as a theorem, not a hypothesis.


### Target 4c: the cross-term lemma, stated open (round 12)

**What is known (lucky, M = 128, 2000 points in [1e8, 1e9]; `p27_cross.py`, `p29_nesting.py`):**
- The aggregate cross term is **−879**, against Σ E[e_m²] = 4907: −18% of the piece variance. (The 200-point estimate of
  −2547 last round was noisy.) The mean-square bound E[Δ₁²] = 2662 ≤ 3945 holds.
- Decomposition:
  - λ-feedback: ≈ 0%;
  - small-step part: ≈ 3% (≈ 0 when centred);
  - **late-late correlations: 98.5%**, the same when centred (−886), so it is a genuine anticorrelation among the late
    pieces, not a mismatch of means.
- Ruled out as mechanisms:
  - the λ-feedback;
  - the small steps;
  - "source nesting" (a piece anticorrelated with the piece sitting at its own source height): the source-band pairs
    carry only −32;
  - inherited scale structure of E: lucky's own E(y) vs E(y/2) correlate **+0.23**.
- Where the anticorrelation sits: the most negative partner of e_m is at **m′ ≈ 2m** (1→3, 6→13, 11→24, 12→26, 13→28),
  with the rest spread thinly over thousands of pairs (mean correlation ≈ −0.1). It must come from the recursion
  coupling itself: e_m is read off at y_m = (c₀ − T_{m+1})/m, which depends on all the higher pieces.

**Open lemma (precise).** For a same-start sieve whose step list S satisfies |G − G̃| ≤ A·y^h and has short-memory error
(correlation length ≤ κ·y/ln y), the late pieces satisfy, over dyadic ranges x ∈ [X, 2X]:

  Σ_{1≤m<m′≤M} Cov(e_m, e_{m′}) ≤ 0.

This is weaker than the measured −18%, and it is all the mean-square theorem needs for its invariance statement. Getting
the measured exponent ≈ 0.35 (rather than only "≤ 1/2 is self-consistent") would need a quantitative version: a
cancellation fraction that grows with the number of pieces.

**Two more checks, both negative:**
- **Single-bump linear response** (`p30_impulse.py`: insert or delete one step at a random height, 3776 trials, exact
  recursion at x = 5·10⁸). J_m and J_{2m} move in the *same* direction (response correlations +0.36 to +0.81; opposite in
  only 15% of cases), as first-order analysis predicts. Pure sawtooth phases also correlate positively
  (∫ψ(t)ψ(2t) = 1/24).
- **Fine scale correlation of E** (narrow local fits): corr(E(y), E(y/λ)) ≈ −0.05 … −0.02 for λ ∈ [1.9, 2.2], and −0.03
  at the partner ratio 2.07. The one exception is a sharp **+0.20 at exactly λ = 2**: a dyadic self-similarity of
  lucky's error, unexplained.

**Status:** open, and closed as a research thread. The sign comes neither from the recursion's response to individual
bumps nor from E's own scale structure, so it must be a collective effect of many list fluctuations seen through the
recursion. The m′ ≈ 2m structure is the only lead.
