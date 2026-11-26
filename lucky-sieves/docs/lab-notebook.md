# Lab notebook: lucky numbers and positional sieves

Raw working log of every experiment, prediction and miss, in the order they happened. Tags: ✅ confirmed · ❌ wrong / dead end · ❓ unexplained · 🔍 next. Script names (u*, p*) refer to `experiments/`.

## Weird list
(Unexplained or surprising observations. Numbering kept from the original notebook, whose items 1–10 and 12–21 concerned unrelated physics experiments and were removed.)
11. Primes act like ordinary disorder, apart from a −0.04 correlation between neighbouring gaps. → Same sieve mechanism as the 2016 "prime conspiracy", but it needs primes up to ~200 in the sieve, where the digit bias needs only up to 7.
22. Lucky numbers (a sieve by position, no divisibility) PREFER to repeat their last digit (14.52% vs 13.57% control, z = +25), the opposite of the prime conspiracy. They still avoid mod-3 repeats and have an even stronger gap anticorrelation (−0.047 vs primes −0.038).
23. Sieve depth: residue statistics are shallow (primes: z ≈ modulus; lucky: 3 steps), gap-to-gap correlations are deep (primes: still converging at z = 997; lucky: not at 10,000 steps). For lucky numbers, mod-3 repeats and twin density never converge under random thinning. → explained by #25.
24. Lucky numbers diffract only at denominators built from their own early sieve steps (2, 3, 7, …): no Bragg peak at 5, 11 or 25, a faint one at 13. Primes have peaks at every squarefree q.
25. Lucky numbers are more hyperuniform than primes (number variance/mean at L = 10⁴: 0.18 vs 0.30). Deleting by position removes exactly 1 in k, and random thinning can't copy that. The last ~36k sieve steps still add order (0.26 → 0.18). → At N = 1e9 with 25 window sizes: primes follow Montgomery–Soundararajan exactly; lucky numbers match the primes' slope at small L, then fall faster (0.07 vs 0.25 at L = 1e6).
26. Deleting by position always makes the variance ratio fall with L (0.02–0.33 at L = 1e5); deleting with a probability (Hawkins) stays flat (0.90). Lucky numbers' own phase adds extra order (0.11 vs 0.33 random phase). → explained in P2 except the 0.11: Hawkins = (1 − ρ)·40/41 = 0.921; a positional step adds ≤ 1/4 variance when k < window count, and 1/k (like random) when k > it.
22b. → sign of #22 explained (P3): a positional step ties together elements exactly k places apart; 7 places ≈ value gap 20–22 and 9 places ≈ 30–34 at those stages, and 20 and 30 end in 0. The periodic stage + random thinning gives 0.1532 vs real 0.1533.
27. What matters is a common origin, not the alignment: with the lucky step list fixed, starting every deletion at rank k, 1, k−1, 3 or 5 gives the same 0.113–0.119; per-step phases (k/2, random) give 0.32–0.36. Coherence only helps with the sieve's own step sizes (Hawkins steps: 0.28 vs 0.33).
28. ~~The independent-offset Markov chain (P2) predicts the random-phase positional sieves 0.02–0.03 too low at every L (0.567/0.438/0.307 vs 0.585/0.46/0.34), for lucky and Hawkins step lists alike. Some correlation between a step's offset and the window count that the model drops?~~ → solved (P5): late steps (k > rank of x) still hit windows when offsets are random; the all-steps chain matches to 0.01. ✅
29. [THEORY, round 3: self-consistent closure P13 reproduces the whole curve within 0.01–0.03] Common origin (lucky's own sieve) gives 0.11 at L = 1e5 vs 0.31 for the best independent-offset model: 3× more order, and no theorem for it. → mechanism found numerically (P6–P9): with a common origin, late-step hits count the STEP LIST in intervals (A/m, B/m], so their noise is the step list's own (sub-Poisson) count noise. A smoothed list gives 0.039, a Poisson list no gain; late hits 2–5× sub-Poisson; same thing as the small error term (x^0.32) and its saturation. Quantitative theory still missing (a delay equation gets only ~1/3 of the size). ❓ 🔍
30. The depth-4 model's repeat rate dips BELOW the null for p < p* = 0.03543 (exact), but the crossover moves with depth (ln x ≈ 101 → 93 → 76 for depth 4, 5, 6). The far-out sign of the lucky last-digit effect is unknown. ❓
31. [P10: L_half ≈ 0.038·x/ln x in the top two decades; 10–40× shorter than primes/Hawkins/random] Lucky's counting-function error is SHORT-MEMORY: rms[E(x+L) − E(x)] on [1e8, 1e9] saturates at √2·rms(E) from L ≈ 1e7, while primes, Hawkins and random-phase sieves still grow at L = 1e8. Why ~1e7: is it the rank scale A ≈ x/ln x? ❓
32. Self-reference: in lucky's own sieve the step list IS the sequence, so late-step noise = the sequence's own count noise at smaller scales (A/m). A fixed-point (renormalization) equation for r(L) or for E is the natural next object. 🔍
33. [P14: mechanism found: pointwise E(x) ≈ −Σ_m E(c_m/m), each piece inherits its source's short memory, so all forget together at L ~ x/ln x; exponent still open] The fixed-point theory matches r(L) for L ≲ 0.003x but does NOT make the variance level off at L ≈ 0.03x, which is where lucky's error decorrelates. Whatever produces the plateau (and the x^0.32) is still missing. ❓ 🔍
34. [Li 2026 §8 CONJECTURES this (O(1)), numerics to 5e7; ours to 1e9] Coherent Josephus has bounded number variance (≈ 0.55) and a counting error that stays within ±3 up to 1e9 (sd ~0.6, slow growth); Andersson only proves O(x^{1/6}). ❓ (check Li 2026)
35. [P17: drift branch disfavoured; map h → f(h) ≈ identity, marginal] Exponent fork: m* ∝ (ln x)^2 (β = 1/3, a clean conjecture) or m* ∝ x^0.12 (β → 1/2) fit 1e5–1e10 equally well. Deciding needs ~1e12+ or a derivation of m*. ❓ 🔍
36. [P20/P21: universal across lucky, ludic, even lucky, lucky 1 mod 3 (0.337 ± 0.009 top decade); the clean designed-list map has an attracting fixed point ~0.35–0.38: candidate mechanism] Fossil test: the self-referential exponent (0.35–0.36) does not depend on the first 20–50 steps, while designed (non-self-referential) lists keep whatever h they are given. What selects 0.35 in the self-referential case? ❓ 🔍
37. Lucky's counting error is self-similar under exact doubling: corr(E(y), E(y/2)) = +0.20, while nearby ratios (1.9–2.2) give ≈ 0. Maybe a fingerprint of the odd-number base (step 2). ❓

## Entries
- **T7** Last-digit repeats: real 16.75%, sieve model (primes ≤ 7) 16.78%; mod 3: 43.50% vs 43.71% → conspiracy = small-prime sieve. ✅
- **T7** Gap correlation −0.0339: sieve model −0.001 (z=5) → −0.031 (z=97) → −0.033 (z=199), then ±0.003 noise. Same mechanism, deeper sieve. ✅

## First lucky-number experiments
- 🔍 unknown (no hits in the novelty check): consecutive-residue bias of lucky numbers, sieve-depth spectrum

- **U1** novelty: no source on residue bias in lucky numbers or the Hawkins sieve (closest: Holt, prime biases as transient sieve dynamics). Ran it: lucky last-digit ATTRACTION z = +25, mod-3 avoidance z = −15, gap corr −0.047 vs +0.005 (z = −104). ✅ new-ish
- **U2** depth spectrum (n ∈ [1e6, 1e7], 4 seeds): primes rep10/rep3 z=7, rep4 11, rep7 17, corr2 47, twins 499, corr1 997 (still drifting). Lucky rep10 and rep7 k=3, rep4 k=6, corr2 150, corr1 > 10,000, rep3 and twins never. Lucky attraction = gap 6 −1.76 pts, gaps 18/20/30 +0.5–0.65 pts. ✅/❓
- U2 mechanism guess: depth ≈ the span the statistic looks at (residue: the modulus; gap pairs: up to the max gap ~ (ln N)² ≈ 260). Probably the known H–L singular-series idea (tuples need primes beyond their diameter). Possible follow-up: does depth(corr1) grow like (ln N)²?

- **U6** novelty: prime diffraction known (Torquato et al. 2018, dense Bragg peaks, hyperuniform); lucky numbers: no hits. Ran: lucky Bragg peaks only at q built from 2, 3, 7 (k = 3 model matches to 0.02%), faint 13 from deep steps; number variance/mean at L = 10⁴: lucky 0.18, primes 0.30, k=3 model 0.78, k=10⁴ model 0.26. ✅ new-ish (no hits)
- (done in U7) (a) is "positional deletion ⇒ hyperuniform" general? (random-k positional sieve vs Hawkins probabilistic sieve); (b) full map of lucky Bragg denominators vs products of lucky numbers (does 5 appear via the 15-step?); (c) hyperuniformity exponent vs N.

- **U7** Torquato 2019 check (partial read): primes hyperuniform class II only for windows L ~ M (dyadic); short windows follow Montgomery–Soundararajan. No lucky numbers or general sieves in the paper. ✅ comparison done
- **U7** Numba Fenwick-tree lucky sieve: identical to the numpy version, 75× faster; 1e9 in 166 s.
- **U7** Reversed conspiracy vs 2 nulls (Bernoulli, Hawkins on the same support): lucky rep10 0.1533 vs 0.1439 / 0.1441 (z = +90 / +185); rep3 −56; corr1 −0.041 vs 0. Robust. ✅
- **U7** Number variance, 25 L, N = 1e9: primes = M–S formula (validates the method); lucky slope −0.0725 vs primes −0.049, 0.071 vs 0.248 at L = 1e6. ✅
- **U7** Positional vs probabilistic: all 4 positional variants fall (odd steps 0.02, lucky 0.11, Hawkins-steps 0.28, random phase 0.33 at L = 1e5); Hawkins flat 0.90. ✅
- **U7** First run crashed with a garbage value (~1.6e10); identical rerun clean. Likely concurrent Numba cache compile. Guard added. ❓ (transient)
- Wrote lucky_numbers.md (summary: found / how tested / new vs known).

- **U8** Phase test: common-origin hypothesis ✅ (5/5 coherent phases equal; 3/3 incoherent lose it); coherence + own step sizes both needed ✅. Last-digit excess is set by the early steps' phase, not coherence.
- **U8** Worker said "identical to lucky: False" in v1, while the same comparison in a single process was True. Cause: Numba cache race after editing sieves.py (same as the U7 crash). Fix: compile in the main process before the pool, and checksum the step lists. v2: True. ✅ fixed
- Literature sweep (~15 searches): known = origin (GLMU 1956), ℓ_n ~ n log n (Hawkins–Briggs), explicit bounds (Sanna 2026), exact formula (2511.11657), sieve-generated sequences (Erdős–Jabotinsky 1958, Briggs 1963, Wunderlich), Hawkins sieve RH/twins/tuples, OEIS residue-class lists. No consecutive-residue, gap-correlation, diffraction or number-variance results found. Unread risk: Wunderlich "with translated intervals". Added to lucky_numbers.md.
- Wrote mathoverflow_draft.md (not posted).

## Proofs (P1–P3), see proofs.md
- known: random thinning Var′ = q²Var + q(1−q)·mean (point-process textbook) → r′ = q·r + (1 − q); no run needed for that part
- closest neighbour for P2: Gorodetsky, arXiv:2111.00853 (variance of rough numbers: small primes exact, large primes random). Nothing on positional or lucky sieves. Nothing on random thinning of periodic sets or lucky last digits (Holt 2024 is primes only).
- **Lean setup**: elan 4.4.0 + Mathlib **v4.36.0** in lean/. v4.37.0-rc1's lakefile doesn't parse with its own Lake ("unexpected identifier" after doc comments), so the stable tag was used instead. Cache 9117 files, 7.1 GB, 3m14s. `lake build` 45 s. ✅
- **P1** Lean: ±1 lemma, survivor count m − ⌊m/k⌋, exact window count, strict |N′ − (1−1/k)N| < 1. ✅ proven
- **P2** Lean: over the k offsets, a step deletes exactly N/k on average, variance exactly f(1−f) ≤ 1/4. Paper: sd′ = q·sd ± 1. ✅ proven
- **P2** predictions: Hawkins (1−ρ)·40/41 = 0.921 vs 0.920–0.934 ✅; null A 0.834/0.826/0.823 vs 0.834/0.825/0.825 ✅; positional chain 0.567/0.438/0.307 vs 0.585/0.46/0.34 (shape ✅, 0.02–0.03 low ❓); cutoff heuristic r ≈ 1 − ρ_end/ρ_J ≈ log(X/L)/log X (M–S leading term).
- **P3** Lean (all n, decide only): steps 2, 3, 7, 9 → 32 residues mod 126; enumeration s(i); digits balanced (32 each per 630); coefficient table c_j (160 values). ✅ proven
- **P3** exact: R(p) = Σc_j x^(j−1) / Σx^j; R > null ⇔ p > p* = 0.0354341 (Descartes certificate, integer arithmetic). Relevant p = 0.20–0.26. Prediction 0.1532 vs real lucky 0.1533 on [1e7, 1e8]; null 0.1441 vs 0.1439/0.1441. ✅
- **P3** mechanism: excess = gaps 20 (+0.55), 30 (+0.30), 10 (+0.14) points; pair correlation at 20 and 22 is 1.72 vs 1.50 (step 7), at 30 it's 3.20 vs 3.00 (step 9). ✅
- 🔍 next: theory for the common-origin order (#29). Could the step-to-step offset correlation be written as a cocycle of the maps R → R − ⌊R/k⌋?

## Round 2 (pre-registered predictions, written BEFORE each run)
- Outside rough check (independent, not certified): lucky residual vs smooth fit ~11 at 1e7, grows ~x^0.30 (primes ~30, x^0.40; Hawkins ~128, x^0.46). Fourier in ln x: primes show zeta zeros, lucky nothing stable (blip γ≈53.5 below 1e5 only). Fit 1/p ≈ 0.271 ln x + 0.09.
- novelty: no source on the lucky counting-function error term or on common-origin vs random-offset sieves (2 searches; Briggs/Wunderlich still unread).
- **P4 prediction (#3)**, exact periodic-stage model at depth 4/5/6 vs support null, [1e7,1e8] (p4_predictions.txt): ATTRACT q = 5, 10, 11, 15, 17, 20, 21, 22, 30 (excess +0.0007 to +0.0088); AVOID q = 3, 13; unclear (model moves with depth) q = 4, 7, 8, 9, 12, 14, 16. Expect real ≈ depth-6 model within ~0.001, except q = 3 (known deep, #23).
- **P5 prediction (#28)**: random phase lets steps with k > rank(x) still hit windows at x (prob N/k); the earlier chain stopped at rank(x). (a) Chain over ALL steps → 0.585/0.46/0.34 within ±0.01. (b) A random sieve with delayed start (first deletion at rank k + U[0,k)) measures ≈ the old chain, 0.567/0.438/0.307 ± 0.01.
- **P6 prediction (#29)**, hybrid: coherent (start = k) for steps < K, delayed-random after; and the reverse. Guess (low confidence): the extra order lives in the late steps, so coherent-first-K stays ≈ 0.30 at L = 1e5 until K reaches steps with k ~ window count (~5000), then drops to 0.11.
- **P7 prediction (error term)**: lucky residual rms at 1e9 ≈ 40–50, exponent 0.25–0.35. If it is the same order as #29, the number variance should level off near 2·Var(residual) at large L.

- **P4 result (#3)**: 8/8 independent firm calls right in sign (3, 5, 11, 13, 15, 17, 20, 21; 10/22/30 = 5/11/15 since all lucky are odd). Real vs depth-6 model: within 0.0005 for 4, 5, 7, 8, 9, 11, 16, 20, 21; off 0.0006–0.0016 for 3, 12, 13, 15, 17 (multiples of 3 worst, as #23 says). ✅ (p4_predictions.txt, p4_measured.txt)
- **P5b result (#28)**: delayed-start random sieve 0.573/0.437–0.450/0.283–0.302 vs old chain 0.567/0.438/0.307 ✅ as predicted. Plain random − delayed = +0.012/+0.018/+0.047: the late hits are the #28 gap.
- **P6 result (#29)**: the guess was half right ❌/✅. Randomizing the first 300 steps (k ≤ 2221) changes nothing (0.113); randomizing more destroys the order gradually (k ≤ 3e4: 0.13, ≤ 1.2e5: 0.17, ≤ 3.9e5: 0.26, ≤ 1.4e6: 0.36 at L = 1e5). Coherent-first-K never gets below 0.24. So coherence is needed across ALL steps above a threshold that drops as L grows (L = 1e4: ~3e4; L = 1e5: ~1e4). rep10 in reversed runs flips 0.144/0.155 by seed: the early phase sets the digit excess (as U8 said).
- **Mechanism (new idea)**: with a common origin, a late step k hits a window at rank A iff k ∈ (A/m, (A+N)/m] for some m, so late-step noise = the STEP LIST's own count variance in those intervals (Poisson for random offsets). It explains the odd steps' 0.019, the Hawkins steps' small gain, the departure from the log law near L ≈ ln²x, and the threshold ~ A/(N·density) ∝ 1/L in P6. A delay equation built on it gets the sign and onset right but only ~1/3 of the size. ❓
- **P5a result (#28)**: chain over ALL steps (k ≤ total count) gives 0.586/0.462/0.337 vs measured random phase 0.585/0.46/0.34 (lucky steps); Hawkins steps 0.589/0.465/0.340 vs 0.594/0.475/0.335. ✅ #28 solved: random offsets let late steps hit windows below their own rank.
- **P8 prediction**: coherent grids with a SMOOTHED lucky step list (same density, less small-scale noise) → r(1e5) < 0.114; jittered (rougher) or Bernoulli step lists → r(1e5) between 0.114 and ~0.30; random grids → ≈ 0.31–0.36 whatever the list.

- **P7 result (error term)**: lucky rms residual 2.7/5.5/11.6/22.4/51.0 at 1e5…1e9, exponent 0.32 (outside check: ~11 at 1e7, x^0.30 ✅; predicted 40–50 at 1e9: 51, just above). Global and local fits agree. Primes 0.44, Hawkins 0.45–0.47, random-phase lucky steps 0.41, delayed 0.44 → the small error is a COMMON-ORIGIN effect. D(L) = rms[E(x+L) − E(x)] on [1e8, 1e9]: lucky plateaus at 72–74 from L ≈ 1e7, = √2·rms(E) = 72.2 ✅ (short-memory error; large-L number variance = 2·Var E). The others still grow at L = 1e8 (long-memory drift). Same thing as #29 ✅.
- **P8 result**: coherent grids, L = 1e5: Bernoulli steps 0.32–0.34 (no gain over random), lucky 0.114, smoothed-11 0.079, smoothed-101 0.039; random grids 0.31–0.36 for every list ✅ prediction. The order follows the step list's own regularity (its r at scale 100: 1.23 / 0.57 / 0.26 / 0.04). Jitter (±6) didn't roughen the list (r 0.54), so that variant tested nothing.
- **P9 prediction**: by step-size band, coherent late bands (k ≳ window count) delete sub-Poisson amounts (var/mean well below 1) and account for the gap; delayed-random bands are each ≈ Poisson (var/mean ≈ 1) and close to independent.

- **P9 result**: exact rank recursion reproduces the real lucky window counts (asserted). Absolute-k bands, L = 1e4: late bands var/mean coherent 0.47–0.68 vs delayed 0.87–0.92, and the gap is ~all diagonal (−0.14; band covariances ≈ −0.31·mean in both = the q² feedback). The 'bands independent' half of the prediction was wrong ❌. At L = 1e5 the absolute bands showed super-Poisson top bands that cancel (diag 6.3× total): a binning artifact (a window's rank moves through the band edges). Bands relative to the window's rank, late side: coherent 0.41/0.45/0.49/0.56 (L = 1e4) and 0.20/0.23/0.28/0.33 (L = 1e5) vs delayed 0.95/0.90/0.92 and 1.02/1.00/0.84 ✅ late hits are 2–5× sub-Poisson only with a common origin. (Small-k side and cross-band sums are still artifact-dominated: ignore.)

## Round 3
- **Lit (read in full)**: Wunderlich, Canad. J. Math. 18 (1966) 291–299: class ℜ = delete one arbitrary element per block of a_n survivors; theorems only on a_n ~ n log n (iff Σ d(k)/k ~ d(n) log n) and Chebyshev bounds. "The asymptotic character of l(n)/n is affected only by the first element eliminated at each execution", i.e. the offset sets the density constant (Thm 5: 1/σ_n ~ (r+1)/(r+2) log n). Buschman–Wunderlich, Canad. J. Math. 19 (1967) 559–570: "translated intervals" = all deletions start later by α_n (Eratosthenes' p² gap); a_n ~ n log n, second term ~ n log log n. Both use the same error recurrence as here (Hawkins–Briggs). NOTHING on error-term size, short intervals, variance, residues or self-reference. Briggs (Duke 1963) and Wunderlich–Briggs (Illinois 1966) not read; per citations they are about 1st/2nd/3rd asymptotic terms. Overlap risk: low.
- **Lit**: Torquato–Zhang–de Courcy-Ireland 1804.06279: primes in [M, M+L], L/M → β: hyperuniform class II (σ² ~ log R), conditional on Hardy–Littlewood; class I = bounded σ². No sieves or lucky numbers, nothing on the counting error. 1801.01541 is actually "The structure factor of primes" (Zhang–Martelli–Torquato).
- **Lit (Josephus, OEIS A000960)**: a(n) ~ π n²/4 (not n²/π); F(x) = 2√(x/π) + O(x^{1/6}) (Andersson, Acta Arith. 85, 1998). x^{1/6} = N^{1/3} in the count N; lucky x^0.32 ≈ N^{1/3} too: coincidence?
- **Paper check of a closure for E**: summing E(rank/m) over m as independent terms gives Var E ~ x (√x growth), not x^0.64. So the m-terms must cancel, or that closure is wrong.
- **P10 prediction (#31)**: the forgetting length L*(x) (autocorrelation of E down to 1/2) scales ∝ x (self-similar feeding: source height x/ln x, source shift L/ln x), not ∝ x/ln x. L*/x constant within ~20% across [1e6,1e7], [1e7,1e8], [1e8,1e9]. (x/ln x would make L*/x drop ~33% over the three decades; marginal resolution.)
- **P11 prediction**: per window, H_m = # steps whose m-th multiple lands in the window (late steps, k > N). Coherent: var/mean(H_m) ≈ the lucky step list's own r at length N/m, and H_m independent across m (Var Σ ≈ Σ Var). Delayed: each H_m Poisson, independent.
- **P12 prediction (Josephus)**: coherent Josephus (steps 3, 4, 5, … on the odds) has counting error growing like ≤ x^{1/6} (Andersson); random/delayed-offset Josephus much larger (~√N = x^{1/4}). Number variance: coherent far below random at the same mean count.

- **P10 result (#31)**: L_half (autocorrelation of E down to 1/2): lucky 1.4e4 / 7.0e4 / 6.1e5 at x ≈ 3e6 / 3e7 / 3e8 → L/x 0.0045 / 0.0022 / 0.0019, L/(x/ln x) 0.067 / 0.038 / 0.038. ❌ prediction (∝ x); the top two decades fit x/ln x exactly, the lowest is 1.8× off: x/ln x favoured, not proven. Bigger finding: lucky forgets 10–40× faster than primes (L/x ≈ 0.023–0.031), Hawkins (0.06–0.09) and random-offset lucky (0.05–0.08).
- **P11 result**: per-m late hits H_m: coherent var/mean 0.20–0.32 (L = 1e5), 0.41–0.57 (L = 1e4); delayed 0.94–1.08. Adjacent-m correlations ≈ 0 in both ✅. Var(Σ_m)/Σ Var = 0.68–0.76 in BOTH (the same q² feedback), so cross-m cancellation does not separate them ✅. The whole difference is per-m sub-Poisson noise = the step list's own. Small steps var/mean 0.002–0.005 (theorem 2c).
- **P13 (fixed-point theory)**: moment chain (μ, V) over the real steps; late-step noise × r_s(μ/m, R/m), m = ⌊R/k⌋ + 1, plus the m = 1 term (steps with k inside the window's rank range delete rank k itself; missed at first); r_s = the model's own r at lower heights (built upward). Stages: A (r_s = 1) 0.567/0.438/0.307 = old exact chain ✅; A2 coherent + Poisson steps 0.597/0.475/0.352 vs P8 0.57–0.58/0.45–0.46/0.32–0.34 (0.02–0.03 high); B (measured lucky r_s) 0.493/0.317/0.126; **C self-consistent 0.519/0.324/0.134 vs measured 0.510/0.298/0.114; [1e8,1e9]: 0.617/0.496/0.355/0.204/0.084 vs 0.626/0.493/0.341/0.183/0.071** ✅ no fitted parameters, within 0.01–0.03 (≤ 18%). Its own r(λ, h) table matches lucky data at heights 1e4–1e7 mostly within 0.01–0.04.
- **P13 error term**: at L = 0.03x the model's √(V/2) = 5.5/11.6/26/63 vs measured rms(E) 5.5/11.6/22/51 (exponent 0.35 vs 0.32), BUT 0.03x was read off the data and the model does not level off by itself (keeps growing at 0.1x–0.2x, where it breaks down anyway). Half there. ❓
- **P12 prediction (Josephus, out of sample)**: same P13 chain with the integer step list (no lucky input) predicts the coherent Josephus number variance within ~0.03; random/delayed Josephus ≈ independent chain; counting-error exponent ≤ 1/6 (coherent) vs ~1/4 (random).

- **P12 result (Josephus)**: validated vs OEIS A000960; count to 1e9 = 35682 = 2√(x/π). Number variance/mean at matched mean count μ = 1/3/10/30 on [1e8,1e9]: coherent 0.434/0.186/0.056/0.018 (≈ 0.55/μ: BOUNDED variance, class-I-like); random 0.97/0.98/0.95/0.94, delayed 0.96/0.98/0.97/0.96 (Poisson). Lucky at the same μ ≈ 0.8/0.71/0.66/0.61. Theory: independent 0.980/0.965/0.937/0.892 ✅; coherent 0.219/0.077/0.025/0.009 = right regime (∝ 1/μ) but ~2× low ❌ (prediction 'within 0.03' fails at μ ≤ 3). Likely cause: Josephus steps are dense (σ = 1 per rank), outside the small-σ closure (σ even had to be capped at 0.5).
- **P12 error term**: coherent Josephus F(x) − 2√(x/π) stays in [−2.7, +1.8] up to 1e9, sd 0.57→0.66 across decades (≈ log growth), far below Andersson's O(x^{1/6}) bound; local-fit residual exponent 0.03. Random offsets 0.41, delayed 0.28. So the 'x^{1/6} = N^{1/3} ≈ lucky x^0.32' link was a coincidence with a bound ❌. Unchecked: Shisheng Li, arXiv:2608.17517 (2026) may already sharpen Andersson.
- ⚠ One run of the Josephus error check printed max +16.7 / mean +1.59 on [1e7,1e9]; an identical rerun gave max +1.78 / mean −0.48 per decade. Same transient Numba behaviour as U7. Every reported sequence is guarded by exact-equality checks (lucky vs validated sieve; Josephus vs OEIS and 2√(x/π) count), but this check was not. ❓

## Round 4
- **Lit**: Li, arXiv:2608.17517 (read pp. 3, 17–18). Josephus = column 0 of Knuth's Tchoukaillon array; proven a(i) = πi²/4 + O(i^{4/3}) (Andersson's exponent, not improved). §8 CONJECTURES (54) √Ч = L + O(1), i.e. F(x) = 2√(x/π) + O(1), from numerics up to M ≈ 5e7 (range −1.1…1.8). The 1e9 data here extends that evidence (F − 2√(x/π) in [−2.7, +1.8], sd 0.57→0.66, slow growth). Li: closing the gap 'would require the correlations among the nearest-integer remainders across levels', i.e. cancellation of floor residues: the same idea as #33. Precedent: Erdős–Jabotinsky conjectured O(j) for the Tchoukaillon edge, proved by Broline–Loeb.
- **P14 prediction (#33, pointwise)**: E(x) = −Σ_m e_m(x) exactly (coherent identity C = x/2 − Σ J_m). Each e_m acts like lucky's own error at height ~x/(m ln x), so independence would give Var E ~ x. Prediction: strong cancellation, Σ Var(e_m)/Var(E) ≫ 1 (> 5), concentrated between neighbouring m (negative corr(e_m, e_m+1)). Alternative hypothesis (window level): increments at lag ~1e7 anticorrelated across m.

- **P14 result**: exact split validated (C(x) = real lucky counts; E = −Σ e_m to 1e-6). Pieces m = 1…32: rms 17.8 → 6.3 (~m^−0.30); Σ Var(e_m)/Var(E) = 1.6 only; neighbour correlations −0.20…+0.12; at lags 6e5 and 1e7 the same (0.69, 0.65). ❌ both the 'strong cancellation between m' prediction and the alternative hunch (anticorrelated neighbours at large L). Ran in 34 s (est 3 min).
- **P14b (log2 m-bins to 8192)**: bins m ≥ 1024 have rms 129–454 and correlation −0.93…−0.99 with the rest: they cancel almost exactly. That's bookkeeping (small steps k ≲ √rank have nearly exact totals by theorem 2c; splitting them by m makes big cancelling pieces). The real structure: late part (m < 128) rms 48, each octave of m adding ~equal variance (rms 18–26), nearly independent; small-step part rms 30, corr −0.21 with it.
- **P14c (pointwise self-reference)** ✅✅: e_m(x) vs lucky's own error at the source height c_m(x)/m, with c_m from the exact identity c_m = x/2 − m J_m − Σ_{m'>m} J_m': corr +0.977/+0.982/+0.983/+0.979/+0.973/+0.957/+0.944/+0.925 for m = 1/2/3/4/6/8/16/32, rms matching within 5%. (Using the final count C(x)/m instead fails for m ≥ 2: the 5% stage shift is many forgetting lengths at the source.) **Pointwise renormalization equation: E(x) ≈ −Σ_m E(c_m(x)/m) + small-step part, terms nearly independent.**
- **Forgetting (#33, #31)**: each piece forgets at L_half 1.0–2.0e6 for m = 1…32 (slow rise with m), E itself 6.5e5, small-step part 3e5. Mechanism: a piece inherits its source's memory; shifting x by L moves the source by ρL/m, and the source's own L_half ∝ height/ln(height), so all pieces forget at about the same L ~ x/ln x. That explains the levelling-off (all pieces decorrelate together; the small-step part is bounded and short-memory) and the x/ln x scaling of P10. Random offsets: a step's sawtooth {(c−φ)/k} decorrelates only when the rank moves by ~k, i.e. L ~ x, so no early levelling-off ✅ consistent with P7/P10. Exponent x^0.32 NOT derived: it needs the cutoff m*(x) of the self-similar range (consistency: (ln x)^{2α}(1−2α) ≈ m*^{1−2α}). ❓

## Round 5
- Existing local slopes of rms E (P7, decades 1e5→1e9): 0.31, 0.32, 0.29, 0.36.
- **P15 predictions**, exact pointwise decomposition per decade 1e5…1e10 (9000 points each, M = 256 individual pieces):
  (a) drift: β is effective, not constant; the local slope on [1e9,1e10] is in 0.36–0.45 (drifting up, maybe toward 1/2).
  (b) m*_eff = smallest K with Σ_{m≤K} Var(e_m) ≥ Var(E). An independent-pieces sketch predicts m* ∝ (ln x)^{2β/(1−2β)} ≈ (ln x)^1.8, ×~2 from x≈3e6 to 3e9; the alternative (cutoff at the hyperbola split √rank) predicts ×~26. Prediction: log-like growth, ×1.5–3.

- **P15 result** (exact pointwise decomposition, validated vs real lucky counts up to 4.5e8): rms E per decade 5.48 / 11.61 / 22.45 / 50.98 / **116.85** (1e5…1e10). Decade slopes 0.326, 0.286, 0.356, 0.360; half-decade 0.36 0.30 0.35 0.33 0.22 0.39 0.34 0.37 0.35. (a) ✅/❓ last slope 0.36 = bottom edge of the predicted 0.36–0.45; no clear drift (faint hint: first four halves 0.335, last four 0.36); nothing heading quickly to 1/2.
- (b) m*_eff = 15 / 23 / 21 / 32 / 57 → ×2.5 from 3e6 to 3e9 ✅ ((ln x)^1.8 sketch: ×2; √rank: ×26; predicted ×1.5–3). Fit ≈ (ln x)^2.4 (noisy); the consistency 2β/(1−2β) = 2.4 gives β ≈ 0.35 vs measured top slope 0.36. Var(e_m)·m^0.6/Var(e_1) stays 0.85–1.3 for m ≤ 256 at every height (the m^−0.6 law is universal). rms e_1 = 2.3/4.5/9.0/17.8/36.6 (slope 0.30, = E one level down). Σ Var(pieces)/Var E = 6.3/4.0/3.9/2.9/2.2: the cancellation weakens with height. Open: what sets m* (where the small-step part starts cancelling the pieces); that would derive β.
- Tree/Möbius route (paper): iterating E(x) = −Σ E(x_m) + ξ gives a tree; independent nodes make Var E node-count dominated → β → 1/2. So that route reduces to the same question (what cuts off/cancels beyond m*); no shortcut.

## Round 6
- **Lit**: Briggs, Duke 1963: NOT accessible (DOI 404, Project Euclid empty pages, zbMATH 403). The gap is noted in status.md.
- **P16 predictions** (per decade 1e5…1e10, individual pieces m ≤ 1024, block bootstrap with blocks ≫ L½):
  (a) m*_ps = smallest K where rms(Σ_{m≤K} e_m) reaches rms(E) (includes correlations). Its growth exponent γ in (ln x)^γ: the CI includes both 2 and 2.4 (5 points can't separate them).
  (b) cancellation ratio R = Σ Var(pieces)/Var E keeps falling but levels off above 1 (stable β).
  (c) the pieces that anticorrelate with the low-m sum sit at m ~ √rank/4 and up (steps k ≲ 4√rank), i.e. the hyperbola split: the scale tracks √x, not (ln x)².

- **P16 result** (pieces m ≤ 1024, 200 block-bootstrap reps):
  - (a) ✅ m*_eff = 15/23/21/32/57: γ = 2.18 ± 0.25, and forcing γ = 2 fits as well (χ² 12.0/4 vs 11.5/3), so β = 1/3 is compatible. m*_eff/(ln x)² = 0.094/0.103/0.070/0.084/0.119 ≈ 0.1, flat within noise. m*_ps (running-sum crossing, with correlations) = 48/74/152/182/315: γ = 3.3 ± 0.3 (γ = 2 rejected, χ² 23.8/4), but the consistency relation applies to m*_eff.
  - BUT ln-power vs x-power are indistinguishable: m*_eff ∝ (ln x)^{2.06 ± 0.22} (χ² 12.6) or x^{0.123 ± 0.013} (χ² 11.0). The first gives a stable β = 1/3; the second makes β drift to 1/2. Undecided at 1e5–1e10.
  - (b) ❌/RETRACTED: R = Σ Var/Var E depends on the piece cutoff M (M = 1024: 47.7/22.8/9.0/5.4/4.1; M = 256 in P15: 6.3/4.0/3.9/2.9/2.2). Pieces above ~√rank are split-small-step bookkeeping; a fixed M includes them at low heights (√rank = 203) but not at high ones (15338). So last round's 'cancellation weakening 6.3 → 2.2' was mostly √rank overtaking M, not physics.
  - (c) ❌: no single anticorrelating scale. Octaves beyond m*_ps correlate only −0.26…+0.19 (mostly −0.1…−0.2) with the low-m sum: the cancellation is spread across many octaves, not concentrated at √rank or (ln x)².

## Round 7
- Reframing: with pieces e_m ≈ E_S(A/m) (S = step list), Var E ≈ Σ_{m≤m*} Var E_S(A/m). For lucky S = itself, so ANY β is consistent; β is fixed only by how m* scales (γ = 2β/(1−2β)). Measurable version: build step lists with a designed error exponent h and measure the sieve's exponent f(h). No cancellation cutoff → f(h) → 1/2 for all h; a ln-power cutoff → f(h) = h. The fork is decided by f(1/3) vs 1/3. Josephus (integer steps, h ≈ 0, bounded E) gives f(0) ≈ 0 already.
- **P17 prediction**: f(h) = h within ±0.04 for h ∈ {0.2, 1/3, 0.4} (marginal map, β stable); f(0) ≈ 0 (log-like growth, like Josephus); f(1/2) ≈ 1/2.

- **P17 result** (designed step lists, 2 seeds each; each list's own error exponent lands on its h: −0.06, 0.17, 0.32, 0.39, 0.50):
  sieve error decade slopes (1e5→1e9), top slope in brackets:
  h=0: 0.20 0.16 0.07 / 0.17 0.19 0.09 → [0.07–0.09] (rms 11→30, growth stalling: Josephus-like ✅)
  h=0.2: 0.34 0.26 0.21 / 0.30 0.28 0.24 → [0.21–0.24]
  h=1/3: 0.41 0.34 0.32 / 0.38 0.37 0.35 → [0.32–0.35]
  h=0.4: 0.44 0.39 0.38 / 0.42 0.41 0.41 → [0.38–0.41]
  h=0.5: 0.48 0.48 0.48 / 0.47 0.50 0.50 → [0.48–0.50]
  lucky (self): 0.33 0.29 0.36.
  ✅ with the top-decade slope, f(h) = h within ±0.04 for every h; ❌ with the whole-range fit (h = 0: 0.15, h = 0.2: 0.27), because of an early transient that comes in from ABOVE and decays toward h.
  Meaning: a same-start sieve inherits its step list's error exponent. The drift branch (no cutoff ⇒ f(h) → 1/2 for all h) is disfavoured: low-h lists move AWAY from 1/2. So m* grows slower than any power of x, and lucky's β is stable. But the map is marginal (≈ identity), so it does not select 1/3: self-consistency is satisfied by any β, and lucky's value is set by its own history.

## Round 8
- **P18 prediction (fossil test)**: self-referential sieve (after K forced steps, k_i = the current i-th survivor, as lucky), variants V1 (first 20 steps = odd primes 3,5,7,11,…), V2 (first 50 = 3,5,7,9,…,101), V3 (lucky's start minus the step 7). Since the map h → f(h) is marginal, β is a fossil: the variants' top-decade exponents spread by ≥ 0.05.

- **P18 result (fossil)** ❌ prediction: top-decade exponents lucky 0.36, V1 primes 0.36, V2 odds 0.35, V3 minus-7 0.35, although the densities differ by up to 24% (C(1e9) 46.7M / 44.5M / 35.6M / 48.0M). NOT a fossil: the self-referential exponent looks universal, so something selects it, even though the designed-list map is ≈ marginal. 231 s (est 4 min).
- **P19 (theorem check)**: L3 exact at 576,032/576,032 pairs; propagation inequality never violated (M = 32…2048); non-degeneracy 100% for M ≤ 128, 96% at 512, 0% at 2048 (needs the gap condition). With the mean-rounding fluid (−½ per step), the approximant Â is within 37 (mean) of C at M = 128, about rms E. The first version (no ½) was off by ~26,000: a systematic ½ per small step, not a theorem error. The M = 512/2048 part of the first run was lost when the session dropped; the rerun took 34 s.
- **Lean**: Inheritance.lean: step_mono, step_lip, sieveCount_mono, sieveCount_lip (no amplification), contract_step, late_phase_bound (the inheritance inequality, abstract G, smooth Gs). Builds; standard axioms only. Two fixes needed (an omega-friendly div lemma; abs_add → abs_add_le).
- **Theorem written up** (proofs.md, Target 4): |C − Â_M| ≤ N_M + Σ_{m≤M}|G − G̃|(y_m); corollary exponent 1/(2−h) (0.6 at h = 1/3). L4 is a sketch; L2, L3, L5 are paper proofs. Josephus: the bound is trivial there (dense steps).

## Round 9
- Novelty: ludic numbers (A003309): no source on their counting-function error (1 search + OEIS).
- Finite-height fixed point of the designed-list map (P17 data): the solution of f_x(h) = h is ~0.45 (1e5→1e6), ~0.42 (→1e7), ~0.35 (→1e8). Lucky's own low-height slopes are 0.31–0.33, not 0.45. Either self-reference adds something, or the overshoot is a taper artifact of the design (amplitude × min(1, y/1e4)).
- **P20 prediction (universality)**: ludic, even lucky, lucky k+1, lucky 1 mod 3: top-decade (1e9→1e10) exponents all in 0.33–0.37; mean of all self-referential variants (with lucky and V1–V3) 0.35 ± 0.01. Hawkins (random self-reference) stays ~0.46.
- **P21 prediction**: moving the taper to 1e3 shrinks the low-height overshoot (decade-1 slope for h = 1/3 drops from ~0.40 toward ~0.35).

- **P20 result (universality)**, exact counts to 1e10, all validated (ludic and even lucky match OEIS; recursions exact against the sieves to 1e9). Decade slopes (1e5→1e10):
  ludic 0.305 0.315 0.363 **0.319**; even lucky 0.335 0.302 0.371 **0.338**; lucky 1 mod 3 0.295 0.358 0.353 **0.330**; lucky (P15) 0.326 0.286 0.356 **0.360**. 'lucky k+1' is NOT independent: its terms are even lucky − 1 (same sieve relabelled).
  Mean over the 4 independent sieves: top decade 0.337 ± 0.009; top two decades 0.349 ± 0.005 (SE across sieves). Within each sieve, decade-to-decade slopes move by ±0.03, more than the spread across sieves, so 1/3 is not excluded. Fossil variants (1e8→1e9) 0.35–0.36. Prediction 'all in 0.33–0.37': ✅ 3 of 4 (ludic 0.319 just below); mean 0.35 ± 0.01: ✅ for two decades, borderline for the top decade alone. 585 s (est 13 min).
- **P21 result** ✅: the overshoot is a taper artifact (it scales with the taper: 1e5 big, 1e4 moderate, 1e3 almost none). With taper 1e3 (list exponent → sieve top slope): 0.17 → 0.24, 0.31 → 0.32, 0.38 → 0.38, 0.49 → 0.48 (mid decades 0.24/0.34/0.38/0.47). So f(h) > h for low h and f(h) < h for high h: an ATTRACTING fixed point near 0.35–0.38 (slope ~0.75). Candidate explanation for #36: self-reference iterates f, so every self-referential sieve flows to its fixed point regardless of start. One seed per point. 237 s (est 5 min).

## Round 10
- Convergence speed from existing data: not testable. The universal sieves start within ±0.03 of each other, the size of the decade-to-decade noise. Replaced by a quench test (P23).
- **P22 prediction**: clean map (taper 1e3, 8 h × 4 seeds), linear fit near the fixed point: slope s in 0.6–0.85 (< 1, attracting); fixed point h* (top decade 1e7-8 → 1e8-9) within ±0.03 of the universal same-decade mean 0.358.
- **P24 prediction**: random offsets on the same lists give slopes 0.45–0.5 for both h = 0.2 and 0.5 (random map fixed point ~1/2, matching Hawkins).
- **P23 prediction (quench)**: self-referential sieves forced from h = 0.5 / 0.15 lists up to 1e6 show exponents pulled toward their h in decades ≤ 1e7, then relax toward ~0.35 by 1e8–1e9 (h = 0.5 run ≤ 0.42 at the top decade; h = 0.15 run ≥ 0.28).

- **P22 result**: clean map, 32 lists (8 h × 4 seeds). Linear fit f = a + s·h_list: top decade s = 0.802 [0.767, 0.837], **h* = 0.381 [0.363, 0.401]**; last-two-decades s = 0.749 [0.717, 0.787], h* = 0.389 [0.374, 0.407]. ✅ attracting (s < 1); h* within ±0.03 of the universal same-decade 0.358 ± 0.003 ✅, but the universal value sits just below the CI: ~1.5σ tension (as suspected). Likely contributor: list exponents measured on 1e4–1e7, sieve slopes on 1e8–1e9. 597 s incl. P24 (est 12 min).
- **P24 result**: random offsets on designed lists: h_list 0.165 → slopes 0.35, 0.43, 0.39; 0.486 → 0.34, 0.45, 0.49. Low h pushed up strongly, high h stays at ~0.49: consistent with a random-map fixed point near 1/2 (Hawkins ~0.46). ❌/partial: h = 0.2 top slope 0.39 < the predicted 0.45.
- **P23 quench**: v1 broke at the handoff (the 'i-th survivor' index restarted below the last forced step: steps reused, density defect, rms jumped ×10–100 at 1e8). Design flaw, not physics. v2 (continuous handoff; control with lucky's own steps reproduces lucky exactly): forced h = 0.5 → slopes 0.40, 0.44, 0.39, **0.345** ✅ relaxes back to the universal value. Forced h = 0.15 → still a jump at 1e7→1e8 (rms 16 → 190): the step DENSITY kinks at the handoff (the designed list's sieve has its own density constant), giving a smooth bump the local fit can't absorb. Inconclusive; needs a density-matched handoff or a kink-insensitive error measure. 150 s + 197 s.

## Round 11
- **P25 prediction**: with list exponents measured at matched heights (list heights ≈ sieve heights / ln x), the per-decade fixed point h*(x) tracks the universal sieves within ±0.02 in each decade pair (universal 0.314, 0.319, 0.358), removing the ~1.5σ tension. Mean-square cross terms E[(1−λ)Δ_{m+1}e_m] are ≤ 0 on average (P14 showed negative correlations), so variances add.
- Paper (conditional mean-square theorem): if the cross terms are ≤ 0 (or summably small), E[Δ_1²] ≤ E[Δ_{M+1}²] + Σ_{m≤M} E[e_m²]. With E[e_m²] ≤ A(c/m)^{2h} and a small-step variance ≲ c/M, optimizing M gives rms|E| ≲ x^{1/(4(1−h))} (0.375 at h = 1/3, vs 0.6 worst case). Its fixed point is 1/2 (θ(h) − h = (1−2h)²/(4(1−h)) ≥ 0): it bounds but cannot select 0.35.

- **P25 result (matched heights)** ❌: per decade pair, the fixed point h* = 0.367 [0.357, 0.378] / 0.401 [0.384, 0.422] / 0.305 [0.284, 0.326] vs universal 0.314 / 0.319 / 0.358. It does not track; a/(1−s) amplifies the ±0.03 decade noise as s → 1 (s = 0.48 / 0.74 / 0.85). Pooled last two pairs: 0.367 vs 0.339. Conclusion: map fixed point ≈ 0.37 ± 0.03 (systematic: which list heights feed the sieve) vs universal 0.34–0.36. Consistent, not precise; no evidence of drift to 1/3. 183 s.
- **P25 part 2 (mean-square hypothesis on lucky, M = 128, 200 points in [1e8,1e9])** ✅ in aggregate: Σ_m E[e_m²] = 4990, Σ_m 2E[(1−λ)Δ_{m+1}e_m] = −2547 (negative; ≤ 0 for 74% of individual m), E[Δ_{M+1}²] = 891, so 891 + 4990 − 2547 = 3333 ≥ E[Δ_1²] = 2211. The cross terms cancel about half the piece variance. 656 s (a slow Python loop; est 2 min).
- **Lean**: sq_step and sq_telescope (the mean-square recursion inequality, per point; averaging is linear). Builds, standard axioms.
- **Mean-square theorem (conditional), paper**: E[Δ_1²] ≤ E[Δ_{M+1}²] + Σ E[e_m²] + 2Σ E[(1−λ)Δe] (proven, Lean per point). Under (H) Σ cross ≤ 0 (verified on lucky) and E[e_m²] ≤ A(c/m)^{2h}: with the worst-case small-step term (E[Δ_{M+1}²] ≤ N_M²), rms ≲ x^{h + (1−h)(1−2h)/(3−2h)} (0.43 at h = 1/3); adding (H2) E[Δ_{M+1}²] ≲ N_M (lucky: 891 ≪ N_M ≈ 10^4), rms ≲ x^{1/(4(1−h))} (0.375 at h = 1/3). The bound map's fixed point is 1/2, so it explains a ≤ 1/2 ceiling, not the 0.35 selection.
- **P26 quench salvage** ✅: a sub-window measure (10 local fits per decade) removes the handoff bump; the control reads ~0.02 high (0.341/0.320/0.370 vs 0.324/0.286/0.357). From above (h = 0.5): 0.437, 0.381, 0.369 vs control 0.370 (merged). From below (h = 0.15): 0.245 (first decade, one-fit) → 0.329, 0.332, 0.336 (sub), still ~0.03 under the control at the top. Attraction from both sides. 201 s.

## Round 12
- Wording fix: x^{1/(4(1−h))} is an INVARIANCE statement (h ≤ 1/2 maps to ≤ 1/2), not a proven ceiling: for h > 1/2 it gets worse (0.9 → 2.5), and a bootstrap needs an independent starting bound < 1/2. Corrected in proofs.md and status.md.
- **P27 prediction (cross-term mechanism)**: the λ-feedback (λ ≤ ~0.07/m) explains < 10% of the −2547 cross total; most of it is E[Δ_{m+1} e_m], dominated (> 50%) by the small-step part Δ_{M+1} correlating with the late pieces rather than late-late correlations.
- **P28 prediction (quench to 1e10)**: on the sub-window measure, the h = 0.15 quench is within 0.015 of the control in the decade [1e9,1e10]; the h = 0.5 quench stays merged.

- **P27 result**: with 2000 points the cross total is −879 (−18% of Σ E[e²] = 4907), not −2547 (the 200-point estimate was noisy). λ-feedback ≈ 0% ✅ (< 10% as predicted); small-step part 3% (centred ≈ 0) ❌ (predicted > 50%); late-late 98.5% (centred −886): a genuine anticorrelation among the late pieces. 13 s (vectorized; the old loop took 656 s).
- **P29 (source nesting)** ❌: the source-band pairs carry only −32 of −886. The most negative partner of e_m is at m′ ≈ 2m (1→3, 6→13, 11→24, 12→26, 13→28); the rest is diffuse (mean pair corr ≈ −0.1). Lucky's own E(y) vs E(y/2) correlate +0.23 (vs E(y/ln y) −0.10), so the piece anticorrelation is NOT inherited scale structure; it comes from the recursion coupling (y_m depends on all the higher pieces). Caveat: the scale correlations used one wide fit over [1e6,1e8].
- **P28 result (quench to 1e10, sub-window measure)**: control 0.341 0.317 0.369 0.361; from h = 0.15: 0.328 0.331 0.331 0.334; from h = 0.5: 0.429 0.375 0.369 0.300. Both are inside the universal band (0.30–0.37) by 1e10, but they don't merge to a common value at the ±0.03 decade noise (from h = 0.5 overshot to 0.300; from below gap 0.027) ❌ for 'within 0.015'. Attraction into the band, not convergence to a precise value. 385 s (est ~8 min).
- **Soft budget reached on the cross-term proof**: written up as an open lemma (proofs.md, Target 4c): Σ_{m<m′} Cov(e_m, e_m′) ≤ 0 over dyadic ranges; lead: the m′ ≈ 2m structure.

- **P30 (impulse response, toy model)** ❌ for the sign: one inserted or deleted step moves J_m and J_2m the SAME way (corr +0.36…+0.81; opposite 15%), matching first-order analysis. Sawtooth phases correlate positively too (∫ψψ(2·) = 1/24). 70 s.
- **Fine scale correlation**: with narrow local fits, corr(E(y), E(y/λ)) ≈ −0.05…−0.02 for λ ∈ [1.9, 2.2] (−0.03 at the partner ratio 2.07), except a sharp +0.20 at exactly λ = 2. Cross-term thread CLOSED: open lemma 4c, five mechanisms ruled out.
- Final status.md rewrite for an outside number theorist (summary paragraph + proven / measured / models / open / literature).

## Time log (estimated → actual)
- T7 (prime sieve-depth check, z ≤ 1999): 20 s → 72 s
- U6: ~1 min → 39 s
- U8: ~1 min → 40 s (v1), ~1 min → 70 s (v2)
- U7: est 3 min → 167 s (crashed run 2:47 lost) · numba 1e8 bench 10.7 s
- U1: 60–90 s → 49 s (1 core) · U2: 1–1.5 min → 49 s (12 cores)
- Lean setup: est 5–15 min download → ~12 min wall, 3m14s actual download (two false starts: an interrupted clone left a corrupt index; the rc1 lakefile failed to parse)
- P3 exact: "seconds" → sympy term-by-term expansion >5 min, killed; Horner + Descartes 1.9 s certificate, 12 s with predictions
- P2 chain: bench 10–15 s/task → est 2–3 min on 12 cores → 154 s
- Lean proofs: Basic 4 compile rounds, Offsets 2, Periodic 2 (~22 s per check)
- Round 2: P4 18 s + 10 s · P6 est 3 min → 157 s (12 cores)
- P5a: est 3–4 min → 238 s (12 cores)
- P7: est ~4 min → 194 s (6 procs) · P8: est ~2.5 min → 66 s
- P9: est ~1 min each → L = 1e4 41 s (absolute bands); 439 s (relative bands, np.add.at slow); L = 1e5 22 s / 70 s
- Round 3: P10 seconds · P11 36 s + 69 s · P13 ~100 s per pass (single core) · plateau checks 23 s
- P12 Josephus: est ~5 min → 89 s (3 procs)
- P14 est 3 min → 34 s (numba prange, 12 threads); P14b 28 s
- P15: est 3 min → 174 s (12 threads; incl. 54 s lucky(4.5e8) sieve)
- P16: est 4 min → 335 s (+40%: bootstrap over 1025 pieces × 200 reps was slower than allowed for)
- P17: est 5 min → 217 s
- P18 fossil: est 4 min → 231 s (4 procs) · P19 rerun: 34 s · Lean Inheritance: 3 compile rounds
- P20 universality: est 13 min → 585 s · P21 taper: est 5 min → 237 s
- P22+P24: est 12 min → 597 s · P23 quench v1 150 s (flawed), v2 197 s
- P25: 183 s + 656 s (part 2, slow Python loop; est 2 min) · P26: est 4 min → 201 s
- P27 13 s · P28 est 8 min → 385 s · P29 ~20 s
