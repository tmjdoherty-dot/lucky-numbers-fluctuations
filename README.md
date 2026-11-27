Author: Thomas Doherty, with computational and proof assistance from Claude (Anthropic)

## Quick Questions

**What does "counting error" mean?**
E(x) = C(x) − S(x), where C(x) = #{lucky numbers ≤ x} and S(x) is a smooth
trend (a1·x + a2·x/ln x + … + a5·x/ln⁴x + a6) fitted separately on each
decade [10^k, 10^(k+1)]. So it's the fluctuation around a local trend, not
around a theoretical main term. Its rms grows roughly like x^0.33–0.36,
against about x^0.44 for the primes with the same procedure.

**Isn't the last-digit bias just missing residue classes?**
Essentially yes. After the steps 2, 3, 7, 9, lucky numbers lie in only 32
classes mod 126. Thinning those at random gives 15.32% repeats (observed:
15.33%), against 14.4% for integers ≡ 1, 3 (mod 6) at the same density.

**What do "sieve error" and "regularity" mean?**
For a step list k_j, let G(y) = #{j : k_j + j − 1 ≤ y}. "Regularity" is
|G − G̃| ≤ A·y^h for a smooth G̃ (smaller h = more regular). "Sieve error" is
how far the sieve's count is from an explicit approximant built from G̃.
The bound: error ≤ K·x^(1/(2−h)).

# lucky-sieves

**Lucky numbers are more orderly than primes, and the order comes from how the sieve deletes.**

This repo is a computational and formal study of the fine-scale statistics of [Ulam's lucky numbers](https://oeis.org/A000959) and other *positional* sieves: "delete every k-th survivor" instead of "delete multiples of p". The numerics are exact up to 10⁹–10¹⁰, and the key identities are proven in [Lean 4](https://leanprover.github.io/) with Mathlib.

> Lucky numbers: start with the odd numbers 1, 3, 5, 7, … The second one is 3, so delete every 3rd survivor. The next survivor is 7, so delete every 7th. Then every 9th, and so on. What's left (1, 3, 7, 9, 13, 15, 21, …) grows like n·log n, just like the primes.

## Results at a glance

| | lucky numbers | primes | random sieve (Hawkins) |
|---|---|---|---|
| consecutive terms share their last digit (on [10⁷, 10⁸]) | **15.33%** (more than random) | less than random ([Lemke Oliver–Soundararajan](https://arxiv.org/abs/1603.03720)) | 14.4% |
| number variance / mean, windows of 10⁶ near 10⁹ | **0.07** | 0.25 | ≈ 0.9 |
| counting-function error grows like | **x^0.33–0.36** | x^0.44 | x^0.46 |
| how quickly that error "forgets" | **≈ 0.04·x/ln x** | ~0.03·x | ~0.08·x |

What was found, in plain terms:

- **Reversed last-digit bias.** Consecutive primes avoid repeating their last digit. Consecutive lucky numbers *prefer* to. We traced this to the first four sieve steps (2, 3, 7, 9), which form an exactly periodic pattern (proven in Lean). An explicit formula from that pattern gives 15.32%, against the measured 15.33%. Predictions written down before measuring got the sign right for 8 of 8 other moduli.
- **Hidden order.** Counts of lucky numbers in long windows fluctuate far less than for primes. We show this comes from the same-start rule (every deletion grid shares an origin), which makes the sieve inherit the regularity of its own step list. Give the same sieve random offsets and the order vanishes.
- **An inheritance law.** A same-start sieve's counting error grows with the same exponent as its step list's counting error. That holds for designed step lists with any exponent h from 0 to ½, and we prove an upper bound for it (see below).
- **Apparent universality.** Every self-referential same-start sieve we tried has its error exponent attracted into a narrow band of about 0.30–0.37, whatever its starting steps (they change the density by up to 24%) and whatever its rule: lucky, [ludic](https://oeis.org/A003309), [even lucky](https://oeis.org/A045954), and lucky on 1 mod 3. The two-decade mean is 0.349 ± 0.005. Whether the true value is 1/3 is open.
- **Josephus sieve bonus.** For the [Flavius Josephus sieve](https://oeis.org/A000960), F(x) − 2√(x/π) stays within [−2.7, +1.8] for all x ≤ 10⁹. That supports the O(1) error conjectured in [arXiv:2608.17517](https://arxiv.org/abs/2608.17517) §8, which was checked to about 5·10⁷. The proven bound is O(x^{1/6}).

## What's proven vs. measured

Everything is labelled in [`lucky-sieves/docs/status.md`](lucky-sieves/docs/status.md), which is the one-page summary for mathematicians. In short:

| | |
|---|---|
| **Proven in Lean** (standard axioms only, no `sorry`, no `native_decide`) | one-step window lemma (±1), offset-averaged mean and variance, exact periodic structure of the first sieve steps, "errors never amplify" (monotone and 1-Lipschitz), the inheritance inequality and its mean-square version |
| **Proven on paper, checked exactly** | the decomposition C(x) = c₀ − Σ_m J_m(x) and its exact recursion (verified at 576,032 of 576,032 cases) |
| **Rigorous bound** | sieve error ≤ K·x^{1/(2−h)} when the step list's discrepancy is ≤ y^h. Weaker than the measured ≈ h, but a genuine power saving. One lemma (a step-gap condition) is only sketched. |
| **Measured only** | the last-digit bias, the number variance, the exponents, universality |
| **Open** | the value of the exponent (1/3?), a cross-term lemma that would make the mean-square bound unconditional (stated precisely in [`lucky-sieves/docs/proofs.md`](lucky-sieves/docs/proofs.md) §4c), and anything about the infinite sieve itself |

## Repo layout

```
lucky-sieves/
├── docs/
│   ├── status.md          ← one-page summary: proven / measured / open / literature
│   ├── proofs.md          ← all theorems, proofs, models and open lemmas
│   ├── lucky_numbers.md   ← the original numerical findings
│   └── lab-notebook.md    ← raw log of every experiment, prediction and miss
├── experiments/           ← Python (NumPy + Numba): one script per experiment, plus its *_results.txt
└── lean/                  ← Lean 4 + Mathlib proofs (LuckyProofs/*.lean)
```

The experiments are numbered roughly in the order they were run:

| scripts | what |
|---|---|
| `sieves.py`, `hybrid.py` | fast Numba sieves (Fenwick tree) for lucky, Hawkins and positional variants |
| `u1`–`u8` | the original findings: last digits, sieve depth, diffraction, number variance, phase tests |
| `p2`–`p9` | variance theory, last-digit sign, moduli predictions, hybrid sieves, step-list regularity |
| `p10`–`p16` | the counting-function error: memory, the J_m decomposition, the fixed-point equation, Josephus |
| `p17`–`p30` | the inheritance law, universality, quenches, the numerical check of the theorem, cross terms |

## Reproducing

```bash
cd lucky-sieves
pip install -r requirements.txt
cd experiments
python u1_lucky.py          # small: seconds
python p3b_certify.py       # exact sign certificate for the last-digit model: ~15 s
python p15_decades.py       # exact error to 1e10: ~3 min on 12 cores
```

Notes:

- Most scripts use 12 processes or threads, and some 10⁹ runs need about 10 GB of RAM (`p20_universal.py` needs about 15 GB).
- Many scripts reuse saved data in `lucky-sieves/experiments/`. The big generated arrays (`p20_*.npy`, about 350 MB each) are not included; `p20_universal.py` regenerates them.
- Every run has a matching `*_results.txt` with the exact output we got.
- Numba caches compiled code in `__pycache__/`. If you edit `sieves.py`, compile once in a single process before starting a parallel run (there's a cache race).

### Lean proofs

```bash
# install elan (https://github.com/leanprover/elan), then:
cd lucky-sieves/lean
lake exe cache get    # downloads prebuilt Mathlib: about 5 GB, a few minutes
lake build            # about 1 minute
lake env lean AxiomCheck.lean   # prints the axioms each theorem depends on
```

It's pinned to Mathlib `v4.36.0`, see `lakefile.toml`.

## Caveats

- **Not peer-reviewed.** The numerics are careful: exact recursions, cross-checks against independent sieve implementations and OEIS, random controls, and predictions written before measuring. But this is research in progress.
- **Literature check.** We read Wunderlich (1966) and Buschman–Wunderlich (1967) on sieve-generated sequences in full; they treat only the asymptotic size of the n-th term. **We could not access Briggs, *Duke Math. J.* 30 (1963)**, or Wunderlich–Briggs (1966). If you know these papers, or anything on lucky-number fluctuations, please open an issue.
- **Exponents are local.** They are fitted over the decades 10⁵–10¹⁰ and wobble by about ±0.03 from decade to decade.

## Related literature

- Gardiner, Lazarus, Metropolis, Ulam, *On certain sequences of integers defined by sieves*, Math. Mag. 29 (1956)
- Hawkins, Briggs, *The lucky number theorem*, Math. Mag. 31 (1957/58)
- Wunderlich, *Sieve-generated sequences*, Canad. J. Math. 18 (1966); Buschman, Wunderlich, *Sieve-generated sequences with translated intervals*, Canad. J. Math. 19 (1967)
- Lemke Oliver, Soundararajan, *Unexpected biases in the distribution of consecutive primes* ([arXiv:1603.03720](https://arxiv.org/abs/1603.03720))
- Torquato, Zhang, de Courcy-Ireland, *Hidden multiscale order in the primes* ([arXiv:1804.06279](https://arxiv.org/abs/1804.06279))
- Andersson, *Das Flaviussche Sieb*, Acta Arith. 85 (1998); Li, *Asymptotics of the Tchoukaillon array* ([arXiv:2608.17517](https://arxiv.org/abs/2608.17517))
- Sanna ([arXiv:2604.07142](https://arxiv.org/abs/2604.07142)) and Dreeckmeier ([arXiv:2511.11657](https://arxiv.org/abs/2511.11657)) on lucky-number asymptotics and gaps

## Contributing

Issues and PRs are welcome, especially:
- pointers to prior work;
- a proof (or counterexample) for the cross-term lemma;
- runs past 10¹⁰.
