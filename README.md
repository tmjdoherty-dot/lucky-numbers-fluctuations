Author: Thomas Doherty, with computational and proof assistance from Claude (Anthropic)

# lucky-sieves

**Lucky numbers are more orderly than primes, and they are not equidistributed in residue classes. Both effects come
from how the sieve deletes.**

This repo is a computational and formal study of [Ulam's lucky numbers](https://oeis.org/A000959) and other
*positional* sieves, which "delete every k-th survivor" instead of deleting multiples of p.
- The numerics are exact up to 10⁹–10¹⁰.
- The key identities are proven in [Lean 4](https://leanprover.github.io/) with Mathlib.

> Lucky numbers: start with the odd numbers 1, 3, 5, 7, … The second one is 3, so delete every 3rd survivor. The next
> survivor is 7, so delete every 7th. Then every 9th, and so on. What remains (1, 3, 7, 9, 13, 15, 21, …) grows like
> n·log n, just like the primes.

The work has two parts:

| part | question | start with |
|---|---|---|
| 1. Fluctuations | How regular are lucky numbers, compared with primes? | [`docs/status.md`](docs/status.md) |
| 2. Residue classes | Which classes mod M contain lucky numbers, and how many? (questions posed by C. Sanna) | [`docs/residue_classes.md`](docs/residue_classes.md) |

## Part 1: fluctuations

| | lucky numbers | primes | random sieve (Hawkins) |
|---|---|---|---|
| consecutive terms share their last digit (on [10⁷, 10⁸]) | **15.33%** (more than random) | less than random ([Lemke Oliver–Soundararajan](https://arxiv.org/abs/1603.03720)) | 14.4% |
| number variance / mean, windows of 10⁶ near 10⁹ | **0.07** | 0.25 | ≈ 0.9 |
| counting-function error grows like | **x^0.33–0.36** | x^0.44 | x^0.46 |
| how quickly that error "forgets" | **≈ 0.04·x/ln x** | ~0.03·x | ~0.08·x |

- **Reversed last-digit bias.** Consecutive primes avoid repeating their last digit; consecutive lucky numbers *prefer*
  to.
  - The cause is the first four sieve steps (2, 3, 7, 9), which form an exactly periodic pattern (proven in Lean).
  - A formula from that pattern gives 15.32%, against 15.33% measured.
  - Predictions written down before measuring got the sign right for 8 of 8 other moduli.
- **Hidden order.** Counts in long windows fluctuate far less than for primes.
  - This comes from the same-start rule: every deletion grid shares an origin, so the sieve inherits the regularity of
    its own step list.
  - With random offsets instead, the order vanishes.
- **Inheritance law.** A same-start sieve's counting error grows with the same exponent as its step list's error. A
  rigorous upper bound is proven: error ≤ K·x^{1/(2−h)} when the step list's discrepancy is ≤ y^h.
- **Apparent universality.** Every self-referential same-start sieve tried has its error exponent in a band of about
  0.30–0.37: lucky, [ludic](https://oeis.org/A003309), [even lucky](https://oeis.org/A045954), lucky on 1 mod 3. Whether
  the true value is 1/3 is open.
- **Josephus sieve.** F(x) − 2√(x/π) stays within [−2.7, +1.8] for all x ≤ 10⁹. This supports the O(1) error
  conjectured in [arXiv:2608.17517](https://arxiv.org/abs/2608.17517) §8, which had been checked to about 5·10⁷.

## Part 2: residue classes

C. Sanna asked three questions, for fixed M and R:
1. Can one decide whether the class R mod M is ultimately deleted?
2. If it is not, does it contain infinitely many lucky numbers?
3. What is the asymptotic count?

- **No Dirichlet-type equidistribution.** After the steps 2, 3, 7, 9 the sieve has 32 elements per period, a power of 2.
  - An averaging lemma (below) then freezes the class densities for every M dividing 2ᵃ·3²·7, at every later stage.
  - Mod 7 the densities are **(5, 5, 5, 6, 3, 3, 5)/32** for R = 0, …, 6. So lucky numbers ≡ 3 mod 7 are twice as common
    as ≡ 4 or 5 mod 7. This is proven in Lean, and the count up to 10⁹ matches to 0.05%.
  - Last digits: 3 and 7 at 0.2017 and 0.2014, 5 at 0.1982 (rigorous brackets ±5·10⁻⁵).
- **The averaging lemma.** Each later deletion with odd step size only *averages* how often a class occurs over the odd
  residue classes of the rank.
  - So, for each class, its minimum and maximum frequency over those rank classes can only move inward.
  - This gives exact frozen constants, rigorous brackets for the other moduli, and a two-sided check for question 1.
  - It was attacked with exact tests: 0 failures, while the same tests fail for even step sizes, as they should. Its
    core step is formalized in Lean.
- **Question 1: a check whose termination is open.** At an exact early stage, each class is either absent (deleted for
  good) or present in every odd rank class (never deleted).
  - It has resolved every M ≤ 400, and 27 larger moduli up to 1,351,350 (including the prime 9973), each by step 33.
  - For M ≤ 400 a class contains a lucky number iff it survives the first four steps.
  - It is not proven to stop for every M.
- **Question 2: open.**
  - For same-start sieves with a freely chosen step list the answer is *no*: an explicit construction empties a class
    without ever deleting it. So a proof must use the lucky sieve's self-reference.
  - For M ≤ 400, at least one lucky number per surviving class is proven; that there are infinitely many is only
    numerical evidence.
- **Question 3: conjecture.** #{ℓ ≤ x : ℓ ≡ R mod M} ~ δ(R, M)·x/log x, with δ the limiting stage density. The constants
  are exact for frozen M and bracketed otherwise.

## What's proven vs. measured

| | |
|---|---|
| **Proven in Lean** (standard axioms only, no `sorry`, no `native_decide`) | one-step window lemma (±1); offset-averaged mean and variance; exact periodic structure after steps 2, 3, 7, 9; errors never amplify (monotone, 1-Lipschitz); the inheritance inequality and its mean-square version; the averaging identity behind the residue lemma, preservation of exact/lower/upper bounds on odd rank classes, and the frozen mod-7 densities |
| **Proven on paper, checked exactly** | the decomposition C(x) = c₀ − Σ_m J_m(x) (576,032 of 576,032 cases); Lemma 1 (a stage's density depends only on R mod gcd(M, P)); the general averaging step (i) of the residue lemma |
| **Rigorous bounds** | sieve error ≤ K·x^{1/(2−h)} (one step-gap lemma only sketched); brackets for every later stage density mod M |
| **Computer-assisted** | the class classification for M ≤ 400 and the certificates for the larger moduli listed |
| **Measured only** | the last-digit bias, the number variance, the exponents, universality, residue counts up to 10⁹ |
| **Open** | the error exponent (1/3?); the cross-term lemma ([`docs/proofs.md`](docs/proofs.md) §4c); termination of the residue check; Sanna's questions 2 and 3 |

## Repo layout

```
lucky-sieves/
├── README.md
├── docs/
│   ├── status.md            ← part 1 one-page summary: proven / measured / open / literature
│   ├── proofs.md            ← part 1 theorems, proofs, models and open lemmas
│   ├── lucky_numbers.md     ← part 1 original numerical findings
│   ├── lab-notebook.md      ← part 1 raw log of every experiment, prediction and miss
│   └── residue_classes.md   ← part 2 write-up: lemmas, proofs, tests, the check, conjecture, data
├── experiments/             ← part 1 scripts (u1–u8, p2–p30, sieves.py) and their *_results.txt
├── residues/                ← part 2 scripts r0–r7 (r4_cert_400.pkl = the M ≤ 400 certificates)
├── verify/                  ← part 2 verification: lemma tests, memory test, repeat runs, clean-hardware run + results
└── lean/                    ← Lean 4 + Mathlib proofs (LuckyProofs/*.lean)
```

## Reproducing

```bash
pip install -r requirements.txt

cd experiments                  # part 1
python u1_lucky.py              # small: seconds
python p3b_certify.py           # exact sign certificate for the last-digit model: ~15 s
python p15_decades.py           # exact error to 1e10: ~3 min on 12 cores

cd ../residues                  # part 2 (run scripts from this folder)
python r0_make_lucky.py 1e9     # all lucky numbers <= 1e9 -> lucky_1e09.npy (~2 min, 187 MB)
python r1_periodic.py 33        # exact periodic stages up to step 33 -> stages_upto33.pkl (< 1 s)
python r4_certify.py 400        # the residue check for every M <= 400 (~12 min on 12 cores)
python r7_intervals.py 10 13 17 # rigorous brackets (last digits, mod 13, mod 17)

cd ../verify
python v2_lemma_tests.py 300    # exact attempts to break the averaging lemma, with an even-k control
```

Notes:
- Most scripts use 12 processes or threads. Some 10⁹ runs need about 10 GB of RAM (`p20_universal.py` about 15 GB).
- The large generated arrays (`p20_*.npy`, `lucky_1e09.npy`, `stages_upto33.pkl`) are not included; the scripts above
  regenerate them.
- Numba caches compiled code in `__pycache__/`. If you edit `sieves.py`, compile once in a single process before
  starting a parallel run (there is a cache race).
- `verify/v3_modal_verify.py` reruns all part-2 headline computations and the Lean build on [Modal](https://modal.com)
  (`python -m modal run v3_modal_verify.py`; on Windows set `PYTHONUTF8=1`). Its output is `verify/modal_results.json`.

### Lean proofs

```bash
# install elan (https://github.com/leanprover/elan), then:
cd lean
lake exe cache get    # downloads prebuilt Mathlib: about 5 GB, a few minutes
lake build            # about 1 minute
lake env lean AxiomCheck.lean   # prints the axioms each theorem depends on
```

Pinned to Mathlib `v4.36.0`, see `lakefile.toml`.

## Caveats

- **Not peer-reviewed.** The numerics are careful: exact recursions, independent implementations, random controls,
  predictions written down before measuring. But this is research in progress.
- **Hardware.** The PC used for this work turned out to have faulty RAM (single-bit flips; see `verify/v0_memtest.py`
  and `docs/residue_classes.md` §7).
  - Every part-2 number was recomputed on clean hardware (Modal), with bit-identical results, and the Lean proofs were
    rebuilt there.
  - **Part-1 numbers have not yet been rechecked on clean hardware.** They rest on exact cross-checks, but treat them
    accordingly.
- **Literature.**
  - Wunderlich (1966) and Buschman–Wunderlich (1967) on sieve-generated sequences were read in full; they treat only the
    asymptotic size of the n-th term.
  - **Briggs, *Duke Math. J.* 30 (1963), and Wunderlich–Briggs (1966) could not be accessed.**
  - Nothing was found on lucky numbers in residue classes. Dreeckmeier's §6 question concerns "progressions" built with
    his own operator, not ordinary residue classes.
  - If you know relevant prior work, please open an issue.
- **Exponents are local.** They are fitted over the decades 10⁵–10¹⁰ and wobble by about ±0.03 from decade to decade.

## Related literature

- Gardiner, Lazarus, Metropolis, Ulam, *On certain sequences of integers defined by sieves*, Math. Mag. 29 (1956)
- Hawkins, Briggs, *The lucky number theorem*, Math. Mag. 31 (1957/58)
- Wunderlich, *Sieve-generated sequences*, Canad. J. Math. 18 (1966); Buschman, Wunderlich, *Sieve-generated sequences
  with translated intervals*, Canad. J. Math. 19 (1967)
- Lemke Oliver, Soundararajan, *Unexpected biases in the distribution of consecutive primes*
  ([arXiv:1603.03720](https://arxiv.org/abs/1603.03720))
- Torquato, Zhang, de Courcy-Ireland, *Hidden multiscale order in the primes* ([arXiv:1804.06279](https://arxiv.org/abs/1804.06279))
- Andersson, *Das Flaviussche Sieb*, Acta Arith. 85 (1998); Li, *Asymptotics of the Tchoukaillon array*
  ([arXiv:2608.17517](https://arxiv.org/abs/2608.17517))
- Sanna, *Explicit inequalities for the nth lucky number* ([arXiv:2604.07142](https://arxiv.org/abs/2604.07142))
- Dreeckmeier, *On the fundamental arithmetical structure and distribution of lucky numbers*
  ([arXiv:2511.11657](https://arxiv.org/abs/2511.11657))

## Contributing

Issues and PRs are welcome, especially:
- pointers to prior work;
- a proof that the residue brackets shrink to a point (it would give existence of δ and termination of the check);
- any route from full-period statements to initial segments (Sanna's questions 2 and 3);
- a proof or counterexample for the cross-term lemma;
- runs past 10¹⁰.
