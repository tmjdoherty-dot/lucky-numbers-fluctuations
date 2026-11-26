# LuckyProofs (Lean 4 + Mathlib)

Formal proofs for the lucky-sieves project. Build with:

```bash
lake exe cache get   # prebuilt Mathlib (about 5 GB)
lake build
lake env lean AxiomCheck.lean   # every theorem: propext, Classical.choice, Quot.sound only
```

| file | contents |
|---|---|
| `LuckyProofs/Basic.lean` | the ±1 lemma; one positional step keeps m − ⌊m/k⌋ of the first m elements; window count within 1 of (1 − 1/k)·before |
| `LuckyProofs/Offsets.lean` | averaged over the step's offset: mean deleted exactly N/k, variance exactly f(1−f) ≤ 1/4 |
| `LuckyProofs/Periodic.lean` | the lucky sieve after steps 2, 3, 7, 9 = 32 residues mod 126 (all n), enumeration, digit balance, coefficient table (`decide`) |
| `LuckyProofs/Inheritance.lean` | errors never amplify (monotone, 1-Lipschitz); the late-phase inheritance inequality; its mean-square version |

The combinatorial identity behind the inheritance theorem (J_m = G(y_m)) is proved on paper in `../docs/proofs.md` and checked exactly by `../experiments/p19_theorem_check.py`.
