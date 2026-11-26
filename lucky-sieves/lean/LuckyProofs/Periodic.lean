import LuckyProofs.Basic

/-!
# Target 3 (exact part): the lucky sieve after its steps 2, 3, 7, 9 is periodic

`S3 = step 9 (step 7 (step 3 odd))` is the lucky sieve stopped after deleting every 3rd, 7th and 9th
survivor of the odd numbers. We prove, for **all** `n` (no finite check):
* `cnt S3 n` has a closed form, and `S3 (n + 126) = S3 n`, `cnt S3 (n + 126) = cnt S3 n + 32`;
* `S3 n ↔ n % 126 ∈ R` for the 32 explicit residues `R` (finite check of `n < 126` by `decide`);
* the enumeration `s i = 126 * (i / 32) + R[i % 32]` is exactly the `(i+1)`-th element of `S3`;
* each last digit 1, 3, 5, 7, 9 occurs 32 times per 630 (`decide`);
* the table `c j` (how many of the 32 phases `i` have `s (i+j) ≡ s i (mod 10)`, `j = 1 … 160`) that
  enters the repeat-rate formula `R(p)` in proofs.md (`decide`).
Only `decide` is used (kernel-checked), no `native_decide`.
-/

namespace Lucky

def odd : ℕ → Bool := fun n => n % 2 == 1
def S1 : ℕ → Bool := step 3 odd
def S2 : ℕ → Bool := step 7 S1
def S3 : ℕ → Bool := step 9 S2

/-- closed forms of the counting functions -/
def c0 (n : ℕ) : ℕ := n / 2
def c1 (n : ℕ) : ℕ := c0 n - c0 n / 3
def c2 (n : ℕ) : ℕ := c1 n - c1 n / 7
def c3 (n : ℕ) : ℕ := c2 n - c2 n / 9

theorem cnt_odd (n : ℕ) : cnt odd n = c0 n := by
  induction n with
  | zero => rfl
  | succ n ih =>
    simp only [cnt, ih, c0, odd]
    by_cases h : n % 2 = 1 <;> simp [h] <;> omega

theorem cnt_S1 (n : ℕ) : cnt S1 n = c1 n := by rw [S1, cnt_step, cnt_odd, c1]
theorem cnt_S2 (n : ℕ) : cnt S2 n = c2 n := by rw [S2, cnt_step, cnt_S1, c2]
theorem cnt_S3 (n : ℕ) : cnt S3 n = c3 n := by rw [S3, cnt_step, cnt_S2, c3]

/-- explicit membership test -/
def T (n : ℕ) : Bool :=
  n % 2 == 1 && (c0 n + 1) % 3 != 0 && (c1 n + 1) % 7 != 0 && (c2 n + 1) % 9 != 0

theorem S3_eq_T (n : ℕ) : S3 n = T n := by
  simp only [S3, S2, S1, step, T, odd]
  rw [cnt_odd, ← cnt_S1, ← cnt_S2]
  rfl

lemma c0_shift (n : ℕ) : c0 (n + 126) = c0 n + 63 := by simp only [c0]; omega
lemma c1_shift (n : ℕ) : c1 (n + 126) = c1 n + 42 := by simp only [c1, c0_shift]; omega
lemma c2_shift (n : ℕ) : c2 (n + 126) = c2 n + 36 := by simp only [c2, c1_shift]; omega
lemma c3_shift (n : ℕ) : c3 (n + 126) = c3 n + 32 := by simp only [c3, c2_shift]; omega

/-- **Periodicity, for all n.** -/
theorem T_periodic (n : ℕ) : T (n + 126) = T n := by
  simp only [T, c0_shift, c1_shift, c2_shift]
  have e0 : (n + 126) % 2 = n % 2 := by omega
  have e1 : (c0 n + 63 + 1) % 3 = (c0 n + 1) % 3 := by omega
  have e2 : (c1 n + 42 + 1) % 7 = (c1 n + 1) % 7 := by omega
  have e3 : (c2 n + 36 + 1) % 9 = (c2 n + 1) % 9 := by omega
  rw [e0, e1, e2, e3]

theorem S3_periodic (n : ℕ) : S3 (n + 126) = S3 n := by rw [S3_eq_T, S3_eq_T, T_periodic]

theorem cnt_S3_periodic (n : ℕ) : cnt S3 (n + 126) = cnt S3 n + 32 := by
  rw [cnt_S3, cnt_S3, c3_shift]

theorem T_mod (n : ℕ) : T n = T (n % 126) := by
  induction n using Nat.strong_induction_on with
  | _ n ih =>
    by_cases h : n < 126
    · rw [Nat.mod_eq_of_lt h]
    · obtain ⟨m, rfl⟩ : ∃ m, n = m + 126 := ⟨n - 126, by omega⟩
      rw [T_periodic, ih m (by omega)]
      congr 1; omega

/-- the 32 residues mod 126 -/
def R : List ℕ := [1, 3, 7, 9, 13, 15, 21, 25, 31, 33, 37, 43, 45, 49, 51, 55, 63, 67, 69, 73, 75, 79,
  85, 87, 93, 97, 99, 105, 109, 111, 115, 117]

theorem T_residues : ∀ n < 126, T n = decide (n ∈ R) := by decide

/-- **The periodic stage.** `n` survives the steps 2, 3, 7, 9 iff `n mod 126` is one of the 32 residues. -/
theorem S3_iff (n : ℕ) : S3 n = true ↔ n % 126 ∈ R := by
  rw [S3_eq_T, T_mod, T_residues _ (Nat.mod_lt _ (by norm_num))]
  simp

/-- enumeration of `S3` in increasing order -/
def s (i : ℕ) : ℕ := 126 * (i / 32) + R.getD (i % 32) 0

theorem c3_residues : ∀ i < 32, c3 (R.getD i 0) = i := by decide

/-- `s i` is the element of rank `i + 1`: it lies in `S3` and exactly `i` elements of `S3` precede it. -/
theorem s_spec (i : ℕ) : S3 (s i) = true ∧ cnt S3 (s i) = i := by
  have hr : i % 32 < 32 := Nat.mod_lt _ (by norm_num)
  have hlt : ∀ j < 32, R.getD j 0 < 126 := by decide
  have hmem : ∀ j < 32, R.getD j 0 ∈ R := by decide
  have shift : ∀ q m, c3 (126 * q + m) = 32 * q + c3 m := by
    intro q m
    induction q with
    | zero => simp
    | succ q ih => rw [show 126 * (q + 1) + m = (126 * q + m) + 126 by ring, c3_shift, ih]; ring
  constructor
  · rw [S3_iff, s, Nat.mul_add_mod, Nat.mod_eq_of_lt (hlt _ hr)]
    exact hmem _ hr
  · rw [cnt_S3, s, shift, c3_residues _ hr]
    omega

set_option maxRecDepth 20000 in
/-- last digits are balanced: each odd digit occurs 32 times in one period of 630 -/
theorem digits_balanced :
    ∀ d ∈ [1, 3, 5, 7, 9], ((List.range 630).filter (fun n => T n && n % 10 == d)).length = 32 := by
  decide

/-- `cTab j` = number of phases `i < 32` with `s (i + j + 1) ≡ s i (mod 10)` -/
def cTab (j : ℕ) : ℕ := ((List.range 32).filter (fun i => (s (i + j + 1) - s i) % 10 == 0)).length

/-- the coefficient table used for `R(p)` (computed independently in `p3_sign.py`) -/
theorem cTab_values : (List.range 160).map cTab =
    [1, 6, 5, 0, 10, 4, 10, 16, 2, 10, 0, 3, 7, 2, 24, 0, 3, 8, 0, 7, 5, 4, 18, 0, 9, 2, 1, 6, 4, 16,
     6, 0, 12, 0, 4, 6, 1, 20, 4, 8, 5, 0, 5, 7, 10, 12, 2, 16, 0, 2, 7, 3, 20, 8, 5, 8, 0, 4, 10, 6,
     14, 4, 12, 0, 1, 6, 5, 14, 10, 2, 9, 0, 2, 10, 2, 12, 8, 8, 3, 0, 3, 8, 8, 12, 2, 10, 2, 0, 9, 2,
     10, 14, 5, 6, 1, 0, 12, 4, 14, 6, 10, 4, 0, 8, 5, 8, 20, 3, 7, 2, 0, 16, 2, 12, 10, 7, 5, 0, 5, 8,
     4, 20, 1, 6, 4, 0, 12, 0, 6, 16, 4, 6, 1, 2, 9, 0, 18, 4, 5, 7, 0, 8, 3, 0, 24, 2, 7, 3, 0, 10,
     2, 16, 10, 4, 10, 0, 5, 6, 1, 32] := by
  decide

/-- the table repeats with period 160 in `j` (since `s (i + 160) = s i + 630`) -/
theorem s_shift160 (i : ℕ) : s (i + 160) = s i + 630 := by
  simp only [s]
  rw [show (i + 160) % 32 = i % 32 by omega, show (i + 160) / 32 = i / 32 + 5 by omega]
  ring

end Lucky
