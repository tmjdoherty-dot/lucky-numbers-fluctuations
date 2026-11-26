import Mathlib

/-!
# Target 1: the ±1 lemma and one positional sieve step

A set of naturals `S : ℕ → Bool` is a sorted sequence. `cnt S n` = number of elements of `S` below `n`,
so an element `n ∈ S` has (1-based) rank `cnt S n + 1`.
`step k S` deletes every `k`-th element by rank (ranks k, 2k, 3k, …), exactly as the lucky sieve does.
-/

namespace Lucky

/-- **Lemma 1.** Floor division is additive up to one:
`(b - a)/k ≤ b/k - a/k ≤ (b - a)/k + 1`. -/
theorem div_sub_div_bounds {k a b : ℕ} (hk : 0 < k) (hab : a ≤ b) :
    (b - a) / k ≤ b / k - a / k ∧ b / k - a / k ≤ (b - a) / k + 1 := by
  obtain ⟨d, rfl⟩ := Nat.exists_eq_add_of_le hab
  rw [Nat.add_sub_cancel_left, Nat.add_div hk]
  generalize a / k = A
  generalize d / k = D
  split_ifs <;> omega

/-- number of elements of `S` in `[0, n)` -/
def cnt (S : ℕ → Bool) : ℕ → ℕ
  | 0 => 0
  | n + 1 => cnt S n + if S n then 1 else 0

/-- one positional sieve step: delete the elements of rank `k, 2k, 3k, …` -/
def step (k : ℕ) (S : ℕ → Bool) : ℕ → Bool :=
  fun n => S n && ((cnt S n + 1) % k != 0)

theorem cnt_mono (S : ℕ → Bool) {x y : ℕ} (h : x ≤ y) : cnt S x ≤ cnt S y := by
  induction h with
  | refl => exact le_rfl
  | step _ ih => simp only [cnt]; omega

/-- **Survivor count.** Of the first `m` elements (those below `n`, `m = cnt S n`),
exactly `m - m / k` survive one step. -/
theorem cnt_step (k : ℕ) (S : ℕ → Bool) (n : ℕ) :
    cnt (step k S) n = cnt S n - cnt S n / k := by
  induction n with
  | zero => simp [cnt]
  | succ n ih =>
    simp only [cnt, ih, step]
    have hle : cnt S n / k ≤ cnt S n := Nat.div_le_self _ _
    have hs := @Nat.succ_div (cnt S n) k
    by_cases hS : S n = true
    · by_cases hd : k ∣ cnt S n + 1
      · have h0 : (cnt S n + 1) % k = 0 := Nat.mod_eq_zero_of_dvd hd
        simp only [hd, ite_true] at hs
        simp [hS, h0]; omega
      · have h0 : (cnt S n + 1) % k ≠ 0 := fun h => hd (Nat.dvd_of_mod_eq_zero h)
        simp only [hd, ite_false] at hs
        simp [hS, h0]; omega
    · simp [hS]

/-- **Window count after one step**, exactly: if the window `[x, y)` held the ranks `(a, b]`,
it keeps `(b - b/k) - (a - a/k)` elements. -/
theorem window_step (k : ℕ) (S : ℕ → Bool) {x y : ℕ} (_hxy : x ≤ y) :
    cnt (step k S) y - cnt (step k S) x
      = (cnt S y - cnt S y / k) - (cnt S x - cnt S x / k) := by
  rw [cnt_step, cnt_step]

/-- **The ±1 theorem.** After one positional step with `k ≥ 1`, every window's count is
`(1 - 1/k) ×` its count before, up to an error strictly less than 1. -/
theorem window_step_pm_one (k : ℕ) (hk : 0 < k) (S : ℕ → Bool) {x y : ℕ} (hxy : x ≤ y) :
    |((cnt (step k S) y - cnt (step k S) x : ℕ) : ℚ)
        - (1 - 1 / (k : ℚ)) * ((cnt S y - cnt S x : ℕ) : ℚ)| < 1 := by
  have hsurv := cnt_mono (step k S) hxy
  rw [cnt_step, cnt_step] at hsurv
  rw [window_step k S hxy]
  set a := cnt S x
  set b := cnt S y
  have hab : a ≤ b := cnt_mono S hxy
  have ha : a / k ≤ a := Nat.div_le_self _ _
  have hb : b / k ≤ b := Nat.div_le_self _ _
  rw [Nat.cast_sub hsurv, Nat.cast_sub ha, Nat.cast_sub hb, Nat.cast_sub hab]
  -- floor facts: k * (n/k) ≤ n < k * (n/k) + k, for n = a and n = b
  have hkq : (0 : ℚ) < k := by exact_mod_cast hk
  have fa1 : ((a / k : ℕ) : ℚ) * k ≤ a := by exact_mod_cast Nat.div_mul_le_self a k
  have fb1 : ((b / k : ℕ) : ℚ) * k ≤ b := by exact_mod_cast Nat.div_mul_le_self b k
  have fa2 : (a : ℚ) < ((a / k : ℕ) : ℚ) * k + k := by exact_mod_cast Nat.lt_div_mul_add hk
  have fb2 : (b : ℚ) < ((b / k : ℕ) : ℚ) * k + k := by exact_mod_cast Nat.lt_div_mul_add hk
  -- the error is (b - a)/k - (b/k - a/k); multiply through by k
  have key : |((b : ℚ) - a) / k - (((b / k : ℕ) : ℚ) - ((a / k : ℕ) : ℚ))| < 1 := by
    rw [abs_lt]
    constructor
    · rw [← sub_pos]
      have : 0 < ((b : ℚ) - a) / k - (((b / k : ℕ) : ℚ) - ((a / k : ℕ) : ℚ)) + 1 := by
        have h : 0 < ((b : ℚ) - a) - (((b / k : ℕ) : ℚ) - ((a / k : ℕ) : ℚ)) * k + k := by linarith
        have := div_pos h hkq
        rwa [show (((b : ℚ) - a) - (((b / k : ℕ) : ℚ) - ((a / k : ℕ) : ℚ)) * k + k) / k
            = ((b : ℚ) - a) / k - (((b / k : ℕ) : ℚ) - ((a / k : ℕ) : ℚ)) + 1 by field_simp] at this
      linarith
    · have h : 0 < k - (((b : ℚ) - a) - (((b / k : ℕ) : ℚ) - ((a / k : ℕ) : ℚ)) * k) := by linarith
      have := div_pos h hkq
      rw [show (k - (((b : ℚ) - a) - (((b / k : ℕ) : ℚ) - ((a / k : ℕ) : ℚ)) * k)) / k
          = 1 - (((b : ℚ) - a) / k - (((b / k : ℕ) : ℚ) - ((a / k : ℕ) : ℚ))) by field_simp] at this
      linarith
  have hd : (b : ℚ) - ((b / k : ℕ) : ℚ) - ((a : ℚ) - ((a / k : ℕ) : ℚ)) - (1 - 1 / (k : ℚ)) * ((b : ℚ) - a)
      = ((b : ℚ) - a) / k - (((b / k : ℕ) : ℚ) - ((a / k : ℕ) : ℚ)) := by
    field_simp; ring
  rw [hd]; exact key

end Lucky
