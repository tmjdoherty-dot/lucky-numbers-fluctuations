import Mathlib

/-!
# The inheritance theorem: the parts that are pure inequalities

1. One same-start step `c ↦ c - c / k` is monotone and 1-Lipschitz; hence so is any finite sieve
   (`sieveCount`): an error in the count at an early stage is never amplified later.
2. `late_phase_bound`: if `T` satisfies the exact late recursion `T m = T (m+1) + G ((c0 - T (m+1)) / m)` and
   `Ts` the same recursion with a monotone function `Gs` of slope at most 1, then
   `|T 1 - Ts 1| ≤ |T (M+1) - Ts (M+1)| + ∑_{m=1}^{M} |G - Gs| (y_m)`.
The combinatorial fact that the real sieve satisfies the exact recursion (`J_m = G(y_m)`) is proved on paper
(proofs.md) and checked numerically; it is not formalized here.
-/

namespace Lucky

/-- floor division grows by at most the increase of its argument -/
theorem div_add_le (k a d : ℕ) : (a + d) / k ≤ a / k + d := by
  induction d with
  | zero => simp
  | succ d ih =>
    have h := @Nat.succ_div (a + d) k
    rw [show a + (d + 1) = (a + d) + 1 by omega, h]
    split_ifs <;> omega

/-- one step is monotone -/
theorem step_mono {k a b : ℕ} (h : a ≤ b) : a - a / k ≤ b - b / k := by
  obtain ⟨d, rfl⟩ := Nat.exists_eq_add_of_le h
  have h1 := div_add_le k a d
  have h2 : a / k ≤ a := Nat.div_le_self _ _
  have h3 : (a + d) / k ≤ a + d := Nat.div_le_self _ _
  omega

/-- one step is 1-Lipschitz -/
theorem step_lip {k a b : ℕ} (h : a ≤ b) : (b - b / k) - (a - a / k) ≤ b - a := by
  have hdiv : a / k ≤ b / k := Nat.div_le_div_right h
  have ha : a / k ≤ a := Nat.div_le_self _ _
  have hb : b / k ≤ b := Nat.div_le_self _ _
  omega

/-- a same-start sieve with a finite list of steps, acting on a count -/
def sieveCount (steps : List ℕ) (c : ℕ) : ℕ := steps.foldl (fun c k => c - c / k) c

theorem sieveCount_mono (steps : List ℕ) : ∀ {a b : ℕ}, a ≤ b → sieveCount steps a ≤ sieveCount steps b := by
  induction steps with
  | nil => intro a b h; simpa [sieveCount] using h
  | cons k ks ih =>
    intro a b h
    simp only [sieveCount, List.foldl_cons] at *
    exact ih (step_mono h)

/-- **No amplification.** A difference in the count before the sieve can only shrink. -/
theorem sieveCount_lip (steps : List ℕ) : ∀ {a b : ℕ}, a ≤ b →
    sieveCount steps b - sieveCount steps a ≤ b - a := by
  induction steps with
  | nil => intro a b h; simp [sieveCount]
  | cons k ks ih =>
    intro a b h
    simp only [sieveCount, List.foldl_cons] at *
    have h1 := ih (step_mono (k := k) h)
    have h2 := step_lip (k := k) h
    omega

/-- the key one-step contraction: a monotone, slope ≤ 1 correction never increases `|Δ|` -/
theorem contract_step (Gs : ℝ → ℝ) (hmono : Monotone Gs) (hlip : ∀ a b, a ≤ b → Gs b - Gs a ≤ b - a)
    (c0 T Ts : ℝ) (m : ℝ) (hm : 1 ≤ m) :
    |(T - Ts) + (Gs ((c0 - T) / m) - Gs ((c0 - Ts) / m))| ≤ |T - Ts| := by
  have hm0 : 0 < m := by linarith
  rcases le_total Ts T with h | h
  · -- T ≥ Ts: the argument (c0 - T)/m is the smaller one
    have hy : (c0 - T) / m ≤ (c0 - Ts) / m := by
      apply div_le_div_of_nonneg_right _ hm0.le; linarith
    have h1 := hmono hy
    have h2 := hlip _ _ hy
    have h3 : (c0 - Ts) / m - (c0 - T) / m ≤ T - Ts := by
      rw [← sub_div, div_le_iff₀ hm0]; nlinarith
    rw [abs_le, abs_of_nonneg (sub_nonneg.mpr h)]; constructor <;> linarith
  · have hy : (c0 - Ts) / m ≤ (c0 - T) / m := by
      apply div_le_div_of_nonneg_right _ hm0.le; linarith
    have h1 := hmono hy
    have h2 := hlip _ _ hy
    have h3 : (c0 - T) / m - (c0 - Ts) / m ≤ Ts - T := by
      rw [← sub_div, div_le_iff₀ hm0]; nlinarith
    rw [abs_le, abs_of_nonpos (sub_nonpos.mpr h)]; constructor <;> linarith

/-- **Late-phase inheritance bound.** -/
theorem late_phase_bound (G Gs : ℝ → ℝ) (hmono : Monotone Gs)
    (hlip : ∀ a b, a ≤ b → Gs b - Gs a ≤ b - a) (c0 : ℝ) (T Ts : ℕ → ℝ) (M : ℕ)
    (hT : ∀ m, 1 ≤ m → m ≤ M → T m = T (m + 1) + G ((c0 - T (m + 1)) / m))
    (hTs : ∀ m, 1 ≤ m → m ≤ M → Ts m = Ts (m + 1) + Gs ((c0 - Ts (m + 1)) / m)) :
    ∀ n, n ≤ M → |T (M + 1 - n) - Ts (M + 1 - n)| ≤ |T (M + 1) - Ts (M + 1)| +
      ∑ i ∈ Finset.range n,
        |G ((c0 - T (M + 1 - i)) / (M - i : ℕ)) - Gs ((c0 - T (M + 1 - i)) / (M - i : ℕ))| := by
  intro n
  induction n with
  | zero => intro _; simp
  | succ n ih =>
    intro hn
    have ih' := ih (by omega)
    set m := M - n with hmdef
    have hm1 : 1 ≤ m := by omega
    have hidx : M + 1 - (n + 1) = m := by omega
    have hidx2 : M + 1 - n = m + 1 := by omega
    rw [hidx2] at ih'
    rw [hidx, hT m hm1 (by omega), hTs m hm1 (by omega), Finset.sum_range_succ, hidx2]
    have hmR : (1 : ℝ) ≤ (m : ℝ) := by exact_mod_cast hm1
    have hc := contract_step Gs hmono hlip c0 (T (m + 1)) (Ts (m + 1)) (m : ℝ) hmR
    set e := G ((c0 - T (m + 1)) / (m : ℕ)) - Gs ((c0 - T (m + 1)) / (m : ℕ))
    have hsplit : T (m + 1) + G ((c0 - T (m + 1)) / (m : ℕ)) - (Ts (m + 1) + Gs ((c0 - Ts (m + 1)) / (m : ℕ)))
        = ((T (m + 1) - Ts (m + 1)) + (Gs ((c0 - T (m + 1)) / m) - Gs ((c0 - Ts (m + 1)) / m))) + e := by
      simp only [e]; ring
    rw [hsplit]
    calc |((T (m + 1) - Ts (m + 1)) + (Gs ((c0 - T (m + 1)) / m) - Gs ((c0 - Ts (m + 1)) / m))) + e|
        ≤ |(T (m + 1) - Ts (m + 1)) + (Gs ((c0 - T (m + 1)) / m) - Gs ((c0 - Ts (m + 1)) / m))| + |e| :=
          abs_add_le _ _
      _ ≤ |T (m + 1) - Ts (m + 1)| + |e| := by linarith
      _ ≤ _ := by linarith

end Lucky

namespace Lucky

/-- mean-square version, one step (pure algebra): with `λ ∈ [0,1]`,
`((1-λ)D + e)^2 ≤ D^2 + 2(1-λ) D e + e^2`. Averaging over x and telescoping over m gives
`E[Δ_1^2] ≤ E[Δ_{M+1}^2] + Σ E[e_m^2] + 2 Σ E[(1-λ_m) Δ_{m+1} e_m]`. -/
theorem sq_step (l D e : ℝ) (h0 : 0 ≤ l) (h1 : l ≤ 1) :
    ((1 - l) * D + e) ^ 2 ≤ D ^ 2 + 2 * (1 - l) * D * e + e ^ 2 := by
  have : (1 - l) ^ 2 ≤ 1 := by nlinarith
  nlinarith [sq_nonneg D]

/-- telescoped over `m = 0 … n-1` (indices shifted): the mean-square recursion inequality, per point. -/
theorem sq_telescope (Δ e l : ℕ → ℝ) (n : ℕ) (hl0 : ∀ i, 0 ≤ l i) (hl1 : ∀ i, l i ≤ 1)
    (hrec : ∀ i, i < n → Δ i = (1 - l i) * Δ (i + 1) + e i) :
    Δ 0 ^ 2 ≤ Δ n ^ 2 + ∑ i ∈ Finset.range n, (2 * (1 - l i) * Δ (i + 1) * e i + e i ^ 2) := by
  induction n with
  | zero => simp
  | succ n ih =>
    have ih' := ih (fun i hi => hrec i (by omega))
    have hs := sq_step (l n) (Δ (n + 1)) (e n) (hl0 n) (hl1 n)
    have hn : Δ n = (1 - l n) * Δ (n + 1) + e n := hrec n (by omega)
    rw [Finset.sum_range_succ]
    rw [hn] at ih'
    nlinarith [ih', hs]

end Lucky
