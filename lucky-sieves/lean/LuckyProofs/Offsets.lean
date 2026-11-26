import LuckyProofs.Basic

/-!
# Target 2 (deterministic half): one positional step, averaged over its offset

A window holding the `N` consecutive ranks `(a, a+N]` meets a step that deletes the ranks `i` with
`k ∣ i + r`. Over the `k` offsets `r ∈ {1, …, k}`:
* each offset deletes `⌊N/k⌋` or `⌊N/k⌋ + 1` elements (`del_cases`);
* the average number deleted is exactly `N/k` (`offset_mean`);
* the variance over offsets is exactly `f(1-f)`, `f = (N mod k)/k`, which is at most `1/4` (`offset_var`).
Compare a random step with keep-probability `1 - 1/k`, whose deletions have variance `N(1/k)(1-1/k)`.
-/

namespace Lucky

open Finset

/-- multiples of `k` in `(u, v]` -/
lemma card_dvd_Ioc (k u v : ℕ) (huv : u ≤ v) :
    ((Ioc u v).filter (fun x => k ∣ x)).card = v / k - u / k := by
  have h := Nat.Ioc_filter_dvd_card_eq_div v k
  have h2 := Nat.Ioc_filter_dvd_card_eq_div u k
  rw [← Finset.Ioc_union_Ioc_eq_Ioc (Nat.zero_le u) huv, Finset.filter_union,
    Finset.card_union_of_disjoint] at h
  · omega
  · rw [Finset.disjoint_left]
    intro x hx hx'
    simp only [Finset.mem_filter, Finset.mem_Ioc] at hx hx'
    omega

/-- shifting the window by `r` -/
lemma card_dvd_shift (k u v r : ℕ) (huv : u ≤ v) :
    ((Ioc u v).filter (fun i => k ∣ i + r)).card = (v + r) / k - (u + r) / k := by
  rw [← card_dvd_Ioc k (u + r) (v + r) (by omega), ← Finset.map_add_right_Ioc u v r,
    Finset.filter_map, Finset.card_map]
  rfl

/-- elements of the window `(a, a+N]` deleted by the step with size `k` and offset `r` -/
def del (k a N r : ℕ) : ℕ := ((Ioc a (a + N)).filter (fun i => k ∣ i + r)).card

lemma del_eq (k a N r : ℕ) : del k a N r = (a + N + r) / k - (a + r) / k :=
  card_dvd_shift k a (a + N) r (by omega)

/-- each offset deletes `⌊N/k⌋` or `⌊N/k⌋ + 1` elements (Lemma 1) -/
theorem del_cases (k a N r : ℕ) (hk : 0 < k) : del k a N r = N / k ∨ del k a N r = N / k + 1 := by
  rw [del_eq]
  have := div_sub_div_bounds (a := a + r) (b := a + N + r) hk (by omega)
  rw [show a + N + r - (a + r) = N by omega] at this
  omega

/-- exactly one offset in `{1, …, k}` deletes any given rank -/
lemma one_offset (k i : ℕ) (hk : 0 < k) : ((Ioc 0 k).filter (fun r => k ∣ i + r)).card = 1 := by
  have h := card_dvd_shift k 0 k i (Nat.zero_le k)
  simp only [Nat.add_comm _ i] at h
  rw [h, Nat.add_zero, Nat.add_div_right i hk]
  omega

/-- **Offset average.** Summed over the `k` offsets, the deletions add up to exactly `N`. -/
theorem sum_del (k a N : ℕ) (hk : 0 < k) : ∑ r ∈ Ioc 0 k, del k a N r = N := by
  simp only [del, Finset.card_filter]
  rw [Finset.sum_comm]
  have : ∀ i ∈ Ioc a (a + N), (∑ r ∈ Ioc 0 k, if k ∣ i + r then 1 else 0) = 1 := by
    intro i _
    rw [← Finset.card_filter]; exact one_offset k i hk
  rw [Finset.sum_congr rfl this]
  simp

theorem offset_mean (k a N : ℕ) (hk : 0 < k) :
    (∑ r ∈ Ioc 0 k, (del k a N r : ℚ)) / k = (N : ℚ) / k := by
  rw [← Nat.cast_sum, sum_del k a N hk]

/-- **Offset variance.** The variance over offsets of the number deleted is exactly `f(1-f)`,
`f = (N mod k)/k`. In particular it is at most `1/4`, whatever the window size. -/
theorem offset_var (k a N : ℕ) (hk : 0 < k) :
    (∑ r ∈ Ioc 0 k, ((del k a N r : ℚ) - N / k) ^ 2) / k
      = ((N % k : ℕ) : ℚ) / k * (1 - ((N % k : ℕ) : ℚ) / k) := by
  set Q := N / k
  set R := N % k
  have hkq : (k : ℚ) ≠ 0 := by exact_mod_cast hk.ne'
  have hN : (N : ℚ) = k * Q + R := by exact_mod_cast (Nat.div_add_mod N k).symm
  -- pointwise: d ∈ {Q, Q+1} gives d² = Q² + (2Q+1)(d - Q)
  have hpt : ∀ r ∈ Ioc 0 k, ((del k a N r : ℚ) - N / k) ^ 2
      = ((Q : ℚ) ^ 2 - (2 * Q + 1) * Q + ((N : ℚ) / k) ^ 2)
        + (2 * Q + 1 - 2 * ((N : ℚ) / k)) * (del k a N r : ℚ) := by
    intro r _
    rcases del_cases k a N r hk with h | h <;> rw [h] <;> push_cast <;> ring
  rw [Finset.sum_congr rfl hpt, Finset.sum_add_distrib, ← Finset.mul_sum, ← Nat.cast_sum,
    sum_del k a N hk, Finset.sum_const, Nat.card_Ioc, Nat.sub_zero, nsmul_eq_mul, hN]
  field_simp
  ring

/-- the offset variance never exceeds 1/4 -/
theorem offset_var_le (k a N : ℕ) (hk : 0 < k) :
    (∑ r ∈ Ioc 0 k, ((del k a N r : ℚ) - N / k) ^ 2) / k ≤ 1 / 4 := by
  rw [offset_var k a N hk]
  nlinarith [sq_nonneg (((N % k : ℕ) : ℚ) / k - 1 / 2)]

end Lucky
