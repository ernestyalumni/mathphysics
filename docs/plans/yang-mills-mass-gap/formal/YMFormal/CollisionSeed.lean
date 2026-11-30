import YMFormal.ShortSide

namespace YMFormal

open Real Finset
open scoped BigOperators

/-- Each extra atom adds a nonnegative term to the collision inequality. -/
theorem finite_collision_fourth (u : ℕ → ℝ) (hu : ∀ i, 0 ≤ u i) (n : ℕ) :
    2*((∑ i ∈ range n, u i^2)^2-(∑ i ∈ range n, u i^4)) ≤
    ((∑ i ∈ range n, u i)^2-(∑ i ∈ range n, u i^2))^2 := by
  suffices H : 0 ≤ (∑ i ∈ range n, u i)^2-(∑ i ∈ range n, u i^2) ∧
      2*((∑ i ∈ range n, u i^2)^2-(∑ i ∈ range n, u i^4)) ≤
      ((∑ i ∈ range n, u i)^2-(∑ i ∈ range n, u i^2))^2 from H.2
  induction n with
  | zero => simp
  | succ n ih =>
    simp only [sum_range_succ]
    let S := ∑ i ∈ range n, u i
    let Q := ∑ i ∈ range n, u i^2
    let W := ∑ i ∈ range n, u i^4
    change 0 ≤ S^2-Q ∧ 2*(Q^2-W) ≤ (S^2-Q)^2 at ih
    change 0 ≤ (S+u n)^2-(Q+(u n)^2) ∧
      2*((Q+(u n)^2)^2-(W+(u n)^4)) ≤ ((S+u n)^2-(Q+(u n)^2))^2
    have hS : 0 ≤ S := sum_nonneg fun i _ => hu i
    constructor
    · nlinarith [ih.1, mul_nonneg hS (hu n)]
    · nlinarith only [ih.2, mul_nonneg (mul_nonneg ih.1 (hu n)) (add_nonneg hS (hu n))]

/-- The inequality survives countably many nonnegative eigenvalue weights. -/
theorem countable_collision_fourth (u : ℕ → ℝ) (hu : ∀ i, 0 ≤ u i)
    (hs : Summable u) (hq : Summable (fun i => u i^2)) (hw : Summable (fun i => u i^4)) :
    2*((∑' i, u i^2)^2-(∑' i, u i^4)) ≤ ((∑' i, u i)^2-(∑' i, u i^2))^2 := by
  have hleft := ((hq.hasSum.tendsto_sum_nat.pow 2).sub hw.hasSum.tendsto_sum_nat).const_mul 2
  have hright := ((hs.hasSum.tendsto_sum_nat.pow 2).sub hq.hasSum.tendsto_sum_nat).pow 2
  exact le_of_tendsto_of_tendsto' hleft hright (finite_collision_fourth u hu)

/-- Positive powers of a bounded, summable, nonnegative transfer spectrum are summable. -/
theorem summable_spectrum_power {lam : ℕ → ℝ} (h : Spectrum lam) {t : ℕ} (ht : 1 ≤ t) :
    Summable (fun i => lam i ^ t) := by
  obtain ⟨k, rfl⟩ := Nat.exists_eq_succ_of_ne_zero (by omega : t ≠ 0)
  simp only [pow_succ]
  exact Summable.of_nonneg_of_le (fun i => mul_nonneg (pow_nonneg (h.nonneg i) _) (h.nonneg i))
    (fun i => mul_le_mul_of_nonneg_right (pow_le_pow_left₀ (h.nonneg i) (h.le_top i) k) (h.nonneg i))
    (h.summable.mul_left (lam 0 ^ k))

/-- Sharp probability-of-collision estimate for two successive transfer purities. -/
theorem successive_purity_collision {lam : ℕ → ℝ} (h : Spectrum lam) {t : ℕ} (ht : 1 ≤ t) :
    2*(1-purity lam (2*t)) ≤ (1/purity lam t-1)^2 := by
  have ht2 : 1 ≤ 2*t := by omega
  have ht4 : 1 ≤ 2*(2*t) := by omega
  have h2 : Summable (fun i => (lam i^t)^2) := by
    simpa [← pow_mul, Nat.mul_comm t 2] using summable_spectrum_power h ht2
  have h4 : Summable (fun i => (lam i^t)^4) := by
    have e (i : ℕ) : (lam i^t)^4 = lam i^(2*(2*t)) := by
      rw [← pow_mul]; congr 1; omega
    simpa only [e] using summable_spectrum_power h ht4
  have hh := countable_collision_fourth (fun i => lam i^t)
    (fun i => pow_nonneg (h.nonneg i) t) (summable_spectrum_power h ht) h2 h4
  have e2 (i : ℕ) : (lam i^t)^2 = lam i^(2*t) := by rw [← pow_mul, Nat.mul_comm]
  have e4 (i : ℕ) : (lam i^t)^4 = lam i^(2*(2*t)) := by rw [← pow_mul]; congr 1; omega
  simp only [e2, e4] at hh
  change 2*((partition lam (2*t))^2 - partition lam (2*(2*t))) ≤
    ((partition lam t)^2-partition lam (2*t))^2 at hh
  unfold purity
  have hq := partition_pos h ht2
  have hs := partition_pos h ht
  rw [one_div_div]
  field_simp [ne_of_gt hq, ne_of_gt hs]
  nlinarith only [hh]

/-- An exponential remainder bound on the wider final doubling interval. -/
theorem exp_small_three_sixteenths {p : ℝ} (hp : 0 ≤ p) (hsmall : p ≤ 3/16) :
    Real.exp p - 1 ≤ (221/200)*p := by
  have h := Real.exp_bound' hp (by linarith : p ≤ 1) (n := 4) (by norm_num)
  simp only [Finset.sum_range_succ, Finset.sum_range_zero, Nat.factorial] at h
  norm_num at h
  have h₂ : p ^ 2 ≤ (3 / 16 : ℝ) * p := by
    nlinarith [mul_nonneg hp (sub_nonneg.mpr hsmall)]
  have h₃ : p ^ 3 ≤ (3 / 16 : ℝ) ^ 2 * p := by
    have h₃' : p ^ 3 ≤ (3 / 16 : ℝ) * p ^ 2 := by
      nlinarith [mul_nonneg (sq_nonneg p) (sub_nonneg.mpr hsmall)]
    nlinarith
  have h₄ : p ^ 4 ≤ (3 / 16 : ℝ) ^ 3 * p := by
    have h₄' : p ^ 4 ≤ (3 / 16 : ℝ) * p ^ 3 := by
      nlinarith [mul_nonneg (pow_nonneg hp 3) (sub_nonneg.mpr hsmall)]
    nlinarith
  nlinarith

/-- A logarithmic upper bound using the lower estimate on the second purity. -/
theorem log_collision_small {p q : ℝ} (hp : 0 ≤ p) (hs : p ≤ 3/16) (hq : 0 < q)
    (hx : 1-q ≤ ((221/200)*p)^2/2) : -Real.log q ≤ (5/8)*p^2 := by
  have hqmin : (978/1000:ℝ) ≤ q := by
    nlinarith [pow_le_pow_left₀ hp hs 2]
  have hlog := Real.log_le_sub_one_of_pos (inv_pos.mpr hq)
  rw [Real.log_inv] at hlog
  apply hlog.trans
  rw [sub_le_iff_le_add, inv_eq_one_div, div_le_iff₀ hq]
  nlinarith only [hx, mul_nonneg (sq_nonneg p) (sub_nonneg.mpr hqmin), sq_nonneg p]

/-- Above the original 1/9 interval, the binary-sharp collision estimate still
controls the next cost with a small numerical constant. -/
theorem doubling_cost_three_sixteenths {lam : ℕ → ℝ} (h : Spectrum lam) {t : ℕ}
    (ht : 1 ≤ t) (hs : doublingCost lam t ≤ 3/16) :
    doublingCost lam (2*t) ≤ (5/8)*(doublingCost lam t)^2 := by
  let p := doublingCost lam t
  have hp : 0 ≤ p := doubling_cost_nonneg h ht
  have he : Real.exp p - 1 ≤ (221/200)*p := exp_small_three_sixteenths hp hs
  have e : 1/purity lam t = Real.exp p := by
    dsimp [p]; rw [doublingCost_eq h ht, Real.exp_neg, Real.exp_log (purity_pos h ht), one_div]
  have hw := successive_purity_collision h ht
  rw [e] at hw
  have h0 : 0 ≤ Real.exp p - 1 := by linarith [Real.add_one_le_exp p]
  have hsq := pow_le_pow_left₀ h0 he 2
  rw [doublingCost_eq h (by omega : 1 ≤ 2*t)]
  exact log_collision_small hp hs (purity_pos h (by omega)) (by linarith)

/-- The three transverse swaps use the original 1/9 estimate; only the final
short-axis doubling needs the wider collision estimate. -/
theorem wide_short_side_recurrence (G : Exps → ℝ) (nonneg : ∀ i e, 0 ≤ cost G i e)
    (estimate : ∀ i e, cost G i e ≤ 1 / 9 → cost G i (dbl i e) ≤ 29 / 50 * cost G i e ^ 2)
    (terminal : ∀ i e, cost G i e ≤ 3 / 16 → cost G i (dbl i e) ≤ 5 / 8 * cost G i e ^ 2)
    {κ : ℝ} (small : κ ≤ 1 / 45) (seed : ∀ i, cost G i (shortE i) ≤ κ) (i : Fin 4) :
    cost G i (shortE i + 1) ≤ 44 * κ ^ 2 := by
  have hκ : 0 ≤ κ := (nonneg 0 _).trans (seed 0)
  have b0 : ∀ i e, OneShort i e → twos e = 0 → cost G i e ≤ κ := by
    intro i e he ht; rw [oneShort_twos_zero he ht]; exact seed i
  have b1 : ∀ i e, OneShort i e → twos e = 1 → cost G i e ≤ 2013 / 1000 * κ := fun i e he ht =>
    (oneShort_step G nonneg estimate (by linarith) b0 i e he ht).trans (by nlinarith)
  have b2 : ∀ i e, OneShort i e → twos e = 2 → cost G i e ≤ 408 / 100 * κ := fun i e he ht =>
    (oneShort_step G nonneg estimate (by linarith) b1 i e he ht).trans (by nlinarith)
  have b3 : ∀ i e, OneShort i e → twos e = 3 → cost G i e ≤ 838 / 100 * κ := fun i e he ht =>
    (oneShort_step G nonneg estimate (by linarith) b2 i e he ht).trans (by nlinarith)
  set w : Exps := fun k => if k = i then 0 else 2 with hw
  have hwS : OneShort i w := ⟨by simp [w], fun k hk => Or.inr (by simp [w, hk])⟩
  have hwt : twos w = 3 := by
    have hall : ∀ i : Fin 4, (Finset.univ.filter
        (fun k : Fin 4 => (if k = i then 0 else 2 : ℕ) = 2)).card = 3 := by decide
    exact hall i
  have hc := b3 i w hwS hwt
  have hdw : dbl i w = shortE i + 1 := by
    funext k; rw [dbl_apply]; by_cases hk : k = i
    · subst hk; simp [w, shortE]
    · simp [w, shortE, hk]
  have he := terminal i w (hc.trans (by linarith))
  rw [hdw] at he
  have hsq := pow_le_pow_left₀ (nonneg i w) hc 2
  nlinarith [sq_nonneg κ]

/-- Apply the wider recurrence directly to the side lengths of a physical box. -/
theorem wide_box_short_recurrence (F : (Fin 4 → ℕ) → ℝ) {n : ℕ} (hn : 1 ≤ n)
    (nonneg : ∀ i x, (∀ k, 0 < x k) → 0 ≤ sideCost F i x)
    (estimate : ∀ i x, (∀ k, 0 < x k) →
      sideCost F i x ≤ 1 / 9 → sideCost F i (sideDouble i x) ≤ 29 / 50 * sideCost F i x ^ 2)
    (terminal : ∀ i x, (∀ k, 0 < x k) → sideCost F i x ≤ 3 / 16 →
      sideCost F i (sideDouble i x) ≤ 5 / 8 * sideCost F i x ^ 2)
    {κ : ℝ} (small : κ ≤ 1 / 45) (seed : ∀ i, shortCost F n i ≤ κ) (i : Fin 4) :
    shortCost F (2 * n) i ≤ 44 * κ ^ 2 := by
  have hpos : ∀ e : Exps, ∀ k, 0 < n * 2 ^ e k := fun e k => by positivity
  have h := wide_short_side_recurrence (atScale F n)
    (fun i e => by rw [cost_atScale]; exact nonneg i _ (hpos e))
    (fun i e he => by
      simp only [cost_atScale] at he ⊢
      rw [atScale_dbl]
      exact estimate i _ (hpos e) he)
    (fun i e he => by
      simp only [cost_atScale] at he ⊢
      rw [atScale_dbl]
      exact terminal i _ (hpos e) he)
    small (fun i => by rw [atScale_shortE]; exact seed i) i
  rwa [atScale_shortE_succ] at h

/-- A seed at 1/45 reaches the original 1/80 gap criterion after at most
five physical doublings, without measuring any of the intermediate boxes. -/
theorem short_seed_after_five (F : (Fin 4 → ℕ) → ℝ) {n : ℕ} (hn : 1 ≤ n)
    (nonneg : ∀ i x, (∀ k, 0 < x k) → 0 ≤ sideCost F i x)
    (estimate : ∀ i x, (∀ k, 0 < x k) → sideCost F i x ≤ 1 / 9 →
      sideCost F i (sideDouble i x) ≤ 29 / 50 * sideCost F i x ^ 2)
    (terminal : ∀ i x, (∀ k, 0 < x k) → sideCost F i x ≤ 3 / 16 →
      sideCost F i (sideDouble i x) ≤ 5 / 8 * sideCost F i x ^ 2)
    (seed : ∀ i, shortCost F n i ≤ 1 / 45) :
    ∀ i, shortCost F (32*n) i ≤ 1 / 80 := by
  have step {m : ℕ} (hm : 1 ≤ m) {a b : ℝ} (ha : a ≤ 1/45)
      (hb : ∀ i, shortCost F m i ≤ a) (hab : 44*a^2 ≤ b) :
      ∀ i, shortCost F (2*m) i ≤ b := fun i =>
    (wide_box_short_recurrence F hm nonneg estimate terminal ha hb i).trans hab
  have b1 := step hn (by norm_num) seed (show 44*(1/45:ℝ)^2 ≤ 2173/100000 by norm_num)
  have b2 := step (by omega) (by norm_num) b1 (show 44*(2173/100000:ℝ)^2 ≤ 2078/100000 by norm_num)
  have b3 := step (by omega) (by norm_num) b2 (show 44*(2078/100000:ℝ)^2 ≤ 1901/100000 by norm_num)
  have b4 := step (by omega) (by norm_num) b3 (show 44*(1901/100000:ℝ)^2 ≤ 1591/100000 by norm_num)
  have b5 := step (by omega) (by norm_num) b4 (show 44*(1591/100000:ℝ)^2 ≤ 1/80 by norm_num)
  have he : 32*n = 2*(2*(2*(2*(2*n)))) := by omega
  rw [he]
  exact b5

/-- The original ratio conclusion on the coarser subsequence, directly under
the larger short-side seed and the same physical transfer identifications. -/
theorem conditional_gap_wide_short (F : (Fin 4 → ℕ) → ℝ) {n : ℕ} (hn : 1 ≤ n)
    {r : ℕ → ℝ} (i : Fin 4) (hr : ∀ k, 0 ≤ r k)
    (nonneg : ∀ i x, (∀ k, 0 < x k) → 0 ≤ sideCost F i x)
    (estimate : ∀ i x, (∀ k, 0 < x k) → sideCost F i x ≤ 1 / 9 →
      sideCost F i (sideDouble i x) ≤ 29 / 50 * sideCost F i x ^ 2)
    (terminal : ∀ i x, (∀ k, 0 < x k) → sideCost F i x ≤ 3 / 16 →
      sideCost F i (sideDouble i x) ≤ 5 / 8 * sideCost F i x ^ 2)
    (seed : ∀ j, shortCost F n j ≤ 1/45)
    (from_cost : ∀ k, r k ^ (2 ^ k * (32*n)) ≤ exp (shortCost F (2 ^ k * (32*n)) i) - 1) :
    ∀ k, r k ^ (32*n) ≤ 1/2 :=
  conditional_gap_short F (by omega) i hr nonneg estimate
    (short_seed_after_five F hn nonneg estimate terminal seed) from_cost

/-- Holding the other three sides fixed identifies both successive box costs
with the same transfer spectrum. This is the trace identity required of Wilson. -/
theorem trace_cost_pair (F : (Fin 4 → ℕ) → ℝ) (x : Fin 4 → ℕ) (i : Fin 4)
    (lam : ℕ → ℝ) (hx : 0 < x i)
    (trace_id : ∀ t, 0 < t → F (Function.update x i t) = log (partition lam t)) :
    sideCost F i x = doublingCost lam (x i) ∧
    sideCost F i (sideDouble i x) = doublingCost lam (2*x i) := by
  have h0 := trace_id (x i) hx
  have h1 := trace_id (2*x i) (by omega)
  have h2 := trace_id (2*(2*x i)) (by omega)
  have hsame : Function.update x i (x i) = x := by
    funext j
    by_cases he : j = i
    · subst j; simp
    · simp [Function.update_of_ne he]
  rw [hsame] at h0
  constructor
  · unfold sideCost sideDouble doublingCost
    rw [h0, h1]
  · unfold sideCost sideDouble doublingCost
    simp only [Function.update_self, Function.update_idem]
    rw [h1,h2]

/-- Conditional F03 gap from the wider seed for a direction-by-direction
trace-class spectrum, with no separate one-doubling assumptions. The ratio at
each scale belongs to that scale's own transverse box. -/
theorem transfer_gap_of_wide_seed (F : (Fin 4 → ℕ) → ℝ)
    (lam : (Fin 4 → ℕ) → Fin 4 → ℕ → ℝ)
    (hspec : ∀ x i, (∀ j, 0 < x j) → Spectrum (lam x i))
    (trace_id : ∀ x i, (∀ j, 0 < x j) → ∀ t, 0 < t →
      F (Function.update x i t) = log (partition (lam x i) t))
    {n : ℕ} (hn : 1 ≤ n) (seed : ∀ i, shortCost F n i ≤ 1/45) (i : Fin 4) (k index : ℕ) :
    let x := shortBox (2^k*(32*n)) i
    (lam x i (index+1) / lam x i 0)^(32*n) ≤ 1/2 := by
  let m (k : ℕ) := 2^k*(32*n)
  let x (k : ℕ) := shortBox (m k) i
  let r (k : ℕ) := lam (x k) i (index+1) / lam (x k) i 0
  have hm (j : ℕ) : 0 < m j := by dsimp [m]; positivity
  have hx (j : ℕ) : ∀ d, 0 < x j d := by
    intro d
    dsimp [x, shortBox]
    split_ifs <;> have := hm j <;> omega
  have hside (j : ℕ) : x j i = m j := by simp [x,shortBox]
  have hpair (y : Fin 4 → ℕ) (d : Fin 4) (hy : ∀ j, 0 < y j) :=
    trace_cost_pair F y d (lam y d) (hy d) (trace_id y d hy)
  apply conditional_gap_wide_short F hn (r:=r) i
    (fun j => div_nonneg ((hspec _ _ (hx j)).nonneg _) (hspec _ _ (hx j)).top_pos.le)
    (fun d y hy => (hpair y d hy).1.symm ▸ doubling_cost_nonneg (hspec _ _ hy) (hy d))
    ?_ ?_ seed ?_ k
  · intro d y hy hsmall
    rw [(hpair y d hy).1] at hsmall
    rw [(hpair y d hy).1,(hpair y d hy).2]
    exact doubling_cost_sharp (hspec _ _ hy) (hy d) hsmall
  · intro d y hy hsmall
    rw [(hpair y d hy).1] at hsmall
    rw [(hpair y d hy).1,(hpair y d hy).2]
    exact doubling_cost_three_sixteenths (hspec _ _ hy) (hy d) hsmall
  · intro j
    have spec := hspec (x j) i (hx j)
    have eqcost : shortCost F (m j) i = -log (purity (lam (x j) i) (m j)) := by
      change sideCost F i (x j) = _
      rw [(hpair (x j) i (hx j)).1,hside j,doublingCost_eq spec (hm j)]
    change ratio (lam (x j) i) (m j) index ≤ exp (shortCost F (m j) i) - 1
    rw [eqcost, exp_neg, exp_log (purity_pos spec (hm j)), ← one_div]
    exact ((summable_ratio spec (hm j)).le_tsum index
      (fun l _ => (ratio_mem_unit spec (m j) l).1)).trans (purity_bounds spec (hm j)).2.2.1

/-- A sufficient estimate on the complete excited trace; it includes every
state and degeneracy. -/
theorem cost_le_twice_excited {lam : ℕ → ℝ} (h : Spectrum lam) {n : ℕ} (hn : 1 ≤ n) :
    doublingCost lam n ≤ 2 * excited lam n := by
  have hq : 0 ≤ excitedSquares lam n := tsum_nonneg fun j => sq_nonneg _
  have hs : 0 ≤ excited lam n := tsum_nonneg fun j => (ratio_mem_unit h n j).1
  rw [doublingCost_eq h hn, (purity_bounds h hn).1, Real.log_div (by positivity) (by positivity),
    Real.log_pow]
  have h1 := Real.log_nonneg (show 1 ≤ 1 + excitedSquares lam n by linarith)
  have h2 := Real.log_le_sub_one_of_pos (show 0 < 1 + excited lam n by positivity)
  push_cast
  linarith

/-- A bound of 1/90 on the full excited spectrum at the original scale is
sufficient for a uniform lattice ratio on all coarser dyadic boxes. -/
theorem transfer_gap_of_excited_seed (F : (Fin 4 → ℕ) → ℝ)
    (lam : (Fin 4 → ℕ) → Fin 4 → ℕ → ℝ)
    (hspec : ∀ x i, (∀ j, 0 < x j) → Spectrum (lam x i))
    (trace_id : ∀ x i, (∀ j, 0 < x j) → ∀ t, 0 < t →
      F (Function.update x i t) = log (partition (lam x i) t))
    {n : ℕ} (hn : 1 ≤ n)
    (seed : ∀ i, excited (lam (shortBox n i) i) n ≤ 1/90) (i : Fin 4) (k index : ℕ) :
    let x := shortBox (2^k*(32*n)) i
    (lam x i (index+1) / lam x i 0)^(32*n) ≤ 1/2 := by
  apply transfer_gap_of_wide_seed F lam hspec trace_id hn _ i k index
  intro d
  let x := shortBox n d
  have hx : ∀ j, 0 < x j := by
    intro j
    dsimp [x, shortBox]
    split_ifs <;> omega
  have hd : x d = n := by simp [x,shortBox]
  change sideCost F d x ≤ _
  rw [(trace_cost_pair F x d _ (hx d) (trace_id x d hx)).1, hd]
  have hb := cost_le_twice_excited (hspec x d hx) hn
  have hsmall : excited (lam x d) n ≤ 1/90 := seed d
  linarith

/-- The actual finite Z₂ torus realizes the trace representation in every
direction, so its only remaining input here is the wider short-side seed. -/
theorem z2_all_ratios_of_wide_seed {β : ℝ} (hβ : 0 ≤ β) {n : ℕ} (hn : 1 ≤ n)
    (seed : ∀ i, shortCost (z2F β) n i ≤ 1/45) (i : Fin 4) (k index : ℕ) :
    let x := shortBox (2^k*(32*n)) i
    let lam := z2Spec i hβ (transverse i x)
    (lam (index+1) / lam 0)^(32*n) ≤ 1/2 := by
  apply transfer_gap_of_wide_seed (z2F β) (fun x d => z2Spec d hβ (transverse d x))
    (fun _ d _ => z2Spec_spectrum d hβ _) _ hn seed i k index
  intro x d _ t ht
  have hd : Function.update x d t d = t := Function.update_self d t x
  have hs : transverse d (Function.update x d t) = transverse d x := by
    funext j
    simp [transverse, Function.update_of_ne j.2]
  unfold z2F
  rw [z2Z_eq_partition d hβ _ (by rw [hd]; exact ht), hd, hs]

end YMFormal
