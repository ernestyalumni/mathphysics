import Mathlib

set_option format.width 200

namespace YMFormal

open Real Finset

abbrev Exps := Fin 4 → ℕ

def dbl (i : Fin 4) (e : Exps) : Exps := e + Pi.single i 1

def cost (G : Exps → ℝ) (i : Fin 4) (e : Exps) : ℝ := 2 * G e - G (dbl i e)

theorem dbl_comm (i j : Fin 4) (e : Exps) : dbl i (dbl j e) = dbl j (dbl i e) := by
  unfold dbl; abel

theorem cost_swap (G : Exps → ℝ) (i j : Fin 4) (e : Exps) :
    cost G i (dbl j e) = 2 * cost G i e - 2 * cost G j e + cost G j (dbl i e) := by
  unfold cost; rw [dbl_comm i j e]; ring

theorem dbl_apply (i : Fin 4) (e : Exps) (k : Fin 4) : dbl i e k = e k + if k = i then 1 else 0 := by
  simp [dbl, Pi.single_apply]

theorem dbl_update_zero {e : Exps} {k : Fin 4} (hk : e k = 1) :
    dbl k (Function.update e k 0) = e := by
  funext x
  rw [dbl_apply]
  by_cases hx : x = k
  · subst hx; simp [hk]
  · simp [hx]

def twos (e : Exps) : ℕ := (Finset.univ.filter (fun k => e k = 2)).card

theorem twos_update_one {e : Exps} {h : Fin 4} (hh : e h = 2) :
    twos (Function.update e h 1) + 1 = twos e := by
  unfold twos
  have : Finset.univ.filter (fun k => Function.update e h 1 k = 2) =
      (Finset.univ.filter (fun k => e k = 2)).erase h := by
    ext k
    by_cases hk : k = h
    · subst hk; simp
    · simp [hk]
  rw [this, Finset.card_erase_of_mem (by simp [hh])]
  have : 0 < (Finset.univ.filter (fun k => e k = 2)).card :=
    Finset.card_pos.mpr ⟨h, by simp [hh]⟩
  omega

def sideDouble (i : Fin 4) (x : Fin 4 → ℕ) : Fin 4 → ℕ := Function.update x i (2 * x i)

def sideCost (F : (Fin 4 → ℕ) → ℝ) (i : Fin 4) (x : Fin 4 → ℕ) : ℝ :=
  2 * F x - F (sideDouble i x)

def atScale (F : (Fin 4 → ℕ) → ℝ) (n : ℕ) : Exps → ℝ := fun e => F (fun k => n * 2 ^ e k)

theorem atScale_dbl (n : ℕ) (i : Fin 4) (e : Exps) :
    (fun k => n * 2 ^ (dbl i e k)) = sideDouble i (fun k => n * 2 ^ e k) := by
  funext k
  rw [dbl_apply, sideDouble]
  by_cases hk : k = i
  · subst hk; simp [pow_succ]; ring
  · simp [hk]

theorem cost_atScale (F : (Fin 4 → ℕ) → ℝ) (n : ℕ) (i : Fin 4) (e : Exps) :
    cost (atScale F n) i e = sideCost F i (fun k => n * 2 ^ e k) := by
  unfold cost sideCost atScale; rw [atScale_dbl]

theorem exp_sub_one_le_ninth {p : ℝ} (h0 : 0 ≤ p) (h1 : p ≤ 1 / 9) :
    exp p - 1 ≤ 10578 / 10000 * p := by
  have h := Real.exp_bound' h0 (by linarith : p ≤ 1) (n := 4) (by norm_num)
  simp only [Finset.sum_range_succ, Finset.sum_range_zero, Nat.factorial] at h
  norm_num at h
  have p2 : p ^ 2 ≤ 1 / 9 * p := by nlinarith
  have p3 : p ^ 3 ≤ 1 / 81 * p := by nlinarith
  have p4 : p ^ 4 ≤ 1 / 729 * p := by nlinarith [mul_nonneg h0 (sq_nonneg p)]
  nlinarith

def OneShort (i : Fin 4) (e : Exps) : Prop := e i = 0 ∧ ∀ k, k ≠ i → e k = 1 ∨ e k = 2

def shortE (i : Fin 4) : Exps := fun k => if k = i then 0 else 1

theorem oneShort_twos_zero {i : Fin 4} {e : Exps} (he : OneShort i e) (ht : twos e = 0) :
    e = shortE i := by
  funext k
  by_cases hk : k = i
  · subst hk; simp [shortE, he.1]
  · simp only [shortE, hk, if_false]
    rcases he.2 k hk with h | h
    · exact h
    · exfalso
      have : k ∈ Finset.univ.filter (fun k => e k = 2) := by simp [h]
      unfold twos at ht
      rw [Finset.card_eq_zero] at ht
      simp [ht] at this

theorem oneShort_step (G : Exps → ℝ) (nonneg : ∀ i e, 0 ≤ cost G i e)
    (estimate : ∀ i e, cost G i e ≤ 1 / 9 → cost G i (dbl i e) ≤ 29 / 50 * cost G i e ^ 2)
    {A : ℝ} (hA : A ≤ 1 / 9) {j : ℕ}
    (ih : ∀ i e, OneShort i e → twos e = j → cost G i e ≤ A) :
    ∀ i e, OneShort i e → twos e = j + 1 → cost G i e ≤ 2 * A + 29 / 50 * A ^ 2 := by
  intro i e he ht
  obtain ⟨h, hh⟩ : ∃ h, e h = 2 := by
    have : 0 < twos e := by omega
    obtain ⟨h, hmem⟩ := Finset.card_pos.mp this
    exact ⟨h, by simpa using hmem⟩
  have hhi : h ≠ i := by rintro rfl; have := he.1; omega
  set y := Function.update e h 1 with hy
  have hye : dbl h y = e := by
    funext x; rw [dbl_apply]; by_cases hx : x = h
    · subst hx; simp [y, hh]
    · simp [y, hx]
  have hyi : y i = 0 := by simp [y, Ne.symm hhi, he.1]
  have hyS : OneShort i y := by
    refine ⟨hyi, fun k hk => ?_⟩
    by_cases hx : k = h
    · subst hx; simp [y]
    · simpa [y, hx] using he.2 k hk
  have hytw : twos y = j := by have := twos_update_one hh; rw [← hy] at this; omega
  set z := Function.update (dbl i y) h 0 with hz
  have hdy : dbl i y h = 1 := by rw [dbl_apply]; simp [y, hhi]
  have hze : dbl h z = dbl i y := dbl_update_zero hdy
  have hzS : OneShort h z := by
    refine ⟨by simp [z], fun k hk => ?_⟩
    simp only [z, Function.update_of_ne hk, dbl_apply]
    by_cases hxi : k = i
    · subst hxi; simp [hyi]
    · simpa [hxi] using hyS.2 k hxi
  have hztw : twos z = j := by
    rw [← hytw]
    unfold twos
    congr 1
    ext x
    simp only [Finset.mem_filter, Finset.mem_univ, true_and]
    by_cases hx : x = h
    · subst hx; simp [z, y]
    · simp only [z, Function.update_of_ne hx, dbl_apply]
      by_cases hxi : x = i
      · subst hxi; simp [hyi]
      · simp [hxi]
  have h1 := ih i y hyS hytw
  have h2 := ih h z hzS hztw
  have hz0 := nonneg h z
  have h3 : cost G h (dbl i y) ≤ 29 / 50 * cost G h z ^ 2 := by
    rw [← hze]; exact estimate h z (h2.trans hA)
  have hsq : cost G h z ^ 2 ≤ A ^ 2 := pow_le_pow_left₀ hz0 h2 2
  have hy0 := nonneg h y
  have hswap := cost_swap G i h y
  rw [hye] at hswap
  linarith

def shortBox (n : ℕ) (i : Fin 4) : Fin 4 → ℕ := fun k => if k = i then n else 2 * n

def shortCost (F : (Fin 4 → ℕ) → ℝ) (n : ℕ) (i : Fin 4) : ℝ := sideCost F i (shortBox n i)

theorem shortCost_eq (F : (Fin 4 → ℕ) → ℝ) (n : ℕ) (i : Fin 4) :
    shortCost F n i = 2 * F (shortBox n i) - F (fun _ => 2 * n) := by
  unfold shortCost sideCost
  congr 2
  funext k
  by_cases hk : k = i
  · subst hk; simp [sideDouble, shortBox]
  · simp [sideDouble, shortBox, hk]

theorem atScale_shortE (F : (Fin 4 → ℕ) → ℝ) (n : ℕ) (i : Fin 4) :
    cost (atScale F n) i (shortE i) = shortCost F n i := by
  rw [cost_atScale, shortCost]
  congr 1
  funext k
  by_cases hk : k = i
  · subst hk; simp [shortE, shortBox]
  · simp [shortE, shortBox, hk, mul_comm]

theorem atScale_shortE_succ (F : (Fin 4 → ℕ) → ℝ) (n : ℕ) (i : Fin 4) :
    cost (atScale F n) i (shortE i + 1) = shortCost F (2 * n) i := by
  rw [cost_atScale, shortCost]
  congr 1
  funext k
  by_cases hk : k = i
  · subst hk; simp [shortE, shortBox, mul_comm]
  · simp [shortE, shortBox, hk]; ring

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

theorem log_collision_small {p q : ℝ} (hp : 0 ≤ p) (hs : p ≤ 3/16) (hq : 0 < q)
    (hx : 1-q ≤ ((221/200)*p)^2/2) : -Real.log q ≤ (5/8)*p^2 := by
  have hqmin : (978/1000:ℝ) ≤ q := by
    nlinarith [pow_le_pow_left₀ hp hs 2]
  have hlog := Real.log_le_sub_one_of_pos (inv_pos.mpr hq)
  rw [Real.log_inv] at hlog
  apply hlog.trans
  rw [sub_le_iff_le_add, inv_eq_one_div, div_le_iff₀ hq]
  nlinarith only [hx, mul_nonneg (sq_nonneg p) (sub_nonneg.mpr hqmin), sq_nonneg p]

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

#print axioms exp_sub_one_le_ninth

#print axioms log_collision_small

#print axioms wide_box_short_recurrence

end YMFormal
