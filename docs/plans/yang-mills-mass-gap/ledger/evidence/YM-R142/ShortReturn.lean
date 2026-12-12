import ShortHaar

/-! Only one pulse on one box is needed for each upper estimate.
The frequent seed and the eventual comparisons must meet. -/
set_option autoImplicit false
set_option maxHeartbeats 2400000
noncomputable section
namespace YMR142
open Filter YM YM.GraphWilson YMR134S
open scoped Topology BigOperators Classical

variable {Γ : Type*} {F : Filter Γ} {H : Gauge} {β : Γ → ℝ}
    {n M : Γ → ℕ} {L j : ℕ} {x B ε : ℝ}

def rate : ℝ := (99/100:ℝ)^2

def Witness (H : Gauge) (β : ℝ) (m n j : ℕ) (x B ε : ℝ) : Prop :=
  ∃ (d : ℕ) (A : Pulse H n),
    Room m n j d (2*(j*m)) (2*((j+1)*m)) ∧
    x ≤ longPair β A d (2*(j*m)) - longPair β A d (2*((j+1)*m)) + ε ∧
    shortCost β A d ≤ B

theorem one_box {m n : ℕ} {b : ℝ} (hb : 0 ≤ b) (hm : 512 ≤ m) (hn : m ≤ n)
    (cap : YMR134.kappa H b m ≤ 99/1699)
    (data : Witness H b m n j x B ε) : x ≤ rate^j * B + ε := by
  obtain ⟨d,A,room,first,second⟩ := data
  have edge := YMR134.wilson_graph_margin_wide H hb hm hn
    (by norm_num) (by norm_num) cap
  rw [show (1699/100:ℝ)*(99/1699) = 99/100 by norm_num] at edge
  have bound := haar_pair (by omega) b A room edge
  exact first.trans (add_le_add
    (bound.trans (mul_le_mul_of_nonneg_left second (pow_nonneg (sq_nonneg _) _))) le_rfl)

/-- Fixed finite error is permitted here. No restriction on a word width
other than fitting on both tori. -/
def Match (F : Filter Γ) (H : Gauge) (β : Γ → ℝ) (n M : Γ → ℕ) (L j : ℕ)
    (x B ε : ℝ) : Prop :=
  ∀ᶠ r in F, Witness H (β r) (L*M r) (n r) j x B ε

theorem returning (hM : Tendsto (fun r => L*M r) F atTop)
    (side : ∀ᶠ r in F, L*M r ≤ n r)
    (seed : RawSeed F H β (fun r => L*M r))
    (data : Match F H β n M L j x B ε) :
    x ≤ rate^j * B + ε := by
  obtain ⟨r,⟨hb,cap⟩,hm,hn,wit⟩ := ((seed_of_raw hM seed).and_eventually
    ((hM.eventually (eventually_ge_atTop 512)).and (side.and data))).exists
  exact one_box hb hm hn cap wit

/-- A convenient bounded-cost special case. -/
theorem returning_limit (hM : Tendsto (fun r => L*M r) F atTop)
    (side : ∀ᶠ r in F, L*M r ≤ n r)
    (seed : RawSeed F H β (fun r => L*M r))
    (data : ∀ e : ℝ, 0 < e → Match F H β n M L j x B e) :
    x ≤ rate^j * B := by
  by_contra! bad
  have win := returning hM side seed (data ((x-rate^j*B)/2) (by linarith))
  linarith

#print axioms one_box
#print axioms returning
#print axioms returning_limit
end YMR142
end
