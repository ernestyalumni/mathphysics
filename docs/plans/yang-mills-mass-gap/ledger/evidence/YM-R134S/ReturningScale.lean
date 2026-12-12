import RowLimit

/-!
The small tail is obtained on the same regulator filter on which the
source controls hold. A frequent seed need not persist on a smaller
filter. No dyadic relation between m and n is used.
-/
set_option autoImplicit false
set_option maxHeartbeats 500000
noncomputable section
namespace YMR134S

open Filter
open scoped Topology BigOperators Classical

variable {Γ : Type*} {F : Filter Γ}

def SeparatedScales (F : Filter Γ) (m n : Γ → ℕ) : Prop :=
  Tendsto m F atTop ∧ Tendsto (fun r => (n r : ℝ) / (m r : ℝ)) F atTop

/-- Native period 2n = PM with mesh denominator M and physical period P.
An elementary physical length L gives the discrete step m = LM. -/
theorem separated_returning {m n M P : Γ → ℕ} {L : ℕ} (hp : 0 < L)
    (hM : Tendsto M F atTop) (hP : Tendsto P F atTop)
    (length : ∀ᶠ r in F, m r = L * M r) (even : ∀ᶠ r in F, 2 * n r = P r * M r) :
    SeparatedScales F m n := by
  constructor
  · refine tendsto_atTop_mono' F ?_ hM
    filter_upwards [length] with r hr
    rw [hr]
    exact Nat.le_mul_of_pos_left _ hp
  · have hL : 0 < (L : ℝ) := by exact_mod_cast hp
    have h : Tendsto (fun r => (P r : ℝ)) F atTop :=
      tendsto_natCast_atTop_atTop.comp hP
    apply (h.atTop_div_const (show 0 < 2 * (L : ℝ) by positivity)).congr'
    filter_upwards [length, even, hM.eventually (eventually_gt_atTop 0)] with r hm hn hm0
    have hm' : 0 < (M r : ℝ) := by exact_mod_cast hm0
    have hn' : 2 * (n r : ℝ) = (P r : ℝ) * M r := by exact_mod_cast hn
    rw [hm, Nat.cast_mul]
    field_simp
    nlinarith only [hn']

theorem eventual_room {m n : Γ → ℕ} (h : SeparatedScales F m n) (base : ℕ) :
    ∀ᶠ r in F, base ≤ m r ∧ m r ≤ n r := by
  filter_upwards [h.1.eventually (eventually_ge_atTop base),
    h.1.eventually (eventually_gt_atTop 0), h.2.eventually (eventually_ge_atTop 1)]
    with r hm mp hr
  have hp : 0 < (m r : ℝ) := by exact_mod_cast mp
  exact ⟨hm, by exact_mod_cast (one_le_div hp).mp hr⟩

theorem vanishing_tail {q : ℝ} (pos : 0 < q) (lt : q < 1)
    {m n : Γ → ℕ} (h : SeparatedScales F m n) :
    Tendsto (fun r => 9 * (q ^ ((n r : ℝ) / m r))^2 / 16) F (𝓝 0) := by
  have hz : Tendsto (fun r => q ^ ((n r : ℝ) / m r)) F (𝓝 0) := by
    simp only [Real.rpow_def_of_pos pos]
    exact Real.tendsto_exp_atBot.comp (h.2.const_mul_atTop_of_neg (Real.log_neg pos lt))
  simpa using ((hz.pow 2).const_mul 9).div_const 16

/-- A finite margin theorem with an arbitrary lower scale threshold
suffices. The power and its coefficient are the native R134L ones. -/
theorem frequent_of_seed {B : SamplesAt Γ} {q : ℝ} {base : ℕ} {good : Γ → Prop}
    (pos : 0 < q) (lt : q < 1) (scale : SeparatedScales F B.m B.n)
    (seed : ∃ᶠ r in F, good r)
    (finite : ∀ r, good r → base ≤ B.m r → B.m r ≤ B.n r →
      ∀ᶠ j in atTop, YMR134.Margin (B.K r j) (B.m r) (2*B.n r) q
        (q ^ ((B.n r : ℝ) / B.m r))) :
    FrequentMargin B F q := by
  intro δ hd
  have ht := (vanishing_tail pos lt scale).eventually (gt_mem_nhds hd)
  refine (seed.and_eventually ((eventual_room scale base).and ht)).mono ?_
  rintro r ⟨h,⟨hm,hn⟩,tail⟩
  exact ⟨_,tail.le,finite r h hm hn⟩

#print axioms separated_returning
#print axioms eventual_room
#print axioms vanishing_tail
#print axioms frequent_of_seed
end YMR134S
end
