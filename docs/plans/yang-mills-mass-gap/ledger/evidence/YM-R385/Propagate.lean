import RateAxis

set_option autoImplicit false
set_option maxHeartbeats 1800000

noncomputable section
namespace YMR385
open YMR134 YMR165 YMR168 Real Filter
open scoped Topology

variable {g : BoxLog} {m n l x y z h : ℕ}

/-- Factor for an actual new side, with no parity restriction. -/
def factor (m x : ℕ) : ℝ := (x:ℝ)/m - 1

def product (m x y z : ℕ) : ℝ := factor m x * factor m y * factor m z

lemma factor_ge (hm : 0 < m) (hx : 2*m ≤ x) : 1 ≤ factor m x := by
  unfold factor
  rw [le_sub_iff_add_le, le_div_iff₀ (by positivity)]
  have e : (2:ℝ)*m ≤ x := by exact_mod_cast hx
  linarith only [e]

lemma prod_ge (hm : 0 < m) (hx : 2*m ≤ x) (hy : 2*m ≤ y) (hz : 2*m ≤ z) :
    1 ≤ product m x y z :=
  one_le_mul_of_one_le_of_one_le
    (one_le_mul_of_one_le_of_one_le (factor_ge hm hx) (factor_ge hm hy))
    (factor_ge hm hz)

/-- The cap applies to every enlarged box with a short first period. -/
theorem cut_cap (S : Symmetry g) (M : AxisMoments g)
    (hm : 0 < m) (hl : 0 < l) (hx : 2*m ≤ x) (hy : 2*m ≤ y) (hz : 2*m ≤ z) :
    remBox g (refPrice g m l) m x y z ≤ retained g m l := by
  let R := remBox g (refPrice g m l)
  have sr : Symmetry R := rem_symm S _
  have hp : 0 < 2*m := by omega
  have step : ∀ u v w : ℕ, 2*m ≤ u → 2*m ≤ v → 2*m ≤ w →
      R m u v w ≤ R m v w (2*m) := by
    intro u v w hu hv hw
    have up := hp.trans_le hu
    have vp := hp.trans_le hv
    have wp := hp.trans_le hw
    have ref : pressure g l m v w ≤ refPrice g m l :=
      rect_anti S M hl hm hp hp le_rfl le_rfl hv hw
    rw [sr.swap m u v w hm up vp wp, ← sr.cycle m (2*m) v w hm hp vp wp,
        sr.swap m (2*m) v w hm hp vp wp]
    exact rem_chord M hp hm vp wp hu hl ref
  change R m x y z ≤ _
  calc
    _ ≤ R m y z (2*m) := step _ _ _ hx hy hz
    _ ≤ R m z (2*m) (2*m) := step _ _ _ hy hz le_rfl
    _ ≤ R m (2*m) (2*m) (2*m) := step _ _ _ hz le_rfl le_rfl
    _ = _ := by
      rw [sr.swap m (2*m) (2*m) (2*m) hm hp hp hp]
      exact rem_at_base g hm hl

theorem extrapolate {f : ℕ → ℝ} (M : MomentLimit f)
    (hm : 0 < m) (hn : 2*m ≤ n) (u v : ℝ)
    (hcap : f m - (m:ℝ) * u ≤ v) :
    v - (f n - (n:ℝ)*u) ≤
      factor m n * (v - (f (2*m) - ((2*m:ℕ):ℝ)*u)) := by
  have lo := YMR165.below M (show 0 < 2*m by omega) hn
  have hi := YMR165.above M hm (show m ≤ 2*m by omega) le_rfl
  have w : 0 ≤ (n:ℝ) - 2*m := sub_nonneg.mpr (by exact_mod_cast hn)
  push_cast at lo hi ⊢
  have e : (m:ℝ) * factor m n = n - (m:ℝ) := by
    unfold factor
    field_simp
  apply le_of_mul_le_mul_left _ (show (0:ℝ) < m by positivity)
  rw [← mul_assoc, e]
  linarith only [mul_le_mul_of_nonneg_left lo (Nat.cast_nonneg (α := ℝ) m),
    mul_le_mul_of_nonneg_left hi w, mul_le_mul_of_nonneg_left hcap w]

/-- Move the last side to the front, using the cap in the short direction. -/
theorem lower_step (S : Symmetry g) (M : AxisMoments g)
    (hm : 0 < m) (hl : 0 < l) (hx : 2*m ≤ x) (hy : 2*m ≤ y) (hz : 2*m ≤ z) :
    let R := remBox g (refPrice g m l)
    let c := retained g m l
    c - R (2*m) x y z ≤ factor m z * (c - R (2*m) (2*m) x y) := by
  intro R c
  have hp : 0 < 2*m := by omega
  have xp := hp.trans_le hx
  have yp := hp.trans_le hy
  have zp := hp.trans_le hz
  have sr : Symmetry R := rem_symm S _
  rw [← sr.cycle (2*m) z x y hp zp xp yp, sr.swap (2*m) z x y hp zp xp yp]
  let u := (refPrice g m l) * ((2*m:ℕ):ℝ) * x * y
  let f := axis g (2*m) x y
  have e : ∀ j, R j (2*m) x y = f j - (j:ℝ)*u := by
    intro j
    unfold R remBox f axis sites u
    ring
  have up : R m (2*m) x y ≤ c := cut_cap S M hm hl le_rfl hx hy
  rw [e] at up
  rw [e z, e (2*m)]
  exact extrapolate (M _ _ _ hp xp yp) hm hz u c up

theorem rectangle_finite (S : Symmetry g) (M : AxisMoments g)
    (hm : 0 < m) (hl : 0 < l) (hh : m ≤ h)
    (hx : 2*m ≤ x) (hy : 2*m ≤ y) (hz : 2*m ≤ z) :
    0 ≤ cost (axis g x y z) h ∧ cost (axis g x y z) h ≤
      retained g m l + product m x y z * (boxCost g m - retained g m l) := by
  have hp : 0 < 2*m := by omega
  have mf := M x y z (hp.trans_le hx) (hp.trans_le hy) (hp.trans_le hz)
  refine ⟨(mf.rules classic).nn h (hm.trans_le hh), (cost_time mf hm hh).trans ?_⟩
  let q := refPrice g m l
  let R := remBox g q
  let c := retained g m l
  have up : R m x y z ≤ c := cut_cap S M hm hl hx hy hz
  have base : c - R (2*m) (2*m) (2*m) (2*m) = boxCost g m - c := by
    have e : R m (2*m) (2*m) (2*m) = c := by
      have sr : Symmetry R := rem_symm S q
      rw [sr.swap m (2*m) (2*m) (2*m) hm hp hp hp]
      exact rem_at_base g hm hl
    have a : cost (axis R (2*m) (2*m) (2*m)) m = boxCost g m := rem_cost g q _ _ _ _
    unfold cost axis at a
    linarith only [a, e]
  have lo : c - R (2*m) x y z ≤ product m x y z * (boxCost g m - c) := by
    have py := zero_le_one.trans (factor_ge hm hy)
    have pz := zero_le_one.trans (factor_ge hm hz)
    calc
      _ ≤ factor m z * (c - R (2*m) (2*m) x y) :=
          lower_step S M hm hl hx hy hz
      _ ≤ factor m z * (factor m y * (c - R (2*m) (2*m) (2*m) x)) :=
          mul_le_mul_of_nonneg_left (lower_step S M hm hl le_rfl hx hy) pz
      _ ≤ factor m z * (factor m y * (factor m x * (c - R (2*m) (2*m) (2*m) (2*m)))) :=
          mul_le_mul_of_nonneg_left
            (mul_le_mul_of_nonneg_left (lower_step S M hm hl le_rfl le_rfl hx) py) pz
      _ = _ := by rw [base]; unfold product; ring
  rw [← rem_cost g q m x y z]
  change 2 * R m x y z - R (2*m) x y z ≤ c + product m x y z * (boxCost g m - c)
  linarith only [up, lo]

#print axioms factor_ge
#print axioms prod_ge
#print axioms cut_cap
#print axioms extrapolate
#print axioms lower_step
#print axioms rectangle_finite

end YMR385
end
