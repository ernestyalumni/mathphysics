import LimitBoxes
import Density

set_option autoImplicit false
set_option maxHeartbeats 1600000

noncomputable section
namespace YMR168
open YMR134 YM Real Filter
open scoped Topology

def logarithm (G : Gauge) (β : ℝ) : BoxLog := logBox (wilson G β)

variable (G : Gauge) {β : ℝ} {m : ℕ}

lemma wilson_axes (hb : 0 ≤ β) : AxisMoments (logarithm G β) :=
  (wilson_transfers G hb).moments (wilson_positive G β)

/-- The parameter is fixed in the rectangular limit. -/
theorem wilson_pressure_limit (hb : 0 ≤ β)
    {ι : Type*} {l : Filter ι} {u v w x : ι → ℕ}
    (hu : Tendsto u l atTop) (hv : Tendsto v l atTop)
    (hw : Tendsto w l atTop) (hx : Tendsto x l atTop) :
    Tendsto (fun i => log (wilson G β (u i) (v i) (w i) (x i)) /
      sites (u i) (v i) (w i) (x i)) l (𝓝 (bulk (logarithm G β))) :=
  pressure_limit (wilson_symmetry G β).logBox (wilson_axes G hb) hu hv hw hx

theorem wilson_cube (hb : 0 ≤ β) (hm : 0 < m) :
    0 ≤ cubEx (logarithm G β) (2*m) ∧
      cubEx (logarithm G β) (2*m) ≤ 15 * kappa G β m :=
  cube_bound (wilson_symmetry G β).logBox (wilson_axes G hb) hm

theorem wilson_strip (hb : 0 ≤ β) (hm : 0 < m) :
    kappa G β m / 2 ≤ stripEx (logarithm G β) m ∧
      stripEx (logarithm G β) m ≤ 8 * kappa G β m :=
  strip_bound (wilson_symmetry G β).logBox (wilson_axes G hb) hm

theorem wilson_identity (β : ℝ) (m : ℕ) :
    2 * stripEx (logarithm G β) m = kappa G β m + cubEx (logarithm G β) (2*m) :=
  strip_eq (logarithm G β) m

theorem wilson_bridge (hb : 0 ≤ β) (hm : 0 < m) :
    kappa G β m + cubEx (logarithm G β) (2*m) ≤ 16 * cubEx (logarithm G β) m := by
  let g := logarithm G β
  have h : pressure g m (2*m) (2*m) (2*m) ≤ pressure g m m m m :=
    rect_anti (wilson_symmetry G β).logBox (wilson_axes G hb)
      hm hm hm hm le_rfl (by omega) (by omega) (by omega)
  have h2 : 0 < 2*m := by omega
  have h3 : stripEx g m ≤ 8 * cubEx g m := by
    unfold stripEx cubEx
    rw [excess_eq g hm h2 h2 h2, excess_eq g hm hm hm hm]
    have vid : sites m (2*m) (2*m) (2*m) = 8 * sites m m m m := by
      unfold sites
      push_cast
      ring
    rw [vid, mul_assoc]
    exact mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left
      (sub_le_sub_right h _) (by unfold sites; positivity)) (by norm_num)
  rw [← wilson_identity]
  change 2 * stripEx g m ≤ 16 * cubEx g m
  linarith only [h3]

/-- Here beta may vary with the index, but each infinite pressure uses
exactly the beta and gauge of the corresponding finite box. -/
theorem wilson_vanish {ι : Type*} {l : Filter ι} {t : ι → ℝ} {a : ι → ℕ}
    (ev : ∀ᶠ i in l, 0 ≤ t i ∧ 0 < a i) :
    Tendsto (fun i => kappa G (t i) (a i)) l (𝓝 0) ↔
    Tendsto (fun i => stripEx (logarithm G (t i)) (a i)) l (𝓝 0) := by
  have bd := ev.mono (fun _ h => wilson_strip G h.1 h.2)
  have nn : ∀ᶠ i in l, 0 ≤ kappa G (t i) (a i) :=
    ev.mono (fun _ h => (YMR165.wilson_diagonal G h.1 h.2 le_rfl).1)
  constructor
  · intro h
    have up : Tendsto (fun i => 8 * kappa G (t i) (a i)) l (𝓝 0) := by
      simpa only [mul_zero] using h.const_mul 8
    exact tendsto_of_tendsto_of_tendsto_of_le_of_le' tendsto_const_nhds up
      ((nn.and bd).mono fun _ h => (div_nonneg h.1 (by norm_num : (0:ℝ) ≤ 2)).trans h.2.1) (bd.mono fun _ h => h.2)
  · intro h
    have up : Tendsto (fun i => 2 * stripEx (logarithm G (t i)) (a i)) l (𝓝 0) := by
      simpa only [mul_zero] using h.const_mul 2
    refine tendsto_of_tendsto_of_tendsto_of_le_of_le' tendsto_const_nhds up nn ?_
    filter_upwards [bd] with i hi
    linarith only [hi.1]

#print axioms wilson_pressure_limit
#print axioms wilson_cube
#print axioms wilson_strip
#print axioms wilson_identity
#print axioms wilson_bridge
#print axioms wilson_vanish

end YMR168
end
