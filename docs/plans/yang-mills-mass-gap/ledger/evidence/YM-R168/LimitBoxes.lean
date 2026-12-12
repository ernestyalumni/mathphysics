import Pressure

set_option autoImplicit false
set_option maxHeartbeats 1400000

noncomputable section
namespace YMR168
open YMR134 Real Filter
open scoped Topology

def cubicValues (g : BoxLog) : Set ℝ := {z | ∃ n : ℕ, 0 < n ∧ cube g n = z}

def bulk (g : BoxLog) : ℝ := sInf (cubicValues g)

variable {g : BoxLog} {a b c d m n : ℕ}

lemma has_cube (g : BoxLog) : (cubicValues g).Nonempty :=
  ⟨cube g 1, 1, Nat.zero_lt_one, rfl⟩

lemma cube_bdd (S : Symmetry g) (M : AxisMoments g) : BddBelow (cubicValues g) := by
  refine ⟨16 * cube g (2*1) - 15 * strip g 1, ?_⟩
  rintro _ ⟨k, hk, rfl⟩
  exact all_cubes S M Nat.zero_lt_one hk

theorem bulk_floor (S : Symmetry g) (M : AxisMoments g) (hm : 0 < m) :
    16 * cube g (2*m) - 15 * strip g m ≤ bulk g := by
  refine le_csInf (has_cube g) ?_
  rintro _ ⟨k,hk,rfl⟩
  exact all_cubes S M hm hk

theorem bulk_le (S : Symmetry g) (M : AxisMoments g)
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) :
    bulk g ≤ pressure g a b c d := by
  let n := a+b+c+d
  have h : bulk g ≤ cube g n := csInf_le (cube_bdd S M) ⟨n, by unfold n; omega, rfl⟩
  exact h.trans (rect_anti S M ha hb hc hd (by unfold n; omega) (by unfold n; omega)
    (by unfold n; omega) (by unfold n; omega))

/-- The limit holds along every filter on which all four sides diverge. -/
theorem pressure_limit (S : Symmetry g) (M : AxisMoments g)
    {ι : Type*} {l : Filter ι} {u v w x : ι → ℕ}
    (hu : Tendsto u l atTop) (hv : Tendsto v l atTop)
    (hw : Tendsto w l atTop) (hx : Tendsto x l atTop) :
    Tendsto (fun i => pressure g (u i) (v i) (w i) (x i)) l (𝓝 (bulk g)) := by
  apply tendsto_order.2
  constructor
  · intro y hy
    filter_upwards [hu.eventually (eventually_ge_atTop 1), hv.eventually (eventually_ge_atTop 1),
      hw.eventually (eventually_ge_atTop 1), hx.eventually (eventually_ge_atTop 1)] with i a b c d
    exact hy.trans_le (bulk_le S M a b c d)
  · intro y hy
    obtain ⟨z,hz,hzy⟩ := exists_lt_of_csInf_lt (has_cube g) hy
    obtain ⟨m,hm,rfl⟩ := hz
    filter_upwards [hu.eventually (eventually_ge_atTop m), hv.eventually (eventually_ge_atTop m),
      hw.eventually (eventually_ge_atTop m), hx.eventually (eventually_ge_atTop m)] with i a b c d
    exact (rect_anti S M hm hm hm hm a b c d).trans_lt hzy

def excess (g : BoxLog) (a b c d : ℕ) :=
  g a b c d - sites a b c d * bulk g

def cubEx (g : BoxLog) (n : ℕ) := excess g n n n n

def stripEx (g : BoxLog) (m : ℕ) := excess g m (2*m) (2*m) (2*m)

lemma excess_eq (g : BoxLog) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) :
    excess g a b c d = sites a b c d * (pressure g a b c d - bulk g) := by
  have hp : 0 < sites a b c d := by unfold sites; positivity
  unfold excess pressure
  rw [mul_sub, mul_div_cancel₀ _ hp.ne']

theorem excess_nn (S : Symmetry g) (M : AxisMoments g)
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) :
    0 ≤ excess g a b c d := by
  rw [excess_eq g ha hb hc hd]
  exact mul_nonneg (by unfold sites; positivity) (sub_nonneg.mpr (bulk_le S M ha hb hc hd))

lemma strip_eq (g : BoxLog) (m : ℕ) :
    2 * stripEx g m = boxCost g m + cubEx g (2*m) := by
  unfold stripEx cubEx excess sites boxCost cost axis
  push_cast
  ring

theorem cube_bound (S : Symmetry g) (M : AxisMoments g) (hm : 0 < m) :
    0 ≤ cubEx g (2*m) ∧ cubEx g (2*m) ≤ 15 * boxCost g m := by
  have hp : 0 < 2*m := by omega
  refine ⟨excess_nn S M hp hp hp hp, ?_⟩
  have vb : 0 < sites (2*m) (2*m) (2*m) (2*m) := by unfold sites; positivity
  have h := mul_le_mul_of_nonneg_left (bulk_floor S M hm) vb.le
  have id : sites (2*m) (2*m) (2*m) (2*m) = 2 * sites m (2*m) (2*m) (2*m) := by
    unfold sites
    push_cast
    ring
  have h1 := excess_eq g hp hp hp hp
  have h2 := excess_eq g hm hp hp hp
  change cubEx g (2*m) = _ * (cube g (2*m) - bulk g) at h1
  change stripEx g m = _ * (strip g m - bulk g) at h2
  rw [id] at h h1
  linarith only [h,h1,h2,strip_eq g m]

theorem strip_bound (S : Symmetry g) (M : AxisMoments g) (hm : 0 < m) :
    boxCost g m / 2 ≤ stripEx g m ∧ stripEx g m ≤ 8 * boxCost g m := by
  obtain ⟨lo,hi⟩ := cube_bound S M hm
  constructor <;> linarith only [lo,hi,strip_eq g m]

#print axioms cube_bdd
#print axioms bulk_floor
#print axioms bulk_le
#print axioms pressure_limit
#print axioms excess_nn
#print axioms strip_eq
#print axioms cube_bound
#print axioms strip_bound

end YMR168
end
