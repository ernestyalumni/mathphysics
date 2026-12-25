"""YM-R110yi: makes PlaneRate.lean.

Usage: python3 make_plane_rate.py InfiniteDecay.lean PlaneRate.lean

The first file is InfiniteDecay.lean of YM-R110xn.  Three of its theorems are copied with their proofs, and each replacement is checked to apply
exactly as often as expected.  The rest of PlaneRate.lean is the text at the end of this script.
"""
import sys
src=open(sys.argv[1]).read()
out=sys.argv[2]
def block(start,end):
    i=src.index(start); j=src.index(end,i)
    return src[i:j]
def rep(t,a,b,n=1):
    assert t.count(a)==n, (t.count(a), n, a[:100])
    return t.replace(a,b)

# ---------- decay_time -> decay_time_seq
t1=block("/-- **Decay in the direction 0** for functions of a rectangle at the origin. -/","/-- The decay for all displacements in the first quadrant")
t1=rep(t1,"/-- **Decay in the direction 0** for functions of a rectangle at the origin. -/",
 "/-- **Decay in the direction 0** for functions of a rectangle at the origin, from the decay on a sequence of circles that get long.\n(`decay_time` of `InfiniteDecay.lean`, where the decay is asked for on every circle `y ≥ 6 l`; the proof is the same.) -/")
t1=rep(t1,"theorem decay_time (","theorem decay_time_seq (")
t1=rep(t1,"    (hD : ∀ y, 6*l ≤ y → Decays l β y ρ u) {t : ℕ} (ht : u ≤ t) :",
          "    {φ : ℕ → ℕ} (hφ : Tendsto φ atTop atTop) (hD : ∀ n, Decays l β (φ n) ρ u) {t : ℕ} (ht : u ≤ t) :")
t1=rep(t1,"  have key : ∀ y, 6*l + 4 * (u + t + v) + 1 ≤ y →","  have key : ∀ n, 6*l + 4 * (u + t + v) + 1 ≤ φ n →")
t1=rep(t1,"≤ a * b * ρ ^ (t - u) + 3 * (a * b) * err l y := by","≤ a * b * ρ ^ (t - u) + 3 * (a * b) * err l (φ n) := by")
t1=rep(t1,"    intro y hy\n","    intro n hy\n")
t1=rep(t1,"    obtain ⟨f, g, c, T1, T2, T3⟩ := hD y (by omega) (fun W => F (wrapS W))","    obtain ⟨f, g, c, T1, T2, T3⟩ := hD n (fun W => F (wrapS W))")
t1=rep(t1,"(y := y)","(y := φ n)",3)
t1=rep(t1,"    have he := err_nonneg l y\n","    have he := err_nonneg l (φ n)\n")
t1=rep(t1,"≤ a * err l y * b := by","≤ a * err l (φ n) * b := by")
t1=rep(t1,"≤ a * (b * err l y) := by","≤ a * (b * err l (φ n)) := by")
t1=rep(t1,"  have h1 : Tendsto (fun y => a * b * ρ ^ (t - u) + 3 * (a * b) * err l y) atTop","  have h1 : Tendsto (fun n => a * b * ρ ^ (t - u) + 3 * (a * b) * err l (φ n)) atTop")
t1=rep(t1,"    ((err_tendsto hl).const_mul _).const_add _\n","    (((err_tendsto hl).comp hφ).const_mul _).const_add _\n")
t1=rep(t1,"  filter_upwards [eventually_ge_atTop (6*l + 4 * (u + t + v) + 1)] with y hy\n  exact key y hy\n",
          "  filter_upwards [hφ.eventually (eventually_ge_atTop (6*l + 4 * (u + t + v) + 1))] with n hn\n  exact key n hn\n")
# no free y may remain
import re
left=[ln for ln in t1.split("\n") if re.search(r"(?<![A-Za-z_'])y(?![A-Za-z_'0-9])",ln)]
assert all("(y := φ n)" in ln or "`y ≥ 6 l`" in ln for ln in left), left

# ---------- decay_om -> decay_om_seq
t2=block("/-- The decay for all displacements in the first quadrant","/-- **The decay of correlations for the limit measure.** -/")
t2=rep(t2,"theorem decay_om (","theorem decay_om_seq (")
t2=rep(t2,"    (hρ1 : ρ ≤ 1) (hD : ∀ y, 6*l ≤ y → Decays l β y ρ u) {t₁ t₂ s₁ s₂ r : ℕ} (h0 : t₁ = 0 ∨ t₂ = 0)",
          "    (hρ1 : ρ ≤ 1) {φ : ℕ → ℕ} (hφ : Tendsto φ atTop atTop) (hD : ∀ n, Decays l β (φ n) ρ u) {t₁ t₂ s₁ s₂ r : ℕ}\n    (h0 : t₁ = 0 ∨ t₂ = 0)")
t2=rep(t2,"  · have h1 := decay_time hl hβ hbox","  · have h1 := decay_time_seq hl hβ hbox",2)
t2=rep(t2,"      hF' hG' hD (t := t₂) (by omega)","      hF' hG' hφ hD (t := t₂) (by omega)")
t2=rep(t2,"      hG' hF' hD (t := t₁) (by omega)","      hG' hF' hφ hD (t := t₁) (by omega)")
assert "decay_time " not in t2 and " y" not in t2.replace(" y,","")

# ---------- decorrelates_of -> decorrelatesAt_of
t3=block("/-- **The decay of correlations for the limit measure.** -/","/-! ### One box is enough -/")
t3=rep(t3,"/-- **The decay of correlations for the limit measure.** -/","/-- **The decay of correlations for the limit measure, with the rate `m / l`.** -/")
t3=rep(t3,"theorem decorrelates_of (","theorem decorrelatesAt_of (")
t3=rep(t3,"      ∫ U, F (move t s U) ∂μ = om l β F) {w : ℕ}\n    (hD : ∀ u, u ≤ w → ∀ y, 6*l ≤ y → Decays l β y (Real.exp (-(13/10) / l)) u) : Decorrelates l μ w := by",
          "      ∫ U, F (move t s U) ∂μ = om l β F) {w : ℕ} {m : ℝ} (hm0 : 0 ≤ m) {φ : ℕ → ℕ} (hφ : Tendsto φ atTop atTop)\n    (hD : ∀ u, u ≤ w → ∀ n, Decays l β (φ n) (Real.exp (-m / l)) u) : DecorrelatesAt l μ w m := by")
t3=rep(t3,"  have hρ1 : Real.exp (-(13/10) / l) ≤ 1 := by","  have hρ1 : Real.exp (-m / l) ≤ 1 := by")
t3=rep(t3,"    have : (0:ℝ) < 13/10 / l := by positivity\n","    have : (0:ℝ) ≤ m / l := div_nonneg hm0 hl0.le\n")
t3=rep(t3,"  have hρr : Real.exp (-(13/10) / l) ^ r = Real.exp (-(13/10) * (r : ℝ) / l) := by","  have hρr : Real.exp (-m / l) ^ r = Real.exp (-m * (r : ℝ) / l) := by")
t3=rep(t3,"  · exact decay_om hl hβ hbox hFm hGm ha hb hF hG (Real.exp_pos _).le hρ1 (hD u hw) ht0 (by omega)",
          "  · exact decay_om_seq hl hβ hbox hFm hGm ha hb hF hG (Real.exp_pos _).le hρ1 hφ (hD u hw) ht0 (by omega)")
t3=rep(t3,"    exact decay_om (F := fun U => F (turn U))","    exact decay_om_seq (F := fun U => F (turn U))")
t3=rep(t3,"hF.turn hG.turn (Real.exp_pos _).le hρ1 (hD v hw) hs0 (by omega)","hF.turn hG.turn (Real.exp_pos _).le hρ1 hφ (hD v hw) hs0 (by omega)")
assert "13/10" not in t3 and "decay_om " not in t3

# the line that proves exp < 1 in the original
t4=block("theorem rate_lt_one (hl : l ≠ 0)","theorem plane_state_of")
rw=[ln for ln in t4.split("\n") if ln.strip().startswith("rw [Real.exp_lt_one")]
assert len(rw)==1, rw
rwline=rw[0].strip()

head='''import InfiniteOne
import JointImplies
import PlaneRatePage
/-!
# YM-R110yi: correlations on the infinite plane decay with the rate of the lowest mass, the proof

* `decay_time_seq`, `decay_om_seq`, `decorrelatesAt_of`: the theorems `decay_time`, `decay_om`, `decorrelates_of` of `InfiniteDecay.lean`, with the
  same proofs.  There the decay in the time is asked for on **every** circle `y ≥ 6 l` and has the rate `exp (-1.3 / l)`.  The proofs use it on
  long circles only, because the state on the plane is the limit `y → ∞`.  Here it is asked for on a sequence of circles that get long, with any
  rate `exp (-m / l)`, `m ≥ 0`.
* `plane_eq_om`: a measure with the properties `PlaneState` has the integrals `om`, the limits of the states on the boxes.
* `decays_of_gap`: on one circle, the gap of the sector without flux gives the decay in the time (`gapClusters`, YM-R110xm).
* **`box_plane_rate : BoxPlaneRate`**, **`joint_plane_rate_one : JointPlaneRate`** (the statements of `PlaneRatePage.lean`).
* `joint_plane_rate`: the same on every lattice of a sequence as in `TheoremJoint`; the hypotheses are clauses of `TheoremJoint`, word for word,
  with `0 < a` and `0 ≤ β 0`.
-/
set_option autoImplicit false
set_option maxHeartbeats 800000
noncomputable section
namespace OnePage
open MeasureTheory Filter Topology

variable {l : ℕ} {β : ℝ}

'''
new='''/-- The integrals of a state of the plane are the limits `om` of the states on the boxes. -/
theorem plane_eq_om (hl : l ≠ 0) (hβ : 0 ≤ β) (hbox : OneBox l β) {μ : Measure ZField} (hμ : PlaneState l β μ)
    (u v : ℕ) (F : ZField → ℝ) (a : ℝ) (hm : Measurable F) (ha : ∀ U, |F U| ≤ a) (hF : On u v F) (t s : ℤ) :
    ∫ U, F (move t s U) ∂μ = om l β F := by
  have e1 : ∫ U, F (move t s U) ∂μ = ∫ U, F U ∂μ := by
    have h1 : ∫ U, F U ∂(μ.map (move t s)) = ∫ U, F (move t s U) ∂μ :=
      integral_map (move_meas t s).aemeasurable hm.stronglyMeasurable.aestronglyMeasurable
    rw [← h1, hμ.inv t s]
  rw [e1]
  have h1 := om_tendsto hl hβ hbox hm ha hF
  have h2 : Tendsto (fun n : ℕ => state l β n n fun U => F (unwrap U)) atTop (𝓝 (∫ U, F U ∂μ)) := by
    rw [tendsto_iff_norm_sub_tendsto_zero]
    have h3 := (err_tendsto hl).const_mul a
    rw [mul_zero] at h3
    refine squeeze_zero' (Eventually.of_forall fun n => norm_nonneg _) ?_ h3
    filter_upwards [eventually_ge_atTop (6*l), eventually_ge_atTop (4 * max u v)] with n hn1 hn2
    have h4 := hμ.limit u v F a hm ha hF n n (by rwa [min_self]) (by rwa [min_self])
    rw [min_self] at h4
    rw [Real.norm_eq_abs]
    refine h4.trans (le_of_eq ?_)
    unfold err; ring
  exact tendsto_nhds_unique h2 h1

/-- The decay in the time on one circle, from the gap of the sector without flux. -/
theorem decays_of_gap (hl : l ≠ 0) (hβ : 0 ≤ β) {y : ℕ} (hy : y ≠ 0) {m : ℝ} (hm : 0 < m)
    (h : ∀ (ι : Type) (lam : ι → ℝ) (top : ι), Reads (Abox l 1 β) y lam top → ∀ j, j ≠ top → lam j ≤ Real.exp (-m / l) * lam top)
    (u : ℕ) : Decays l β y (Real.exp (-m / l)) u := by
  have hl0 : (0:ℝ) < l := Nat.cast_pos.2 (Nat.pos_of_ne_zero hl)
  have hρ : Real.exp (-m / l) < 1 := by
    RWLINE
    have : (0:ℝ) < m / l := div_pos hm hl0
    linarith
  exact gapClusters l y β _ hl hy hβ (Real.exp_pos _).le hρ h u

/-- **One lattice: the rate of the decay on the plane is the gap of the long circles.** -/
theorem box_plane_rate : BoxPlaneRate := by
  intro l β m μ hl hβ hm hbox hμ hgap w
  choose φ hφ1 hφ2 using hgap
  have hψ : Tendsto (fun n : ℕ => φ (n + 1)) atTop atTop :=
    tendsto_atTop_atTop.2 fun b => ⟨b, fun n hn => le_trans hn (le_trans (Nat.le_add_right n 1) (hφ1 (n + 1)))⟩
  refine decorrelatesAt_of hl hβ hbox (plane_eq_om hl hβ hbox hμ) hm.le hψ ?_
  intro u _ n
  have hy : φ (n + 1) ≠ 0 := by
    have := hφ1 (n + 1)
    omega
  exact decays_of_gap hl hβ hy hm (hφ2 (n + 1)) u

/-- **A lattice of the joint theorem**: the correlations on the infinite plane decay with the rate `a / l`. -/
theorem joint_plane_rate_one : JointPlaneRate := by
  intro a b l β σ μ hl hβ ha h w
  have hgap : ∀ k : ℕ, ∃ y : ℕ, k ≤ y ∧ ∀ (ι : Type) (lam : ι → ℝ) (top : ι), Reads (Abox l 1 β) y lam top →
      ∀ j, j ≠ top → lam j ≤ Real.exp (-a / l) * lam top := by
    intro k
    refine ⟨(k + 1) * l, ?_, fun ι lam top hr => ((h.mass (k + 1) (Nat.le_add_left 1 k) 1 (Or.inl rfl)).2 ι lam top hr).1⟩
    calc k ≤ k + 1 := Nat.le_add_right k 1
      _ = (k + 1) * 1 := (Nat.mul_one _).symm
      _ ≤ (k + 1) * l := Nat.mul_le_mul le_rfl (Nat.one_le_iff_ne_zero.2 hl)
  exact box_plane_rate l β a μ hl hβ ha h.box h.plane hgap w

/-- **The decay with the rate of the lowest mass on every lattice of the joint theorem.** -/
theorem joint_plane_rate {a b : ℝ} {P : ℕ} {d : ℕ → ℕ} {β σ : ℕ → ℝ} {μ : ℕ → Measure ZField} (ha : 0 < a) (h0 : 0 ≤ β 0)
    (hd : ∀ N, 3 ^ N ≤ d N)
    (hw : ∀ N, |β N - β 0 - 11 / (3 * Real.pi ^ 2) * Real.log (d N)| ≤ Real.log (d N) / 10 ^ 6)
    (hl : ∀ N, OnLattice a b (P * d N) (β N) (σ N) (μ N)) (N w : ℕ) : DecorrelatesAt (P * d N) (μ N) w a := by
  have l0 : P * d N ≠ 0 := (Nat.lt_of_lt_of_le Nat.zero_lt_one (tensionBox_side (hl N).flux)).ne'
  have d1 : (1 : ℝ) ≤ d N := by exact_mod_cast (Nat.one_le_pow N 3 (by norm_num)).trans (hd N)
  have b0 : 0 ≤ β N := by
    have h1 := coupling_low (hd N) (hw N)
    have h2 : 0 ≤ Real.log (d N : ℝ) := Real.log_nonneg d1
    linarith
  exact joint_plane_rate_one a b (P * d N) (β N) (σ N) (μ N) l0 b0 ha (hl N) w

end OnePage
#print axioms OnePage.decorrelatesAt_of
#print axioms OnePage.box_plane_rate
#print axioms OnePage.joint_plane_rate_one
#print axioms OnePage.joint_plane_rate
'''
new=new.replace("RWLINE",rwline)
open(out,"w").write(head+t1+t2+t3+new)
print("rw line:",rwline)
print(len((head+t1+t2+t3+new).split("\n")),"lines")
