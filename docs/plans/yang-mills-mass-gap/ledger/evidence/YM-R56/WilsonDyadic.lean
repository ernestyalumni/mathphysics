import WilsonRecursion

set_option autoImplicit false
noncomputable section
namespace YM.GraphWilson
open Lattice Slice YMFormal Extraction.Banks Real
open scoped Topology BigOperators Classical ComplexOrder

theorem short_ratio (G : Gauge) (β : ℝ) (a : Axis) {n : Side} {t : ℕ} (ht : 0<t) (side : 2*t=n.val) :
    Real.exp (shortCost (logBox G β) t a)=
      ((stripPartition (G:=G) (n:=n) a β t)^2/(Wilson.partition G n β:ℂ)).re := by
  have ht' : (natDims (shortBox t a) a).val=t := by
    change max 1 (if a=a then t else 2*t)=t
    simp [max_eq_right (show 1≤t by omega)]
  have hs : lengths (natDims (shortBox t a)) a=fun _ => n := by
    funext i; apply Subtype.ext
    change max 1 (if i.val=a then t else 2*t)=n.val
    rw [if_neg i.property,max_eq_right (by omega),side]
  have hc : natDims (fun _ : Axis => 2*t)=fun _ => n := by
    funext i; apply Subtype.ext; change max 1 (2*t)=n.val; omega
  have h1 : (realBox (natDims (shortBox t a)) G β:ℂ)=stripPartition (G:=G) (n:=n) a β t := by
    rw [←box_real,box_axis _ a,hs,ht',uniform_graph]
  have h2 : (realBox (natDims (fun _ : Axis => 2*t)) G β:ℂ)=(Wilson.partition G n β:ℂ) := by
    rw [←box_real,hc,original_cube a]
  rw [←h1,←h2,←Complex.ofReal_pow,←Complex.ofReal_div,Complex.ofReal_re,shortCost_eq]
  simp only [logBox,Real.exp_sub,two_mul (Real.log _),Real.exp_add,Real.exp_log (realBox_pos _ G β),pow_two]

def allowance (j : ℕ) : ℝ := (44/45:ℝ)^(2^j)/44

theorem dyadic_cost (G : Gauge) {β : ℝ} (bp : 0≤β) {n : ℕ} (hn : 0<n)
    (seed : ∀ a,shortCost (logBox G β) n a≤1/45) (j : ℕ) :
    allowance j≤1/45 ∧ ∀ a,shortCost (logBox G β) (2^j*n) a≤allowance j := by
  have zero : allowance 0=1/45 := by norm_num [allowance]
  have nn (j : ℕ) : 0≤allowance j := by unfold allowance; positivity
  have step (j : ℕ) : allowance (j+1)=44*(allowance j)^2 := by
    unfold allowance; rw [pow_succ 2 j,pow_mul]; ring
  induction j with
  | zero => simpa [zero] using And.intro (le_refl (1/45:ℝ)) seed
  | succ j ih =>
    rw [step,show 2^(j+1)*n=2*(2^j*n) by ring]
    constructor
    · nlinarith [mul_nonneg (nn j) (sub_nonneg.mpr ih.1)]
    · exact wilson_short_recurrence G bp (by positivity) ih.1 ih.2

theorem seed_original_ratio (G : Gauge) {β : ℝ} (bp : 0≤β) {b : ℕ} (hb : 0<b)
    (seed : ∀ a,shortCost (logBox G β) b a≤1/45) {n : Side} (j : ℕ)
    (period : 2*(2^j*b)=n.val) (a : Axis) :
    ((stripPartition (G:=G) (n:=n) a β (2^j*b))^2/(Wilson.partition G n β:ℂ)).re-1≤2*allowance j := by
  rw [←short_ratio G β a (by positivity) period]
  have h := dyadic_cost G bp hb seed j
  have nn : 0≤allowance j := by unfold allowance; positivity
  have upper := Real.exp_le_exp.mpr (h.2 a)
  linarith [exp_sub_one_le_ninth nn (h.1.trans (by norm_num : (1/45:ℝ)≤1/9))]

#print axioms short_ratio
#print axioms dyadic_cost
#print axioms seed_original_ratio
end YM.GraphWilson
end
