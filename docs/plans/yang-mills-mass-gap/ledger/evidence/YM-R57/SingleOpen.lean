import IsotropicBox
import OpenWilson
import WilsonSeedBand

set_option autoImplicit false
noncomputable section
namespace YM.GraphWilson
open Function Set Filter MeasureTheory Lattice Wilson Slice TimeKernel Extraction Extraction.Banks YMFormal
open scoped Topology BigOperators Classical ComplexOrder Matrix.Norms.Frobenius
variable {G : Gauge} {n : Side}

theorem positive_average {X : Type*} [TopologicalSpace X] [CompactSpace X] [MeasurableSpace X]
    [OpensMeasurableSpace X] (μ : Measure X) [IsProbabilityMeasure μ] (f : X → ℝ)
    (c : Continuous f) (pos : ∀ x,0<f x) : 0<∫ x,f x ∂μ := by
  have h := c.integrable_of_hasCompactSupport (μ:=μ) (HasCompactSupport.of_compactSpace _)
  apply (integral_pos_iff_support_of_nonneg (fun x => (pos x).le) h).mpr
  rw [show Function.support f=Set.univ from Set.eq_univ_of_forall (fun x => (pos x).ne')]
  simp

theorem heat_real_positive (a : Axis) (β : ℝ) (X Y : Leaf G a n) :
    ∃ r : ℝ,0<r ∧ heat a β X Y=(r:ℂ) := by
  unfold heat
  rw [integral_complex_ofReal]
  have cc := (weight_cont (G:=G) (n:=n) a β).comp
    (show Continuous (fun u : Thread G a n => (X,Y,u)) from continuous_const.prodMk (continuous_const.prodMk continuous_id))
  exact ⟨_,positive_average (threads n G a) (fun u => weight a β X Y u) cc (weight_pos a β X Y),rfl⟩

theorem open_positive (a : Axis) (β : ℝ) (s : ℕ) : 0<openWilson (G:=G) (n:=n) a β s := by
  let ks : List (TimeKernel.K (Leaf G a n)) := (fun _ _ => 1)::List.replicate s (heat a β)
  have member (k : TimeKernel.K (Leaf G a n)) (h : k∈ks) :
      k=(fun _ _ => 1) ∨ k=heat a β := by
    rcases List.mem_cons.mp h with h|h
    · exact Or.inl h
    · exact Or.inr (List.mem_replicate.mp h).2
  have cc : Continuous (cycle ks.get) := by
    apply cont_cycle
    intro i
    rcases member _ (List.get_mem ..) with e|e
    · rw [e]; exact continuous_const
    · rw [e]; exact heat_cont a β
  have single (x : Fin ks.length → Leaf G a n) (i : Fin ks.length) :
      ∃ r : ℝ,0<r ∧ ks.get i (x i) (x (finRotate _ i))=(r:ℂ) := by
    rcases member _ (List.get_mem ..) with e|e
    · exact ⟨1,one_pos,by rw [e]; simp⟩
    · rw [e]; exact heat_real_positive ..
  have cyc (x : Fin ks.length → Leaf G a n) :
      0<(cycle ks.get x).re ∧ cycle ks.get x=((cycle ks.get x).re:ℂ) := by
    choose r pos eq using single x
    have e : cycle ks.get x=((∏ i,r i:ℝ):ℂ) := by
      simp only [cycle,eq,Complex.ofReal_prod]
    rw [e,Complex.ofReal_re]
    exact ⟨Finset.prod_pos (fun i _ => pos i),rfl⟩
  change 0<(∫ x,cycle ks.get x ∂Measure.pi (fun _ : Fin ks.length => trans n G a)).re
  have re : (fun x => cycle ks.get x)=fun x => ((cycle ks.get x).re:ℂ) := funext fun x => (cyc x).2
  rw [re,integral_complex_ofReal,Complex.ofReal_re]
  exact positive_average _ _ (Complex.continuous_re.comp cc) (fun x => (cyc x).1)

def doublePeriod (t : ℕ) (ht : 0<t) : Side := ⟨2*t,by omega⟩

theorem short_real (a : Axis) (β : ℝ) {t : ℕ} (ht : 0<t) :
    ∃ z : ℝ,0<z ∧ stripPartition (G:=G) (n:=doublePeriod t ht) a β t=(z:ℂ) := by
  let d := natDims (shortBox t a)
  have et : (d a).val=t := by change max 1 (if a=a then t else 2*t)=t; simp [max_eq_right (show 1≤t by omega)]
  have es : lengths d a=fun _ => doublePeriod t ht := by
    funext i; apply Subtype.ext
    simp [d,lengths,natDims,shortBox,i.property,doublePeriod,max_eq_right (show 1≤2*t by omega)]
  refine ⟨_,realBox_pos d G β,?_⟩
  rw [←box_real,box_axis d a,es,et,uniform_graph]

def openRatio (G : Gauge) (a : Axis) (β : ℝ) (s t : ℕ) (ht : 0<t) :=
  let n := doublePeriod t ht
  openWilson (G:=G) (n:=n) a β (s+t) /
    (openWilson (G:=G) (n:=n) a β s*(stripPartition (G:=G) (n:=n) a β t).re)

theorem single_open_seed (G : Gauge) (a : Axis) {β : ℝ} (bp : 0≤β) {t : ℕ} (ht : 0<t)
    (s : ℕ) (test : Real.exp (-(1/90:ℝ))≤openRatio G a β s t ht) :
    ∀ b,shortCost (logBox G β) t b≤1/45 := by
  let n := doublePeriod t ht
  obtain ⟨z,zp,eq⟩ := short_real (G:=G) a β ht
  have cap := original_open_certificate (G:=G) (n:=n) a β bp s t ht (open_positive ..)
    (by simpa only [n,eq,Complex.ofReal_re] using zp)
  change (openRatio G a β s t ht)^2≤(stripPartition (n:=n) (G:=G) a β (2*t)).re/(stripPartition (n:=n) (G:=G) a β t).re^2 at cap
  have full : stripPartition (n:=n) (G:=G) a β (2*t)=(partition G n β:ℂ) := strip_cube a β
  rw [full,show stripPartition (n:=n) (G:=G) a β t=(z:ℂ) from eq,Complex.ofReal_re] at cap
  have h1 := (pow_le_pow_left₀ (Real.exp_pos _).le test 2).trans cap
  have e : Real.exp (-(1/90:ℝ))^2=Real.exp (-(1/45:ℝ)) := by rw [←Real.exp_nat_mul]; norm_num
  rw [e,Real.exp_neg] at h1
  have budget : z^2/partition G n β ≤ Real.exp (1/45:ℝ) := by
    rw [div_le_iff₀ (partition_pos β)]
    have h := (le_div_iff₀ (sq_pos_of_pos zp)).mp h1
    rw [←div_eq_inv_mul,div_le_iff₀ (Real.exp_pos _)] at h
    linarith
  intro b
  rw [short_isotropic G β t b a,←Real.exp_le_exp]
  rw [short_ratio G β a ht (n:=n) rfl,show stripPartition (n:=n) (G:=G) a β t=(z:ℂ) from eq,
    ←Complex.ofReal_pow,←Complex.ofReal_div,Complex.ofReal_re]
  exact budget

#print axioms positive_average
#print axioms heat_real_positive
#print axioms open_positive
#print axioms short_real
#print axioms single_open_seed
end YM.GraphWilson
end
