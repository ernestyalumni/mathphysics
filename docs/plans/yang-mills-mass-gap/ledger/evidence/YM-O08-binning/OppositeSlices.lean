import RectangularSlabs
import MeasuredBins

set_option autoImplicit false
set_option synthInstance.maxHeartbeats 150000
set_option maxHeartbeats 1500000
noncomputable section
namespace YM.BinningReview
open Function MeasureTheory Lattice Slice TimeKernel Extraction.Banks
open scoped BigOperators Topology Classical
variable {G : Gauge} {n : Side} (a : Axis)

def slab (β : ℝ) (k : ℕ) (p : Leaf G a n × Leaf G a n) : ℝ := (block a β k p.1 p.2).re

private def frameR (β : ℝ) (k : ℕ) (p : Leaf G a n × Leaf G a n) (v : LinksIn k G a n) : ℝ :=
  ∏ j : Fin (k+1),Slice.weight a β (packet v.1 p.1 p.2 j.castSucc) (packet v.1 p.1 p.2 j.succ) (v.2 j)

private lemma block_integral (β : ℝ) (k : ℕ) (p : Leaf G a n × Leaf G a n) :
    block a β k p.1 p.2 = ((∫ v,frameR a β k p v ∂middle n a G k : ℝ) : ℂ) := by
  rw [←integral_complex_ofReal]
  unfold block testB
  apply integral_congr_ae; filter_upwards with v
  simp only [evaluated,one_mul,frameR,Complex.ofReal_prod]
  rfl

theorem block_value (β : ℝ) (k : ℕ) (x y : Leaf G a n) :
    block a β k x y=(slab a β k (x,y) : ℂ) := by
  unfold slab
  rw [block_integral a β k (x,y)]
  rfl

theorem slab_nonneg (β : ℝ) (k : ℕ) (p : Leaf G a n × Leaf G a n) : 0 ≤ slab a β k p := by
  unfold slab
  rw [block_integral a β k p,Complex.ofReal_re]
  exact integral_nonneg (fun v => Finset.prod_nonneg fun j _ => (weight_pos a β ..).le)

theorem slab_cont (β : ℝ) (k : ℕ) : Continuous (slab (G:=G) (n:=n) a β k) :=
  Complex.continuous_re.comp (testB_cont β (m:=k) (fun _ => 1) continuous_const)

theorem slab_symm (β : ℝ) (k : ℕ) (x y : Leaf G a n) :
    slab a β k (y,x)=slab a β k (x,y) := by
  have h := congrFun (congrFun (starB (G:=G) (n:=n) (a:=a) β (m:=k) (fun _ => 1) continuous_const) x) y
  have one : starred (m:=k) (G:=G) (a:=a) (n:=n) (fun _ => 1) = fun _ => 1 := by
    funext z; simp [starred]
  rw [one] at h
  have h' : testB β (m:=k) (fun _ => 1) x y = star (testB β (m:=k) (fun _ => 1) y x) := by
    simpa [starred,op] using h
  exact (congrArg Complex.re h').symm

private lemma density_cont (β : ℝ) (b k : ℕ) :
    Continuous (fun p : Raw G a n b k => Real.exp (-β*stripEnergy a p.1 p.2)) := by
  simp_rw [strip_integrand]
  apply continuous_finsetProd
  intro i _
  let z := fun p : Raw G a n b k => (p.1 i,p.1 (finRotate _ i),p.2 i)
  have zc : Continuous z := ((continuous_apply i).comp continuous_fst).prodMk
    (((continuous_apply (finRotate _ i)).comp continuous_fst).prodMk ((continuous_apply i).comp continuous_snd))
  have t := (Slice.weight_cont (G:=G) (n:=n) a β).comp (f:=z) zc
  exact t

theorem unweighted_partition (β : ℝ) (b k : ℕ) :
    weighted (G:=G) (n:=n) a β k (fun _ : Fin b → Leaf G a n => 1) =
      stripPartition (G:=G) (n:=n) a β (b*(k+1)) := by
  let f := fun p : Raw G a n b k => ((Real.exp (-β*stripEnergy a p.1 p.2) : ℝ) : ℂ)
  have fc : Continuous f := Complex.continuous_ofReal.comp (density_cont (G:=G) (n:=n) a β b k)
  letI : IsFiniteMeasure (inputLaw G a n b k) := Measure.prod.instIsFiniteMeasure ..
  simpa only [weighted,one_mul,stripPartition] using integral_prod f
    (fc.integrable_of_hasCompactSupport (μ:=inputLaw G a n b k) (HasCompactSupport.of_compactSpace _))

theorem strip_pos (β : ℝ) (b k : ℕ) : 0 < (stripPartition (G:=G) (n:=n) a β (b*(k+1))).re := by
  rw [←unweighted_partition]
  simp only [weighted,one_mul,integral_complex_ofReal,Complex.ofReal_re]
  letI : IsProbabilityMeasure (inputLaw G a n b k) := Measure.prod.instIsProbabilityMeasure ..
  exact integral_exp_pos ((density_cont (G:=G) (n:=n) a β b k).integrable_of_hasCompactSupport
    (μ:=inputLaw G a n b k) (HasCompactSupport.of_compactSpace _))

theorem two_slab (β : ℝ) (k : ℕ) (H : Leaf G a n × Leaf G a n → ℝ) (hm : Measurable H)
    (hb : ∃ c : ℝ,∀ p,‖H p‖≤c) :
    (weighted a β k (fun x : Fin 2 → Leaf G a n => ((H (x 0,x 1) : ℝ) : ℂ))).re =
      ∫ p,H p*(slab a β k p)^2 ∂(trans n G a).prod (trans n G a) := by
  let e := MeasurableEquiv.piFinTwo (fun _ : Fin 2 => Leaf G a n)
  let q := fun p : Leaf G a n × Leaf G a n => H p*(slab a β k p)^2
  have mp := measurePreserving_piFinTwo (fun _ : Fin 2 => trans n G a)
  have hw := weighted_slabs (G:=G) (n:=n) a β k (b:=2) (fun x => ((H (e x):ℝ):ℂ))
    (Complex.continuous_ofReal.measurable.comp (hm.comp e.measurable))
    (by obtain ⟨c,hc⟩ := hb; exact ⟨c,fun x => by simpa using hc (e x)⟩)
  change (weighted a β k (fun x => ((H (e x):ℝ):ℂ))).re = _
  rw [hw]
  have point (x : Fin 2 → Leaf G a n) :
      ((H (e x):ℝ):ℂ) * ∏ i,block a β k (x i) (x (finRotate _ i)) = (q (e x) : ℂ) := by
    rw [Fin.prod_univ_two, show finRotate 2 0=1 by decide, show finRotate 2 1=0 by decide,
      block_value,block_value,slab_symm a β k (x 0) (x 1)]
    change _ = ((H (x 0,x 1)*slab a β k (x 0,x 1)^2:ℝ):ℂ)
    change ((H (x 0,x 1):ℝ):ℂ) * ((slab a β k (x 0,x 1):ℂ) * (slab a β k (x 0,x 1):ℂ)) = _
    push_cast; ring
  simp_rw [point,integral_complex_ofReal,Complex.ofReal_re]
  exact mp.integral_comp e.measurableEmbedding q


theorem two_partition (β : ℝ) (k : ℕ) :
    (stripPartition (G:=G) (n:=n) a β (2*(k+1))).re =
      ∫ p,(slab a β k p)^2 ∂(trans n G a).prod (trans n G a) := by
  have h := two_slab (G:=G) (n:=n) a β k (fun _ => 1) measurable_const
    (by exact ⟨1,fun _ => by simp⟩)
  simpa only [Complex.ofReal_one,unweighted_partition,one_mul] using h

/-- The original strip weight of a pair of marked Borel bins is precisely the square
mass in R65, including for bins whose boundary has positive Haar measure. -/
theorem two_bin_mass (β : ℝ) (k : ℕ) (S T : Set (Leaf G a n)) (hS : MeasurableSet S)
    (hT : MeasurableSet T) :
    (weighted a β k (fun x : Fin 2 → Leaf G a n =>
      (((S ×ˢ T).indicator (fun _ => (1 : ℝ)) (x 0,x 1) : ℝ) : ℂ))).re =
      CompactCenter.mass ((trans n G a).restrict S) ((trans n G a).restrict T) (slab a β k) := by
  let E := S ×ˢ T
  have he : MeasurableSet E := hS.prod hT
  have h := two_slab a β k (E.indicator (fun _ => (1 : ℝ))) (measurable_const.indicator he)
    (by refine ⟨1,fun p => ?_⟩; by_cases hp : p ∈ E <;> simp [Set.indicator,hp])
  rw [h]
  unfold CompactCenter.mass
  rw [Measure.prod_restrict]
  rw [← integral_indicator he]
  apply integral_congr_ae; filter_upwards with p
  by_cases hp : p ∈ E <;> simp [Set.indicator,hp]

#print axioms two_partition
#print axioms two_bin_mass

#print axioms block_value
#print axioms slab_nonneg
#print axioms slab_cont
#print axioms slab_symm
#print axioms strip_pos
#print axioms unweighted_partition
#print axioms two_slab
end YM.BinningReview
