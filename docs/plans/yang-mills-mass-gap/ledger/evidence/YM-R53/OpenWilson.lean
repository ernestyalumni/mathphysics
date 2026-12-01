import OpenMoments
import Rectangular

set_option autoImplicit false
set_option format.width 200
noncomputable section
namespace YM.Extraction.Banks
open Set Function Filter MeasureTheory Lattice Wilson Slice Slice.Time TimeKernel Analysis Matrix
open YM.Independent.FiniteTransfer
open scoped Topology BigOperators Classical ComplexOrder Matrix.Norms.Frobenius
variable {G : Gauge} {n : Side} (a : Axis)

/-- A constant closing edge cuts the periodic list, leaving s heat steps
and two independent Haar-integrated endpoints. -/
def openWilson (β : ℝ) (s : ℕ) : ℝ :=
  (closed (trans n G a) ((fun _ _ => 1) :: List.replicate s (heat a β))).re

def trialKernel (q : ℕ) := sample (trans n G a) (wilsonQuad G a n q) (fun _ _ => 1)
def openSample (β : ℝ) (q s : ℕ) :=
  openMoment (sample (trans n G a) (wilsonQuad G a n q) (heat a β)) (trialKernel (G:=G) (n:=n) a q) s

theorem open_sample_converges (β : ℝ) (s : ℕ) :
    Tendsto (fun q => openSample (G:=G) (n:=n) a β q s) atTop (𝓝 (openWilson (G:=G) (n:=n) a β s)) := by
  letI : @BorelSpace (Leaf G a n) (MetricSpace.toPseudoMetricSpace (α := Leaf G a n)).toUniformSpace.toTopologicalSpace (inferInstance : MeasurableSpace _) := instBorelSpaceLeaf _
  letI : @SecondCountableTopology (Leaf G a n) (MetricSpace.toPseudoMetricSpace (α := Leaf G a n)).toUniformSpace.toTopologicalSpace := instSecondCountableTopologyLeaf _
  letI : @CompactSpace (Leaf G a n) (MetricSpace.toPseudoMetricSpace (α := Leaf G a n)).toUniformSpace.toTopologicalSpace := (inferInstance : CompactSpace (Leaf G a n))
  let ks : List (K (Leaf G a n)) := (fun _ _ => 1) :: List.replicate s (heat a β)
  have h := learns (X:=Leaf G a n) (trans n G a) ks (by simp [ks]) (by
    intro j hj
    rcases List.mem_cons.mp hj with rfl|hj
    · exact continuous_const
    · exact (List.mem_replicate.mp hj).2 ▸ heat_cont ..)
  dsimp only [ks] at h
  simp only [List.map_cons,List.map_replicate,List.prod_cons,List.prod_replicate] at h
  exact Complex.continuous_re.continuousAt.tendsto.comp h

theorem open_wilson_bound (β : ℝ) (bp : 0≤β) (s t : ℕ) (ht : 0<t) :
    (openWilson (G:=G) (n:=n) a β (s+t))^2 ≤ (openWilson (G:=G) (n:=n) a β s)^2*
      (stripPartition (G:=G) (n:=n) a β (2*t)).re := by
  let K := fun q => sample (trans n G a) (wilsonQuad G a n q) (heat a β)
  let J := trialKernel (G:=G) (n:=n) a
  have lim := Complex.continuous_re.continuousAt.tendsto.comp
    (strip_matrix_limit (G:=G) (n:=n) a β (2*t) (by positivity))
  apply le_of_tendsto_of_tendsto ((open_sample_converges a β (s+t)).pow 2)
    (((open_sample_converges a β s).pow 2).mul lim)
  apply Eventually.of_forall
  intro q
  exact open_rayleigh (K q) (J q) (strip_sample_positive a β bp q)
    (TimeKernel.safe _ _ _ NNKernel.one) s t

theorem open_wilson_filter (β : ℝ) (bp : 0≤β) (s t k : ℕ) :
    openWilson (G:=G) (n:=n) a β (s+t)*openWilson (G:=G) (n:=n) a β (s+k) ≤
      openWilson (G:=G) (n:=n) a β (s+t+k)*openWilson (G:=G) (n:=n) a β s := by
  let lim := open_sample_converges (G:=G) (n:=n) a β
  apply le_of_tendsto_of_tendsto ((lim (s+t)).mul (lim (s+k))) ((lim (s+t+k)).mul (lim s))
  apply Eventually.of_forall
  intro q
  exact open_filter_monotone _ _ (strip_sample_positive a β bp q) (TimeKernel.safe _ _ _ NNKernel.one) s t k

/-- Positivity of the denominators is displayed explicitly. The test contains
only the cutoff Wilson open and closed path integrals, in one bare geometry. -/
theorem original_open_certificate (β : ℝ) (bp : 0≤β) (s t : ℕ) (ht : 0<t)
    (op : 0<openWilson (G:=G) (n:=n) a β s) (zp : 0<(stripPartition (G:=G) (n:=n) a β t).re) :
    (openWilson (G:=G) (n:=n) a β (s+t) / (openWilson (G:=G) (n:=n) a β s*(stripPartition (G:=G) (n:=n) a β t).re))^2 ≤
      (stripPartition (G:=G) (n:=n) a β (2*t)).re/(stripPartition (G:=G) (n:=n) a β t).re^2 := by
  have h := open_wilson_bound (G:=G) (n:=n) a β bp s t ht
  rw [div_pow,mul_pow]
  apply (div_le_div_iff₀ (mul_pos (sq_pos_of_pos op) (sq_pos_of_pos zp)) (sq_pos_of_pos zp)).mpr
  nlinarith [mul_le_mul_of_nonneg_right h (sq_nonneg (stripPartition (G:=G) (n:=n) a β t).re)]

#print axioms open_sample_converges
#print axioms open_wilson_bound
#print axioms open_wilson_filter
#print axioms original_open_certificate
end YM.Extraction.Banks
end
