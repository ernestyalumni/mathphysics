import WilsonBins
import AxisOriginal

set_option autoImplicit false
set_option synthInstance.maxHeartbeats 150000
set_option maxHeartbeats 500000
noncomputable section
namespace YM.BinningReview
open Function MeasureTheory Lattice Slice GraphWilson Extraction.Banks
open scoped Topology BigOperators Classical
variable {G : Gauge} {n : Side} {a : Axis} {b k : ℕ}

private abbrev Pieces (a : Axis) (t : ℕ) (e : Flat a → Side) (G : Gauge) :=
  (Fin t → Spatial e → G.El) × (Fin t → Vertex e → G.El)

private abbrev piecesLaw (a : Axis) (t : ℕ) (e : Flat a → Side) (G : Gauge) :=
  (Measure.pi fun _ : Fin t => linksLaw e G).prod
    (Measure.pi fun _ : Fin t => vertexLaw e G)

private def piecesEnergy {t : ℕ} {e : Flat a → Side} (p : Pieces a t e G) :=
  ∑ i,(spaceEnergy (p.1 i) + priceAcross (p.1 i) (p.1 (finRotate t i)) (p.2 i))

private def rectify {t : ℕ} {e : Flat a → Side}
    (et : t=b*(k+1)) (es : e=fun _ => n) (p : Pieces a t e G) : Raw G a n b k := by
  subst t; subst e; exact p

private lemma rectify_volume {t : ℕ} {e : Flat a → Side} (et : t=b*(k+1)) (es : e=fun _ => n) :
    MeasurePreserving (rectify (G:=G) et es) (piecesLaw a t e G) (inputLaw G a n b k) := by
  subst t; subst e
  exact MeasurePreserving.id _

private lemma rectify_energy {t : ℕ} {e : Flat a → Side} (et : t=b*(k+1)) (es : e=fun _ => n)
    (p : Pieces a t e G) :
    piecesEnergy p = stripEnergy a (rectify et es p).1 (rectify et es p).2 := by
  subst t; subst e
  simp only [piecesEnergy,stripEnergy,uniform_potential,rectify]
  rfl

/-- R55's original full-link cut in R37's rectangular strip coordinates.
The two equalities change indexing types while leaving the underlying links fixed. -/
def fullChart (d : Axis → Side) (et : (d a).val=b*(k+1)) (es : lengths d a=fun _ => n)
    (U : FullField d G) : Raw G a n b k :=
  rectify et es (cutting d a U)

theorem full_chart_volume (d : Axis → Side) (et : (d a).val=b*(k+1)) (es : lengths d a=fun _ => n) :
    MeasurePreserving (fullChart (G:=G) d et es) (fullLaw d G) (inputLaw G a n b k) :=
  (rectify_volume et es).comp (cut_volume d a G)

theorem full_chart_energy (d : Axis → Side) (et : (d a).val=b*(k+1)) (es : lengths d a=fun _ => n)
    (U : FullField d G) :
    spaceEnergy U = stripEnergy a (fullChart d et es U).1 (fullChart d et es U).2 :=
  (full_energy a U).trans (rectify_energy et es (cutting d a U))

/-- Change variables in the original Wilson action with any measurable complex marked-slice
observable. Boundedness is needed when subsequently applying the slab factorization. -/
theorem full_weighted (d : Axis → Side) (et : (d a).val=b*(k+1)) (es : lengths d a=fun _ => n)
    (β : ℝ) (H : (Fin b → Leaf G a n) → ℂ) (hm : Measurable H) :
    (∫ U : FullField d G,H (cut (fullChart d et es U)).1 *
      ((Real.exp (-β*spaceEnergy U):ℝ):ℂ) ∂fullLaw d G) = weighted a β k H := by
  let F := fun p : Raw G a n b k => H (cut p).1 * ((Real.exp (-β*stripEnergy a p.1 p.2):ℝ):ℂ)
  have fc : Measurable F := by
    apply Measurable.mul
    · apply hm.comp
      unfold cut
      fun_prop
    · exact Complex.continuous_ofReal.measurable.comp (density_cont (G:=G) (n:=n) a β b k).measurable
  have mp := full_chart_volume (G:=G) d et es
  have eq := integral_map (f:=F) mp.aemeasurable fc.aestronglyMeasurable
  rw [mp.map_eq] at eq
  calc
    _ = ∫ U,F (fullChart d et es U) ∂fullLaw d G := by
      apply integral_congr_ae; filter_upwards with U
      rw [full_chart_energy d et es U]
    _ = _ := eq.symm

theorem full_partition (d : Axis → Side) (et : (d a).val=b*(k+1)) (es : lengths d a=fun _ => n) (β : ℝ) :
    boxPart d G β = stripPartition (G:=G) (n:=n) a β (b*(k+1)) := by
  have h := full_weighted (G:=G) d et es β (fun _ => 1) measurable_const
  simpa only [boxPart,one_mul,unweighted_partition] using h

/-- The short period is twice the half-period and the transverse side twice the short period. -/
def r49Time (k : ℕ) : Side := ⟨2*(k+1),by omega⟩
def r49Space (k : ℕ) : Side := ⟨4*(k+1),by omega⟩
def r49Dims (a : Axis) (k : ℕ) : Axis → Side := Function.update (fun _ => r49Space k) a (r49Time k)

private theorem r49_time (a : Axis) (k : ℕ) : ((r49Dims a k) a).val=2*(k+1) := by
  simp [r49Dims,r49Time]

private theorem r49_space (a : Axis) (k : ℕ) : lengths (r49Dims a k) a =fun _ => r49Space k := by
  funext i; simp [lengths,r49Dims,i.property]

def r49Slices (a : Axis) (k : ℕ) (U : FullField (r49Dims a k) G) :
    Leaf G a (r49Space k) × Leaf G a (r49Space k) :=
  let p := fullChart (r49Dims a k) (r49_time a k) (r49_space a k) U
  ((cut p).1 0,(cut p).1 1)

theorem r49_marked_times (k : ℕ) :
    (atIndex (0 : Fin 2) (0 : Fin (k+1))).val=0 ∧
    (atIndex (1 : Fin 2) (0 : Fin (k+1))).val=k+1 := by
  change 0+(k+1)*0=0 ∧ 0+(k+1)*1=k+1
  simp

theorem r49_full_two_slab (a : Axis) (β : ℝ) (k : ℕ)
    (H : Leaf G a (r49Space k) × Leaf G a (r49Space k) → ℝ) (hm : Measurable H)
    (hb : ∃ c : ℝ,∀ p,‖H p‖≤c) :
    (∫ U : FullField (r49Dims a k) G, ((H (r49Slices a k U):ℝ):ℂ) *
      ((Real.exp (-β*spaceEnergy U):ℝ):ℂ) ∂fullLaw (r49Dims a k) G).re =
      ∫ p,H p * (slab a β k p)^2 ∂(trans (r49Space k) G a).prod (trans (r49Space k) G a) := by
  let e := MeasurableEquiv.piFinTwo (fun _ : Fin 2 => Leaf G a (r49Space k))
  have h := full_weighted (G:=G) (r49Dims a k) (r49_time a k) (r49_space a k) β
    (fun x => ((H (e x):ℝ):ℂ)) (Complex.continuous_ofReal.measurable.comp (hm.comp e.measurable))
  exact (congrArg Complex.re h).trans (two_slab a β k H hm hb)


theorem r49_full_bin_mass (a : Axis) (β : ℝ) (k : ℕ)
    (S T : Set (Leaf G a (r49Space k))) (ms : MeasurableSet S) (mt : MeasurableSet T) :
    (∫ U : FullField (r49Dims a k) G,
      (((S ×ˢ T).indicator (fun _ => (1:ℝ)) (r49Slices a k U):ℝ):ℂ) *
      ((Real.exp (-β*spaceEnergy U):ℝ):ℂ) ∂fullLaw (r49Dims a k) G).re =
      CompactCenter.mass ((trans (r49Space k) G a).restrict S)
        ((trans (r49Space k) G a).restrict T) (slab a β k) := by
  let e := MeasurableEquiv.piFinTwo (fun _ : Fin 2 => Leaf G a (r49Space k))
  let H := (S ×ˢ T).indicator (fun _ => (1:ℝ))
  have hm : Measurable H := measurable_const.indicator (ms.prod mt)
  have h := full_weighted (G:=G) (r49Dims a k) (r49_time a k) (r49_space a k) β
    (fun x => ((H (e x):ℝ):ℂ)) (Complex.continuous_ofReal.measurable.comp (hm.comp e.measurable))
  exact (congrArg Complex.re h).trans (two_bin_mass a β k S T ms mt)

#print axioms r49_marked_times
#print axioms r49_full_bin_mass

#print axioms full_chart_volume
#print axioms full_chart_energy
#print axioms full_partition
#print axioms full_weighted
#print axioms r49_full_two_slab
end YM.BinningReview
