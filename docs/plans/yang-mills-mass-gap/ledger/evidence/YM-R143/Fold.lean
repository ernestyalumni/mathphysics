import GraphTrace

/-!
Split an open chain at one central slice or at a central edge.
The kernel on the middle edge already includes the Haar projection.
For each added pair of exterior links integrate the two new slice
variables independently. The resulting kernel is positive semidefinite.
-/
set_option autoImplicit false
set_option maxHeartbeats 1000000
noncomputable section
namespace YMR143

open Filter Matrix MeasureTheory
open scoped Classical BigOperators Topology Matrix.Norms.Frobenius ComplexConjugate

open YM.Analysis
open scoped ComplexOrder
namespace Fold

variable {S : Type*} [MetricSpace S] [CompactSpace S] [MeasurableSpace S]
  [BorelSpace S] [SecondCountableTopology S] (μ : Measure S) [IsFiniteMeasure μ]

theorem marginal {E : Type*} [TopologicalSpace E] [FirstCountableTopology E] [LocallyCompactSpace E]
    (g : E → S → ℂ) (hg : Continuous g.uncurry) :
    Continuous (fun x => ∫ u, g x u ∂μ) := by
  have h := continuous_parametric_integral_of_continuous (μ := μ) hg isCompact_univ
  simpa only [Measure.restrict_univ] using h

omit [SecondCountableTopology S] in
theorem integrated {A : Type*} (K : S → A → A → ℂ)
    (hp : ∀ u, NNKernel (K u)) (hc : ∀ x y, Continuous (fun u => K u x y)) :
    NNKernel (fun x y => ∫ u, K u x y ∂μ) := by
  apply NNKernel.criterion
  · intro x y
    rw [Complex.star_def,← integral_conj]
    exact integral_congr_ae (Eventually.of_forall fun u => (hp u).swaps x y)
  intro n f c
  let g := fun i j u => star (c i) * K u (f i) (f j) * c j
  have hi (i j) : Integrable (g i j) μ :=
    ((continuous_const.mul (hc _ _)).mul continuous_const).integrable_of_hasCompactSupport
      (HasCompactSupport.of_compactSpace _)
  have sum (i) : Integrable (fun u => ∑ j, g i j u) μ :=
    integrable_finsetSum _ fun j _ => hi i j
  have p : 0 ≤ ∫ u, ∑ i, ∑ j, g i j u ∂μ := integral_nonneg fun u => (hp u).positivity f c
  rw [integral_finsetSum _ fun i _ => sum i] at p
  have eq (i) : (∫ u, ∑ j, g i j u ∂μ) = ∑ j, ∫ u, g i j u ∂μ :=
    integral_finsetSum _ fun j _ => hi i j
  simp_rw [eq,g,integral_mul_const,integral_const_mul] at p
  exact p

variable {T K : S → S → ℂ}

def middle (T : S → S → ℂ) (x y : S) := ∫ z, star (T x z) * T y z ∂μ

def insert (T K : S → S → ℂ) (x y : S) :=
  ∫ u, ∫ v, star (T x u) * T y v * K u v ∂μ ∂μ

omit [SecondCountableTopology S] in
theorem middle_nn (ct : Continuous T.uncurry) : NNKernel (middle μ T) := by
  apply integrated μ (fun u x y => star (T x u) * T y u)
  · exact fun u => NNKernel.gram (fun x => T x u)
  intro x y
  exact (ct.comp (continuous_const.prodMk continuous_id)).star.mul
    (ct.comp (continuous_const.prodMk continuous_id))

theorem insert_nn (ct : Continuous T.uncurry) (ck : Continuous K.uncurry)
    (hk : NNKernel K) : NNKernel (insert μ T K) := by
  have h := (NNKernel.gram (fun p : S × S => T p.1 p.2)).times (hk.titled Prod.snd)
  apply NNKernel.accumulate μ (g := fun x u => (x,u)) h
  intro x y
  exact ((ct.comp (continuous_const.prodMk continuous_fst)).star.mul
    (ct.comp (continuous_const.prodMk continuous_snd))).mul ck

theorem middle_cont (ct : Continuous T.uncurry) :
    Continuous (middle μ T).uncurry := by
  apply marginal μ (fun p : S × S => fun z => star (T p.1 z) * T p.2 z)
  exact (ct.comp ((continuous_fst.fst).prodMk continuous_snd)).star.mul
    (ct.comp ((continuous_fst.snd).prodMk continuous_snd))

theorem insert_cont (ct : Continuous T.uncurry) (ck : Continuous K.uncurry) :
    Continuous (insert μ T K).uncurry := by
  apply marginal μ (fun p : S × S => fun u =>
    ∫ v, star (T p.1 u) * T p.2 v * K u v ∂μ)
  apply marginal μ (fun q : (S × S) × S => fun v =>
    star (T q.1.1 q.2) * T q.1.2 v * K q.2 v)
  exact ((ct.comp ((continuous_fst.fst.fst).prodMk continuous_fst.snd)).star.mul
    (ct.comp ((continuous_fst.fst.snd).prodMk continuous_snd))).mul
      (ck.comp (continuous_fst.snd.prodMk continuous_snd))

/-- The index counts the number of interior slices. -/
def chain (T : S → S → ℂ) : ℕ → S → S → ℂ
  | 0 => T
  | 1 => middle μ T
  | n+2 => insert μ T (chain T n)

theorem chain_cont (ct : Continuous T.uncurry) : ∀ n, Continuous (chain μ T n).uncurry
  | 0 => ct
  | 1 => middle_cont μ ct
  | n+2 => insert_cont μ ct (chain_cont ct n)

theorem chain_nn (ct : Continuous T.uncurry) (ht : NNKernel T) :
    ∀ n, NNKernel (chain μ T n)
  | 0 => ht
  | 1 => middle_nn μ ct
  | n+2 => insert_nn μ ct (chain_cont μ ct n) (chain_nn ct ht n)

omit [MetricSpace S] [CompactSpace S] [MeasurableSpace S] [BorelSpace S]
  [SecondCountableTopology S] in
theorem real_minor (h : NNKernel K) (x y : S) :
    (K x y).re^2 ≤ (K x x).re * (K y y).re := by
  have d := (h 2 ![x,y]).det_nonneg
  rw [Matrix.det_fin_two] at d
  simp only [Matrix.of_apply,Matrix.cons_val_zero,Matrix.cons_val_one] at d
  have xh := (h 1 ![x]).diag_nonneg (i := 0)
  have yh := (h 1 ![y]).diag_nonneg (i := 0)
  have xr : (K x x).im = 0 := (Complex.nonneg_iff.mp xh).2.symm
  have yr : (K y y).im = 0 := (Complex.nonneg_iff.mp yh).2.symm
  have r := (Complex.nonneg_iff.mp d).1
  rw [← h.swaps y x,Complex.star_def,Complex.sub_re,Complex.mul_re,Complex.mul_re,
    Complex.conj_re,Complex.conj_im,xr,yr] at r
  nlinarith [sq_nonneg (K x y).im]

#print axioms integrated
#print axioms middle_nn
#print axioms insert_nn
#print axioms chain_cont
#print axioms chain_nn
#print axioms real_minor
end Fold
end YMR143
end
