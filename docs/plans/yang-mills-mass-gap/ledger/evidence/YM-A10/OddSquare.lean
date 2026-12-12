import WilsonAttachment

/-!
The positive second moment comes from a continuous two-point integral.
A nonzero diagonal value cannot disappear under the mesh limit.
-/
set_option autoImplicit false
set_option maxHeartbeats 500000
noncomputable section
namespace YM.GraphWilson.Seam

open Function Filter Set MeasureTheory YM.Lattice TimeKernel Analysis YMA08
open scoped Topology BigOperators Classical Matrix.Norms.Frobenius ComplexOrder

section Generic
variable {A : Type*}

def oddKernel (W : K A) (c : A → A) : K A := fun x y => (W x y - W (c x) y) / 2

theorem odd_cont [TopologicalSpace A] (W : K A) (c : A → A)
    (hw : Continuous (uncurry W)) (hc : Continuous c) :
    Continuous (uncurry (oddKernel W c)) := by
  have ht : Continuous fun p : A × A => W (c p.1) p.2 :=
    hw.comp ((hc.comp continuous_fst).prodMk continuous_snd)
  exact (hw.sub ht).div_const _

theorem odd_star (W : K A) (c : A → A) (h : NNKernel W)
    (hi : Involutive c) (hc : ∀ x y, W (c x) (c y) = W x y) (x y : A) :
    star (oddKernel W c y x) = oddKernel W c x y := by
  have e : W x (c y) = W (c x) y := by simpa only [hi x] using hc (c x) y
  simp only [oddKernel, star_div₀, star_sub, h.swaps, e, star_ofNat]

theorem square_trace_pos [TopologicalSpace A] [CompactSpace A] [MeasurableSpace A]
    [BorelSpace A] [SecondCountableTopology A] (μ : Measure A) [IsProbabilityMeasure μ]
    [μ.IsOpenPosMeasure] (W : K A) (hc : Continuous (uncurry W))
    (hs : ∀ x y, star (W y x) = W x y) (a : A) (ha : W a a ≠ 0) :
    0 < (closed μ [W,W]).re := by
  let ν := Measure.pi fun _ : Fin 2 => μ
  let f := fun p : Fin 2 → A => Complex.normSq (W (p 0) (p 1))
  have eq : closed μ [W,W] = ∫ p, (f p : ℂ) ∂ν := by
    unfold closed cycle
    apply integral_congr_ae
    filter_upwards with p
    change (∏ i : Fin 2, [W,W].get i (p i) (p (finRotate 2 i))) = _
    rw [Fin.prod_univ_two]
    change W (p 0) (p 1) * W (p 1) (p 0) = (f p : ℂ)
    rw [← hs (p 1) (p 0), Complex.star_def, Complex.mul_conj]
  have hp : Continuous (fun p : Fin 2 → A => (p 0, p 1)) := by fun_prop
  have hF : Continuous f := Complex.continuous_normSq.comp (hc.comp hp)
  rw [eq, integral_complex_ofReal, Complex.ofReal_re]
  refine integral_pos_of_integrable_nonneg_nonzero (x := fun _ => a)
    hF (hF.integrable_of_hasCompactSupport (HasCompactSupport.of_compactSpace _))
    (fun _ => Complex.normSq_nonneg _) ?_
  exact (Complex.normSq_pos.mpr ha).ne'

end Generic

variable {G : Gauge} {I : Type*} [Fintype I] [LinearOrder I] (a : Minus G) (k : I)
  (d : I → Side) (β : ℝ)

def difference := oddKernel (transfer d G β) (flip a k)

theorem difference_cont : Continuous (uncurry (difference a k d β)) :=
  odd_cont (transfer d G β) (flip a k) (transfer_cont β) (flip_cont a k)

theorem odd_sample (q : ℕ) :
    sample (linksLaw d G) (mesh a k d q) (difference a k d β) =
      (1 - neutralProjection (pairingMatrix (exchange a k d q))) * weights a k d β q := by
  rw [neutralProjection, sub_mul, one_mul, smul_mul_assoc, add_mul, one_mul]
  ext i j
  simp only [Matrix.sub_apply, Matrix.smul_apply, smul_eq_mul, Matrix.add_apply, paired_left]
  simp only [weights, sample, Matrix.of_apply, piece, tag_exchange, mass_exchange,
    difference, oddKernel]
  ring

theorem odd_sample_trace (q : ℕ) :
    (((sample (linksLaw d G) (mesh a k d q) (difference a k d β))^2).trace).re =
      ((((weights a k d β q)^2).trace).re -
        (∑ i, ((weights a k d β q)^2) (exchange a k d q i) i).re) / 2 := by
  have h := paired_seam _ (exchange_inv a k d q) _ (weights_exchange a k d β q)
  have p := projection_of_seam h.1 h.2.1 h.2.2
  rw [odd_sample, (sector_traces p (show 0 < 2 by decide)).2, recovered_seam, paired_trace]

theorem odd_integral :
    (closed (linksLaw d G) [difference a k d β, difference a k d β]).re =
      ((graphPart (G := G) d β 2).re - (vortex (G := G) k d β 2).re) / 2 := by
  let O := difference a k d β
  have ht := common_limit a k d (List.replicate 2 O) (by simp)
    (fun _ hi => (List.mem_replicate.mp hi).2 ▸ difference_cont a k d β)
  simp only [List.map_replicate, List.prod_replicate] at ht
  have left := (Complex.continuous_re.tendsto _).comp ht
  have right := (((Complex.continuous_re.tendsto _).comp
    (ordinary_limit a k d β 2 (by decide))).sub
    ((Complex.continuous_re.tendsto _).comp (paired_limit a k d β 2 (by decide)))).div_const 2
  exact tendsto_nhds_unique left (right.congr fun q => (odd_sample_trace a k d β q).symm)

theorem second_of_diagonal {β : ℝ} (hb : 0 ≤ β)
    (hd : (transfer d G β (flip a k 1) 1).re < (transfer d G β 1 1).re) :
    (vortex (G := G) k d β 2).re < (graphPart (G := G) d β 2).re := by
  have h0 : difference a k d β 1 1 ≠ 0 := by
    unfold difference oddKernel
    exact div_ne_zero (sub_ne_zero.mpr (fun h => hd.ne (congrArg Complex.re h.symm))) two_ne_zero
  let : Measure.IsHaarMeasure (linksLaw d G) := by constructor
  have h := square_trace_pos (linksLaw d G) (difference a k d β) (difference_cont a k d β)
    (odd_star (transfer d G β) (flip a k) (torus_positive d hb) (flip_involutive a k)
      (flip_transfer a k β)) 1 h0
  rw [odd_integral] at h
  linarith

#print axioms square_trace_pos
#print axioms odd_sample
#print axioms odd_integral
#print axioms second_of_diagonal
end YM.GraphWilson.Seam
end
