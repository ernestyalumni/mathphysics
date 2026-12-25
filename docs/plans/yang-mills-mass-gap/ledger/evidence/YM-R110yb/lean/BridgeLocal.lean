import YM.Push.GRID_APPROXIMATION.Many
import SectorFlow
/-!
# YM-R110yb, part 2: conditional expectations of functions of a coarser level

`backTo` of the source takes a function of the field of level `k` to its conditional expectation, a function of the field of a finer
level `m`.  The lemmas of the source are for windows around single sites; here the function may read any set `X` of sites.

* `region A p q X`: the sites of level `m` that the conditional expectation reads;  `interior_backTo`;
* `backTo_prod`: the conditional expectation of a product is the product, if the regions are disjoint at every level;
* `bk`: the same for real functions;  `bk_mem`, `bk_one_sub`, `bk_prod`, `bk_pull`;
* `flow_bk`: the integral of a function of level `m` against the flow of a density is the integral of its conditional expectation against
  the finest density;  **`sector_bk`**: so the integral over a sector of the finest field is, up to a small error, the integral over the
  same sector of the field of level `m`.
-/
set_option autoImplicit false
set_option maxHeartbeats 400000
noncomputable section
namespace YM.Bridge
open Lattice Wilson RG Cells MeasureTheory Set Filter Function Push.GridApprox Sectors
open scoped BigOperators Topology

variable {G : Gauge}

/-! ### The region -/

section Region
variable {c f : Side} (S : StepData c f)

/-- The sites that the kernel of one step reads for the sites in `X`. -/
def pre (X : Set (Site c)) : Set (Site f) := {y | ∃ x ∈ X, y ∈ window (S.ratio.embed x) (reach S.patch)}

/-- One step, for a finite product of functions of disjoint sets. -/
theorem back_prod (h : S.patch.Branches S.kernel G) (β : ℝ) {ι : Type*} (s : Finset ι) (Y : ι → Set (Site c)) (F : ι → Config G c → ℂ)
    (hF : ∀ i ∈ s, Interior (Y i) (F i)) (hd : ∀ i ∈ s, ∀ j ∈ s, i ≠ j → Disjoint (Y i) (Y j)) :
    back S β (fun V => ∏ i ∈ s, F i V) = fun U => ∏ i ∈ s, back S β (F i) U := by
  classical
  induction s using Finset.induction_on with
  | empty => simp only [Finset.prod_empty]; exact back_const (S.isKernel h β) 1
  | insert i s hi ih =>
    have h1 := hF i (Finset.mem_insert_self ..)
    have h2 : ∀ j ∈ s, Interior (Y j) (F j) := fun j hj => hF j (Finset.mem_insert_of_mem hj)
    have h3 : Interior (⋃ j ∈ s, Y j) fun V => ∏ j ∈ s, F j V :=
      Interior.combines F s fun j hj => (h2 j hj).enlarges (subset_biUnion_of_mem (u := Y) hj)
    have h4 : Disjoint (Y i) (⋃ j ∈ s, Y j) := by
      rw [disjoint_iUnion₂_right]
      intro j hj
      exact hd i (Finset.mem_insert_self ..) j (Finset.mem_insert_of_mem hj) fun e => hi (e ▸ hj)
    have h5 := back_factors h (cylinder_env h1) (cylinder_env h3) h1.localSites h3.localSites h4 β
    simp_rw [Finset.prod_insert hi]
    change back S β (F i * fun V => ∏ j ∈ s, F j V) = fun U => _
    rw [h5, ih h2 fun a ha b hb => hd a (Finset.mem_insert_of_mem ha) b (Finset.mem_insert_of_mem hb)]
    rfl
end Region

variable (A : History G) (N p : ℕ) {k m : ℕ}

/-- The sites of level `m` that the conditional expectation reads, for a function that reads the sites `X` of level `k`. -/
def region (q : k ≤ m) (X : Set (Site (A.S.side k p))) : Set (Site (A.S.side m p)) :=
  Nat.leRecOn (C := fun i => Set (Site (A.S.side i p))) q (fun {i} => pre (A.levels.clock.op i p)) X

theorem region_self (X : Set (Site (A.S.side k p))) : region A p (le_refl k) X = X := Nat.leRecOn_self _

theorem region_next (q : k ≤ m) (X : Set (Site (A.S.side k p))) :
    region A p (Nat.le_succ_of_le q) X = pre (A.levels.clock.op m p) (region A p q X) := by
  unfold region; rw [Nat.leRecOn_succ q]

/-- The conditional expectation is again invariant, measurable, bounded, and reads the region only. -/
theorem interior_backTo (q : k ≤ m) {X : Set (Site (A.S.side k p))} {F : Config G (A.S.side k p) → ℂ} (h : Interior X F) :
    Interior (region A p q X) (backTo A N p q F) := by
  induction m, q using Nat.le_induction with
  | base => rw [region_self, backTo_self]; exact h
  | succ m q ih =>
    have hf := cylinder_env ih
    have hk := A.levels.transition_mass m p (A.β N p (m+1))
    have hb := back_env hk hf
    rw [backTo_next A N p q, region_next A p q]
    refine ⟨fun t U => ?_, hb.meas, back_local (A.levels.blocks m p).branches hf ih.localSites _ _ fun x hx y hy => ⟨x, hx, hy⟩, hb.cost⟩
    have move := back_natural hk hf (gauge t) (gauge (t ∘ (A.levels.clock.op m p).ratio.embed)) (prior_gauge _)
      fun a b => (A.levels.blocks m p).gauge _ a b t
    rw [show backTo A N p q F ∘ gauge (t ∘ (A.levels.clock.op m p).ratio.embed) = backTo A N p q F from funext (ih.gauge _)] at move
    exact (congr_fun move U).symm

/-- **The conditional expectation of a product** of functions whose regions are disjoint at every level. -/
theorem backTo_prod (q : k ≤ m) {ι : Type*} (s : Finset ι) (X : ι → Set (Site (A.S.side k p)))
    (F : ι → Config G (A.S.side k p) → ℂ) (hF : ∀ i ∈ s, Interior (X i) (F i))
    (hd : ∀ j (h1 : k ≤ j), j < m → ∀ i ∈ s, ∀ i' ∈ s, i ≠ i' → Disjoint (region A p h1 (X i)) (region A p h1 (X i'))) :
    backTo A N p q (fun V => ∏ i ∈ s, F i V) = fun U => ∏ i ∈ s, backTo A N p q (F i) U := by
  induction m, q using Nat.le_induction with
  | base => simp only [backTo_self]
  | succ m q ih =>
    simp only [backTo_next A N p q]
    rw [ih fun j h1 h2 => hd j h1 (h2.trans (Nat.lt_succ_self m))]
    exact back_prod _ (A.levels.blocks m p).branches _ s (fun i => region A p q (X i)) _ (fun i hi => interior_backTo A N p q (hF i hi))
      (hd m q (Nat.lt_succ_self m))

/-! ### Real functions -/

/-- A real function as a complex one. -/
abbrev cx {n : Side} (φ : Config G n → ℝ) : Config G n → ℂ := fun V => (φ V : ℂ)

theorem cx_env {n : Side} {φ : Config G n → ℝ} (h : Envelope φ) : Envelope (cx φ) := by
  obtain ⟨C, hC⟩ := h.cost
  exact ⟨Complex.measurable_ofReal.comp h.meas, C, fun v => by rw [Complex.norm_real]; exact hC v⟩

theorem env_mem {n : Side} {φ : Config G n → ℝ} (hm : Measurable φ) (h0 : ∀ V, 0 ≤ φ V) (h1 : ∀ V, φ V ≤ 1) : Envelope φ :=
  ⟨hm, 1, fun V => by rw [Real.norm_eq_abs, abs_of_nonneg (h0 V)]; exact h1 V⟩

/-- The conditional expectation of a real function. -/
def bk (q : k ≤ m) (φ : Config G (A.S.side k p) → ℝ) : Config G (A.S.side m p) → ℝ := fun U => (backTo A N p q (cx φ) U).re

theorem bk_cx (q : k ≤ m) {φ : Config G (A.S.side k p) → ℝ} (h : Envelope φ) : backTo A N p q (cx φ) = cx (bk A N p q φ) := by
  have h1 := backTo_star A N p q (cx_env h)
  have h2 : (fun V => star (cx φ V)) = cx φ := funext fun V => Complex.conj_ofReal _
  rw [h2] at h1
  funext U
  exact (Complex.conj_eq_iff_re.1 (congrFun h1 U).symm).symm

theorem bk_meas (q : k ≤ m) {φ : Config G (A.S.side k p) → ℝ} (h : Envelope φ) : Measurable (bk A N p q φ) :=
  Complex.measurable_re.comp (backTo_env A N p q (cx_env h)).meas

theorem bk_le (q : k ≤ m) {φ : Config G (A.S.side k p) → ℝ} (hm : Measurable φ) {C : ℝ} (h : ∀ V, |φ V| ≤ C) (U) :
    |bk A N p q φ U| ≤ C :=
  (Complex.abs_re_le_norm _).trans (backTo_bound A N p q (Complex.measurable_ofReal.comp hm) C
    (fun V => (le_of_eq (Complex.norm_real (φ V))).trans (h V)) U)

theorem bk_env (q : k ≤ m) {φ : Config G (A.S.side k p) → ℝ} (h : Envelope φ) : Envelope (bk A N p q φ) := by
  obtain ⟨C, hC⟩ := h.cost
  exact ⟨bk_meas A N p q h, C, bk_le A N p q h.meas hC⟩

theorem bk_one_sub (q : k ≤ m) {φ : Config G (A.S.side k p) → ℝ} (h : Envelope φ) (U) :
    bk A N p q (fun V => 1 - φ V) U = 1 - bk A N p q φ U := by
  have h' : Envelope fun V => 1 - φ V := by
    have := (Envelope.const (V := Config G (A.S.side k p)) 1).add h.neg
    simpa only [sub_eq_add_neg] using this
  have h1 := backTo_add A N p q (cx_env h) (cx_env h')
  have h2 : cx φ + cx (fun V => 1 - φ V) = fun _ => (1:ℂ) := by
    funext V
    change ((φ V : ℝ) : ℂ) + ((1 - φ V : ℝ) : ℂ) = 1
    push_cast; ring
  rw [h2, backTo_const] at h1
  have h3 := congrArg Complex.re (congrFun h1 U)
  change (1:ℂ).re = (backTo A N p q (cx φ) U + backTo A N p q (cx fun V => 1 - φ V) U).re at h3
  rw [Complex.add_re, Complex.one_re] at h3
  change (backTo A N p q (cx fun V => 1 - φ V) U).re = 1 - (backTo A N p q (cx φ) U).re
  linarith

/-- If `0 ≤ φ ≤ 1`, the conditional expectation lies in the same interval. -/
theorem bk_mem (q : k ≤ m) {φ : Config G (A.S.side k p) → ℝ} (hm : Measurable φ) (h0 : ∀ V, 0 ≤ φ V) (h1 : ∀ V, φ V ≤ 1) (U) :
    0 ≤ bk A N p q φ U ∧ bk A N p q φ U ≤ 1 := by
  have a1 := bk_le A N p q hm (C := 1) (fun V => by rw [abs_of_nonneg (h0 V)]; exact h1 V) U
  have a2 := bk_le A N p q (φ := fun V => 1 - φ V) (measurable_const.sub hm) (C := 1)
    (fun V => by rw [abs_of_nonneg (by linarith [h1 V])]; linarith [h0 V]) U
  rw [bk_one_sub A N p q (env_mem hm h0 h1)] at a2
  rw [abs_le] at a1 a2
  constructor <;> linarith [a1.1, a1.2, a2.1, a2.2]

theorem bk_interior (q : k ≤ m) {X : Set (Site (A.S.side k p))} {φ : Config G (A.S.side k p) → ℝ} (h : Envelope φ)
    (hX : Interior X (cx φ)) : Interior (region A p q X) (cx (bk A N p q φ)) := by
  rw [← bk_cx A N p q h]; exact interior_backTo A N p q hX

theorem bk_prod (q : k ≤ m) {ι : Type*} (s : Finset ι) (X : ι → Set (Site (A.S.side k p))) (φ : ι → Config G (A.S.side k p) → ℝ)
    (hφ : ∀ i, Envelope (φ i)) (hF : ∀ i ∈ s, Interior (X i) (cx (φ i)))
    (hd : ∀ j (h1 : k ≤ j), j < m → ∀ i ∈ s, ∀ i' ∈ s, i ≠ i' → Disjoint (region A p h1 (X i)) (region A p h1 (X i'))) (U) :
    bk A N p q (fun V => ∏ i ∈ s, φ i V) U = ∏ i ∈ s, bk A N p q (φ i) U := by
  have h1 := congrFun (backTo_prod A N p q s X (fun i => cx (φ i)) hF hd) U
  have h2 : (fun V => ∏ i ∈ s, cx (φ i) V) = cx fun V => ∏ i ∈ s, φ i V := funext fun V => by
    change ∏ i ∈ s, ((φ i V : ℝ) : ℂ) = ((∏ i ∈ s, φ i V : ℝ) : ℂ)
    push_cast; rfl
  rw [h2] at h1
  have h3 : ∏ i ∈ s, backTo A N p q (cx (φ i)) U = ((∏ i ∈ s, bk A N p q (φ i) U : ℝ) : ℂ) := by
    rw [Complex.ofReal_prod]
    exact Finset.prod_congr rfl fun i _ => congrFun (bk_cx A N p q (hφ i)) U
  change (backTo A N p q (cx fun V => ∏ i ∈ s, φ i V) U).re = _
  rw [h1, h3, Complex.ofReal_re]

theorem anchor_zero (q : k ≤ m) : anchor A.S p q 0 = 0 := map_zero (A.S.toDepth q p).root

/-- Reflections and permutations of the axes about the site 0. -/
theorem bk_pull (q : k ≤ m) (s : Signed) {φ : Config G (A.S.side k p) → ℝ} (h : Envelope φ) (U) :
    bk A N p q (fun V => φ (pull s 0 V)) U = bk A N p q φ (pull s 0 U) := by
  have h1 := congrFun (backTo_orient A N p (le_refl k) q 0 s (cx_env h)) U
  rw [anchor_zero, anchor_zero] at h1
  exact congrArg Complex.re h1

/-! ### Integrals against a density -/

section Flow
variable {Γ : Type*} [Group Γ] {π : G.El →* Γ} {A} {N p} {H : Set (Axis → Γ)} {F : ∀ j, Config G (A.S.side j p) → ℝ}

theorem flow_bk (h : Flow π A N p H F) (hA : A.Selected) (hπ : ∀ u, π u ≠ 1 → G.price u = 1) {φ : Config G (A.S.side k p) → ℝ}
    (hφ : Envelope φ) (q : k ≤ m) (hm : m ≤ N) :
    (∫ V, φ V * F k V ∂prior G (A.S.side k p)) = ∫ U, bk A N p q φ U * F m U ∂prior G (A.S.side m p) := by
  induction m, q using Nat.le_induction with
  | base =>
    have e : bk A N p (le_refl k) φ = φ := funext fun U => by
      change (backTo A N p (le_refl k) (cx φ) U).re = φ U
      rw [backTo_self]; exact Complex.ofReal_re _
    rw [e]
  | succ m q ih =>
    rw [ih (by omega)]
    have hk := A.levels.transition_mass m p (A.β N p (m+1))
    have i1 := h.integrable hA hπ hm
    have d := back_dual hk (cx_env (bk_env A N p q hφ)) (fun U => ((F (m+1) U : ℝ) : ℂ)) i1.ofReal
    have e1 : ∀ V, (A.levels.clock.op m p).push (A.β N p (m+1)) (fun U => ((F (m+1) U : ℝ) : ℂ)) V = ((F m V : ℝ) : ℂ) := by
      intro V
      rw [h.step m (by omega)]
      unfold StepData.push
      have c1 : ∀ U, (A.levels.clock.op m p).density (A.β N p (m+1)) U V • ((F (m+1) U : ℝ) : ℂ) =
          (((A.levels.clock.op m p).density (A.β N p (m+1)) U V • F (m+1) U : ℝ) : ℂ) := fun U => by
        rw [Complex.real_smul, smul_eq_mul, Complex.ofReal_mul]
      exact (integral_congr_ae (Eventually.of_forall c1)).trans (integral_ofReal (𝕜 := ℂ)
        (f := fun U => (A.levels.clock.op m p).density (A.β N p (m+1)) U V • F (m+1) U))
    have e2 : ∀ U, back (A.levels.clock.op m p) (A.β N p (m+1)) (cx (bk A N p q φ)) U = ((bk A N p (Nat.le_succ_of_le q) φ U : ℝ) : ℂ) := by
      intro U
      rw [← bk_cx A N p q hφ, ← backTo_next A N p q]
      exact congrFun (bk_cx A N p (Nat.le_succ_of_le q) hφ) U
    simp only [e1, e2, ← Complex.ofReal_mul] at d
    have d1 : ((∫ V, F m V * bk A N p q φ V ∂prior G (A.S.side m p) : ℝ) : ℂ) =
        ((∫ U, F (m+1) U * bk A N p (Nat.le_succ_of_le q) φ U ∂prior G (A.S.side (m+1) p) : ℝ) : ℂ) :=
      (integral_ofReal (𝕜 := ℂ)).symm.trans (d.trans (integral_ofReal (𝕜 := ℂ)))
    have d2 := Complex.ofReal_injective d1
    simp only [mul_comm (F m _), mul_comm (F (m+1) _)] at d2
    exact d2

/-- **Integrals over a sector.**  For a function `φ` of the field of level `m` with `|φ| ≤ M`, the integral of its conditional
expectation over the sector `H` of the finest field and the integral of `φ` over the same sector of the field of level `m` differ by at
most `14 P^4 exp (-(1-η) bar) M` times the partition function. -/
theorem sector_bk (hπ : ∀ u, π u ≠ 1 → G.price u = 1) (hs : 9 ≤ G.slopeConstant - 1/16) {η : ℝ} (hη : 0 < η) (hη' : η ≤ 1/2) :
    ∃ B : ℝ, ∀ A : History G, A.Selected → A.levels.clock.kernel.penalty = 3 → A.levels.clock.kernel.frame_cut ≤ 1/5 →
      A.levels.clock.kernel.predictor_cut ≤ 1 → B ≤ A.levels.clock.bar →
      ∀ (N p m : ℕ) (H : Set (Axis → Γ)) (hm : m ≤ N) (φ : Config G (A.S.side m p) → ℝ) (M : ℝ), Measurable φ → (∀ U, |φ U| ≤ M) →
        |(∫ U in Good π (A.S.side N p) H, bk A N p hm φ U * bare (A.β N p N) U ∂prior G (A.S.side N p)) -
          ∫ V in Good π (A.S.side m p) H, φ V * (A.rep N p m).eval V ∂prior G (A.S.side m p)| ≤
          14 * ((A.S.period p).val : ℝ)^4 * Real.exp (-((1 - η) * A.levels.clock.bar)) * M *
            partition G (A.S.side N p) (A.β N p N) := by
  obtain ⟨B, hB⟩ := flow_test (π := π) hπ hs hη hη'
  refine ⟨B, fun A hA h1 h2 h3 hb N p m H hm φ M hφ hM => ?_⟩
  obtain ⟨F, hF⟩ := exists_flow (π := π) (A := A) N p H
  have hZ : 0 < partition G (A.S.side N p) (A.β N p N) := partition_pos _
  have t := hB A hA h1 h2 h3 hb N p m H F hm hF φ M hφ hM
  rw [flow_bk hF hA hπ ⟨hφ, M, hM⟩ hm le_rfl, ← sub_div, abs_div, abs_of_pos hZ, div_le_iff₀ hZ] at t
  have e : (∫ U, bk A N p hm φ U * F N U ∂prior G (A.S.side N p)) =
      ∫ U in Good π (A.S.side N p) H, bk A N p hm φ U * bare (A.β N p N) U ∂prior G (A.S.side N p) := by
    rw [← integral_indicator (good_meas hπ _ _), hF.top, (hA.starts N p).2]
    refine integral_congr_ae (Eventually.of_forall fun U => ?_)
    by_cases h : U ∈ Good π (A.S.side N p) H
    · simp only [indicator_of_mem h]
    · simp only [indicator_of_notMem h, mul_zero]
  rw [e] at t
  exact t
end Flow
end YM.Bridge
#print axioms YM.Bridge.backTo_prod
#print axioms YM.Bridge.sector_bk
