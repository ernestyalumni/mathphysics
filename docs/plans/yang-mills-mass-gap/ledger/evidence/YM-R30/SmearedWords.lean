import YM.Phase.Mixture
import YM.Euclid.RPPeak

set_option autoImplicit false
noncomputable section
namespace YM.OS.Chamber
open Function Filter Set MeasureTheory Word Table.Pairing
open scoped Topology InnerProductSpace NNReal
variable {G : Gauge} {L : Register G} {S : Table L} {a : Axis} (C : Chamber S a)

lemma positive_neighborhood {n : ℕ} {x : Points n} (h : single x a) :
    {y : Points n | single y a} ∈ 𝓝 x :=
  Eventually.and ((conf_open _).mem_nhds h.1)
    (eventually_all.mpr (fun i => (show Continuous (fun y : Points n => y i a) from by
      fun_prop).continuousAt.preimage_mem_nhds (lt_mem_nhds (h.2 i))))

/-- The zero extension only serves to define a function on all Euclidean coordinates. -/
def wordField {n : ℕ} (v : Fin n → L.Token) (x : Points n) : C.H := by
  classical
  exact if h : single x a then C.GNS.plant ⟨realize v x, living v h⟩ else 0

lemma inner_wordField {n m : ℕ} (v : Fin n → L.Token) (w : Fin m → L.Token)
    {x : Points n} {y : Points m} (hx : single x a) (hy : single y a) :
    inner ℂ (C.wordField v x) (C.wordField w y) = S.gram a (realize v x) (realize w y) := by
  simp only [wordField, dif_pos hx, dif_pos hy, C.GNS.measure]

lemma wordField_continuousAt {n : ℕ} (sym : S.Symmetric) (sm : S.Smooth)
    (v : Fin n → L.Token) {x : Points n} (hx : single x a) : ContinuousAt (C.wordField v) x := by
  let F := fun t : Points n × Points n => inner ℂ (C.wordField v t.1) (C.wordField v t.2)
  have hh : ContinuousAt F (x,x) := by
    let U := (pairIso a (n := n) (m := n)).symm
    have ht := ((S.smooth_read sm (tied v v a)).continuousOn (U (x,x)) (spans hx hx)).continuousAt
      ((conf_open _).mem_nhds (spans hx hx)) |>.comp U.continuous.continuousAt
    apply ht.congr
    filter_upwards [show {z : Points n × Points n | single z.1 a ∧ single z.2 a} ∈ 𝓝 (x,x) from
      mem_nhds_prod_iff.mpr ⟨_, positive_neighborhood hx, _, positive_neighborhood hx, fun _ h => h⟩] with z hz
    exact ((C.inner_wordField v v hz.1 hz.2).trans (displacement S sym v v hz.1 hz.2)).symm
  have diag : ContinuousAt (fun y : Points n => (y,y)) x :=
    continuousAt_id.prodMk continuousAt_id
  have fixed : ContinuousAt (fun y : Points n => (x,y)) x :=
    continuousAt_const.prodMk continuousAt_id
  have hd := hh.comp (f := fun y : Points n => (y,y)) diag
  have hf := hh.comp (f := fun y : Points n => (x,y)) fixed
  exact ketC (D := C.GNS.H) (C.wordField v) x hd hf

def smearedPlant (f : Table.PastTest L a) : C.H :=
  ∫ x, f.f x • C.wordField f.v x

lemma weighted_integrable (sym : S.Symmetric) (sm : S.Smooth) (f : Table.PastTest L a) :
    Integrable (fun x => f.f x • C.wordField f.v x) := by
  apply Continuous.integrable_of_hasCompactSupport
  · apply continuous_iff_continuousAt.mpr
    intro x
    by_cases hx : x ∈ tsupport f.f
    · exact f.f.continuous.continuousAt.smul (C.wordField_continuousAt sym sm _ (stays f hx))
    · apply (continuousAt_const (y := (0 : C.H))).congr
      filter_upwards [isOpen_compl_iff.mpr (isClosed_tsupport _) |>.mem_nhds hx] with y hy
      simp [image_eq_zero_of_notMem_tsupport hy]
  · exact f.f.hasCompactSupport.smul_right

#print axioms positive_neighborhood
#print axioms inner_wordField
#print axioms wordField_continuousAt
#print axioms weighted_integrable

/-- A single normalized compact bump converges in Hilbert norm to the original word. -/
lemma smeared_approximation (sym : S.Symmetric) (sm : S.Smooth) (u : Future L a) :
    ∃ f : ℕ → Table.PastTest L a,
      Tendsto (fun i => C.smearedPlant (f i)) atTop (𝓝 (C.GNS.plant u)) := by
  classical
  let x := positions u.val
  let v := tokens u.val
  have hx : single x a := ⟨u.property.1, fun i => u.property.2 _ (List.get_mem ..)⟩
  have hu : C.wordField v x = C.GNS.plant u := by
    unfold wordField
    rw [dif_pos hx]
    congr 1
    apply Subtype.ext
    exact rebuilt u.val
  obtain ⟨B,hB⟩ := Bulb.available u.val u.property
  refine ⟨fun i => (B i).tests v, ?_⟩
  rw [← hu]
  apply Metric.tendsto_nhds.mpr
  intro ε hε
  obtain ⟨r,hr,near⟩ := Metric.continuousAt_iff.mp (C.wordField_continuousAt sym sm v hx) (ε/2) (by linarith)
  filter_upwards [hB.eventually (gt_mem_nhds hr)] with i hi
  let b := (B i).r
  have hb : Integrable b := (B i).bump.integrable_normed
  have mass : ∫ y, b y = 1 := (B i).bump.integral_normed
  have pos y : 0 ≤ b y := (B i).bump.nonneg_normed y
  have eqv (y) : ((B i).tests v).f y • C.wordField v y = b y • C.wordField v y := by
    change (↑(b y) : ℂ) • _ = _
    exact (IsScalarTower.algebraMap_smul ℂ (b y) (C.wordField v y))
  have hv : Integrable (fun y => b y • C.wordField v y) := (C.weighted_integrable sym sm ((B i).tests v)).congr
    (Eventually.of_forall eqv)
  change dist (∫ y, ((B i).tests v).f y • C.wordField v y) (C.wordField v x) < ε
  simp_rw [eqv]
  rw [dist_eq_norm]
  calc
    _ = ‖∫ y, (b y • C.wordField v y - b y • C.wordField v x)‖ := by
      rw [integral_sub hv (hb.smul_const _), integral_smul_const, mass, one_smul]
      rfl
    _ ≤ ∫ y, b y * (ε/2) := by
      apply norm_integral_le_of_norm_le (hb.mul_const _)
      filter_upwards with y
      rw [← smul_sub, norm_smul, Real.norm_eq_abs, abs_of_nonneg (pos y)]
      by_cases hy : b y = 0
      · simp [hy]
      have inside : dist y x < (B i).bump.rOut :=
        Metric.mem_ball.mp ((B i).bump.support_normed_eq (μ := volume) ▸ hy)
      exact mul_le_mul_of_nonneg_left (by rw [← dist_eq_norm]; exact (near (inside.trans hi)).le) (pos y)
    _ < ε := by rw [integral_mul_const,mass,one_mul]; linarith

/-- The smooth positive source words span a dense subspace of the actual OS chamber. -/
theorem smeared_dense (sym : S.Symmetric) (sm : S.Smooth) :
    Dense (Submodule.span ℂ (Set.range C.smearedPlant) : Set C.H) := by
  let M := Submodule.span ℂ (Set.range C.smearedPlant)
  have inc : Submodule.span ℂ (Set.range C.GNS.plant) ≤ M.topologicalClosure := by
    apply Submodule.span_le.mpr
    rintro _ ⟨u,rfl⟩
    obtain ⟨f,lim⟩ := C.smeared_approximation sym sm u
    exact mem_closure_of_tendsto lim (Eventually.of_forall (fun i =>
      Submodule.subset_span (Set.mem_range_self (f i))))
  intro x
  change x ∈ M.topologicalClosure
  exact closure_minimal (show (Submodule.span ℂ (Set.range C.GNS.plant) : Set C.H) ⊆ _ from inc) M.isClosed_topologicalClosure (C.GNS.dense x)

#print axioms smeared_approximation
#print axioms smeared_dense


/-- Moving a bounded heat operator through both Bochner integrals keeps the
right source weights at their unshifted integration coordinates. -/
theorem smeared_heat_pair (sym : S.Symmetric) (sm : S.Smooth) (t : ℝ≥0)
    (f g : Table.PastTest L a) :
    inner ℂ (C.smearedPlant f) (C.flow.E t (C.smearedPlant g)) =
      ∫ z : Points f.n × Points g.n, star (f.f z.1) * g.f z.2 *
        S.gram a (realize f.v z.1) (carry (realize g.v z.2) ((t:ℝ) • basis a)) := by
  let U := fun x => f.f x • C.wordField f.v x
  let V := fun y => g.f y • C.wordField g.v y
  let A := C.flow.E t
  have hU : Integrable U := C.weighted_integrable sym sm f
  have hV : Integrable V := C.weighted_integrable sym sm g
  have hA : Integrable (fun y => A (V y)) := A.integrable_comp hV
  have both : Integrable (fun z : Points f.n × Points g.n => inner ℂ (U z.1) (A (V z.2))) :=
    hU.op_fst_snd (op := inner ℂ) continuous_inner ⟨1, fun x y => by simpa using norm_inner_le_norm x y⟩ hA
  have left (d : C.H) : inner ℂ (∫ x, U x) d = ∫ x, inner ℂ (U x) d := by
    calc
      _ = star (inner ℂ d (∫ x, U x)) := (inner_conj_symm _ _).symm
      _ = star (∫ x, inner ℂ d (U x)) := by rw [integral_inner hU]
      _ = ∫ x, inner ℂ (U x) d := by
        change (starRingEnd ℂ) (∫ x, inner ℂ d (U x)) = _
        rw [← integral_conj]
        simp_rw [inner_conj_symm]
  calc
    _ = ∫ x, inner ℂ (U x) (A (∫ y, V y)) := left _
    _ = ∫ x, ∫ y, inner ℂ (U x) (A (V y)) := by
      rw [← A.integral_comp_comm hV]
      apply integral_congr_ae
      exact Eventually.of_forall fun x => (integral_inner hA (U x)).symm
    _ = ∫ z : Points f.n × Points g.n, inner ℂ (U z.1) (A (V z.2)) := (integral_prod _ both).symm
    _ = _ := by
      apply integral_congr_ae
      filter_upwards with z
      by_cases h : f.f z.1 = 0
      · simp [U,h]
      by_cases k : g.f z.2 = 0
      · simp [V,k]
      have hx := stays f (subset_closure h)
      have hy := stays g (subset_closure k)
      let p : Future L a := ⟨realize f.v z.1,living _ hx⟩
      let v : Future L a := ⟨realize g.v z.2,living _ hy⟩
      have readout : inner ℂ (C.GNS.plant p) (A (C.GNS.plant v)) =
          S.gram a p.val (travel v t).val := by
        change inner ℂ _ (C.flow.E t _) = _
        rw [← C.atBirth t v, C.GNS.measure]
      simp only [U,V,wordField,dif_pos hx,dif_pos hy,map_smul,inner_smul_left,inner_smul_right]
      change _ * (_ * inner ℂ (C.GNS.plant p) (A (C.GNS.plant v))) = _
      rw [readout]
      change g.f z.2 * (star (f.f z.1) * S.gram a p.val (travel v t).val) =
        (star (f.f z.1) * g.f z.2) * S.gram a p.val (travel v t).val
      ring

/-- Heat zero gives the scalar smeared Gram against the exact source definition. -/
theorem smeared_pair (sym : S.Symmetric) (sm : S.Smooth) (f g : Table.PastTest L a) :
    inner ℂ (C.smearedPlant f) (C.smearedPlant g) = ∫ z, S.smeared a f g z := by
  simpa [C.flow.eZero,Table.smeared,carry] using C.smeared_heat_pair sym sm 0 f g

theorem smeared_vacuum (sym : S.Symmetric) (sm : S.Smooth) (g : Table.PastTest L a) :
    inner ℂ C.omega (C.smearedPlant g) = ∫ y, g.f y * S.expect (realize g.v y) := by
  rw [smearedPlant, ← integral_inner (C.weighted_integrable sym sm g)]
  apply integral_congr_ae
  filter_upwards with y
  by_cases h : g.f y = 0
  · simp [h]
  have hy := stays g (subset_closure h)
  simp only [wordField,dif_pos hy,inner_smul_right,omega,C.GNS.measure]
  rfl

theorem centered_from_smeared (sym : S.Symmetric) (sm : S.Smooth)
    (t : ℝ≥0) (q : ℝ)
    (bound : ∀ x ∈ Submodule.span ℂ (Set.range C.smearedPlant),
      (inner ℂ x (C.flow.E t x)).re - ‖inner ℂ C.omega x‖^2 ≤
        q*(‖x‖^2 - ‖inner ℂ C.omega x‖^2)) (x : C.H) :
    (inner ℂ x (C.flow.E t x)).re - ‖inner ℂ C.omega x‖^2 ≤
      q*(‖x‖^2 - ‖inner ℂ C.omega x‖^2) := by
  let good := {y : C.H | (inner ℂ y (C.flow.E t y)).re - ‖inner ℂ C.omega y‖^2 ≤
                           q*(‖y‖^2 - ‖inner ℂ C.omega y‖^2)}
  have closed : IsClosed good := by apply isClosed_le <;> fun_prop
  exact closure_minimal (t := good) bound closed (C.smeared_dense sym sm x)

#print axioms smeared_heat_pair
#print axioms smeared_pair
#print axioms smeared_vacuum
#print axioms centered_from_smeared


/-- The data in the seed implication are now exclusively scalar integrals
in the mixed Euclidean table, at the same smooth source on both time planes. -/
def sourceHeat (t : ℝ≥0) (c : Table.PastTest L a →₀ ℂ) : ℂ :=
  c.sum fun g cg => cg * (c.sum fun f cf => star cf *
    ∫ z : Points f.n × Points g.n, star (f.f z.1) * g.f z.2 *
      S.gram a (realize f.v z.1) (carry (realize g.v z.2) ((t:ℝ) • basis a)))

def sourceVac (c : Table.PastTest L a →₀ ℂ) : ℂ :=
  c.sum fun f cf => cf * ∫ y, f.f y * S.expect (realize f.v y)

lemma sourceHeat_eq (sym : S.Symmetric) (sm : S.Smooth) (t : ℝ≥0)
    (c : Table.PastTest L a →₀ ℂ) :
    let x := c.sum fun f cf => cf • C.smearedPlant f
    inner ℂ x (C.flow.E t x) = sourceHeat (S := S) t c := by
  classical
  dsimp only
  simp only [sourceHeat,Finsupp.sum,map_sum,map_smul,sum_inner,inner_sum,inner_smul_left,
    inner_smul_right,C.smeared_heat_pair sym sm]
  rfl

lemma sourceVac_eq (sym : S.Symmetric) (sm : S.Smooth) (c : Table.PastTest L a →₀ ℂ) :
    let x := c.sum fun f cf => cf • C.smearedPlant f
    inner ℂ C.omega x = sourceVac (S := S) c := by
  classical
  dsimp only
  simp only [sourceVac,Finsupp.sum,inner_sum,inner_smul_right,C.smeared_vacuum sym sm]

theorem centered_from_source_integrals (sym : S.Symmetric) (sm : S.Smooth)
    (t : ℝ≥0) (q : ℝ)
    (bound : ∀ c : Table.PastTest L a →₀ ℂ,
      (sourceHeat (S := S) t c).re - ‖sourceVac (S := S) c‖^2 ≤
        q*((sourceHeat (S := S) 0 c).re - ‖sourceVac (S := S) c‖^2)) (x : C.H) :
    (inner ℂ x (C.flow.E t x)).re - ‖inner ℂ C.omega x‖^2 ≤
      q*(‖x‖^2 - ‖inner ℂ C.omega x‖^2) := by
  apply C.centered_from_smeared sym sm t q _ x
  intro y hy
  obtain ⟨c,h⟩ := Finsupp.mem_span_range_iff_exists_finsupp.mp hy
  have heat := C.sourceHeat_eq sym sm t c
  have norm := C.sourceHeat_eq sym sm 0 c
  have vac := C.sourceVac_eq sym sm c
  dsimp only at heat norm vac
  rw [h] at heat norm vac
  rw [C.flow.eZero,ContinuousLinearMap.id_apply,inner_self_eq_norm_sq_to_K] at norm
  have realNorm : ‖y‖^2 = (sourceHeat (S := S) 0 c).re := by
    rw [← norm]
    norm_cast
  rw [heat,vac,realNorm]
  exact bound c

#print axioms sourceHeat_eq
#print axioms sourceVac_eq
#print axioms centered_from_source_integrals

end YM.OS.Chamber
end
