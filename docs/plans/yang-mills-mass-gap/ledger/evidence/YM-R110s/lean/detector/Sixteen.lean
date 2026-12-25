import Windows
import BridgeMain
import YM.Push.LOCAL_SPLITTING.Transport
import YM.Work.H03
/-!
# YM-R110sd, Section 4: the sum of the sixteen terms

`YM.Bridge.four` (YM-R110yb) is the sum over the subsets `S` of the four quarters and over the assignments of copies to the quarters.  For
the density `dens` (short action times any function of the sites of the large plaquettes) the exchange in one quarter gives
`YS (insert τ S) = c * YS S`.  So:

* `sector_pull`: an integral over a sector `pat B` does not change under the reflections of the directions 0 and 1;
* `blind_win`: a function of another quarter does not see the line;
* **`step`**, `YS_pow`: `YS S = c ^ card S * YS ∅`;
* **`four_dens`**: the sum of the sixteen terms is zero.
-/
set_option autoImplicit false
set_option maxHeartbeats 400000
set_option linter.unusedSectionVars false
noncomputable section
namespace YMR110sd
open YM YM.RG YM.Lattice YM.Wilson YM.Pairs YM.Sectors MeasureTheory Set Function
open YM.Flats (std)
open YM.Bridge (win rf sgB sgB_true sgB_false interior_pull four win_disjoint lift_cast)
open YM.Cells (Interior)
open scoped BigOperators Classical

variable {n : Side}

/-! ### The windows of the bridge -/

theorem quad_win (w : ℕ) : quad n w = win n w (false, false) := by
  have key : ∀ y : Per n, (w ≤ y.val ∧ 2 * y.val + 2 * w ≤ (n:ℕ)) ↔ ((w:ℤ) ≤ y.valMinAbs ∧ 2 * y.valMinAbs + 2 * w ≤ (n:ℕ)) := by
    intro y
    have h1 := ZMod.val_lt y
    have h2 := ZMod.valMinAbs_def_pos y
    split_ifs at h2 with h <;> rw [h2] <;> omega
  ext x
  unfold win quad
  simp only [sgB_false, one_mul, mem_setOf_eq]
  exact and_congr (key (x 0)) (key (x 1))

/-- The corner of a window. -/
def cor (n : Side) (w : ℕ) (s : Bool) : Per n := if s then (((w:ℤ) - ((n:ℕ) / 2 : ℕ) : ℤ) : Per n) else (((w:ℤ) : ℤ) : Per n)

theorem cor_true (w : ℕ) : cor n w true = (((w:ℤ) - ((n:ℕ) / 2 : ℕ) : ℤ) : Per n) := rfl
theorem cor_false (w : ℕ) : cor n w false = (((w:ℤ) : ℤ) : Per n) := rfl

theorem win_rect {w : ℕ} (σ : Bool × Bool) :
    win n w σ ⊆ rect (cor n w σ.1) ((n:ℕ) / 2 - 2 * w) (cor n w σ.2) ((n:ℕ) / 2 - 2 * w) := by
  have hn := n.pos
  have key : ∀ (x : Site n) (i : Axis) (s : Bool), (w:ℤ) ≤ sgB s * lift x i → 2 * (sgB s * lift x i) + 2 * w ≤ (n:ℕ) →
      (x i - cor n w s).val ≤ (n:ℕ) / 2 - 2 * w := by
    intro x i s h1 h2
    have h3 : x i = ((lift x i : ℤ) : Per n) := lift_cast x i
    cases s
    · rw [sgB_false] at h1 h2
      have h4 := val_int (n := n) (z := lift x i - (w:ℤ)) (by omega) (by omega)
      rw [Int.cast_sub, ← h3, ← cor_false] at h4
      omega
    · rw [sgB_true] at h1 h2
      have h4 := val_int (n := n) (z := lift x i - ((w:ℤ) - ((n:ℕ) / 2 : ℕ))) (by omega) (by omega)
      rw [Int.cast_sub (lift x i), ← h3, ← cor_true] at h4
      omega
  rintro x ⟨⟨a, b⟩, c, d⟩
  exact ⟨key x 0 σ.1 a b, key x 1 σ.2 c d⟩

variable {C : Type} [AddCommGroup C] [Fintype C] [DecidableEq C] {w q : ℕ} {c₁ c₂ : Per n}

/-- **A function of another quarter does not see the line.** -/
theorem blind_win (hw : 1 ≤ w) (hcY : ∀ z : Site n, z 0 = c₁ → z 1 = c₂ → z ∈ quad n (w + q)) {σ : Bool × Bool} (hσ : σ ≠ (false, false))
    {φ : Config (pairGroup C) n → ℝ} (h : Interior (win n w (false, false)) (YM.Bridge.cx φ)) :
    Blind (quad n (w + q)) c₁ c₂ fun V => φ (Lattice.pull (rf σ) 0 V) := by
  have h1 := interior_pull hw σ h
  have hz := hcY (fun i => if i = 0 then c₁ else c₂) rfl rfl
  obtain ⟨⟨a, b⟩, a', b'⟩ := hz
  change w + q ≤ c₁.val at a
  change 2 * c₁.val + 2 * (w + q) ≤ (n:ℕ) at b
  change w + q ≤ c₂.val at a'
  change 2 * c₂.val + 2 * (w + q) ≤ (n:ℕ) at b'
  have hv : ∀ c : Per n, w + q ≤ c.val → 2 * c.val + 2 * (w + q) ≤ (n:ℕ) → (n:ℕ) / 2 - 2 * w + 1 ≤ (c - cor n w true).val + 1 := by
    intro c h2 h3
    have hn := n.pos
    have h4 := val_int (n := n) (z := (c.val : ℤ) - ((w:ℤ) - ((n:ℕ) / 2 : ℕ))) (by omega) (by omega)
    rw [Int.cast_sub (c.val : ℤ), cast_val, ← cor_true] at h4
    omega
  refine blind_of (D := win n w σ) (fun t U => Complex.ofReal_injective (h1.gauge t U))
    (fun U V hUV => Complex.ofReal_injective (h1.localSites U V hUV)) (win_rect σ) (by omega) (by omega) (fun h2 => ?_) fun e he hY => ?_
  · rcases σ with ⟨s, t⟩
    cases s
    · cases t
      · exact absurd rfl hσ
      · have := hv c₂ a' b'; dsimp only; omega
    · have := hv c₁ a b; dsimp only at h2; omega
  · refine Set.disjoint_left.1 (win_disjoint (n := n) hw hσ) he.1 ?_
    rw [← quad_win]; exact quad_mono (Nat.le_add_right w q) hY.1

/-! ### The reflections of the sectors -/

theorem rf_flip (σ : Bool × Bool) (i : Axis) : (rf σ).flip i = if i = 0 then σ.1 else if i = 1 then σ.2 else false := rfl

/-- The product of two reflections. -/
def xr (σ τ : Bool × Bool) : Bool × Bool := (xor σ.1 τ.1, xor σ.2 τ.2)

theorem rf_mul (σ τ : Bool × Bool) : rf σ * rf τ = rf (xr σ τ) := by
  refine Signed.ext rfl (funext fun i => ?_)
  rw [Signed.mul_flip]
  change xor ((rf σ).flip i) ((rf τ).flip i) = _
  simp only [rf_flip, xr]
  split_ifs <;> rfl

theorem xr_self (σ : Bool × Bool) : xr σ σ = (false, false) := by unfold xr; simp
theorem xr_ne {σ τ : Bool × Bool} (h : σ ≠ τ) : xr τ σ ≠ (false, false) := by
  rcases σ with ⟨a, b⟩; rcases τ with ⟨a', b'⟩
  revert h; revert a b a' b'; decide

theorem rf_zero : rf (false, false) = 1 := YM.Bridge.rf_id

theorem pull_two {G : Gauge} (σ τ : Bool × Bool) (V : Config G n) :
    Lattice.pull (rf σ) 0 (Lattice.pull (rf τ) 0 V) = Lattice.pull (rf (xr τ σ)) 0 V := by
  rw [pull_pull, rf_mul]
  congr 1
  unfold affine; rw [Signed.act_zero, add_zero]

theorem pull_same {G : Gauge} (τ : Bool × Bool) (V : Config G n) : Lattice.pull (rf τ) 0 (Lattice.pull (rf τ) 0 V) = V := by
  rw [pull_two, xr_self, rf_zero, pull_id]

theorem flat_pull {Γ' : Type*} [Group Γ'] {G : Gauge} (π : G.El →* Γ') (s : Signed) (U : Config G n) :
    FlatAt π (Lattice.pull s 0 U) ↔ FlatAt π U := by
  have h1 : ∀ p, (π (faceValue (Lattice.pull s 0 U) p) = 1) = (π (faceValue U (Face.send s 0 p)) = 1) := fun p =>
    Face.send_price U p s 0 (fun g => π g = 1) (fun k => by simp) (fun k g => by
      simp only [map_mul, map_inv, eq_iff_iff]
      constructor
      · intro h
        have : π k = (π g)⁻¹ * (π g * π k * (π g)⁻¹) * π g := by group
        rw [this, h]; group
      · intro h; rw [h]; group)
  unfold FlatAt
  simp only [h1]
  have hs : Function.Surjective (Face.send s (0 : Site n)) := Finite.injective_iff_surjective.mp (Face.injective_send s 0)
  exact ⟨fun h p => by obtain ⟨p', rfl⟩ := hs p; exact h p', fun h p => h _⟩

theorem stop_loop (i : Axis) (k : ℕ) (x : Site n) : stop x (List.replicate k (posDir i)) = x + k • step i := by
  induction k generalizing x with
  | zero => simp [stop]
  | succ k ih => rw [List.replicate_succ, stop, ih, Step.vec_pos, succ_nsmul]; abel

theorem loop_back {K : Type*} [Group K] (U : Links (Per n) K) (i : Axis) :
    travel U 0 (List.replicate n.val (negDir i)) = (travel U 0 (List.replicate n.val (posDir i)))⁻¹ := by
  have h1 := travel_reverse (List.replicate n.val (posDir i)) U (0 : Site n)
  rw [stop_loop] at h1
  have h2 : (0 : Site n) + n.val • step i = 0 := by
    rw [zero_add]
    funext j
    rw [Pi.smul_apply, nsmul_eq_mul, Pi.zero_apply]
    rw [show ((n.val : ℕ) : Per n) = 0 from ZMod.natCast_self _, zero_mul]
  rw [h2] at h1
  rw [← h1]
  unfold reverse
  rw [List.reverse_replicate, List.map_replicate, Step.rev_pos]

theorem hol_pull {Γ' : Type*} [Group Γ'] {G : Gauge} (π : G.El →* Γ') (σ : Bool × Bool) (U : Config G n) (i : Axis) :
    hol π (Lattice.pull (rf σ) 0 U) i = if (rf σ).flip i then (hol π U i)⁻¹ else hol π U i := by
  unfold hol
  rw [travel_pull, List.map_replicate]
  rw [show affine (rf σ) (0 : Site n) 0 = 0 by unfold affine; rw [Signed.act_zero, add_zero]]
  cases h : (rf σ).flip i
  · rw [show (posDir i).rotate (rf σ) = posDir i by unfold Step.rotate posDir; simp only [h]; rfl]
    rfl
  · rw [show (posDir i).rotate (rf σ) = negDir i by unfold Step.rotate posDir; simp only [h]; rfl]
    rw [if_pos rfl, loop_back, map_inv]

theorem pat_inv (B : C → ZMod 2) {i : Axis} (h : i = 0 ∨ i = 1) : (pat B i)⁻¹ = pat B i := by
  have h2 : ∀ a : ZMod 2, a + a = 0 := by decide
  refine inv_eq_of_mul_eq_one_right ?_
  rcases h with rfl | rfl
  · ext c
    · rw [mul_s, pat_s]; exact add_zero _
    · rw [mul_p1, pat_s, sub_zero]; exact h2 _
    · rw [mul_p2, pat_s, sub_zero]; exact h2 _
    · rw [mul_t3]; exact h2 _
    · rw [mul_t4]; exact h2 _
  · ext c
    · rw [mul_s, pat_s]; exact add_zero _
    · rw [mul_p1, pat_s, sub_zero]; exact h2 _
    · rw [mul_p2, pat_s, sub_zero]; exact h2 _
    · rw [mul_t3]; exact h2 _
    · rw [mul_t4]; exact h2 _

theorem good_pull (B : C → ZMod 2) (σ : Bool × Bool) (U : Config (pairGroup C) n) :
    Lattice.pull (rf σ) 0 U ∈ Good (comp C) n {pat B} ↔ U ∈ Good (comp C) n {pat B} := by
  change (FlatAt (comp C) _ ∧ hol (comp C) _ = pat B) ↔ (FlatAt (comp C) U ∧ hol (comp C) U = pat B)
  rw [flat_pull]
  refine and_congr Iff.rfl ?_
  rw [funext_iff, funext_iff]
  refine forall_congr' fun i => ?_
  rw [hol_pull]
  cases h : (rf σ).flip i
  · rfl
  · rw [if_pos rfl]
    have hi : i = 0 ∨ i = 1 := by
      rw [rf_flip] at h
      by_contra h3
      push_neg at h3
      rw [if_neg h3.1, if_neg h3.2] at h
      exact Bool.false_ne_true h
    rw [← pat_inv B hi, inv_inj, pat_inv B hi]

theorem sector_pull (B : C → ZMod 2) (σ : Bool × Bool) {F : Config (pairGroup C) n → ℝ} (hF : Measurable F) :
    ∫ V in Good (comp C) n {pat B}, F (Lattice.pull (rf σ) 0 V) ∂prior (pairGroup C) n = ∫ V in Good (comp C) n {pat B}, F V ∂prior (pairGroup C) n := by
  have hG : MeasurableSet (Good (G := pairGroup C) (comp C) n {pat B}) := good_meas comp_price n _
  rw [← integral_indicator hG, ← integral_indicator hG, ← comp_mp (prior_pull (rf σ) (0 : Site n)) (hF.indicator hG)]
  refine integral_congr_ae (Filter.Eventually.of_forall fun V => ?_)
  by_cases h : V ∈ Good (comp C) n {pat B}
  · show indicator _ (fun V => F (Lattice.pull (rf σ) 0 V)) V = indicator _ F (Lattice.pull (rf σ) 0 V)
    rw [indicator_of_mem h, indicator_of_mem ((good_pull B σ V).2 h)]
  · show indicator _ (fun V => F (Lattice.pull (rf σ) 0 V)) V = indicator _ F (Lattice.pull (rf σ) 0 V)
    rw [indicator_of_notMem h, indicator_of_notMem (mt (good_pull B σ V).1 h)]

/-! ### The density -/

variable {R : PathData (pairGroup C)} {cl : Clip} {p : BudgetPoint} {sg A Λ β : ℝ} {r : ℕ}

theorem dens_pull (g : Support n → ℝ) (s : Signed) (U : Config (pairGroup C) n) :
    dens r R cl p β g (Lattice.pull s 0 U) = dens r R cl p β (fun S => g (Finset.univ.filter fun x => affine s 0 x ∈ S)) U := by
  unfold dens
  rw [YM.Push.Local.channels_pull (cut r R) 0 cl p s U β]
  congr 2
  ext x
  rw [Finset.mem_filter]
  constructor
  · intro h
    refine ⟨Finset.mem_univ _, ?_⟩
    rw [← YM.Work.H03.flags_send s 0 p.threshold U]
    exact Finset.mem_image_of_mem _ h
  · rintro ⟨-, h⟩
    rw [← YM.Work.H03.flags_send s 0 p.threshold U] at h
    obtain ⟨y, hy, hxy⟩ := Finset.mem_image.1 h
    have : y = x := s.act_injective (add_right_cancel (show s.act y + 0 = s.act x + 0 from hxy))
    rwa [← this]

theorem dens_gauge (hR : Weak R sg A Λ) (g : Support n → ℝ) : GaugeInvariant (dens (C := C) (n := n) r R cl p β g) := by
  intro t U
  unfold dens
  rw [gauge_flags, cut_sum, cut_sum, Finset.sum_congr rfl fun i _ => piece_gauge (hR.cut r) i t U]

theorem small_empty (t : ℝ) (U : Config (pairGroup C) n) : small t ∅ U := fun f h =>
  absurd (h (show f.1 ∈ (touched f : Set (Site n)) from List.mem_toFinset.2 (by simp [visits, square]))) (Set.notMem_empty _)

theorem flags_bd (t : ℝ) (g : Support n → ℝ) : Bd fun U : Config (pairGroup C) n => g (flags t U) := by
  have h : (fun U : Config (pairGroup C) n => g (flags t U)) = fun U => g (flagsOut t ∅ U) := funext fun U => by rw [flags_small (small_empty t U)]
  rw [h]; exact flagsOut_bd g

theorem dens_bd (hR : Weak R sg A Λ) (g : Support n → ℝ) : Bd (dens (C := C) (n := n) r R cl p β g) := by
  have h : (dens (C := C) (n := n) r R cl p β g) = fun U => Real.exp (-(∑ i, piece (cut r R) cl p β i U)) * g (flags p.threshold U) :=
    funext fun U => by unfold dens; rw [cut_sum]
  rw [h]
  exact (exp_bd (Bd.sum _ fun i _ => piece_bd (hR.cut r) i)).mul (flags_bd _ g)

/-! ### One step -/

variable {Γ : Finset (Edge (Site n))} {c ts : ℝ}

/-- What the exchange needs. -/
structure Frame (R : PathData (pairGroup C)) (cl : Clip) (p : BudgetPoint) (sg A Λ β : ℝ) (r w q : ℕ) (Γ : Finset (Edge (Site n)))
    (c₁ c₂ : Per n) (c ts : ℝ) : Prop where
  weak : Weak R sg A Λ
  range : 2 ≤ p.threshold * Real.exp (r / cl.relaxation)
  one : 1 ≤ w
  margin : 2 * (r + 8) ≤ q
  size : 2 * (r + 8) + 1 < (n:ℕ)
  core : ∀ z : Site n, z 0 = c₁ → z 1 = c₂ → z ∈ quad n (w + q)
  line : Line (quad n w) (quad n (w + q)) Γ c₁ c₂
  pos : 0 ≤ c
  thr : ts ≤ p.threshold
  const : Const (C := C) p.threshold ts (quad n w) (quad n (w + q)) Γ (Ein (quad n (w + q)) r R cl p β)
  below : Below (C := C) c p.threshold ts (quad n w) (quad n (w + q)) Γ (Ein (quad n (w + q)) r R cl p β)

/-- The function of the window at level `m`. -/
def Phi1 (R : PathData (pairGroup C)) (cl : Clip) (p : BudgetPoint) (β : ℝ) (r w q : ℕ) (Γ : Finset (Edge (Site n))) (c ts : ℝ) :
    Config (pairGroup C) n → ℝ := obs c p.threshold ts (quad n w) (quad n (w + q)) Γ (Ein (quad n (w + q)) r R cl p β)

/-- The fields without plaquettes above `ts` in the window. -/
def T1 (w : ℕ) (ts : ℝ) : Config (pairGroup C) n → ℝ := ind ts (quad n w)

theorem Frame.win1 (h : Frame R cl p sg A Λ β r w q Γ c₁ c₂ c ts) : Win1 (quad n w) (Ein (quad n (w + q)) r R cl p β) :=
  win_Ein h.weak h.range h.margin

theorem interior_of {φ : Config (pairGroup C) n → ℝ} (h1 : Bd φ) (h2 : GaugeInvariant φ) (h3 : LocalOn (quad n w) φ) :
    Interior (win n w (false, false)) (YM.Bridge.cx φ) := by
  rw [← quad_win]
  obtain ⟨K, hK⟩ := h1.bound
  exact ⟨fun t U => congrArg Complex.ofReal (h2 t U), Complex.measurable_ofReal.comp h1.meas, fun U V hUV => congrArg Complex.ofReal (h3 U V hUV),
    K, fun U => (Complex.norm_real _).trans_le (hK U)⟩

theorem Frame.phi (h : Frame R cl p sg A Λ β r w q Γ c₁ c₂ c ts) : Interior (win n w (false, false)) (YM.Bridge.cx (Phi1 R cl p β r w q Γ c ts)) :=
  interior_of (obs_bd h.pos h.win1) (obs_gauge h.win1) (obs_local h.win1)

theorem T1_int (w : ℕ) (ts : ℝ) : Interior (win n w (false, false)) (YM.Bridge.cx (T1 (C := C) w ts)) :=
  interior_of ind_bd ind_gauge ind_local

/-- One of the sixteen terms, for one assignment of copies. -/
def term (ρ Φ T : Config (pairGroup C) n → ℝ) (S : Finset (Bool × Bool)) (a : Bool × Bool → C) : ℝ :=
  ∫ V in Good (comp C) n {pat (∑ σ ∈ Finset.univ \ S, Pi.single (a σ) 1)},
    (∏ σ, (if σ ∈ S then Φ else T) (Lattice.pull (rf σ) 0 V)) * ρ V ∂prior (pairGroup C) n

theorem plus_single (B : C → ZMod 2) (k : C) : plus B k = Pi.single k 1 + B := by
  funext c
  unfold plus dk
  rw [Pi.add_apply, add_comm]
  by_cases h : c = k
  · subst h; rw [if_pos rfl, Pi.single_eq_same]
  · rw [if_neg h, Pi.single_eq_of_ne h]

/-- The exchange for an integral over a sector. -/
theorem exchange_sector [Nonempty Γ] (h : Frame R cl p sg A Λ β r w q Γ c₁ c₂ c ts) (g : Support n → ℝ) {H : Config (pairGroup C) n → ℝ}
    (hH : Bd H) (hg : GaugeInvariant H) (hB : Blind (quad n (w + q)) c₁ c₂ H) (B : C → ZMod 2) :
    ∫ V in Good (comp C) n {pat B}, Phi1 R cl p β r w q Γ c ts V * (H V * dens r R cl p β g V) ∂prior (pairGroup C) n =
      c * ((Fintype.card C : ℝ)⁻¹ * ∑ k, ∫ V in Good (comp C) n {pat (plus B k)}, T1 w ts V * (H V * dens r R cl p β g V) ∂prior (pairGroup C) n) := by
  have d1 := dens_bd (n := n) (cl := cl) (p := p) (β := β) (r := r) h.weak g
  have d2 := dens_gauge (n := n) (cl := cl) (p := p) (β := β) (r := r) h.weak g
  have e1 : ∀ {φ : Config (pairGroup C) n → ℝ}, Bd φ → GaugeInvariant φ → ∀ B : C → ZMod 2,
      ∫ V in Good (comp C) n {pat B}, φ V * (H V * dens r R cl p β g V) ∂prior (pairGroup C) n =
        KK C n * ∫ u, φ (Conf (std n (pat B)) u) * (H (Conf (std n (pat B)) u) * dens r R cl p β g (Conf (std n (pat B)) u)) ∂nus C n := by
    intro φ h1 h2 B
    exact sector_formula (F := fun V => φ V * (H V * dens r R cl p β g V)) ((h1.mul (hH.mul d1)).integrable _)
      (fun t U => by show φ _ * (H _ * dens r R cl p β g _) = _; rw [h2 t U, hg t U, d2 t U]) (pat_comm B)
  rw [e1 (φ := Phi1 R cl p β r w q Γ c ts) (obs_bd h.pos h.win1) (obs_gauge h.win1) B]
  rw [Finset.sum_congr rfl fun k _ => e1 (φ := T1 w ts) ind_bd ind_gauge (plus B k)]
  have h3 := exchange_dens h.weak h.range h.margin h.size h.core h.line h.pos h.thr h.const h.below g hH hB B
  unfold Phi1 T1
  rw [h3, ← Finset.mul_sum]
  ring

theorem split_prod {M : Type*} [CommMonoid M] (τ : Bool × Bool) (f : Bool × Bool → M) : ∏ σ, f σ = f τ * ∏ σ ∈ Finset.univ.erase τ, f σ :=
  (Finset.mul_prod_erase Finset.univ f (Finset.mem_univ τ)).symm

/-- **The exchange in one quarter, for one assignment.** -/
theorem term_step [Nonempty Γ] (h : Frame R cl p sg A Λ β r w q Γ c₁ c₂ c ts) (g : Support n → ℝ) {S : Finset (Bool × Bool)} {τ : Bool × Bool}
    (hτ : τ ∉ S) (a : Bool × Bool → C) :
    term (dens r R cl p β g) (Phi1 R cl p β r w q Γ c ts) (T1 w ts) (insert τ S) a =
      c * ((Fintype.card C : ℝ)⁻¹ * ∑ k, term (dens r R cl p β g) (Phi1 R cl p β r w q Γ c ts) (T1 w ts) S (update a τ k)) := by
  obtain ⟨Φ, hΦ⟩ : ∃ Φ, Φ = Phi1 R cl p β r w q Γ c ts := ⟨_, rfl⟩
  obtain ⟨T, hT⟩ : ∃ T : Config (pairGroup C) n → ℝ, T = T1 w ts := ⟨_, rfl⟩
  have iF : ∀ σ : Bool × Bool, Interior (win n w (false, false)) (YM.Bridge.cx (if σ ∈ S then Φ else T)) := fun σ => by
    split_ifs
    · rw [hΦ]; exact h.phi
    · rw [hT]; exact T1_int w ts
  have bF : ∀ σ : Bool × Bool, Bd (if σ ∈ S then Φ else T) := fun σ => by
    split_ifs
    · rw [hΦ]; exact obs_bd h.pos h.win1
    · rw [hT]; exact ind_bd
  obtain ⟨H, hH⟩ : ∃ H : Config (pairGroup C) n → ℝ, H = fun V => ∏ σ ∈ Finset.univ.erase τ, (if σ ∈ S then Φ else T) (Lattice.pull (rf σ) 0 V) := ⟨_, rfl⟩
  obtain ⟨H', hH'⟩ : ∃ H' : Config (pairGroup C) n → ℝ, H' = fun V => H (Lattice.pull (rf τ) 0 V) := ⟨_, rfl⟩
  have e0 : H' = fun V => ∏ σ ∈ Finset.univ.erase τ, (if σ ∈ S then Φ else T) (Lattice.pull (rf (xr τ σ)) 0 V) := by
    rw [hH', hH]; funext V
    exact Finset.prod_congr rfl fun σ _ => by rw [pull_two]
  have b1 : Bd H' := by
    rw [e0]; exact Bd.prod _ fun σ _ => (bF σ).comp (continuous_pull (rf (xr τ σ)) (0 : Site n)).measurable
  have b2 : GaugeInvariant H' := by
    rw [e0]; intro t U
    exact Finset.prod_congr rfl fun σ _ => Complex.ofReal_injective ((interior_pull h.one (xr τ σ) (iF σ)).gauge t U)
  have b3 : Blind (quad n (w + q)) c₁ c₂ H' := by
    rw [e0]; exact Blind.prod _ fun σ hσ => blind_win h.one h.core (xr_ne (Finset.ne_of_mem_erase hσ)) (iF σ)
  obtain ⟨g', hg'⟩ : ∃ g' : Support n → ℝ, g' = fun S => g (Finset.univ.filter fun x => affine (rf τ) 0 x ∈ S) := ⟨_, rfl⟩
  have mH : Measurable H := by
    rw [hH]; exact (Bd.prod _ fun σ _ => (bF σ).comp (continuous_pull (rf σ) (0 : Site n)).measurable).meas
  have md := (dens_bd (n := n) (cl := cl) (p := p) (β := β) (r := r) h.weak g).meas
  -- one term as an integral with the factor of the quarter `τ` in front, after the reflection
  have key : ∀ (φ : Config (pairGroup C) n → ℝ), Bd φ → ∀ B : C → ZMod 2,
      ∫ V in Good (comp C) n {pat B}, φ (Lattice.pull (rf τ) 0 V) * (H V * dens r R cl p β g V) ∂prior (pairGroup C) n =
        ∫ V in Good (comp C) n {pat B}, φ V * (H' V * dens r R cl p β g' V) ∂prior (pairGroup C) n := by
    intro φ hφ B
    have hF : Measurable fun V : Config (pairGroup C) n => φ (Lattice.pull (rf τ) 0 V) * (H V * dens r R cl p β g V) :=
      (hφ.meas.comp (continuous_pull (rf τ) (0 : Site n)).measurable).mul (mH.mul md)
    rw [← sector_pull B τ hF]
    refine setIntegral_congr_ae (good_meas comp_price n _) (Filter.Eventually.of_forall fun V _ => ?_)
    show φ (Lattice.pull (rf τ) 0 (Lattice.pull (rf τ) 0 V)) * (H (Lattice.pull (rf τ) 0 V) * dens r R cl p β g (Lattice.pull (rf τ) 0 V)) = _
    rw [pull_same, dens_pull, hH', hg']
  have t1 : term (dens r R cl p β g) Φ T (insert τ S) a = ∫ V in Good (comp C) n {pat (∑ σ ∈ Finset.univ \ insert τ S, Pi.single (a σ) 1)},
      Φ (Lattice.pull (rf τ) 0 V) * (H V * dens r R cl p β g V) ∂prior (pairGroup C) n := by
    unfold term
    refine integral_congr_ae (Filter.Eventually.of_forall fun V => ?_)
    show (∏ σ, (if σ ∈ insert τ S then Φ else T) (Lattice.pull (rf σ) 0 V)) * _ = _
    rw [split_prod τ, if_pos (Finset.mem_insert_self τ S), mul_assoc, hH]
    congr 2
    refine Finset.prod_congr rfl fun σ hσ => ?_
    have : σ ∈ insert τ S ↔ σ ∈ S := by rw [Finset.mem_insert]; exact or_iff_right (Finset.ne_of_mem_erase hσ)
    simp only [this]
  have t2 : ∀ k, term (dens r R cl p β g) Φ T S (update a τ k) = ∫ V in Good (comp C) n {pat (plus (∑ σ ∈ Finset.univ \ insert τ S, Pi.single (a σ) 1) k)},
      T (Lattice.pull (rf τ) 0 V) * (H V * dens r R cl p β g V) ∂prior (pairGroup C) n := by
    intro k
    unfold term
    have hs : Finset.univ \ S = insert τ (Finset.univ \ insert τ S) := by
      ext σ; simp only [Finset.mem_sdiff, Finset.mem_univ, true_and, Finset.mem_insert]
      by_cases hσ : σ = τ
      · subst hσ; simp [hτ]
      · simp [hσ]
    have hn : τ ∉ Finset.univ \ insert τ S := by simp
    have hB : (∑ σ ∈ Finset.univ \ S, Pi.single (update a τ k σ) 1 : C → ZMod 2) = plus (∑ σ ∈ Finset.univ \ insert τ S, Pi.single (a σ) 1) k := by
      rw [hs, Finset.sum_insert hn, update_self, plus_single]
      congr 1
      exact Finset.sum_congr rfl fun σ hσ => by rw [update_of_ne (fun h0 : σ = τ => hn (Eq.subst (motive := fun z => z ∈ Finset.univ \ insert τ S) h0 hσ))]
    rw [hB]
    refine integral_congr_ae (Filter.Eventually.of_forall fun V => ?_)
    show (∏ σ, (if σ ∈ S then Φ else T) (Lattice.pull (rf σ) 0 V)) * _ = _
    rw [split_prod τ, if_neg hτ, mul_assoc, hH]
  rw [← hΦ, ← hT, t1, Finset.sum_congr rfl fun k _ => t2 k, key Φ (by rw [hΦ]; exact obs_bd h.pos h.win1),
    Finset.sum_congr rfl fun k _ => key T (by rw [hT]; exact ind_bd) _, hΦ, hT]
  exact exchange_sector h g' b1 b2 b3 _

/-- The mean of a term over the assignments. -/
def YS (ρ Φ T : Config (pairGroup C) n → ℝ) (S : Finset (Bool × Bool)) : ℝ := ((Fintype.card C : ℝ)⁻¹) ^ 4 * ∑ a, term ρ Φ T S a

/-- **The exchange in one quarter.** -/
theorem YS_step [Nonempty Γ] (h : Frame R cl p sg A Λ β r w q Γ c₁ c₂ c ts) (g : Support n → ℝ) (S : Finset (Bool × Bool)) (τ : Bool × Bool)
    (hτ : τ ∉ S) : YS (dens r R cl p β g) (Phi1 R cl p β r w q Γ c ts) (T1 w ts) (insert τ S) =
      c * YS (dens r R cl p β g) (Phi1 R cl p β r w q Γ c ts) (T1 w ts) S := by
  have hc : (Fintype.card C : ℝ) ≠ 0 := Nat.cast_ne_zero.2 Fintype.card_ne_zero
  unfold YS
  rw [Finset.sum_congr rfl fun a _ => term_step h g hτ a, ← Finset.mul_sum, ← Finset.mul_sum, mean_update, inv_mul_cancel_left₀ hc]
  ring

theorem YS_pow [Nonempty Γ] (h : Frame R cl p sg A Λ β r w q Γ c₁ c₂ c ts) (g : Support n → ℝ) (S : Finset (Bool × Bool)) :
    YS (dens r R cl p β g) (Phi1 R cl p β r w q Γ c ts) (T1 w ts) S = c ^ S.card * YS (dens r R cl p β g) (Phi1 R cl p β r w q Γ c ts) (T1 w ts) ∅ :=
  chain (YS_step h g) S

theorem four_YS (ρ Φ T : Config (pairGroup C) n → ℝ) : four ρ Φ T c = ∑ S : Finset (Bool × Bool), (-c) ^ (4 - S.card) * YS ρ Φ T S := by
  unfold four YS
  rw [Finset.sum_comm, Finset.mul_sum, Finset.powerset_univ]
  refine Finset.sum_congr rfl fun S _ => ?_
  rw [← Finset.mul_sum, Finset.card_sdiff_of_subset (Finset.subset_univ S), show (Finset.univ : Finset (Bool × Bool)).card = 4 from rfl]
  unfold term
  ring

/-- **The sum of the sixteen terms is zero.** -/
theorem four_dens [Nonempty Γ] (h : Frame R cl p sg A Λ β r w q Γ c₁ c₂ c ts) (g : Support n → ℝ) :
    four (dens r R cl p β g) (Phi1 R cl p β r w q Γ c ts) (T1 w ts) c = 0 := by
  rw [four_YS]
  exact cancel (YS_step h g)
end YMR110sd
#print axioms YMR110sd.four_dens
