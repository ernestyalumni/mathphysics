import ExchangeWin
import CutAction
import YM.RG.Bounded
/-!
# YM-R110sd, Section 4: the window in the quarter of the torus, and the pieces of the action

`quad n w` is the set of the sites with `w ≤ x 0, x 1 ≤ n/2 - w`.  The window is `X = quad n w`, its inner part `Y = quad n (w+q)`.

* `ball_rect`, **`blind_ball`**: gauge invariant functions of the sites within a distance `ρ` of a site do not see the line, if this ball
  does not meet `Y`;
* `Ein`, `Eout`: the pieces of the short action whose balls meet `Y`, and the others; `win_Ein`, `blind_Eout`;
* `flagsOut`: the sites of the large plaquettes that are not in `X`; `flags_small`, `blind_flags`;
* **`exchange_dens`**: the exchange for the density `exp (-short action) * g (sites of large plaquettes)`, with any function `g`.
-/
set_option autoImplicit false
set_option maxHeartbeats 400000
set_option linter.unusedSectionVars false
noncomputable section
namespace YMR110sd
open YM YM.RG YM.Lattice YM.Wilson YM.Pairs MeasureTheory Set Function
open YM.Flats (std)
open scoped BigOperators Classical

variable {n : Side}

/-! ### Distances -/

/-- The window. -/
def quad (n : Side) (w : ℕ) : Set (Site n) :=
  {x | (w ≤ (x 0).val ∧ 2 * (x 0).val + 2 * w ≤ (n:ℕ)) ∧ w ≤ (x 1).val ∧ 2 * (x 1).val + 2 * w ≤ (n:ℕ)}

theorem val_int {z : ℤ} (h0 : 0 ≤ z) (h1 : z < (n:ℕ)) : (((z : ℤ) : Per n).val : ℤ) = z := by
  obtain ⟨m, rfl⟩ := Int.eq_ofNat_of_zero_le h0
  have h2 : m < (n:ℕ) := by exact_mod_cast h1
  rw [Int.cast_natCast, ZMod.val_natCast_of_lt h2]

theorem cast_val (x : Per n) : (((x.val : ℕ) : ℤ) : Per n) = x := by rw [Int.cast_natCast]; exact ZMod.natCast_zmod_val x

/-- Coordinates of near sites. -/
theorem near {x y : Site n} {ρ : ℕ} (h : separation x y ≤ ρ) (i : Axis) : ∃ d : ℤ, -(ρ:ℤ) ≤ d ∧ d ≤ ρ ∧ y i = x i + ((d : ℤ) : Per n) := by
  have h1 : (lift (x - y) i).natAbs ≤ ρ := (component_le (x - y) i).trans h
  refine ⟨-lift (x - y) i, by omega, by omega, ?_⟩
  have h2 : ((lift (x - y) i : ℤ) : Per n) = x i - y i := ZMod.coe_valMinAbs _
  rw [Int.cast_neg, h2]; ring

theorem sep_le {x y : Site n} {ρ : ℕ} (hρ : 2 * ρ < (n:ℕ)) (h : ∀ i, ∃ d : ℤ, -(ρ:ℤ) ≤ d ∧ d ≤ ρ ∧ y i = x i + ((d : ℤ) : Per n)) :
    separation x y ≤ ρ := by
  unfold separation pdist
  refine Finset.sup_le fun i _ => ?_
  obtain ⟨d, h1, h2, h3⟩ := h i
  have h4 : lift (x - y) i = -d := by
    refine (ZMod.valMinAbs_spec _ _).2 ⟨?_, ?_⟩
    · change x i - y i = _
      rw [h3]; push_cast; ring
    · constructor <;> omega
  rw [h4]; omega

theorem val_near {x y : Site n} {i : Axis} {d : ℤ} (h : y i = x i + ((d : ℤ) : Per n)) (h0 : 0 ≤ ((x i).val : ℤ) + d)
    (h1 : ((x i).val : ℤ) + d < (n:ℕ)) : ((y i).val : ℤ) = (x i).val + d := by
  rw [h, show x i + ((d : ℤ) : Per n) = ((((x i).val : ℤ) + d : ℤ) : Per n) by push_cast; rw [ZMod.natCast_zmod_val]]
  exact val_int h0 h1

theorem quad_margin {w q : ℕ} {x y : Site n} (hx : x ∈ quad n (w + q)) (h : separation x y ≤ q) : y ∈ quad n w := by
  obtain ⟨⟨a, b⟩, a', b'⟩ := hx
  obtain ⟨d, h1, h2, h3⟩ := near h 0
  obtain ⟨d', h1', h2', h3'⟩ := near h 1
  have hn := n.pos
  have e := val_near h3 (by omega) (by omega)
  have e' := val_near h3' (by omega) (by omega)
  exact ⟨⟨by omega, by omega⟩, by omega, by omega⟩

theorem quad_mono {w w' : ℕ} (h : w ≤ w') : quad n w' ⊆ quad n w := by
  rintro x ⟨⟨a, b⟩, a', b'⟩
  exact ⟨⟨by omega, by omega⟩, by omega, by omega⟩

theorem ball_rect {ρ : ℕ} (h : 2 * ρ + 1 < (n:ℕ)) (y : Site n) :
    (ball y ρ : Set (Site n)) ⊆ rect (y 0 - ((ρ : ℤ) : Per n)) (2 * ρ) (y 1 - ((ρ : ℤ) : Per n)) (2 * ρ) := by
  intro x hx
  have hx' : separation y x ≤ ρ := mem_ball.1 hx
  have key : ∀ i, (x i - (y i - ((ρ : ℤ) : Per n))).val ≤ 2 * ρ := by
    intro i
    obtain ⟨d, h1, h2, h3⟩ := near hx' i
    rw [h3, show y i + ((d : ℤ) : Per n) - (y i - ((ρ : ℤ) : Per n)) = ((d + ρ : ℤ) : Per n) by push_cast; ring]
    have := val_int (n := n) (z := d + ρ) (by omega) (by omega)
    omega
  exact ⟨key 0, key 1⟩

variable {C : Type} [AddCommGroup C] [Fintype C] [DecidableEq C]
variable {Y : Set (Site n)} {c₁ c₂ : Per n}

/-- **A gauge invariant function of a ball away from the inner window does not see the line.** -/
theorem blind_ball {α : Type*} {f : Config (pairGroup C) n → α} {ρ : ℕ} (h : 2 * ρ + 1 < (n:ℕ)) {y : Site n}
    (hY : Disjoint (ball y ρ : Set (Site n)) Y) (hcY : ∀ z : Site n, z 0 = c₁ → z 1 = c₂ → z ∈ Y) (hg : GaugeInvariant f)
    (hl : LocalOn (ball y ρ : Set (Site n)) f) : Blind Y c₁ c₂ f := by
  refine blind_of hg hl (ball_rect h y) h h (fun h1 => ?_) fun e he hY' => Set.disjoint_left.1 hY he.1 hY'.1
  by_contra h2
  push Not at h2
  let z : Site n := fun i => if i = 0 then c₁ else if i = 1 then c₂ else y i
  have hz : separation y z ≤ ρ := by
    have key : ∀ (a c : Per n), (c - (a - ((ρ : ℤ) : Per n))).val ≤ 2 * ρ → ∃ d : ℤ, -(ρ:ℤ) ≤ d ∧ d ≤ ρ ∧ c = a + ((d : ℤ) : Per n) := by
      intro a c hv
      refine ⟨((c - (a - ((ρ : ℤ) : Per n))).val : ℤ) - ρ, by omega, by omega, ?_⟩
      push_cast
      rw [ZMod.natCast_zmod_val]; push_cast; ring
    refine sep_le (by omega) fun i => ?_
    by_cases h0 : i = 0
    · subst h0; exact key (y 0) c₁ (by omega)
    · by_cases h1' : i = 1
      · subst h1'; exact key (y 1) c₂ (by omega)
      · refine ⟨0, by omega, by omega, ?_⟩
        change (if i = 0 then c₁ else if i = 1 then c₂ else y i) = _
        rw [if_neg h0, if_neg h1', Int.cast_zero, add_zero]
  exact Set.disjoint_left.1 hY (show z ∈ (ball y ρ : Set (Site n)) from mem_ball.2 hz) (hcY z rfl rfl)

/-! ### The pieces of the action -/

section Pieces
variable {G : Gauge} {R : PathData G} {cl : Clip} {p : BudgetPoint} {σ A Λ β : ℝ}

theorem spot_bd (h : Weak R σ A Λ) (x : Site n) : Bd (spot R cl p β x) := by
  refine ⟨spot_meas h x, ?_⟩
  have h1 : ∀ j, ∃ K, ∀ U : Config G n, |R.baseTerm cl p U (x, j)| ≤ K := by
    intro j
    obtain ⟨K, hK⟩ := (PathData.clip_env (G := G) (c := cl) p ((x, j) : Face (Per n))).cost
    refine ⟨K + (A * 2) ^ 2 / 2, fun U => ?_⟩
    unfold PathData.baseTerm
    refine (abs_add_le _ _).trans (add_le_add (hK U) ?_)
    split_ifs
    · rw [abs_of_nonneg (by positivity)]
      have := pow_le_pow_left₀ (norm_nonneg _) (h.ell_le (x, j) U) 2
      linarith
    · rw [abs_zero]; positivity
  choose K hK using h1
  have h2 : ∀ {k : ℕ} (F : ℕ → Atom G k) {C : ℝ}, SumBudget (fun i ↦ (F i).budget σ) C → ∃ K, ∀ U : Config G n, |PathData.atomSeries F p U x| ≤ K :=
    fun F C hF => (PathData.atom_dominated F p x h.width hF).bound
  obtain ⟨K2, h2'⟩ := h2 R.cubic h.three
  obtain ⟨K3, h3'⟩ := h2 R.quartic h.four
  obtain ⟨K4, h4'⟩ := h2 R.loop h.two
  refine ⟨|β| * ((∑ j, K j) + (K2 + K3)) + K4, fun U => ?_⟩
  unfold spot
  refine (abs_add_le _ _).trans (add_le_add ?_ (h4' U))
  rw [abs_mul]
  refine mul_le_mul_of_nonneg_left ((abs_add_le _ _).trans (add_le_add ?_ ((abs_add_le _ _).trans (add_le_add (h2' U) (h3' U))))) (abs_nonneg _)
  exact (Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum fun j _ => hK j U)

theorem piece_bd (h : Weak R σ A Λ) (i : Signed × Site n) : Bd (piece R cl p β i) :=
  (Bd.const _).mul ((spot_bd h i.2).comp (continuous_pull i.1 0).measurable)
end Pieces

variable {R : PathData (pairGroup C)} {cl : Clip} {p : BudgetPoint} {σ A Λ β : ℝ} {r w q : ℕ}

/-- The site around which a piece reads the field. -/
def ctr (i : Signed × Site n) : Site n := i.1.act i.2

/-- The pieces that meet `Y`. -/
def Ein (Y : Set (Site n)) (r : ℕ) (R : PathData (pairGroup C)) (cl : Clip) (p : BudgetPoint) (β : ℝ) (U : Config (pairGroup C) n) : ℝ :=
  ∑ i ∈ Finset.univ.filter (fun i : Signed × Site n => ¬ Disjoint (ball (ctr i) (r + 8) : Set (Site n)) Y), piece (cut r R) cl p β i U

/-- The pieces that do not meet `Y`. -/
def Eout (Y : Set (Site n)) (r : ℕ) (R : PathData (pairGroup C)) (cl : Clip) (p : BudgetPoint) (β : ℝ) (U : Config (pairGroup C) n) : ℝ :=
  ∑ i ∈ Finset.univ.filter (fun i : Signed × Site n => Disjoint (ball (ctr i) (r + 8) : Set (Site n)) Y), piece (cut r R) cl p β i U

theorem in_out (U : Config (pairGroup C) n) : (cut r R).inChannels cl p β U = Ein Y r R cl p β U + Eout Y r R cl p β U := by
  rw [cut_sum, add_comm]
  exact (Finset.sum_filter_add_sum_filter_not _ _ _).symm

theorem win_Ein (h : Weak R σ A Λ) (hr : 2 ≤ p.threshold * Real.exp (r / cl.relaxation)) (hq : 2 * (r + 8) ≤ q) :
    Win1 (quad n w) (Ein (quad n (w + q)) r R cl p β) where
  bd := Bd.sum _ fun i _ => piece_bd (h.cut r) i
  gauge := fun t U => Finset.sum_congr rfl fun i _ => piece_gauge (h.cut r) i t U
  loc := fun U V hUV => Finset.sum_congr rfl fun i hi => by
    refine piece_local R i hr U V (agrees_mono hUV fun x hx => ?_)
    obtain ⟨z, hz, hz'⟩ := Set.not_disjoint_iff.1 (Finset.mem_filter.1 hi).2
    refine quad_margin hz' ?_
    have h1 : separation (ctr i) z ≤ r + 8 := mem_ball.1 hz
    have h2 : separation (ctr i) x ≤ r + 8 := mem_ball.1 hx
    have h3 := separation_triangle z (ctr i) x
    rw [separation_comm z (ctr i)] at h3
    omega

theorem blind_Eout (h : Weak R σ A Λ) (hr : 2 ≤ p.threshold * Real.exp (r / cl.relaxation)) (hn : 2 * (r + 8) + 1 < (n:ℕ))
    (hcY : ∀ z : Site n, z 0 = c₁ → z 1 = c₂ → z ∈ Y) : Blind Y c₁ c₂ (Eout Y r R cl p β) :=
  Blind.sum _ fun i hi => blind_ball hn (Finset.mem_filter.1 hi).2 hcY (piece_gauge (h.cut r) i) (piece_local R i hr)

theorem bd_Eout (h : Weak R σ A Λ) : Bd (Eout Y r R cl p β) := Bd.sum _ fun i _ => piece_bd (h.cut r) i

/-! ### The large plaquettes -/

variable {X : Set (Site n)} {t ts c : ℝ}

/-- The sites of the large plaquettes that are not in `X`. -/
def flagsOut (t : ℝ) (X : Set (Site n)) (U : Config (pairGroup C) n) : Support n :=
  Finset.univ.filter fun x => ∃ f : Face (Per n), x ∈ touched f ∧ ¬ (touched f : Set (Site n)) ⊆ X ∧ t < (pairGroup C).chord (faceValue U f)

theorem flags_small {U : Config (pairGroup C) n} (h : small t X U) : flags t U = flagsOut t X U := by
  ext x
  rw [flags_spec]
  unfold flagsOut
  simp only [Finset.mem_filter, Finset.mem_univ, true_and]
  constructor
  · rintro ⟨f, h1, h2⟩
    exact ⟨f, h1, fun h3 => absurd h2 (not_lt.2 (h f h3)), h2⟩
  · rintro ⟨f, h1, _, h2⟩
    exact ⟨f, h1, h2⟩

theorem blind_flags (hn : 9 < (n:ℕ)) (hq : 8 ≤ q) (hcY : ∀ z : Site n, z 0 = c₁ → z 1 = c₂ → z ∈ quad n (w + q)) :
    Blind (quad n (w + q)) c₁ c₂ (flagsOut (C := C) t (quad n w)) := by
  have h1 : ∀ f : {f : Face (Per n) // ¬ (touched f : Set (Site n)) ⊆ quad n w},
      Blind (quad n (w + q)) c₁ c₂ fun U : Config (pairGroup C) n => (pairGroup C).chord (faceValue U f.1) := by
    rintro ⟨f, hf⟩
    refine blind_ball (ρ := 4) (y := f.1) (by omega) ?_ hcY (fun g U => ?_) fun U V hUV => ?_
    · rw [Set.disjoint_left]
      intro z hz hz'
      refine hf fun x hx => quad_margin hz' ?_
      have a1 : separation f.1 z ≤ 4 := mem_ball.1 hz
      have a2 := touched_sep (q := f) hx
      have a3 := separation_triangle z f.1 x
      rw [separation_comm z f.1] at a3
      omega
    · show (pairGroup C).chord (faceValue (Lattice.gauge g U) f) = _
      rw [face_gauge, (pairGroup C).chord_conj]
    · show (pairGroup C).chord (faceValue U f) = (pairGroup C).chord (faceValue V f)
      rw [show faceValue U f = faceValue V f from face_local f U V hUV]
  have h2 := (Blind.pi h1).comp fun (F : {f : Face (Per n) // ¬ (touched f : Set (Site n)) ⊆ quad n w} → ℝ) =>
    (Finset.univ.filter fun x => ∃ (f : Face (Per n)) (hf : ¬ (touched f : Set (Site n)) ⊆ quad n w), x ∈ touched f ∧ t < F ⟨f, hf⟩ : Support n)
  have h3 : (flagsOut (C := C) t (quad n w)) = fun U => (Finset.univ.filter fun x => ∃ (f : Face (Per n)) (hf : ¬ (touched f : Set (Site n)) ⊆ quad n w),
      x ∈ touched f ∧ t < (pairGroup C).chord (faceValue U f) : Support n) := by
    funext U
    unfold flagsOut
    ext x
    simp only [Finset.mem_filter, Finset.mem_univ, true_and]
    constructor
    · rintro ⟨f, a, b, c⟩; exact ⟨f, b, a, c⟩
    · rintro ⟨f, b, a, c⟩; exact ⟨f, a, b, c⟩
  rw [h3]; exact h2

theorem flagsOut_meas (T : Support n) : MeasurableSet {U : Config (pairGroup C) n | flagsOut t X U = T} := by
  have h : ∀ x : Site n, MeasurableSet {U : Config (pairGroup C) n | x ∈ flagsOut t X U} := by
    intro x
    have e : {U : Config (pairGroup C) n | x ∈ flagsOut t X U} = ⋃ f : Face (Per n), {U | x ∈ touched f ∧ ¬ (touched f : Set (Site n)) ⊆ X ∧
        t < (pairGroup C).chord (faceValue U f)} := by
      ext U; unfold flagsOut; simp only [mem_setOf_eq, Finset.mem_filter, Finset.mem_univ, true_and, mem_iUnion]
    rw [e]
    refine MeasurableSet.iUnion fun f => ?_
    by_cases h1 : x ∈ touched f ∧ ¬ (touched f : Set (Site n)) ⊆ X
    · have h3 : Continuous fun U : Config (pairGroup C) n => (pairGroup C).chord (faceValue U f) := by unfold faceValue; fun_prop
      have e2 : {U : Config (pairGroup C) n | x ∈ touched f ∧ ¬ (touched f : Set (Site n)) ⊆ X ∧ t < (pairGroup C).chord (faceValue U f)} =
          {U | t < (pairGroup C).chord (faceValue U f)} := by
        ext U; exact ⟨fun h => h.2.2, fun h => ⟨h1.1, h1.2, h⟩⟩
      rw [e2]; exact measurableSet_lt measurable_const h3.measurable
    · have e2 : {U : Config (pairGroup C) n | x ∈ touched f ∧ ¬ (touched f : Set (Site n)) ⊆ X ∧ t < (pairGroup C).chord (faceValue U f)} = ∅ := by
        ext U; simp only [mem_setOf_eq, mem_empty_iff_false, iff_false]; exact fun h => h1 ⟨h.1, h.2.1⟩
      rw [e2]; exact MeasurableSet.empty
  rw [show {U : Config (pairGroup C) n | flagsOut t X U = T} = ⋂ x : Site n, if x ∈ T then {U | x ∈ flagsOut t X U} else {U | x ∈ flagsOut t X U}ᶜ by
    ext U
    simp only [mem_setOf_eq, Finset.ext_iff, mem_iInter]
    apply forall_congr'; intro i; split <;> simp [*]]
  refine MeasurableSet.iInter fun x => ?_
  split_ifs
  · exact h x
  · exact (h x).compl

theorem flagsOut_bd (g : Support n → ℝ) : Bd fun U : Config (pairGroup C) n => g (flagsOut t X U) := by
  have e : (fun U : Config (pairGroup C) n => g (flagsOut t X U)) = fun U => ∑ T : Support n, {U | flagsOut t X U = T}.indicator (fun _ => g T) U := by
    funext U
    rw [Finset.sum_eq_single (flagsOut t X U)]
    · rw [indicator_of_mem (by exact rfl)]
    · intro T _ hT; exact indicator_of_notMem (fun h => hT (by exact h.symm)) _
    · intro h; exact absurd (Finset.mem_univ _) h
  rw [e]
  refine Bd.sum _ fun T _ => ⟨measurable_const.indicator (flagsOut_meas T), |g T|, fun U => ?_⟩
  by_cases h : U ∈ {U : Config (pairGroup C) n | flagsOut t X U = T}
  · rw [indicator_of_mem h]
  · rw [indicator_of_notMem h, abs_zero]; exact abs_nonneg _

/-! ### The exchange -/

/-- The density with the short action and any function of the sites of the large plaquettes. -/
def dens (r : ℕ) (R : PathData (pairGroup C)) (cl : Clip) (p : BudgetPoint) (β : ℝ) (g : Support n → ℝ) (U : Config (pairGroup C) n) : ℝ :=
  Real.exp (-(cut r R).inChannels cl p β U) * g (flags p.threshold U)

variable {Γ : Finset (Edge (Site n))}

theorem dens_split (g : Support n → ℝ) (H : Config (pairGroup C) n → ℝ) {U : Config (pairGroup C) n} (h : small p.threshold X U) :
    H U * dens r R cl p β g U = Real.exp (-Ein Y r R cl p β U) * (H U * (Real.exp (-Eout Y r R cl p β U) * g (flagsOut p.threshold X U))) := by
  unfold dens
  rw [in_out (Y := Y), flags_small h, neg_add, Real.exp_add]; ring

/-- **The exchange for the density.** -/
theorem exchange_dens [Nonempty Γ] (hR : Weak R σ A Λ) (hr : 2 ≤ p.threshold * Real.exp (r / cl.relaxation)) (hq : 2 * (r + 8) ≤ q)
    (hn : 2 * (r + 8) + 1 < (n:ℕ)) (hcY : ∀ z : Site n, z 0 = c₁ → z 1 = c₂ → z ∈ quad n (w + q))
    (hL : Line (quad n w) (quad n (w + q)) Γ c₁ c₂) (hc : 0 ≤ c) (hts : ts ≤ p.threshold)
    (h1 : Const (C := C) p.threshold ts (quad n w) (quad n (w + q)) Γ (Ein (quad n (w + q)) r R cl p β))
    (h2 : Below (C := C) c p.threshold ts (quad n w) (quad n (w + q)) Γ (Ein (quad n (w + q)) r R cl p β))
    (g : Support n → ℝ) {H : Config (pairGroup C) n → ℝ} (hH : Bd H) (hB : Blind (quad n (w + q)) c₁ c₂ H) (B : C → ZMod 2) :
    ∫ u, obs c p.threshold ts (quad n w) (quad n (w + q)) Γ (Ein (quad n (w + q)) r R cl p β) (Conf (std n (pat B)) u) *
        (H (Conf (std n (pat B)) u) * dens r R cl p β g (Conf (std n (pat B)) u)) ∂nus C n =
      c * ((Fintype.card C : ℝ)⁻¹ * ∑ k, ∫ u, ind ts (quad n w) (Conf (std n (pat (plus B k))) u) *
        (H (Conf (std n (pat (plus B k))) u) * dens r R cl p β g (Conf (std n (pat (plus B k))) u)) ∂nus C n) := by
  have hE := win_Ein (n := n) (w := w) (β := β) hR hr hq
  have hΨ : Bd fun U : Config (pairGroup C) n => H U * (Real.exp (-Eout (quad n (w + q)) r R cl p β U) * g (flagsOut p.threshold (quad n w) U)) :=
    hH.mul ((exp_bd (bd_Eout hR)).mul (flagsOut_bd g))
  have hBl : Blind (quad n (w + q)) c₁ c₂ fun U : Config (pairGroup C) n =>
      H U * (Real.exp (-Eout (quad n (w + q)) r R cl p β U) * g (flagsOut p.threshold (quad n w) U)) :=
    hB.mul (((blind_Eout hR hr hn hcY).comp fun z => Real.exp (-z)).mul ((blind_flags (by omega) (by omega) hcY).comp g))
  have h3 := exchange_obs hL hE hc h1 h2 hΨ hBl B
  have a1 : ∀ U : Config (pairGroup C) n, obs c p.threshold ts (quad n w) (quad n (w + q)) Γ (Ein (quad n (w + q)) r R cl p β) U *
      (H U * dens r R cl p β g U) = obs c p.threshold ts (quad n w) (quad n (w + q)) Γ (Ein (quad n (w + q)) r R cl p β) U *
      (Real.exp (-Ein (quad n (w + q)) r R cl p β U) * (H U * (Real.exp (-Eout (quad n (w + q)) r R cl p β U) * g (flagsOut p.threshold (quad n w) U)))) := by
    intro U
    by_cases h : small p.threshold (quad n w) U
    · rw [dens_split g H h]
    · have : obs c p.threshold ts (quad n w) (quad n (w + q)) Γ (Ein (quad n (w + q)) r R cl p β) U = 0 := by
        unfold obs ind; rw [if_neg h]; simp
      rw [this, zero_mul, zero_mul]
  have a2 : ∀ U : Config (pairGroup C) n, ind ts (quad n w) U * (H U * dens r R cl p β g U) = ind ts (quad n w) U *
      (Real.exp (-Ein (quad n (w + q)) r R cl p β U) * (H U * (Real.exp (-Eout (quad n (w + q)) r R cl p β U) * g (flagsOut p.threshold (quad n w) U)))) := by
    intro U
    by_cases h : small ts (quad n w) U
    · rw [dens_split (Y := quad n (w + q)) g H (fun f hf => (h f hf).trans hts)]
    · unfold ind; rw [if_neg h, zero_mul, zero_mul]
  simp only [a1, a2]
  exact h3
end YMR110sd
#print axioms YMR110sd.exchange_dens
