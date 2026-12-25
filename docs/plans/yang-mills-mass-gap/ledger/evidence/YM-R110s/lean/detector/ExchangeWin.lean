import WindowObs
/-!
# YM-R110sd, Section 4: the exchange for the function `Φ` of the window

* `Blind`: a function that does not see the line of signs and the moves in the inner window; `blind_of`: the gauge invariant local
  functions away from the plaquette at the end of the line are of this kind.
* `Line`: the window `X`, its inner part `Y` and the part `Γ` of the line of signs in `X` outside `Y`.
* **`exchange_obs`**: `∫ Φ e^{-E} Ψ` in the sector `B` is `c` times the mean over the copies `k` of `∫ T e^{-E} Ψ` in the sector `B + 1_k`.

Two facts about the window enter as hypotheses: a mark that is not constant along the line gives the weight 0 (`Const`), and
`c * zz w (one copy marked) ≤ zz y` (`Below`, Lemma 2 of the note).
-/
set_option autoImplicit false
set_option maxHeartbeats 400000
set_option linter.unusedSectionVars false
noncomputable section
namespace YMR110sd
open YM YM.RG YM.Lattice YM.Wilson YM.Pairs MeasureTheory Set Function
open YM.Sheets (Q cen cen_zero cen_add cen_comm two_cases)
open YM.Flats (std)
open YMR110x (haar)
open scoped BigOperators Classical

variable {C : Type} [AddCommGroup C] [Fintype C] [DecidableEq C] {n : Side}

/-! ### Functions that do not see the line -/

/-- `H` does not see the line and the moves. -/
structure Blind {α : Type*} (Y : Set (Site n)) (c₁ c₂ : Per n) (H : Config (pairGroup C) n → α) : Prop where
  line : ∀ (A : C → ZMod 2) (k : C) (u : Edge (Site n) → C → Q),
    H (Conf (std n (pat A)) (turn k (lam c₁ c₂) u)) = H (Conf (std n (pat (plus A k))) u)
  moves : ∀ (v : Edge (Site n) → C → Q) (U : Config (pairGroup C) n), H (move Y v U) = H U

variable {Y : Set (Site n)} {c₁ c₂ : Per n}

theorem Blind.comp {α β : Type*} {H : Config (pairGroup C) n → α} (h : Blind Y c₁ c₂ H) (g : α → β) : Blind Y c₁ c₂ fun U => g (H U) :=
  ⟨fun A k u => congrArg g (h.line A k u), fun v U => congrArg g (h.moves v U)⟩

theorem Blind.pi {ι : Type*} {α : ι → Type*} {H : ∀ i, Config (pairGroup C) n → α i} (h : ∀ i, Blind Y c₁ c₂ (H i)) :
    Blind Y c₁ c₂ fun U i => H i U :=
  ⟨fun A k u => funext fun i => (h i).line A k u, fun v U => funext fun i => (h i).moves v U⟩

theorem Blind.mul {H H' : Config (pairGroup C) n → ℝ} (h : Blind Y c₁ c₂ H) (h' : Blind Y c₁ c₂ H') : Blind Y c₁ c₂ fun U => H U * H' U :=
  ⟨fun A k u => congrArg₂ (· * ·) (h.line A k u) (h'.line A k u), fun v U => congrArg₂ (· * ·) (h.moves v U) (h'.moves v U)⟩

theorem Blind.sum {ι : Type*} (s : Finset ι) {H : ι → Config (pairGroup C) n → ℝ} (h : ∀ i ∈ s, Blind Y c₁ c₂ (H i)) :
    Blind Y c₁ c₂ fun U => ∑ i ∈ s, H i U :=
  ⟨fun A k u => Finset.sum_congr rfl fun i hi => (h i hi).line A k u, fun v U => Finset.sum_congr rfl fun i hi => (h i hi).moves v U⟩

theorem Blind.prod {ι : Type*} (s : Finset ι) {H : ι → Config (pairGroup C) n → ℝ} (h : ∀ i ∈ s, Blind Y c₁ c₂ (H i)) :
    Blind Y c₁ c₂ fun U => ∏ i ∈ s, H i U :=
  ⟨fun A k u => Finset.prod_congr rfl fun i hi => (h i hi).line A k u, fun v U => Finset.prod_congr rfl fun i hi => (h i hi).moves v U⟩

/-- A gauge invariant function of a rectangle without the end of the line and without links of the inner window. -/
theorem blind_of {α : Type*} {f : Config (pairGroup C) n → α} {D : Set (Site n)} (hg : GaugeInvariant f) (hl : LocalOn D f)
    {a₁ a₂ : Per n} {l₁ l₂ : ℕ} (hD : D ⊆ rect a₁ l₁ a₂ l₂) (h1 : l₁ + 1 < n) (h2 : l₂ + 1 < n)
    (hc : (c₁ - a₁).val + 1 ≤ l₁ → l₂ ≤ (c₂ - a₂).val) (hY : ∀ e, inL D e → ¬ inL Y e) : Blind Y c₁ c₂ f :=
  ⟨fun A k u => blind hg (fun U V h => hl U V (agrees_mono h hD)) h1 h2 hc A k u, fun v U => hl _ _ fun e a b => by
    unfold move; rw [if_neg (hY e ⟨a, b⟩)]⟩

/-! ### The window with the line -/

/-- The window `X`, its inner part `Y`, and the part `Γ` of the line in `X` outside `Y`. -/
structure Line (X Y : Set (Site n)) (Γ : Finset (Edge (Site n))) (c₁ c₂ : Per n) : Prop where
  edge : ∀ x ∈ X, x 0 ≠ -1 ∧ x 1 ≠ -1
  gam : ∀ e, e ∈ Γ ↔ inL X e ∧ ¬ inL Y e ∧ lam c₁ c₂ e = 1

variable {X : Set (Site n)} {Γ : Finset (Edge (Site n))}

theorem plus_plus (B : C → ZMod 2) (k : C) : plus (plus B k) k = B := by
  funext c; unfold plus; rw [add_assoc, two, add_zero]

/-- On the window the line is a mark on `Γ` and a move in the inner window. -/
theorem line_window (h : Line X Y Γ c₁ c₂) (B : C → ZMod 2) (k : C) (u : Edge (Site n) → C → Q) :
    Agrees X (Conf (std n (pat (plus B k))) (turn k (lam c₁ c₂) u))
      (move Y (fun e c => cen (lam c₁ c₂ e * dk k c)) (mark Γ (fun _ => k) (Conf (std n (pat B)) u))) := by
  intro e h1 h2
  have hs := same_std (plus B k) B e (h.edge _ h1).1 (h.edge _ h1).2
  unfold move mark Conf turn
  rw [hs]
  by_cases hY : inL Y e
  · have hG : e ∉ Γ := fun hG => ((h.gam e).1 hG).2.1 hY
    rw [if_pos hY, dif_neg hG, Phi_one_mul]
  · rw [if_neg hY]
    by_cases hG : e ∈ Γ
    · rw [dif_pos hG, Phi_one_mul, ((h.gam e).1 hG).2.2]
      simp only [one_mul]; rfl
    · have h0 : lam c₁ c₂ e = 0 := (two_cases _).resolve_right fun h3 => hG ((h.gam e).2 ⟨⟨h1, h2⟩, hY, h3⟩)
      rw [dif_neg hG, h0]
      simp only [zero_mul, cen_zero, one_mul]

theorem turn_mp (k : C) (σ : Edge (Site n) → ZMod 2) : MeasurePreserving (turn k σ) (nus C n) (nus C n) := by
  unfold nus
  refine measurePreserving_pi (fun _ => nu C) (fun _ => nu C) (f := fun e u c => cen (σ e * dk k c) * u c) fun e => ?_
  exact measurePreserving_pi (fun _ => haar) (fun _ => haar) (f := fun c u => cen (σ e * dk k c) * u) fun c => measurePreserving_mul_left haar _

theorem turn_mv (k : C) (σ : Edge (Site n) → ZMod 2) (v u : Edge (Site n) → C → Q) : turn k σ (mv Y v u) = mv Y v (turn k σ u) := by
  funext e c
  unfold turn mv
  split_ifs
  · change cen _ * (v e c * u e c) = v e c * (cen _ * u e c)
    rw [← mul_assoc, cen_comm, mul_assoc]
  · rfl

/-- The mean of the weight with one marked copy, as a mean over the moves of the field with the line. -/
theorem zz_line (h : Line X Y Γ c₁ c₂) {f : Config (pairGroup C) n → ℝ} (hf : Measurable f) (hl : LocalOn X f) (B : C → ZMod 2) (k : C)
    (u : Edge (Site n) → C → Q) :
    zz Y f (mark Γ (fun _ => k) (Conf (std n (pat B)) u)) =
      avg (nus C n) (mv Y) (fun u => f (Conf (std n (pat (plus B k))) (turn k (lam c₁ c₂) u))) u := by
  rw [← zz_move hf (fun e c => cen (lam c₁ c₂ e * dk k c)), ← zz_local hl _ _ (line_window h B k u), zz_Conf]
  unfold avg
  simp only [turn_mv]

variable {c t ts : ℝ} {E : Config (pairGroup C) n → ℝ}

/-- A mark that is not constant gives the weight 0. -/
def Const (t ts : ℝ) (X Y : Set (Site n)) (Γ : Finset (Edge (Site n))) (E : Config (pairGroup C) n → ℝ) : Prop :=
  ∀ (B : C → ZMod 2) (u : Edge (Site n) → C → Q) (s : Γ → C), small t X (Conf (std n (pat B)) u) → (∀ k, s ≠ fun _ => k) →
    zz Y (wt ts X E) (mark Γ s (Conf (std n (pat B)) u)) = 0

/-- Lemma 2 of the note. -/
def Below (c t ts : ℝ) (X Y : Set (Site n)) (Γ : Finset (Edge (Site n))) (E : Config (pairGroup C) n → ℝ) : Prop :=
  ∀ (B : C → ZMod 2) (k : C) (u : Edge (Site n) → C → Q),
    c * zz Y (wt ts X E) (mark Γ (fun _ => k) (Conf (std n (pat B)) u)) ≤ zz Y (wt t X E) (Conf (std n (pat B)) u)

theorem const_sum [Nonempty Γ] (F : (Γ → C) → ℝ) (h : ∀ s, (∀ k, s ≠ fun _ => k) → F s = 0) : ∑ s, F s = ∑ k : C, F fun _ => k := by
  have hi : Function.Injective fun (k : C) (_ : Γ) => k := fun a b hab => congrFun hab (Classical.arbitrary Γ)
  rw [← Finset.sum_image (f := F) (s := Finset.univ) (g := fun (k : C) (_ : Γ) => k) fun a _ b _ hab => hi hab]
  symm
  refine Finset.sum_subset (Finset.subset_univ _) fun s _ hs => h s fun k hk => hs ?_
  exact Finset.mem_image.2 ⟨k, Finset.mem_univ _, hk.symm⟩

/-- The mean over the moves does not change if the field is moved. -/
theorem avg_move {F : (Edge (Site n) → C → Q) → ℝ} (hF : Measurable F) (v u : Edge (Site n) → C → Q) :
    avg (nus C n) (mv Y) F (mv Y v u) = avg (nus C n) (mv Y) F u := by
  unfold avg
  have e7 : ∀ v' : Edge (Site n) → C → Q, mv Y v' (mv Y v u) = mv Y (fun e c => v' e c * v e c) u := fun v' => by
    funext e c; unfold mv; split_ifs
    · change _ * (_ * _) = _; rw [← mul_assoc]
    · rfl
  simp only [e7]
  exact comp_mp (right_mp v) (F := fun v' => F (mv Y v' u)) (hF.comp ((mv_cont Y).measurable.comp measurable_prodMk_right))

/-- The change of variables for one copy: the line becomes the sign of the sector. -/
theorem line_term (hE : Win1 X E) {Ψ : Config (pairGroup C) n → ℝ} (hΨ : Bd Ψ) (hB : Blind Y c₁ c₂ Ψ) (B : C → ZMod 2) (k : C) :
    ∫ u, wt ts X E (Conf (std n (pat (plus B k))) (turn k (lam c₁ c₂) u)) * Ψ (Conf (std n (pat B)) u) ∂nus C n =
      ∫ u, ind ts X (Conf (std n (pat (plus B k))) u) *
        (Real.exp (-E (Conf (std n (pat (plus B k))) u)) * Ψ (Conf (std n (pat (plus B k))) u)) ∂nus C n := by
  have hx : Measurable (Conf (std n (pat (plus B k)))) := (Conf_cont _).measurable
  have e5 : ∀ u, wt ts X E (Conf (std n (pat (plus B k))) (turn k (lam c₁ c₂) u)) * Ψ (Conf (std n (pat B)) u) =
      wt ts X E (Conf (std n (pat (plus B k))) (turn k (lam c₁ c₂) u)) * Ψ (Conf (std n (pat (plus B k))) (turn k (lam c₁ c₂) u)) := fun u => by
    have e6 := hB.line (plus B k) k u
    rw [plus_plus] at e6
    rw [e6]
  have e8 : ∀ u, ind ts X (Conf (std n (pat (plus B k))) u) *
      (Real.exp (-E (Conf (std n (pat (plus B k))) u)) * Ψ (Conf (std n (pat (plus B k))) u)) =
      wt ts X E (Conf (std n (pat (plus B k))) u) * Ψ (Conf (std n (pat (plus B k))) u) := fun u => by
    unfold wt; rw [mul_assoc]
  rw [integral_congr_ae (Filter.Eventually.of_forall e5), integral_congr_ae (Filter.Eventually.of_forall e8)]
  exact comp_mp (turn_mp k (lam c₁ c₂)) (F := fun u => wt ts X E (Conf (std n (pat (plus B k))) u) * Ψ (Conf (std n (pat (plus B k))) u))
    (((wt_bd hE).meas.comp hx).mul (hΨ.meas.comp hx))

/-- **The exchange for the function of the window.** -/
theorem exchange_obs [Nonempty Γ] (hL : Line X Y Γ c₁ c₂) (hE : Win1 X E) (hc : 0 ≤ c) (h1 : Const t ts X Y Γ E) (h2 : Below c t ts X Y Γ E)
    {Ψ : Config (pairGroup C) n → ℝ} (hΨ : Bd Ψ) (hB : Blind Y c₁ c₂ Ψ) (B : C → ZMod 2) :
    ∫ u, obs c t ts X Y Γ E (Conf (std n (pat B)) u) * (Real.exp (-E (Conf (std n (pat B)) u)) * Ψ (Conf (std n (pat B)) u)) ∂nus C n =
      c * ((Fintype.card C : ℝ)⁻¹ * ∑ k, ∫ u, ind ts X (Conf (std n (pat (plus B k))) u) *
        (Real.exp (-E (Conf (std n (pat (plus B k))) u)) * Ψ (Conf (std n (pat (plus B k))) u)) ∂nus C n) := by
  obtain ⟨K, hK⟩ : ∃ K : ℝ, K = (Fintype.card C : ℝ)⁻¹ := ⟨_, rfl⟩
  have K0 : 0 ≤ K := by rw [hK]; positivity
  have hx : ∀ x : Links (Per n) (Lab C), Measurable (Conf x) := fun x => (Conf_cont x).measurable
  obtain ⟨w, hwd⟩ : ∃ w : C → (Edge (Site n) → C → Q) → ℝ,
      w = fun k u => wt ts X E (Conf (std n (pat (plus B k))) (turn k (lam c₁ c₂) u)) := ⟨_, rfl⟩
  obtain ⟨y, hyd⟩ : ∃ y : (Edge (Site n) → C → Q) → ℝ, y = fun u => wt t X E (Conf (std n (pat B)) u) := ⟨_, rfl⟩
  have hw : ∀ k, Bd (w k) := fun k => by rw [hwd]; exact (wt_bd hE).comp ((hx _).comp (turn_mp k _).measurable)
  have hw' : Bd fun u => K * ∑ k, w k u := (Bd.const K).mul (Bd.sum _ fun k _ => hw k)
  have hy : Bd y := by rw [hyd]; exact (wt_bd hE).comp (hx _)
  have ha : ∀ u, avg (nus C n) (mv Y) (fun u => K * ∑ k, w k u) u = K * ∑ k, avg (nus C n) (mv Y) (w k) u := by
    intro u
    unfold avg
    rw [integral_const_mul, integral_finsetSum]
    exact fun k _ => ((hw k).comp ((mv_cont Y).measurable.comp measurable_prodMk_right)).integrable _
  have hz : ∀ k u, avg (nus C n) (mv Y) (w k) u = zz Y (wt ts X E) (mark Γ (fun _ => k) (Conf (std n (pat B)) u)) := fun k u => by
    rw [hwd]; exact (zz_line hL (wt_bd hE).meas (wt_local hE) B k u).symm
  have hzy : ∀ u, avg (nus C n) (mv Y) y u = zz Y (wt t X E) (Conf (std n (pat B)) u) := fun u => by rw [hyd]; exact (zz_Conf _ _).symm
  have hle : ∀ u, c * avg (nus C n) (mv Y) (fun u => K * ∑ k, w k u) u ≤ avg (nus C n) (mv Y) y u := by
    intro u
    rw [ha, hzy, Finset.mul_sum, Finset.mul_sum]
    calc ∑ k, c * (K * avg (nus C n) (mv Y) (w k) u) ≤ ∑ _k : C, K * zz Y (wt t X E) (Conf (std n (pat B)) u) :=
          Finset.sum_le_sum fun k _ => by
            rw [hz, show ∀ a b d : ℝ, a * (b * d) = b * (a * d) from fun a b d => by ring]
            exact mul_le_mul_of_nonneg_left (h2 B k u) K0
      _ = zz Y (wt t X E) (Conf (std n (pat B)) u) := by
          rw [Finset.sum_const, Finset.card_univ, nsmul_eq_mul, hK, ← mul_assoc, mul_inv_cancel₀ (Nat.cast_ne_zero.2 Fintype.card_ne_zero), one_mul]
  have w1 : ∀ k u, 0 ≤ w k u := fun k u => by rw [hwd]; exact wt_nonneg _
  have y1 : ∀ u, 0 ≤ y u := fun u => by rw [hyd]; exact wt_nonneg _
  have w0 : ∀ u, 0 ≤ K * ∑ k, w k u := fun u => mul_nonneg K0 (Finset.sum_nonneg fun k _ => w1 k u)
  -- the function of the window in these terms
  have hobs : ∀ u, obs c t ts X Y Γ E (Conf (std n (pat B)) u) * Real.exp (-E (Conf (std n (pat B)) u)) =
      c * avg (nus C n) (mv Y) (fun u => K * ∑ k, w k u) u / avg (nus C n) (mv Y) y u * y u := by
    intro u
    by_cases hs : small t X (Conf (std n (pat B)) u)
    · have e1 : ind t X (Conf (std n (pat B)) u) = 1 := if_pos hs
      have e2 : zm Y Γ (wt ts X E) (Conf (std n (pat B)) u) = avg (nus C n) (mv Y) (fun u => K * ∑ k, w k u) u := by
        unfold zm
        rw [const_sum _ fun s hs' => h1 B u s hs hs', ha, ← hK]
        exact congrArg (K * ·) (Finset.sum_congr rfl fun k _ => (hz k u).symm)
      have e3 : y u = Real.exp (-E (Conf (std n (pat B)) u)) := by
        rw [hyd]; change ind t X _ * _ = _; rw [e1, one_mul]
      unfold obs
      rw [e1, e2, mul_one, ← hzy, e3, min_eq_right]
      exact div_le_one_of_le₀ (hle u) (integral_nonneg fun v => y1 _)
    · have e1 : ind t X (Conf (std n (pat B)) u) = 0 := if_neg hs
      have e3 : y u = 0 := by rw [hyd]; change ind t X _ * _ = _; rw [e1, zero_mul]
      unfold obs
      rw [e1, e3]; simp
  have iw : ∀ v u, avg (nus C n) (mv Y) (fun u => K * ∑ k, w k u) (mv Y v u) = avg (nus C n) (mv Y) (fun u => K * ∑ k, w k u) u :=
    fun v u => avg_move hw'.meas v u
  have iy : ∀ v u, avg (nus C n) (mv Y) y (mv Y v u) = avg (nus C n) (mv Y) y u := fun v u => avg_move hy.meas v u
  have iΨ : ∀ v u, Ψ (Conf (std n (pat B)) (mv Y v u)) = Ψ (Conf (std n (pat B)) u) := fun v u => by rw [← move_Conf, hB.moves]
  have hE' := exchange (ν := nus C n) (μ := nus C n) (a := mv Y) (mv_cont Y).measurable (mv_mp Y) hw' hy
    (hΨ.comp (hx (std n (pat B)))) iw iy iΨ w0 hc hle
  have hΨ' : ∀ k, Integrable (fun u => w k u * Ψ (Conf (std n (pat B)) u)) (nus C n) := fun k =>
    ((hw k).mul (hΨ.comp (hx (std n (pat B))))).integrable _
  have f1 : ∫ u, obs c t ts X Y Γ E (Conf (std n (pat B)) u) * (Real.exp (-E (Conf (std n (pat B)) u)) * Ψ (Conf (std n (pat B)) u)) ∂nus C n =
      ∫ u, c * avg (nus C n) (mv Y) (fun u => K * ∑ k, w k u) u / avg (nus C n) (mv Y) y u * y u * Ψ (Conf (std n (pat B)) u) ∂nus C n :=
    integral_congr_ae (Filter.Eventually.of_forall fun u => by
      show obs c t ts X Y Γ E (Conf (std n (pat B)) u) * (Real.exp (-E (Conf (std n (pat B)) u)) * Ψ (Conf (std n (pat B)) u)) = _
      rw [← mul_assoc, hobs])
  have f2 : ∫ u, (K * ∑ k, w k u) * Ψ (Conf (std n (pat B)) u) ∂nus C n = K * ∑ k, ∫ u, w k u * Ψ (Conf (std n (pat B)) u) ∂nus C n := by
    have e4 : ∀ u, (K * ∑ k, w k u) * Ψ (Conf (std n (pat B)) u) = K * ∑ k, w k u * Ψ (Conf (std n (pat B)) u) := fun u => by
      rw [mul_assoc, Finset.sum_mul]
    rw [integral_congr_ae (Filter.Eventually.of_forall e4), integral_const_mul, integral_finsetSum _ fun k _ => hΨ' k]
  have f3 : ∀ k, ∫ u, w k u * Ψ (Conf (std n (pat B)) u) ∂nus C n = ∫ u, ind ts X (Conf (std n (pat (plus B k))) u) *
      (Real.exp (-E (Conf (std n (pat (plus B k))) u)) * Ψ (Conf (std n (pat (plus B k))) u)) ∂nus C n := fun k => by
    rw [hwd]; exact line_term hE hΨ hB B k
  refine f1.trans (hE'.trans ?_)
  rw [f2, ← hK]
  exact congrArg (fun s => c * (K * s)) (Finset.sum_congr rfl fun k _ => f3 k)
end YMR110sd
#print axioms YMR110sd.exchange_obs
