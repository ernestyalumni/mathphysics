import SignLine
import Exchange
import Average
import YM.RG.Masks
import YM.RG.Measurable
/-!
# YM-R110sd, Section 4: the two functions of the window

`X` is the window, `Y ⊆ X` its inner part, `Γ` a set of links (the part of the line of signs in `X` outside `Y`), `E` the part of the
action that reads links of `Y`.  `move Y v U` multiplies the links of `U` in `Y` from the left by elements `v` of the identity component.

* `ind t X`: 1 if the plaquettes in `X` have chords at most `t`, else 0.  The function `T` of the detector is `ind ts X`.
* `zz Y f U`: the mean of `f (move Y v U)` over `v`.
* `obs`: the function `Φ` of the detector,
  `min 1 (c * ind t X U * (mean over the copies `s e` of `zz Y w (mark Γ s U)`) / zz Y y U)`, `w = ind ts X * exp (-E)`, `y = ind t X * exp (-E)`.

**`obs_mem`**, **`obs_meas`**, **`obs_gauge`**, **`obs_local`** (and `ind_…`): values in `[0,1]`, measurable, invariant under the whole
gauge group (which permutes the copies), and they read only the links with both ends in `X`.
-/
set_option autoImplicit false
set_option maxHeartbeats 400000
set_option linter.unusedSectionVars false
noncomputable section
namespace YMR110sd
open YM YM.RG YM.Lattice YM.Wilson YM.Pairs MeasureTheory Set Function
open YM.Sheets (Q cen cen_zero cen_add cen_comm)
open YM.Flats (std)
open YMR110x (haar)
open scoped BigOperators Classical

variable {C : Type} [AddCommGroup C] [Fintype C] [DecidableEq C] {n : Side}

/-! ### Conjugation of the identity component -/

/-- The sign `-1` in the copy `k`. -/
def sk (k : C) : C → Q := fun c => cen (dk k c)

theorem Phi_one_mul (v w : C → Q) (y : Lab C) : Phi v 1 * Phi w y = Phi (fun c => v c * w c) y := by
  rw [Phi_mul, one_mul]
  congr 1
  funext c
  unfold star2
  rw [om_one_left, cen_zero, one_mul, one_s, sub_zero]

theorem Phi_mul_one (w v : C → Q) (y : Lab C) : Phi w y * Phi v 1 = Phi (fun c => w c * v (c - y.s)) y := by
  rw [Phi_mul, mul_one]
  congr 1
  funext c
  unfold star2
  rw [om_one_right, cen_zero, one_mul]

theorem perm_mp (d : C) : MeasurePreserving (fun (u : C → Q) (c : C) => u (c + d)) (nu C) (nu C) := by
  unfold nu
  have hm := measurePreserving_piCongrLeft (fun _ : C => haar) (Equiv.addRight d).symm
  convert hm using 1
  funext u k
  change u ((Equiv.addRight d) k) = _
  simp [MeasurableEquiv.piCongrLeft, Equiv.piCongrLeft_apply]

/-- Conjugation by an element of the group: it permutes the copies and conjugates in every copy. -/
theorem Phi_conj (g : (pairGroup C).El) : ∃ (d : C) (φ : (C → Q) → C → Q), MeasurePreserving φ (nu C) (nu C) ∧
    (∀ v, Phi v 1 * g = g * Phi (φ v) 1) ∧ ∀ k, φ (sk k) = sk (k - d) := by
  obtain ⟨y, w, rfl⟩ := Phi_surj g
  refine ⟨y.s, fun v c => (w (c + y.s))⁻¹ * v (c + y.s) * w (c + y.s), ?_, fun v => ?_, fun k => ?_⟩
  · have h2 : MeasurePreserving (fun (u : C → Q) (c : C) => (w (c + y.s))⁻¹ * u c * w (c + y.s)) (nu C) (nu C) :=
      measurePreserving_pi (fun _ => haar) (fun _ => haar) (f := fun c u => (w (c + y.s))⁻¹ * u * w (c + y.s))
        fun c => (measurePreserving_mul_right haar _).comp (measurePreserving_mul_left haar _)
    exact h2.comp (perm_mp y.s)
  · rw [Phi_one_mul, Phi_mul_one]
    congr 1
    funext c
    change v c * w c = w c * ((w (c - y.s + y.s))⁻¹ * v (c - y.s + y.s) * w (c - y.s + y.s))
    rw [sub_add_cancel]; group
  · funext c
    change (w (c + y.s))⁻¹ * cen (dk k (c + y.s)) * w (c + y.s) = cen (dk (k - y.s) c)
    rw [mul_assoc, cen_comm, ← mul_assoc, inv_mul_cancel, one_mul]
    have : dk k (c + y.s) = dk (k - y.s) c := by
      unfold dk
      by_cases h : c + y.s = k
      · rw [if_pos h, if_pos (eq_sub_of_add_eq h)]
      · rw [if_neg h, if_neg fun h1 => h (by rw [h1, sub_add_cancel])]
    rw [this]

/-! ### Moving the links of a set -/

/-- The link `e` has both ends in `S`. -/
def inL (S : Set (Site n)) (e : Edge (Site n)) : Prop := e.1 ∈ S ∧ e.1 + step e.2 ∈ S

def mv (Y : Set (Site n)) (v u : Edge (Site n) → C → Q) : Edge (Site n) → C → Q :=
  fun e => if inL Y e then fun c => v e c * u e c else u e

def move (Y : Set (Site n)) (v : Edge (Site n) → C → Q) (U : Config (pairGroup C) n) : Config (pairGroup C) n :=
  fun e => if inL Y e then Phi (v e) 1 * U e else U e

variable (Y : Set (Site n))

theorem move_Conf (v u : Edge (Site n) → C → Q) (x : Links (Per n) (Lab C)) : move Y v (Conf x u) = Conf x (mv Y v u) := by
  funext e
  unfold move Conf mv
  split_ifs
  · exact Phi_one_mul _ _ _
  · rfl

theorem move_move (v v' : Edge (Site n) → C → Q) (U : Config (pairGroup C) n) :
    move Y v (move Y v' U) = move Y (fun e c => v e c * v' e c) U := by
  funext e
  unfold move
  split_ifs
  · rw [← mul_assoc, Phi_one_mul]
  · rfl

theorem mv_mp (v : Edge (Site n) → C → Q) : MeasurePreserving (mv Y v) (nus C n) (nus C n) := by
  unfold nus
  refine measurePreserving_pi (fun _ => nu C) (fun _ => nu C) (f := fun e u => if inL Y e then fun c => v e c * u c else u) fun e => ?_
  split_ifs
  · exact measurePreserving_pi (fun _ => haar) (fun _ => haar) (f := fun c u => v e c * u) fun c => measurePreserving_mul_left haar _
  · exact MeasurePreserving.id _

theorem right_mp (v' : Edge (Site n) → C → Q) :
    MeasurePreserving (fun (v : Edge (Site n) → C → Q) e c => v e c * v' e c) (nus C n) (nus C n) := by
  unfold nus
  refine measurePreserving_pi (fun _ => nu C) (fun _ => nu C) (f := fun e u c => u c * v' e c) fun e => ?_
  exact measurePreserving_pi (fun _ => haar) (fun _ => haar) (f := fun c u => u * v' e c) fun c => measurePreserving_mul_right haar _

theorem mv_cont : Continuous (uncurry (mv (C := C) Y)) := by
  refine continuous_pi fun e => ?_
  change Continuous fun q : (Edge (Site n) → C → Q) × (Edge (Site n) → C → Q) => (if inL Y e then fun c => q.1 e c * q.2 e c else q.2 e)
  split_ifs <;> fun_prop

theorem move_cont : Continuous (uncurry (move (C := C) Y)) := by
  refine continuous_pi fun e => ?_
  change Continuous fun q : (Edge (Site n) → C → Q) × Config (pairGroup C) n => (if inL Y e then Phi (q.1 e) 1 * q.2 e else q.2 e)
  split_ifs
  · exact ((Phi_cont 1).comp (by fun_prop)).mul (by fun_prop)
  · fun_prop

/-- The mean over the moves. -/
def zz (f : Config (pairGroup C) n → ℝ) (U : Config (pairGroup C) n) : ℝ := ∫ v, f (move Y v U) ∂nus C n

variable {f : Config (pairGroup C) n → ℝ} {Y}

theorem zz_Conf (x : Links (Per n) (Lab C)) (u : Edge (Site n) → C → Q) :
    zz Y f (Conf x u) = avg (nus C n) (mv Y) (fun u => f (Conf x u)) u := by
  unfold zz avg; simp only [move_Conf]

theorem comp_mp {Ω : Type*} [MeasurableSpace Ω] {μ : Measure Ω} {φ : Ω → Ω} (h : MeasurePreserving φ μ μ) {F : Ω → ℝ} (hF : Measurable F) :
    ∫ ω, F (φ ω) ∂μ = ∫ ω, F ω ∂μ := by
  rw [← integral_map h.measurable.aemeasurable hF.aestronglyMeasurable, h.map_eq]

theorem zz_slice (hf : Measurable f) (U : Config (pairGroup C) n) : Measurable fun v => f (move Y v U) :=
  hf.comp ((move_cont Y).measurable.comp measurable_prodMk_right)

theorem zz_move (hf : Measurable f) (v' : Edge (Site n) → C → Q) (U : Config (pairGroup C) n) : zz Y f (move Y v' U) = zz Y f U := by
  unfold zz
  simp only [move_move]
  exact comp_mp (right_mp v') (F := fun v => f (move Y v U)) (zz_slice hf U)

theorem zz_bd (hf : Bd f) : Bd (zz Y f) := by
  obtain ⟨K, hK⟩ := hf.bound
  refine ⟨?_, K, fun U => ?_⟩
  · exact (StronglyMeasurable.integral_prod_left (f := fun v U => f (move Y v U))
      (hf.meas.comp (move_cont Y).measurable).stronglyMeasurable).measurable
  · have h := norm_integral_le_of_norm_le_const (μ := nus C n) (f := fun v => f (move Y v U)) (C := K) (Filter.Eventually.of_forall fun v => hK _)
    rw [probReal_univ, mul_one] at h
    exact h

theorem zz_nonneg (h : ∀ U, 0 ≤ f U) (U : Config (pairGroup C) n) : 0 ≤ zz Y f U := integral_nonneg fun _ => h _

theorem zz_gauge (hf : Measurable f) (hg : GaugeInvariant f) : GaugeInvariant (zz Y f) := by
  intro t U
  choose d φ hφ hc _ using fun e : Edge (Site n) => Phi_conj (t e.1)
  have h1 : ∀ v, move Y v (Lattice.gauge t U) = Lattice.gauge t (move Y (fun e => φ e (v e)) U) := by
    intro v
    funext e
    change (if inL Y e then Phi (v e) 1 * (t e.1 * U e * (t (e.1 + step e.2))⁻¹) else t e.1 * U e * (t (e.1 + step e.2))⁻¹) =
      t e.1 * (if inL Y e then Phi (φ e (v e)) 1 * U e else U e) * (t (e.1 + step e.2))⁻¹
    by_cases h : inL Y e
    · rw [if_pos h, if_pos h, ← mul_assoc, ← mul_assoc, hc]; simp only [mul_assoc]
    · rw [if_neg h, if_neg h]
  unfold zz
  simp only [h1, hg t]
  have h2 : MeasurePreserving (fun (v : Edge (Site n) → C → Q) e => φ e (v e)) (nus C n) (nus C n) :=
    measurePreserving_pi (fun _ => nu C) (fun _ => nu C) hφ
  exact comp_mp h2 (F := fun v => f (move Y v U)) (zz_slice hf U)

theorem zz_local {X : Set (Site n)} (h : LocalOn X f) : LocalOn X (zz Y f) := by
  intro U V hUV
  unfold zz
  congr 1
  funext v
  apply h
  intro e h1 h2
  unfold move
  rw [hUV e h1 h2]

/-! ### Small plaquettes in the window -/

/-- All plaquettes in `X` have chords at most `t`. -/
def small (t : ℝ) (X : Set (Site n)) (U : Config (pairGroup C) n) : Prop :=
  ∀ f : Face (Per n), (touched f : Set (Site n)) ⊆ X → (pairGroup C).chord (faceValue U f) ≤ t

def ind (t : ℝ) (X : Set (Site n)) (U : Config (pairGroup C) n) : ℝ := if small t X U then 1 else 0

variable {t ts c : ℝ} {X : Set (Site n)}

theorem small_gauge (g : Site n → (pairGroup C).El) (U : Config (pairGroup C) n) : small t X (Lattice.gauge g U) ↔ small t X U := by
  unfold small
  simp only [face_gauge, (pairGroup C).chord_conj]

theorem face_reads (q : Face (Per n)) : LocalOn (touched q : Set (Site n)) fun U : Config (pairGroup C) n => faceValue U q := by
  intro U V hUV
  exact travel_local _ _ U V (agrees_mono hUV fun y hy => by
    show y ∈ (touched q : Set (Site n))
    exact List.mem_toFinset.2 hy)

theorem small_congr {U V : Config (pairGroup C) n} (h : Agrees X U V) : small t X U ↔ small t X V := by
  unfold small
  refine forall_congr' fun q => forall_congr' fun hq => ?_
  rw [show faceValue U q = faceValue V q from face_reads q U V (agrees_mono h hq)]

theorem small_meas : MeasurableSet {U : Config (pairGroup C) n | small t X U} := by
  have e : {U : Config (pairGroup C) n | small t X U} =
      ⋂ q : Face (Per n), ⋂ _ : (touched q : Set (Site n)) ⊆ X, {U | (pairGroup C).chord (faceValue U q) ≤ t} := by
    ext U; simp only [small, mem_setOf_eq, mem_iInter]
  rw [e]
  refine MeasurableSet.iInter fun q => MeasurableSet.iInter fun _ => ?_
  have h3 : Continuous fun U : Config (pairGroup C) n => (pairGroup C).chord (faceValue U q) := by unfold faceValue; fun_prop
  exact measurableSet_le h3.measurable measurable_const

theorem ind_meas : Measurable (ind (C := C) t X) := Measurable.ite small_meas measurable_const measurable_const
theorem ind_mem (U : Config (pairGroup C) n) : 0 ≤ ind t X U ∧ ind t X U ≤ 1 := by unfold ind; split_ifs <;> norm_num
theorem ind_gauge : GaugeInvariant (ind (C := C) t X) := fun g U => by unfold ind; simp only [small_gauge]
theorem ind_local : LocalOn X (ind (C := C) t X) := fun U V h => by unfold ind; simp only [small_congr h]
theorem ind_bd : Bd (ind (C := C) t X) := ⟨ind_meas, 1, fun U => by rw [abs_of_nonneg (ind_mem U).1]; exact (ind_mem U).2⟩

/-! ### The marks -/

/-- The sign `-1` in the copy `s e` on the links `e` in `Γ`. -/
def mark (Γ : Finset (Edge (Site n))) (s : Γ → C) (U : Config (pairGroup C) n) : Config (pairGroup C) n :=
  fun e => if h : e ∈ Γ then Phi (sk (s ⟨e, h⟩)) 1 * U e else U e

variable {Γ : Finset (Edge (Site n))}

theorem mark_gauge (g : Site n → (pairGroup C).El) : ∃ π : Equiv.Perm (Γ → C), ∀ s (U : Config (pairGroup C) n),
    mark Γ s (Lattice.gauge g U) = Lattice.gauge g (mark Γ (π s) U) := by
  choose d φ _ hc hk using fun e : Edge (Site n) => Phi_conj (g e.1)
  refine ⟨Equiv.piCongrRight fun e : Γ => Equiv.subRight (d e.1), fun s U => ?_⟩
  funext e
  change (if h : e ∈ Γ then Phi (sk (s ⟨e, h⟩)) 1 * (g e.1 * U e * (g (e.1 + step e.2))⁻¹) else g e.1 * U e * (g (e.1 + step e.2))⁻¹) =
    g e.1 * (if h : e ∈ Γ then Phi (sk (s ⟨e, h⟩ - d e)) 1 * U e else U e) * (g (e.1 + step e.2))⁻¹
  by_cases h : e ∈ Γ
  · rw [dif_pos h, dif_pos h, ← hk e, ← mul_assoc, ← mul_assoc, hc]; simp only [mul_assoc]
  · rw [dif_neg h, dif_neg h]

theorem mark_cont (s : Γ → C) : Continuous (mark (C := C) Γ s) := by
  refine continuous_pi fun e => ?_
  unfold mark
  split_ifs <;> fun_prop

theorem mark_agrees {U V : Config (pairGroup C) n} (s : Γ → C) (h : Agrees X U V) : Agrees X (mark Γ s U) (mark Γ s V) := by
  intro e h1 h2
  unfold mark
  rw [h e h1 h2]

/-! ### The observable -/

/-- The weight of the window with the threshold `t`. -/
def wt (t : ℝ) (X : Set (Site n)) (E : Config (pairGroup C) n → ℝ) (U : Config (pairGroup C) n) : ℝ := ind t X U * Real.exp (-E U)

/-- A function of the window: bounded, measurable, gauge invariant, local. -/
structure Win1 (X : Set (Site n)) (E : Config (pairGroup C) n → ℝ) : Prop where
  bd : Bd E
  gauge : GaugeInvariant E
  loc : LocalOn X E

variable {E : Config (pairGroup C) n → ℝ}

theorem exp_bd {Ω : Type*} [MeasurableSpace Ω] {F : Ω → ℝ} (hF : Bd F) : Bd fun ω => Real.exp (-F ω) := by
  obtain ⟨K, hK⟩ := hF.bound
  refine ⟨hF.meas.neg.exp, Real.exp K, fun ω => ?_⟩
  rw [abs_of_pos (Real.exp_pos _)]
  exact Real.exp_le_exp.2 (by linarith [(abs_le.1 (hK ω)).1])

theorem wt_bd (h : Win1 X E) : Bd (wt t X E) := ind_bd.mul (exp_bd h.bd)
theorem wt_nonneg (U : Config (pairGroup C) n) : 0 ≤ wt t X E U := mul_nonneg (ind_mem U).1 (Real.exp_pos _).le
theorem wt_gauge (h : Win1 X E) : GaugeInvariant (wt t X E) := fun g U => by unfold wt; rw [ind_gauge g U, h.gauge g U]
theorem wt_local (h : Win1 X E) : LocalOn X (wt t X E) := fun U V hUV => by
  show wt t X E U = wt t X E V
  unfold wt
  rw [show ind t X U = ind t X V from ind_local U V hUV, show E U = E V from h.loc U V hUV]

/-- The mean over the copies of the marks. -/
def zm (Y : Set (Site n)) (Γ : Finset (Edge (Site n))) (f : Config (pairGroup C) n → ℝ) (U : Config (pairGroup C) n) : ℝ :=
  (Fintype.card C : ℝ)⁻¹ * ∑ s : Γ → C, zz Y f (mark Γ s U)

/-- **The function `Φ` of the detector.** -/
def obs (c t ts : ℝ) (X Y : Set (Site n)) (Γ : Finset (Edge (Site n))) (E : Config (pairGroup C) n → ℝ) (U : Config (pairGroup C) n) : ℝ :=
  min 1 (c * ind t X U * zm Y Γ (wt ts X E) U / zz Y (wt t X E) U)

theorem zm_nonneg (h : ∀ U, 0 ≤ f U) (U : Config (pairGroup C) n) : 0 ≤ zm Y Γ f U :=
  mul_nonneg (by positivity) (Finset.sum_nonneg fun _ _ => zz_nonneg h _)

theorem zm_meas (hf : Bd f) : Measurable (zm Y Γ f) :=
  (Finset.measurable_fun_sum _ fun s _ => (zz_bd hf).meas.comp (mark_cont s).measurable).const_mul _

theorem zm_gauge (hf : Measurable f) (hg : GaugeInvariant f) : GaugeInvariant (zm Y Γ f) := by
  intro g U
  obtain ⟨π, hπ⟩ := mark_gauge (Γ := Γ) g
  unfold zm
  simp only [hπ, zz_gauge hf hg g]
  rw [Equiv.sum_comp π fun s => zz Y f (mark Γ s U)]

theorem zm_local (h : LocalOn X f) : LocalOn X (zm Y Γ f) := fun U V hUV => by
  show zm Y Γ f U = zm Y Γ f V
  unfold zm
  congr 1
  exact Finset.sum_congr rfl fun s _ => zz_local h _ _ (mark_agrees s hUV)

theorem obs_mem (hc : 0 ≤ c) (U : Config (pairGroup C) n) : 0 ≤ obs c t ts X Y Γ E U ∧ obs c t ts X Y Γ E U ≤ 1 :=
  ⟨le_min zero_le_one (div_nonneg (mul_nonneg (mul_nonneg hc (ind_mem U).1) (zm_nonneg wt_nonneg U)) (zz_nonneg wt_nonneg U)), min_le_left _ _⟩

theorem obs_meas (h : Win1 X E) : Measurable (obs c t ts X Y Γ E) :=
  measurable_const.min (((ind_meas.const_mul c).mul (zm_meas (wt_bd h))).div (zz_bd (wt_bd h)).meas)

theorem obs_gauge (h : Win1 X E) : GaugeInvariant (obs c t ts X Y Γ E) := fun g U => by
  unfold obs
  rw [ind_gauge g U, zm_gauge (wt_bd h).meas (wt_gauge h) g U, zz_gauge (wt_bd h).meas (wt_gauge h) g U]

theorem obs_local (h : Win1 X E) : LocalOn X (obs c t ts X Y Γ E) := fun U V hUV => by
  show obs c t ts X Y Γ E U = obs c t ts X Y Γ E V
  unfold obs
  rw [show ind t X U = ind t X V from ind_local U V hUV, show zm Y Γ (wt ts X E) U = zm Y Γ (wt ts X E) V from zm_local (wt_local h) U V hUV,
    show zz Y (wt t X E) U = zz Y (wt t X E) V from zz_local (wt_local h) U V hUV]

theorem obs_bd (hc : 0 ≤ c) (h : Win1 X E) : Bd (obs c t ts X Y Γ E) :=
  ⟨obs_meas h, 1, fun U => by rw [abs_of_nonneg (obs_mem hc U).1]; exact (obs_mem hc U).2⟩
end YMR110sd
#print axioms YMR110sd.obs_mem
#print axioms YMR110sd.obs_meas
#print axioms YMR110sd.obs_gauge
#print axioms YMR110sd.obs_local
