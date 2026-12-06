import YM.Work.G08
import YM.FullVolume.Cross

/-! Coordinate changes between the actual coefficient entries at neighboring active levels. -/
set_option autoImplicit false
noncomputable section
namespace YM.R69b.Transport
open Labels Source RG
variable {G : Gauge} {d : ℕ} {F : Frame G d} {H : History G} {A : Hol G}
variable {C : SectionData F} {r N p q : ℕ} {T : TransferData F H N p}

private theorem zero_from_fine (B : T.Based A C r) {m : ℕ} (hm : m ≤ N) :
    r ≤ m → ∀ v, (T.entries m v).x = 0 → v = 0 := by
  induction hm using Nat.decreasingInduction with
  | self =>
    intro _ v hv
    rwa [B.bare_coord] at hv
  | of_succ m hm ih =>
    intro hr v hv
    apply ih (by omega) v
    apply Work.G08.size_separates F
    have hb := B.back m hr hm v
    rw [hv] at hb
    simpa [Frame.coeffSize] using hb

def active (B : T.Based A C r) (m : ℕ) (hr : r ≤ m) (hm : m ≤ N) :
    F.Coeff ≃ₗ[ℂ] F.Coeff := by
  let E := IsLinearMap.mk' _ (B.linear m hr hm).1
  have h : Function.Injective E := by
    apply (LinearMap.ker_eq_bot).mp
    apply LinearMap.ker_eq_bot'.mpr
    exact zero_from_fine B hm hr
  exact LinearEquiv.ofBijective E ⟨h, LinearMap.injective_iff_surjective.mp h⟩

@[simp] theorem active_apply (B : T.Based A C r) (m : ℕ) (hr : r ≤ m) (hm : m ≤ N)
    (v : F.Coeff) : active B m hr hm v = (T.entries m v).x := rfl

/-- Values outside the active range merely extend the indexing to all natural numbers. -/
def fromRef (B : T.Based A C r) (m : ℕ) : F.Coeff ≃ₗ[ℂ] F.Coeff :=
  if h : r ≤ m ∧ m ≤ N then T.terminal.symm.trans (active B m h.1 h.2)
  else LinearEquiv.refl ℂ _

@[simp] theorem fromRef_start (B : T.Based A C r) (u : F.Coeff) :
    fromRef B r u = u := by simp [fromRef, B.ref, B.reads]

@[simp] theorem fromRef_end (B : T.Based A C r) (u : F.Coeff) :
    fromRef B N u = T.terminal.symm u := by simp [fromRef, B.ref, B.bare_coord]

theorem fromRef_unit (B : T.Based A C r) {m : ℕ} (hr : r ≤ m) (hm : m ≤ N) :
    fromRef B m (unitVec F H r) = unitVec F H m := by
  have ht : T.terminal (unitVec F H N) = unitVec F H r :=
    (B.reads _).symm.trans (B.unit_coord r le_rfl B.ref)
  simp only [fromRef, dif_pos (And.intro hr hm), LinearEquiv.trans_apply, active_apply]
  rw [← ht, T.terminal.symm_apply_apply, B.unit_coord m hr hm]

section Algebra
variable {E : Type*} [AddCommGroup E] [Module ℂ E]
variable (P Q : ℕ → E ≃ₗ[ℂ] E)

def step (m : ℕ) := (P m).symm.trans (P (m+1))
def relative (m : ℕ) (u : E) := (Q m).symm (P m u)
def defect (m : ℕ) (u : E) :=
  (Q (m+1)).symm (step P m (P m u) - step Q m (P m u))

theorem difference (m : ℕ) (u : E) :
    defect P Q m u = relative P Q (m+1) u - relative P Q m u := by
  simp [defect, step, relative]

/-- Compare the coarse outputs at the identical finer coefficient on both periods. -/
theorem coarse_difference (m : ℕ) (u : E) :
    defect P Q m u = (Q m).symm
      ((step Q m).symm (P (m+1) u) - (step P m).symm (P (m+1) u)) := by
  simp [defect, step]

theorem sum_defects (start len : ℕ) (u : E) :
    ∑ j ∈ Finset.range len, defect P Q (start+j) u =
      relative P Q (start+len) u - relative P Q start u := by
  induction len with
  | zero => simp
  | succ len ih =>
    rw [Finset.sum_range_succ, ih, difference]
    simp only [Nat.add_succ]
    abel
end Algebra

theorem native_sum {U : TransferData F H N q} (B : T.Based A C r) (D : U.Based A C r)
    (u : F.Coeff) :
    ∑ j ∈ Finset.range (N-r), defect (fromRef B) (fromRef D) (r+j) u =
      U.terminal (T.terminal.symm u) - u := by
  rw [sum_defects, Nat.add_sub_of_le B.ref]
  have h0 : fromRef D r = LinearEquiv.refl ℂ _ := LinearEquiv.ext (fromRef_start D)
  have hN : fromRef D N = U.terminal.symm := LinearEquiv.ext (fromRef_end D)
  simp [relative, hN, h0]

theorem native_core_sum {U : TransferData F H N q} (B : T.Based A C r) (D : U.Based A C r)
    (u : F.Coeff) :
    ∑ j ∈ Finset.range (N-r), F.core (defect (fromRef B) (fromRef D) (r+j) u) =
      F.core (U.terminal (T.terminal.symm u) - u) := by
  rw [← map_sum, native_sum B D]

theorem first_core {U : TransferData F H N q} (B : T.Based A C r) (D : U.Based A C r)
    (hr : r < N) (u : F.Coeff) :
    F.core (defect (fromRef B) (fromRef D) r u) =
      F.core ((step (fromRef D) r).symm
        ((T.entries (r+1) (T.terminal.symm u)).x) - u) := by
  have h0 : fromRef D r = LinearEquiv.refl ℂ _ := LinearEquiv.ext (fromRef_start D)
  have h1 : fromRef B (r+1) u = (T.entries (r+1) (T.terminal.symm u)).x := by
    simp [fromRef, show r ≤ r+1 ∧ r+1 ≤ N from ⟨by omega, hr⟩]
  rw [coarse_difference]
  simp [step, h0, ← h1]

theorem native_unit_defect {U : TransferData F H N q}
    (B : T.Based A C r) (D : U.Based A C r) {m : ℕ} (hr : r ≤ m) (hm : m < N) :
    defect (fromRef B) (fromRef D) m (unitVec F H r) = 0 := by
  have same (k : ℕ) (h₁ : r ≤ k) (h₂ : k ≤ N) :
      relative (fromRef B) (fromRef D) k (unitVec F H r) = unitVec F H r := by
    unfold relative
    rw [fromRef_unit B h₁ h₂, ← fromRef_unit D h₁ h₂, LinearEquiv.symm_apply_apply]
  rw [difference, same (m+1) (by omega) hm, same m hr hm.le, sub_self]

/-- Specialize to the stored entries, certificates and terminal maps of one selected run. -/
theorem run_core_sum (R : PhysicalNext.Repeat.Legato.Run G) {d N p q : ℕ}
    (hr : R.t d ≤ N) (u : ((Labels.frames G).level d).Coeff) :
    ∑ j ∈ Finset.range (N - R.t d),
      ((Labels.frames G).level d).core (defect
        (fromRef (R.makes.calibrated d N p hr)) (fromRef (R.makes.calibrated d N q hr))
          (R.t d + j) u) =
      ((Labels.frames G).level d).core ((R.stories d N q).terminal
        ((R.stories d N p).terminal.symm u) - u) :=
  native_core_sum (R.makes.calibrated d N p hr) (R.makes.calibrated d N q hr) u

/-- The cylinder with its own finite-volume Wilson mean subtracted. -/
def centered (K : Family G) (N p d : ℕ) (v : K.label d) (o : Lattice.Site (K.side N p))
    (U : Wilson.Config G (K.side N p)) : ℂ :=
  K.O N p v o U - K.omega N p (K.O N p v o)

theorem centered_add_unit (K : Family G) (s : K.Makes) {N p d : ℕ} (hr : K.ref d ≤ N)
    (v : K.label d) (c : ℂ) (o : Lattice.Site (K.side N p)) :
    centered K N p d (v + c • K.refUnit d) o = centered K N p d v o := by
  have shift : K.O N p (v + c • K.refUnit d) o =
      fun U => K.O N p v o U + c := by
    rw [(K.linearO N p d o).map_add, (K.linearO N p d o).map_smul, K.constant s d hr]
    funext U
    simp
  have hi := Wilson.continuous_integrable (K.beta N p) (K.continuousO N p d v o)
  funext U
  simp only [centered, shift, Family.omega, Wilson.moment,
    MeasureTheory.integral_add hi (MeasureTheory.integrable_const c),
    MeasureTheory.integral_const, MeasureTheory.probReal_univ, one_smul]
  ring

theorem centered_core (K : Family G) (s : K.Makes) {N p d : ℕ} (hr : K.ref d ≤ N)
    (v : K.label d) (o : Lattice.Site (K.side N p)) :
    centered K N p d v o = centered K N p d ((K.labels.level d).core v) o := by
  let a : ℂ := (K.S.a (K.ref d) : ℂ)^d
  have ha : a ≠ 0 := pow_ne_zero _ (Complex.ofReal_ne_zero.mpr (K.S.a_pos _).ne')
  have shift : v = (K.labels.level d).core v + (v 0 / a) • K.refUnit d := by
    funext i
    by_cases h : i = 0
    · subst i
      change v 0 = Function.update v 0 0 0 + (v 0 / a) * (a * ((K.labels.level d).e0 0))
      simp [Frame.e0, ha]
    · simp [Frame.core, Family.refUnit, unitVec, Frame.e0, h]
  conv_lhs => rw [shift]
  exact centered_add_unit K s hr _ _ o
end YM.R69b.Transport

#print axioms YM.R69b.Transport.active_apply
#print axioms YM.R69b.Transport.fromRef_start
#print axioms YM.R69b.Transport.fromRef_end
#print axioms YM.R69b.Transport.fromRef_unit
#print axioms YM.R69b.Transport.difference
#print axioms YM.R69b.Transport.coarse_difference
#print axioms YM.R69b.Transport.sum_defects
#print axioms YM.R69b.Transport.native_sum
#print axioms YM.R69b.Transport.native_core_sum
#print axioms YM.R69b.Transport.first_core
#print axioms YM.R69b.Transport.native_unit_defect
#print axioms YM.R69b.Transport.run_core_sum
#print axioms YM.R69b.Transport.centered_add_unit
#print axioms YM.R69b.Transport.centered_core
