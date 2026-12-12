import CutTest
import Uniform

set_option autoImplicit false
set_option maxHeartbeats 1600000

noncomputable section
namespace YMR185
open YM YMR134 YMR168 MeasureTheory

variable (G : Gauge) {β : ℝ} {m r : ℕ}

/-- Numerical input for every tilted cut. This is not constructed here. -/
def WilsonTracks (β : ℝ) (m : ℕ) (p : Strip r) : Prop :=
  Captures p (wilson G β m (2*m) (2*m) (2*m))
    (wilson G β (2*m) (2*m) (2*m) (2*m))

theorem wilson_strict (hm : 0 < m) {p : Strip r} {S : ℕ → Set ℝ}
    (hr : 0 < r) (tracks : WilsonTracks G β m p) (test : Good p m S) :
    50 * wilson G β m (2*m) (2*m) (2*m) ^ 2 <
    53 * wilson G β (2*m) (2*m) (2*m) (2*m) := by
  have hp : 0 < 2*m := by omega
  exact binary_strict p hr (Nat.cast_pos.mpr hm)
    (wilson_positive G β _ _ _ _ hm hp hp hp) tracks test

theorem wilson_six (hb : 0 ≤ β) (hm : 0 < m) {p : Strip r} {S : ℕ → Set ℝ}
    (hr : 0 < r) (tracks : WilsonTracks G β m p) (test : Good p m S) :
    YMR168.Six G β m :=
  ⟨hb, (wilson_strict G hm hr tracks test).le⟩

/-- A single conditional test controls the later pressure and strip thresholds
at the same fixed coupling. -/
theorem wilson_later (hb : 0 ≤ β) (hm : 512 ≤ m)
    {p : Strip r} {S : ℕ → Set ℝ}
    (hr : 0 < r) (tracks : WilsonTracks G β m p) (test : Good p m S) :
    CubeTest G β (1200*m) ∧ StripTest G β (600*m) := by
  exact tests_of_six G hm (wilson_six G hb (by omega) hr tracks test)

/-- Merely numerical witnesses. Existence of Wilson observables having
these data at fixed physical length is not proved here. -/
def Witness (β : ℝ) (m : ℕ) : Prop :=
  0 ≤ β ∧ 0 < m ∧ ∃ (r : ℕ) (p : Strip r) (S : ℕ → Set ℝ),
    0 < r ∧ WilsonTracks G β m p ∧ Good p m S

theorem six_of_witness (h : Witness G β m) : Six G β m := by
  obtain ⟨hb, hm, r, p, S, hr, tracks, test⟩ := h
  exact wilson_six G hb hm hr tracks test

theorem frequent {ι : Type*} (l : Filter ι) (t : ι → ℝ) (M : ι → ℕ)
    (given : Often l t M (Witness G)) : Often l t M (Six G) := by
  obtain ⟨L,hL,occur⟩ := given
  exact ⟨L,hL,occur.mono fun _ h => six_of_witness G h⟩

#print axioms wilson_strict
#print axioms wilson_six
#print axioms wilson_later
#print axioms six_of_witness
#print axioms frequent

end YMR185
end
