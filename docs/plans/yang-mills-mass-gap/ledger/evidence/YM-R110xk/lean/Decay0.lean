import ClusterPage
import SliceState
/-!
# YM-R110x: the gap gives the decay of correlations of functions of one time slice

`OnePage.decays_zero`: on the lattice with the small sides `l` and the circle `y`, at a coupling `β ≥ 0`, if every family
that reads `Abox l 1 β` on the circle `y` has the gap `ρ < 1`, then `Decays l β y ρ 0` of `ClusterPage.lean`: the
expectations of functions of the links of one time slice converge for `x → ∞`, the limits do not change under translations
in the time, and `|c t - f * g| ≤ a * b * ρ ^ t`.

This is the case `w = 0` of `GapClusters`.  The proof joins `GapCluster.gap_cluster` (a gap of a kernel gives the decay) and
`SliceState` (the expectations as closed chains of the even part of the transfer kernel).
-/
set_option autoImplicit false
set_option maxHeartbeats 1600000
noncomputable section
namespace OnePage
open MeasureTheory Filter Topology
open YMR110x (Space spm ker0 loop loopW loopFG BM flip)

variable {y l : ℕ}

/-- The field on the strip that has the slice `V` at every time, and 1 on the links in the direction of the time. -/
def emb (V : Space ![y, l, l]) : StripField y l :=
  fun q => Fin.cases (motive := fun _ => SU2) 1 (fun j => V (q.1.2, j)) q.2

theorem emb_meas : Measurable (emb (y := y) (l := l)) := by
  refine measurable_pi_lambda _ fun q => ?_
  obtain ⟨⟨t, s⟩, i⟩ := q
  refine Fin.cases ?_ (fun j => ?_) i
  · exact measurable_const
  · exact measurable_pi_apply _

/-- A function of the window of one time slice, moved by `t`, is a function of the slice `t` of the field. -/
theorem window_zero {m : ℕ} {F : StripField y l → ℝ} (hF : OnlyOn F (window y l 0)) (t : ℕ)
    (U : Field (bx (m+2) y l)) :
    F (shift t (unroll U)) = F (emb (YMR110x.slices (n := m+2) (M := ![y, l, l]) U ((t : ℕ) : ZMod (m+2)))) := by
  refine hF _ _ fun q hq => ?_
  obtain ⟨⟨τ, s⟩, i⟩ := q
  obtain ⟨h0, h1, -⟩ := hq
  revert h1
  refine Fin.cases ?_ (fun j => ?_) i
  · intro h1
    exfalso
    change (if (0 : Fin 4) = 0 then τ + 1 else τ) ≤ ((0 : ℕ) : ℤ) at h1
    rw [if_pos rfl] at h1
    change 0 ≤ τ at h0
    have : ((0 : ℕ) : ℤ) = 0 := rfl
    omega
  · intro h1
    change (if j.succ = 0 then τ + 1 else τ) ≤ ((0 : ℕ) : ℤ) at h1
    rw [if_neg (Fin.succ_ne_zero j)] at h1
    change 0 ≤ τ at h0
    have hτ : τ = 0 := by
      have : ((0 : ℕ) : ℤ) = 0 := rfl
      omega
    subst hτ
    change U (site (((0 : ℤ) + (t : ℤ) : ℤ) : ZMod (m+2)) s, j.succ) =
      U (YMR110x.pt ((t : ℕ) : ZMod (m+2)) s, j.succ)
    have e : (((0 : ℤ) + (t : ℤ) : ℤ) : ZMod (m+2)) = ((t : ℕ) : ZMod (m+2)) := by
      rw [zero_add, Int.cast_natCast]
    rw [e]; rfl

theorem shift_zero (W : StripField y l) : shift 0 W = W := by
  funext q
  obtain ⟨⟨τ, s⟩, i⟩ := q
  change W ((τ + ((0 : ℕ) : ℤ), s), i) = W ((τ, s), i)
  rw [Nat.cast_zero, add_zero]

/-- A function of the window does not feel the center symmetry. -/
theorem emb_flip {F : StripField y l → ℝ} (hF : OnlyOn F (window y l 0)) (V : Space ![y, l, l]) :
    F (emb (flip V)) = F (emb V) := by
  refine hF _ _ fun q hq => ?_
  obtain ⟨⟨τ, s⟩, i⟩ := q
  obtain ⟨-, -, h2⟩ := hq
  revert h2
  refine Fin.cases ?_ (fun j => ?_) i
  · intro _; rfl
  · intro h2
    change YMR110x.cf ![y, l, l] (s, j) * V (s, j) = V (s, j)
    unfold YMR110x.cf
    rw [if_neg, one_mul]
    rintro ⟨hj, hs⟩
    refine h2 ⟨?_, hs⟩
    change j.succ = 1
    rw [show j = 0 from hj]; rfl

section State
variable [NeZero y] [NeZero l] {β : ℝ}

theorem state_zero (hβ : 0 ≤ β) (m : ℕ) {H₁ H₂ : Space ![y, l, l] → ℝ} (h1 : BM H₁) (h2 : BM H₂)
    (h2e : ∀ V, H₂ (flip V) = H₂ V) :
    state l β (m+2) y (fun U => H₁ (YMR110x.slices (n := m+2) (M := ![y, l, l]) U 0) *
        H₂ (YMR110x.slices (n := m+2) (M := ![y, l, l]) U 0)) =
      loopW (spm ![y, l, l]) (ker0 y l β) (fun u => H₁ u * H₂ u) m / loop (spm ![y, l, l]) (ker0 y l β) m := by
  have hn := YMR110x.num_zero (y := y) (l := l) hβ m h1 h2 h2e
  have hd := YMR110x.den_ker0 (y := y) (l := l) hβ m
  unfold state
  rw [dif_pos ⟨Nat.succ_ne_zero _, NeZero.ne y, NeZero.ne l⟩]
  have hpos : 0 < YMR110x.Z (YMR110x.sd (m+2) ![y, l, l]) false β + YMR110x.Z (YMR110x.sd (m+2) ![y, l, l]) true β :=
    add_pos (YMR110x.Z_pos _ _) (YMR110x.Z_pos _ _)
  have hl0 : loop (spm ![y, l, l]) (ker0 y l β) m ≠ 0 := by
    intro h0; rw [h0] at hd; linarith
  refine Eq.trans (congrArg₂ (· / ·) hn hd) ?_
  field_simp

theorem state_succ (hβ : 0 ≤ β) (m t : ℕ) (ht : t ≤ m) {H₁ H₂ : Space ![y, l, l] → ℝ} (h1 : BM H₁) (h2 : BM H₂)
    (h2e : ∀ V, H₂ (flip V) = H₂ V) :
    state l β (m+2) y (fun U => H₁ (YMR110x.slices (n := m+2) (M := ![y, l, l]) U 0) *
        H₂ (YMR110x.slices (n := m+2) (M := ![y, l, l]) U ((t+1 : ℕ) : ZMod (m+2)))) =
      loopFG (spm ![y, l, l]) (ker0 y l β) H₁ H₂ t (m - t) / loop (spm ![y, l, l]) (ker0 y l β) m := by
  have hn := YMR110x.num_succ (y := y) (l := l) hβ m t ht h1 h2 h2e
  have hd := YMR110x.den_ker0 (y := y) (l := l) hβ m
  unfold state
  rw [dif_pos ⟨Nat.succ_ne_zero _, NeZero.ne y, NeZero.ne l⟩]
  have hpos : 0 < YMR110x.Z (YMR110x.sd (m+2) ![y, l, l]) false β + YMR110x.Z (YMR110x.sd (m+2) ![y, l, l]) true β :=
    add_pos (YMR110x.Z_pos _ _) (YMR110x.Z_pos _ _)
  have hl0 : loop (spm ![y, l, l]) (ker0 y l β) m ≠ 0 := by
    intro h0; rw [h0] at hd; linarith
  refine Eq.trans (congrArg₂ (· / ·) hn hd) ?_
  field_simp
end State

/-- **The gap gives the decay of correlations of functions of one time slice** (the case `w = 0` of `GapClusters`). -/
theorem decays_zero (l y : ℕ) (β ρ : ℝ) (hl : l ≠ 0) (hy : y ≠ 0) (hβ : 0 ≤ β) (hρ0 : 0 ≤ ρ) (hρ1 : ρ < 1)
    (hgap : ∀ (ι : Type) (lam : ι → ℝ) (top : ι), Reads (Abox l 1 β) y lam top → ∀ j, j ≠ top → lam j ≤ ρ * lam top) :
    Decays l β y ρ 0 := by
  haveI : NeZero y := ⟨hy⟩
  haveI : NeZero l := ⟨hl⟩
  intro F G a b hFm hGm ha hb hFw hGw
  have hF' : BM fun V : Space ![y, l, l] => F (emb V) := ⟨(hFm.comp emb_meas).stronglyMeasurable, a, fun V => ha _⟩
  have hG' : BM fun V : Space ![y, l, l] => G (emb V) := ⟨(hGm.comp emb_meas).stronglyMeasurable, b, fun V => hb _⟩
  have hGe : ∀ V : Space ![y, l, l], (fun V => G (emb V)) (flip V) = (fun V => G (emb V)) V := fun V => emb_flip hGw V
  have h1B : BM fun _ : Space ![y, l, l] => (1:ℝ) := ⟨stronglyMeasurable_const, 1, fun _ => by simp⟩
  have h1e : ∀ V : Space ![y, l, l], (fun _ : Space ![y, l, l] => (1:ℝ)) (flip V) =
      (fun _ : Space ![y, l, l] => (1:ℝ)) V := fun _ => rfl
  have hk := YMR110x.ker0_good (y := y) (l := l) hβ
  -- the closed chains are not zero
  have hne : loop (spm ![y, l, l]) (ker0 y l β) 0 ≠ 0 := by
    have hd := YMR110x.den_ker0 (y := y) (l := l) hβ 0
    have hpos : 0 < YMR110x.Z (YMR110x.sd (0+2) ![y, l, l]) false β + YMR110x.Z (YMR110x.sd (0+2) ![y, l, l]) true β :=
      add_pos (YMR110x.Z_pos _ _) (YMR110x.Z_pos _ _)
    intro h0; rw [h0] at hd; linarith
  -- the gap, for the families of the abstract theorem
  have hgap' : ∀ (ι : Type) (lam : ι → ℝ) (top : ι), YMR110x.Spectrum lam top →
      (∀ n : ℕ, loop (spm ![y, l, l]) (ker0 y l β) n = ∑' j, lam j ^ (n+2)) → ∀ j, j ≠ top → lam j ≤ ρ * lam top := by
    intro ι lam top hsp htr
    refine hgap ι lam top ⟨⟨hsp.top_pos, hsp.nonneg, hsp.le_top, hsp.summable⟩, fun x hx => ?_⟩
    obtain ⟨m, rfl⟩ := Nat.exists_eq_add_of_le' hx
    have hd : Z (bx (m+2) y l) false β + Z (bx (m+2) y l) true β = 2 * loop (spm ![y, l, l]) (ker0 y l β) m :=
      YMR110x.den_ker0 (y := y) (l := l) hβ m
    unfold Abox
    rw [dif_pos ⟨Nat.succ_ne_zero _, hy, hl⟩, ← htr m]
    linarith
  obtain ⟨f, g, cc, t1, t2, t3, t4, t5, t6⟩ := YMR110x.gap_cluster hk hρ0 hρ1 hne hgap' hF'.1 (fun V => ha (emb V))
    hG'.1 (fun V => hb (emb V))
  -- functions on the box as functions of the slices
  have eF : ∀ m : ℕ, (fun U : Field (bx (m+2) y l) => F (unroll U)) =
      fun U => F (emb (YMR110x.slices (n := m+2) (M := ![y, l, l]) U 0)) := fun m => funext fun U => by
    have e := window_zero hFw 0 U
    rwa [shift_zero, Nat.cast_zero] at e
  have eG0 : ∀ m : ℕ, (fun U : Field (bx (m+2) y l) => G (shift 0 (unroll U))) =
      fun U => G (emb (YMR110x.slices (n := m+2) (M := ![y, l, l]) U 0)) := fun m => funext fun U => by
    have e := window_zero hGw 0 U
    rwa [Nat.cast_zero] at e
  have eG : ∀ (m t : ℕ), (fun U : Field (bx (m+2) y l) => G (shift (t+1) (unroll U))) =
      fun U => G (emb (YMR110x.slices (n := m+2) (M := ![y, l, l]) U ((t+1 : ℕ) : ZMod (m+2)))) :=
    fun m t => funext fun U => window_zero hGw (t+1) U
  refine ⟨f, g, cc, ?_, ?_, ?_⟩
  · -- the expectation of F
    have key : ∀ m, state l β (m+2) y (fun U => F (unroll U)) =
        loopW (spm ![y, l, l]) (ker0 y l β) (fun V => F (emb V)) m / loop (spm ![y, l, l]) (ker0 y l β) m := by
      intro m
      have h := state_zero (y := y) (l := l) hβ m hF' h1B h1e
      simp only [mul_one] at h
      rw [eF m]; exact h
    exact (tendsto_add_atTop_iff_nat 2).1 (t1.congr fun m => (key m).symm)
  · -- the expectation of G at any time
    intro t
    cases t with
    | zero =>
      have key : ∀ m, state l β (m+2) y (fun U => G (shift 0 (unroll U))) =
          loopW (spm ![y, l, l]) (ker0 y l β) (fun V => G (emb V)) m / loop (spm ![y, l, l]) (ker0 y l β) m := by
        intro m
        have h := state_zero (y := y) (l := l) hβ m hG' h1B h1e
        simp only [mul_one] at h
        rw [eG0 m]; exact h
      exact (tendsto_add_atTop_iff_nat 2).1 (t2.congr fun m => (key m).symm)
    | succ t =>
      have key : ∀ n, state l β (n + (t+2)) y (fun U => G (shift (t+1) (unroll U))) =
          loopFG (spm ![y, l, l]) (ker0 y l β) (fun _ => 1) (fun V => G (emb V)) t n /
            loop (spm ![y, l, l]) (ker0 y l β) (n + t) := by
        intro n
        have h := state_succ (y := y) (l := l) hβ (n + t) t (Nat.le_add_left _ _) h1B hG' hGe
        simp only [one_mul, Nat.add_sub_cancel] at h
        change state l β (n + t + 2) y (fun U => G (shift (t+1) (unroll U))) = _
        rw [eG (n + t) t]; exact h
      exact (tendsto_add_atTop_iff_nat (t+2)).1 ((t3 t).congr fun n => (key n).symm)
  · -- the product
    intro t _
    refine ⟨?_, by rw [Nat.sub_zero]; exact t6 t⟩
    cases t with
    | zero =>
      have key : ∀ m, state l β (m+2) y (fun U => F (unroll U) * G (shift 0 (unroll U))) =
          loopW (spm ![y, l, l]) (ker0 y l β) (fun V => F (emb V) * G (emb V)) m /
            loop (spm ![y, l, l]) (ker0 y l β) m := by
        intro m
        have h := state_zero (y := y) (l := l) hβ m hF' hG' hGe
        have e : (fun U : Field (bx (m+2) y l) => F (unroll U) * G (shift 0 (unroll U))) =
            fun U => F (emb (YMR110x.slices (n := m+2) (M := ![y, l, l]) U 0)) *
              G (emb (YMR110x.slices (n := m+2) (M := ![y, l, l]) U 0)) := funext fun U => by
          rw [congrFun (eF m) U, congrFun (eG0 m) U]
        rw [e]; exact h
      exact (tendsto_add_atTop_iff_nat 2).1 (t4.congr fun m => (key m).symm)
    | succ t =>
      have key : ∀ n, state l β (n + (t+2)) y (fun U => F (unroll U) * G (shift (t+1) (unroll U))) =
          loopFG (spm ![y, l, l]) (ker0 y l β) (fun V => F (emb V)) (fun V => G (emb V)) t n /
            loop (spm ![y, l, l]) (ker0 y l β) (n + t) := by
        intro n
        have h := state_succ (y := y) (l := l) hβ (n + t) t (Nat.le_add_left _ _) hF' hG' hGe
        simp only [Nat.add_sub_cancel] at h
        have e : (fun U : Field (bx (n + t + 2) y l) => F (unroll U) * G (shift (t+1) (unroll U))) =
            fun U => F (emb (YMR110x.slices (n := n + t + 2) (M := ![y, l, l]) U 0)) *
              G (emb (YMR110x.slices (n := n + t + 2) (M := ![y, l, l]) U ((t+1 : ℕ) : ZMod (n + t + 2)))) :=
          funext fun U => by rw [congrFun (eF (n + t)) U, congrFun (eG (n + t) t) U]
        change state l β (n + t + 2) y (fun U => F (unroll U) * G (shift (t+1) (unroll U))) = _
        rw [e]; exact h
      exact (tendsto_add_atTop_iff_nat (t+2)).1 ((t5 t).congr fun n => (key n).symm)

end OnePage
#print axioms OnePage.decays_zero
