import ClusterPage
import InfiniteLinks
import Spectra
/-!
# YM-R110x: the expectation of a function of several time slices, uniformly in the length of the circle

* `wemb`: the slices `0, …, w` and the links between them as a field on the strip;  `window_emb`: a function of
  `ClusterPage.window y l w` is a function of these data.
* **`window_bound`**: let `lam` be a family that reads `Abox l 1 β` on the circle `y`.  For a function `F` of the window of the
  slices `0, …, w`, with the bound `a`, there is a number `g` with `|state l β x y F - g| ≤ a (exc (x - w) + exc x)` for all
  `x ≥ w + 2`.  The constants do not depend on `y`.  No gap is assumed.
-/
set_option autoImplicit false
set_option maxHeartbeats 800000
noncomputable section
namespace OnePage
open MeasureTheory Filter Topology
open YMR110x (Space Tim spm tmm sd glue ker ker0 loop Phi exc Spectrum half)

variable {y l : ℕ}

/-- The slices `0, …, w` and the links between them, as a field on the strip (1 on all other links). -/
def wemb (w : ℕ) (p : (Fin (w+1) → Space ![y, l, l]) × (Fin w → Tim ![y, l, l])) : StripField y l := fun q =>
  Fin.cases (motive := fun _ => SU2)
    (if h : 0 ≤ q.1.1 ∧ q.1.1 < (w : ℤ) then p.2 ⟨q.1.1.toNat, by omega⟩ q.1.2 else 1)
    (fun j => if h : 0 ≤ q.1.1 ∧ q.1.1 < ((w+1 : ℕ) : ℤ) then p.1 ⟨q.1.1.toNat, by omega⟩ (q.1.2, j) else 1) q.2

theorem wemb_meas (w : ℕ) : Measurable (wemb (y := y) (l := l) w) := by
  refine measurable_pi_lambda _ fun q => ?_
  obtain ⟨⟨t, s⟩, i⟩ := q
  refine Fin.cases ?_ (fun j => ?_) i
  · change Measurable fun p : (Fin (w+1) → Space ![y, l, l]) × (Fin w → Tim ![y, l, l]) =>
      if h : 0 ≤ t ∧ t < (w : ℤ) then p.2 ⟨t.toNat, by omega⟩ s else 1
    split_ifs with h
    · exact (measurable_pi_apply _).comp ((measurable_pi_apply _).comp measurable_snd)
    · exact measurable_const
  · change Measurable fun p : (Fin (w+1) → Space ![y, l, l]) × (Fin w → Tim ![y, l, l]) =>
      if h : 0 ≤ t ∧ t < ((w+1 : ℕ) : ℤ) then p.1 ⟨t.toNat, by omega⟩ (s, j) else 1
    split_ifs with h
    · exact (measurable_pi_apply _).comp ((measurable_pi_apply _).comp measurable_fst)
    · exact measurable_const

theorem cast_time {m : ℕ} {k : ℕ} (hk : k < m + 2) : (((k : ℕ) : ℤ) : ZMod (m+2)) = (⟨k, hk⟩ : Fin (m+2)) := by
  rw [Int.cast_natCast]
  exact Fin.ext (ZMod.val_cast_of_lt hk)

/-- A function of the window is a function of the slices `0, …, w` and of the links between them. -/
theorem window_emb {w m : ℕ} (hw : w ≤ m) (h1' : w + 1 ≤ m + 2) (h2' : w ≤ m + 2) {F : StripField y l → ℝ}
    (hF : OnlyOn F (window y l w)) (V : Fin (m+2) → Space ![y, l, l]) (g : Fin (m+2) → Tim ![y, l, l]) :
    F (unroll (x := m+2) (glue (n := m+2) (V, g))) =
      F (wemb w (fun i => V (Fin.castLE h1' i), fun i => g (Fin.castLE h2' i))) := by
  refine hF _ _ fun q hq => ?_
  obtain ⟨⟨τ, s⟩, i⟩ := q
  obtain ⟨h0, h1, -⟩ := hq
  change 0 ≤ τ at h0
  obtain ⟨k, rfl⟩ := Int.eq_ofNat_of_zero_le h0
  revert h1
  refine Fin.cases ?_ (fun j => ?_) i
  · intro h1
    change (if (0 : Fin 4) = 0 then (k : ℤ) + 1 else (k : ℤ)) ≤ (w : ℤ) at h1
    rw [if_pos rfl] at h1
    have hk : k < w := by omega
    change g ((((k : ℕ) : ℤ) : ZMod (m+2))) s =
      if h : 0 ≤ (k : ℤ) ∧ (k : ℤ) < (w : ℤ) then g (Fin.castLE _ ⟨(k : ℤ).toNat, _⟩) s else 1
    rw [dif_pos ⟨by omega, by omega⟩, cast_time (by omega)]
    rfl
  · intro h1
    change (if j.succ = 0 then (k : ℤ) + 1 else (k : ℤ)) ≤ (w : ℤ) at h1
    rw [if_neg (Fin.succ_ne_zero j)] at h1
    change V ((((k : ℕ) : ℤ) : ZMod (m+2))) (s, j) =
      if h : 0 ≤ (k : ℤ) ∧ (k : ℤ) < ((w+1 : ℕ) : ℤ) then V (Fin.castLE _ ⟨(k : ℤ).toNat, _⟩) (s, j) else 1
    rw [dif_pos ⟨by omega, by push_cast; omega⟩, cast_time (by omega)]
    rfl

/-- The estimate that is needed for the limit of the circle: for every function of the window of the slices `0, …, w` the
expectations on the boxes `(x, y)` are close to a number that does not depend on `x`, and the error is given by the sums
over the excited members of any family that reads `Abox l 1 β` on the circle `y`. -/
def WindowBound (l : ℕ) (β : ℝ) (w : ℕ) : Prop :=
  ∀ (y : ℕ) (F : StripField y l → ℝ) (a : ℝ), y ≠ 0 → Measurable F → (∀ U, |F U| ≤ a) → OnlyOn F (window y l w) →
    ∀ (ι : Type) (lam : ι → ℝ) (top : ι), YMR110x.Reads (YMR110x.Abox l 1 β) y lam top →
      ∃ g : ℝ, |g| ≤ a ∧ ∀ x, w + 2 ≤ x →
        |state l β x y (fun U => F (unroll U)) - g| ≤ a * (exc lam top (x - w) + exc lam top x)

attribute [local irreducible] YMR110x.ker YMR110x.half YMR110x.Phi YMR110x.endK

section Bound
variable [NeZero y] [NeZero l] {β : ℝ} (hβ : 0 ≤ β) {w m : ℕ} (hw : w ≤ m) {F : StripField y l → ℝ} (hFm : Measurable F) {a : ℝ}
  (ha : ∀ U, |F U| ≤ a) (hF : OnlyOn F (window y l w))

/-- The iterated column of the even part of the transfer kernel, from the first to the last slice of the window. -/
def col (β : ℝ) (y l w m : ℕ) [NeZero y] [NeZero l] (E : Fin (w+1) → Space ![y, l, l]) : ℝ :=
  ((YMR110x.op (spm ![y, l, l]) (ker0 y l β))^[m + 1 - w] (fun v => ker0 y l β v (E 0))) (E (Fin.last w))

include hβ hw hFm ha hF in
/-- The two numerators of the state. -/
theorem num_two : (∫ U : Field (sd (m+2) ![y, l, l]), F (unroll (x := m+2) U) * Real.exp (-β * YMR110x.action false U)
        ∂YMR110x.links (sd (m+2) ![y, l, l])) +
      (∫ U : Field (sd (m+2) ![y, l, l]), F (unroll (x := m+2) U) * Real.exp (-β * YMR110x.action true U)
        ∂YMR110x.links (sd (m+2) ![y, l, l])) =
    2 * ∫ E, Phi β (fun p => F (wemb w p)) E * col β y l w m E ∂(Measure.pi fun _ : Fin (w+1) => spm ![y, l, l]) := by
  have ha0 : 0 ≤ a := (abs_nonneg _).trans (ha fun _ => 1)
  have hker := YMR110x.ker_good (M := ![y, l, l]) hβ
  have hfm : Measurable fun p : (Fin (w+1) → Space ![y, l, l]) × (Fin w → Tim ![y, l, l]) => F (wemb w p) :=
    hFm.comp (wemb_meas w)
  have hUm : Measurable fun U : Field (sd (m+2) ![y, l, l]) => F (unroll (x := m+2) U) :=
    hFm.comp (measurable_pi_lambda _ fun _ => measurable_pi_apply _)
  have h1 : w + 1 ≤ m + 2 := by omega
  have h2 : w ≤ m + 2 := by omega
  have hnum := fun b : Bool => YMR110x.num_window (M := ![y, l, l]) hβ hw h1 h2 b
    (f := fun p => F (wemb w p)) hfm (a := a) (fun p => ha _) (F := fun U => F (unroll (x := m+2) U)) hUm
    fun V g => window_emb hw h1 h2 hF V g
  have hint : ∀ b : Bool, Integrable (fun E : Fin (w+1) → Space ![y, l, l] =>
      Phi β (fun p => F (wemb w p)) E * ((YMR110x.op (spm ![y, l, l]) (ker β))^[m + 1 - w]
        (YMR110x.endK β b (E 0))) (E (Fin.last w))) (Measure.pi fun _ => spm ![y, l, l]) := by
    intro b
    obtain ⟨m1, m2⟩ := hker.iter_param (m + 1 - w) (YMR110x.endK β b) 1 (YMR110x.endK_meas hβ b) (YMR110x.endK_bound hβ b)
    have hpr : Measurable fun E : Fin (w+1) → Space ![y, l, l] => (E 0, E (Fin.last w)) :=
      (measurable_pi_apply 0).prodMk (measurable_pi_apply (Fin.last w))
    refine YMR110x.prob_integrable ((YMR110x.Phi_meas hfm).mul (m1.comp_measurable hpr)) (c := a * (1^(m + 1 - w) * 1))
      fun E => ?_
    rw [abs_mul]
    exact mul_le_mul (YMR110x.Phi_bound hβ (fun p => ha _) E) (m2 _ _) (abs_nonneg _) ha0
  rw [hnum false, hnum true, ← integral_add (hint false) (hint true), ← integral_const_mul]
  refine integral_congr_ae (Eventually.of_forall fun E => ?_)
  have h3 := YMR110x.class_sum' hker YMR110x.flip_mp YMR110x.flip_flip YMR110x.ker_flip (m + 1 - w) (E 0) (E (Fin.last w))
  have c1 : YMR110x.endK β false (E 0) = fun v => ker β v (E 0) := by
    funext v; unfold YMR110x.endK; rw [if_neg Bool.false_ne_true]
  have c2 : YMR110x.endK β true (E 0) = fun v => ker β v (YMR110x.flip (E 0)) := by
    funext v; unfold YMR110x.endK; rw [if_pos rfl]
  have h4 : ((YMR110x.op (spm ![y, l, l]) (ker β))^[m + 1 - w] (YMR110x.endK β false (E 0))) (E (Fin.last w)) +
      ((YMR110x.op (spm ![y, l, l]) (ker β))^[m + 1 - w] (YMR110x.endK β true (E 0))) (E (Fin.last w)) =
      2 * col β y l w m E := by rw [c1, c2]; exact h3
  change Phi β (fun p => F (wemb w p)) E * _ + Phi β (fun p => F (wemb w p)) E * _ = 2 * (Phi β (fun p => F (wemb w p)) E * _)
  rw [← mul_add, h4]; ring

include hβ hw hFm ha hF in
/-- The state as a quotient. -/
theorem state_window : state l β (m+2) y (fun U => F (unroll U)) =
    (∫ E, Phi β (fun p => F (wemb w p)) E * col β y l w m E ∂(Measure.pi fun _ : Fin (w+1) => spm ![y, l, l])) /
      loop (spm ![y, l, l]) (ker0 y l β) m := by
  have hsum := num_two (m := m) hβ hw hFm ha hF
  have hden := YMR110x.den_ker0 (y := y) (l := l) hβ m
  have hpos : 0 < YMR110x.Z (sd (m+2) ![y, l, l]) false β + YMR110x.Z (sd (m+2) ![y, l, l]) true β :=
    add_pos (YMR110x.Z_pos _ _) (YMR110x.Z_pos _ _)
  unfold state
  rw [dif_pos ⟨Nat.succ_ne_zero _, NeZero.ne y, NeZero.ne l⟩]
  have hl0 : loop (spm ![y, l, l]) (ker0 y l β) m ≠ 0 := by
    intro h0; rw [h0] at hden; linarith
  refine Eq.trans (congrArg₂ (· / ·) hsum hden) ?_
  field_simp
end Bound

theorem quotient_near {N L g e1 e2 a : ℝ} (hL : 0 < L) (h1 : 0 ≤ e1) (h2 : 0 ≤ e2) (ha0 : 0 ≤ a) (hga : |g| ≤ a)
    (hN : |N - L * g| ≤ a * L * e2) : |N / (L * (1 + e1)) - g| ≤ a * (e2 + e1) := by
  have hD : 0 < L * (1 + e1) := mul_pos hL (by linarith)
  have e : N / (L * (1 + e1)) - g = ((N - L * g) - g * (L * e1)) / (L * (1 + e1)) := by
    field_simp; ring
  rw [e, abs_div, abs_of_pos hD, div_le_iff₀ hD]
  have h4 : |g * (L * e1)| ≤ a * (L * e1) := by
    rw [abs_mul, abs_of_nonneg (mul_nonneg hL.le h1)]
    exact mul_le_mul_of_nonneg_right hga (mul_nonneg hL.le h1)
  calc |N - L * g - g * (L * e1)| ≤ |N - L * g| + |g * (L * e1)| := abs_sub _ _
    _ ≤ a * L * e2 + a * (L * e1) := add_le_add hN h4
    _ ≤ a * (e2 + e1) * (L * (1 + e1)) := by
        have h5 : 0 ≤ a * (e2 + e1) * (L * e1) := by positivity
        nlinarith

/-- The two forms of the partition function of the sector `ε = 1`. -/
theorem box_loop {y l : ℕ} [NeZero y] [NeZero l] {β : ℝ} (hβ : 0 ≤ β) (m : ℕ) :
    YMR110x.Abox l 1 β (m+2) y = loop (spm ![y, l, l]) (ker0 y l β) m := by
  have hd : YMR110x.Z (YMR110x.bx (m+2) y l) false β + YMR110x.Z (YMR110x.bx (m+2) y l) true β =
    2 * loop (spm ![y, l, l]) (ker0 y l β) m := YMR110x.den_ker0 (y := y) (l := l) hβ m
  rw [YMR110x.Abox_eq]
  linarith

/-- **The window bound holds for every lattice and every window.** -/
theorem window_bound (l : ℕ) (β : ℝ) (hl : l ≠ 0) (hβ : 0 ≤ β) (w : ℕ) : WindowBound l β w := by
  intro y F a hy hFm ha hF ι lam top hr
  haveI : NeZero y := ⟨hy⟩
  haveI : NeZero l := ⟨hl⟩
  have ha0 : 0 ≤ a := (abs_nonneg _).trans (ha fun _ => 1)
  have hker := YMR110x.ker_good (M := ![y, l, l]) hβ
  have hne : loop (spm ![y, l, l]) (ker0 y l β) 0 ≠ 0 := by
    have hd := YMR110x.den_ker0 (y := y) (l := l) hβ 0
    have hpos : 0 < YMR110x.Z (sd (0+2) ![y, l, l]) false β + YMR110x.Z (sd (0+2) ![y, l, l]) true β :=
      add_pos (YMR110x.Z_pos _ _) (YMR110x.Z_pos _ _)
    intro h0; rw [h0] at hd; linarith
  obtain ⟨ι', lam', top', hsp, htr, H⟩ := YMR110x.window_near hker (fun u v => YMR110x.ker_nonneg u v)
    YMR110x.flip_mp YMR110x.flip_flip YMR110x.ker_flip hne
  -- this family reads the box
  have hr' : YMR110x.Reads (YMR110x.Abox l 1 β) y lam' top' := by
    refine ⟨hsp, fun x hx => ?_⟩
    obtain ⟨m, rfl⟩ := Nat.exists_eq_add_of_le' hx
    rw [box_loop hβ m]
    exact (htr m).tsum_eq.symm
  have hfm : Measurable fun p : (Fin (w+1) → Space ![y, l, l]) × (Fin w → Tim ![y, l, l]) => F (wemb w p) :=
    hFm.comp (wemb_meas w)
  obtain ⟨g, hga, hg⟩ := H w (Phi β fun p => F (wemb w p)) a ha0 (YMR110x.Phi_meas hfm) (YMR110x.Phi_le fun p => ha _)
  refine ⟨g, hga, fun x hx => ?_⟩
  obtain ⟨m, rfl⟩ : ∃ m, x = m + 2 := ⟨x - 2, by omega⟩
  have hwm : w ≤ m := by omega
  rw [hr.exc_unique hr' (show 2 ≤ m + 2 - w by omega), hr.exc_unique hr' (show 2 ≤ m + 2 by omega)]
  have hloop : loop (spm ![y, l, l]) (ker0 y l β) m = lam' top' ^ (m+2) * (1 + exc lam' top' (m+2)) := by
    rw [← YMR110x.tr_eq hsp (by omega)]
    exact (htr m).tsum_eq.symm
  rw [state_window hβ hwm hFm ha hF, hloop]
  exact quotient_near (pow_pos hsp.top_pos _) (YMR110x.exc_nonneg hsp (m+2)) (YMR110x.exc_nonneg hsp (m + 2 - w)) ha0 hga
    (hg m hwm)

end OnePage
#print axioms OnePage.window_bound
