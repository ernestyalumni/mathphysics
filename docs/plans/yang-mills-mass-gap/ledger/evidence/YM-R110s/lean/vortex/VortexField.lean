import Mathlib
import Box
import Gauss
import Quat
import Flat
import NFQuat
import NFGauge
import VortexAlg
import VortexLines
import VortexProfile
import VortexMap
/-!
# YM-R110sd, part 5: a vortex on a given field (Lemma 1 of the note)

`S` is a window, `U` a field whose plaquettes in `S` are within `τ` of the signs of the twist of class a.  The core is the box
`a₀ ≤ x 0 ≤ a₀ + A + 1`, `b₀ ≤ x 1 ≤ b₀ + B`.  `ww` are the factors of the new links: the interpolated pure gauge links up to
`x 0 = a₀ + A`, the inverse of the map `Ω` on the links between `a₀ + A` and `a₀ + A + 1`, and 1 to the right.

**`vortex`**: there is a field `U'` with these properties.
* It is `U` on all links outside the core, up to the factor `-1` on the line `line`.
* Its plaquettes in `S` are within `C (ρ² + τ)` of the signs of the twist.
* Their imaginary part is `M + O(ρ³ + τ)`, `M` vanishes outside the core, `M = O(ρ² + τ)`, and `M` changes by
  `O(ρ³ + τ)` from site to site.
`ρ` is the inverse of the side of the core, up to a factor.  The constants depend on `R ≥ Λ ρ` only.
-/
set_option autoImplicit false
set_option maxHeartbeats 400000
noncomputable section
namespace YMR110sd
open Quaternion YMR110x

/-! ### The weight, and the values outside the core -/

theorem kc_low {k : ℕ} {t : ℝ} (h : t ≤ 0) : kc k t = 1 := by unfold kc; rw [cl_low h, mul_zero, Real.cos_zero]
theorem kc_high {k : ℕ} {t : ℝ} (h : 1 ≤ t) : kc k t = Real.cos (k * Real.pi) := by unfold kc; rw [cl_high h, mul_one]

theorem kr_low {t : ℝ} (h : t ≤ 0) : kr t = 0 := by unfold kr; rw [kc_low h]; norm_num
theorem kr_high {t : ℝ} (h : 1 ≤ t) : kr t = 1 := by
  unfold kr; rw [kc_high h, Nat.cast_one, one_mul, Real.cos_pi]; norm_num
theorem kr_nonneg (t : ℝ) : 0 ≤ kr t := by
  have := (abs_le.1 (kc_le 1 t)).2; unfold kr; linarith
theorem kr_le_one (t : ℝ) : kr t ≤ 1 := by
  have := (abs_le.1 (kc_le 1 t)).1; unfold kr; linarith
theorem ks_low {t : ℝ} (h : t ≤ 0) : ks t = 0 := by unfold ks; rw [kc_low h]; norm_num
theorem ks_high {t : ℝ} (h : 1 ≤ t) : ks t = 0 := by
  have e : ((2:ℕ):ℝ) * Real.pi = 2 * Real.pi := by push_cast; ring
  unfold ks; rw [kc_high h, e, Real.cos_two_pi]; norm_num

variable {L : Fin 4 → ℕ}

/-- The weight of the interpolation: 0 to the left of the core, 1 from `x 0 = a₀ + A` on. -/
def ph (a₀ A : ℕ) (x : Box L) : ℝ := kr ((((x 0).val : ℝ) - a₀) / A)

variable {a₀ A b₀ B : ℕ} {Λ ρ τ : ℝ}

theorem ph_yy (x : Box L) : ph a₀ A x = kr (yy a₀ A b₀ B x 0) := rfl
theorem ph_nonneg (x : Box L) : 0 ≤ ph a₀ A x := kr_nonneg _
theorem ph_le_one (x : Box L) : ph a₀ A x ≤ 1 := kr_le_one _

theorem ph_low {x : Box L} (h : (x 0).val ≤ a₀) : ph a₀ A x = 0 := by
  unfold ph; apply kr_low
  have h1 : (((x 0).val : ℕ) : ℝ) ≤ a₀ := by exact_mod_cast h
  exact div_nonpos_of_nonpos_of_nonneg (by linarith) (Nat.cast_nonneg A)

theorem ph_high (hA : 0 < A) {x : Box L} (h : a₀ + A ≤ (x 0).val) : ph a₀ A x = 1 := by
  unfold ph; apply kr_high
  have h1 : ((a₀ + A : ℕ) : ℝ) ≤ (((x 0).val : ℕ) : ℝ) := by exact_mod_cast h
  have hA' : (0:ℝ) < A := by exact_mod_cast hA
  push_cast at h1
  rw [le_div_iff₀ hA']; linarith

variable [∀ i, NeZero (L i)] {S : Set (Box L)} {U U' : Field L}

omit [∀ i, NeZero (L i)] in
theorem PP_const {x : Box L} (h : ks (yy a₀ A b₀ B x 1) = 0) :
    PP U a₀ A b₀ B x = kc 1 (yy a₀ A b₀ B x 1) • (1:ℍ[ℝ]) := by
  have e0 : Fv 0 (yy a₀ A b₀ B x) = kc 1 (yy a₀ A b₀ B x 1) := rfl
  have e1 : Fv 1 (yy a₀ A b₀ B x) = 0 := by
    change ks (yy a₀ A b₀ B x 1) * Real.cos (yy a₀ A b₀ B x 3) = 0; rw [h, zero_mul]
  have e2 : Fv 2 (yy a₀ A b₀ B x) = 0 := by
    change ks (yy a₀ A b₀ B x 1) * Real.cos (yy a₀ A b₀ B x 2) = 0; rw [h, zero_mul]
  have e3 : Fv 3 (yy a₀ A b₀ B x) = 0 := by
    change ks (yy a₀ A b₀ B x 1) * (Real.sin (yy a₀ A b₀ B x 2) * Real.sin (yy a₀ A b₀ B x 3)) = 0; rw [h, zero_mul]
  unfold PP comb
  simp only [e0, e1, e2, e3, zero_smul, add_zero]

theorem Om_low {x : Box L} (h : (x 1).val ≤ b₀) : Om U a₀ A b₀ B x = 1 := by
  have h1 : yy a₀ A b₀ B x 1 ≤ 0 := by
    change (((x 1).val : ℝ) - b₀) / B ≤ 0
    have h2 : (((x 1).val : ℕ) : ℝ) ≤ b₀ := by exact_mod_cast h
    exact div_nonpos_of_nonpos_of_nonneg (by linarith) (Nat.cast_nonneg B)
  unfold Om; rw [PP_const (ks_low h1), kc_low h1, one_smul, nz_one]

theorem Om_high (hB : 0 < B) {x : Box L} (h : b₀ + B ≤ (x 1).val) : Om U a₀ A b₀ B x = -1 := by
  have h1 : 1 ≤ yy a₀ A b₀ B x 1 := by
    change 1 ≤ (((x 1).val : ℝ) - b₀) / B
    have h2 : ((b₀ + B : ℕ) : ℝ) ≤ (((x 1).val : ℕ) : ℝ) := by exact_mod_cast h
    have hB' : (0:ℝ) < B := by exact_mod_cast hB
    push_cast at h2
    rw [le_div_iff₀ hB']; linarith
  have e : kc 1 (yy a₀ A b₀ B x 1) = -1 := by rw [kc_high h1, Nat.cast_one, one_mul, Real.cos_pi]
  unfold Om; rw [PP_const (ks_high h1), e, neg_one_smul, nz_neg_one]

omit [∀ i, NeZero (L i)] in
theorem hh_const {x : Box L} {i : Fin 4} {s : ℝ} (hs : s * s = 1) (h1 : Om U a₀ A b₀ B x = s • (1:ℍ[ℝ]))
    (h2 : Om U a₀ A b₀ B (x + e i) = s • (1:ℍ[ℝ])) : hh U a₀ A b₀ B x i = 1 := by
  unfold hh
  rw [h1, h2, tr_smul, tr_one, Quaternion.star_smul, star_one, smul_mul_smul_comm, hs, one_smul, one_mul]

/-! ### Steps in the first two directions -/

omit [∀ i, NeZero (L i)] in
theorem val_ne {k i : Fin 4} (h : k ≠ i) (x : Box L) : ((x + e i : Box L) k).val = (x k).val := by rw [add_e_other x h]

theorem val0 (w : Win S U A B Λ ρ τ) {x : Box L} (hx : x ∈ S) : ((x + e 0 : Box L) 0).val = (x 0).val + 1 := by
  rw [add_e_same, val_add_one (w.edge0 x hx)]
theorem val1 (w : Win S U A B Λ ρ τ) {x : Box L} (hx : x ∈ S) : ((x + e 1 : Box L) 1).val = (x 1).val + 1 := by
  rw [add_e_same, val_add_one (w.edge1 x hx)]

theorem val0_le (w : Win S U A B Λ ρ τ) {x : Box L} (hx : x ∈ S) (i : Fin 4) :
    (x 0).val ≤ ((x + e i : Box L) 0).val ∧ ((x + e i : Box L) 0).val ≤ (x 0).val + 1 := by
  by_cases h : i = 0
  · subst h; rw [val0 w hx]; omega
  · rw [val_ne (Ne.symm h)]; omega
theorem val1_le (w : Win S U A B Λ ρ τ) {x : Box L} (hx : x ∈ S) (i : Fin 4) :
    (x 1).val ≤ ((x + e i : Box L) 1).val ∧ ((x + e i : Box L) 1).val ≤ (x 1).val + 1 := by
  by_cases h : i = 1
  · subst h; rw [val1 w hx]; omega
  · rw [val_ne (Ne.symm h)]; omega

omit [∀ i, NeZero (L i)] in
theorem Win.smr (w : Win S U A B Λ ρ τ) : Sm (stp L A B) ρ 80 fun y => kr (y 0) := by
  have hA : (0:ℝ) ≤ 1 / (A:ℝ) := by positivity
  have hs : ∀ i, stp L A B i 0 = 0 ∨ stp L A B i 0 = 1 / (A:ℝ) := by
    intro i
    change (if i = 0 then 1 / (A:ℝ) else 0) = 0 ∨ (if i = 0 then 1 / (A:ℝ) else 0) = 1 / (A:ℝ)
    split_ifs
    · exact Or.inr rfl
    · exact Or.inl rfl
  exact Sm_half (Sm_kc (by norm_num) 0 hA w.rA hs) w.rho (by norm_num)

theorem ph_step (w : Win S U A B Λ ρ τ) {x : Box L} (hx : x ∈ S) (i : Fin 4) :
    ph a₀ A (x + e i) = kr ((yy a₀ A 0 B x + stp L A B i) 0) := by
  rw [ph_yy (b₀ := 0) (B := B), yy0 w hx i]; rfl

theorem ph_d1 (w : Win S U A B Λ ρ τ) {x : Box L} (hx : x ∈ S) (i : Fin 4) : |ph a₀ A (x + e i) - ph a₀ A x| ≤ 80 * ρ := by
  have h := w.smr.d1 (yy a₀ A 0 B x) i
  rw [ph_step w hx i, ph_yy (b₀ := 0) (B := B) x]; exact h

theorem ph_d2 (w : Win S U A B Λ ρ τ) {x : Box L} (hx : x ∈ S) (k i : Fin 4) (hk : x + e k ∈ S) :
    |(ph a₀ A (x + e k + e i) - ph a₀ A (x + e k)) - (ph a₀ A (x + e i) - ph a₀ A x)| ≤ 80 * ρ ^ 2 := by
  have h := w.smr.d2 (yy a₀ A 0 B x) k i
  have e1 : ph a₀ A (x + e k + e i) = kr ((yy a₀ A 0 B x + stp L A B k + stp L A B i) 0) := by
    rw [ph_yy (b₀ := 0) (B := B), yy0 w hk i, yy0 w hx k]; rfl
  rw [e1, ph_step w hx k, ph_step w hx i, ph_yy (b₀ := 0) (B := B) x]
  have e2 (p q r s : ℝ) : p - q - (r - s) = p - q - r + s := by ring
  rw [e2]; exact h

/-! ### The new links -/

omit [∀ i, NeZero (L i)] in
/-- The factors of the new links. -/
def ww (U : Field L) (a₀ A b₀ B : ℕ) (x : Box L) (i : Fin 4) : ℍ[ℝ] :=
  if (x 0).val ≤ a₀ + A then
    if i = 0 ∧ (x 0).val = a₀ + A then star (Om U a₀ A b₀ B x) else interp (ph a₀ A x) (hh U a₀ A b₀ B x i)
  else 1

theorem ww_right {x : Box L} (i : Fin 4) (h : a₀ + A < (x 0).val) : ww U a₀ A b₀ B x i = 1 := by
  unfold ww; rw [if_neg (by omega)]
omit [∀ i, NeZero (L i)] in
theorem ww_face {x : Box L} (h : (x 0).val = a₀ + A) : ww U a₀ A b₀ B x 0 = star (Om U a₀ A b₀ B x) := by
  unfold ww; rw [if_pos h.le, if_pos ⟨rfl, h⟩]
omit [∀ i, NeZero (L i)] in
theorem ww_left {x : Box L} {i : Fin 4} (h : (x 0).val ≤ a₀ + A) (h' : ¬ (i = 0 ∧ (x 0).val = a₀ + A)) :
    ww U a₀ A b₀ B x i = interp (ph a₀ A x) (hh U a₀ A b₀ B x i) := by
  unfold ww; rw [if_pos h, if_neg h']

/-- `U'` has the new links in `S`. -/
def New (S : Set (Box L)) (U U' : Field L) (a₀ A b₀ B : ℕ) : Prop :=
  ∀ (x : Box L) (i : Fin 4), x ∈ S → x + e i ∈ S → qt (U' (x, i)) = ww U a₀ A b₀ B x i * qt (U (x, i))

/-- The numbers: `8 D` bounds `h - 1`, `8 D' + 16 D ^ 2` the change of `h` from site to site. -/
structure Num (Λ ρ τ D D' : ℝ) : Prop where
  d1 : 4 * (Λ * τ) + 4 * (KF * ρ) ≤ D
  d2 : 16 * (Λ * τ) + 4 * (KF * ρ ^ 2) ≤ D'
  d0 : D ≤ 1/128
  t1 : τ ≤ 1/4

variable {D D' : ℝ}

theorem KF_ge : (80:ℝ) ≤ KF := by unfold KF; norm_num

theorem Num.D0 (n : Num Λ ρ τ D D') (w : Win S U A B Λ ρ τ) : 0 ≤ D := by
  have h1 := w.lam; have h2 := w.t0; have h3 := w.rho; have h4 := KF_ge
  have h5 : 0 ≤ Λ * τ := mul_nonneg (by linarith) h2
  have h6 : 0 ≤ KF * ρ := mul_nonneg (by linarith) h3
  linarith [n.d1]
theorem Num.D0' (n : Num Λ ρ τ D D') (w : Win S U A B Λ ρ τ) : 0 ≤ D' := by
  have h1 := w.lam; have h2 := w.t0; have h4 := KF_ge
  have h5 : 0 ≤ Λ * τ := mul_nonneg (by linarith) h2
  have h6 : 0 ≤ KF * ρ ^ 2 := mul_nonneg (by linarith) (sq_nonneg _)
  linarith [n.d2]
theorem Num.p1 (n : Num Λ ρ τ D D') (w : Win S U A B Λ ρ τ) : 80 * ρ ≤ 8 * D := by
  have h1 := w.lam; have h2 := w.t0; have h3 := w.rho
  have h5 : 0 ≤ Λ * τ := mul_nonneg (by linarith) h2
  have h6 := mul_le_mul_of_nonneg_right KF_ge h3
  linarith [n.d1, n.D0 w]
theorem Num.p2 (n : Num Λ ρ τ D D') (w : Win S U A B Λ ρ τ) : 80 * ρ ^ 2 ≤ 8 * D' + 16 * D ^ 2 := by
  have h1 := w.lam; have h2 := w.t0
  have h5 : 0 ≤ Λ * τ := mul_nonneg (by linarith) h2
  have h6 := mul_le_mul_of_nonneg_right KF_ge (sq_nonneg ρ)
  linarith [n.d2, n.D0' w, sq_nonneg D]

theorem hh_near' (w : Win S U A B Λ ρ τ) (n : Num Λ ρ τ D D') {x : Box L} {i : Fin 4} (hx : x ∈ S) (hi : x + e i ∈ S) :
    ‖hh U a₀ A b₀ B x i - 1‖ ≤ 8 * D := hh_near w n.d1 (by linarith [n.d0]) hx hi

theorem ww_norm (w : Win S U A B Λ ρ τ) (n : Num Λ ρ τ D D') {x : Box L} {i : Fin 4} (hx : x ∈ S) (hi : x + e i ∈ S) :
    ‖ww U a₀ A b₀ B x i‖ = 1 := by
  unfold ww; split_ifs
  · rw [Quaternion.norm_star]; exact Om_norm w hx
  · exact (interp_bounds (hh_norm w hx hi) (ph_nonneg x) (ph_le_one x) (hh_near' w n hx hi) (by linarith [n.d0])).1
  · exact norm_one

theorem exists_new (w : Win S U A B Λ ρ τ) (n : Num Λ ρ τ D D') (a₀ b₀ : ℕ) :
    ∃ U' : Field L, New S U U' a₀ A b₀ B ∧ ∀ (x : Box L) (i : Fin 4), ¬ (x ∈ S ∧ x + e i ∈ S) → U' (x, i) = U (x, i) := by
  classical
  have h : ∀ p : Box L × Fin 4, ∃ u : SU2, ((p.1 ∈ S ∧ p.1 + e p.2 ∈ S) → qt u = ww U a₀ A b₀ B p.1 p.2 * qt (U p)) ∧
      (¬ (p.1 ∈ S ∧ p.1 + e p.2 ∈ S) → u = U p) := by
    intro p
    by_cases hp : p.1 ∈ S ∧ p.1 + e p.2 ∈ S
    · obtain ⟨u, hu⟩ := qt_surj (ww U a₀ A b₀ B p.1 p.2 * qt (U p)) (by rw [norm_mul, ww_norm w n hp.1 hp.2, norm_qt, one_mul])
      exact ⟨u, fun _ => hu, fun h => absurd hp h⟩
    · exact ⟨U p, fun h => absurd h hp, fun _ => rfl⟩
  choose V h1 h2 using h
  exact ⟨V, fun x i hx hi => h1 (x, i) ⟨hx, hi⟩, fun x i hn => h2 (x, i) hn⟩

/-! ### The plaquettes of the new field -/

omit [∀ i, NeZero (L i)] in
theorem plaq_factor {x : Box L} {i j : Fin 4} {a b c d : ℍ[ℝ]} (t : ℝ)
    (h1 : qt (U' (x, i)) = a * qt (U (x, i))) (h2 : qt (U' (x + e i, j)) = b * qt (U (x + e i, j)))
    (h3 : qt (U' (x + e j, i)) = c * qt (U (x + e j, i))) (h4 : qt (U' (x, j)) = d * qt (U (x, j))) :
    t • qt (plaq U' x i j) = a * tr U x i b * (t • qt (plaq U x i j)) * star (tr U x j c) * star d := by
  have e1 := star_mul_one (norm_qt (U (x, i)))
  have e2 := star_mul_one (norm_qt (U (x, j)))
  unfold plaq tr
  simp only [qt_mul, qt_inv, star_mul, star_star, h1, h2, h3, h4, mul_smul_comm, smul_mul_assoc]
  congr 1
  generalize qt (U (x, i)) = p at *
  generalize qt (U (x + e i, j)) = q at *
  generalize qt (U (x + e j, i)) = r at *
  generalize qt (U (x, j)) = s at *
  have key : a * p * b * 1 * q * star r * star c * 1 * star s * star d
      = a * p * b * (star p * p) * q * star r * star c * 1 * star s * star d := by rw [e1]
  have key' : a * p * b * star p * p * q * star r * 1 * star c * star s * star d
      = a * p * b * star p * p * q * star r * (star s * s) * star c * star s * star d := by rw [e2]
  refine Eq.trans ?_ (key.trans (Eq.trans ?_ (key'.trans ?_))) <;> noncomm_ring

omit [∀ i, NeZero (L i)] in
theorem tr_interp (U : Field L) (x : Box L) (i : Fin 4) (φ : ℝ) (h : ℍ[ℝ]) : tr U x i (interp φ h) = interp φ (tr U x i h) := by
  have a (p q : ℍ[ℝ]) : tr U x i (p + q) = tr U x i p + tr U x i q := by unfold tr; rw [mul_add, add_mul]
  unfold interp
  rw [tr_nz, a, tr_smul, tr_sub, tr_one]
omit [∀ i, NeZero (L i)] in
theorem tr_Im (U : Field L) (x : Box L) (i : Fin 4) (q : ℍ[ℝ]) : tr U x i (Im q) = Im (tr U x i q) := by
  unfold Im; rw [tr_smul, tr_sub, tr_star]
omit [∀ i, NeZero (L i)] in
theorem tr_br (U : Field L) (x : Box L) (i : Fin 4) (p q : ℍ[ℝ]) : tr U x i (br p q) = br (tr U x i p) (tr U x i q) := by
  unfold br; rw [tr_sub, tr_mul, tr_mul]
omit [∀ i, NeZero (L i)] in
theorem tr_dist (U : Field L) (x : Box L) (i : Fin 4) (q : ℍ[ℝ]) : ‖tr U x i q - 1‖ = ‖q - 1‖ := by
  have h : tr U x i q - 1 = tr U x i (q - 1) := by rw [tr_sub, tr_one]
  rw [h, tr_norm]

/-- From `x 0 = a₀ + A` on, the plaquettes are those of `U`, conjugated. -/
theorem plaq_right (w : Win S U A B Λ ρ τ) (h' : New S U U' a₀ A b₀ B) {x : Box L} {i j : Fin 4} (hij : i ≠ j) (hx : x ∈ S)
    (hi : x + e i ∈ S) (hj : x + e j ∈ S) (h : a₀ + A ≤ (x 0).val) (t : ℝ) :
    ∃ o : ℍ[ℝ], ‖o‖ = 1 ∧ t • qt (plaq U' x i j) = star o * (t • qt (plaq U x i j)) * o := by
  have hc := w.corner x i j hij hx hi hj
  have hc' : x + e j + e i ∈ S := by rwa [add_right_comm] at hc
  have p := plaq_factor t (h' x i hx hi) (h' (x + e i : Box L) j hi hc) (h' (x + e j : Box L) i hj hc') (h' x j hx hj)
  rcases h.lt_or_eq with h1 | h1
  · refine ⟨1, norm_one, ?_⟩
    rw [p, ww_right i h1, ww_right j h1, ww_right j (lt_of_lt_of_le h1 (val0_le w hx i).1),
      ww_right i (lt_of_lt_of_le h1 (val0_le w hx j).1), tr_one, tr_one, star_one]
    simp only [one_mul, mul_one]
  · have h2 : (x 0).val = a₀ + A := h1.symm
    refine ⟨Om U a₀ A b₀ B x, Om_norm w hx, ?_⟩
    have g (y : Box L) (k : Fin 4) (hk : k ≠ 0) (hy : (y 0).val = a₀ + A) (s1 : y ∈ S) (s2 : y + e k ∈ S) :
        ww U a₀ A b₀ B y k = hh U a₀ A b₀ B y k := by
      rw [ww_left hy.le (fun h => hk h.1), ph_high w.A0 hy.ge, interp_one (hh_norm w s1 s2)]
    by_cases hi0 : i = 0
    · subst hi0
      have hj0 : j ≠ 0 := hij.symm
      have hj2 : ((x + e j : Box L) 0).val = a₀ + A := by rw [val_ne hij, h2]
      have n1 : ‖tr U x j (Om U a₀ A b₀ B (x + e j))‖ = 1 := by rw [tr_norm]; exact Om_norm w hj
      have u := mul_star_one n1
      rw [p, ww_face h2, ww_right j (by rw [val0 w hx]; omega), ww_face hj2, g x j hj0 h2 hx hj, tr_one, mul_one, tr_star, star_star]
      unfold hh
      rw [star_mul, star_star]
      generalize tr U x j (Om U a₀ A b₀ B (x + e j)) = T at u ⊢
      generalize t • qt (plaq U x 0 j) = Y
      generalize Om U a₀ A b₀ B x = o
      have k : star o * Y * (T * star T) * o = star o * Y * 1 * o := by rw [u]
      refine Eq.trans ?_ (k.trans ?_) <;> noncomm_ring
    · by_cases hj0 : j = 0
      · subst hj0
        have hi2 : ((x + e i : Box L) 0).val = a₀ + A := by rw [val_ne (Ne.symm hi0), h2]
        have n1 : ‖tr U x i (Om U a₀ A b₀ B (x + e i))‖ = 1 := by rw [tr_norm]; exact Om_norm w hi
        have u := mul_star_one n1
        rw [p, g x i hi0 h2 hx hi, ww_face hi2, ww_right i (by rw [val0 w hx]; omega), ww_face h2, tr_one, star_one, star_star, tr_star]
        unfold hh
        generalize tr U x i (Om U a₀ A b₀ B (x + e i)) = T at u ⊢
        generalize t • qt (plaq U x i 0) = Y
        generalize Om U a₀ A b₀ B x = o
        have k : star o * (T * star T) * Y * o = star o * 1 * Y * o := by rw [u]
        refine Eq.trans ?_ (k.trans ?_) <;> noncomm_ring
      · have hi2 : ((x + e i : Box L) 0).val = a₀ + A := by rw [val_ne (Ne.symm hi0), h2]
        have hj2 : ((x + e j : Box L) 0).val = a₀ + A := by rw [val_ne (Ne.symm hj0), h2]
        rw [p, g x i hi0 h2 hx hi, g (x + e i : Box L) j hj0 hi2 hi hc, g (x + e j : Box L) i hi0 hj2 hj hc', g x j hj0 h2 hx hj]
        exact hh_flat w hi hj hc t

/-- To the left of `a₀ + A` all links are interpolated. -/
theorem plaq_left (w : Win S U A B Λ ρ τ) (h' : New S U U' a₀ A b₀ B) {x : Box L} {i j : Fin 4} (hij : i ≠ j) (hx : x ∈ S)
    (hi : x + e i ∈ S) (hj : x + e j ∈ S) (h : (x 0).val < a₀ + A) (t : ℝ) :
    t • qt (plaq U' x i j) = interp (ph a₀ A x) (hh U a₀ A b₀ B x i)
      * interp (ph a₀ A (x + e i)) (tr U x i (hh U a₀ A b₀ B (x + e i : Box L) j)) * (t • qt (plaq U x i j))
      * star (interp (ph a₀ A (x + e j)) (tr U x j (hh U a₀ A b₀ B (x + e j : Box L) i)))
      * star (interp (ph a₀ A x) (hh U a₀ A b₀ B x j)) := by
  have hc := w.corner x i j hij hx hi hj
  have hc' : x + e j + e i ∈ S := by rwa [add_right_comm] at hc
  have q1 := val0_le w hx i
  have q2 := val0_le w hx j
  have p := plaq_factor t (h' x i hx hi) (h' (x + e i : Box L) j hi hc) (h' (x + e j : Box L) i hj hc') (h' x j hx hj)
  have a1 : ¬ (i = 0 ∧ (x 0).val = a₀ + A) := by rintro ⟨-, h1⟩; omega
  have a2 : ¬ (j = 0 ∧ (x 0).val = a₀ + A) := by rintro ⟨-, h1⟩; omega
  have a3 : ¬ (j = 0 ∧ ((x + e i : Box L) 0).val = a₀ + A) := by
    rintro ⟨h1, h2⟩
    rw [h1] at hij
    rw [val_ne (Ne.symm hij)] at h2; omega
  have a4 : ¬ (i = 0 ∧ ((x + e j : Box L) 0).val = a₀ + A) := by
    rintro ⟨h1, h2⟩
    rw [h1] at hij
    rw [val_ne hij] at h2; omega
  rw [p, ww_left h.le a1, ww_left h.le a2, ww_left (by omega) a3, ww_left (by omega) a4, tr_interp, tr_interp]

/-! ### The model of the curvature -/

/-- The right side of formula (3) of the note. -/
def MM (U : Field L) (a₀ A b₀ B : ℕ) (x : Box L) (i j : Fin 4) : ℍ[ℝ] :=
  (ph a₀ A x ^ 2 - ph a₀ A x) • br (Im (hh U a₀ A b₀ B x i)) (Im (hh U a₀ A b₀ B x j))
    + (ph a₀ A (x + e i) - ph a₀ A x) • Im (hh U a₀ A b₀ B x j) - (ph a₀ A (x + e j) - ph a₀ A x) • Im (hh U a₀ A b₀ B x i)

theorem MM_right (hA : 0 < A) {x : Box L} {i j : Fin 4} (h : a₀ + A ≤ (x 0).val) (hi : a₀ + A ≤ ((x + e i : Box L) 0).val)
    (hj : a₀ + A ≤ ((x + e j : Box L) 0).val) : MM U a₀ A b₀ B x i j = 0 := by
  unfold MM; rw [ph_high hA h, ph_high hA hi, ph_high hA hj]; simp

theorem scal (r : ℝ) (q : ℍ[ℝ]) (R Q : ℝ) (hr : |r| ≤ R) (hq : ‖q‖ ≤ Q) : ‖r • q‖ ≤ R * Q := by
  rw [norm_smul, Real.norm_eq_abs]; exact mul_le_mul hr hq (norm_nonneg _) ((abs_nonneg _).trans hr)

theorem model_norm {a b : ℍ[ℝ]} {c g f ε : ℝ} (ha : ‖a‖ ≤ ε) (hb : ‖b‖ ≤ ε) (hc : |c| ≤ 1) (hg : |g| ≤ ε) (hf : |f| ≤ ε) :
    ‖c • br a b + g • b - f • a‖ ≤ 4 * ε ^ 2 := by
  have ε0 : 0 ≤ ε := (norm_nonneg _).trans ha
  have b1 : ‖br a b‖ ≤ 2 * ε ^ 2 := by
    refine (norm_br_le a b).trans ?_
    have := mul_le_mul ha hb (norm_nonneg _) ε0
    nlinarith
  have t1 := scal _ _ _ _ hc b1
  have t2 := scal _ _ _ _ hg hb
  have t3 := scal _ _ _ _ hf ha
  have n1 := norm_sub_le (c • br a b + g • b) (f • a)
  have n2 := norm_add_le (c • br a b) (g • b)
  nlinarith

/-- The model changes slowly. -/
theorem model_slow {a b a' b' : ℍ[ℝ]} {c c' g g' f f' ε δ : ℝ} (ha : ‖a‖ ≤ ε) (hb : ‖b‖ ≤ ε) (hb' : ‖b'‖ ≤ ε)
    (da : ‖a' - a‖ ≤ δ) (db : ‖b' - b‖ ≤ δ) (hc : |c' - c| ≤ ε) (hc' : |c'| ≤ 1) (hg : |g' - g| ≤ δ) (hg' : |g'| ≤ ε)
    (hf : |f' - f| ≤ δ) (hf' : |f'| ≤ ε) :
    ‖(c' • br a' b' + g' • b' - f' • a') - (c • br a b + g • b - f • a)‖ ≤ 10 * (ε ^ 3 + ε * δ) := by
  have ε0 : 0 ≤ ε := (norm_nonneg _).trans ha
  have δ0 : 0 ≤ δ := (norm_nonneg _).trans da
  have e0 : (c' • br a' b' + g' • b' - f' • a') - (c • br a b + g • b - f • a)
      = ((c' - c) • br a b + c' • (br a' b' - br a b)) + (g' • (b' - b) + (g' - g) • b)
        + (-(f' • (a' - a)) + -((f' - f) • a)) := by
    simp only [sub_smul, smul_sub]; abel
  rw [e0]
  have b1 : ‖br a b‖ ≤ 2 * ε ^ 2 := by
    refine (norm_br_le a b).trans ?_
    have := mul_le_mul ha hb (norm_nonneg _) ε0
    nlinarith
  have b2 := br_near ε0 hb' ha da db
  have t1 := scal _ _ _ _ hc b1
  have t2 := scal _ _ _ _ hc' b2
  have t3 := scal _ _ _ _ hg' db
  have t4 := scal _ _ _ _ hg hb
  have t5 := scal _ _ _ _ hf' da
  have t6 := scal _ _ _ _ hf ha
  have n1 := norm_add₃_le (a := (c' - c) • br a b + c' • (br a' b' - br a b)) (b := g' • (b' - b) + (g' - g) • b)
    (c := -(f' • (a' - a)) + -((f' - f) • a))
  have n2 := norm_add_le ((c' - c) • br a b) (c' • (br a' b' - br a b))
  have n3 := norm_add_le (g' • (b' - b)) ((g' - g) • b)
  have n4 := norm_add_le (-(f' • (a' - a))) (-((f' - f) • a))
  rw [norm_neg, norm_neg] at n4
  linarith [pow_nonneg ε0 3, mul_nonneg ε0 δ0]

theorem sq_sub_abs {φ : ℝ} (h0 : 0 ≤ φ) (h1 : φ ≤ 1) : |φ ^ 2 - φ| ≤ 1 := by
  rw [abs_le]; constructor <;> nlinarith

theorem MM_norm (w : Win S U A B Λ ρ τ) (n : Num Λ ρ τ D D') {x : Box L} {i j : Fin 4} (hx : x ∈ S) (hi : x + e i ∈ S)
    (hj : x + e j ∈ S) : ‖MM U a₀ A b₀ B x i j‖ ≤ 4 * (8 * D) ^ 2 :=
  model_norm ((norm_Im_le_one _).trans (hh_near' w n hx hi)) ((norm_Im_le_one _).trans (hh_near' w n hx hj))
    (sq_sub_abs (ph_nonneg x) (ph_le_one x)) ((ph_d1 w hx i).trans (n.p1 w)) ((ph_d1 w hx j).trans (n.p1 w))

/-- The model, transported with `U`. -/
theorem MM_slow (w : Win S U A B Λ ρ τ) (n : Num Λ ρ τ D D') {x : Box L} {i j k : Fin 4} (hx : x ∈ S) (hi : x + e i ∈ S)
    (hj : x + e j ∈ S) (hk : x + e k ∈ S) (hki : x + e k + e i ∈ S) (hkj : x + e k + e j ∈ S) :
    ‖tr U x k (MM U a₀ A b₀ B (x + e k : Box L) i j) - MM U a₀ A b₀ B x i j‖
      ≤ 10 * ((8 * D) ^ 3 + 8 * D * (8 * D' + 16 * D ^ 2)) := by
  have s1 := hh_slow (a₀ := a₀) (b₀ := b₀) w n.d1 (by linarith [n.d0]) n.d2 hx hi hk hki
  have s2 := hh_slow (a₀ := a₀) (b₀ := b₀) w n.d1 (by linarith [n.d0]) n.d2 hx hj hk hkj
  have e0 : tr U x k (MM U a₀ A b₀ B (x + e k : Box L) i j)
      = (ph a₀ A (x + e k) ^ 2 - ph a₀ A (x + e k)) • br (Im (tr U x k (hh U a₀ A b₀ B (x + e k : Box L) i))) (Im (tr U x k (hh U a₀ A b₀ B (x + e k : Box L) j)))
        + (ph a₀ A (x + e k + e i) - ph a₀ A (x + e k)) • Im (tr U x k (hh U a₀ A b₀ B (x + e k : Box L) j))
        - (ph a₀ A (x + e k + e j) - ph a₀ A (x + e k)) • Im (tr U x k (hh U a₀ A b₀ B (x + e k : Box L) i)) := by
    have a (p q : ℍ[ℝ]) : tr U x k (p + q) = tr U x k p + tr U x k q := by unfold tr; rw [mul_add, add_mul]
    unfold MM
    rw [tr_sub, a, tr_smul, tr_smul, tr_smul, tr_br, tr_Im, tr_Im]
  rw [e0]
  unfold MM
  have pk := ph_d1 (a₀ := a₀) w hx k
  refine model_slow ((norm_Im_le_one _).trans (hh_near' w n hx hi)) ((norm_Im_le_one _).trans (hh_near' w n hx hj)) ?_
    ((norm_Im_sub _ _).trans s1) ((norm_Im_sub _ _).trans s2) ?_ (sq_sub_abs (ph_nonneg _) (ph_le_one _))
    ((ph_d2 w hx k i hk).trans (n.p2 w)) ((ph_d1 w hk i).trans (n.p1 w))
    ((ph_d2 w hx k j hk).trans (n.p2 w)) ((ph_d1 w hk j).trans (n.p1 w))
  · refine (norm_Im_le_one _).trans ?_
    rw [tr_dist]; exact hh_near' w n hk hkj
  · refine le_trans ?_ (pk.trans (n.p1 w))
    have q1 := ph_nonneg (a₀ := a₀) (A := A) x; have q2 := ph_le_one (a₀ := a₀) (A := A) x
    have q3 := ph_nonneg (a₀ := a₀) (A := A) (x + e k); have q4 := ph_le_one (a₀ := a₀) (A := A) (x + e k)
    generalize ph a₀ A (x + e k) = u at *
    generalize ph a₀ A x = v at *
    have e1 : u ^ 2 - u - (v ^ 2 - v) = (u - v) * (u + v - 1) := by ring
    rw [e1, abs_mul]
    have : |u + v - 1| ≤ 1 := by rw [abs_le]; constructor <;> linarith
    have := mul_le_mul_of_nonneg_left this (abs_nonneg (u - v))
    linarith

/-! ### The estimates for the new field -/

/-- A unit quaternion near 1 is as near to 1 as its imaginary part is small. -/
theorem near_of_Im {q : ℍ[ℝ]} (hq : ‖q‖ = 1) (h : ‖q - 1‖ ≤ 1) : ‖q - 1‖ ≤ 2 * ‖Im q‖ := by
  have h1 := sq_dist_one hq
  have h2 : ‖q - 1‖ ^ 2 ≤ 1 := by
    have := pow_le_pow_left₀ (norm_nonneg _) h 2
    simpa using this
  have h3 : ‖Im q‖ ^ 2 = q.imI ^ 2 + q.imJ ^ 2 + q.imK ^ 2 := by
    rw [sq, ← Quaternion.normSq_eq_norm_mul_self, Quaternion.normSq_def']
    simp [Im]; ring
  have h4 : q.re ^ 2 + q.imI ^ 2 + q.imJ ^ 2 + q.imK ^ 2 = 1 := by
    rw [← Quaternion.normSq_def', Quaternion.normSq_eq_norm_mul_self, hq, one_mul]
  have h5 : ‖q - 1‖ ^ 2 ≤ (2 * ‖Im q‖) ^ 2 := by
    rw [mul_pow, h3, h1]
    rw [h1] at h2
    nlinarith
  exact le_of_sq_le_sq₀' h5
where
  le_of_sq_le_sq₀' {a b : ℝ} (h : a ^ 2 ≤ b ^ 2) (hb : 0 ≤ b := by positivity) : a ≤ b :=
    (le_abs_self a).trans (abs_le_of_sq_le_sq h hb)

/-- The curvature of the new field, and its size. -/
theorem curv_field (w : Win S U A B Λ ρ τ) (n : Num Λ ρ τ D D') (h' : New S U U' a₀ A b₀ B) {x : Box L} {i j : Fin 4}
    (hij : i ≠ j) (hx : x ∈ S) (hi : x + e i ∈ S) (hj : x + e j ∈ S) :
    ‖Im (tw x i j • qt (plaq U' x i j)) - MM U a₀ A b₀ B x i j‖ ≤ 400 * ((8 * D) ^ 3 + 8 * D * (8 * D' + 16 * D ^ 2) + τ) ∧
    ‖tw x i j • qt (plaq U' x i j) - 1‖ ≤ 8 * (8 * D) ^ 2 + 800 * ((8 * D) ^ 3 + 8 * D * (8 * D' + 16 * D ^ 2) + τ) := by
  have D0 := n.D0 w
  have D0' := n.D0' w
  have τ0 := w.t0
  have hc := w.corner x i j hij hx hi hj
  have hc' : x + e j + e i ∈ S := by rwa [add_right_comm] at hc
  have hY := w.small x i j hij hx hi hj
  have pos : 0 ≤ (8 * D) ^ 3 + 8 * D * (8 * D' + 16 * D ^ 2) := by positivity
  rcases le_or_gt (a₀ + A) (x 0).val with h | h
  · obtain ⟨o, no, ho⟩ := plaq_right w h' hij hx hi hj h (tw x i j)
    have m0 : MM U a₀ A b₀ B x i j = 0 := MM_right w.A0 h (h.trans (val0_le w hx i).1) (h.trans (val0_le w hx j).1)
    have h1 : ‖tw x i j • qt (plaq U' x i j) - 1‖ ≤ τ := by
      rw [ho]
      have e1 : star o * (tw x i j • qt (plaq U x i j)) * o - 1 = star o * (tw x i j • qt (plaq U x i j) - 1) * o := by
        have := star_mul_one no
        rw [mul_sub, sub_mul, mul_one, this]
      rw [e1, norm_mul, norm_mul, Quaternion.norm_star, no, one_mul, mul_one]; exact hY
    refine ⟨?_, ?_⟩
    · rw [m0, sub_zero]; exact ((norm_Im_le_one _).trans h1).trans (by linarith)
    · exact h1.trans (by nlinarith [sq_nonneg D])
  · have p := plaq_left w h' hij hx hi hj h (tw x i j)
    have s1 := hh_slow (a₀ := a₀) (b₀ := b₀) w n.d1 (by linarith [n.d0]) n.d2 hx hi hj hc'
    have s2 := hh_slow (a₀ := a₀) (b₀ := b₀) w n.d1 (by linarith [n.d0]) n.d2 hx hj hi hc
    have n1 := hh_norm (a₀ := a₀) (b₀ := b₀) w hx hi
    have n2 := hh_norm (a₀ := a₀) (b₀ := b₀) w hx hj
    have n3 : ‖tr U x j (hh U a₀ A b₀ B (x + e j : Box L) i)‖ = 1 := by rw [tr_norm]; exact hh_norm w hj hc'
    have n4 : ‖tr U x i (hh U a₀ A b₀ B (x + e i : Box L) j)‖ = 1 := by rw [tr_norm]; exact hh_norm w hi hc
    have e1 := hh_near' (a₀ := a₀) (b₀ := b₀) w n hx hi
    have e2 := hh_near' (a₀ := a₀) (b₀ := b₀) w n hx hj
    have e3 : ‖tr U x j (hh U a₀ A b₀ B (x + e j : Box L) i) - 1‖ ≤ 8 * D := by rw [tr_dist]; exact hh_near' w n hj hc'
    have e4 : ‖tr U x i (hh U a₀ A b₀ B (x + e i : Box L) j) - 1‖ ≤ 8 * D := by rw [tr_dist]; exact hh_near' w n hi hc
    have fl := hh_flat (a₀ := a₀) (b₀ := b₀) w hi hj hc (tw x i j)
    have fl' : ‖hh U a₀ A b₀ B x i * tr U x i (hh U a₀ A b₀ B (x + e i : Box L) j) * (tw x i j • qt (plaq U x i j))
        * star (tr U x j (hh U a₀ A b₀ B (x + e j : Box L) i)) * star (hh U a₀ A b₀ B x j) - 1‖ ≤ τ := by
      rw [fl]
      have no := Om_norm (a₀ := a₀) (b₀ := b₀) w hx
      have e5 : star (Om U a₀ A b₀ B x) * (tw x i j • qt (plaq U x i j)) * Om U a₀ A b₀ B x - 1
          = star (Om U a₀ A b₀ B x) * (tw x i j • qt (plaq U x i j) - 1) * Om U a₀ A b₀ B x := by
        have := star_mul_one no
        rw [mul_sub, sub_mul, mul_one, this]
      rw [e5, norm_mul, norm_mul, Quaternion.norm_star, no, one_mul, mul_one]; exact hY
    have ε1 : 8 * D ≤ 1/2 := by linarith [n.d0]
    have c := curv n1 n2 n3 n4 e1 e2 e3 e4 ε1 s1 s2 hY (ph_nonneg x) (ph_le_one x) (ph_nonneg (x + e i)) (ph_le_one (x + e i))
      (ph_nonneg (x + e j)) (ph_le_one (x + e j)) ((ph_d1 (a₀ := a₀) w hx i).trans (n.p1 w)) ((ph_d1 (a₀ := a₀) w hx j).trans (n.p1 w)) fl'
    rw [← p] at c
    have c1 : ‖Im (tw x i j • qt (plaq U' x i j)) - MM U a₀ A b₀ B x i j‖ ≤ 400 * ((8 * D) ^ 3 + 8 * D * (8 * D' + 16 * D ^ 2) + τ) := c
    refine ⟨c1, ?_⟩
    obtain ⟨a1, a2, -⟩ := interp_bounds n1 (ph_nonneg (a₀ := a₀) (A := A) x) (ph_le_one x) e1 (by linarith)
    obtain ⟨b1, b2, -⟩ := interp_bounds n4 (ph_nonneg (a₀ := a₀) (A := A) (x + e i)) (ph_le_one _) e4 (by linarith)
    obtain ⟨c1', c2, -⟩ := interp_bounds n3 (ph_nonneg (a₀ := a₀) (A := A) (x + e j)) (ph_le_one _) e3 (by linarith)
    obtain ⟨d1, d2, -⟩ := interp_bounds n2 (ph_nonneg (a₀ := a₀) (A := A) x) (ph_le_one x) e2 (by linarith)
    have nY : ‖tw x i j • qt (plaq U x i j)‖ = 1 := by rw [norm_smul, Real.norm_eq_abs, tw_abs, norm_qt, one_mul]
    have nQ : ‖tw x i j • qt (plaq U' x i j)‖ = 1 := by rw [norm_smul, Real.norm_eq_abs, tw_abs, norm_qt, one_mul]
    have r3 : ‖star (interp (ph a₀ A (x + e j)) (tr U x j (hh U a₀ A b₀ B (x + e j : Box L) i)))‖ = 1 := by rw [Quaternion.norm_star, c1']
    have r4 : ‖star (interp (ph a₀ A x) (hh U a₀ A b₀ B x j))‖ = 1 := by rw [Quaternion.norm_star, d1]
    have near1 : ‖tw x i j • qt (plaq U' x i j) - 1‖ ≤ 1 := by
      rw [p]
      have t1 := dist_one_mul (a := interp (ph a₀ A x) (hh U a₀ A b₀ B x i)) b1
      have t2 := dist_one_mul (a := interp (ph a₀ A x) (hh U a₀ A b₀ B x i)
        * interp (ph a₀ A (x + e i)) (tr U x i (hh U a₀ A b₀ B (x + e i : Box L) j))) nY
      have t3 := dist_one_mul (a := interp (ph a₀ A x) (hh U a₀ A b₀ B x i)
        * interp (ph a₀ A (x + e i)) (tr U x i (hh U a₀ A b₀ B (x + e i : Box L) j)) * (tw x i j • qt (plaq U x i j))) r3
      have t4 := dist_one_mul (a := interp (ph a₀ A x) (hh U a₀ A b₀ B x i)
        * interp (ph a₀ A (x + e i)) (tr U x i (hh U a₀ A b₀ B (x + e i : Box L) j)) * (tw x i j • qt (plaq U x i j))
        * star (interp (ph a₀ A (x + e j)) (tr U x j (hh U a₀ A b₀ B (x + e j : Box L) i)))) r4
      rw [norm_star_sub_one] at t3 t4
      linarith [n.d0, n.t1]
    have q := near_of_Im nQ near1
    have m := MM_norm (a₀ := a₀) (b₀ := b₀) w n hx hi hj
    have s := norm_add_le (Im (tw x i j • qt (plaq U' x i j)) - MM U a₀ A b₀ B x i j) (MM U a₀ A b₀ B x i j)
    rw [sub_add_cancel] at s
    linarith

/-! ### Outside the core -/

/-- The core. -/
def core (a₀ A b₀ B : ℕ) (x : Box L) : Prop :=
  a₀ ≤ (x 0).val ∧ (x 0).val ≤ a₀ + A + 1 ∧ b₀ ≤ (x 1).val ∧ (x 1).val ≤ b₀ + B

open Classical in
/-- The line of signs, above the core. -/
def line (a₀ A b₀ B : ℕ) (x : Box L) (i : Fin 4) : SU2 :=
  if i = 0 ∧ (x 0).val = a₀ + A ∧ b₀ + B ≤ (x 1).val then mone else 1

theorem Om_low' {x : Box L} (h : (x 1).val ≤ b₀) : Om U a₀ A b₀ B x = (1:ℝ) • (1:ℍ[ℝ]) := by rw [one_smul]; exact Om_low h
theorem Om_high' (hB : 0 < B) {x : Box L} (h : b₀ + B ≤ (x 1).val) : Om U a₀ A b₀ B x = (-1:ℝ) • (1:ℍ[ℝ]) := by
  rw [neg_one_smul]; exact Om_high hB h

/-- Below and above the core, `h = 1`. -/
theorem hh_out (w : Win S U A B Λ ρ τ) {x : Box L} (hx : x ∈ S) (i : Fin 4)
    (h : (x 1).val < b₀ ∨ b₀ + B ≤ (x 1).val) : hh U a₀ A b₀ B x i = 1 := by
  have v := val1_le w hx i
  rcases h with h | h
  · exact hh_const (s := 1) (by norm_num) (Om_low' (by omega)) (Om_low' (by omega))
  · exact hh_const (s := -1) (by norm_num) (Om_high' w.B0 h) (Om_high' w.B0 (by omega))

theorem ww_out (w : Win S U A B Λ ρ τ) {x : Box L} {i : Fin 4} (hx : x ∈ S)
    (h : ¬ (core a₀ A b₀ B x ∧ core a₀ A b₀ B (x + e i))) : ww U a₀ A b₀ B x i = qt (line a₀ A b₀ B x i) := by
  have v0 := val0_le w hx i
  have v1 := val1_le w hx i
  by_cases c0 : a₀ + A < (x 0).val
  · have l : line a₀ A b₀ B x i = 1 := by unfold line; rw [if_neg]; rintro ⟨-, h1, -⟩; omega
    rw [ww_right i c0, l, qt_one]
  have c0' : (x 0).val ≤ a₀ + A := by omega
  by_cases f : i = 0 ∧ (x 0).val = a₀ + A
  · obtain ⟨rfl, f2⟩ := f
    rw [ww_face f2]
    by_cases c2 : b₀ + B ≤ (x 1).val
    · have l : line a₀ A b₀ B x 0 = mone := by unfold line; rw [if_pos ⟨rfl, f2, c2⟩]
      rw [l, qt_mone, Om_high w.B0 c2, star_neg, star_one]
    · have l : line a₀ A b₀ B x 0 = 1 := by unfold line; rw [if_neg]; rintro ⟨-, -, h1⟩; exact c2 h1
      have c1 : (x 1).val ≤ b₀ := by
        by_contra c3
        apply h
        unfold core
        have v := val0 w hx
        have v' : ((x + e 0 : Box L) 1).val = (x 1).val := val_ne (by decide) x
        rw [v, v']
        omega
      rw [l, qt_one, Om_low c1, star_one]
  · have l : line a₀ A b₀ B x i = 1 := by unfold line; rw [if_neg]; rintro ⟨h1, h2, -⟩; exact f ⟨h1, h2⟩
    rw [ww_left c0' f, l, qt_one]
    by_cases c1 : (x 1).val < b₀ ∨ b₀ + B ≤ (x 1).val
    · rw [hh_out w hx i c1, interp_at_one]
    · have c3 : (x 0).val < a₀ := by
        by_contra c4
        apply h
        unfold core
        have c5 : b₀ ≤ (x 1).val ∧ (x 1).val < b₀ + B := by
          constructor
          · by_contra c6; exact c1 (Or.inl (by omega))
          · by_contra c6; exact c1 (Or.inr (by omega))
        omega
      rw [ph_low c3.le, interp_zero]

theorem MM_out (w : Win S U A B Λ ρ τ) {x : Box L} (i j : Fin 4) (hx : x ∈ S) (h : ¬ core a₀ A b₀ B x) :
    MM U a₀ A b₀ B x i j = 0 := by
  have vi := val0_le w hx i
  have vj := val0_le w hx j
  by_cases c0 : a₀ + A ≤ (x 0).val
  · exact MM_right w.A0 c0 (by omega) (by omega)
  by_cases c1 : (x 0).val < a₀
  · unfold MM
    rw [ph_low (x := x) (by omega), ph_low (x := x + e i) (by omega), ph_low (x := x + e j) (by omega)]; simp
  have c2 : (x 1).val < b₀ ∨ b₀ + B ≤ (x 1).val := by
    by_contra c3
    have c4 := not_or.1 c3
    apply h; unfold core; omega
  unfold MM
  rw [hh_out w hx i c2, hh_out w hx j c2, Im_one]
  simp [br]

/-! ### The statement with numbers -/

/-- **Lemma 1 of the note, with the numbers `D`, `D'`.** -/
theorem vortex_num (w : Win S U A B Λ ρ τ) (n : Num Λ ρ τ D D') (a₀ b₀ : ℕ) :
    ∃ (U' : Field L) (M : Box L → Fin 4 → Fin 4 → ℍ[ℝ]),
      (∀ (x : Box L) (i : Fin 4), ¬ (x ∈ S ∧ x + e i ∈ S) → U' (x, i) = U (x, i)) ∧
      (∀ (x : Box L) (i : Fin 4), x ∈ S → x + e i ∈ S → ¬ (core a₀ A b₀ B x ∧ core a₀ A b₀ B (x + e i)) →
        U' (x, i) = line a₀ A b₀ B x i * U (x, i)) ∧
      (∀ (x : Box L) (i j : Fin 4), i ≠ j → x ∈ S → x + e i ∈ S → x + e j ∈ S →
        ‖tw x i j • qt (plaq U' x i j) - 1‖ ≤ 8 * (8 * D) ^ 2 + 800 * ((8 * D) ^ 3 + 8 * D * (8 * D' + 16 * D ^ 2) + τ) ∧
        ‖Im (tw x i j • qt (plaq U' x i j)) - M x i j‖ ≤ 400 * ((8 * D) ^ 3 + 8 * D * (8 * D' + 16 * D ^ 2) + τ) ∧
        ‖M x i j‖ ≤ 4 * (8 * D) ^ 2) ∧
      (∀ (x : Box L) (i j : Fin 4), x ∈ S → ¬ core a₀ A b₀ B x → M x i j = 0) ∧
      (∀ (x : Box L) (i j k : Fin 4), x ∈ S → x + e i ∈ S → x + e j ∈ S → x + e k ∈ S → x + e k + e i ∈ S → x + e k + e j ∈ S →
        ‖tr U' x k (M (x + e k : Box L) i j) - M x i j‖ ≤ 26 * ((8 * D) ^ 3 + 8 * D * (8 * D' + 16 * D ^ 2))) := by
  obtain ⟨U', h', hout⟩ := exists_new w n a₀ b₀
  have D0 := n.D0 w
  have D0' := n.D0' w
  refine ⟨U', MM U a₀ A b₀ B, hout, ?_, ?_, ?_, ?_⟩
  · intro x i hx hi hc
    apply qt_injective
    rw [h' x i hx hi, qt_mul, ww_out w hx hc]
  · intro x i j hij hx hi hj
    have c := curv_field w n h' hij hx hi hj
    exact ⟨c.2, c.1, MM_norm w n hx hi hj⟩
  · intro x i j hx hc
    exact MM_out w i j hx hc
  · intro x i j k hx hi hj hk hki hkj
    have s := MM_slow (a₀ := a₀) (b₀ := b₀) w n hx hi hj hk hki hkj
    have pos : 0 ≤ 8 * D * (8 * D' + 16 * D ^ 2) := by positivity
    -- the transport with the new link
    have e1 : tr U' x k (MM U a₀ A b₀ B (x + e k : Box L) i j)
        = ww U a₀ A b₀ B x k * tr U x k (MM U a₀ A b₀ B (x + e k : Box L) i j) * star (ww U a₀ A b₀ B x k) := by
      unfold tr
      rw [qt_inv, qt_inv, h' x k hx hk, star_mul]
      generalize qt (U (x, k)) = u
      noncomm_ring
    have d : ‖tr U' x k (MM U a₀ A b₀ B (x + e k : Box L) i j) - tr U x k (MM U a₀ A b₀ B (x + e k : Box L) i j)‖ ≤ 16 * (8 * D) ^ 3 := by
      have q0 : 0 ≤ 16 * (8 * D) ^ 3 := by positivity
      by_cases c : a₀ + A ≤ ((x + e k : Box L) 0).val
      · have z : MM U a₀ A b₀ B (x + e k : Box L) i j = 0 :=
          MM_right w.A0 c (c.trans (val0_le w hk i).1) (c.trans (val0_le w hk j).1)
        have z' (V : Field L) : tr V x k (0:ℍ[ℝ]) = 0 := by unfold tr; rw [mul_zero, zero_mul]
        rw [z, z', z', sub_zero, norm_zero]; exact q0
      · have v := val0_le w hx k
        have wl : ww U a₀ A b₀ B x k = interp (ph a₀ A x) (hh U a₀ A b₀ B x k) :=
          ww_left (by omega) (by rintro ⟨-, h1⟩; omega)
        obtain ⟨w1, w2, -⟩ := interp_bounds (hh_norm (a₀ := a₀) (b₀ := b₀) w hx hk) (ph_nonneg (a₀ := a₀) (A := A) x) (ph_le_one x)
          (hh_near' w n hx hk) (by linarith [n.d0])
        have m := MM_norm (a₀ := a₀) (b₀ := b₀) w n hk hki hkj
        rw [← tr_norm U x k] at m
        rw [e1, wl]
        generalize interp (ph a₀ A x) (hh U a₀ A b₀ B x k) = g at w1 w2 ⊢
        generalize tr U x k (MM U a₀ A b₀ B (x + e k : Box L) i j) = T at m ⊢
        have ng : ‖star g‖ = 1 := by rw [Quaternion.norm_star, w1]
        have e2 : g * T * star g - T = (g - 1) * T * star g + T * (star g - 1) := by noncomm_ring
        rw [e2]
        refine (norm_add_le _ _).trans ?_
        rw [norm_mul, norm_mul, norm_mul, ng, mul_one, norm_star_sub_one]
        have p1 := mul_le_mul w2 m (norm_nonneg _) (by positivity)
        have p2 := mul_le_mul m w2 (norm_nonneg _) (by positivity)
        calc ‖g - 1‖ * ‖T‖ + ‖T‖ * ‖g - 1‖ ≤ 2 * (8 * D) * (4 * (8 * D) ^ 2) + 4 * (8 * D) ^ 2 * (2 * (8 * D)) := add_le_add p1 p2
          _ = 16 * (8 * D) ^ 3 := by ring
    have t := norm_add_le (tr U' x k (MM U a₀ A b₀ B (x + e k : Box L) i j) - tr U x k (MM U a₀ A b₀ B (x + e k : Box L) i j))
      (tr U x k (MM U a₀ A b₀ B (x + e k : Box L) i j) - MM U a₀ A b₀ B x i j)
    rw [sub_add_sub_cancel] at t
    linarith

/-- The constant. -/
def CV (R : ℝ) : ℝ := 10 ^ 9 * KF ^ 3 * R

/-- The arithmetic of the constants. -/
theorem const {R : ℝ} (hR : 1 ≤ R) (hΛ : 1 ≤ Λ) (t0 : 0 ≤ τ) (r0 : 0 ≤ ρ) (r1 : ρ ≤ 1) (hr : Λ * ρ ≤ R) (hl : Λ ^ 2 * τ ≤ 1/20) :
    (8 * (4 * (Λ * τ) + 4 * (KF * ρ))) ^ 2 ≤ 2048 * (KF ^ 3 * R) * (ρ ^ 2 + τ) ∧
    (8 * (4 * (Λ * τ) + 4 * (KF * ρ))) ^ 3
      + 8 * (4 * (Λ * τ) + 4 * (KF * ρ)) * (8 * (16 * (Λ * τ) + 4 * (KF * ρ ^ 2)) + 16 * (4 * (Λ * τ) + 4 * (KF * ρ)) ^ 2)
      ≤ 200000 * (KF ^ 3 * R) * (ρ ^ 3 + τ) := by
  have hK : (1:ℝ) ≤ KF := by linarith [KF_ge]
  generalize KF = K at *
  obtain ⟨T, hT⟩ : ∃ T, T = Λ * τ := ⟨_, rfl⟩
  have T0 : 0 ≤ T := by rw [hT]; exact mul_nonneg (by linarith) t0
  have T1 : T ^ 2 ≤ τ := by
    have : T ^ 2 = Λ ^ 2 * τ * τ := by rw [hT]; ring
    rw [this]; nlinarith
  have T2 : T ≤ 1 := by
    have : T ≤ Λ ^ 2 * τ := by rw [hT]; exact mul_le_mul_of_nonneg_right (by nlinarith) t0
    linarith
  have T3 : ρ * T ≤ R * τ := by
    have : ρ * T = Λ * ρ * τ := by rw [hT]; ring
    rw [this]; exact mul_le_mul_of_nonneg_right hr t0
  have T4 : T ^ 3 ≤ τ := by nlinarith [sq_nonneg T]
  rw [← hT]
  have K0 : 0 ≤ K := by linarith
  have K2 : K ≤ K ^ 2 := by nlinarith
  have K3 : K ^ 2 ≤ K ^ 3 := by nlinarith [sq_nonneg K]
  have Q1 : K ^ 3 ≤ K ^ 3 * R := by nlinarith [pow_nonneg K0 3]
  have Q2 : 1 ≤ K ^ 3 := by linarith
  have Q0 : 0 ≤ K ^ 3 * R := by positivity
  have r2 : 0 ≤ ρ ^ 2 := sq_nonneg _
  have r3 : 0 ≤ ρ ^ 3 := by positivity
  -- products with the constant
  have m1 : K ^ 2 * ρ ^ 2 ≤ K ^ 3 * R * ρ ^ 2 := mul_le_mul_of_nonneg_right (K3.trans Q1) r2
  have m2 : τ ≤ K ^ 3 * R * τ := by nlinarith
  have m3 : K ^ 3 * ρ ^ 3 ≤ K ^ 3 * R * ρ ^ 3 := mul_le_mul_of_nonneg_right Q1 r3
  have m4 : K * (R * τ) ≤ K ^ 3 * R * τ := by
    have : K * (R * τ) = K * (R * τ) := rfl
    calc K * (R * τ) ≤ K ^ 3 * (R * τ) := mul_le_mul_of_nonneg_right (K2.trans K3) (by positivity)
      _ = K ^ 3 * R * τ := by ring
  have m5 : K ^ 2 * ρ ^ 3 ≤ K ^ 3 * R * ρ ^ 3 := mul_le_mul_of_nonneg_right (K3.trans Q1) r3
  -- the sum of the two terms, squared and cubed
  have Kρ : 0 ≤ K * ρ := mul_nonneg K0 r0
  have s2 : (T + K * ρ) ^ 2 ≤ 2 * (T ^ 2 + K ^ 2 * ρ ^ 2) := by nlinarith [sq_nonneg (T - K * ρ)]
  have s3 : (T + K * ρ) ^ 3 ≤ 4 * (T ^ 3 + K ^ 3 * ρ ^ 3) := by
    have h1 : 0 ≤ (T + K * ρ) * (T - K * ρ) ^ 2 := by positivity
    nlinarith
  constructor
  · have e1 : (8 * (4 * T + 4 * (K * ρ))) ^ 2 = 1024 * (T + K * ρ) ^ 2 := by ring
    rw [e1]
    calc 1024 * (T + K * ρ) ^ 2 ≤ 1024 * (2 * (T ^ 2 + K ^ 2 * ρ ^ 2)) := by linarith
      _ ≤ 2048 * (K ^ 3 * R * τ + K ^ 3 * R * ρ ^ 2) := by linarith
      _ = 2048 * (K ^ 3 * R) * (ρ ^ 2 + τ) := by ring
  · have e1 : (8 * (4 * T + 4 * (K * ρ))) ^ 3
        + 8 * (4 * T + 4 * (K * ρ)) * (8 * (16 * T + 4 * (K * ρ ^ 2)) + 16 * (4 * T + 4 * (K * ρ)) ^ 2)
        = 40960 * (T + K * ρ) ^ 3 + 4096 * (T ^ 2 + K * (ρ * T)) + 1024 * (K * (ρ * (ρ * T)) + K ^ 2 * ρ ^ 3) := by ring
    rw [e1]
    have a1 : K * (ρ * T) ≤ K ^ 3 * R * τ := (mul_le_mul_of_nonneg_left T3 K0).trans m4
    have a2 : K * (ρ * (ρ * T)) ≤ K ^ 3 * R * τ := by
      have h1 : ρ * (ρ * T) ≤ 1 * (ρ * T) := mul_le_mul_of_nonneg_right r1 (mul_nonneg r0 T0)
      rw [one_mul] at h1
      exact (mul_le_mul_of_nonneg_left h1 K0).trans a1
    calc 40960 * (T + K * ρ) ^ 3 + 4096 * (T ^ 2 + K * (ρ * T)) + 1024 * (K * (ρ * (ρ * T)) + K ^ 2 * ρ ^ 3)
        ≤ 40960 * (4 * (K ^ 3 * R * τ + K ^ 3 * R * ρ ^ 3)) + 4096 * (K ^ 3 * R * τ + K ^ 3 * R * τ)
          + 1024 * (K ^ 3 * R * τ + K ^ 3 * R * ρ ^ 3) := by linarith
      _ ≤ 200000 * (K ^ 3 * R) * (ρ ^ 3 + τ) := by
          have z1 : 0 ≤ K ^ 3 * R * τ := mul_nonneg Q0 t0
          have z2 : 0 ≤ K ^ 3 * R * ρ ^ 3 := mul_nonneg Q0 r3
          linarith

/-- **Lemma 1 of the note.**  A vortex can be put on every field with small plaquettes. -/
theorem vortex {R : ℝ} (hR : 1 ≤ R) (w : Win S U A B Λ ρ τ) (hr : Λ * ρ ≤ R) (hs : 4 * (Λ * τ) + 4 * (KF * ρ) ≤ 1/128)
    (ht : τ ≤ 1/4) (a₀ b₀ : ℕ) :
    ∃ (U' : Field L) (M : Box L → Fin 4 → Fin 4 → ℍ[ℝ]),
      (∀ (x : Box L) (i : Fin 4), ¬ (x ∈ S ∧ x + e i ∈ S) → U' (x, i) = U (x, i)) ∧
      (∀ (x : Box L) (i : Fin 4), x ∈ S → x + e i ∈ S → ¬ (core a₀ A b₀ B x ∧ core a₀ A b₀ B (x + e i)) →
        U' (x, i) = line a₀ A b₀ B x i * U (x, i)) ∧
      (∀ (x : Box L) (i j : Fin 4), i ≠ j → x ∈ S → x + e i ∈ S → x + e j ∈ S →
        ‖tw x i j • qt (plaq U' x i j) - 1‖ ≤ CV R * (ρ ^ 2 + τ) ∧
        ‖Im (tw x i j • qt (plaq U' x i j)) - M x i j‖ ≤ CV R * (ρ ^ 3 + τ) ∧ ‖M x i j‖ ≤ CV R * (ρ ^ 2 + τ)) ∧
      (∀ (x : Box L) (i j : Fin 4), x ∈ S → ¬ core a₀ A b₀ B x → M x i j = 0) ∧
      (∀ (x : Box L) (i j k : Fin 4), x ∈ S → x + e i ∈ S → x + e j ∈ S → x + e k ∈ S → x + e k + e i ∈ S → x + e k + e j ∈ S →
        ‖tr U' x k (M (x + e k : Box L) i j) - M x i j‖ ≤ CV R * (ρ ^ 3 + τ)) := by
  have hK := KF_ge
  have r0 := w.rho
  have t0 := w.t0
  have r1 : ρ ≤ 1 := by
    have h1 : 0 ≤ Λ * τ := mul_nonneg (by linarith [w.lam]) t0
    have h2 := mul_le_mul_of_nonneg_right hK r0
    linarith
  obtain ⟨c1, c2⟩ := const hR w.lam t0 r0 r1 hr w.lt
  have n : Num Λ ρ τ (4 * (Λ * τ) + 4 * (KF * ρ)) (16 * (Λ * τ) + 4 * (KF * ρ ^ 2)) := ⟨le_rfl, le_rfl, hs, ht⟩
  obtain ⟨U', M, h1, h2, h3, h4, h5⟩ := vortex_num w n a₀ b₀
  have Q : 1 ≤ KF ^ 3 * R := by
    have : (1:ℝ) ≤ KF ^ 3 := one_le_pow₀ (by linarith)
    nlinarith
  have hC : CV R = 10 ^ 9 * (KF ^ 3 * R) := by unfold CV; ring
  have r3 : ρ ^ 3 ≤ ρ ^ 2 := by nlinarith [sq_nonneg ρ]
  have r2 : 0 ≤ ρ ^ 2 := sq_nonneg _
  have r3' : 0 ≤ ρ ^ 3 := by positivity
  generalize (8 * (4 * (Λ * τ) + 4 * (KF * ρ))) ^ 2 = X2 at *
  generalize (8 * (4 * (Λ * τ) + 4 * (KF * ρ))) ^ 3
      + 8 * (4 * (Λ * τ) + 4 * (KF * ρ)) * (8 * (16 * (Λ * τ) + 4 * (KF * ρ ^ 2)) + 16 * (4 * (Λ * τ) + 4 * (KF * ρ)) ^ 2) = X3 at *
  rw [hC]
  generalize KF ^ 3 * R = Z at *
  have z1 : τ ≤ Z * τ := by nlinarith
  have z2 : 0 ≤ Z * τ := by nlinarith
  have z3 : 0 ≤ Z * ρ ^ 3 := mul_nonneg (by linarith) r3'
  have z4 : Z * ρ ^ 3 ≤ Z * ρ ^ 2 := mul_le_mul_of_nonneg_left r3 (by linarith)
  refine ⟨U', M, h1, h2, ?_, h4, ?_⟩
  · intro x i j hij hx hi hj
    obtain ⟨a1, a2, a3⟩ := h3 x i j hij hx hi hj
    refine ⟨a1.trans ?_, a2.trans ?_, a3.trans ?_⟩
    · nlinarith
    · nlinarith
    · nlinarith
  · intro x i j k hx hi hj hk hki hkj
    refine (h5 x i j k hx hi hj hk hki hkj).trans ?_
    nlinarith

end YMR110sd
#print axioms YMR110sd.vortex
