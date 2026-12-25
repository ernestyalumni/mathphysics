import Mathlib
/-!
# YM-R110sd, part 1: products of unit quaternions near 1, and the curvature of an interpolated field

* `Im q`: the imaginary part.  `Im_mul`: the imaginary part of a product; `prod2`, `prod4`: to second order, for unit
  quaternions near 1, with an error of third order.
* `interp φ h`: the normalized chord between 1 and `h`.
* `curv`: formula (3) of the note.  If `h` is a pure gauge up to `τ`, then the plaquette of the interpolated links has the
  imaginary part `(φ² - φ) [a, b] + (φi - φ) b - (φj - φ) a` up to `ε³ + ε δ + τ`.  Here `δ` bounds the change of `h` from
  site to site; it enters only with the factor `ε`.

Needs Mathlib only.
-/
set_option autoImplicit false
set_option maxHeartbeats 400000
noncomputable section
namespace YMR110sd
open Quaternion

/-- The imaginary part. -/
def Im (q : ℍ[ℝ]) : ℍ[ℝ] := (2:ℝ)⁻¹ • (q - star q)

/-- The commutator. -/
def br (a b : ℍ[ℝ]) : ℍ[ℝ] := a * b - b * a

theorem Im_add (p q : ℍ[ℝ]) : Im (p + q) = Im p + Im q := by
  ext <;> simp [Im] <;> ring
theorem Im_sub (p q : ℍ[ℝ]) : Im (p - q) = Im p - Im q := by
  ext <;> simp [Im] <;> ring
theorem Im_smul (r : ℝ) (q : ℍ[ℝ]) : Im (r • q) = r • Im q := by
  ext <;> simp [Im] <;> ring
theorem Im_one : Im 1 = 0 := by
  ext <;> simp [Im]
theorem Im_star (q : ℍ[ℝ]) : Im (star q) = -Im q := by
  ext <;> simp [Im] <;> ring

theorem norm_Im_le (q : ℍ[ℝ]) : ‖Im q‖ ≤ ‖q‖ := by
  unfold Im
  have h := norm_sub_le q (star q)
  rw [Quaternion.norm_star] at h
  have h2 : ‖(2:ℝ)⁻¹‖ = 1/2 := by norm_num
  rw [norm_smul, h2]; linarith

theorem norm_Im_le_one (q : ℍ[ℝ]) : ‖Im q‖ ≤ ‖q - 1‖ := by
  have h := norm_Im_le (q - 1)
  rwa [Im_sub, Im_one, sub_zero] at h

theorem norm_Im_sub (p q : ℍ[ℝ]) : ‖Im p - Im q‖ ≤ ‖p - q‖ := by
  rw [← Im_sub]; exact norm_Im_le _

theorem sq_dist_one {w : ℍ[ℝ]} (hw : ‖w‖ = 1) : ‖w - 1‖ ^ 2 = 2 * (1 - w.re) := by
  have h1 : Quaternion.normSq w = 1 := by rw [Quaternion.normSq_eq_norm_mul_self, hw]; norm_num
  have h2 : ‖w - 1‖ ^ 2 = Quaternion.normSq (w - 1) := by rw [Quaternion.normSq_eq_norm_mul_self, sq]
  rw [h2, Quaternion.normSq_def']
  rw [Quaternion.normSq_def'] at h1
  simp
  linear_combination h1

/-- The imaginary part of a product. -/
theorem Im_mul (a b : ℍ[ℝ]) :
    Im (a * b) = Im a + Im b + (2:ℝ)⁻¹ • br (Im a) (Im b) - (1 - a.re) • Im b - (1 - b.re) • Im a := by
  ext <;> simp [Im, br] <;> ring

theorem norm_br_le (x y : ℍ[ℝ]) : ‖br x y‖ ≤ 2 * ‖x‖ * ‖y‖ := by
  unfold br
  refine (norm_sub_le _ _).trans ?_
  rw [norm_mul, norm_mul]; linarith [mul_comm ‖x‖ ‖y‖]

theorem br_sub (x y x' y' : ℍ[ℝ]) : br x y - br x' y' = br (x - x') y + br x' (y - y') := by
  unfold br; noncomm_ring

/-- The commutator is Lipschitz. -/
theorem br_near {x y x' y' : ℍ[ℝ]} {M η : ℝ} (hM : 0 ≤ M) (h1 : ‖y‖ ≤ M) (h2 : ‖x'‖ ≤ M)
    (h3 : ‖x - x'‖ ≤ η) (h4 : ‖y - y'‖ ≤ η) : ‖br x y - br x' y'‖ ≤ 4 * M * η := by
  rw [br_sub]
  have hη : 0 ≤ η := (norm_nonneg _).trans h3
  have a1 := norm_br_le (x - x') y
  have a2 := norm_br_le x' (y - y')
  have b1 : ‖x - x'‖ * ‖y‖ ≤ η * M := mul_le_mul h3 h1 (norm_nonneg _) hη
  have b2 : ‖x'‖ * ‖y - y'‖ ≤ M * η := mul_le_mul h2 h4 (norm_nonneg _) hM
  have a3 := norm_add_le (br (x - x') y) (br x' (y - y'))
  nlinarith

theorem dist_one_mul {a b : ℍ[ℝ]} (hb : ‖b‖ = 1) : ‖a * b - 1‖ ≤ ‖a - 1‖ + ‖b - 1‖ := by
  have e : a * b - 1 = (a - 1) * b + (b - 1) := by noncomm_ring
  rw [e]
  refine (norm_add_le _ _).trans ?_
  rw [norm_mul, hb, mul_one]

theorem norm_mul_one {a b : ℍ[ℝ]} (ha : ‖a‖ = 1) (hb : ‖b‖ = 1) : ‖a * b‖ = 1 := by
  rw [norm_mul, ha, hb, one_mul]

/-- Two factors. -/
theorem prod2 {a b : ℍ[ℝ]} {ε : ℝ} (ha : ‖a‖ = 1) (hb : ‖b‖ = 1) (h1 : ‖a - 1‖ ≤ ε) (h2 : ‖b - 1‖ ≤ ε) :
    ‖Im (a * b) - (Im a + Im b + (2:ℝ)⁻¹ • br (Im a) (Im b))‖ ≤ ε ^ 3 := by
  have hε : 0 ≤ ε := (norm_nonneg _).trans h1
  have e : Im (a * b) - (Im a + Im b + (2:ℝ)⁻¹ • br (Im a) (Im b)) = -((1 - a.re) • Im b + (1 - b.re) • Im a) := by
    rw [Im_mul]; abel
  have sa := sq_dist_one ha
  have sb := sq_dist_one hb
  have qa : ‖a - 1‖ ^ 2 ≤ ε ^ 2 := pow_le_pow_left₀ (norm_nonneg _) h1 2
  have qb : ‖b - 1‖ ^ 2 ≤ ε ^ 2 := pow_le_pow_left₀ (norm_nonneg _) h2 2
  have pa : 0 ≤ 1 - a.re := by nlinarith [sq_nonneg ‖a - 1‖]
  have pb : 0 ≤ 1 - b.re := by nlinarith [sq_nonneg ‖b - 1‖]
  have ia := (norm_Im_le_one a).trans h1
  have ib := (norm_Im_le_one b).trans h2
  rw [e, norm_neg]
  refine (norm_add_le _ _).trans ?_
  rw [norm_smul, norm_smul, Real.norm_of_nonneg pa, Real.norm_of_nonneg pb]
  have m1 : (1 - a.re) * ‖Im b‖ ≤ (ε ^ 2 / 2) * ε :=
    mul_le_mul (by linarith) ib (norm_nonneg _) (by positivity)
  have m2 : (1 - b.re) * ‖Im a‖ ≤ (ε ^ 2 / 2) * ε :=
    mul_le_mul (by linarith) ia (norm_nonneg _) (by positivity)
  calc (1 - a.re) * ‖Im b‖ + (1 - b.re) * ‖Im a‖ ≤ (ε ^ 2 / 2) * ε + (ε ^ 2 / 2) * ε := add_le_add m1 m2
    _ = ε ^ 3 := by ring

/-- Four factors. -/
theorem prod4 {a b c d : ℍ[ℝ]} {ε : ℝ} (ha : ‖a‖ = 1) (hb : ‖b‖ = 1) (hc : ‖c‖ = 1) (hd : ‖d‖ = 1)
    (h1 : ‖a - 1‖ ≤ ε) (h2 : ‖b - 1‖ ≤ ε) (h3 : ‖c - 1‖ ≤ ε) (h4 : ‖d - 1‖ ≤ ε) (hε1 : ε ≤ 1) :
    ‖Im (a * b * (c * d)) - (Im a + Im b + (Im c + Im d)
      + (2:ℝ)⁻¹ • (br (Im a) (Im b) + br (Im c) (Im d) + br (Im a + Im b) (Im c + Im d)))‖ ≤ 18 * ε ^ 3 := by
  have hε : 0 ≤ ε := (norm_nonneg _).trans h1
  have nA := norm_mul_one ha hb
  have nB := norm_mul_one hc hd
  have dA : ‖a * b - 1‖ ≤ 2 * ε := (dist_one_mul hb).trans (by linarith)
  have dB : ‖c * d - 1‖ ≤ 2 * ε := (dist_one_mul hd).trans (by linarith)
  have pA := prod2 ha hb h1 h2
  have pB := prod2 hc hd h3 h4
  have pAB := prod2 nA nB dA dB
  obtain ⟨A, hA⟩ : ∃ A, A = Im (a * b) := ⟨_, rfl⟩
  obtain ⟨B, hB⟩ : ∃ B, B = Im (c * d) := ⟨_, rfl⟩
  obtain ⟨T, hT⟩ : ∃ T, T = Im (a * b * (c * d)) := ⟨_, rfl⟩
  have iA : ‖A‖ ≤ 2 * ε := by rw [hA]; exact (norm_Im_le_one _).trans dA
  have iB : ‖B‖ ≤ 2 * ε := by rw [hB]; exact (norm_Im_le_one _).trans dB
  have ia := (norm_Im_le_one a).trans h1
  have ib := (norm_Im_le_one b).trans h2
  have ic := (norm_Im_le_one c).trans h3
  have id' := (norm_Im_le_one d).trans h4
  rw [← hA] at pA; rw [← hB] at pB; rw [← hA, ← hB, ← hT] at pAB; rw [← hT]
  generalize Im a = u at *
  generalize Im b = v at *
  generalize Im c = u' at *
  generalize Im d = v' at *
  have half : ‖(2:ℝ)⁻¹‖ = 1/2 := by norm_num
  have e2 : ε ^ 3 ≤ ε ^ 2 := by nlinarith [sq_nonneg ε]
  have near (x y z : ℍ[ℝ]) (hx : ‖x‖ ≤ ε) (hy : ‖y‖ ≤ ε) (h : ‖z - (x + y + (2:ℝ)⁻¹ • br x y)‖ ≤ ε ^ 3) :
      ‖z - (x + y)‖ ≤ 2 * ε ^ 2 := by
    have e : z - (x + y) = (z - (x + y + (2:ℝ)⁻¹ • br x y)) + (2:ℝ)⁻¹ • br x y := by abel
    rw [e]
    refine (norm_add_le _ _).trans ?_
    rw [norm_smul, half]
    have b1 := norm_br_le x y
    have b2 : ‖x‖ * ‖y‖ ≤ ε * ε := mul_le_mul hx hy (norm_nonneg _) hε
    nlinarith
  have n1 := near u v A ia ib pA
  have n2 := near u' v' B ic id' pB
  have uv : ‖u + v‖ ≤ 2 * ε := (norm_add_le _ _).trans (by linarith)
  have b := br_near (by positivity : (0:ℝ) ≤ 2 * ε) iB uv n1 n2
  have e : T - (u + v + (u' + v') + (2:ℝ)⁻¹ • (br u v + br u' v' + br (u + v) (u' + v')))
      = (T - (A + B + (2:ℝ)⁻¹ • br A B)) + (A - (u + v + (2:ℝ)⁻¹ • br u v)) + (B - (u' + v' + (2:ℝ)⁻¹ • br u' v'))
        + (2:ℝ)⁻¹ • (br A B - br (u + v) (u' + v')) := by
    simp only [smul_add, smul_sub]; abel
  rw [e]
  refine (norm_add_le _ _).trans ?_
  refine (add_le_add_left (norm_add₃_le) _).trans ?_
  rw [norm_smul, half]
  have c1 : (2 * ε) ^ 3 = 8 * ε ^ 3 := by ring
  have c2 : 4 * (2 * ε) * (2 * ε ^ 2) = 16 * ε ^ 3 := by ring
  rw [c1] at pAB; rw [c2] at b
  linarith

/-! ### The interpolation between 1 and a unit quaternion -/

/-- The normalized quaternion. -/
def nz (q : ℍ[ℝ]) : ℍ[ℝ] := ‖q‖⁻¹ • q

theorem norm_nz {q : ℍ[ℝ]} (h : q ≠ 0) : ‖nz q‖ = 1 := by
  unfold nz; rw [norm_smul, norm_inv, norm_norm, inv_mul_cancel₀ (norm_ne_zero_iff.2 h)]

/-- The normalized chord between 1 and `h`. -/
def interp (φ : ℝ) (h : ℍ[ℝ]) : ℍ[ℝ] := nz (1 + φ • (h - 1))

theorem interp_zero (h : ℍ[ℝ]) : interp 0 h = 1 := by
  unfold interp nz; simp

theorem interp_one {h : ℍ[ℝ]} (hh : ‖h‖ = 1) : interp 1 h = h := by
  unfold interp nz
  have e : (1:ℍ[ℝ]) + (1:ℝ) • (h - 1) = h := by rw [one_smul]; abel
  rw [e, hh]; simp

theorem interp_at_one (φ : ℝ) : interp φ 1 = 1 := by
  unfold interp nz; simp

theorem chord_sq (φ : ℝ) {h : ℍ[ℝ]} (hh : ‖h‖ = 1) :
    ‖1 + φ • (h - 1)‖ ^ 2 = 1 - φ * (1 - φ) * ‖h - 1‖ ^ 2 := by
  have h1 : Quaternion.normSq h = 1 := by rw [Quaternion.normSq_eq_norm_mul_self, hh]; norm_num
  have h2 : ‖1 + φ • (h - 1)‖ ^ 2 = Quaternion.normSq (1 + φ • (h - 1)) := by
    rw [Quaternion.normSq_eq_norm_mul_self, sq]
  rw [sq_dist_one hh, h2, Quaternion.normSq_def']
  rw [Quaternion.normSq_def'] at h1
  simp
  linear_combination φ ^ 2 * h1

theorem interp_bounds {φ ε : ℝ} {h : ℍ[ℝ]} (hh : ‖h‖ = 1) (p0 : 0 ≤ φ) (p1 : φ ≤ 1) (h1 : ‖h - 1‖ ≤ ε) (hε1 : ε ≤ 1) :
    ‖interp φ h‖ = 1 ∧ ‖interp φ h - 1‖ ≤ 2 * ε ∧ ‖Im (interp φ h) - φ • Im h‖ ≤ ε ^ 3 := by
  have hε : 0 ≤ ε := (norm_nonneg _).trans h1
  have hs := chord_sq φ hh
  obtain ⟨r, hr⟩ : ∃ r, r = ‖1 + φ • (h - 1)‖ := ⟨_, rfl⟩
  rw [← hr] at hs
  have r0 : 0 ≤ r := by rw [hr]; exact norm_nonneg _
  have q : ‖h - 1‖ ^ 2 ≤ ε ^ 2 := pow_le_pow_left₀ (norm_nonneg _) h1 2
  have pp : 0 ≤ φ * (1 - φ) := mul_nonneg p0 (by linarith)
  have pq : φ * (1 - φ) ≤ 1/4 := by nlinarith [sq_nonneg (φ - 1/2)]
  have s1 : r ^ 2 ≤ 1 := by rw [hs]; nlinarith [sq_nonneg ‖h - 1‖, mul_nonneg pp (sq_nonneg ‖h - 1‖)]
  have s2 : 1 - ε ^ 2 / 4 ≤ r ^ 2 := by
    rw [hs]
    have := mul_le_mul pq q (sq_nonneg _) (by norm_num)
    linarith
  have r1 : r ≤ 1 := by nlinarith
  have e1 : ε ^ 2 ≤ 1 := by nlinarith
  have r2 : 1/2 ≤ r := by nlinarith
  have rp : 0 < r := by linarith
  have d1 : 1 - r ≤ ε ^ 2 / 4 := by nlinarith
  have d2 : r⁻¹ - 1 ≤ ε ^ 2 / 2 := by
    have : r⁻¹ - 1 = (1 - r) / r := by field_simp
    rw [this, div_le_iff₀ rp]; nlinarith [sq_nonneg ε]
  have d3 : 0 ≤ r⁻¹ - 1 := by
    have := (one_le_inv₀ rp).2 r1
    linarith
  have ne : (1 + φ • (h - 1)) ≠ 0 := by
    intro h0; rw [h0, norm_zero] at hr; linarith
  have ei : interp φ h = r⁻¹ • (1 + φ • (h - 1)) := by unfold interp nz; rw [hr]
  refine ⟨norm_nz ne, ?_, ?_⟩
  · have e : interp φ h - 1 = (r⁻¹ - 1) • (1 + φ • (h - 1)) + φ • (h - 1) := by
      rw [ei, sub_smul, one_smul]; abel
    rw [e]
    refine (norm_add_le _ _).trans ?_
    rw [norm_smul, norm_smul, Real.norm_of_nonneg d3, Real.norm_of_nonneg p0, ← hr]
    have m1 : (r⁻¹ - 1) * r = 1 - r := by rw [sub_mul, inv_mul_cancel₀ rp.ne', one_mul]
    have m2 : φ * ‖h - 1‖ ≤ 1 * ε := mul_le_mul p1 h1 (norm_nonneg _) zero_le_one
    rw [m1]; nlinarith
  · have e : Im (interp φ h) - φ • Im h = ((r⁻¹ - 1) * φ) • Im h := by
      rw [ei, Im_smul, Im_add, Im_one, zero_add, Im_smul, Im_sub, Im_one, sub_zero, smul_smul, ← sub_smul]
      congr 1; ring
    rw [e, norm_smul, Real.norm_of_nonneg (mul_nonneg d3 p0)]
    have m1 : (r⁻¹ - 1) * φ ≤ (ε ^ 2 / 2) * 1 := mul_le_mul d2 p1 p0 (by positivity)
    have m2 := mul_le_mul m1 ((norm_Im_le_one h).trans h1) (norm_nonneg _) (by positivity)
    nlinarith [pow_nonneg hε 3]

/-! ### The curvature of the interpolated field -/

theorem comm4 {X X' Y Y' : ℍ[ℝ]} {M η : ℝ} (h1 : ‖X‖ ≤ M) (h2 : ‖X'‖ ≤ M) (h3 : ‖Y‖ ≤ M) (h4 : ‖Y'‖ ≤ M)
    (h5 : ‖X' - X‖ ≤ η) (h6 : ‖Y' - Y‖ ≤ η) :
    ‖(2:ℝ)⁻¹ • (br X Y' + br X' Y - br (X + Y') (X' + Y)) - br X Y‖ ≤ 6 * M * η := by
  have hM : 0 ≤ M := (norm_nonneg _).trans h1
  have hη : 0 ≤ η := (norm_nonneg _).trans h5
  have e : (2:ℝ)⁻¹ • (br X Y' + br X' Y - br (X + Y') (X' + Y)) - br X Y
      = (2:ℝ)⁻¹ • (br X (Y' - Y) + br (X' - X) Y - (br (Y' - Y) (X' + Y) + br (X + Y) (X' - X))) := by
    have e' : br X (Y' - Y) + br (X' - X) Y - (br (Y' - Y) (X' + Y) + br (X + Y) (X' - X))
        = (br X Y' + br X' Y - br (X + Y') (X' + Y)) - (2:ℝ) • br X Y := by
      rw [two_smul]; unfold br; noncomm_ring
    rw [e', smul_sub (2:ℝ)⁻¹ (br X Y' + br X' Y - br (X + Y') (X' + Y)) ((2:ℝ) • br X Y), smul_smul]; norm_num
  rw [e, norm_smul]
  have half : ‖(2:ℝ)⁻¹‖ = 1/2 := by norm_num
  rw [half]
  have a1 := norm_br_le X (Y' - Y)
  have a2 := norm_br_le (X' - X) Y
  have a3 := norm_br_le (Y' - Y) (X' + Y)
  have a4 := norm_br_le (X + Y) (X' - X)
  have s1 : ‖X' + Y‖ ≤ 2 * M := (norm_add_le _ _).trans (by linarith)
  have s2 : ‖X + Y‖ ≤ 2 * M := (norm_add_le _ _).trans (by linarith)
  have b1 : ‖X‖ * ‖Y' - Y‖ ≤ M * η := mul_le_mul h1 h6 (norm_nonneg _) hM
  have b2 : ‖X' - X‖ * ‖Y‖ ≤ η * M := mul_le_mul h5 h3 (norm_nonneg _) hη
  have b3 : ‖Y' - Y‖ * ‖X' + Y‖ ≤ η * (2 * M) := mul_le_mul h6 s1 (norm_nonneg _) hη
  have b4 : ‖X + Y‖ * ‖X' - X‖ ≤ (2 * M) * η := mul_le_mul s2 h5 (norm_nonneg _) (by linarith)
  have t := norm_sub_le (br X (Y' - Y) + br (X' - X) Y) (br (Y' - Y) (X' + Y) + br (X + Y) (X' - X))
  have t1 := norm_add_le (br X (Y' - Y)) (br (X' - X) Y)
  have t2 := norm_add_le (br (Y' - Y) (X' + Y)) (br (X + Y) (X' - X))
  nlinarith

theorem norm_star_sub_one (w : ℍ[ℝ]) : ‖star w - 1‖ = ‖w - 1‖ := by
  have e : star w - 1 = star (w - 1) := by rw [star_sub, star_one]
  rw [e, Quaternion.norm_star]

/-- A plaquette with links near 1 and a factor `Y` near 1 in the middle. -/
theorem four {w1 w2 w3 w4 Y : ℍ[ℝ]} {ε τ : ℝ} (n1 : ‖w1‖ = 1) (n2 : ‖w2‖ = 1) (n3 : ‖w3‖ = 1) (n4 : ‖w4‖ = 1)
    (h1 : ‖w1 - 1‖ ≤ ε) (h2 : ‖w2 - 1‖ ≤ ε) (h3 : ‖w3 - 1‖ ≤ ε) (h4 : ‖w4 - 1‖ ≤ ε) (hε1 : ε ≤ 1) (hY : ‖Y - 1‖ ≤ τ) :
    ‖Im (w1 * w2 * Y * star w3 * star w4) - (Im w1 + Im w2 - Im w3 - Im w4
      + (2:ℝ)⁻¹ • (br (Im w1) (Im w2) + br (Im w3) (Im w4) - br (Im w1 + Im w2) (Im w3 + Im w4)))‖ ≤ 18 * ε ^ 3 + τ := by
  have s3 : ‖star w3‖ = 1 := by rw [Quaternion.norm_star, n3]
  have s4 : ‖star w4‖ = 1 := by rw [Quaternion.norm_star, n4]
  have p := prod4 n1 n2 s3 s4 h1 h2 (by rw [norm_star_sub_one]; exact h3) (by rw [norm_star_sub_one]; exact h4) hε1
  rw [Im_star, Im_star] at p
  have e0 : Im w1 + Im w2 + (-Im w3 + -Im w4) + (2:ℝ)⁻¹ • (br (Im w1) (Im w2) + br (-Im w3) (-Im w4)
      + br (Im w1 + Im w2) (-Im w3 + -Im w4))
      = Im w1 + Im w2 - Im w3 - Im w4 + (2:ℝ)⁻¹ • (br (Im w1) (Im w2) + br (Im w3) (Im w4)
        - br (Im w1 + Im w2) (Im w3 + Im w4)) := by
    have e1 : br (-Im w3) (-Im w4) = br (Im w3) (Im w4) := by unfold br; noncomm_ring
    have e2 : br (Im w1 + Im w2) (-Im w3 + -Im w4) = -br (Im w1 + Im w2) (Im w3 + Im w4) := by unfold br; noncomm_ring
    rw [e1, e2]; abel_nf
  rw [e0] at p
  have d : ‖w1 * w2 * Y * star w3 * star w4 - w1 * w2 * (star w3 * star w4)‖ ≤ τ := by
    have e : w1 * w2 * Y * star w3 * star w4 - w1 * w2 * (star w3 * star w4) = w1 * w2 * (Y - 1) * (star w3 * star w4) := by
      noncomm_ring
    rw [e, norm_mul, norm_mul, norm_mul, norm_mul, n1, n2, s3, s4]
    simpa using hY
  have q := (norm_Im_sub _ _).trans d
  have t := norm_add_le (Im (w1 * w2 * Y * star w3 * star w4) - Im (w1 * w2 * (star w3 * star w4)))
    (Im (w1 * w2 * (star w3 * star w4)) - (Im w1 + Im w2 - Im w3 - Im w4
      + (2:ℝ)⁻¹ • (br (Im w1) (Im w2) + br (Im w3) (Im w4) - br (Im w1 + Im w2) (Im w3 + Im w4))))
  rw [sub_add_sub_cancel] at t
  linarith

variable {hi hj hi' hj' Y : ℍ[ℝ]} {φ φi φj ε δ τ : ℝ}

set_option maxHeartbeats 2000000 in
/-- The plaquette of the interpolated links, before the flatness of `h` is used. -/
theorem curv0 (ni : ‖hi‖ = 1) (nj : ‖hj‖ = 1) (ni' : ‖hi'‖ = 1) (nj' : ‖hj'‖ = 1)
    (e1 : ‖hi - 1‖ ≤ ε) (e2 : ‖hj - 1‖ ≤ ε) (e3 : ‖hi' - 1‖ ≤ ε) (e4 : ‖hj' - 1‖ ≤ ε) (hε : ε ≤ 1/2)
    (d1 : ‖hi' - hi‖ ≤ δ) (d2 : ‖hj' - hj‖ ≤ δ) (hY : ‖Y - 1‖ ≤ τ)
    (p0 : 0 ≤ φ) (p1 : φ ≤ 1) (i0 : 0 ≤ φi) (i1 : φi ≤ 1) (j0 : 0 ≤ φj) (j1 : φj ≤ 1)
    (qi : |φi - φ| ≤ ε) (qj : |φj - φ| ≤ ε) :
    ‖Im (interp φ hi * interp φi hj' * Y * star (interp φj hi') * star (interp φ hj))
      - (φ • Im hi + φi • Im hj' - φj • Im hi' - φ • Im hj + φ ^ 2 • br (Im hi) (Im hj))‖
      ≤ 200 * ε ^ 3 + 12 * ε * δ + τ := by
  have ε0 : 0 ≤ ε := (norm_nonneg _).trans e1
  have δ0 : 0 ≤ δ := (norm_nonneg _).trans d1
  obtain ⟨a1, a2, a3⟩ := interp_bounds ni p0 p1 e1 (by linarith)
  obtain ⟨b1, b2, b3⟩ := interp_bounds nj' i0 i1 e4 (by linarith)
  obtain ⟨c1, c2, c3⟩ := interp_bounds ni' j0 j1 e3 (by linarith)
  obtain ⟨f1, f2, f3⟩ := interp_bounds nj p0 p1 e2 (by linarith)
  have q := four a1 b1 c1 f1 a2 b2 c2 f2 (by linarith) hY
  have ia := (norm_Im_le_one hi).trans e1
  have ie := (norm_Im_le_one hj).trans e2
  have ia' := (norm_Im_le_one hi').trans e3
  have ie' := (norm_Im_le_one hj').trans e4
  have da := (norm_Im_sub hi' hi).trans d1
  have de := (norm_Im_sub hj' hj).trans d2
  have u1 := (norm_Im_le_one (interp φ hi)).trans a2
  have u2 := (norm_Im_le_one (interp φi hj')).trans b2
  have u3 := (norm_Im_le_one (interp φj hi')).trans c2
  have u4 := (norm_Im_le_one (interp φ hj)).trans f2
  generalize Im (interp φ hi * interp φi hj' * Y * star (interp φj hi') * star (interp φ hj)) = T at *
  generalize Im (interp φ hi) = U1 at *
  generalize Im (interp φi hj') = U2 at *
  generalize Im (interp φj hi') = U3 at *
  generalize Im (interp φ hj) = U4 at *
  generalize Im hi = a at *
  generalize Im hj = e at *
  generalize Im hi' = a' at *
  generalize Im hj' = e' at *
  -- the scaled vectors
  have sc (r r' : ℝ) (x x' : ℍ[ℝ]) (r0 : 0 ≤ r) (r1 : r ≤ 1) (h : |r' - r| ≤ ε) (hx : ‖x'‖ ≤ ε) (hd : ‖x' - x‖ ≤ δ) :
      ‖r' • x' - r • x‖ ≤ ε ^ 2 + δ := by
    have e0 : r' • x' - r • x = (r' - r) • x' + r • (x' - x) := by rw [sub_smul, smul_sub]; abel
    rw [e0]
    refine (norm_add_le _ _).trans ?_
    rw [norm_smul, norm_smul, Real.norm_eq_abs, Real.norm_of_nonneg r0]
    have m1 : |r' - r| * ‖x'‖ ≤ ε * ε := mul_le_mul h hx (norm_nonneg _) ε0
    have m2 : r * ‖x' - x‖ ≤ 1 * δ := mul_le_mul r1 hd (norm_nonneg _) zero_le_one
    nlinarith
  have s1 := sc φ φj a a' p0 p1 qj ia' da
  have s2 := sc φ φi e e' p0 p1 qi ie' de
  have ε3 : 2 * ε ^ 3 ≤ ε ^ 2 := by nlinarith [sq_nonneg ε]
  have tri (x y z w : ℍ[ℝ]) (r s t : ℝ) (h1 : ‖x - y‖ ≤ r) (h2 : ‖y - z‖ ≤ s) (h3 : ‖w - z‖ ≤ t) : ‖x - w‖ ≤ r + s + t := by
    have e0 : x - w = (x - y) + (y - z) + -(w - z) := by abel
    rw [e0]
    refine (norm_add₃_le).trans ?_
    rw [norm_neg]; linarith
  have t1 : ‖U3 - U1‖ ≤ 2 * ε ^ 2 + δ := (tri _ _ _ _ _ _ _ c3 s1 a3).trans (by linarith)
  have t2 : ‖U2 - U4‖ ≤ 2 * ε ^ 2 + δ := (tri _ _ _ _ _ _ _ b3 s2 f3).trans (by linarith)
  have k := comm4 (X := U1) (X' := U3) (Y := U4) (Y' := U2) u1 u3 u4 u2 t1 t2
  have xa : ‖φ • a‖ ≤ 2 * ε := by
    rw [norm_smul, Real.norm_of_nonneg p0]
    have := mul_le_mul p1 ia (norm_nonneg _) zero_le_one
    linarith
  have kb := br_near (by linarith : (0:ℝ) ≤ 2 * ε) u4 xa a3 f3
  have sq' : br (φ • a) (φ • e) = φ ^ 2 • br a e := by
    unfold br; rw [smul_mul_smul_comm, smul_mul_smul_comm, ← smul_sub, sq]
  rw [sq'] at kb
  have e0 : T - (φ • a + φi • e' - φj • a' - φ • e + φ ^ 2 • br a e)
      = (T - (U1 + U2 - U3 - U4 + (2:ℝ)⁻¹ • (br U1 U2 + br U3 U4 - br (U1 + U2) (U3 + U4))))
        + ((2:ℝ)⁻¹ • (br U1 U2 + br U3 U4 - br (U1 + U2) (U3 + U4)) - br U1 U4)
        + (br U1 U4 - φ ^ 2 • br a e)
        + ((U1 - φ • a) + (U2 - φi • e') + -(U3 - φj • a') + -(U4 - φ • e)) := by abel
  rw [e0]
  refine (norm_add_le _ _).trans ?_
  have v1 := norm_add₃_le (a := T - (U1 + U2 - U3 - U4 + (2:ℝ)⁻¹ • (br U1 U2 + br U3 U4 - br (U1 + U2) (U3 + U4))))
    (b := (2:ℝ)⁻¹ • (br U1 U2 + br U3 U4 - br (U1 + U2) (U3 + U4)) - br U1 U4) (c := br U1 U4 - φ ^ 2 • br a e)
  have v2 := norm_add_le ((U1 - φ • a) + (U2 - φi • e') + -(U3 - φj • a')) (-(U4 - φ • e))
  have v3 := norm_add₃_le (a := U1 - φ • a) (b := U2 - φi • e') (c := -(U3 - φj • a'))
  rw [norm_neg] at v2 v3
  have w1 : 18 * (2 * ε) ^ 3 = 144 * ε ^ 3 := by ring
  have w2 : 6 * (2 * ε) * (2 * ε ^ 2 + δ) = 24 * ε ^ 3 + 12 * ε * δ := by ring
  have w3 : 4 * (2 * ε) * ε ^ 3 ≤ 4 * ε ^ 3 := by nlinarith [pow_nonneg ε0 3]
  rw [w1] at q; rw [w2] at k
  linarith only [v1, v2, v3, q, k, kb, w3, a3, b3, c3, f3, pow_nonneg ε0 3]

/-- **Formula (3) of the note.** -/
theorem curv (ni : ‖hi‖ = 1) (nj : ‖hj‖ = 1) (ni' : ‖hi'‖ = 1) (nj' : ‖hj'‖ = 1)
    (e1 : ‖hi - 1‖ ≤ ε) (e2 : ‖hj - 1‖ ≤ ε) (e3 : ‖hi' - 1‖ ≤ ε) (e4 : ‖hj' - 1‖ ≤ ε) (hε : ε ≤ 1/2)
    (d1 : ‖hi' - hi‖ ≤ δ) (d2 : ‖hj' - hj‖ ≤ δ) (hY : ‖Y - 1‖ ≤ τ)
    (p0 : 0 ≤ φ) (p1 : φ ≤ 1) (i0 : 0 ≤ φi) (i1 : φi ≤ 1) (j0 : 0 ≤ φj) (j1 : φj ≤ 1)
    (qi : |φi - φ| ≤ ε) (qj : |φj - φ| ≤ ε)
    (flat : ‖hi * hj' * Y * star hi' * star hj - 1‖ ≤ τ) :
    ‖Im (interp φ hi * interp φi hj' * Y * star (interp φj hi') * star (interp φ hj))
      - ((φ ^ 2 - φ) • br (Im hi) (Im hj) + (φi - φ) • Im hj - (φj - φ) • Im hi)‖
      ≤ 400 * (ε ^ 3 + ε * δ + τ) := by
  have ε0 : 0 ≤ ε := (norm_nonneg _).trans e1
  have δ0 : 0 ≤ δ := (norm_nonneg _).trans d1
  have τ0 : 0 ≤ τ := (norm_nonneg _).trans hY
  have z : |(1:ℝ) - 1| ≤ ε := by simpa using ε0
  have A := curv0 ni nj ni' nj' e1 e2 e3 e4 hε d1 d2 hY p0 p1 i0 i1 j0 j1 qi qj
  have B := curv0 ni nj ni' nj' e1 e2 e3 e4 hε d1 d2 hY zero_le_one le_rfl zero_le_one le_rfl zero_le_one le_rfl z z
  rw [interp_one ni, interp_one nj, interp_one ni', interp_one nj'] at B
  have F := (norm_Im_le_one _).trans flat
  have da := (norm_Im_sub hi' hi).trans d1
  have de := (norm_Im_sub hj' hj).trans d2
  generalize Im (interp φ hi * interp φi hj' * Y * star (interp φj hi') * star (interp φ hj)) = T at *
  generalize Im (hi * hj' * Y * star hi' * star hj) = T1 at *
  generalize Im hi = a at *
  generalize Im hj = e at *
  generalize Im hi' = a' at *
  generalize Im hj' = e' at *
  simp only [one_smul, one_pow] at B
  have e0 : T - ((φ ^ 2 - φ) • br a e + (φi - φ) • e - (φj - φ) • a)
      = (T - (φ • a + φi • e' - φj • a' - φ • e + φ ^ 2 • br a e))
        + φ • (T1 - (T1 - (a + e' - a' - e + br a e)))
        + ((φi - φ) • (e' - e) + -((φj - φ) • (a' - a))) := by
    simp only [sub_smul, smul_sub, smul_add]; abel
  rw [e0]
  refine (norm_add₃_le).trans ?_
  have g1 : ‖φ • (T1 - (T1 - (a + e' - a' - e + br a e)))‖ ≤ 200 * ε ^ 3 + 12 * ε * δ + 2 * τ := by
    rw [norm_smul, Real.norm_of_nonneg p0]
    have h := (norm_sub_le T1 (T1 - (a + e' - a' - e + br a e))).trans (add_le_add F B)
    have h' := mul_le_mul p1 h (norm_nonneg _) zero_le_one
    linarith
  have g2 : ‖(φi - φ) • (e' - e) + -((φj - φ) • (a' - a))‖ ≤ 2 * (ε * δ) := by
    refine (norm_add_le _ _).trans ?_
    rw [norm_neg, norm_smul, norm_smul, Real.norm_eq_abs, Real.norm_eq_abs]
    have m1 := mul_le_mul qi de (norm_nonneg _) ε0
    have m2 := mul_le_mul qj da (norm_nonneg _) ε0
    linarith
  nlinarith [mul_nonneg ε0 δ0, pow_nonneg ε0 3]

end YMR110sd
#print axioms YMR110sd.curv
