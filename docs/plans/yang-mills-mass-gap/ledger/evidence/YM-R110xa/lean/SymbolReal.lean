import Mathlib
import AltDiff
import AltGrid
import AltProduct
import AltNum
import AltFree
import Alternating
import LogDet
import SymDefs
import Symbol

/-!
# YM-R110xa, part 10: the statement at real points

For real `p : Fin 4 → ℝ`: `vR p j = exp(i p_j) - 1`, the curl `dR p`, `RR s p` the series,
`MR lam p = lam + mean of (RR s p)ᴴ (RR s p)`, `KR lam p = (dR p)ᴴ MR (dR p) + v vᴴ`.
`Symbol.KR_eq`: this is `Kc` at the real point.  `Symbol.KR_facts`: `KR - lam w` is positive
semidefinite, `KR` is Hermitian, its determinant is real and at least `(lam w)^4`.
`symbol_alternating_real`: Lemma 11 in these terms.
-/

set_option maxHeartbeats 1000000

open Finset Real Matrix

noncomputable section

namespace YMAlt

/-- The symbol of the lattice Laplacian at a real point. -/
def wR (p : Fin 4 → ℝ) : ℝ := ∑ i, (2 - 2 * cos (p i))

theorem wr_eq_wR (t a b c : ℝ) : wr t a b c = wR ![t, a, b, c] := by
  unfold wr W3 wR
  rw [Fin.sum_univ_four]
  show (2 - 2 * cos t) + ((2 - 2 * cos a) + (2 - 2 * cos b) + (2 - 2 * cos c))
    = (2 - 2 * cos t) + (2 - 2 * cos a) + (2 - 2 * cos b) + (2 - 2 * cos c)
  ring

/-- A real point as a complex vector. -/
def cplx (p : Fin 4 → ℝ) : Fin 4 → ℂ := fun i => (p i : ℂ)

theorem cplx_real (p : Fin 4 → ℝ) (j : Fin 4) : (starRingEnd ℂ) (cplx p j) = cplx p j :=
  Complex.conj_ofReal _

theorem cplx_pt (t a b c : ℝ) : cplx ![t, a, b, c] = pt (t : ℂ) a b c := by
  funext i; fin_cases i <;> rfl

theorem wtot_cplx (p : Fin 4 → ℝ) : wtot (cplx p) = ((wR p : ℝ) : ℂ) := by
  unfold wtot wR vc vc' cplx
  simp only [vv']
  rw [Complex.ofReal_sum]
  apply Finset.sum_congr rfl
  intro i _
  simp

/-- `exp(i p_j) - 1` at a real point. -/
def vR (p : Fin 4 → ℝ) : Fin 4 → ℂ := fun j => Complex.exp (Complex.I * (p j : ℂ)) - 1

/-- The curl at a real point: `(d A)_(i,j) = v_i A_j - v_j A_i`. -/
def dR (p : Fin 4 → ℝ) : Matrix Pl (Fin 4) ℂ := fun P j =>
  (if j = P.1.2 then 1 else 0) * vR p P.1.1 - (if j = P.1.1 then 1 else 0) * vR p P.1.2

namespace Symbol

variable {S : Type} (Y : Symbol S)

/-- The matrix `R` of the channel `s` at a real point. -/
def RR (s : S) (p : Fin 4 → ℝ) : Matrix Pl Pl ℂ := fun P Q =>
  ∑' k, if Y.q s P k = Q then
    (Y.c s P k : ℂ) * Complex.exp (Complex.I * ∑ i, (Y.n s P k i : ℂ) * (p i : ℂ)) else 0

theorem RR_eq (s : S) (p : Fin 4 → ℝ) : Y.RR s p = Y.Rc s (cplx p) := by
  funext P Q
  unfold RR Rc
  congr 1
  funext k
  unfold coef E cplx
  split_ifs <;> simp

open scoped ComplexOrder in
/-- At a real point `K = lam w + B` with `B` positive semidefinite. -/
theorem Kc_decomp [Fintype S] {lam : ℝ} (hlam1 : lam ≤ 1) {p : Fin 4 → ℂ}
    (hp : ∀ j, (starRingEnd ℂ) (p j) = p j) {w : ℝ} (hw : wtot p = (w : ℂ)) :
    ∃ B : Matrix (Fin 4) (Fin 4) ℂ, B.PosSemidef
      ∧ Y.Kc lam p = ((lam * w : ℝ) : ℂ) • (1 : Matrix (Fin 4) (Fin 4) ℂ) + B := by
  have hd : dc' p = (dc p)ᴴ := dc'_eq hp
  have hV : Matrix.of (fun i j => vc p i * vc' p j) = vecMulVec (vc p) (star (vc p)) := by
    ext i j
    rw [Matrix.of_apply, Matrix.vecMulVec_apply, Pi.star_apply, vc'_eq_star hp]
  obtain ⟨N, hNdef⟩ : ∃ N : Matrix Pl Pl ℂ,
      N = ((Fintype.card S : ℂ))⁻¹ • ∑ s, Y.Rc' s p * Y.Rc s p := ⟨_, rfl⟩
  have hN : N.PosSemidef := by
    have e : N = ((Fintype.card S : ℝ))⁻¹ • ∑ s, (Y.Rc s p)ᴴ * Y.Rc s p := by
      rw [hNdef]; simp only [Y.Rc'_eq hp]; ext i j; simp
    rw [e]
    refine Matrix.PosSemidef.smul ?_ (by positivity)
    exact Finset.sum_induction _ Matrix.PosSemidef (fun _ _ ha hb => ha.add hb)
      Matrix.PosSemidef.zero (fun s _ => Matrix.posSemidef_conjTranspose_mul_self _)
  refine ⟨(dc p)ᴴ * N * dc p + (1 - lam) • vecMulVec (vc p) (star (vc p)), ?_, ?_⟩
  · exact (hN.conjTranspose_mul_mul_same (dc p)).add
      ((Matrix.posSemidef_vecMulVec_self_star (vc p)).smul (by linarith : (0 : ℝ) ≤ 1 - lam))
  · have hcurl := curl_identity p
    rw [hV, hw, hd] at hcurl
    have e1 : (dc p)ᴴ * dc p = ((w : ℝ) : ℂ) • (1 : Matrix (Fin 4) (Fin 4) ℂ)
        - vecMulVec (vc p) (star (vc p)) := eq_sub_of_add_eq hcurl
    have e2 : Y.Kc lam p = (lam : ℂ) • ((dc p)ᴴ * dc p) + (dc p)ᴴ * N * dc p
        + vecMulVec (vc p) (star (vc p)) := by
      unfold Kc Mc
      rw [← hNdef, hd, hV, Matrix.mul_add, Matrix.add_mul, Matrix.mul_smul, Matrix.smul_mul,
        Matrix.mul_one]
    rw [e2, e1]
    ext i j
    simp only [Matrix.add_apply, Matrix.smul_apply, Matrix.sub_apply, smul_eq_mul,
      Complex.real_smul]
    push_cast
    ring

variable [Fintype S]

/-- `M` at a real point. -/
def MR (lam : ℝ) (p : Fin 4 → ℝ) : Matrix Pl Pl ℂ :=
  (lam : ℂ) • (1 : Matrix Pl Pl ℂ) + ((Fintype.card S : ℂ))⁻¹ • ∑ s, (Y.RR s p)ᴴ * Y.RR s p

/-- `K` at a real point: `dᴴ M d + v vᴴ`. -/
def KR (lam : ℝ) (p : Fin 4 → ℝ) : Matrix (Fin 4) (Fin 4) ℂ :=
  (dR p)ᴴ * Y.MR lam p * dR p + vecMulVec (vR p) (star (vR p))

theorem KR_eq (lam : ℝ) (p : Fin 4 → ℝ) : Y.KR lam p = Y.Kc lam (cplx p) := by
  have h1 : (dR p)ᴴ = dc' (cplx p) := (dc'_eq (cplx_real p)).symm
  have h2 : ∀ s, (Y.RR s p)ᴴ * Y.RR s p = Y.Rc' s (cplx p) * Y.Rc s (cplx p) := fun s => by
    rw [Y.RR_eq, Y.Rc'_eq (cplx_real p)]
  have h3 : vecMulVec (vR p) (star (vR p))
      = Matrix.of (fun i j => vc (cplx p) i * vc' (cplx p) j) := by
    ext i j
    rw [Matrix.vecMulVec_apply, Matrix.of_apply, Pi.star_apply, vc'_eq_star (cplx_real p)]
    rfl
  unfold KR MR Kc Mc
  rw [h1, h3]
  simp only [h2]
  rfl

theorem KR_pt (lam t a b c : ℝ) : Y.KR lam ![t, a, b, c] = Y.Kc lam (pt (t : ℂ) a b c) := by
  rw [Y.KR_eq, cplx_pt]

open scoped ComplexOrder in
/-- The pointwise facts at a real point. -/
theorem KR_facts {lam : ℝ} (hlam : 0 ≤ lam) (hlam1 : lam ≤ 1) (p : Fin 4 → ℝ) :
    (Y.KR lam p - ((lam * wR p : ℝ) : ℂ) • (1 : Matrix (Fin 4) (Fin 4) ℂ)).PosSemidef
      ∧ (Y.KR lam p).IsHermitian
      ∧ ((Y.KR lam p).det).im = 0
      ∧ (lam * wR p) ^ 4 ≤ ((Y.KR lam p).det).re := by
  obtain ⟨B, hB, hK⟩ := Y.Kc_decomp hlam1 (cplx_real p) (wtot_cplx p)
  rw [Y.KR_eq, hK]
  have hw0 : 0 ≤ wR p := Finset.sum_nonneg (fun i _ => by linarith [cos_le_one (p i)])
  have hc : 0 ≤ lam * wR p := mul_nonneg hlam hw0
  have h1 : ((lam * wR p : ℝ) : ℂ) • (1 : Matrix (Fin 4) (Fin 4) ℂ)
      = (lam * wR p : ℝ) • (1 : Matrix (Fin 4) (Fin 4) ℂ) := by
    ext i j; simp
  have hdet := det_ge_of_psd (lam * wR p) hc B hB
  refine ⟨?_, ?_, hdet.1, hdet.2⟩
  · rw [add_sub_cancel_left]; exact hB
  · rw [h1]; exact ((Matrix.PosSemidef.one.smul hc).add hB).isHermitian

end Symbol

/-- **Lemma 11 of the small-torus text**, for `K = dᴴ M d + v vᴴ` at the real grid points. -/
theorem symbol_alternating_real {σ lam C : ℝ} (hσ : 0 < σ) (hlam : 0 < lam) (hlam1 : lam ≤ 1)
    (hC : 0 ≤ C) :
    ∃ l0 : ℕ, ∀ (S : Type) [Fintype S] [Nonempty S] (Y : Symbol S), Y.Admissible σ lam C →
      ∀ l : ℕ, l0 ≤ l →
        -(1 / 2) * gridSum l (fun k2 m3 m4 => ∑ k ∈ range (6 * l),
            (-1 : ℝ) ^ k * (Real.log ((Y.KR lam
                  ![(k : ℝ) * (π / (3 * l)), π * k2 / (3 * l), π * m3 / l, π * m4 / l]).det.re)
              - 2 * Real.log (wR
                  ![(k : ℝ) * (π / (3 * l)), π * k2 / (3 * l), π * m3 / l, π * m4 / l])))
          ≤ 0.004 := by
  obtain ⟨l0, hl0⟩ := symbol_alternating hσ hlam hlam1 hC
  refine ⟨l0, fun S _ _ Y hY l hl => ?_⟩
  have h := hl0 S Y hY l hl
  simp only [Y.KR_pt, ← wr_eq_wR]
  exact h

end YMAlt

end
