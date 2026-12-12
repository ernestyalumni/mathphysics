import Common
import Rows

/-!
Finite source matrices at a single regulator. Both separations and all
source pairs use the same transfer, and every periodic trace uses the
same denominator. The first index of each pair is conjugated.
-/
set_option autoImplicit false
set_option maxHeartbeats 600000
noncomputable section
namespace YMR134S

open Matrix Unitary YM.Independent.FiniteTransfer
open scoped Topology BigOperators Classical ComplexOrder

abbrev MatrixAt (s : ℕ) := Mat (Fin s)

/-- The shift is zero or twice the elementary length m. -/
def delay (m : ℕ) (z : Bool) : ℕ := if z then 2*m else 0

def span (d m : ℕ) (z : Bool) : ℕ := d + delay m z + d

/-- The period is 2n. A reflected tour fits twice the pair duration and
one specified reflection distance. The remaining gap is fixed by them. -/
structure Slabs (ι : Type*) (s m n : ℕ) where
  width : ℕ
  A : ι → MatrixAt s
  separation : ι → ι → Bool → ℕ
  room : ∀ i j z, 2 * span width m z + separation i j z ≤ 2*n

namespace Slabs
variable {ι : Type*} {s m n : ℕ} (D : Slabs ι s m n) (K : MatrixAt s)

def block (i j : ι) (z : Bool) : MatrixAt s := (D.A i)ᴴ * K ^ delay m z * D.A j

def mean (i : ι) : ℂ :=
  (D.A i * K ^ (2*n - D.width)).trace / (K ^ (2*n)).trace

def pair (i j : ι) (z : Bool) : ℂ :=
  (D.block K i j z * K ^ (2*n - span D.width m z)).trace / (K ^ (2*n)).trace

def four (i j : ι) (z : Bool) : ℂ :=
  let r := D.separation i j z
  let e := span D.width m z
  (D.block K j i z * K ^ r * D.block K i j z * K ^ (2*n - (e+r+e))).trace /
    (K ^ (2*n)).trace

def coords (U : unitary (MatrixAt s)) (c : ℝ) (i : ι) : MatrixAt s :=
  coordinate U c D.width (D.A i)

variable (U : unitary (MatrixAt s)) (c : ℝ) (hc : c ≠ 0)
  (w : Fin s → ℝ) (o : Fin s) (ho : w o = 1) (hn : ∀ i, 0 ≤ w i)
  (hK : (c : ℂ) • K = conjStarAlgAut ℂ _ U (diagHeat w))

include hc hK in
theorem adjoint : Kᴴ = K := by
  have h : ((c : ℂ) • K)ᴴ = (c : ℂ) • K := by
    rw [hK]
    change star _ = _
    rw [← map_star]
    congr 1
    ext i j
    by_cases eq : i = j
    · subst j
      simp [diagHeat, Matrix.star_apply]
    · simp [diagHeat, Matrix.star_apply, eq, Ne.symm eq]
  rw [conjTranspose_smul, Complex.star_def, Complex.conj_ofReal] at h
  exact smul_right_injective _ (Complex.ofReal_ne_zero.mpr hc) h

include hc ho hn hK in
theorem mean_variance (i : ι) :
    ‖D.coords U c i o o - D.mean K i‖^2 ≤
      oddsTail w o (2*n) * (D.pair K i i false).re := by
  have room := D.room i i false
  simp only [span, delay, Bool.false_eq_true, ↓reduceIte] at room
  let b := n - D.width
  have fit : 2 * (D.width + b) = 2*n := by unfold b; omega
  have h := periodic_error K (D.A i) U c hc w o ho hn hK D.width b 0 (by omega)
  dsimp only at h
  rw [fit] at h
  have first : 2*n - D.width = D.width + 2*b := by omega
  have second : 2*n - (D.width + 0 + D.width) = 2*b - 0 := by omega
  simpa only [coords, mean, pair, block, span, delay, Bool.false_eq_true,
    ↓reduceIte, first, second] using h

include hc ho hn hK in
theorem pair_variance (i j : ι) (z : Bool) :
    ‖groundPair w o (delay m z) (D.coords U c i) (D.coords U c j) - D.pair K i j z‖^2 ≤
      oddsTail w o (2*n) * (D.four K i j z).re := by
  let e := span D.width m z
  let b := n - e
  let r := D.separation i j z
  have room : 2*e + r ≤ 2*n := D.room i j z
  have fit : 2 * (e+b) = 2*n := by unfold b; omega
  have hr : r ≤ 2*b := by omega
  have adj : (D.block K i j z)ᴴ = D.block K j i z := by
    simp only [block, conjTranspose_mul, conjTranspose_pow, conjTranspose_conjTranspose,
      adjoint K U c hc w hK, Matrix.mul_assoc]
  have vc : groundPair w o (delay m z) (D.coords U c i) (D.coords U c j) =
      coordinate U c e (D.block K i j z) o o := by
    unfold groundPair coords block
    rw [show e = D.width + delay m z + D.width from rfl,
      coordinate_compound K (D.A i) (D.A j) U c w hK]
  have h := periodic_error K (D.block K i j z) U c hc w o ho hn hK e b r hr
  dsimp only at h
  rw [fit, adj] at h
  have first : 2*n - e = e + 2*b := by omega
  have second : 2*n - (e+r+e) = 2*b-r := by omega
  rw [vc]
  change ‖_ - (D.block K i j z * K ^ (2*n-e)).trace / (K ^ (2*n)).trace‖^2 ≤
    oddsTail w o (2*n) *
      ((D.block K j i z * K ^ r * D.block K i j z * K ^ (2*n-(e+r+e))).trace /
        (K ^ (2*n)).trace).re
  rw [first, second]
  exact h

#print axioms adjoint
#print axioms mean_variance
#print axioms pair_variance
end Slabs
end YMR134S
end
