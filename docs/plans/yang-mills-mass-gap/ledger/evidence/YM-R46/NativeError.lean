import Common
import ScalarMoments
import WilsonMargin

set_option autoImplicit false
set_option format.width 200
noncomputable section
namespace YM.Extraction.Banks
open Set Filter Function MeasureTheory Lattice Wilson Slice Slice.Time TimeKernel Analysis Matrix Unitary
open YM.Independent.FiniteTransfer
open scoped Topology BigOperators Classical ComplexOrder

variable {G : Gauge} {n : Side} {a : Axis}

abbrev sampledHeat (β : ℝ) (q : ℕ) := sample (trans n G a) (wilsonQuad G a n q) (heat a β)
abbrev sampledBrick (β : ℝ) (D : Brick a G n) (q : ℕ) :=
  sample (trans n G a) (wilsonQuad G a n q) (D.pulse β)

def brickCoordinate (β c : ℝ) (D : Brick a G n) (q : ℕ)
    (U : unitary (Mat (Fin (wilsonQuad G a n q).size))) :=
  coordinate U c D.width (sampledBrick β D q)

/-- In any basis furnished by the Wilson rectangle test, the exact original
pair with equal sources controls the error of the original periodic mean. -/
theorem native_mean_error (β : ℝ) (D : Brick a G n) (q : ℕ)
    (U : unitary (Mat (Fin (wilsonQuad G a n q).size))) (c : ℝ) (hc : c≠0)
    (w : Fin (wilsonQuad G a n q).size → ℝ) (o : Fin (wilsonQuad G a n q).size)
    (one : w o=1) (nn : ∀ i, 0≤w i)
    (diag : (c:ℂ) • sampledHeat (G:=G) (a:=a) (n:=n) β q=conjStarAlgAut ℂ _ U (diagHeat w))
    (b r : ℕ) (hr : r≤2*b) (fit : 2*(D.width+b)=n.val) :
    ‖brickCoordinate β c D q U o o-nativeMean β D (n.val-D.width) q‖^2 ≤
    oddsTail w o n.val * (nativePair β D D r (n.val-(D.width+r+D.width)) q).re := by
  have h := periodic_error _ (sampledBrick β D q) U c hc w o one nn diag D.width b r hr
  dsimp only at h
  rw [fit] at h
  have first : n.val-D.width=D.width+2*b := by omega
  have second : n.val-(D.width+r+D.width)=2*b-r := by omega
  simpa only [brickCoordinate,nativeMean,nativePair,first,second,sampledBrick,sampledHeat] using h

/-- The compound vacuum uses the same two elementary coordinates. Its
matched reflected observable is precisely the original chronological tour. -/
theorem native_pair_error (β : ℝ) (D E : Brick a G n) (q : ℕ)
    (U : unitary (Mat (Fin (wilsonQuad G a n q).size))) (c : ℝ) (hc : c≠0)
    (w : Fin (wilsonQuad G a n q).size → ℝ) (o : Fin (wilsonQuad G a n q).size)
    (one : w o=1) (nn : ∀ i, 0≤w i)
    (diag : (c:ℂ) • sampledHeat (G:=G) (a:=a) (n:=n) β q=conjStarAlgAut ℂ _ U (diagHeat w))
    (t b r : ℕ) (hr : r≤2*b) (fit : 2*(D.width+t+E.width+b)=n.val) :
    let v := groundPair w o t (brickCoordinate β c D q U) (brickCoordinate β c E q U)
    let e := D.width+t+E.width
    ‖v-nativePair β D E t (n.val-e) q‖^2 ≤
    oddsTail w o n.val * (nativeFour β D E t r (n.val-(e+r+e)) q).re := by
  intro v e
  let K := sampledHeat (G:=G) (a:=a) (n:=n) β q
  let A := sampledBrick β D q
  let B := sampledBrick β E q
  let M := A.conjTranspose*K^t*B
  have hs : K.conjTranspose=K := by
    have h : ((c:ℂ) • K).conjTranspose=(c:ℂ) • K := by
      rw [diag]
      change star _=_
      rw [←map_star]
      congr 1
      ext i j
      by_cases eq : i=j
      · subst j
        simp [diagHeat,Matrix.star_apply]
      · simp [diagHeat,Matrix.star_apply,eq,Ne.symm eq]
    rw [conjTranspose_smul,Complex.star_def,Complex.conj_ofReal] at h
    exact (smul_right_injective _ (Complex.ofReal_ne_zero.mpr hc)) h
  have adj : M.conjTranspose=B.conjTranspose*K^t*A := by
    dsimp [M]
    simp only [conjTranspose_mul,conjTranspose_pow,hs,conjTranspose_conjTranspose,Matrix.mul_assoc]
  have h := periodic_error K M U c hc w o one nn diag e b r hr
  dsimp only at h
  have bound : 2*(e+b)=n.val := fit
  rw [bound,adj] at h
  have first : n.val-e=e+2*b := by omega
  have second : n.val-(e+r+e)=2*b-r := by omega
  have vc : v=coordinate U c e M o o := by
    dsimp only [v,groundPair,brickCoordinate,e,M,A,B,K]
    rw [coordinate_compound _ _ _ U c w diag]
  rw [vc]
  simpa only [nativePair,nativeFour,first,second,M,K,A,B,sampledBrick,sampledHeat,Matrix.mul_assoc] using h

#print axioms native_mean_error
#print axioms native_pair_error
end YM.Extraction.Banks
end
