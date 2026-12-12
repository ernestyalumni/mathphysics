import PinSU2
import GraphTrace

/-!
A central seam on a rectangular Wilson slice. The price, plaquette, transfer
kernel and Haar laws are the pinned ones. A seam contains the links along
one axis whose starting coordinate on that axis is zero.
-/
set_option autoImplicit false
noncomputable section
namespace YM.GraphWilson.Seam

open Function Filter MeasureTheory YM.Lattice TimeKernel Analysis Next.Foundations
open scoped Topology BigOperators Classical Matrix.Norms.Frobenius

/-- The actual negative identity matrix in the defining representation. -/
def minusI : SUtwo.El := by
  let u : GaugeU 1 := ⟨-1, Matrix.mem_unitaryGroup_iff.mpr (by simp)⟩
  refine ⟨u, ?_⟩
  change ((-1 : Matrix (Fin 2) (Fin 2) ℂ).det) = 1
  simp [Matrix.det_neg]

theorem minusI_mat : SUtwo.mat minusI = -1 := rfl

variable {G : Gauge} {I : Type*} {d : I → Side}

structure Minus (G : Gauge) where
  z : G.El
  mat_neg : G.mat z = -1

def su : Minus SUtwo := ⟨minusI, minusI_mat⟩

variable (a : Minus G) (k : I)

theorem z_ne : a.z ≠ 1 := by
  intro h
  have v := a.mat_neg
  rw [h, G.mat_one] at v
  have h00 := congrArg (fun m : G.Mat => m 0 0) v
  norm_num at h00

theorem z_sq : a.z * a.z = 1 := by
  apply G.mat_injective
  simp [a.mat_neg]

theorem z_comm (g : G.El) : Commute a.z g := by
  apply G.mat_injective
  simp [a.mat_neg]

theorem z_price (g : G.El) :
    G.price (a.z * g) = 1 + (G.mat g).trace.re / G.repDim := by
  simp [Gauge.price, a.mat_neg, neg_div, sub_neg_eq_add]

def onCut (e : Spatial d) : Prop := e.2 = k ∧ e.1 k = 0

def sign (d : I → Side) : Spatial d → G.El :=
  fun e => if onCut k e then a.z else 1

def flip (X : Spatial d → G.El) := sign a k d * X

theorem sign_comm (e : Spatial d) (g : G.El) : Commute (sign a k d e) g := by
  unfold sign
  split
  · exact z_comm a g
  · exact Commute.one_left _

theorem sign_sq (e : Spatial d) : sign a k d e * sign a k d e = 1 := by
  unfold sign
  split
  · exact z_sq a
  · exact one_mul _

theorem flip_involutive : Involutive (flip (d := d) a k) := by
  intro X
  funext e
  simp only [flip, Pi.mul_apply, ← mul_assoc, sign_sq, one_mul]

theorem flip_free (X : Spatial d → G.El) : flip a k X ≠ X := by
  intro h
  have he := congrFun h (0, k)
  simp only [flip, Pi.mul_apply, sign, onCut, Pi.zero_apply, and_self,
    eq_self, ↓reduceIte] at he
  exact z_ne a (mul_right_cancel (he.trans (one_mul _).symm))

@[fun_prop] theorem flip_cont : Continuous (flip (d := d) a k) :=
  continuous_const.mul continuous_id

variable [Fintype I] [LinearOrder I]

theorem flip_haar (d : I → Side) :
    MeasurePreserving (flip a k) (linksLaw d G) (linksLaw d G) :=
  measurePreserving_mul_left (linksLaw d G) (sign a k d)

omit [Fintype I] in
theorem sign_stable (x : Vertex d) {i j : I} (h : i ≠ j) :
    sign a k d (next x j, i) = sign a k d (x, i) := by
  by_cases H : i = k
  · subst i
    simp [sign, onCut, GraphWilson.next, Pi.single_eq_of_ne h]
  · simp [sign, onCut, H]

/-- A group identity used when the same central multiplier occurs at two
different positions. It requires no distinctness of the links themselves. -/
theorem central_pair {z : G.El} (hz : ∀ g, Commute z g) (u v : G.El) :
    z * u * (z * v)⁻¹ = u * v⁻¹ := by
  rw [mul_inv_rev, ← mul_assoc, mul_assoc z, (hz _).eq, mul_assoc, mul_inv_cancel, mul_one]

theorem flip_loop (X : Spatial d → G.El) (x : Vertex d) {i j : I} (h : i ≠ j) :
    loop (flip a k X) x i j = loop X x i j := by
  let u := sign a k d (x, i)
  let v := sign a k d (x, j)
  have hv (g : G.El) : Commute v g := sign_comm a k _ g
  have hu (g : G.El) : Commute u g := sign_comm a k _ g
  simp only [loop, flip, Pi.mul_apply, sign_stable a k x h, sign_stable a k x h.symm]
  change u * _ * (v * _) * (u * _)⁻¹ * (v * _)⁻¹ = _
  rw [mul_assoc u, central_pair hu]
  rw [← (hv (X (x,i))).left_comm, mul_assoc v, central_pair hv]

theorem flip_energy (X : Spatial d → G.El) :
    spaceEnergy (flip a k X) = spaceEnergy X := by
  refine Finset.sum_congr rfl fun x _ => Finset.sum_congr rfl fun i _ =>
    Finset.sum_congr rfl fun j _ => ?_
  by_cases h : i < j
  · simp only [h, ↓reduceIte, flip_loop a k X x h.ne]
  · simp only [h, ↓reduceIte]

theorem flip_half (β : ℝ) (X : Spatial d → G.El) :
    halfWeight β (flip a k X) = halfWeight β X := by
  simp only [halfWeight, flip_energy]

theorem flip_across (X Y : Spatial d → G.El) (u : Vertex d → G.El) :
    priceAcross (flip a k X) (flip a k Y) u = priceAcross X Y u := by
  refine Finset.sum_congr rfl fun e _ => ?_
  simp only [flip, Pi.mul_apply, mul_assoc (sign a k d e) (X e), central_pair (sign_comm a k e)]

theorem flip_transfer (β : ℝ) (X Y : Spatial d → G.El) :
    transfer d G β (flip a k X) (flip a k Y) = transfer d G β X Y := by
  simp only [transfer_weight, localWeight, flip_half, flip_across]

#print axioms minusI_mat
#print axioms z_price
#print axioms flip_involutive
#print axioms flip_free
#print axioms flip_haar
#print axioms flip_loop
#print axioms flip_transfer
end YM.GraphWilson.Seam
end
