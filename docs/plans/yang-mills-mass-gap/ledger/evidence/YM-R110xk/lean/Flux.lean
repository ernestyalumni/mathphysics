import Transfer
/-!
# YM-R110x: the energy of the electric flux from one inequality between partition functions

`flux_gap`: on the box `(x, y, l, l)` let the partition function with the twist of the long plane be at least `η` times the
one without, `Z_b ≥ η Z_a` with `0 ≤ η ≤ 1`, and let the sum over the excited states of the sector `ε = 1` at the time `x` be
at most `η / 2`.  Then the largest eigenvalues of the two sectors on the circle `y` satisfy
`λ₋ ^ x ≤ (1 - η) λ₊ ^ x`.

So a bound for the weight of a center vortex from below, on one box that is long enough, is a bound from below for the energy
of one unit of electric flux in the second long direction.  The hypothesis `Z_b ≥ η Z_a` is not proved anywhere; the
estimates of the text go the other way (`Z_b ≤ Z_a / 1000` on the box `(3l, 6l)`).
-/
set_option autoImplicit false
noncomputable section
namespace YMR110x
open Real

theorem flux_gap {l : ℕ} {β : ℝ} {x y : ℕ} [NeZero x] [NeZero y] [NeZero l] (hx : 2 ≤ x) {η : ℝ} (h0 : 0 ≤ η) (h1 : η ≤ 1)
    (hv : η * Z (bx x y l) false β ≤ Z (bx x y l) true β)
    {ι ι' : Type} {lam : ι → ℝ} {top : ι} {lam' : ι' → ℝ} {top' : ι'}
    (hp : Reads (Abox l 1 β) y lam top) (hm : Reads (Abox l (-1) β) y lam' top')
    (he : exc lam top x ≤ η / 2) : lam' top' ^ x ≤ (1 - η) * lam top ^ x := by
  have ha := Z_pos (L := bx x y l) false β
  have eP : (Z (bx x y l) false β + 1 * Z (bx x y l) true β) / 2 = lam top ^ x * (1 + exc lam top x) := by
    rw [← Abox_eq l 1 β x y, hp.2 x hx, tr_eq hp.1 hx]
  have eM : (Z (bx x y l) false β + -1 * Z (bx x y l) true β) / 2 = lam' top' ^ x * (1 + exc lam' top' x) := by
    rw [← Abox_eq l (-1) β x y, hm.2 x hx, tr_eq hm.1 hx]
  have hP : 0 < lam top ^ x := pow_pos hp.1.top_pos x
  have hM : 0 < lam' top' ^ x := pow_pos hm.1.top_pos x
  have hE := exc_nonneg hm.1 x
  -- the sector -1 from above, the sector 1 from below
  have h2 : lam' top' ^ x ≤ (1 - η) * Z (bx x y l) false β / 2 := by
    have h3 : lam' top' ^ x ≤ lam' top' ^ x * (1 + exc lam' top' x) := le_mul_of_one_le_right hM.le (by linarith)
    rw [← eM] at h3
    linarith
  have h4 : (1 + η) * Z (bx x y l) false β / 2 ≤ lam top ^ x * (1 + η / 2) := by
    have h5 : lam top ^ x * (1 + exc lam top x) ≤ lam top ^ x * (1 + η / 2) :=
      mul_le_mul_of_nonneg_left (by linarith) hP.le
    rw [← eP] at h5
    linarith
  have h6 : Z (bx x y l) false β / 2 ≤ lam top ^ x := by nlinarith [mul_nonneg h0 hP.le, mul_nonneg h0 ha.le]
  nlinarith [mul_le_mul_of_nonneg_left h6 (sub_nonneg.2 h1)]

end YMR110x
#print axioms YMR110x.flux_gap
