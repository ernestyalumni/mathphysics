import IntegralLaw

/-! On the long torus the adjoint first step marks slice 1.
The second mark lies on slice t+1, with no one-step shift in the lag. -/
set_option autoImplicit false
set_option maxHeartbeats 3300000
noncomputable section
namespace YMR147
open Set Function Filter Matrix MeasureTheory YM YM.Lattice YM.Slice YM.GraphWilson YM.TimeKernel
open YMR134S YMR142
open scoped Topology BigOperators Classical ComplexOrder Matrix.Norms.Frobenius

variable {n t : ℕ} {H : Gauge} {β : ℝ}

theorem mark_flip (F : Test H n) (hb : 0 ≤ β)
    (x y : Spatial (transverse n) → H.El) :
    (F.mark β).flip.kernel x y = star (F.f y) * transfer (transverse n) H β x y := by
  let f : Fin 2 → Spatial (transverse n) → H.El := ![x,y]
  have a := (torus_positive (G := H) (transverse n) hb 2 f).isHermitian.apply 0 1
  change star (transfer (transverse n) H β y x) = transfer (transverse n) H β x y at a
  change star (F.f y * transfer (transverse n) H β y x) = _
  rw [star_mul,a,mul_comm]

theorem pair_integral (F : Test H n) (hb : 0 ≤ β) (ht : 1+t+1 ≤ 2*n) :
    longPair β (F.mark β) 1 t = meanOn H β n (2*n) (fun X =>
      star (F.f (X ⟨1,by omega⟩)) * F.f (X ⟨t+1,by omega⟩)) := by
  let a : Fin (2*n) := ⟨0,by omega⟩
  let b : Fin (2*n) := ⟨t+1,by omega⟩
  let v : Fin (2*n) → K (Spatial (transverse n) → H.El) := fun i x y =>
    ((if i = a then star (F.f y) else 1) * (if i = b then F.f x else 1)) *
      transfer (transverse n) H β x y
  let ks := ((twoOrder β t (rest n 1 t) (F.mark β) (F.mark β)).map SlicePulse.kernel)
  have len : ks.length = 2*n := by simp [ks,twoOrder,rest]; omega
  have hv (i) : ks.get i = v (Fin.cast len i) := by
    obtain ⟨i,hi⟩ := i
    cases i with
    | zero =>
      have h : a ≠ b := by simp [a,b]
      funext x y
      change (F.mark β).flip.kernel x y = v a x y
      simp [v, h, mark_flip F hb]
    | succ j =>
      have ha : Fin.cast len ⟨j+1,hi⟩ ≠ a := by simp [a]
      have he : (Fin.cast len ⟨j+1,hi⟩ = b) ↔ j = t := by simp [b]
      funext x y
      simp only [v,ha,he,↓reduceIte,one_mul]
      by_cases lt : j < t
      · simp [ks,twoOrder,List.getElem_append_left,lt,lt.ne,step]
      · have q : t ≤ j := by omega
        have l := show (List.replicate t (step (transverse n) H β)).length ≤ j by simpa
        by_cases e : j = t
        · subst j
          simp [ks,twoOrder,List.getElem_append_right,Test.mark]
        · obtain ⟨k,hk⟩ := Nat.exists_eq_add_of_le (show t+1 ≤ j by omega)
          have eq : j-t = k+1 := by omega
          simp [ks,twoOrder,e]
          rw [List.getElem_append_right l]
          simp [eq,step]
  have rotate : finRotate (2*n) a = ⟨1,by omega⟩ := by
    have : NeZero (2*n) := ⟨by omega⟩
    ext
    simp [finRotate_apply,a,Nat.mod_eq_of_lt (show 1 < 2*n by omega)]
  unfold longPair closedRatio meanOn
  rw [closed_eval _ ks v len hv]
  congr 3
  funext X
  rw [← cycle_weight]
  simp only [cycle,v,Finset.prod_mul_distrib]
  simp [rotate,b,-finRotate_apply]

#print axioms mark_flip
#print axioms pair_integral
end YMR147
end
