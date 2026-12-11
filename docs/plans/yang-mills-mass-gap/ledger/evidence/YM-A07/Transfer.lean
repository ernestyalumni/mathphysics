import Pressure

/-! Coordinate pressure monotonicity from a common finite positive transfer
spectrum and convergence to the two actual positive rectangle partitions. -/
set_option autoImplicit false
noncomputable section
namespace YMA07
open Finset Filter
open scoped BigOperators Topology

/-- Removing the volume normalization from the finite Schatten norm inequality
gives an inequality between ordinary integer powers. -/
theorem finite_moment_order {ι : Type*} [Fintype ι] (w : ι → ℝ) (hw : ∀ i, 0 ≤ w i)
    {s v : ℕ} (hs : 0 < s) (hv : s ≤ v) (hA : 0 < ∑ i,w i^s) :
    (∑ i,w i^v)^s ≤ (∑ i,w i^s)^v := by
  classical
  let A := ∑ i,w i^s
  let L := A ^ (1/(s:ℝ))
  have spos : (0:ℝ) < s := by exact_mod_cast hs
  have lp : 0 < L := Real.rpow_pos_of_pos hA _
  have top : L^s = A := by
    change (A^(1/(s:ℝ)))^s = A
    rw [←Real.rpow_natCast,←Real.rpow_mul hA.le]
    simp [spos.ne',A]
  have unitSum : (∑ i, (w i/L)^s) = 1 := by
    simp only [div_pow,←sum_div,top]
    exact div_self hA.ne'
  have unit : ∀ i, w i/L ≤ 1 := by
    intro i
    have term := single_le_sum (s:=univ) (f:=fun i => (w i/L)^s)
      (fun i _ => pow_nonneg (div_nonneg (hw i) lp.le) s) (mem_univ i)
    rw [unitSum] at term
    exact le_of_pow_le_pow_left₀ hs.ne' zero_le_one (by simpa using term)
  have hnorm : (∑ i,(w i/L)^v) ≤ 1 := by
    rw [←unitSum]
    exact sum_le_sum fun i _ => pow_le_pow_of_le_one (div_nonneg (hw i) lp.le) (unit i) hv
  simp only [div_pow,←sum_div] at hnorm
  have moments : (∑ i,w i^v) ≤ L^v := by simpa using (div_le_iff₀ (pow_pos lp v)).mp hnorm
  calc
    _ ≤ (L^v)^s := pow_le_pow_left₀ (sum_nonneg fun i _ => pow_nonneg (hw i) v) moments s
    _ = (L^s)^v := by simp only [←pow_mul,Nat.mul_comm]
    _ = _ := by rw [top]

/-- Both limits quantify over the same approximant for the fixed transverse
slice. The spectrum and its finite cardinality may change with q and the
slice. Positivity of the native partitions is a separate premise. -/
def SliceMoments (Z : Box → ℝ) : Prop :=
  ∀ (x : Box) (i : Fin 4) (v : ℕ), PositiveBox x → x i ≤ v →
    ∃ (size : ℕ → ℕ) (w : (q : ℕ) → Fin (size q) → ℝ),
      (∀ q k, 0 ≤ w q k) ∧
      Tendsto (fun q => ∑ k,w q k^(x i)) atTop (𝓝 (Z x)) ∧
      Tendsto (fun q => ∑ k,w q k^v) atTop (𝓝 (Z (Function.update x i v)))

theorem positive_volume {x : Box} (hx : PositiveBox x) : 0 < volume x := by
  exact Finset.prod_pos fun i _ => by exact_mod_cast hx i

private theorem volume_axis (x : Box) (i : Fin 4) (v : ℕ) :
    volume (Function.update x i v)*(x i:ℝ) = volume x*(v:ℝ) := by
  fin_cases i <;> simp [volume,Fin.prod_univ_succ,Function.update] <;> ring

theorem pressure_axis (Z : Box → ℝ) (zp : ∀ x, PositiveBox x → 0 < Z x)
    (M : SliceMoments Z) (x : Box) (i : Fin 4) (v : ℕ)
    (hx : PositiveBox x) (hv : x i ≤ v) :
    pressure (fun y => Real.log (Z y)) (Function.update x i v) ≤
      pressure (fun y => Real.log (Z y)) x := by
  let y := Function.update x i v
  have hy : PositiveBox y := by
    intro k
    by_cases h : k=i
    · subst k; simpa [y] using (hx i).trans_le hv
    · simpa [y,Function.update,h] using hx k
  obtain ⟨size,w,nonneg,ls,lv⟩ := M x i v hx hv
  have event := (tendsto_order.mp ls).1 0 (zp x hx)
  have order : (Z y)^(x i) ≤ (Z x)^v := by
    apply le_of_tendsto_of_tendsto (lv.pow (x i)) (ls.pow v)
    filter_upwards [event] with q hq
    exact finite_moment_order (w q) (nonneg q) (hx i) hv hq
  have lg := Real.log_le_log (pow_pos (zp y hy) _) order
  rw [Real.log_pow,Real.log_pow] at lg
  change Real.log (Z y)/volume y ≤ Real.log (Z x)/volume x
  apply (div_le_div_iff₀ (positive_volume hy) (positive_volume hx)).mpr
  have transverse := volume_axis x i v
  change volume y*(x i:ℝ) = volume x*(v:ℝ) at transverse
  have pos : (0:ℝ) < x i := by exact_mod_cast hx i
  apply (mul_le_mul_iff_of_pos_right pos).mp
  calc
    (Real.log (Z y)*volume x)*(x i:ℝ) = ((x i:ℝ)*Real.log (Z y))*volume x := by ring
    _ ≤ ((v:ℝ)*Real.log (Z x))*volume x := mul_le_mul_of_nonneg_right lg (positive_volume hx).le
    _ = (Real.log (Z x)*volume y)*(x i:ℝ) := by linear_combination -Real.log (Z x)*transverse

private def changedAxes (x y : Box) (k : ℕ) : Box := fun i => if i.val < k then y i else x i

private theorem changedAxes_step (x y : Box) (i : Fin 4) :
    changedAxes x y (i.val+1) = Function.update (changedAxes x y i.val) i (y i) := by
  funext k
  by_cases e : k=i
  · subst k; simp [changedAxes]
  · have ne : k.val ≠ i.val := fun h => e (Fin.ext h)
    have eq : k.val < i.val+1 ↔ k.val < i.val := by omega
    simp [Function.update_of_ne e,changedAxes,eq]

/-- Positive finite transfer moments on all four axes entail componentwise
monotonicity of the native pressure. -/
theorem pressure_antitone_of_moments (Z : Box → ℝ) (zp : ∀ x, PositiveBox x → 0 < Z x)
    (M : SliceMoments Z) : PressureAntitone (fun x => Real.log (Z x)) := by
  intro x y hx xy
  have pos : ∀ k, PositiveBox (changedAxes x y k) := by
    intro k i
    unfold changedAxes
    split
    · exact (hx i).trans_le (xy i)
    · exact hx i
  have step (i : Fin 4) : pressure (fun t => Real.log (Z t)) (changedAxes x y (i.val+1)) ≤
      pressure (fun t => Real.log (Z t)) (changedAxes x y i.val) := by
    rw [changedAxes_step]
    apply pressure_axis Z zp M _ i (y i) (pos _)
    simpa [changedAxes] using xy i
  have endp : changedAxes x y 4 = y := funext fun i => by simp [changedAxes,i.isLt]
  have start : changedAxes x y 0 = x := funext fun i => by simp [changedAxes]
  have chain : pressure (fun t => Real.log (Z t)) (changedAxes x y 4) ≤
      pressure (fun t => Real.log (Z t)) (changedAxes x y 0) :=
    (step 3).trans ((step 2).trans ((step 1).trans (step 0)))
  simpa only [endp,start] using chain

#print axioms finite_moment_order
#print axioms pressure_axis
#print axioms pressure_antitone_of_moments
end YMA07
end
