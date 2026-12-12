import Boxes
import Derivative

set_option autoImplicit false
set_option maxHeartbeats 1200000

noncomputable section
namespace YMR134
open Real Finset Set Filter
open scoped Topology

/-! Finite moment normalization. Remove all zero eigenvalues and one
maximal occurrence. Additional top-level multiplicity is retained until
excluded by the small-cost premise. -/

open scoped Classical

variable {ι : Type*} [Fintype ι]

def moment (w : ι → ℝ) (m : ℕ) := ∑ i, w i ^ m

def raw (w : ι → ℝ) (m : ℕ) := log (moment w m)

def rest (w : ι → ℝ) (o : ι) := (univ.filter (fun i => 0 < w i)).erase o

def scaled (w : ι → ℝ) (o : ι) (m : ℕ) := fun i => (w i / w o)^m

variable {w : ι → ℝ} {o : ι} {m : ℕ}

lemma rest_condition {i : ι} (hi : i ∈ rest w o) : 0 < w i :=
  (mem_filter.mp (mem_erase.mp hi).2).2

lemma scaled_good (top : 0 < w o) (maximal : ∀ i : ι, w i ≤ w o) (k : ℕ) :
    Good (rest w o) (scaled w o k) := by
  constructor
  · intro i hi
    exact pow_pos (div_pos (rest_condition hi) top) _
  · intro i hi
    exact pow_le_one₀ (div_nonneg (rest_condition hi).le top.le)
      ((div_le_one top).2 (maximal i))

lemma split_moment (hw : ∀ i, 0 ≤ w i) (top : 0 < w o) (hm : 0 < m) :
    moment w m = w o ^ m * (1 + mass (rest w o) (scaled w o m)) := by
  let P := univ.filter (fun i => 0 < w i)
  have ho : o ∈ P := mem_filter.mpr ⟨mem_univ _,top⟩
  calc
    _ = ∑ i ∈ P, w i ^ m := by
      symm
      refine sum_subset (filter_subset _ _) ?_
      intro i hi hni
      have nz : ¬ 0 < w i := fun h => hni (mem_filter.mpr ⟨hi,h⟩)
      rw [le_antisymm (le_of_not_gt nz) (hw i), zero_pow hm.ne']
    _ = _ := by
      rw [← sum_erase_add _ _ ho, add_comm, mul_add,mul_one,mass,Finset.mul_sum]
      congr 1
      apply sum_congr (show P.erase o = rest w o from rfl)
      intro i _
      rw [scaled,div_pow,mul_div_cancel₀ _ (pow_pos top m).ne']

lemma split_raw (hw : ∀ i, 0 ≤ w i) (top : 0 < w o) (hm : 0 < m) :
    raw w m = m * log (w o) + log (1 + mass (rest w o) (scaled w o m)) := by
  have nn : 0 ≤ mass (rest w o) (scaled w o m) :=
    sum_nonneg fun i _ => pow_nonneg (div_nonneg (hw i) top.le) m
  rw [raw, split_moment hw top hm, Real.log_mul (by positivity) (by positivity),Real.log_pow]

lemma split_double (hw : ∀ i, 0 ≤ w i) (top : 0 < w o) (hm : 0 < m) :
    raw w (2*m) = 2 * (m:ℝ) * log (w o) + log (1 + quad (rest w o) (scaled w o m)) := by
  rw [split_raw hw top (show 0 < 2*m by omega),Nat.cast_mul,Nat.cast_ofNat]
  have eq : mass (rest w o) (scaled w o (2 * m)) = quad (rest w o) (scaled w o m) := by
    apply sum_congr rfl
    intro i _
    simp only [scaled,mul_comm 2 m,pow_mul]
  rw [eq]

lemma split_cost (hw : ∀ i, 0 ≤ w i) (top : 0 < w o) (hm : 0 < m) :
    cost (raw w) m = level (rest w o) (scaled w o m) := by
  rw [cost,split_raw hw top hm,split_double hw top hm,level,loss]
  ring

omit [Fintype ι] in
lemma next_atoms (hw : ∀ i, 0 ≤ w i) (top : 0 < w o) (hm : 0 < m) :
    scaled w o (m+1) = atoms (scaled w o m) (1+1/(m:ℝ)) := by
  funext i
  have mp : 0 < (m : ℝ) := by exact_mod_cast hm
  have a : 0 ≤ w i / w o := div_nonneg (hw i) top.le
  unfold scaled atoms
  simp only
  rw [← Real.rpow_natCast, ← Real.rpow_natCast_mul a]
  congr 1
  push_cast
  field_simp

lemma split_dilation (hw : ∀ i, 0 ≤ w i) (top : 0 < w o) (hm : 0 < m) :
    dilation (raw w) m = stretch (rest w o) (scaled w o m) (1/(m:ℝ)) := by
  have mp : 0 < (m : ℝ) := by exact_mod_cast hm
  rw [dilation,split_double hw top hm,split_double hw top (Nat.succ_pos m),next_atoms hw top hm,
      stretch,Nat.cast_succ]
  field_simp
  ring

theorem raw_rules (B : Budget) (hw : ∀ i, 0 ≤ w i) (pos : ∃ i, 0 < w i) : Rules B (raw w) := by
  obtain ⟨k,hk⟩ := pos
  obtain ⟨o,_,maxi⟩ := univ.exists_max_image w ⟨k,mem_univ k⟩
  have mx (i : ι) := maxi i (mem_univ i)
  have top := hk.trans_le (mx k)
  have H := scaled_good top mx
  constructor
  · intro m hm
    rw [split_cost hw top hm]
    exact (H m).level_nn
  · intro m hm
    rw [split_dilation hw top hm]
    exact (H m).stretch_nn (by positivity)
  · intro m hm small
    rw [split_cost hw top hm] at small
    rw [split_cost hw top hm,split_dilation hw top hm]
    exact (H m).stretch_le (by positivity) small
  · intro m hm small
    rw [split_cost hw top hm] at small
    rw [split_cost hw top hm,split_cost hw top (Nat.succ_pos m),next_atoms hw top hm]
    exact (H m).profile_contract small (by positivity)

#print axioms raw_rules

end YMR134
end
