import ProfileHits

set_option autoImplicit false
set_option maxHeartbeats 2400000

noncomputable section
namespace YMR234
open YM YMR134 YMR168 Finset Filter
open scoped Topology

variable {m j J : ℕ}

def stride (m j : ℕ) := m / (8*2^j)

theorem lengths (h : 16*2^J ≤ m) (hj : j ≤ J) :
    1 ≤ stride m j ∧ m ≤ 16*2^j*stride m j ∧ 8*2^j*stride m j ≤ m := by
  have h₀ : 16*2^j ≤ m := (Nat.mul_le_mul_left 16
    (Nat.pow_le_pow_right (by decide : 0 < 2) hj)).trans h
  have h₁ : 0 < 8*2^j := by positivity
  have h₂ : 1 ≤ stride m j := (Nat.le_div_iff_mul_le h₁).mpr (by omega)
  have a : 8*2^j ≤ 8*2^j*stride m j := Nat.le_mul_of_pos_right _ h₂
  have r := Nat.mod_lt m h₁
  have s := Nat.mod_add_div m (8*2^j)
  change m % (8*2^j) + 8*2^j*stride m j = m at s
  refine ⟨h₂,?_,by omega⟩
  rw [show 16*2^j*stride m j = 2*(8*2^j*stride m j) by ring]
  omega

theorem geometric_stride (m J : ℕ) :
    (∑ j ∈ range J, stride m j) + 2*stride m J ≤ 2*stride m 0 := by
  induction J with
  | zero => simp
  | succ k ih =>
    have e : stride m (k+1) = stride m k / 2 := by
      unfold stride
      rw [Nat.div_div_eq_div_mul, pow_succ, Nat.mul_assoc]
    rw [sum_range_succ, e]
    omega

theorem fit (h : 16*2^J ≤ m) :
    1 + 2^J * stride m J + (∑ j ∈ range J, stride m j) ≤ m/2 := by
  have a := (lengths h (le_refl J)).2.2
  rw [Nat.mul_assoc] at a
  have b := geometric_stride m J
  have e : stride m 0 = m / 8 := by simp [stride]
  have v : 0 < (2:ℕ)^J := by positivity
  omega

/-- Common envelope at fixed multiplier. It is independent of the fine index. -/
def Dyadic (G : Gauge) (F : ℕ → ℝ) (t : ℝ) (m : ℕ) : Prop :=
  100 ≤ m ∧ t ≤ (m:ℝ) ∧ ∃ J A C, 16*2^J ≤ m ∧ m ≤ 2^(2^J:ℕ) ∧
    Chain Step t m (1/64) (2^J) J (kappa G t m) A C ∧
    ∀ j ≤ J, 0 ≤ C j ∧ C j ≤ 16^j * F j

def reduced (F : ℕ → ℝ) (j : ℕ) := 4*(1/4:ℝ)^j*F j

variable (G : Gauge)

theorem dyadic_hits {F : ℕ → ℝ} {t : ℝ} (h : Dyadic G F t m) :
    Hits G (reduced F) t m := by
  obtain ⟨hm,ht,J,A,C,_,hN,chain,cap⟩ := h
  refine ⟨hm,ht,2^J,J,A,C,hN,chain,fun j hj => ⟨(cap j hj).1,?_⟩⟩
  apply (mul_le_mul_of_nonneg_left (cap j hj).2
    (by positivity : 0 ≤ 4*(1/64:ℝ)^j)).trans
  unfold reduced
  rw [← mul_assoc, mul_assoc (4:ℝ), ← mul_pow]
  norm_num

theorem dyadic_often {ι : Type*} (l : Filter ι) (β : ι → ℝ) (M : ι → ℕ)
    {F : ℕ → ℕ → ℝ} {B : ℝ}
    (dom : ∀ L j, 0 ≤ F L j ∧ F L j ≤ B)
    (limit : ∀ j, Tendsto (fun L => F L j) atTop (𝓝 0))
    (many : ∃ᶠ L in atTop, ∃ᶠ i in l, Dyadic G (F L) (β i) (L*M i)) :
    Often l β M (Six G) := by
  have hw := ((summable_geometric_of_lt_one
    (by norm_num : (0:ℝ) ≤ 1/4) (by norm_num)).mul_left 4).mul_right B
  apply fixed_multiplier G l β M (f := fun L => reduced (F L)) hw
  · intro L j
    exact ⟨mul_nonneg (by positivity) (dom L j).1,
      mul_le_mul_of_nonneg_left (dom L j).2 (by positivity)⟩
  · intro j
    simpa [reduced] using (limit j).const_mul (4*(1/4:ℝ)^j)
  · exact many.mono fun _ h => h.mono fun _ hit => dyadic_hits G hit

#print axioms lengths
#print axioms geometric_stride
#print axioms fit
#print axioms dyadic_hits
#print axioms dyadic_often

end YMR234
end
