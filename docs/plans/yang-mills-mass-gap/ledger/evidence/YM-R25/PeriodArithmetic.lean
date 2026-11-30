import YM.Price.Waits

namespace YangMills.PeriodSelection

/-- Choose an explicit request to the public every-order refinement clause. The
index is natural subtraction, which is exact only after the offset is reached. -/
theorem dyadic_request (M L : ℕ) (hL : 0 < L) :
    ∃ K : ℕ, ∃ p : ℕ → ℕ, StrictMono p ∧
      ∀ j, 4*(M+p j+1) = 4*L*2^(K+j) := by
  let K := M+1
  have large (j : ℕ) : M+1 ≤ L*2^(K+j) := by
    have grow : K+j < 2^(K+j) := Nat.lt_two_pow_self
    have mult : 2^(K+j) ≤ L*2^(K+j) := by
      simpa using Nat.mul_le_mul_right (2^(K+j)) hL
    dsimp [K] at grow mult ⊢
    omega
  let p := fun j => L*2^(K+j) - (M+1)
  refine ⟨K,p,strictMono_nat_of_lt_succ (fun j => ?_),fun j => ?_⟩
  · have pos : 0 < L*2^(K+j) := by positivity
    have next : L*2^(K+(j+1)) = 2*(L*2^(K+j)) := by
      rw [← Nat.add_assoc, pow_succ]
      ring
    dsimp [p]
    rw [next]
    have h := large j
    omega
  · have h := large j
    dsimp [p]
    calc
      4*(M+(L*2^(K+j)-(M+1))+1) = 4*(L*2^(K+j)) := by omega
      _ = 4*L*2^(K+j) := by ring

#print axioms dyadic_request
end YangMills.PeriodSelection
