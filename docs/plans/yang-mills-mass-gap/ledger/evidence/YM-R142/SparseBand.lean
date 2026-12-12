import ShortReturn

/-! A fixed finite error per selected window can suffice even without
a common bound on the short-period cost. -/
set_option autoImplicit false
set_option maxHeartbeats 2200000
noncomputable section
namespace YMR142
open Filter MeasureTheory Measure YM YMR134S YMR139
open scoped NNReal Topology

/-- The envelope can be checked on different unbounded sets for
different r. Growth of the multiplier slower than every exponential
is allowed. -/
def Upper (X : ℕ → ℝ) : Prop :=
  ∀ r : ℝ, rate < r → ∃ C : ℝ, ∃ᶠ j in atTop, X j ≤ C * r^j

theorem adjacent_of_upper {X : ℕ → ℝ} (nn : ∀ j, 0 ≤ X j)
    (lc : ∀ j, X (j+1)^2 ≤ X j * X (j+2)) (up : Upper X) (n : ℕ) :
    X (n+1) ≤ rate * X n := by
  by_contra! bad
  have hp : 0 < X n := by
    obtain h | h := (nn n).eq_or_lt
    · have z := lc n
      rw [← h, zero_mul] at z
      rw [← h, mul_zero] at bad
      nlinarith [sq_pos_of_pos bad]
    exact h
  obtain ⟨r,hr,hrt⟩ := exists_between ((lt_div_iff₀ hp).mpr bad)
  obtain ⟨p,hp0,hpr⟩ := exists_between hr
  have pos : 0 < p := (show (0:ℝ) < rate by unfold rate; norm_num).trans hp0
  have rp := pos.trans hpr
  obtain ⟨C,good⟩ := up p hp0
  have tend := tendsto_pow_atTop_nhds_zero_of_lt_one (div_nonneg pos.le rp.le)
    ((div_lt_one rp).mpr hpr)
  have endLt := (tend.const_mul (C*p^n)).eventually
    (gt_mem_nhds (show C*p^n*0 < X n by simpa using hp))
  obtain ⟨k,hk⟩ := eventually_atTop.1 endLt
  obtain ⟨l,small,large⟩ := (good.and_eventually (eventually_ge_atTop (n+k))).exists
  obtain ⟨m,rfl⟩ := Nat.exists_eq_add_of_le (show n ≤ l by omega)
  have growth := persistent lc n r rp hp ((lt_div_iff₀ hp).mp hrt).le m
  have short := hk m (by omega)
  apply short.not_ge
  change X n ≤ C * p^n * (p/r)^m
  rw [div_pow, ← mul_div_assoc (C*p^n) (p^m) (r^m), le_div_iff₀ (pow_pos rp m)]
  rw [mul_comm (X n), mul_assoc, ← pow_add]
  exact growth.trans small

theorem upper_decay {X : ℕ → ℝ} (nn : ∀ j, 0 ≤ X j)
    (lc : ∀ j, X (j+1)^2 ≤ X j * X (j+2)) (up : Upper X) (n : ℕ) :
    X n ≤ X 0 * rate^n := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [pow_succ]
    exact (adjacent_of_upper nn lc up n).trans
      ((mul_le_mul_of_nonneg_left ih (show 0 ≤ rate from sq_nonneg _)).trans_eq (by ring))

variable {Γ : Type*} {F : Filter Γ} {H : Gauge} {β : Γ → ℝ}
    {n M : Γ → ℕ} {L : ℕ} {X : ℕ → ℝ}

def SparseCost (F : Filter Γ) (H : Gauge) (β : Γ → ℝ) (n M : Γ → ℕ)
    (L : ℕ) (X : ℕ → ℝ) : Prop :=
  ∀ r : ℝ, rate < r → ∃ C : ℝ, ∃ᶠ j in atTop, ∃ B ε : ℝ,
    0 ≤ B ∧ 0 ≤ ε ∧ rate^j * B + ε ≤ C*r^j ∧ Match F H β n M L j (X j) B ε

theorem sparse_upper (hM : Tendsto (fun r => L*M r) F atTop)
    (side : ∀ᶠ r in F, L*M r ≤ n r)
    (seed : RawSeed F H β (fun r => L*M r))
    (data : SparseCost F H β n M L X) : Upper X := by
  intro r h
  obtain ⟨C,ok⟩ := data r h
  refine ⟨C,ok.mono ?_⟩
  rintro j ⟨B,ε,_,_,cap,matchAt⟩
  exact (returning hM side seed matchAt).trans cap

theorem sparse_of_bounded (B : ℝ) (bp : 0 ≤ B)
    (data : ∃ᶠ j in atTop, ∀ e : ℝ, 0 < e → Match F H β n M L j (X j) B e) :
    SparseCost F H β n M L X := by
  intro r h
  have rp := (show (0:ℝ) < rate by unfold rate; norm_num).trans h
  refine ⟨B+1,data.mono ?_⟩
  intro j ok
  refine ⟨B,r^j,bp,(pow_pos rp j).le,?_,ok _ (pow_pos rp j)⟩
  have hh := mul_le_mul_of_nonneg_right (pow_le_pow_left₀
    (show 0 ≤ rate from sq_nonneg _) h.le j) bp
  linarith only [hh]

#print axioms adjacent_of_upper
#print axioms upper_decay
#print axioms sparse_upper
#print axioms sparse_of_bounded
end YMR142
end
