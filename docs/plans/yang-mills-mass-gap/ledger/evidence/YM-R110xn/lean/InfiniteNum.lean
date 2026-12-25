import Spectra
/-!
# YM-R110x: one box is enough for the limit of both long sides, the numeric part

No lattice.  `Z` is a strip (`Criterion.Strip`): the partition functions of the boxes `(x, y)`, which can be read as traces in
both directions.  `f x y` are numbers, for example the expectations of one function on the boxes `(x, y)`.

* `OneWay Z f a w`: on every circle `y` the numbers `f x y` are close to a number `g` that does not depend on `x`, with an error
  that is given by the sums `exc` over the excited members of the family that reads `Z` on this circle:
  `|f x y - g| ≤ a (exc (x - w) + exc x)`.
* `plane_limit`: if the cost of the box `(3l, 6l)` is at most `.0084` and `f` has this property in both directions, then `f x y`
  converges when both `x` and `y` go to infinity, independently of each other, and
  `|f x y - ω| ≤ 3 a exp (-(13/40) min (x, y) / l)` as soon as `min (x, y)` is at least `6 l` and at least `4 w`.

This is the numeric part of Proposition 3 of YM-R110t, for one copy.  The constants: with `u = Q^(2^k)`,
`Q = 12/5 * .0084 ≤ exp (-3.9) ≤ 1/49`, `M = 2^k 3l` and `2M ≤ min (x, y) ≤ 4M` the error is at most
`(.934 + .46 + .725) a u ≤ 3 a u`.
-/
set_option autoImplicit false
noncomputable section
namespace YMR110x
open Real Filter Topology

theorem num_exp : (12/5 * (84/10000) : ℝ) ≤ exp (-(39/10)) := by
  rw [exp_neg]
  rw [show (12/5 * (84/10000) : ℝ) = (625/12.6)⁻¹ by norm_num]
  apply inv_anti₀ (exp_pos _)
  have e2 : exp (39/10) = exp 1 ^ 4 * exp (-(1/10)) := by
    rw [← exp_nat_mul, ← exp_add]; congr 1; norm_num
  have h3 := exp_one_lt_d9
  have h4 : exp (-(1/10)) ≤ 90485/100000 := by
    have h6 : (1:ℝ) + 1/10 + (1/10)^2/2 + (1/10)^3/6 ≤ exp (1/10) := by
      have := Real.sum_le_exp_of_nonneg (x := 1/10) (by norm_num) 4
      norm_num [Finset.sum_range_succ, Nat.factorial] at this ⊢
      linarith
    rw [exp_neg]
    calc (exp (1/10))⁻¹ ≤ ((1:ℝ) + 1/10 + (1/10)^2/2 + (1/10)^3/6)⁻¹ := inv_anti₀ (by norm_num) h6
      _ ≤ _ := by norm_num
  rw [e2]
  have h7 : exp 1 ^ 4 ≤ (2.7182818286:ℝ)^4 := pow_le_pow_left₀ (exp_pos _).le h3.le 4
  calc exp 1 ^ 4 * exp (-(1/10)) ≤ (2.7182818286:ℝ)^4 * (90485/100000) := by
        exact mul_le_mul h7 h4 (exp_pos _).le (by positivity)
    _ ≤ _ := by norm_num

theorem num_exp' : exp (-(39/10)) ≤ (1/49 : ℝ) := by
  rw [exp_neg, show (1/49 : ℝ) = (49 : ℝ)⁻¹ by norm_num]
  apply inv_anti₀ (by norm_num)
  have e2 : exp (39/10) = exp 1 ^ 4 * exp (-(1/10)) := by
    rw [← exp_nat_mul, ← exp_add]; congr 1; norm_num
  have h3 := exp_one_gt_d9
  have h4 : (9/10 : ℝ) ≤ exp (-(1/10)) := by
    have := add_one_le_exp (-(1/10) : ℝ); linarith
  rw [e2]
  have h7 : (2.7182818283:ℝ)^4 ≤ exp 1 ^ 4 := pow_le_pow_left₀ (by norm_num) h3.le 4
  calc (49:ℝ) ≤ (2.7182818283:ℝ)^4 * (9/10) := by norm_num
    _ ≤ exp 1 ^ 4 * exp (-(1/10)) := mul_le_mul h7 h4 (by norm_num) (by positivity)

/-- The small number of the scale `j`: `u j = exp (-3.9) ^ (2^j)`. -/
def uu (j : ℕ) : ℝ := exp (-(39/10)) ^ (2^j)

theorem uu_pos (j : ℕ) : 0 < uu j := pow_pos (exp_pos _) _
theorem uu_le (j : ℕ) : uu j ≤ 1/49 := by
  unfold uu
  have h0 : exp (-(39/10)) ≤ 1 := num_exp'.trans (by norm_num)
  exact (pow_le_of_le_one (exp_pos _).le h0 (Nat.two_pow_pos j).ne').trans num_exp'

/-- The numbers `u` decrease at least geometrically. -/
theorem uu_add (k i : ℕ) : uu (k + i) ≤ uu k * (1/49)^i := by
  have e : uu (k + i) = uu k ^ (2^i) := by unfold uu; rw [← pow_mul, ← pow_add]
  have h1 : uu k ≤ 1 := (uu_le k).trans (by norm_num)
  have h2 : i + 1 ≤ 2^i := Nat.lt_two_pow_self
  calc uu (k + i) = uu k ^ (2^i) := e
    _ ≤ uu k ^ (i + 1) := pow_le_pow_of_le_one (uu_pos k).le h1 h2
    _ = uu k * uu k ^ i := by rw [pow_succ']
    _ ≤ uu k * (1/49)^i := mul_le_mul_of_nonneg_left (pow_le_pow_left₀ (uu_pos k).le (uu_le k) i) (uu_pos k).le

variable {Z : ℕ → ℕ → ℝ} {l : ℕ}

theorem kap_uu (h : Strip Z) (hl : 1 ≤ l) (hk : cost Z (3*l) (6*l) ≤ 84/10000) (j : ℕ) :
    0 ≤ kap Z (2^j * (3*l)) ∧ kap Z (2^j * (3*l)) ≤ 5/12 * uu j := by
  have e : kap Z (3*l) = cost Z (3*l) (6*l) := by unfold kap; congr 1; ring
  have hk' : kap Z (3*l) ≤ 84/10000 := by rw [e]; exact hk
  have hn : 2 ≤ 3*l := by omega
  have h0 := kap_nonneg h hn
  have hit := kap_iterate h hn (by linarith) j
  have hM : 2 ≤ 2^j * (3*l) := hn.trans (Nat.le_mul_of_pos_left _ (Nat.two_pow_pos j))
  refine ⟨kap_nonneg h hM, hit.trans ?_⟩
  have h1 : 12/5 * kap Z (3*l) ≤ exp (-(39/10)) := le_trans (by linarith) num_exp
  have h2 : (12/5 * kap Z (3*l)) ^ (2^j) ≤ uu j := pow_le_pow_left₀ (by linarith) h1 _
  linarith

/-- The sum over the excited members at the time `M = 2^j 3l`, on every circle between `2M` and `4M`. -/
theorem exc_between (h : Strip Z) (hl : 1 ≤ l) (hk : cost Z (3*l) (6*l) ≤ 84/10000) (j : ℕ) {y : ℕ}
    (h1 : 2 * (2^j * (3*l)) ≤ y) (h2 : y ≤ 4 * (2^j * (3*l))) {ι : Type} {lam : ι → ℝ} {top : ι} (hr : Reads Z y lam top) :
    exc lam top (2^j * (3*l)) ≤ 11/24 * uu j := by
  obtain ⟨k0, k1⟩ := kap_uu h hl hk j
  have hM : 2 ≤ 2^j * (3*l) := (show 2 ≤ 3*l by omega).trans (Nat.le_mul_of_pos_left _ (Nat.two_pow_pos j))
  have hb := between h hM (by linarith [uu_le j]) h1 h2 hr
  linarith

/-- The same on the circle `2M`, with a better constant. -/
theorem exc_at (h : Strip Z) (hl : 1 ≤ l) (hk : cost Z (3*l) (6*l) ≤ 84/10000) (j : ℕ) {ι : Type} {lam : ι → ℝ} {top : ι}
    (hr : Reads Z (2 * (2^j * (3*l))) lam top) : exc lam top (2^j * (3*l)) ≤ 9/40 * uu j := by
  obtain ⟨k0, k1⟩ := kap_uu h hl hk j
  have hM : 2 ≤ 2^j * (3*l) := (show 2 ≤ 3*l by omega).trans (Nat.le_mul_of_pos_left _ (Nat.two_pow_pos j))
  have hb := hr.exc_le hM (by change kap Z _ ≤ _; linarith [uu_le j])
  change _ ≤ 27/50 * kap Z _ at hb
  linarith

/-- On every circle the numbers `f x y` are close to a number that does not depend on `x`. -/
def OneWay (Z : ℕ → ℕ → ℝ) (f : ℕ → ℕ → ℝ) (a : ℝ) (w : ℕ) : Prop :=
  ∀ y, w + 2 ≤ y → ∀ (ι : Type) (lam : ι → ℝ) (top : ι), Reads Z y lam top →
    ∃ g : ℝ, ∀ x, w + 2 ≤ x → |f x y - g| ≤ a * (exc lam top (x - w) + exc lam top x)

variable {f : ℕ → ℕ → ℝ} {a : ℝ} {w : ℕ}

/-- One circle: from a bound `σ` for the excited members at the time `M`. -/
theorem near_circle (h : Strip Z) (hl : 1 ≤ l) (ha : 0 ≤ a) (hf : OneWay Z f a w) {j : ℕ} (hw : w ≤ 2^j * (3*l)) {y : ℕ}
    (h1 : 2 * (2^j * (3*l)) ≤ y) {σ : ℝ}
    (hσ : ∀ (ι : Type) (lam : ι → ℝ) (top : ι), Reads Z y lam top → exc lam top (2^j * (3*l)) ≤ σ) :
    ∃ g : ℝ, (∀ x, 2 * (2^j * (3*l)) ≤ x → |f x y - g| ≤ a * (σ + σ^2)) ∧
      ∀ x, 4 * (2^j * (3*l)) ≤ x → |f x y - g| ≤ a * (2 * σ^2) := by
  have hM : 3 ≤ 2^j * (3*l) := (show 3 ≤ 3*l by omega).trans (Nat.le_mul_of_pos_left _ (Nat.two_pow_pos j))
  set M := 2^j * (3*l) with hMd
  obtain ⟨ι, lam, top, hr⟩ := h.spec y (by omega)
  obtain ⟨g, hg⟩ := hf y (by omega) ι lam top hr
  have s0 := exc_nonneg hr.1 M
  have s1 := hσ ι lam top hr
  have s2 : exc lam top (2*M) ≤ σ^2 := (exc_double hr.1 (by omega)).trans (pow_le_pow_left₀ s0 s1 2)
  refine ⟨g, fun x hx => (hg x (by omega)).trans (mul_le_mul_of_nonneg_left ?_ ha),
    fun x hx => (hg x (by omega)).trans (mul_le_mul_of_nonneg_left ?_ ha)⟩
  · have t1 : exc lam top (x - w) ≤ exc lam top M := exc_anti hr.1 (by omega) (by omega)
    have t2 : exc lam top x ≤ exc lam top (2*M) := exc_anti hr.1 (by omega) (by omega)
    linarith
  · have t1 : exc lam top (x - w) ≤ exc lam top (2*M) := exc_anti hr.1 (by omega) (by omega)
    have t2 : exc lam top x ≤ exc lam top (2*M) := exc_anti hr.1 (by omega) (by omega)
    linarith

theorem two_points {A B g p q : ℝ} (h1 : |A - g| ≤ p) (h2 : |B - g| ≤ q) : |A - B| ≤ p + q := by
  have e : A - B = (A - g) - (B - g) := by ring
  rw [e]; exact (abs_sub _ _).trans (add_le_add h1 h2)

section Moves
variable (h : Strip Z) (hl : 1 ≤ l) (hk : cost Z (3*l) (6*l) ≤ 84/10000) (ha : 0 ≤ a) (hf : OneWay Z f a w) {j : ℕ}
  (hw : w ≤ 2^j * (3*l))
include h hl hk ha hf hw

/-- Any two times on a circle between `2M` and `4M`. -/
theorem move_any {y x x' : ℕ} (h1 : 2 * (2^j * (3*l)) ≤ y) (h2 : y ≤ 4 * (2^j * (3*l))) (hx : 2 * (2^j * (3*l)) ≤ x)
    (hx' : 2 * (2^j * (3*l)) ≤ x') : |f x y - f x' y| ≤ 14/15 * a * uu j := by
  obtain ⟨g, g1, -⟩ := near_circle h hl ha hf hw h1 (σ := 11/24 * uu j) fun ι lam top hr => exc_between h hl hk j h1 h2 hr
  refine (two_points (g1 x hx) (g1 x' hx')).trans ?_
  have u0 := uu_pos j
  have u1 := uu_le j
  have u2 : uu j ^ 2 ≤ 1/49 * uu j := by nlinarith
  have h3 : 2 * (11/24 * uu j + (11/24 * uu j)^2) ≤ 14/15 * uu j := by nlinarith
  nlinarith [mul_le_mul_of_nonneg_left h3 ha]

/-- Any two times on the circle `2M`. -/
theorem move_two {x x' : ℕ} (hx : 2 * (2^j * (3*l)) ≤ x) (hx' : 2 * (2^j * (3*l)) ≤ x') :
    |f x (2 * (2^j * (3*l))) - f x' (2 * (2^j * (3*l)))| ≤ 23/50 * a * uu j := by
  obtain ⟨g, g1, -⟩ := near_circle h hl ha hf hw le_rfl (σ := 9/40 * uu j) fun ι lam top hr => exc_at h hl hk j hr
  refine (two_points (g1 x hx) (g1 x' hx')).trans ?_
  have u0 := uu_pos j
  have u1 := uu_le j
  have u2 : uu j ^ 2 ≤ 1/49 * uu j := by nlinarith
  have h3 : 2 * (9/40 * uu j + (9/40 * uu j)^2) ≤ 23/50 * uu j := by nlinarith
  nlinarith [mul_le_mul_of_nonneg_left h3 ha]

/-- From the time `2M` to the time `4M`, on the circle `2M`. -/
theorem double_two : |f (4 * (2^j * (3*l))) (2 * (2^j * (3*l))) - f (2 * (2^j * (3*l))) (2 * (2^j * (3*l)))| ≤
    23/100 * a * uu j := by
  obtain ⟨g, g1, g2⟩ := near_circle h hl ha hf hw le_rfl (σ := 9/40 * uu j) fun ι lam top hr => exc_at h hl hk j hr
  refine (two_points (g2 _ le_rfl) (g1 _ le_rfl)).trans ?_
  have u0 := uu_pos j
  have u1 := uu_le j
  have u2 : uu j ^ 2 ≤ 1/49 * uu j := by nlinarith
  have h3 : 2 * (9/40 * uu j)^2 + (9/40 * uu j + (9/40 * uu j)^2) ≤ 23/100 * uu j := by nlinarith
  nlinarith [mul_le_mul_of_nonneg_left h3 ha]

/-- From the time `2M` to the time `4M`, on the circle `4M`. -/
theorem double_four : |f (4 * (2^j * (3*l))) (4 * (2^j * (3*l))) - f (2 * (2^j * (3*l))) (4 * (2^j * (3*l)))| ≤
    48/100 * a * uu j := by
  obtain ⟨g, g1, g2⟩ := near_circle h hl ha hf hw (y := 4 * (2^j * (3*l))) (by omega) (σ := 11/24 * uu j)
    fun ι lam top hr => exc_between h hl hk j (by omega) le_rfl hr
  refine (two_points (g2 _ le_rfl) (g1 _ le_rfl)).trans ?_
  have u0 := uu_pos j
  have u1 := uu_le j
  have u2 : uu j ^ 2 ≤ 1/49 * uu j := by nlinarith
  have h3 : 2 * (11/24 * uu j)^2 + (11/24 * uu j + (11/24 * uu j)^2) ≤ 48/100 * uu j := by nlinarith
  nlinarith [mul_le_mul_of_nonneg_left h3 ha]
end Moves

/-- **The limit of both long sides, with a rate.** -/
theorem plane_limit (h : Strip Z) (hl : 1 ≤ l) (hk : cost Z (3*l) (6*l) ≤ 84/10000) (ha : 0 ≤ a) (hf : OneWay Z f a w)
    (hf' : OneWay Z (fun x y => f y x) a w) :
    ∃ ω : ℝ, ∀ x y : ℕ, 6*l ≤ min x y → 4*w ≤ min x y → |f x y - ω| ≤ 3 * a * exp (-(13/40) * (min x y : ℕ) / l) := by
  -- the diagonal
  set D : ℕ → ℝ := fun j => f (2 * (2^j * (3*l))) (2 * (2^j * (3*l))) with hD
  have step : ∀ j, w ≤ 2^j * (3*l) → |D (j+1) - D j| ≤ 71/100 * a * uu j := by
    intro j hw
    have e : 2 * (2^(j+1) * (3*l)) = 4 * (2^j * (3*l)) := by ring
    have h1 := double_two h hl hk ha hf hw
    have h2 := double_four h hl hk ha hf' hw
    change |f (4 * (2^j * (3*l))) (4 * (2^j * (3*l))) - f (4 * (2^j * (3*l))) (2 * (2^j * (3*l)))| ≤ _ at h2
    have e2 : D (j+1) - D j = (f (4 * (2^j * (3*l))) (4 * (2^j * (3*l))) - f (4 * (2^j * (3*l))) (2 * (2^j * (3*l)))) +
        (f (4 * (2^j * (3*l))) (2 * (2^j * (3*l))) - f (2 * (2^j * (3*l))) (2 * (2^j * (3*l)))) := by
      simp only [hD, e]; ring
    rw [e2]
    refine (abs_add_le _ _).trans ?_
    linarith
  have hgeo : ∀ k, w ≤ 2^k * (3*l) → ∀ i, dist (D (k + i)) (D (k + (i+1))) ≤ 71/100 * a * uu k * (1/49)^i := by
    intro k hw i
    have hw' : w ≤ 2^(k+i) * (3*l) := hw.trans (Nat.mul_le_mul_right _ (Nat.pow_le_pow_right (by norm_num) (Nat.le_add_right _ _)))
    have h1 := step (k+i) hw'
    rw [dist_comm, Real.dist_eq]
    refine h1.trans ?_
    have h2 := mul_le_mul_of_nonneg_left (uu_add k i) (show 0 ≤ 71/100 * a by linarith)
    linarith
  -- the limit
  have hk0 : w ≤ 2^w * (3*l) := (Nat.lt_two_pow_self (n := w)).le.trans (Nat.le_mul_of_pos_right _ (by omega))
  obtain ⟨ω, hω⟩ := cauchySeq_tendsto_of_complete (cauchySeq_of_le_geometric (1/49) _ (by norm_num) (hgeo w hk0))
  have hDω : Tendsto D atTop (𝓝 ω) := by
    have h1 : Tendsto (fun i => D (i + w)) atTop (𝓝 ω) := by simpa only [add_comm] using hω
    exact (tendsto_add_atTop_iff_nat w).1 h1
  have near : ∀ k, w ≤ 2^k * (3*l) → |D k - ω| ≤ 73/100 * a * uu k := by
    intro k hw
    have h1 : Tendsto (fun i => D (k + i)) atTop (𝓝 ω) := by
      have := (tendsto_add_atTop_iff_nat (f := D) k).2 hDω
      simpa only [add_comm] using this
    have h2 := dist_le_of_le_geometric_of_tendsto₀ (1/49) _ (by norm_num) (hgeo k hw) h1
    rw [add_zero, Real.dist_eq] at h2
    refine h2.trans ?_
    have h3 : 0 ≤ a * uu k := mul_nonneg ha (uu_pos k).le
    have e : 71/100 * a * uu k / (1 - 1/49) = 71/100 * 49/48 * (a * uu k) := by ring
    rw [e]; nlinarith
  refine ⟨ω, fun x y hm hw => ?_⟩
  -- the scale of `min x y`
  set m := min x y with hmd
  have hn2 : 0 < 6*l := by omega
  have hd : m / (6*l) ≠ 0 := (Nat.div_pos hm hn2).ne'
  set k := Nat.log 2 (m / (6*l)) with hkd
  have lo : 2 * (2^k * (3*l)) ≤ m := by
    have h1 : 2^k ≤ m / (6*l) := Nat.pow_log_le_self 2 hd
    have h2 := (Nat.le_div_iff_mul_le hn2).1 h1
    calc 2 * (2^k * (3*l)) = 2^k * (6*l) := by ring
      _ ≤ m := h2
  have hi : m ≤ 4 * (2^k * (3*l)) := by
    have h1 : m / (6*l) < 2^(k+1) := Nat.lt_pow_succ_log_self (by norm_num) _
    have h2 := (Nat.div_lt_iff_lt_mul hn2).1 h1
    calc m ≤ 2^(k+1) * (6*l) := h2.le
      _ = 4 * (2^k * (3*l)) := by ring
  have hwk : w ≤ 2^k * (3*l) := by omega
  have hnear := near k hwk
  -- from `(x, y)` to the diagonal
  have hdiag : |f x y - D k| ≤ (14/15 + 23/50) * a * uu k := by
    rcases le_total y x with hyx | hxy
    · have em : m = y := min_eq_right hyx
      have h1 := move_any h hl hk ha hf hwk (y := y) (x := x) (x' := 2 * (2^k * (3*l))) (by omega) (by omega) (by omega) le_rfl
      have h2 := move_two h hl hk ha hf' hwk (x := y) (x' := 2 * (2^k * (3*l))) (by omega) le_rfl
      change |f (2 * (2^k * (3*l))) y - D k| ≤ _ at h2
      have e : f x y - D k = (f x y - f (2 * (2^k * (3*l))) y) + (f (2 * (2^k * (3*l))) y - D k) := by ring
      rw [e]
      refine (abs_add_le _ _).trans ?_
      linarith
    · have em : m = x := min_eq_left hxy
      have h1 := move_any h hl hk ha hf' hwk (y := x) (x := y) (x' := 2 * (2^k * (3*l))) (by omega) (by omega) (by omega) le_rfl
      have h2 := move_two h hl hk ha hf hwk (x := x) (x' := 2 * (2^k * (3*l))) (by omega) le_rfl
      change |f x y - f x (2 * (2^k * (3*l)))| ≤ _ at h1
      change |f x (2 * (2^k * (3*l))) - D k| ≤ _ at h2
      have e : f x y - D k = (f x y - f x (2 * (2^k * (3*l)))) + (f x (2 * (2^k * (3*l))) - D k) := by ring
      rw [e]
      refine (abs_add_le _ _).trans ?_
      linarith
  have hu : uu k ≤ exp (-(13/40) * (m : ℕ) / l) := by
    have hl0 : (0:ℝ) < l := by exact_mod_cast hl
    unfold uu
    rw [← exp_nat_mul]
    apply exp_le_exp.2
    rw [div_eq_mul_inv, ← div_eq_mul_inv, le_div_iff₀ hl0]
    have h1 : (m : ℝ) ≤ 4 * (2^k * (3*l)) := by exact_mod_cast hi
    push_cast
    nlinarith
  have hau : 0 ≤ a * uu k := mul_nonneg ha (uu_pos k).le
  have e : f x y - ω = (f x y - D k) + (D k - ω) := by ring
  rw [e]
  refine (abs_add_le _ _).trans ?_
  calc |f x y - D k| + |D k - ω| ≤ (14/15 + 23/50) * a * uu k + 73/100 * a * uu k := add_le_add hdiag hnear
    _ ≤ 3 * a * uu k := by nlinarith
    _ ≤ 3 * a * exp (-(13/40) * (m : ℕ) / l) := mul_le_mul_of_nonneg_left hu (by linarith)

end YMR110x
#print axioms YMR110x.plane_limit
