import InfiniteOne
import InfiniteMain
import InfinitePlain
/-!
# YM-R110x: lattices on which the hypothesis `OneBox` holds

`OneBox l β` is the only hypothesis of `BoxPlane`.  Here it is proved on explicit lattices, without the renormalization group:
the coupling is weak and the side `l` of the small torus is between two powers of the logarithm of the coupling.

* **`weak_box`**: for every `C`, `q` and all large `b`: `OneBox l (b / 36)` for all `l` with
  `100 ((log b)² + 1) ≤ l ≤ C (log b)^q`.  Proof: `Laplace.core` for the Wilson weight itself (`bare_dens`).
* **`weak_plane`**: on these lattices the state on `ℤ² × (ZMod l)²` exists and its correlations decay like `exp (-1.3 r / l)`.
  This statement has **no open hypothesis**.  `exists_plane`: such lattices exist with `β` and `l` as large as one likes.

**What this does not say.**  It is the step `N = 0` of `Theorem3`: one lattice, on which the coupling is so weak that the small
torus is much smaller than the correlation length of the theory.  There is no limit of the lattice spacing in it, and the gap
is the one of the twist.  `Theorem3` needs the histories (`HypothesisS sheetGroup`) for `N ≥ 1`.
-/
set_option autoImplicit false
set_option maxHeartbeats 400000
noncomputable section
namespace YM.Sheets
open MeasureTheory Set Lattice Wilson Sectors RG
open YMR110x (Z bx Abox Strip Z_pos mm)
open scoped BigOperators

/-- The integrals over the three sectors are partition functions of the boxes. -/
theorem weight_D {n : Side} (b : ℝ) : WW dD 0 hD (bare (n := n) b) = Z (LL n kD) false (b/36) := by
  have hF : Integrable (bare b) (prior sheetGroup n) := bare_integrable b
  have e : (∫ U in Good comp n {hh hD}, bare b U ∂prior sheetGroup n) = KK n * WW dD 0 hD (bare (n := n) b) := by
    rw [UV_integral (δ := dD) (φ := 0) hF fun t U => bare_gauge b U t]; rfl
  rw [prop4_D] at e
  exact (mul_left_cancel₀ (KK_pos (n := n)).ne' e).symm
theorem weight_B {n : Side} (b : ℝ) : WW dB 0 hB (bare (n := n) b) = Z (LL n kB) false (b/36) ^ 2 := by
  have hF : Integrable (bare b) (prior sheetGroup n) := bare_integrable b
  have e : (∫ U in Good comp n {hh hB}, bare b U ∂prior sheetGroup n) = KK n * WW dB 0 hB (bare (n := n) b) := by
    rw [UV_integral (δ := dB) (φ := 0) hF fun t U => bare_gauge b U t]; rfl
  rw [prop4_B] at e
  exact (mul_left_cancel₀ (KK_pos (n := n)).ne' e).symm
theorem weight_b {n : Side} (b : ℝ) : WW dB fb hb (bare (n := n) b) = Z (LL n kB) true (b/36) ^ 2 := by
  have hF : Integrable (bare b) (prior sheetGroup n) := bare_integrable b
  have e : (∫ U in Good comp n {hh hb}, bare b U ∂prior sheetGroup n) = KK n * WW dB fb hb (bare (n := n) b) := by
    rw [UV_integral (δ := dB) (φ := fb) hF fun t U => bare_gauge b U t]; rfl
  rw [prop4_b] at e
  exact (mul_left_cancel₀ (KK_pos (n := n)).ne' e).symm

/-- The condition on the factor for the fields with a large plaquette. -/
theorem gas_ok {m : ℝ} (hm : 3 ≤ m) {l : ℕ} (hl : 1 ≤ l) :
    Real.exp (-(15/32 * m ^ 2)) ≤ Real.exp ((l:ℝ) ^ 4 * Real.exp (-(m ^ (1/5 : ℝ)))) - 1 := by
  have h1 : m ^ (1/5 : ℝ) ≤ m := by
    calc m ^ (1/5 : ℝ) ≤ m ^ (1:ℝ) := Real.rpow_le_rpow_of_exponent_le (by linarith) (by norm_num)
      _ = m := Real.rpow_one m
  have h2 : Real.exp (-(15/32 * m ^ 2)) ≤ Real.exp (-(m ^ (1/5 : ℝ))) := by
    refine Real.exp_le_exp.2 (neg_le_neg (h1.trans ?_))
    nlinarith
  have h3 : (1:ℝ) ≤ (l:ℝ) ^ 4 := one_le_pow₀ (Nat.one_le_cast.2 hl)
  have h4 := Real.add_one_le_exp ((l:ℝ) ^ 4 * Real.exp (-(m ^ (1/5 : ℝ))))
  have h5 : Real.exp (-(m ^ (1/5 : ℝ))) ≤ (l:ℝ) ^ 4 * Real.exp (-(m ^ (1/5 : ℝ))) :=
    le_mul_of_one_le_left (Real.exp_pos _).le h3
  linarith

/-- From the weights of the three sectors to the inequality `OneBox`. -/
theorem box_of_weights {l : ℕ} [NeZero l] {β : ℝ} (hβ : 0 ≤ β)
    (h1 : Z (bx (3*l) (6*l) l) false β ^ 2 ≤ 2 * Real.exp (405/100000) * Z (bx (6*l) (6*l) l) false β)
    (h2 : Z (bx (3*l) (6*l) l) true β ^ 2 ≤ Z (bx (6*l) (6*l) l) false β / 10 ^ 9) : OnePage.OneBox l β := by
  have hl : 1 ≤ l := Nat.one_le_iff_ne_zero.2 (NeZero.ne l)
  have hm : Z (bx (6*l) (6*l) l) false β ≤ Z (bx (3*l) (6*l) l) false β ^ 2 := by
    refine le_trans (le_of_eq ?_) (YMR110x.Z_double hβ (3*l) (6*l) l (by omega))
    exact YMR110x.Z_congr (by congr 1; ring) false _
  have p1 := Z_pos (L := bx (3*l) (6*l) l) false β
  have p2 := Z_pos (L := bx (6*l) (6*l) l) false β
  have k1 : Z (bx (3*l) (6*l) l) false β ^ 2 ≤ 2 * Real.exp (41/10000) * Z (bx (6*l) (6*l) l) false β := by
    refine h1.trans (mul_le_mul_of_nonneg_right ?_ p2.le)
    exact mul_le_mul_of_nonneg_left (Real.exp_le_exp.2 (by norm_num)) (by norm_num)
  have k2 : Z (bx (3*l) (6*l) l) true β ≤ Z (bx (3*l) (6*l) l) false β / 1000 := by
    refine (abs_le_of_sq_le_sq' (h2.trans ?_) (by linarith)).2
    rw [div_pow]
    linarith
  intro ε hε
  obtain ⟨hS, hk⟩ := strip_cost hβ l k1 k2 hε
  exact onebox_of_strip hl hS hk

theorem LL_D' {n : Side} {l : ℕ} (hn : n.val = l) : LL n kD = bx (6*l) (6*l) l := by subst hn; exact LL_D n
theorem LL_B' {n : Side} {l : ℕ} (hn : n.val = l) : LL n kB = bx (3*l) (6*l) l := by subst hn; exact LL_B n

theorem direct_le : plainClip.direct ≤ 1 := le_of_eq rfl

/-- **The inequality `OneBox` holds at weak coupling**, if the side of the small torus is between two powers of the logarithm of
the coupling.  No renormalization group is used. -/
theorem weak_box (C : ℝ) (q : ℕ) : ∃ b₁ : ℝ, ∀ b : ℝ, b₁ ≤ b → ∀ l : ℕ, 100 * (Real.log b ^ 2 + 1) ≤ (l:ℝ) →
    (l:ℝ) ≤ C * Real.log b ^ q → 0 ≤ b ∧ l ≠ 0 ∧ OnePage.OneBox l (b / 36) := by
  obtain ⟨c0, hch⟩ := YMR110x.haarChart
  obtain ⟨Cf, kf, hCf, hN⟩ := YMR110x.near_flat
  obtain ⟨Cb, kb, hCb, hNb⟩ := YMR110x.no_flat_b
  obtain ⟨Cn, kn, hCn, hS⟩ := YMR110x.stabilizer
  obtain ⟨l0, hR⟩ := YMR110x.ratio_le (σ := 1) (lam := plainClip.direct) (C := 0) one_pos plainClip.quadratic_pos direct_le le_rfl
  have ev1 := YMR110x.nums_ev (η := 1 / 10 ^ 6) (c0 := c0) (Cb := Cb) (C := C) (kf := kf) (kb := kb) (kn := kn) (l0 := l0) (q := q)
    (σ := 1) (c := 0) (θ := 0) (by norm_num) hCf hCn.le plainClip.quadratic_pos plainClip.tail_pos one_pos le_rfl zero_le_one
  have ev2 := YMR110x.ev_small C 1 1 q 0 1 one_pos
  have ev3 := YMR110x.ev_large C 3 1 q 0 one_pos
  obtain ⟨b₁, hb₁⟩ := Filter.eventually_atTop.1 ((ev1.and (ev2.and ev3)).and (Filter.eventually_ge_atTop (1:ℝ)))
  refine ⟨b₁, fun b hb l h1 h2 => ?_⟩
  obtain ⟨⟨k1, k2, k3⟩, k4⟩ := hb₁ b hb
  have H := k1 l h1 h2
  have t1 := k2 l h2
  have t2 := k3 l h2
  have hb0 : 0 < b := by linarith
  have hl1 : 1 ≤ l := H.l_one
  haveI : NeZero l := ⟨by omega⟩
  have hsq : 0 < √b := Real.sqrt_pos.2 hb0
  have hmm : 3 ≤ mm b := by
    have := Real.log_nonneg k4
    rw [pow_zero, mul_one, one_mul] at t2
    linarith
  have hm0 : 0 < mm b := by linarith
  have t3 : mm b * (√b)⁻¹ ≤ 1 := by
    rw [pow_zero, one_mul, one_mul, pow_one] at t1
    exact t1
  refine ⟨hb0.le, by omega, ?_⟩
  obtain ⟨p, hp⟩ : ∃ p : BudgetPoint, p.threshold = mm b * (√b)⁻¹ :=
    ⟨⟨2, 6, 1, 1, mm b * (√b)⁻¹, le_rfl, le_rfl, one_pos, one_pos, mul_pos hm0 (inv_pos.2 hsq), t3⟩, rfl⟩
  obtain ⟨n, hn⟩ : ∃ n : Side, n.val = l := ⟨⟨l, hl1⟩, rfl⟩
  have hthr : b * (15/32 * p.threshold ^ 2) = 15/32 * mm b ^ 2 := by
    rw [hp, mul_pow, inv_pow, Real.sq_sqrt hb0.le]
    field_simp
  have e1 : 0 ≤ (l:ℝ) ^ 4 * b ^ (-(11/10) : ℝ) := by positivity
  have e0 : 0 ≤ 2 * mm b ^ (0:ℝ) := by rw [Real.rpow_zero]; norm_num
  have D : Dens (n := n) (bare b) (noPath sheetGroup) plainClip p b 1 0 (2 * mm b ^ (0:ℝ)) 0 ((l:ℝ) ^ 4 * b ^ (-(11/10) : ℝ))
      (Real.exp ((l:ℝ) ^ 4 * Real.exp (-(mm b ^ (1/5 : ℝ)))) - 1) :=
    bare_dens hb0.le one_pos le_rfl e0 e1 (by rw [hthr]; exact gas_ok hmm hl1)
  rw [← hp] at H
  obtain ⟨m1, m2, -, -⟩ := core D hn direct_le hch hCf hN hNb hCn.le hS hR H
  rw [weight_D, weight_B, YMR110x.Z_congr (LL_D' hn), YMR110x.Z_congr (LL_B' hn)] at m1
  rw [weight_D, weight_b, YMR110x.Z_congr (LL_D' hn), YMR110x.Z_congr (LL_B' hn)] at m2
  exact box_of_weights (by positivity) m1 m2

end YM.Sheets

namespace OnePage
open MeasureTheory Filter

/-- **The state on the infinite plane at weak coupling**, with the decay of its correlations; no open hypothesis.  For every `C`,
`q` and all large `b`: on all lattices with the coupling `b / 36` and a side `l` of the small torus with
`100 ((log b)² + 1) ≤ l ≤ C (log b)^q`. -/
theorem weak_plane (C : ℝ) (q : ℕ) : ∃ b₁ : ℝ, ∀ b : ℝ, b₁ ≤ b → ∀ l : ℕ, 100 * (Real.log b ^ 2 + 1) ≤ (l:ℝ) →
    (l:ℝ) ≤ C * Real.log b ^ q → ∃ μ : Measure ZField, PlaneState l (b / 36) μ ∧ ∀ w : ℕ, Decorrelates l μ w := by
  obtain ⟨b₁, h⟩ := YM.Sheets.weak_box C q
  refine ⟨b₁, fun b hb l h1 h2 => ?_⟩
  obtain ⟨hb0, hl, hbox⟩ := h b hb l h1 h2
  exact box_plane l (b / 36) hl (by positivity) hbox

/-- Such lattices exist, with a coupling and a side as large as one likes. -/
theorem exists_plane (m : ℕ) : ∃ (l : ℕ) (β : ℝ), m ≤ l ∧ (m : ℝ) ≤ β ∧
    ∃ μ : Measure ZField, PlaneState l β μ ∧ ∀ w : ℕ, Decorrelates l μ w := by
  obtain ⟨b₁, h⟩ := weak_plane 300 2
  have h1 : ∀ᶠ b : ℝ in atTop, (m : ℝ) + 1 ≤ Real.log b := Real.tendsto_log_atTop.eventually_ge_atTop _
  obtain ⟨b, hb1, hb2, hb3⟩ := (h1.and ((eventually_ge_atTop b₁).and (eventually_ge_atTop (36 * (m:ℝ))))).exists
  have hm : (0:ℝ) ≤ m := Nat.cast_nonneg m
  have h2 : (m:ℝ) + 1 ≤ Real.log b ^ 2 := by nlinarith
  have h3 := Nat.le_ceil (100 * (Real.log b ^ 2 + 1))
  have h4 := Nat.ceil_lt_add_one (by positivity : 0 ≤ 100 * (Real.log b ^ 2 + 1))
  refine ⟨⌈100 * (Real.log b ^ 2 + 1)⌉₊, b / 36, ?_, by linarith, h b hb2 _ h3 (by linarith)⟩
  have h5 : (m:ℝ) ≤ (⌈100 * (Real.log b ^ 2 + 1)⌉₊ : ℝ) := by linarith
  exact_mod_cast h5

end OnePage
#print axioms YM.Sheets.weak_box
#print axioms OnePage.weak_plane
#print axioms OnePage.exists_plane
