import Regulator

/-! The finite conclusions for the *nominated* native kernel, including
eventual quadrature and frequent physical-regulator quantifiers. -/
set_option autoImplicit false
noncomputable section
namespace YMA07
open Matrix Unitary Finset Filter YMFormal
open scoped Topology BigOperators ComplexOrder

def RowMargin {ι : Type*} [Fintype ι] [DecidableEq ι]
    (K : Matrix ι ι ℂ) (b N : ℕ) (upper : ℝ) : Prop :=
  ∃ (U : unitary (Matrix ι ι ℂ)) (w : ι → ℝ) (o : ι) (L : ℝ),
    0 < L ∧ w o = 1 ∧ (∀ i, 0 ≤ w i ∧ w i ≤ 1) ∧
    ((L⁻¹:ℝ):ℂ) • K = conjStarAlgAut ℂ _ U (Matrix.diagonal fun i => (w i : ℂ)) ∧
    (∀ i, i ≠ o → w i ^ b ≤ 44/45) ∧ tail w o N < upper

theorem RowMargin.mono {ι : Type*} [Fintype ι] [DecidableEq ι]
    {K : Matrix ι ι ℂ} {b N : ℕ} {x y : ℝ} (H : RowMargin K b N x) (xy : x ≤ y) :
    RowMargin K b N y := by
  rcases H with ⟨U,w,o,L,lp,one,ran,diag,margin,ht⟩
  exact ⟨U,w,o,L,lp,one,ran,diag,margin,ht.trans_le xy⟩

private theorem strip_update (m N t : ℕ) : Function.update (strip m N) 0 t = strip t N := by
  funext i
  by_cases e : i=0
  · subst i; simp [strip]
  · simp [strip,e]

private theorem raw_ratio {ι : Type*} [Fintype ι] [DecidableEq ι]
    (K : Matrix ι ι ℂ) (p : K.PosSemidef) (m : ℕ) :
    (((K^m).trace)^2/(K^(2*m)).trace).re = ((K^m).trace).re^2/((K^(2*m)).trace).re := by
  simp only [raw_trace K p _,←Complex.ofReal_pow,←Complex.ofReal_div,Complex.ofReal_re]

/-- The output is eventual in q on any specified positive native sequence
realizing the physical rectangle traces. Auxiliary transverse slices may use
their own quadratures. -/
theorem nominated_native_margin (Z : Box → ℝ) (zp : ∀ x, PositiveBox x → 0 < Z x)
    (T : HasTransfers Z) {b N : ℕ} (hb : 0 < b)
    (seed : ∀ i, shortCost (fun y => Real.log (Z y)) b i ≤ 1/45)
    (k : ℕ) (lo : 4*(2^k*b) ≤ N) (hi : N < 8*(2^k*b))
    (Q : AxisQuadrature Z (strip (2^(k+1)*b) N) 0) :
    ∀ᶠ q in atTop, RowMargin (Q.K q) b N (9*(z (k+1))^2/16) := by
  let m := 2^(k+1)*b
  have mp : 0 < m := by dsimp [m]; positivity
  have np : 0 < N := by
    have h : 0 < 2^k*b := by positivity
    omega
  have sp (t : ℕ) (ht : 0 < t) : PositiveBox (strip t N) := by
    intro i; simp only [strip]; split <;> assumption
  have z1 := zp _ (sp m mp)
  have z2 := zp _ (sp (2*m) (by omega))
  have lim (t : ℕ) (ht : 0 < t) : Tendsto (fun q => (((Q.K q)^t).trace).re) atTop (𝓝 (Z (strip t N))) := by
    simpa only [strip_update] using Q.tends t ht
  have room := strip_from_seed Z zp T hb seed k lo hi
  have ratio : Z (strip m N)^2/Z (strip (2*m) N) =
      Real.exp (2*Real.log (Z (strip m N))-Real.log (Z (strip (2*m) N))) := by
    rw [Real.exp_sub,two_mul (Real.log (Z (strip m N))),Real.exp_add,Real.exp_log z1,Real.exp_log z2,pow_two]
  have evt := sample_ratio_eventually (lim m mp) (lim (2*m) (by omega)) z2 ratio room.le
  filter_upwards [evt] with q hq
  have nz : Q.K q ≠ 0 := by
    intro bad
    have x := hq.1
    simp [bad,zero_pow (by omega : 2*m ≠ 0)] at x
  have : Nonempty (Fin (Q.size q)) := by
    by_contra! h
    exact nz (Subsingleton.elim _ _)
  have period : 2*m ≤ N := by dsimp [m]; rw [pow_succ]; nlinarith only [lo]
  apply native_matrix_margin (Q.K q) (Q.psd q) nz (k+1) b N period
  rw [raw_ratio _ (Q.psd q)]
  exact hq.2

/-- The original filter quantifiers remain ordered. Frequently returned good
regulators supply all eventual finite inner controls on the nominated matrix
sequence at that regulator. The dimension and the selected scale may vary. -/
theorem frequent_native_rows {δ : Type*} {f : Filter δ}
    (Z : δ → Box → ℝ) (P M : δ → ℕ) (L : ℕ) (lp : 0 < L)
    (mesh : ∀ᶠ a in f, 0 < M a) (escape : Tendsto P f atTop)
    (good : ∃ᶠ a in f,
      (∀ x, PositiveBox x → 0 < Z a x) ∧ HasTransfers (Z a) ∧
      (∀ i, shortCost (fun y => Real.log (Z a y)) (L*M a) i ≤ 1/45))
    {ε : ℝ} (ep : 0 < ε) :
    ∃ᶠ a in f, ∃ k : ℕ,
      4*(2^k*(L*M a)) ≤ P a*M a ∧ P a*M a < 8*(2^k*(L*M a)) ∧
      Nonempty (AxisQuadrature (Z a) (strip (2^(k+1)*(L*M a)) (P a*M a)) 0) ∧
      (∀ Q : AxisQuadrature (Z a) (strip (2^(k+1)*(L*M a)) (P a*M a)) 0,
        ∀ (ok : ℕ → Prop), (∀ᶠ q in atTop, ok q) →
          ∀ᶠ q in atTop, ok q ∧ RowMargin (Q.K q) (L*M a) (P a*M a) ε) := by
  obtain ⟨c,hc⟩ := eventually_atTop.1 (eventual_tail_room (f:=atTop) tendsto_id ep)
  have outer := (tendsto_atTop.1 escape) (8*(2^c*L))
  apply (good.and_eventually (mesh.and outer)).mono
  rintro a ⟨⟨zp,T,seed⟩,hm,hp⟩
  have hb : 0 < L*M a := Nat.mul_pos lp hm
  have room := Nat.mul_le_mul_right (M a) hp
  rw [show 8*(2^c*L)*M a = 8*(2^c*(L*M a)) by ring] at room
  have ge : 1 ≤ (2:ℕ)^c := Nat.one_le_iff_ne_zero.mpr (by positivity)
  have lower := Nat.mul_le_mul_right (L*M a) ge
  simp only [one_mul] at lower
  obtain ⟨k,lo,hi⟩ := bracket_exists hb (by omega : 4*(L*M a) ≤ P a*M a)
  have ck := bracket_recedes room hi
  have mp : 0 < 2^(k+1)*(L*M a) := by positivity
  have np : 0 < P a*M a := by omega
  have sx : PositiveBox (strip (2^(k+1)*(L*M a)) (P a*M a)) := by
    intro i; simp only [strip]; split <;> assumption
  refine ⟨k,lo,hi,T _ _ sx,?_⟩
  intro Q ok hok
  apply hok.and
  exact (nominated_native_margin _ zp T hb seed k lo hi Q).mono
    (fun _ h => h.mono (hc k ck.le).le)

#print axioms nominated_native_margin
#print axioms frequent_native_rows
end YMA07
end
