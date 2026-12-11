import SeedAllWidths
import PropFive

/-! # The untwisted size conditions in Proposition 5
Instantiate the abstract seed theorem on the physical widths. This file
proves all four cost bounds used by the dyadic extension. -/

namespace YMA06

private abbrev Free := ℕ → ℕ → ℕ → ℕ → ℝ
variable {F : Free}

private theorem lin_two (k : ℕ) : k+1 ≤ 2^k := by
  induction k with
  | zero => norm_num
  | succ k ih => rw [pow_succ]; omega

private theorem two_mono {i j : ℕ} (h : i ≤ j) : (2:ℝ)^i ≤ 2^j :=
  by exact_mod_cast Nat.pow_le_pow_right (by decide : 0 < 2) h

private theorem half_mono {i j : ℕ} (h : i ≤ j) : (1/2:ℝ)^j ≤ (1/2)^i := by
  obtain ⟨v,rfl⟩ := Nat.exists_eq_add_of_le h
  rw [pow_add]
  have v1 : (1/2:ℝ)^v ≤ 1 := pow_le_one₀ (by norm_num) (by norm_num)
  simpa using mul_le_mul_of_nonneg_left v1 (show 0 ≤ (1/2:ℝ)^i by positivity)

private theorem cancel_two (i : ℕ) : (2:ℝ)^i*(1/2)^i = 1 := by
  rw [← mul_pow]; norm_num

private theorem wfac_le {K i D : ℕ} (hi : i-K ≤ D) :
    YMR112W.wfac K i ≤ (2:ℝ)^D := by
  unfold YMR112W.wfac
  split
  · exact one_le_pow₀ (by norm_num : (1:ℝ) ≤ 2)
  · linarith [two_mono hi]

private theorem cost_bound (h : YMR112W.Hyp F) (t : ℕ)
    (seed : YMR112W.p1 F t (2*t) (2*t) (2*t) ≤ 1/80) (K i j : ℕ)
    (hi : 1 ≤ i) (hj : 1 ≤ j) :
    YMR112W.p1 F (width t K) (2*width t K) (width t i) (width t j) ≤
      YMR112W.wfac K i * YMR112W.wfac K j * ((1/2:ℝ)^(2^K)/40) := by
  have old := YMR112W.seed_all_widths h t i j hi hj (le_refl (1/80:ℝ)) seed K
  norm_num at old
  exact old

/-- C1 includes the borderline first grid, where the exact width factor
seven is needed. At higher grids a dyadic upper bound suffices. -/
theorem c1_from_seed (h : YMR112W.Hyp F) (t : ℕ)
    (seed : YMR112W.p1 F t (2*t) (2*t) (2*t) ≤ 1/80)
    (k i j : ℕ) (hi : 1 ≤ i) (ui : i ≤ 2*k+6) (hj : 1 ≤ j) (uj : j ≤ 2*k+6) :
    YMR118.p1 F (width t (k+3)) (2*width t (k+3)) (width t i) (width t j) ≤ 1/200 := by
  apply (cost_bound h t seed (k+3) i j hi hj).trans
  cases k with
  | zero =>
    have seven : ∀ a : ℕ, a ≤ 6 → YMR112W.wfac 3 a ≤ 7 := by
      intro a ua; unfold YMR112W.wfac; split
      · norm_num
      · have v := two_mono (show a-3 ≤ 3 by omega)
        norm_num at v; linarith
    have bound := mul_le_mul (seven i (by omega)) (seven j (by omega))
        (YMR112W.wfac_nonneg 3 j) (by norm_num)
    change YMR112W.wfac 3 i * YMR112W.wfac 3 j * _ ≤ _
    norm_num at bound ⊢
    linarith
  | succ k =>
    let K := k+1+3
    change YMR112W.wfac K i * YMR112W.wfac K j * ((1/2:ℝ)^(2^K)/40) ≤ _
    have wi := wfac_le (K:=K) (i:=i) (D:=K) (by dsimp [K]; omega)
    have wj := wfac_le (K:=K) (i:=j) (D:=K) (by dsimp [K]; omega)
    have wij := mul_le_mul wi wj (YMR112W.wfac_nonneg K j) (by positivity)
    have ek : K+K+3 ≤ 2^K := by
      dsimp [K]; rw [pow_add, pow_succ]; norm_num
      have := lin_two k
      omega
    have half := half_mono ek
    have wide := mul_le_mul wij (div_le_div_of_nonneg_right half (by norm_num : 0 ≤ (40:ℝ)))
      (by positivity) (by positivity)
    apply wide.trans
    calc
      (2:ℝ)^K*2^K*((1/2)^(K+K+3)/40)
          = (2^K*(1/2)^K)^2*((1/2)^3/40) := by rw [pow_add,pow_add]; ring
      _ ≤ _ := by rw [cancel_two]; norm_num

private theorem sharpen (h : YMR112W.Hyp F) (a b c d m : ℕ) {u : ℝ}
    (hu : 0 ≤ u) (hu9 : u ≤ 1/9) (hc : YMR112W.p1 F a b c d ≤ u) :
    YMR112W.p1 F (width a m) b c d ≤ u^(2^m) := by
  induction m with
  | zero => simpa using hc
  | succ m ih =>
    have hpow : u^(2^m) ≤ u := by
      exact pow_le_of_le_one hu (by linarith) (Nat.two_pow_pos m).ne'
    have sharp := h.sharp (width a m) b c d (ih.trans (hpow.trans hu9))
    have sq := YMR118.sq_le_sq_of_le (h.nonneg _ _ _ _) ih
    rw [width_succ, pow_succ, pow_mul]
    nlinarith [sq_nonneg (YMR112W.p1 F (width a m) b c d)]

/-- For one transverse starting step the exponent is H+2, with H at
least one and the other width index at most twice H+2. -/
private theorem one_factor {H i : ℕ} (hi : i ≤ 2*(H+2)) :
    YMR112W.wfac (H+2) i * ((1/2:ℝ)^(2^(H+2))/40) ≤ (1/2)^(3*2^H) := by
  have wb := wfac_le (K:=H+2) (i:=i) (D:=H+2) (by omega)
  have em : H+2 ≤ 2^H+1 := by have := lin_two H; omega
  have large := two_mono em
  rw [pow_succ] at large
  have w := wb.trans large
  have splitexp : (2:ℕ)^(H+2) = 2^H + 3*2^H := by rw [pow_add]; ring
  calc
    YMR112W.wfac (H+2) i * ((1/2:ℝ)^(2^(H+2))/40)
        ≤ ((2:ℝ)^(2^H)*2) * ((1/2:ℝ)^(2^(H+2))/40) :=
          mul_le_mul_of_nonneg_right w (by positivity)
    _ = ((2:ℝ)^(2^H)*(1/2)^(2^H)) * (1/2)^(3*2^H) / 20 := by
      rw [splitexp, pow_add]; ring
    _ ≤ _ := by rw [cancel_two]; nlinarith [show 0 ≤ (1/2:ℝ)^(3*2^H) by positivity]

private theorem shrink_to_R (k : ℕ) :
    (1/2:ℝ)^(24*4^k) ≤ YMR118.R k^2 := by
  have h := pow_le_pow_left₀ (show 0 ≤ (1/2:ℝ)^24 by positivity)
    (show (1/2:ℝ)^24 ≤ 1/9*(1/100)^2 by norm_num) (4^k)
  have nine : (1/9:ℝ)^(4^k) ≤ 1/9 :=
    pow_le_of_le_one (by norm_num) (by norm_num) (by positivity)
  have e : ((1/100:ℝ)^2)^(4^k) = ((1/100:ℝ)^(4^k))^2 := by
    rw [← pow_mul, ← pow_mul, Nat.mul_comm]
  rw [pow_mul]
  apply h.trans
  rw [mul_pow, e, YMR118.R]
  calc
    (1/9:ℝ)^(4^k)*((1/100)^(4^k))^2 ≤ (1/9)*((1/100)^(4^k))^2 :=
      mul_le_mul_of_nonneg_right nine (sq_nonneg _)
    _ = _ := by ring

private theorem widened_cost {b c d : ℕ} (h : YMR112W.Hyp F) (t H m k : ℕ)
    (hH : 1 ≤ H) (hm : H+m=2*k+3)
    (first : YMR112W.p1 F (width t (H+2)) b c d ≤ (1/2:ℝ)^(3*2^H)) :
    YMR112W.p1 F (width t (2*k+5)) b c d ≤ YMR118.R k^2 := by
  have positiv : 4 ≤ 3*2^H := by have := lin_two H; omega
  have gate := (half_mono positiv).trans (by norm_num : (1/2:ℝ)^4 ≤ 1/9)
  have result := sharpen h (width t (H+2)) b c d m (by positivity) gate first
  have eq : H+2+m=2*k+5 := by omega
  rw [width_comp, eq, ← pow_mul] at result
  have p : 3*2^H*2^m=24*4^k := by
    calc
      3*2^H*2^m = 3*(2:ℕ)^(H+m) := by rw [pow_add]; ring
      _ = 3*2^(k*2+3) := by rw [hm]; congr 2; omega
      _ = 24*4^k := by rw [pow_add, Nat.mul_comm k 2, pow_mul]; ring
  rw [p] at result
  exact result.trans (shrink_to_R k)

private theorem initial34 (h : YMR112W.Hyp F) (t : ℕ)
    (seed : YMR112W.p1 F t (2*t) (2*t) (2*t) ≤ 1/80)
    (H i : ℕ) (hi : 1 ≤ i) (ui : i ≤ 2*(H+2)) :
    let n := width t (H+2)
    YMR112W.p1 F n (2*n) n (width t i) ≤ (1/2:ℝ)^(3*2^H) ∧
      YMR112W.p1 F n (2*n) (width t i) n ≤ (1/2:ℝ)^(3*2^H) := by
  dsimp only
  have left := cost_bound h t seed (H+2) (H+2) i (by omega) hi
  have right := cost_bound h t seed (H+2) i (H+2) hi (by omega)
  have self : YMR112W.wfac (H+2) (H+2) = 1 := by simp [YMR112W.wfac]
  rw [self,one_mul] at left
  rw [self,mul_one] at right
  exact ⟨left.trans (one_factor ui), right.trans (one_factor ui)⟩

/-- C2 and C3 concern the successor plane. The fourth-side estimate
includes all old and new values of the third side. -/
theorem c23_from_seed (h : YMR112W.Hyp F) (t : ℕ)
    (seed : YMR112W.p1 F t (2*t) (2*t) (2*t) ≤ 1/80)
    (k i : ℕ) (hi : 1 ≤ i) (ui : i ≤ 2*k+8) :
    let n := width t (k+4)
    let w := width t (2*k+5)
    YMR118.p3 F n (2*n) w (width t i) ≤ YMR118.R k^2 ∧
    YMR118.p4 F n (2*n) (width t i) w ≤ YMR118.R k^2 := by
  obtain ⟨left,right⟩ := initial34 h t seed (k+2) i hi (by omega)
  change YMR112W.p3 F _ _ _ _ ≤ _ ∧ YMR112W.p4 F _ _ _ _ ≤ _
  rw [YMR112W.p3_eq h, YMR112W.p4_eq h]
  exact ⟨widened_cost h t (k+2) (k+1) k (by omega) (by omega) left,
    widened_cost h t (k+2) (k+1) k (by omega) (by omega) right⟩

/-- C4 is needed at the present plane, with both remaining widths in the old grid. -/
theorem c4_from_seed (h : YMR112W.Hyp F) (t : ℕ)
    (seed : YMR112W.p1 F t (2*t) (2*t) (2*t) ≤ 1/80)
    (k i : ℕ) (hi : 1 ≤ i) (ui : i ≤ 2*k+6) :
    let n := width t (k+3)
    YMR118.p4 F n (2*n) (width t i) (width t (2*k+5)) ≤ YMR118.R k^2 := by
  have right := (initial34 h t seed (k+1) i hi (by omega)).2
  change YMR112W.p4 F _ _ _ _ ≤ _
  rw [YMR112W.p4_eq h]
  exact widened_cost h t (k+1) (k+2) k (by omega) (by omega) right

/-- Proposition 5 as an implication from one seed inequality. The
untwisted axioms imply C1--C4; the remaining abstract vortex hypotheses
and its transverse symmetry are displayed explicitly. -/
theorem proposition_five {Fv rho : Free} (h0 : YMR112W.Hyp F)
    (h : YMR118.Hyp F Fv rho) (t : ℕ) (ht : 0 < t)
    (seed : YMR112W.p1 F t (2*t) (2*t) (2*t) ≤ 1/80)
    (vsymm : ∀ n a b, 0 < a → 0 < b → Fv n (2*n) a b = Fv n (2*n) b a)
    (k i j : ℕ) (hi : 1 ≤ i) (hj : 1 ≤ j) :
    let n := width t (k+3)
    let w := width t (2*k+5)
    F n (2*n) (width t i) (width t j) - Fv n (2*n) (width t i) (width t j) ≤
      max 1 ((width t i : ℝ)/(2*(w : ℝ))) *
      max 1 ((width t j : ℝ)/(2*(w : ℝ))) * (51/25*YMR118.R k) := by
  apply proposition_five_of_costs h (fun k => width t (k+3)) t ht
  · intro m; exact width_succ t (m+3)
  · intro m a b _ _
    let n := width t (m+3)
    calc
      F n (2*n) a b = F a (2*n) n b := h0.symm13 ..
      _ = F b (2*n) n a := h0.symm14 ..
      _ = F n (2*n) b a := h0.symm13 ..
  · exact fun m => vsymm _
  · exact c1_from_seed h0 t seed
  · intro m v hv uv
    exact (c23_from_seed h0 t seed m v hv (by omega)).1
  · intro m v hv uv
    exact (c23_from_seed h0 t seed m v hv uv).2
  · exact c4_from_seed h0 t seed
  · exact hi
  · exact hj

end YMA06

#print axioms YMA06.c1_from_seed
#print axioms YMA06.c23_from_seed
#print axioms YMA06.c4_from_seed
#print axioms YMA06.proposition_five
