import TwoDirectionAt
import WideTori

/-! # The transverse extension in YM-R118, Proposition 5

Fix the plane sides and vary the two transverse lengths. All costs are
doublings of actual functions. The only numerical size hypotheses used
below are the previously obtained old-grid estimate and the old-grid
untwisted cost C4. The power indices count dyadic doublings. -/

namespace YMA06

abbrev Plane := ℕ → ℕ → ℝ
def width (w j : ℕ) : ℕ := 2 ^ j * w

@[simp] theorem width_zero (w : ℕ) : width w 0 = w := by simp [width]
theorem width_succ (w j : ℕ) : width w (j+1) = 2 * width w j := by
  unfold width; ring
theorem width_pos {w : ℕ} (hw : 0 < w) (i : ℕ) : 0 < width w i :=
  Nat.mul_pos (Nat.two_pow_pos _) hw

/-- Nonnegative untwisted costs, domination, transverse exchange, and the
vortex trace estimates. Symmetry is only required on positive lengths. -/
structure Slice (f g : Plane) : Prop where
  le : ∀ a b, g a b ≤ f a b
  fsymm : ∀ a b, 0 < a → 0 < b → f a b = f b a
  gsymm : ∀ a b, 0 < a → 0 < b → g a b = g b a
  f1 : ∀ a b, 0 ≤ YMR107.p1 f a b
  f2 : ∀ a b, 0 ≤ YMR107.p2 f a b
  g1 : ∀ b, YMR118.Tr (fun a => g a b)
  g2 : ∀ a, YMR118.Tr (g a)

variable {f g : Plane}

def diff (f g : Plane) (a b : ℕ) : ℝ := f a b - g a b

theorem twoDir (h : Slice f g) : YMR107.TwoDir g where
  symm := h.gsymm
  nonneg1 a b _ _ := (h.g1 b).nonneg a
  nonneg2 a b _ _ := (h.g2 a).nonneg b
  doubling1 a b _ _ := (h.g1 b).sharp a
  doubling2 a b _ _ := (h.g2 a).sharp b

/-- Clause (i). Dropping the two copies of the initial deficit uses its sign. -/
theorem initial_cost (h : Slice f g) (w : ℕ) :
    YMR107.kappa g w ≤ YMR107.p1 f w (2*w) + diff f g (2*w) (2*w) := by
  unfold YMR107.kappa YMR107.p1 diff
  linarith [h.le w (2*w)]

/-- Clause (ii). In particular every dyadic rectangular cost stays below Q. -/
theorem rectangle_costs (h : Slice f g) {w : ℕ} (hw : 0 < w) {Q : ℝ}
    (hc : YMR107.kappa g w ≤ Q) (hQ : Q ≤ 1/19) (j : ℕ) :
    0 ≤ YMR107.kappa g (width w j) ∧ YMR107.kappa g (width w j) ≤ Q := by
  constructor
  · exact YMR107.kappa_nonneg (twoDir h) _ (width_pos hw j)
  · induction j with
    | zero => simpa using hc
    | succ j ih =>
      rw [width_succ]
      have c0 := YMR107.kappa_nonneg (twoDir h) _ (width_pos hw j)
      have step := YMR107.recurrence (twoDir h) _ (width_pos hw j) (ih.trans hQ)
      have hh : (12/5:ℝ)*YMR107.kappa g (width w j) ≤ 1 := by linarith
      nlinarith [mul_nonneg c0 (sub_nonneg.mpr hh)]


/-- The geometric envelope stated in clause (ii). -/
theorem rectangle_geometric (h : Slice f g) {w : ℕ} (hw : 0 < w) {Q : ℝ}
    (hc : YMR107.kappa g w ≤ Q) (hQ : Q ≤ 1/19) (j : ℕ) :
    YMR107.kappa g (width w j) ≤ Q*((12/5)*Q)^j := by
  have q0 := (YMR107.kappa_nonneg (twoDir h) w hw).trans hc
  induction j with
  | zero => simpa using hc
  | succ j ih =>
    obtain ⟨c0,cQ⟩ := rectangle_costs h hw hc hQ j
    have step := YMR107.recurrence (twoDir h) _ (width_pos hw j) (cQ.trans hQ)
    rw [width_succ, pow_succ]
    have prod := mul_le_mul_of_nonneg_left cQ c0
    have factor := mul_le_mul_of_nonneg_right ih (show 0 ≤ (12/5:ℝ)*Q by positivity)
    nlinarith


/-- The infinite sum appearing in clause (iii), for the actual transverse
costs. The non-strict estimate includes Q=0. No summability input is assumed. -/
theorem square_tail (h : Slice f g) {w : ℕ} (hw : 0 < w) {Q : ℝ}
    (hc : YMR107.kappa g w ≤ Q) (hQ : Q ≤ 1/19) :
    let err := fun j : ℕ =>
      (2*YMR107.p2 g (width w (j+1)) (width w (j+1)) +
       YMR107.kappa g (width w (j+1))) / (4:ℝ)^(j+1)
    Summable err ∧ ∑' j, err j ≤ 9/10*Q^2 := by
  let err := fun j : ℕ =>
      (2*YMR107.p2 g (width w (j+1)) (width w (j+1)) +
       YMR107.kappa g (width w (j+1))) / (4:ℝ)^(j+1)
  let v : ℝ := (12/95)^2 / 4
  let A : ℝ := 89/100*Q^2
  have q0 := (YMR107.kappa_nonneg (twoDir h) w hw).trans hc
  have err0 (j : ℕ) : 0 ≤ err j := by
    have c := YMR107.kappa_nonneg (twoDir h) _ (width_pos hw (j+1))
    have s : 0 ≤ YMR107.p2 g (width w (j+1)) (width w (j+1)) :=
      (h.g2 _).nonneg _
    dsimp [err]; positivity
  have maj (j : ℕ) : err j ≤ A*v^j := by
    let a := width w j
    obtain ⟨c0,cQ⟩ := rectangle_costs h hw hc hQ j
    have step := YMR107.recurrence (twoDir h) a (width_pos hw j) (cQ.trans hQ)
    have sq := YMR107.square_cost_le (twoDir h) a (width_pos hw j) (by linarith)
    have cg := rectangle_geometric h hw hc hQ j
    have p := pow_le_pow_left₀ (show (0:ℝ) ≤ (12/5)*Q by positivity)
        (show (12/5:ℝ)*Q ≤ 12/95 by linarith) j
    have cmax := cg.trans (mul_le_mul_of_nonneg_left p q0)
    have csq := YMR118.sq_le_sq_of_le c0 cmax
    change (YMR107.kappa g a)^2 ≤ _ at csq
    have numerator : 2*YMR107.p2 g (2*a) (2*a) + YMR107.kappa g (2*a)
        ≤ (2*(29/50)+12/5)*(Q*((12/95:ℝ)^j))^2 := by linarith
    change (_ + _) / (4:ℝ)^(j+1) ≤ _
    rw [width_succ]
    apply (div_le_iff₀ (by positivity)).2
    apply numerator.trans
    have power : v^j * (4:ℝ)^j = ((12/95:ℝ)^j)^2 := by
      rw [← mul_pow]
      have same : v * 4 = (12/95:ℝ)^2 := by norm_num [v]
      rw [same, ← pow_mul, ← pow_mul, Nat.mul_comm]
    apply le_of_eq
    calc
      (2*(29/50)+12/5)*(Q*((12/95:ℝ)^j))^2
          = A * ((12/95:ℝ)^j)^2 * 4 := by dsimp [A]; ring
      _ = _ := by rw [← power, pow_succ (4:ℝ) j]; ring
  have geo := hasSum_geometric_of_lt_one (show (0:ℝ) ≤ v by norm_num [v])
      (show v < 1 by norm_num [v])
  have mult := geo.mul_left A
  have se := Summable.of_nonneg_of_le err0 maj mult.summable
  refine ⟨se, (se.tsum_le_tsum maj mult.summable).trans ?_⟩
  rw [mult.tsum_eq]
  dsimp [A,v]
  norm_num
  nlinarith [sq_nonneg Q]

private theorem square_step (h : Slice f g) (a : ℕ) :
    diff f g (2*a) (2*a) ≤ 4 * diff f g a a +
      2 * YMR107.p2 g a a + YMR107.kappa g a := by
  have ha := h.f1 a (2*a)
  have hb := h.f2 a a
  unfold diff YMR107.kappa YMR107.p1 YMR107.p2 at *
  linarith

/-- The reserve 9 c²/10 accounts for all remaining square errors. Applying
this inequality at each level bounds every finite partial tail, including Q=0. -/
theorem tail_step {c c' s : ℝ} (h0 : 0 ≤ c) (hc : c ≤ 1/19)
    (h0' : 0 ≤ c') (hc' : c' ≤ 12/5*c^2) (hs : s ≤ 29/50*c^2) :
    2*s + c' + 9/10*c'^2 ≤ 4*(9/10*c^2) := by
  have hlin : c' ≤ 12/95*c := by nlinarith [mul_nonneg h0 (sub_nonneg.mpr hc)]
  have sq := YMR118.sq_le_sq_of_le h0' hlin
  nlinarith [sq_nonneg c]

/-- Clause (iii), including the full finite tail. The residual square
reserve makes the geometric-series estimate uniform in the number of steps. -/
theorem squares (h : Slice f g) {w : ℕ} (hw : 0 < w) {Q d : ℝ}
    (hc : YMR107.kappa g w ≤ Q) (hQ : Q ≤ 1/19)
    (hd : diff f g (2*w) (2*w) ≤ d) (j : ℕ) :
    diff f g (width w (j+1)) (width w (j+1)) +
        9/10 * (YMR107.kappa g (width w j))^2
      ≤ 4^j * (d + 9/10*Q^2) := by
  induction j with
  | zero =>
    simp only [width_succ, width_zero, pow_zero, one_mul]
    have h0 := YMR107.kappa_nonneg (twoDir h) w hw
    linarith [YMR118.sq_le_sq_of_le h0 hc]
  | succ j ih =>
    let a := width w j
    have ha : 0 < a := width_pos hw j
    obtain ⟨c0,cQ⟩ := rectangle_costs h hw hc hQ j
    have step := YMR107.recurrence (twoDir h) a ha (cQ.trans hQ)
    have sq := YMR107.square_cost_le (twoDir h) a ha (by linarith)
    have c0' := YMR107.kappa_nonneg (twoDir h) (2*a) (by omega)
    have ht := tail_step c0 (cQ.trans hQ) c0' step sq
    have ds := square_step h (2*a)
    change diff f g (width w (j+1+1)) (width w (j+1+1)) +
      9/10 * (YMR107.kappa g (width w (j+1)))^2 ≤ 4^(j+1)*(d+9/10*Q^2)
    rw [width_succ w (j+1), width_succ w j, pow_succ (4:ℝ) j]
    change diff f g (2*(2*a)) (2*(2*a)) + 9/10*(YMR107.kappa g (2*a))^2 ≤ _
    rw [width_succ w j] at ih
    change diff f g (2*a) (2*a) + 9/10*(YMR107.kappa g a)^2 ≤ _ at ih
    change 2*YMR107.p2 g (2*a) (2*a) + YMR107.kappa g (2*a) +
      9/10*(YMR107.kappa g (2*a))^2 ≤ 4*(9/10*(YMR107.kappa g a)^2) at ht
    linarith only [ds, ih, ht]

private theorem extend_square (h : Slice f g) (a : ℕ) {s : ℝ}
    (hs : YMR107.p2 g a a ≤ s) (hs9 : s ≤ 1/9) (j : ℕ) :
    diff f g a (width a j) + s ≤ 2^j * (diff f g a a + s)
      ∧ YMR107.p2 g a (width a j) ≤ s := by
  induction j with
  | zero => simpa using And.intro (le_refl (diff f g a a+s)) hs
  | succ j ih =>
    let b := width a j
    have c0 : 0 ≤ YMR107.p2 g a b := (h.g2 a).nonneg b
    have c9 : YMR107.p2 g a b ≤ 1/9 := ih.2.trans hs9
    have c' : YMR107.p2 g a (2*b) ≤ 29/50*(YMR107.p2 g a b)^2 :=
      (h.g2 a).sharp b c9
    have hlin : (29/50:ℝ)*YMR107.p2 g a b ≤ 1 := by linarith
    have hown : YMR107.p2 g a (2*b) ≤ s := by
      have hh := ih.2
      change YMR107.p2 g a b ≤ s at hh
      nlinarith [mul_nonneg c0 (sub_nonneg.mpr hlin)]
    have id : diff f g a (2*b) ≤ 2*diff f g a b + YMR107.p2 g a b := by
      have := h.f2 a b
      unfold diff YMR107.p2 at *
      linarith
    obtain ⟨old, cost⟩ := ih
    change diff f g a b + s ≤ _ at old
    change YMR107.p2 g a b ≤ s at cost
    rw [width_succ, pow_succ]
    exact ⟨by change diff f g a (2*b)+s ≤ _; linarith, hown⟩

/-- Clause (iv) for two long sides, including the square and zero cost. -/
theorem long_rectangle (h : Slice f g) {w : ℕ} (hw : 0 < w) {Q d : ℝ}
    (hc : YMR107.kappa g w ≤ Q) (hQ : Q ≤ 1/19)
    (hd : diff f g (2*w) (2*w) ≤ d) (i j : ℕ) :
    let a := width w (i+1)
    diff f g a (width a j) ≤ 2^j * 4^i * (d + 3/2*Q^2) := by
  let b := width w i
  let a := width w (i+1)
  have ha : a = 2*b := width_succ w i
  obtain ⟨c0,cQ⟩ := rectangle_costs h hw hc hQ i
  have c0b : 0 ≤ YMR107.kappa g b := c0
  have cQb : YMR107.kappa g b ≤ Q := cQ
  have cs := YMR107.square_cost_le (twoDir h) b (width_pos hw i) (by linarith)
  have sqQ := YMR118.sq_le_sq_of_le c0b cQb
  have s : YMR107.p2 g a a ≤ (29/50)*Q^2 := by rw [ha]; linarith
  have Q0 := c0b.trans cQb
  have s9 : (29/50:ℝ)*Q^2 ≤ 1/9 := by
    have := YMR118.sq_le_sq_of_le Q0 hQ
    norm_num at this ⊢
    linarith
  have rect := (extend_square h a s s9 j).1
  have core := squares h hw hc hQ hd i
  change diff f g a a + 9/10 * (YMR107.kappa g b)^2 ≤ _ at core
  have four : (1:ℝ) ≤ 4^i := one_le_pow₀ (by norm_num : (1:ℝ) ≤ 4)
  have debt : 29/50*Q^2 ≤ (4:ℝ)^i*(3/2-9/10)*Q^2 := by
    nlinarith [mul_nonneg (sub_nonneg.mpr four) (sq_nonneg Q), sq_nonneg Q]
  have inside : diff f g a a + 29/50*Q^2 ≤ 4^i*(d+3/2*Q^2) := by
    nlinarith [sq_nonneg (YMR107.kappa g b)]
  calc
    diff f g a (width a j) ≤ diff f g a (width a j)+29/50*Q^2 := by linarith [sq_nonneg Q]
    _ ≤ 2^j*(diff f g a a+29/50*Q^2) := rect
    _ ≤ 2^j*(4^i*(d+3/2*Q^2)) := mul_le_mul_of_nonneg_left inside (by positivity)
    _ = _ := by ring


theorem width_comp (t i j : ℕ) : width (width t i) j = width t (i+j) := by
  simp only [width, pow_add]; ring

/-- In a dyadic parametrization the physical number of blocks in one
direction is exactly a power with truncated natural subtraction. -/
theorem block_count {t : ℕ} (ht : 0 < t) (B i : ℕ) :
    max 1 ((width t i : ℝ) / (2*(width t B : ℝ))) = (2:ℝ)^(i-(B+1)) := by
  have pos : 0 < (width t B : ℝ) := by exact_mod_cast width_pos ht B
  by_cases h : i ≤ B+1
  · have comp : width t i ≤ width t (B+1) :=
      Nat.mul_le_mul_right _ (Nat.pow_le_pow_right (by decide : 0 < 2) h)
    rw [width_succ] at comp
    have bound : (width t i : ℝ) / (2*(width t B : ℝ)) ≤ 1 := by
      apply (div_le_iff₀ (by positivity)).2
      simpa using (show (width t i : ℝ) ≤ 2*(width t B : ℝ) by exact_mod_cast comp)
    rw [max_eq_left bound, Nat.sub_eq_zero_of_le h, pow_zero]
  · let m := i-(B+1)
    have he : B+1+m=i := by dsimp [m]; omega
    have len : width t i = 2^m*(2*width t B) := by
      calc
        width t i = width (width t (B+1)) m := by rw [width_comp, he]
        _ = _ := by rw [width_succ]; rfl
    have coef : (width t i : ℝ)/(2*(width t B : ℝ)) = (2:ℝ)^m := by
      apply (div_eq_iff (by positivity)).2
      exact_mod_cast len
    rw [coef, max_eq_right (one_le_pow₀ (by norm_num : (1:ℝ) ≤ 2))]

private theorem constants {r : ℝ} (hr0 : 0 ≤ r) (hr : r ≤ 1/300) :
    let d := 201/100*r
    let Q := r^2+d
    Q ≤ 1/19 ∧ d+3/2*Q^2 ≤ 51/25*r := by
  dsimp
  have small : r^2 ≤ (1/300)*r := by nlinarith [mul_nonneg hr0 (sub_nonneg.mpr hr)]
  have q0 : 0 ≤ r^2+201/100*r := by positivity
  have q : r^2+201/100*r ≤ 202/100*r := by linarith
  have qs := YMR118.sq_le_sq_of_le q0 q
  constructor
  · linarith
  · nlinarith

/-- The fixed-plane form. The finite grid gives a bound on the deficit
and C4 bounds one transverse cost at each small side. Large boxes are
consequences, never hypotheses. -/
theorem from_grid (h : Slice f g) {t B : ℕ} (ht : 0 < t) (hB : 1 ≤ B)
    {r : ℝ} (hr0 : 0 ≤ r) (hr : r ≤ 1/300)
    (grid : ∀ i j, 1 ≤ i → i ≤ B+1 → 1 ≤ j → j ≤ B+1 →
      diff f g (width t i) (width t j) ≤ 201/100*r)
    (cost : ∀ i, 1 ≤ i → i ≤ B+1 →
      YMR107.p2 f (width t i) (width t B) ≤ r^2)
    (i j : ℕ) (hi : 1 ≤ i) (hj : 1 ≤ j) :
    diff f g (width t i) (width t j) ≤
      max 1 ((width t i:ℝ)/(2*(width t B:ℝ))) *
      max 1 ((width t j:ℝ)/(2*(width t B:ℝ))) * (51/25*r) := by
  let w := width t B
  let d : ℝ := 201/100*r
  let Q := r^2+d
  have hw : 0 < w := width_pos ht B
  obtain ⟨hQ9,budget⟩ := constants hr0 hr
  change Q ≤ 1/19 at hQ9
  change d+3/2*Q^2 ≤ 51/25*r at budget
  have len : width t (B+1) = 2*w := width_succ t B
  have base := grid (B+1) (B+1) (by omega) (by omega) (by omega) (by omega)
  rw [len] at base
  have cu := cost (B+1) (by omega) (by omega)
  rw [len] at cu
  have exchange : YMR107.p1 f w (2*w) = YMR107.p2 f (2*w) w := by
    unfold YMR107.p1 YMR107.p2
    rw [h.fsymm w (2*w) hw (by omega)]
  have cQ : YMR107.kappa g w ≤ Q := by
    have start := initial_cost h w
    rw [exchange] at start
    change YMR107.p2 f (2*w) w ≤ r^2 at cu
    change diff f g (2*w) (2*w) ≤ d at base
    dsimp [Q]; linarith
  have ordered : ∀ a b : ℕ, 1 ≤ a → a ≤ b →
      diff f g (width t a) (width t b) ≤
      (2:ℝ)^(a-(B+1))*2^(b-(B+1))*(51/25*r) := by
    intro a b ha hab
    by_cases hb : b ≤ B+1
    · have aa : a ≤ B+1 := by omega
      rw [Nat.sub_eq_zero_of_le aa, Nat.sub_eq_zero_of_le hb]
      simpa using (grid a b ha aa (by omega) hb).trans (by linarith : 201/100*r ≤ 51/25*r)
    · let m := b-(B+1)
      have mb : B+(m+1)=b := by dsimp [m]; omega
      have big : width w (m+1) = width t b := by
        change width (width t B) (m+1) = _; rw [width_comp, mb]
      by_cases old : a ≤ B+1
      · let u := width t a
        have d2 := grid a (B+1) ha old (by omega) (by omega)
        rw [len] at d2
        change diff f g u (2*w) ≤ d at d2
        have c2 : YMR107.p2 f u w ≤ r^2 := cost a ha old
        have inp : YMR118.cost (f u) w + (f u (2*w)-g u (2*w)) ≤ Q := by
          change YMR107.p2 f u w + diff f g u (2*w) ≤ r^2+d
          linarith
        have grow := YMR118.transverse_growth (h.g2 u) (fun l => h.f2 u l)
          (fun l => h.le u l) w inp (by linarith) m
        change diff f g u (width w (m+1)) ≤ (2:ℝ)^m*(diff f g u (2*w)+3/10*Q^2) at grow
        rw [big] at grow
        rw [Nat.sub_eq_zero_of_le old, pow_zero, one_mul]
        exact grow.trans (mul_le_mul_of_nonneg_left (by nlinarith [sq_nonneg Q]) (by positivity))
      · let v := a-(B+1)
        let z := b-a
        have ea : B+(v+1)=a := by dsimp [v]; omega
        have eb : a+z=b := by dsimp [z]; omega
        have em : v+z=m := by dsimp [v,z,m]; omega
        have la : width w (v+1) = width t a := by
          change width (width t B) (v+1) = _; rw [width_comp, ea]
        have rect := long_rectangle h hw cQ hQ9 base v z
        dsimp only at rect
        rw [la, width_comp, eb] at rect
        have four : (4:ℝ)^v = (2:ℝ)^v*2^v := by
          rw [← mul_pow]; norm_num
        have coeff : (2:ℝ)^z*4^v = 2^v*2^m := by rw [four, ← em, pow_add]; ring
        rw [coeff] at rect
        exact rect.trans (mul_le_mul_of_nonneg_left budget (by positivity))
  rw [block_count ht, block_count ht]
  by_cases ij : i ≤ j
  · exact ordered i j hi ij
  · have a := ordered j i hj (by omega)
    have symm : diff f g (width t i) (width t j) = diff f g (width t j) (width t i) := by
      unfold diff
      rw [h.fsymm _ _ (width_pos ht i) (width_pos ht j),
        h.gsymm _ _ (width_pos ht i) (width_pos ht j)]
    rw [symm, mul_comm ((2:ℝ)^(i-(B+1))) ((2:ℝ)^(j-(B+1)))]
    exact a



/-- The source paper's transverse exchange of F and Fv supplies the two
symmetries missing from the abstract grid hypotheses. -/
theorem planeSlice {F Fv rho : ℕ → ℕ → ℕ → ℕ → ℝ} (h : YMR118.Hyp F Fv rho)
    (n : ℕ)
    (sym : ∀ a b, 0 < a → 0 < b → F n (2*n) a b = F n (2*n) b a)
    (symv : ∀ a b, 0 < a → 0 < b → Fv n (2*n) a b = Fv n (2*n) b a) :
    Slice (F n (2*n)) (Fv n (2*n)) where
  le := h.le n (2*n)
  fsymm := sym
  gsymm := symv
  f1 := h.f3 n (2*n)
  f2 := h.f4 n (2*n)
  g1 := h.v3 n (2*n)
  g2 := h.v4 n (2*n)

/-- C1--C3 are exactly the premises of the existing 'all_widths' theorem.
C4 supplies the additional initial transverse costs at the current plane.
The natural width exponents start at one in both directions. -/
theorem proposition_five_of_costs {F Fv rho : ℕ → ℕ → ℕ → ℕ → ℝ}
    (h : YMR118.Hyp F Fv rho) (n : ℕ → ℕ) (t : ℕ) (ht : 0 < t)
    (hn : ∀ k, n (k+1) = 2*n k)
    (sym : ∀ k a b, 0 < a → 0 < b → F (n k) (2*n k) a b = F (n k) (2*n k) b a)
    (symv : ∀ k a b, 0 < a → 0 < b → Fv (n k) (2*n k) a b = Fv (n k) (2*n k) b a)
    (c1 : ∀ k i j, 1 ≤ i → i ≤ 2*k+6 → 1 ≤ j → j ≤ 2*k+6 →
      YMR118.p1 F (n k) (2*n k) (width t i) (width t j) ≤ 1/200)
    (c2 : ∀ k j, 1 ≤ j → j ≤ 2*k+6 →
      YMR118.p3 F (n (k+1)) (2*n (k+1)) (width t (2*k+5)) (width t j) ≤ YMR118.R k ^ 2)
    (c3 : ∀ k i, 1 ≤ i → i ≤ 2*k+8 →
      YMR118.p4 F (n (k+1)) (2*n (k+1)) (width t i) (width t (2*k+5)) ≤ YMR118.R k ^ 2)
    (c4 : ∀ k i, 1 ≤ i → i ≤ 2*k+6 →
      YMR118.p4 F (n k) (2*n k) (width t i) (width t (2*k+5)) ≤ YMR118.R k ^ 2)
    (k i j : ℕ) (hi : 1 ≤ i) (hj : 1 ≤ j) :
    F (n k) (2*n k) (width t i) (width t j) - Fv (n k) (2*n k) (width t i) (width t j) ≤
      max 1 ((width t i : ℝ)/(2*(width t (2*k+5) : ℝ))) *
      max 1 ((width t j : ℝ)/(2*(width t (2*k+5) : ℝ))) * (51/25*YMR118.R k) := by
  apply from_grid (planeSlice h (n k) (sym k) (symv k)) ht (by omega)
    (YMR118.R_pos k).le (YMR118.R_le k) _ _ i j hi hj
  · intro a b ha ua hb ub
    have small := YMR118.all_widths h n t hn c1 c2 c3 k a b ha (by omega) hb (by omega)
    have gate : rho (n k) (2*n k) (width t a) (width t b) ≤ 1/100 :=
      small.trans ((YMR118.R_le k).trans (by norm_num))
    have d := h.le_rho _ _ _ _ gate
    exact d.trans (mul_le_mul_of_nonneg_left small (by norm_num))
  · intro a ha ua
    exact c4 k a ha (by omega)

/-- The zero upper-cost endpoint forces both initial and propagated errors
to be zero; a strict bound by 0 would already fail for f=g=0. -/
example : ¬ ((0:ℝ) < (9/10)*0^2) := by norm_num
example {c s : ℝ} (hc : 0 ≤ c) (hc' : c ≤ 0) (hs : s ≤ 0) :
    2*s+c+(9/10)*c^2 ≤ 0 := by
  have := tail_step (c:=0) (c':=c) (s:=s) (by norm_num) (by norm_num)
    hc (by nlinarith) (by nlinarith)
  simpa using this


/-- Without the sign at the starting box, the initial bound on the
twisted cost already fails as an algebraic assertion. -/
example (w : ℕ) : ¬ YMR107.kappa (fun _ _ => (1:ℝ)) w ≤
    YMR107.p1 (fun _ _ => (0:ℝ)) w (2*w) +
    diff (fun _ _ => (0:ℝ)) (fun _ _ => (1:ℝ)) (2*w) (2*w) := by
  norm_num [YMR107.kappa, YMR107.p1, diff]

end YMA06
#print axioms YMA06.square_tail
#print axioms YMA06.long_rectangle
#print axioms YMA06.from_grid

#print axioms YMA06.proposition_five_of_costs
