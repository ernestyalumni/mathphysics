import Mathlib
import Box
import Gauss
import Quat
import Flat
import NFQuat

/-!
# YM-R110xb, part 2: the axial gauge on the periodic box

* `gt g U`: the gauge transformation of a field; the plaquettes are conjugated (`plaq_gt`).
* `stage i U`: the gauge transformation that makes the links of the direction `i` trivial on the
  lines above the points whose coordinates `j > i` vanish.  Four stages (directions 3, 2, 1, 0)
  give a field with `TreeFrom 0` (`exists_tree`): `U (x, i) = 1` if `x i ≠ -1` and `x j = 0` for
  all `j > i`.
* For such a field with small plaquettes (`Hyp b V δ`): the links that do not wrap are within
  `3 Λ √2 δ` of 1 (`nonwrap`); the links that wrap in the direction `i` are within
  `4 Λ (1 + 6 Λ) √2 δ` of one of them, `Ω i` (`wrap`); the commutators of the `Ω i` are near the
  signs of the corner plaquettes (`corner_comm`).
-/

set_option maxHeartbeats 1000000
set_option autoImplicit false

noncomputable section

namespace YMR110x

variable {L : Fin 4 → ℕ}

/-! ### Gauge transformations -/

/-- The gauge transformation `g` of the field `U`. -/
def gt (g : Box L → SU2) (U : Field L) : Field L :=
  fun y => g y.1 * U y * (g (y.1 + e y.2))⁻¹

theorem gt_apply (g : Box L → SU2) (U : Field L) (x : Box L) (i : Fin 4) :
    gt g U (x, i) = g x * U (x, i) * (g (x + e i))⁻¹ := rfl

theorem gt_gt (g1 g2 : Box L → SU2) (U : Field L) :
    gt g2 (gt g1 U) = gt (fun x => g2 x * g1 x) U := by
  funext y
  simp only [gt]
  group

theorem plaq_gt (g : Box L → SU2) (U : Field L) (x : Box L) (i j : Fin 4) :
    plaq (gt g U) x i j = g x * plaq U x i j * (g x)⁻¹ := by
  unfold plaq
  simp only [gt_apply]
  have hc : x + e j + e i = x + e i + e j := add_right_comm x (e j) (e i)
  rw [hc]
  group

/-- All plaquettes are within `δ` of their signs. -/
def Hyp (b : Bool) (U : Field L) (δ : ℝ) : Prop :=
  ∀ x i j, i < j → 1 - sign b x i j * a0 (plaq U x i j) ≤ δ ^ 2

theorem Hyp.gt {b : Bool} {U : Field L} {δ : ℝ} (h : Hyp b U δ) (g : Box L → SU2) :
    Hyp b (gt g U) δ := by
  intro x i j hij
  rw [plaq_gt, re_conj]
  exact h x i j hij

theorem sign_cases (b : Bool) (x : Box L) (i j : Fin 4) :
    sign b x i j = 1 ∨ sign b x i j = -1 := by
  unfold sign; split_ifs
  · exact Or.inr rfl
  · exact Or.inl rfl

theorem Hyp.pos {b : Bool} {U : Field L} {δ : ℝ} (hδ : 0 ≤ δ) (h : Hyp b U δ) {x : Box L}
    {i j : Fin 4} (hij : i < j) (hs : sign b x i j = 1) : dq (plaq U x i j) 1 ≤ √2 * δ := by
  have h1 := h x i j hij
  rw [hs, one_mul] at h1
  exact dq_le_of_a0 hδ h1

theorem Hyp.neg {b : Bool} {U : Field L} {δ : ℝ} (hδ : 0 ≤ δ) (h : Hyp b U δ) {x : Box L}
    {i j : Fin 4} (hij : i < j) (hs : sign b x i j = -1) : dq (plaq U x i j) mone ≤ √2 * δ := by
  have h1 := h x i j hij
  rw [hs] at h1
  exact dq_mone_le_of_a0 hδ (by linarith)

theorem sign_eq_one {b : Bool} {y : Box L} {p q : Fin 4} (j : Fin 4) (hj : j = p ∨ j = q)
    (hy : y j ≠ -1) : sign b y p q = 1 := by
  unfold sign
  rw [if_neg]
  rintro (⟨rfl, rfl, h2, h3⟩ | ⟨-, rfl, rfl, h0, h1⟩)
  · rcases hj with rfl | rfl
    · exact hy h2
    · exact hy h3
  · rcases hj with rfl | rfl
    · exact hy h0
    · exact hy h1

/-! ### Four links of a plaquette -/

theorem four_term (A Bq C D : SU2) :
    dq C A ≤ dq (A * Bq * C⁻¹ * D⁻¹) 1 + dq D 1 + dq Bq 1 := by
  have s1 : dq C A = dq 1 (A * C⁻¹) := by
    have h := dq_mul_right C A C⁻¹
    rw [mul_inv_cancel] at h
    exact h.symm
  have s2 : A * C⁻¹ = A * 1 * C⁻¹ * 1 := by group
  have s3 : dq (A * Bq * C⁻¹ * D⁻¹) (A * 1 * C⁻¹ * 1) ≤ dq Bq 1 + dq D 1 := by
    have a1 := dq_mul_le (A * Bq * C⁻¹) D⁻¹ (A * 1 * C⁻¹) 1
    have a2 : dq (A * Bq * C⁻¹) (A * 1 * C⁻¹) = dq Bq 1 := by rw [dq_mul_right, dq_mul_left]
    have a3 : dq D⁻¹ 1 = dq D 1 := by
      have h := dq_inv D 1
      rwa [inv_one] at h
    linarith
  have s4 := dq_triangle 1 (A * Bq * C⁻¹ * D⁻¹) (A * C⁻¹)
  have s5 : dq (A * Bq * C⁻¹ * D⁻¹) (A * C⁻¹) = dq (A * Bq * C⁻¹ * D⁻¹) (A * 1 * C⁻¹ * 1) := by
    rw [← s2]
  rw [s1]
  rw [s5, dq_comm 1 (A * Bq * C⁻¹ * D⁻¹)] at s4
  linarith

theorem four_term' (A Bq C D : SU2) :
    dq C A ≤ dq (D * C * Bq⁻¹ * A⁻¹) 1 + dq D 1 + dq Bq 1 := by
  have s1 : dq C A = dq (C * A⁻¹) 1 := by
    have h := dq_mul_right C A A⁻¹
    rw [mul_inv_cancel] at h
    exact h.symm
  have s2 : C * A⁻¹ = 1 * C * 1 * A⁻¹ := by group
  have s3 : dq (1 * C * 1 * A⁻¹) (D * C * Bq⁻¹ * A⁻¹) ≤ dq D 1 + dq Bq 1 := by
    rw [dq_mul_right]
    have a1 := dq_mul_le (1 * C) 1 (D * C) Bq⁻¹
    have a2 : dq (1 * C) (D * C) = dq D 1 := by rw [dq_mul_right, dq_comm]
    have a3 : dq 1 Bq⁻¹ = dq Bq 1 := by
      have h := dq_inv 1 Bq
      rw [inv_one] at h
      rw [h, dq_comm]
    linarith
  have s4 := dq_triangle (C * A⁻¹) (D * C * Bq⁻¹ * A⁻¹) 1
  have s5 : dq (C * A⁻¹) (D * C * Bq⁻¹ * A⁻¹) = dq (1 * C * 1 * A⁻¹) (D * C * Bq⁻¹ * A⁻¹) := by
    rw [← s2]
  rw [s1]
  rw [s5] at s4
  linarith

/-- Two parallel links, one step apart, differ by the plaquette between them and by the two
links of the other direction. -/
theorem link_step (U : Field L) (y : Box L) {i j : Fin 4} (hij : i ≠ j) :
    dq (U (y + e j, i)) (U (y, i))
      ≤ dq (plaq U y (min i j) (max i j)) 1 + dq (U (y, j)) 1 + dq (U (y + e i, j)) 1 := by
  rcases lt_or_gt_of_ne hij with h | h
  · rw [min_eq_left h.le, max_eq_right h.le]
    exact four_term (U (y, i)) (U (y + e i, j)) (U (y + e j, i)) (U (y, j))
  · rw [min_eq_right h.le, max_eq_left h.le]
    exact four_term' (U (y, i)) (U (y + e i, j)) (U (y + e j, i)) (U (y, j))

/-! ### Coordinates in `ZMod` -/

theorem natCast_ne_neg_one {N : ℕ} [NeZero N] {k : ℕ} {a : ZMod N} (h : k < a.val) :
    (k : ZMod N) ≠ -1 := by
  intro hk
  have h1 : ((k + 1 : ℕ) : ZMod N) = 0 := by
    push_cast; rw [hk]; ring
  rw [ZMod.natCast_eq_zero_iff] at h1
  have h2 := Nat.le_of_dvd (Nat.succ_pos k) h1
  have h3 := ZMod.val_lt a
  omega

theorem val_add_one {N : ℕ} [NeZero N] {a : ZMod N} (h : a ≠ -1) : (a + 1).val = a.val + 1 := by
  have h3 := ZMod.val_lt a
  have h4 : a.val + 1 ≠ N := by
    intro h5
    apply h
    have h6 : ((a.val + 1 : ℕ) : ZMod N) = 0 := by rw [h5, ZMod.natCast_self]
    push_cast at h6
    rw [ZMod.natCast_zmod_val] at h6
    exact eq_neg_of_add_eq_zero_left h6
  have h7 : a + 1 = ((a.val + 1 : ℕ) : ZMod N) := by
    push_cast; rw [ZMod.natCast_zmod_val]
  rw [h7, ZMod.val_natCast, Nat.mod_eq_of_lt (by omega)]

theorem update_add_e (y : Box L) (j : Fin 4) (a : ZMod (L j)) :
    Function.update y j a + e j = Function.update y j (a + 1) := by
  funext i
  by_cases h : i = j
  · subst h
    simp [e]
  · simp [e, Function.update_of_ne h, Pi.single_eq_of_ne h]

variable [∀ i, NeZero (L i)]

/-- A function on the box along a line of the direction `j`. -/
theorem line_bound (f : Box L → SU2) (x : Box L) (j : Fin 4) {c : ℝ}
    (hstep : ∀ k : ℕ, k < (x j).val →
      dq (f (Function.update x j ((k + 1 : ℕ) : ZMod (L j))))
        (f (Function.update x j ((k : ℕ) : ZMod (L j)))) ≤ c) :
    dq (f x) (f (Function.update x j 0)) ≤ (x j).val * c := by
  have key : ∀ m : ℕ, m ≤ (x j).val →
      dq (f (Function.update x j ((m : ℕ) : ZMod (L j)))) (f (Function.update x j 0))
        ≤ m * c := by
    intro m
    induction m with
    | zero =>
      intro _
      simp [dq_self]
    | succ m ih =>
      intro hm
      have h1 := hstep m (by omega)
      have h2 := ih (by omega)
      have h3 := dq_triangle (f (Function.update x j ((m + 1 : ℕ) : ZMod (L j))))
        (f (Function.update x j ((m : ℕ) : ZMod (L j)))) (f (Function.update x j 0))
      have e1 : ((m + 1 : ℕ) : ℝ) * c = m * c + c := by push_cast; ring
      rw [e1]
      linarith
  have h := key (x j).val le_rfl
  rwa [ZMod.natCast_zmod_val, Function.update_eq_self] at h

/-! ### The stages of the axial gauge -/

/-- The point with the coordinates above `i` set to 0. -/
def base (i : Fin 4) (x : Box L) : Box L := fun j => if i < j then 0 else x j

/-- The product of the links of the direction `i` on the line through `y`, up to the height `n`. -/
def lineProd (U : Field L) (y : Box L) (i : Fin 4) : ℕ → SU2
  | 0 => 1
  | n + 1 => lineProd U y i n * U (Function.update y i ((n : ℕ) : ZMod (L i)), i)

/-- The gauge transformation of the stage `i`. -/
def Gst (i : Fin 4) (U : Field L) (x : Box L) : SU2 := lineProd U (base i x) i (x i).val

/-- One stage of the axial gauge. -/
def stage (i : Fin 4) (U : Field L) : Field L := gt (Gst i U) U

omit [∀ i, NeZero (L i)] in
theorem base_self (i : Fin 4) (x : Box L) : base i x i = x i := by
  unfold base; rw [if_neg (lt_irrefl i)]

omit [∀ i, NeZero (L i)] in
theorem base_shift_gt {i j : Fin 4} (h : i < j) (x : Box L) : base i (x + e j) = base i x := by
  funext l
  unfold base
  by_cases hl : i < l
  · rw [if_pos hl, if_pos hl]
  · rw [if_neg hl, if_neg hl]
    have hne : l ≠ j := by
      intro h2; subst h2; exact hl h
    exact shift_ne hne x

omit [∀ i, NeZero (L i)] in
theorem base_shift_self (i : Fin 4) (x : Box L) :
    base i (x + e i) = Function.update (base i x) i (x i + 1) := by
  funext l
  by_cases hl : l = i
  · subst hl
    rw [Function.update_self, base_self]
    simp [e]
  · rw [Function.update_of_ne hl]
    unfold base
    by_cases h2 : i < l
    · rw [if_pos h2, if_pos h2]
    · rw [if_neg h2, if_neg h2]
      exact shift_ne hl x

omit [∀ i, NeZero (L i)] in
theorem lineProd_update (U : Field L) (y : Box L) (i : Fin 4) (a : ZMod (L i)) (n : ℕ) :
    lineProd U (Function.update y i a) i n = lineProd U y i n := by
  induction n with
  | zero => rfl
  | succ n ih =>
    show lineProd U (Function.update y i a) i n
        * U (Function.update (Function.update y i a) i ((n : ℕ) : ZMod (L i)), i)
      = lineProd U y i n * U (Function.update y i ((n : ℕ) : ZMod (L i)), i)
    rw [ih, Function.update_idem]

omit [∀ i, NeZero (L i)] in
theorem Gst_shift_gt {i j : Fin 4} (h : i < j) (U : Field L) (x : Box L) :
    Gst i U (x + e j) = Gst i U x := by
  unfold Gst
  rw [base_shift_gt h, shift_ne (ne_of_lt h) x]

theorem Gst_shift_self (i : Fin 4) (U : Field L) (x : Box L) (hx : x i ≠ -1) :
    Gst i U (x + e i) = Gst i U x * U (base i x, i) := by
  unfold Gst
  have h1 : (x + e i : Box L) i = x i + 1 := by simp [e]
  rw [base_shift_self, lineProd_update, h1, val_add_one hx]
  show lineProd U (base i x) i (x i).val
      * U (Function.update (base i x) i (((x i).val : ℕ) : ZMod (L i)), i)
    = lineProd U (base i x) i (x i).val * U (base i x, i)
  have h2 : Function.update (base i x) i (((x i).val : ℕ) : ZMod (L i)) = base i x := by
    rw [ZMod.natCast_zmod_val]
    have h3 := Function.update_eq_self i (base i x)
    rw [base_self] at h3
    exact h3
  rw [h2]

theorem stage_self {i : Fin 4} (U : Field L) (x : Box L) (hx : x i ≠ -1)
    (h0 : ∀ j, i < j → x j = 0) : stage i U (x, i) = 1 := by
  have hb : base i x = x := by
    funext l
    unfold base
    by_cases hl : i < l
    · rw [if_pos hl, h0 l hl]
    · rw [if_neg hl]
  unfold stage
  rw [gt_apply, Gst_shift_self i U x hx, hb]
  group

omit [∀ i, NeZero (L i)] in
theorem stage_gt_dir {i j : Fin 4} (h : i < j) (U : Field L) (x : Box L) :
    stage i U (x, j) = Gst i U x * U (x, j) * (Gst i U x)⁻¹ := by
  unfold stage
  rw [gt_apply, Gst_shift_gt h]

/-- The links of the directions `i ≥ m` are trivial on the tree. -/
def TreeFrom (m : ℕ) (U : Field L) : Prop :=
  ∀ i : Fin 4, m ≤ i.val → ∀ x : Box L, x i ≠ -1 → (∀ j, i < j → x j = 0) → U (x, i) = 1

theorem treeFrom_stage (i : Fin 4) (U : Field L) (h : TreeFrom (i.val + 1) U) :
    TreeFrom i.val (stage i U) := by
  intro k hk x hx h0
  by_cases hki : k = i
  · subst hki
    exact stage_self U x hx h0
  · have hik : i < k := by
      rw [Fin.lt_def]
      have h2 : k.val ≠ i.val := fun h3 => hki (Fin.ext h3)
      omega
    rw [stage_gt_dir hik, h k (by rw [Fin.lt_def] at hik; omega) x hx h0]
    group

theorem tree_step (i : Fin 4) (U : Field L)
    (h : ∃ g : Box L → SU2, TreeFrom (i.val + 1) (gt g U)) :
    ∃ g : Box L → SU2, TreeFrom i.val (gt g U) := by
  obtain ⟨g, hg⟩ := h
  refine ⟨fun x => Gst i (gt g U) x * g x, ?_⟩
  rw [← gt_gt]
  exact treeFrom_stage i (gt g U) hg

/-- Every field is gauge equivalent to one that is trivial on the tree. -/
theorem exists_tree (U : Field L) : ∃ g : Box L → SU2, TreeFrom 0 (gt g U) := by
  have h4 : ∃ g : Box L → SU2, TreeFrom ((3 : Fin 4).val + 1) (gt g U) := by
    refine ⟨fun _ => 1, ?_⟩
    intro i hi
    have h5 := i.isLt
    have h6 : (3 : Fin 4).val = 3 := rfl
    omega
  have h3 := tree_step 3 U h4
  have h2 := tree_step 2 U h3
  have h1 := tree_step 1 U h2
  exact tree_step 0 U h1

/-! ### Fields that are trivial on the tree -/

/-- The links that do not wrap are near 1. -/
theorem nonwrap {Λ : ℕ} (hΛ : ∀ i, L i ≤ Λ) {b : Bool} {V : Field L} {δ : ℝ} (hδ : 0 ≤ δ)
    (hV : Hyp b V δ) (hT : TreeFrom 0 V) (i : Fin 4) (x : Box L) (hx : x i ≠ -1) :
    dq (V (x, i)) 1 ≤ 3 * Λ * (√2 * δ) := by
  have hc0 : 0 ≤ (Λ : ℝ) * (√2 * δ) := by positivity
  have key : ∀ n : ℕ, ∀ x : Box L, x i ≠ -1 → (∀ j : Fin 4, i.val + 1 + n ≤ j.val → x j = 0) →
      dq (V (x, i)) 1 ≤ n * (Λ * (√2 * δ)) := by
    intro n
    induction n with
    | zero =>
      intro x hx h0
      have h1 : V (x, i) = 1 := hT i (Nat.zero_le _) x hx (fun j hj => h0 j (by
        rw [Fin.lt_def] at hj; omega))
      rw [h1, dq_self]; simp
    | succ n ih =>
      intro x hx h0
      have e1 : ((n + 1 : ℕ) : ℝ) * (Λ * (√2 * δ)) = n * (Λ * (√2 * δ)) + Λ * (√2 * δ) := by
        push_cast; ring
      by_cases hm : i.val + 1 + n < 4
      · obtain ⟨j0, hj0⟩ : ∃ j0 : Fin 4, j0.val = i.val + 1 + n := ⟨⟨i.val + 1 + n, hm⟩, rfl⟩
        have hij : i < j0 := by rw [Fin.lt_def]; omega
        have hne : i ≠ j0 := ne_of_lt hij
        have hstep : ∀ k : ℕ, k < (x j0).val →
            dq (V (Function.update x j0 ((k + 1 : ℕ) : ZMod (L j0)), i))
              (V (Function.update x j0 ((k : ℕ) : ZMod (L j0)), i)) ≤ √2 * δ := by
          intro k hk
          have hyj : Function.update x j0 ((k : ℕ) : ZMod (L j0)) j0 ≠ -1 := by
            rw [Function.update_self]; exact natCast_ne_neg_one hk
          have hyl : ∀ l : Fin 4, l ≠ j0 →
              Function.update x j0 ((k : ℕ) : ZMod (L j0)) l = x l :=
            fun l hl => Function.update_of_ne hl _ _
          have hsucc : Function.update x j0 ((k + 1 : ℕ) : ZMod (L j0))
              = Function.update x j0 ((k : ℕ) : ZMod (L j0)) + e j0 := by
            rw [update_add_e]; push_cast; rfl
          rw [hsucc]
          have h1 := link_step V (Function.update x j0 ((k : ℕ) : ZMod (L j0))) hne
          rw [min_eq_left hij.le, max_eq_right hij.le] at h1
          have h2 : V (Function.update x j0 ((k : ℕ) : ZMod (L j0)), j0) = 1 := by
            refine hT j0 (Nat.zero_le _) _ hyj (fun l hl => ?_)
            have hl' : l ≠ j0 := ne_of_gt hl
            rw [hyl l hl']
            exact h0 l (by rw [Fin.lt_def] at hl; omega)
          have h3 : V (Function.update x j0 ((k : ℕ) : ZMod (L j0)) + e i, j0) = 1 := by
            refine hT j0 (Nat.zero_le _) _ ?_ (fun l hl => ?_)
            · rw [shift_ne (ne_of_gt hij)]; exact hyj
            · have hl' : l ≠ j0 := ne_of_gt hl
              have hli : l ≠ i := ne_of_gt (lt_trans hij hl)
              rw [shift_ne hli, hyl l hl']
              exact h0 l (by rw [Fin.lt_def] at hl; omega)
          have h4 := hV.pos hδ hij (sign_eq_one (b := b) j0 (Or.inr rfl) hyj)
          rw [h2, h3, dq_self] at h1
          linarith
        have hline := line_bound (fun z => V (z, i)) x j0 hstep
        have hval : ((x j0).val : ℝ) ≤ Λ := by
          have h5 := ZMod.val_lt (x j0)
          have h6 := hΛ j0
          exact_mod_cast (by omega : (x j0).val ≤ Λ)
        have hx' : Function.update x j0 0 i ≠ -1 := by
          rw [Function.update_of_ne hne]; exact hx
        have h0' : ∀ j : Fin 4, i.val + 1 + n ≤ j.val → Function.update x j0 0 j = 0 := by
          intro j hj
          by_cases hjj : j = j0
          · subst hjj; rw [Function.update_self]
          · rw [Function.update_of_ne hjj]
            exact h0 j (by
              have h7 : j.val ≠ j0.val := fun h8 => hjj (Fin.ext h8)
              omega)
        have hih := ih (Function.update x j0 0) hx' h0'
        have htri := dq_triangle (V (x, i)) (V (Function.update x j0 0, i)) 1
        have hmul : ((x j0).val : ℝ) * (√2 * δ) ≤ Λ * (√2 * δ) :=
          mul_le_mul_of_nonneg_right hval (by positivity)
        rw [e1]
        linarith
      · have hih := ih x hx (fun j hj => absurd j.isLt (by omega))
        rw [e1]
        linarith
  have h3 := key (3 - i.val) x hx (fun j hj => absurd j.isLt (by omega))
  have h4 : ((3 - i.val : ℕ) : ℝ) ≤ 3 := by
    exact_mod_cast (by omega : 3 - i.val ≤ 3)
  have h5 : ((3 - i.val : ℕ) : ℝ) * (Λ * (√2 * δ)) ≤ 3 * (Λ * (√2 * δ)) :=
    mul_le_mul_of_nonneg_right h4 hc0
  linarith

/-- The site with the coordinate `i` equal to -1 and the others 0. -/
def wsite (i : Fin 4) : Box L := Pi.single i (-1)

/-- The links that wrap in the direction `i` are near the one at `wsite i`. -/
theorem wrap {Λ : ℕ} (hΛ : ∀ i, L i ≤ Λ) {b : Bool} {V : Field L} {δ : ℝ} (hδ : 0 ≤ δ)
    (hV : Hyp b V δ) (hT : TreeFrom 0 V) (i : Fin 4) (x : Box L) (hx : x i = -1) :
    dq (V (x, i)) (V (wsite i, i)) ≤ 4 * Λ * ((1 + 6 * Λ) * (√2 * δ)) := by
  have hc0 : 0 ≤ (Λ : ℝ) * ((1 + 6 * Λ) * (√2 * δ)) := by positivity
  have key : ∀ n : ℕ, ∀ x : Box L, x i = -1 → (∀ j : Fin 4, j ≠ i → n ≤ j.val → x j = 0) →
      dq (V (x, i)) (V (wsite i, i)) ≤ n * (Λ * ((1 + 6 * Λ) * (√2 * δ))) := by
    intro n
    induction n with
    | zero =>
      intro x hx h0
      have h1 : x = wsite i := by
        funext l
        unfold wsite
        by_cases hl : l = i
        · subst hl; rw [Pi.single_eq_same, hx]
        · rw [Pi.single_eq_of_ne hl]; exact h0 l hl (Nat.zero_le _)
      rw [h1, dq_self]; simp
    | succ n ih =>
      intro x hx h0
      have e1 : ((n + 1 : ℕ) : ℝ) * (Λ * ((1 + 6 * Λ) * (√2 * δ)))
          = n * (Λ * ((1 + 6 * Λ) * (√2 * δ))) + Λ * ((1 + 6 * Λ) * (√2 * δ)) := by
        push_cast; ring
      by_cases hm : n < 4
      · obtain ⟨j0, hj0⟩ : ∃ j0 : Fin 4, j0.val = n := ⟨⟨n, hm⟩, rfl⟩
        by_cases hji : j0 = i
        · have hih := ih x hx (fun j hj hn => h0 j hj (by
            have h7 : j.val ≠ j0.val := fun h8 => hj (by rw [← hji]; exact Fin.ext h8)
            omega))
          rw [e1]
          linarith
        · have hne : i ≠ j0 := fun h => hji h.symm
          have hstep : ∀ k : ℕ, k < (x j0).val →
              dq (V (Function.update x j0 ((k + 1 : ℕ) : ZMod (L j0)), i))
                (V (Function.update x j0 ((k : ℕ) : ZMod (L j0)), i))
                ≤ (1 + 6 * Λ) * (√2 * δ) := by
            intro k hk
            have hyj : Function.update x j0 ((k : ℕ) : ZMod (L j0)) j0 ≠ -1 := by
              rw [Function.update_self]; exact natCast_ne_neg_one hk
            have hsucc : Function.update x j0 ((k + 1 : ℕ) : ZMod (L j0))
                = Function.update x j0 ((k : ℕ) : ZMod (L j0)) + e j0 := by
              rw [update_add_e]; push_cast; rfl
            rw [hsucc]
            have h1 := link_step V (Function.update x j0 ((k : ℕ) : ZMod (L j0))) hne
            have h2 := nonwrap hΛ hδ hV hT j0 (Function.update x j0 ((k : ℕ) : ZMod (L j0))) hyj
            have h3 := nonwrap hΛ hδ hV hT j0
              (Function.update x j0 ((k : ℕ) : ZMod (L j0)) + e i) (by
                rw [shift_ne hji]; exact hyj)
            have hlt : min i j0 < max i j0 := min_lt_max.mpr hne
            have hmem : j0 = min i j0 ∨ j0 = max i j0 := by
              rcases lt_or_gt_of_ne hne with h | h
              · exact Or.inr (max_eq_right h.le).symm
              · exact Or.inl (min_eq_right h.le).symm
            have h4 := hV.pos hδ hlt (sign_eq_one (b := b) j0 hmem hyj)
            have h5 : (1 + 6 * (Λ : ℝ)) * (√2 * δ)
                = √2 * δ + 3 * Λ * (√2 * δ) + 3 * Λ * (√2 * δ) := by ring
            rw [h5]
            linarith
          have hline := line_bound (fun z => V (z, i)) x j0 hstep
          have hval : ((x j0).val : ℝ) ≤ Λ := by
            have h5 := ZMod.val_lt (x j0)
            have h6 := hΛ j0
            exact_mod_cast (by omega : (x j0).val ≤ Λ)
          have hx' : Function.update x j0 0 i = -1 := by
            rw [Function.update_of_ne hne]; exact hx
          have h0' : ∀ j : Fin 4, j ≠ i → n ≤ j.val → Function.update x j0 0 j = 0 := by
            intro j hj hn
            by_cases hjj : j = j0
            · subst hjj; rw [Function.update_self]
            · rw [Function.update_of_ne hjj]
              exact h0 j hj (by
                have h7 : j.val ≠ j0.val := fun h8 => hjj (Fin.ext h8)
                omega)
          have hih := ih (Function.update x j0 0) hx' h0'
          have htri := dq_triangle (V (x, i)) (V (Function.update x j0 0, i)) (V (wsite i, i))
          have hmul : ((x j0).val : ℝ) * ((1 + 6 * Λ) * (√2 * δ))
              ≤ Λ * ((1 + 6 * Λ) * (√2 * δ)) :=
            mul_le_mul_of_nonneg_right hval (by positivity)
          rw [e1]
          linarith
      · have hih := ih x hx (fun j _ _ => absurd j.isLt (by omega))
        rw [e1]
        linarith
  have h3 := key 4 x hx (fun j _ hj => absurd j.isLt (by omega))
  have e4 : ((4 : ℕ) : ℝ) * (Λ * ((1 + 6 * Λ) * (√2 * δ)))
      = 4 * Λ * ((1 + 6 * Λ) * (√2 * δ)) := by push_cast; ring
  rw [e4] at h3
  exact h3

/-- The corner of the plane `(i, j)`. -/
def corner (i j : Fin 4) : Box L := fun l => if l = i ∨ l = j then -1 else 0

omit [∀ i, NeZero (L i)] in
theorem corner_add_left {i j : Fin 4} (h : i ≠ j) : (corner i j : Box L) + e i = wsite j := by
  funext l
  unfold corner wsite
  by_cases hl : l = i
  · subst hl
    simp [e, Pi.single_eq_of_ne h]
  · by_cases hl2 : l = j
    · subst hl2
      simp [e, Pi.single_eq_of_ne hl]
    · simp [e, hl, hl2]

omit [∀ i, NeZero (L i)] in
theorem corner_add_right {i j : Fin 4} (h : i ≠ j) : (corner i j : Box L) + e j = wsite i := by
  funext l
  unfold corner wsite
  by_cases hl : l = j
  · subst hl
    simp [e, Pi.single_eq_of_ne (Ne.symm h)]
  · by_cases hl2 : l = i
    · subst hl2
      simp [e, Pi.single_eq_of_ne hl]
    · simp [e, hl, hl2]

/-- The commutator of two wrapping links is near the plaquette at the corner. -/
theorem corner_comm {Λ : ℕ} (hΛ : ∀ i, L i ≤ Λ) {b : Bool} {V : Field L} {δ : ℝ} (hδ : 0 ≤ δ)
    (hV : Hyp b V δ) (hT : TreeFrom 0 V) {i j : Fin 4} (hij : i < j) :
    dq (V (wsite i, i) * V (wsite j, j) * (V (wsite i, i))⁻¹ * (V (wsite j, j))⁻¹)
        (plaq V (corner i j) i j)
      ≤ 8 * Λ * ((1 + 6 * Λ) * (√2 * δ)) := by
  have hne : i ≠ j := ne_of_lt hij
  have hp : plaq V (corner i j) i j
      = V (corner i j, i) * V (wsite j, j) * (V (wsite i, i))⁻¹ * (V (corner i j, j))⁻¹ := by
    unfold plaq
    rw [corner_add_left hne, corner_add_right hne]
  have hci : (corner i j : Box L) i = -1 := by unfold corner; simp
  have hcj : (corner i j : Box L) j = -1 := by unfold corner; simp
  have w1 := wrap hΛ hδ hV hT i (corner i j) hci
  have w2 := wrap hΛ hδ hV hT j (corner i j) hcj
  rw [hp]
  have a1 := dq_mul_le (V (wsite i, i) * V (wsite j, j) * (V (wsite i, i))⁻¹) (V (wsite j, j))⁻¹
    (V (corner i j, i) * V (wsite j, j) * (V (wsite i, i))⁻¹) (V (corner i j, j))⁻¹
  rw [dq_mul_right, dq_mul_right, dq_inv, dq_comm (V (wsite i, i)), dq_comm (V (wsite j, j))] at a1
  linarith

end YMR110x

end
