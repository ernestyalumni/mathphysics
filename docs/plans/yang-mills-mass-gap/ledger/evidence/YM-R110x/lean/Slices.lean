import Box
import Kernels
import Mathlib.MeasureTheory.Measure.Haar.Unique
import Mathlib.MeasureTheory.Integral.Pi
/-!
# YM-R110x: the transfer matrix of the box in the direction 1

A box with the sides `(n, M 0, M 1, M 2)` is cut into `n` slices.  A field is a pair (`V t`: links inside the slice `t`,
`g t`: links from the slice `t` to the slice `t+1`).

* `action_split`: the action is a sum over the slices.  The stack of the plane (1,2) in class b becomes the center symmetry
  `flip` of direction 2 in one step.
* `ker β V W`: the kernel of the transfer matrix after integration over the links between the slices.
* `ker_good`: for `β ≥ 0` it is measurable, bounded by 1, symmetric and of positive type; `ker_flip`: it commutes with `flip`.
* `Z_slices`: the partition function as an integral over closed chains of kernels.
-/
set_option autoImplicit false
set_option maxHeartbeats 200000
noncomputable section
namespace YMR110x
open MeasureTheory Filter Topology Set
open scoped BigOperators

/-! ### The group -/

theorem a0_mul_inv (u v : SU2) : a0 (u * v⁻¹) =
    ∑ j, ∑ k, ((u.1 j k).re * (v.1 j k).re + (u.1 j k).im * (v.1 j k).im) / 2 := by
  have h : (u * v⁻¹).1 = u.1 * star v.1 := rfl
  unfold a0
  rw [h, Matrix.trace_fin_two]
  simp only [Matrix.mul_apply, Matrix.star_eq_conjTranspose, Matrix.conjTranspose_apply, Fin.sum_univ_two, Complex.star_def,
    Complex.add_re, Complex.mul_re, Complex.conj_re, Complex.conj_im]
  ring

theorem a0_symm (u v : SU2) : a0 (u * v⁻¹) = a0 (v * u⁻¹) := by
  rw [a0_mul_inv, a0_mul_inv]
  exact Finset.sum_congr rfl fun j _ => Finset.sum_congr rfl fun k _ => by ring

theorem a0_conj (u v : SU2) : a0 (u * v * u⁻¹) = a0 v := by
  unfold a0
  have h : (u * v * u⁻¹).1 = u.1 * v.1 * star u.1 := rfl
  have h2 : star u.1 * u.1 = 1 := Matrix.mem_unitaryGroup_iff'.1 (Matrix.mem_specialUnitaryGroup_iff.1 u.2).1
  rw [h, Matrix.trace_mul_comm, ← mul_assoc, h2, one_mul]

/-- The matrix -1. -/
def neg : SU2 := ⟨-1, by
  rw [Matrix.mem_specialUnitaryGroup_iff, Matrix.mem_unitaryGroup_iff]
  constructor
  · simp
  · rw [Matrix.det_neg]; simp⟩

theorem neg_val : neg.1 = -1 := rfl
theorem neg_comm (u : SU2) : neg * u = u * neg := Subtype.ext (by
  change neg.1 * u.1 = u.1 * neg.1
  rw [neg_val]; simp)
theorem neg_sq : neg * neg = 1 := Subtype.ext (by change neg.1 * neg.1 = 1; rw [neg_val]; simp)
theorem a0_neg (u : SU2) : a0 (neg * u) = -a0 u := by
  unfold a0
  have h : (neg * u).1 = -u.1 := by change neg.1 * u.1 = _; rw [neg_val]; simp
  rw [h, Matrix.trace_neg, Complex.neg_re]; ring

theorem entry_le (u : SU2) (j k : Fin 2) : |(u.1 j k).re| ≤ 1 ∧ |(u.1 j k).im| ≤ 1 := by
  have h2 := (Matrix.mem_unitaryGroup_iff.1 (Matrix.mem_specialUnitaryGroup_iff.1 u.2).1)
  have h4 := congrArg Complex.re (congrFun (congrFun h2 j) j)
  simp only [Matrix.mul_apply, Matrix.star_eq_conjTranspose, Matrix.conjTranspose_apply, Complex.star_def,
    Complex.mul_conj, Complex.re_sum, Complex.ofReal_re, Matrix.one_apply_eq, Complex.one_re] at h4
  have h5 : Complex.normSq (u.1 j k) ≤ 1 := by
    rw [← h4]
    exact Finset.single_le_sum (f := fun k => Complex.normSq (u.1 j k)) (fun j _ => Complex.normSq_nonneg _) (Finset.mem_univ k)
  rw [Complex.normSq_apply] at h5
  exact ⟨abs_le_one_iff_mul_self_le_one.2 (by nlinarith [mul_self_nonneg (u.1 j k).im]),
    abs_le_one_iff_mul_self_le_one.2 (by nlinarith [mul_self_nonneg (u.1 j k).re])⟩

theorem continuous_entry (j k : Fin 2) : Continuous fun u : SU2 => u.1 j k :=
  (continuous_apply k).comp ((continuous_apply j).comp continuous_subtype_val)

/-! ### Slices -/

variable {M : Fin 3 → ℕ}

abbrev Slice (M : Fin 3 → ℕ) := ∀ i, ZMod (M i)
/-- The links inside a slice. -/
abbrev Space (M : Fin 3 → ℕ) := Slice M × Fin 3 → SU2
/-- The links from a slice to the next one. -/
abbrev Tim (M : Fin 3 → ℕ) := Slice M → SU2

def e3 (i : Fin 3) : Slice M := Pi.single i 1

/-- The sides of the box. -/
def sd (n : ℕ) (M : Fin 3 → ℕ) : Fin 4 → ℕ := Fin.cons n M

instance sd_ne (n : ℕ) (M : Fin 3 → ℕ) [h : NeZero n] [h' : ∀ i, NeZero (M i)] (i : Fin 4) : NeZero (sd n M i) := by
  refine Fin.cases ?_ (fun j => ?_) i
  · exact h
  · exact h' j

variable {n : ℕ}

def pt (t : ZMod n) (s : Slice M) : Box (sd n M) := Fin.cons (α := fun i => ZMod (sd n M i)) t s

theorem pt_zero (t : ZMod n) (s : Slice M) : pt t s 0 = t := rfl
theorem pt_succ (t : ZMod n) (s : Slice M) (i : Fin 3) : pt t s i.succ = s i := rfl

theorem pt_step (t : ZMod n) (s : Slice M) : pt t s + e 0 = pt (t+1) s := by
  funext i
  refine Fin.cases ?_ (fun j => ?_) i
  · have h : ((e 0 : Box (sd n M)) 0 : ZMod n) = 1 := by unfold e; exact Pi.single_eq_same _ _
    exact congrArg (fun z : ZMod n => t + z) h
  · have h : ((e 0 : Box (sd n M)) j.succ : ZMod (M j)) = 0 := by
      unfold e; exact Pi.single_eq_of_ne (Fin.succ_ne_zero j) _
    exact (congrArg (fun z : ZMod (M j) => s j + z) h).trans (add_zero (s j))

theorem pt_step' (t : ZMod n) (s : Slice M) (j : Fin 3) : pt t s + e j.succ = pt t (s + e3 j) := by
  funext i
  refine Fin.cases ?_ (fun k => ?_) i
  · have h : ((e j.succ : Box (sd n M)) 0 : ZMod n) = 0 := by
      unfold e; exact Pi.single_eq_of_ne (Fin.succ_ne_zero j).symm _
    exact (congrArg (fun z : ZMod n => t + z) h).trans (add_zero t)
  · have h : ((e j.succ : Box (sd n M)) k.succ : ZMod (M k)) = (e3 j : Slice M) k := by
      unfold e e3
      by_cases hk : k = j
      · subst hk
        exact (Pi.single_eq_same (M := fun i => ZMod (sd n M i)) k.succ 1).trans
          (Pi.single_eq_same (M := fun i => ZMod (M i)) k 1).symm
      · exact (Pi.single_eq_of_ne (M := fun i => ZMod (sd n M i)) (fun h => hk (Fin.succ_injective _ h)) 1).trans
          (Pi.single_eq_of_ne (M := fun i => ZMod (M i)) hk 1).symm
    exact congrArg (fun z : ZMod (M k) => s k + z) h

def ptE : ZMod n × Slice M ≃ Box (sd n M) where
  toFun p := pt p.1 p.2
  invFun x := (x 0, fun i => x i.succ)
  left_inv _ := rfl
  right_inv x := by
    funext i
    refine Fin.cases ?_ (fun j => ?_) i <;> rfl

/-- The field that is given by the slices and by the links between them. -/
def glue (p : (ZMod n → Space M) × (ZMod n → Tim M)) : Field (sd n M) := fun q =>
  Fin.cases (motive := fun _ => SU2) (p.2 (q.1 0) fun i => q.1 i.succ) (fun j => p.1 (q.1 0) (fun i => q.1 i.succ, j)) q.2

theorem glue_zero (p : (ZMod n → Space M) × (ZMod n → Tim M)) (t : ZMod n) (s : Slice M) : glue p (pt t s, 0) = p.2 t s := rfl
theorem glue_succ (p : (ZMod n → Space M) × (ZMod n → Tim M)) (t : ZMod n) (s : Slice M) (j : Fin 3) :
    glue p (pt t s, j.succ) = p.1 t (s, j) := rfl

def glueHom : ((ZMod n → Space M) × (ZMod n → Tim M)) →* Field (sd n M) where
  toFun := glue
  map_one' := by
    funext ⟨x, i⟩
    refine Fin.cases ?_ (fun j => ?_) i <;> rfl
  map_mul' p q := by
    funext ⟨x, i⟩
    refine Fin.cases ?_ (fun j => ?_) i <;> rfl

theorem glue_cont : Continuous (glue (n := n) (M := M)) := by
  refine continuous_pi fun ⟨x, i⟩ => ?_
  refine Fin.cases ?_ (fun j => ?_) i
  · change Continuous fun p : (ZMod n → Space M) × (ZMod n → Tim M) => p.2 (x 0) fun i => x i.succ
    fun_prop
  · change Continuous fun p : (ZMod n → Space M) × (ZMod n → Tim M) => p.1 (x 0) (fun i => x i.succ, j)
    fun_prop

theorem glue_surj : Function.Surjective (glue (n := n) (M := M)) := by
  intro U
  refine ⟨(fun t p => U (pt t p.1, p.2.succ), fun t s => U (pt t s, 0)), ?_⟩
  funext ⟨x, i⟩
  have hx : pt (x 0) (fun i => x i.succ) = x := ptE.right_inv x
  refine Fin.cases ?_ (fun j => ?_) i
  · exact congrArg (fun y : Box (sd n M) => U (y, 0)) hx
  · exact congrArg (fun y : Box (sd n M) => U (y, j.succ)) hx

/-! ### The action -/

def plaq3 (V : Space M) (s : Slice M) (i j : Fin 3) : SU2 :=
  V (s,i) * V (s + e3 i, j) * (V (s + e3 j, i))⁻¹ * (V (s,j))⁻¹

def sign3 (s : Slice M) (i j : Fin 3) : ℝ := if i = 1 ∧ j = 2 ∧ s 1 = -1 ∧ s 2 = -1 then -1 else 1

/-- Gauge transformation of a slice. -/
def gact (g : Tim M) (V : Space M) : Space M := fun p => g p.1 * V p * (g (p.1 + e3 p.2))⁻¹

/-- The center symmetry of direction 2: it changes the sign of the links that leave `x 1 = -1`. -/
def cf (M : Fin 3 → ℕ) : Space M := fun p => if p.2 = 0 ∧ p.1 0 = -1 then neg else 1
def flip (V : Space M) : Space M := cf M * V

theorem cf_sq (p : Slice M × Fin 3) : cf M p * cf M p = 1 := by unfold cf; split_ifs <;> simp [neg_sq]
theorem cf_comm (p : Slice M × Fin 3) (u : SU2) : cf M p * u = u * cf M p := by
  unfold cf; split_ifs
  · exact neg_comm u
  · rw [one_mul, mul_one]
theorem cf_inv (p : Slice M × Fin 3) : (cf M p)⁻¹ = cf M p := inv_eq_of_mul_eq_one_right (cf_sq p)
theorem flip_flip (V : Space M) : flip (flip V) = V := by
  funext p; change cf M p * (cf M p * V p) = V p; rw [← mul_assoc, cf_sq, one_mul]

/-- The field with which the slice `t` is compared: the next slice, for class b with a center symmetry at `t = -1`. -/
def nxt (b : Bool) (V : ZMod n → Space M) (t : ZMod n) : Space M := if b = true ∧ t = -1 then flip (V (t+1)) else V (t+1)

variable [∀ i, NeZero (M i)]

/-- The plaquettes inside a slice. -/
def ins (V : Space M) : ℝ := ∑ s : Slice M, ∑ i, ∑ j, if i < j then 1 - sign3 s i j * a0 (plaq3 V s i j) else 0

/-- The plaquettes with a link in the direction of time, as a distance of two slices. -/
def dis (V W : Space M) : ℝ := ∑ p : Slice M × Fin 3, (1 - a0 (W p * (V p)⁻¹))

theorem action_split [NeZero n] (b : Bool) (p : (ZMod n → Space M) × (ZMod n → Tim M)) :
    action b (glue p) = ∑ t, (ins (p.1 t) + dis (p.1 t) (gact (p.2 t) (nxt b p.1 t))) := by
  obtain ⟨V, g⟩ := p
  unfold action
  rw [← ptE.sum_comp, Fintype.sum_prod_type]
  refine Finset.sum_congr rfl fun t _ => ?_
  unfold ins dis
  rw [Fintype.sum_prod_type, ← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun s _ => ?_
  change ∑ i, ∑ j, (if i < j then 1 - sign b (pt t s) i j * a0 (plaq (glue (V, g)) (pt t s) i j) else 0) = _
  rw [Fin.sum_univ_succ, Fin.sum_univ_succ]
  have h0 : (if (0 : Fin 4) < 0 then 1 - sign b (pt t s) 0 0 * a0 (plaq (glue (V, g)) (pt t s) 0 0) else 0) = 0 :=
    if_neg (lt_irrefl _)
  rw [h0, zero_add, add_comm]
  congr 1
  · refine Finset.sum_congr rfl fun i _ => ?_
    rw [Fin.sum_univ_succ, if_neg (Fin.not_lt_zero _), zero_add]
    refine Finset.sum_congr rfl fun j _ => ?_
    have h1 : (i.succ < j.succ) = (i < j) := propext Fin.succ_lt_succ_iff
    have h2 : plaq (glue (V, g)) (pt t s) i.succ j.succ = plaq3 (V t) s i j := by
      unfold plaq plaq3
      rw [pt_step', pt_step', glue_succ, glue_succ, glue_succ, glue_succ]
    have h3 : sign b (pt t s) i.succ j.succ = sign3 s i j := by
      unfold sign sign3
      refine if_congr ⟨?_, ?_⟩ rfl rfl
      · rintro (⟨h1, h2, h3, h4⟩ | ⟨-, h, -⟩)
        · exact ⟨Fin.succ_injective _ h1, Fin.succ_injective _ h2, h3, h4⟩
        · exact absurd h (Fin.succ_ne_zero i)
      · rintro ⟨h1, h2, h3, h4⟩
        exact Or.inl ⟨by rw [h1]; rfl, by rw [h2]; rfl, h3, h4⟩
    simp only [h1, h2, h3]
  · refine Finset.sum_congr rfl fun j _ => ?_
    rw [if_pos (Fin.succ_pos j)]
    have h2 : plaq (glue (V, g)) (pt t s) 0 j.succ = g t s * V (t+1) (s, j) * (g t (s + e3 j))⁻¹ * (V t (s, j))⁻¹ := by
      unfold plaq
      rw [pt_step', pt_step, glue_zero, glue_succ, glue_zero, glue_succ]
    have h3 : sign b (pt t s) 0 j.succ = if b = true ∧ j = 0 ∧ t = -1 ∧ s 0 = -1 then -1 else 1 := by
      unfold sign
      refine if_congr ⟨?_, ?_⟩ rfl rfl
      · rintro (⟨h, -⟩ | ⟨h1, -, h2, h3, h4⟩)
        · exact absurd h (by decide)
        · exact ⟨h1, Fin.succ_injective _ h2, h3, h4⟩
      · rintro ⟨h1, h2, h3, h4⟩
        exact Or.inr ⟨h1, rfl, by rw [h2]; rfl, h3, h4⟩
    rw [h2, h3]
    congr 1
    change _ = a0 (g t s * nxt b V t (s, j) * (g t (s + e3 j))⁻¹ * (V t (s, j))⁻¹)
    by_cases hb : b = true ∧ t = -1
    · have h4 : nxt b V t (s, j) = cf M (s, j) * V (t+1) (s, j) := by unfold nxt; rw [if_pos hb]; rfl
      rw [h4]
      unfold cf
      by_cases hj : j = 0 ∧ s 0 = -1
      · rw [if_pos ⟨hb.1, hj.1, hb.2, hj.2⟩, if_pos (show (s, j).2 = 0 ∧ (s, j).1 0 = -1 from hj)]
        have h5 : g t s * (neg * V (t+1) (s, j)) * (g t (s + e3 j))⁻¹ * (V t (s, j))⁻¹ =
            neg * (g t s * V (t+1) (s, j) * (g t (s + e3 j))⁻¹ * (V t (s, j))⁻¹) := by
          rw [← mul_assoc, ← neg_comm]; simp only [mul_assoc]
        rw [h5, a0_neg]; ring
      · rw [if_neg fun h => hj ⟨h.2.1, h.2.2.2⟩, if_neg (show ¬ ((s, j).2 = 0 ∧ (s, j).1 0 = -1) from hj)]
        simp
    · have h4 : nxt b V t (s, j) = V (t+1) (s, j) := by unfold nxt; rw [if_neg hb]
      rw [h4, if_neg fun h => hb ⟨h.1, h.2.2.1⟩, one_mul]

/-! ### Properties of the two parts of the action -/

theorem ins_nonneg (V : Space M) : 0 ≤ ins V := by
  unfold ins
  refine Finset.sum_nonneg fun s _ => Finset.sum_nonneg fun i _ => Finset.sum_nonneg fun j _ => ?_
  split_ifs
  · have h := abs_le.1 (abs_a0_le (plaq3 V s i j))
    unfold sign3
    split_ifs <;> linarith [h.1, h.2]
  · exact le_rfl

theorem dis_nonneg (V W : Space M) : 0 ≤ dis V W :=
  Finset.sum_nonneg fun p _ => by linarith [(abs_le.1 (abs_a0_le (W p * (V p)⁻¹))).2]

theorem dis_symm (V W : Space M) : dis V W = dis W V := Finset.sum_congr rfl fun p _ => by rw [a0_symm]

theorem dis_gact (h : Tim M) (V W : Space M) : dis (gact h V) (gact h W) = dis V W := by
  refine Finset.sum_congr rfl fun p _ => ?_
  have e1 : gact h W p * (gact h V p)⁻¹ = h p.1 * (W p * (V p)⁻¹) * (h p.1)⁻¹ := by unfold gact; group
  rw [e1, a0_conj]

omit [∀ i, NeZero (M i)] in
theorem gact_mul (h g : Tim M) (V : Space M) : gact h (gact g V) = gact (h * g) V := by
  funext p; unfold gact; simp only [Pi.mul_apply]; group

omit [∀ i, NeZero (M i)] in
theorem gact_flip (g : Tim M) (V : Space M) : gact g (flip V) = flip (gact g V) := by
  funext p
  change g p.1 * (cf M p * V p) * (g (p.1 + e3 p.2))⁻¹ = cf M p * (g p.1 * V p * (g (p.1 + e3 p.2))⁻¹)
  rw [← mul_assoc, ← cf_comm]; simp only [mul_assoc]

theorem dis_flip (V W : Space M) : dis (flip V) (flip W) = dis V W := by
  refine Finset.sum_congr rfl fun p _ => ?_
  have e1 : flip W p * (flip V p)⁻¹ = W p * (V p)⁻¹ := by
    change cf M p * W p * (cf M p * V p)⁻¹ = _
    rw [mul_inv_rev, cf_inv, cf_comm, mul_assoc, ← mul_assoc (cf M p), cf_comm, mul_assoc, cf_sq, mul_one]
  rw [e1]

theorem ins_flip (V : Space M) : ins (flip V) = ins V := by
  unfold ins
  refine Finset.sum_congr rfl fun s _ => Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
  by_cases hij : i < j
  · rw [if_pos hij, if_pos hij]
    have h1 : j ≠ 0 := fun h => by rw [h] at hij; exact absurd hij (Fin.not_lt_zero _)
    have cj : ∀ x : Slice M, cf M (x, j) = 1 := fun x => by unfold cf; rw [if_neg fun h => h1 h.1]
    have ci : cf M (s + e3 j, i) = cf M (s, i) := by
      unfold cf
      have h2 : (s + e3 j : Slice M) 0 = s 0 := by
        change s 0 + (e3 j : Slice M) 0 = s 0
        have h3 : (e3 j : Slice M) 0 = 0 := by unfold e3; exact Pi.single_eq_of_ne h1.symm _
        rw [h3, add_zero]
      simp only [h2]
    have h4 : plaq3 (flip V) s i j = plaq3 V s i j := by
      change cf M (s,i) * V (s,i) * (cf M (s + e3 i, j) * V (s + e3 i, j)) * (cf M (s + e3 j, i) * V (s + e3 j, i))⁻¹ *
        (cf M (s,j) * V (s,j))⁻¹ = V (s,i) * V (s + e3 i, j) * (V (s + e3 j, i))⁻¹ * (V (s,j))⁻¹
      rw [cj, cj, ci, one_mul, one_mul, mul_inv_rev, cf_inv, ← cf_comm]
      have h5 : cf M (s,i) * V (s,i) * V (s + e3 i, j) * (cf M (s,i) * (V (s + e3 j, i))⁻¹) =
          V (s,i) * V (s + e3 i, j) * (V (s + e3 j, i))⁻¹ := by
        rw [mul_assoc (cf M (s,i)), cf_comm, mul_assoc, ← mul_assoc (cf M (s,i)), cf_sq, one_mul]
      rw [h5]
    rw [h4]
  · rw [if_neg hij, if_neg hij]

theorem ins_cont : Continuous (ins (M := M)) := by
  unfold ins
  refine continuous_finsetSum _ fun s _ => continuous_finsetSum _ fun i _ => continuous_finsetSum _ fun j _ => ?_
  split_ifs
  · refine continuous_const.sub (continuous_const.mul (continuous_a0.comp ?_))
    unfold plaq3; fun_prop
  · exact continuous_const

theorem dis_cont {X : Type*} [TopologicalSpace X] {F G : X → Space M} (hF : Continuous F) (hG : Continuous G) :
    Continuous fun x => dis (F x) (G x) := by
  unfold dis
  refine continuous_finsetSum _ fun p _ => continuous_const.sub (continuous_a0.comp ?_)
  exact ((continuous_apply p).comp hG).mul ((continuous_apply p).comp hF).inv

omit [∀ i, NeZero (M i)] in
theorem gact_cont {X : Type*} [TopologicalSpace X] {g : X → Tim M} {F : X → Space M} (hg : Continuous g) (hF : Continuous F) :
    Continuous fun x => gact (g x) (F x) := by
  refine continuous_pi fun p => ?_
  unfold gact
  exact (((continuous_apply p.1).comp hg).mul ((continuous_apply p).comp hF)).mul ((continuous_apply (p.1 + e3 p.2)).comp hg).inv

/-! ### Measures -/

variable (M) in
def spm : Measure (Space M) := Measure.pi fun _ => haar
variable (M) in
def tmm : Measure (Tim M) := Measure.pi fun _ => haar

instance : IsProbabilityMeasure (spm M) := by unfold spm; infer_instance
instance : IsProbabilityMeasure (tmm M) := by unfold tmm; infer_instance
instance : Measure.IsHaarMeasure (spm M) := by unfold spm; infer_instance
instance : Measure.IsHaarMeasure (tmm M) := by unfold tmm; infer_instance

theorem flip_mp : MeasurePreserving (flip (M := M)) (spm M) (spm M) := measurePreserving_mul_left (spm M) (cf M)

theorem glue_mp [NeZero n] : MeasurePreserving (glue (n := n) (M := M))
    ((Measure.pi fun _ : ZMod n => spm M).prod (Measure.pi fun _ : ZMod n => tmm M)) (links (sd n M)) := by
  haveI : Measure.IsHaarMeasure (links (sd n M)) := by unfold links; infer_instance
  haveI h1 : Measure.IsHaarMeasure (Measure.pi fun _ : ZMod n => spm M) := Measure.pi.isHaarMeasure _
  haveI h2 : Measure.IsHaarMeasure (Measure.pi fun _ : ZMod n => tmm M) := Measure.pi.isHaarMeasure _
  haveI h3 : Measure.IsHaarMeasure ((Measure.pi fun _ : ZMod n => spm M).prod (Measure.pi fun _ : ZMod n => tmm M)) :=
    Measure.prod.instIsHaarMeasure _ _
  exact MonoidHom.measurePreserving (f := glueHom) glue_cont glue_surj (by rw [measure_univ, measure_univ])

/-! ### The kernel -/

/-- The square root of the weight of the plaquettes inside a slice. -/
def wt (β : ℝ) (V : Space M) : ℝ := Real.exp (-(β/2) * ins V)

/-- The average over the links between two slices. -/
def av (β : ℝ) (V W : Space M) : ℝ := ∫ g, Real.exp (-β * dis V (gact g W)) ∂tmm M

/-- The kernel of the transfer matrix. -/
def ker (β : ℝ) (V W : Space M) : ℝ := wt β V * wt β W * av β V W

variable {β : ℝ}

theorem wt_flip (V : Space M) : wt β (flip V) = wt β V := by unfold wt; rw [ins_flip]
theorem wt_cont : Continuous (wt (M := M) β) := Real.continuous_exp.comp (continuous_const.mul ins_cont)
theorem wt_pos (V : Space M) : 0 < wt β V := Real.exp_pos _
theorem wt_le (hβ : 0 ≤ β) (V : Space M) : wt β V ≤ 1 := Real.exp_le_one_iff.2 (by nlinarith [ins_nonneg V, mul_nonneg hβ (ins_nonneg V)])

theorem exp_dis_cont {X : Type*} [TopologicalSpace X] {F G : X → Space M} (hF : Continuous F) (hG : Continuous G) :
    Continuous fun x => Real.exp (-β * dis (F x) (G x)) := Real.continuous_exp.comp (continuous_const.mul (dis_cont hF hG))

theorem exp_dis_le (hβ : 0 ≤ β) (V W : Space M) : |Real.exp (-β * dis V W)| ≤ 1 := by
  rw [abs_of_pos (Real.exp_pos _)]
  exact Real.exp_le_one_iff.2 (by nlinarith [mul_nonneg hβ (dis_nonneg V W)])

/-- The average does not change if the first slice is transformed. -/
theorem av_gact (V W : Space M) (h : Tim M) : ∫ g, Real.exp (-β * dis (gact h V) (gact g W)) ∂tmm M = av β V W := by
  unfold av
  rw [← integral_mul_left_eq_self (μ := tmm M) (fun g => Real.exp (-β * dis (gact h V) (gact g W))) h]
  refine integral_congr_ae (Eventually.of_forall fun g => ?_)
  change Real.exp (-β * dis (gact h V) (gact (h * g) W)) = Real.exp (-β * dis V (gact g W))
  rw [← gact_mul, dis_gact]

theorem av_symm (hβ : 0 ≤ β) (V W : Space M) : av β V W = av β W V := by
  have h1 : av β V W = ∫ h, ∫ g, Real.exp (-β * dis (gact h V) (gact g W)) ∂tmm M ∂tmm M := by
    simp only [av_gact]; simp
  have h2 : av β W V = ∫ g, ∫ h, Real.exp (-β * dis (gact g W) (gact h V)) ∂tmm M ∂tmm M := by
    simp only [av_gact]; simp
  rw [h1, h2]
  rw [integral_integral_swap (f := fun h g => Real.exp (-β * dis (gact h V) (gact g W)))]
  · simp only [dis_symm (M := M)]
  · refine prob_integrable (Continuous.stronglyMeasurable ?_) (c := 1) fun _ => exp_dis_le hβ _ _
    exact exp_dis_cont (gact_cont continuous_fst continuous_const) (gact_cont continuous_snd continuous_const)

theorem av_flip (V W : Space M) : av β (flip V) (flip W) = av β V W := by
  unfold av; simp only [gact_flip, dis_flip]

theorem ker_flip (V W : Space M) : ker β (flip V) (flip W) = ker β V W := by
  unfold ker; rw [wt_flip, wt_flip, av_flip]

theorem av_meas : StronglyMeasurable (Function.uncurry (av (M := M) β)) := by
  have h1 : StronglyMeasurable (Function.uncurry fun (p : Space M × Space M) (g : Tim M) => Real.exp (-β * dis p.1 (gact g p.2))) := by
    refine Continuous.stronglyMeasurable ?_
    exact exp_dis_cont (continuous_fst.comp continuous_fst) (gact_cont continuous_snd (continuous_snd.comp continuous_fst))
  exact h1.integral_prod_right (ν := tmm M)

theorem ker_meas : StronglyMeasurable (Function.uncurry (ker (M := M) β)) :=
  ((wt_cont.stronglyMeasurable.comp_measurable measurable_fst).mul
    (wt_cont.stronglyMeasurable.comp_measurable measurable_snd)).mul av_meas

theorem av_bound (hβ : 0 ≤ β) (V W : Space M) : |av β V W| ≤ 1 := abs_integral_le fun _ => exp_dis_le hβ _ _

theorem ker_bound (hβ : 0 ≤ β) (V W : Space M) : |ker β V W| ≤ 1 := by
  unfold ker
  rw [abs_mul, abs_mul, abs_of_pos (wt_pos V), abs_of_pos (wt_pos W)]
  have h1 := wt_le hβ V
  have h2 := wt_le hβ W
  have h3 := av_bound hβ V W
  calc wt β V * wt β W * |av β V W| ≤ 1 * 1 * 1 :=
        mul_le_mul (mul_le_mul h1 h2 (wt_pos W).le zero_le_one) h3 (abs_nonneg _) (by norm_num)
    _ = 1 := by norm_num

/-- The real coordinates of a slice. -/
def coo (β : ℝ) (i : (Slice M × Fin 3) × Fin 2 × Fin 2 × Bool) (V : Space M) : ℝ :=
  Real.sqrt (β/2) * if i.2.2.2 then ((V i.1).1 i.2.1 i.2.2.1).re else ((V i.1).1 i.2.1 i.2.2.1).im

omit [∀ i, NeZero (M i)] in
theorem coo_cont (i : (Slice M × Fin 3) × Fin 2 × Fin 2 × Bool) : Continuous (coo (M := M) β i) := by
  unfold coo
  refine continuous_const.mul ?_
  have h := (continuous_entry i.2.1 i.2.2.1).comp (continuous_apply (A := fun _ : Slice M × Fin 3 => SU2) i.1)
  split_ifs
  · exact Complex.continuous_re.comp h
  · exact Complex.continuous_im.comp h

theorem exp_dis_coo (hβ : 0 ≤ β) (V W : Space M) : Real.exp (-β * dis V W) =
    Real.exp (-β * Fintype.card (Slice M × Fin 3)) * Real.exp (∑ i, coo β i V * coo β i W) := by
  rw [← Real.exp_add]
  congr 1
  have h1 : ∑ i, coo β i V * coo β i W = β * ∑ p : Slice M × Fin 3, a0 (W p * (V p)⁻¹) := by
    rw [Fintype.sum_prod_type, Finset.mul_sum]
    refine Finset.sum_congr rfl fun p _ => ?_
    rw [a0_mul_inv, Fintype.sum_prod_type, Finset.mul_sum]
    refine Finset.sum_congr rfl fun j _ => ?_
    rw [Fintype.sum_prod_type, Finset.mul_sum]
    refine Finset.sum_congr rfl fun k _ => ?_
    rw [Fintype.sum_bool]
    unfold coo
    have h2 := Real.mul_self_sqrt (show 0 ≤ β/2 by linarith)
    simp only [if_true, Bool.false_eq_true, if_false]
    linear_combination (((V p).1 j k).re * ((W p).1 j k).re + ((V p).1 j k).im * ((W p).1 j k).im) * h2
  rw [h1]
  unfold dis
  rw [Finset.sum_sub_distrib, Finset.sum_const, Finset.card_univ, nsmul_eq_mul]
  ring

/-- The kernel of the transfer matrix is of positive type (links are compared by `exp (β a0)`, and the average over the
gauge group keeps this property). -/
theorem ker_pos (hβ : 0 ≤ β) (f : Space M → ℝ) (hf : Integrable f (spm M)) :
    0 ≤ ∫ V, ∫ W, f V * ker β V W * f W ∂spm M ∂spm M := by
  let φ (p : Space M × Tim M) : ℝ := f p.1 * wt β p.1
  have hfw : Integrable (fun V => f V * wt β V) (spm M) := by
    refine Integrable.mono' hf.norm (hf.aestronglyMeasurable.mul wt_cont.aestronglyMeasurable) (Eventually.of_forall fun V => ?_)
    rw [norm_mul, Real.norm_eq_abs (wt β V), abs_of_pos (wt_pos V)]
    exact mul_le_of_le_one_right (norm_nonneg _) (wt_le hβ V)
  have hφ : Integrable φ ((spm M).prod (tmm M)) := hfw.comp_fst (tmm M)
  let y (i : (Slice M × Fin 3) × Fin 2 × Fin 2 × Bool) (p : Space M × Tim M) : ℝ := coo β i (gact p.2 p.1)
  have hyc : ∀ i, Continuous (y i) := fun i => (coo_cont i).comp (gact_cont continuous_snd continuous_fst)
  have hyb : ∀ i p, |y i p| ≤ Real.sqrt (β/2) := by
    intro i p
    change |Real.sqrt (β/2) * _| ≤ _
    rw [abs_mul, abs_of_nonneg (Real.sqrt_nonneg _)]
    refine mul_le_of_le_one_right (Real.sqrt_nonneg _) ?_
    split_ifs
    · exact (entry_le _ _ _).1
    · exact (entry_le _ _ _).2
  have key := exp_pos_type y (fun i => (hyc i).stronglyMeasurable) hyb hφ
  let E (p q : Space M × Tim M) : ℝ := Real.exp (-β * dis (gact p.2 p.1) (gact q.2 q.1))
  have hE : ∀ p q, E p q = Real.exp (-β * Fintype.card (Slice M × Fin 3)) * Real.exp (∑ i, y i p * y i q) := fun p q =>
    exp_dis_coo hβ _ _
  have hEc : Continuous (Function.uncurry E) := exp_dis_cont
    (gact_cont (continuous_snd.comp continuous_fst) (continuous_fst.comp continuous_fst))
    (gact_cont (continuous_snd.comp continuous_snd) (continuous_fst.comp continuous_snd))
  have hint : Integrable (fun p : (Space M × Tim M) × (Space M × Tim M) => φ p.1 * φ p.2 * E p.1 p.2)
      (((spm M).prod (tmm M)).prod ((spm M).prod (tmm M))) := by
    refine Integrable.mono' (hφ.mul_prod hφ).norm
      ((hφ.mul_prod hφ).aestronglyMeasurable.mul hEc.aestronglyMeasurable) (Eventually.of_forall fun p => ?_)
    rw [norm_mul]
    exact mul_le_of_le_one_right (norm_nonneg _) (exp_dis_le hβ _ _)
  have h1 : 0 ≤ ∫ p : (Space M × Tim M) × (Space M × Tim M), φ p.1 * φ p.2 * E p.1 p.2 ∂(((spm M).prod (tmm M)).prod ((spm M).prod (tmm M))) := by
    have h2 : ∀ p : (Space M × Tim M) × (Space M × Tim M), φ p.1 * φ p.2 * E p.1 p.2 =
        Real.exp (-β * Fintype.card (Slice M × Fin 3)) * (φ p.1 * φ p.2 * Real.exp (∑ i, y i p.1 * y i p.2)) := fun p => by
      rw [hE]; ring
    rw [integral_congr_ae (Eventually.of_forall h2), integral_const_mul]
    exact mul_nonneg (Real.exp_pos _).le key
  -- the integral over the second pair
  have h3 : ∀ p : Space M × Tim M, ∫ q, φ p * φ q * E p q ∂((spm M).prod (tmm M)) =
      ∫ W, f p.1 * ker β p.1 W * f W ∂spm M := by
    intro p
    have i1 : Integrable (fun q : Space M × Tim M => φ p * φ q * E p q) ((spm M).prod (tmm M)) := by
      refine Integrable.mono' (hφ.const_mul (φ p)).norm ((hφ.const_mul (φ p)).aestronglyMeasurable.mul
        (hEc.comp (continuous_const.prodMk continuous_id)).aestronglyMeasurable) (Eventually.of_forall fun q => ?_)
      rw [norm_mul]
      exact mul_le_of_le_one_right (norm_nonneg _) (exp_dis_le hβ _ _)
    rw [integral_prod _ i1]
    refine integral_congr_ae (Eventually.of_forall fun W => ?_)
    change ∫ g, f p.1 * wt β p.1 * (f W * wt β W) * Real.exp (-β * dis (gact p.2 p.1) (gact g W)) ∂tmm M = f p.1 * ker β p.1 W * f W
    rw [integral_const_mul, av_gact]
    unfold ker; ring
  rw [integral_prod _ hint] at h1
  have h4 : ∫ p, ∫ q, φ p * φ q * E p q ∂((spm M).prod (tmm M)) ∂((spm M).prod (tmm M)) =
      ∫ V, ∫ W, f V * ker β V W * f W ∂spm M ∂spm M := by
    simp only [h3]
    rw [integral_fun_fst (μ := spm M) (ν := tmm M) (f := fun V => ∫ W, f V * ker β V W * f W ∂spm M)]
    simp
  rw [← h4]; exact h1

theorem ker_good (hβ : 0 ≤ β) : GoodKernel (spm M) (ker (M := M) β) 1 where
  meas := ker_meas
  bound := ker_bound hβ
  symm V W := by unfold ker; rw [av_symm hβ V W]; ring
  pos := ker_pos hβ

/-! ### The partition function -/

theorem Z_nxt [NeZero n] (b : Bool) :
    Z (sd n M) b β = ∫ V, ∏ t, ker β (V t) (nxt b V t) ∂(Measure.pi fun _ : ZMod n => spm M) := by
  unfold Z
  have hc : Continuous fun U : Field (sd n M) => Real.exp (-β * action b U) :=
    Real.continuous_exp.comp (continuous_const.mul (continuous_action b))
  have h1 := glue_mp (n := n) (M := M)
  have h2 : ∫ U, Real.exp (-β * action b U) ∂links (sd n M) =
      ∫ p, Real.exp (-β * action b (glue p)) ∂((Measure.pi fun _ : ZMod n => spm M).prod (Measure.pi fun _ : ZMod n => tmm M)) := by
    rw [← h1.map_eq, integral_map glue_cont.measurable.aemeasurable hc.aestronglyMeasurable]
  have hi : Integrable (fun p => Real.exp (-β * action b (glue p)))
      ((Measure.pi fun _ : ZMod n => spm M).prod (Measure.pi fun _ : ZMod n => tmm M)) :=
    (hc.comp glue_cont).integrable_of_hasCompactSupport (HasCompactSupport.of_compactSpace _)
  rw [h2, integral_prod _ hi]
  refine integral_congr_ae (Eventually.of_forall fun V => ?_)
  change ∫ g : ZMod n → Tim M, Real.exp (-β * action b (glue (V, g))) ∂(Measure.pi fun _ : ZMod n => tmm M) = ∏ t, ker β (V t) (nxt b V t)
  have h3 : ∀ g : ZMod n → Tim M, Real.exp (-β * action b (glue (V, g))) =
      (∏ t, (wt β (V t) * wt β (nxt b V t))) * ∏ t, Real.exp (-β * dis (V t) (gact (g t) (nxt b V t))) := by
    intro g
    have h4 : ∀ t, wt β (nxt b V t) = wt β (V (t+1)) := by
      intro t; unfold nxt; split_ifs
      · exact wt_flip _
      · rfl
    have h5 : ∏ t, wt β (V (t+1)) = ∏ t, wt β (V t) := Equiv.prod_comp (Equiv.addRight (1 : ZMod n)) fun t => wt β (V t)
    rw [action_split, Finset.prod_mul_distrib]
    simp only [h4]
    rw [h5, ← Finset.prod_mul_distrib, ← Finset.prod_mul_distrib, Finset.mul_sum, Real.exp_sum]
    refine Finset.prod_congr rfl fun t _ => ?_
    unfold wt
    rw [← Real.exp_add, ← Real.exp_add]
    congr 1
    ring
  rw [integral_congr_ae (Eventually.of_forall h3), integral_const_mul]
  have h6 := integral_fintype_prod_eq_prod (μ := fun _ : ZMod n => tmm M)
    (f := fun (t : ZMod n) (g : Tim M) => Real.exp (-β * dis (V t) (gact g (nxt b V t))))
  rw [h6, ← Finset.prod_mul_distrib]
  rfl

/-- An integral over a closed chain with one marked step, by the operator of the kernel. -/
theorem cycle {Ω : Type} [MeasurableSpace Ω] {μ : Measure Ω} [IsProbabilityMeasure μ] {K : Ω → Ω → ℝ} {C : ℝ}
    (hK : StronglyMeasurable (Function.uncurry K)) (hC : ∀ u v, |K u v| ≤ C) {φ : Ω → Ω} (hφ : Measurable φ) (b : Bool) (m : ℕ) :
    ∫ V : ZMod (m+2) → Ω, ∏ t, K (V t) (if b = true ∧ t = -1 then φ (V (t+1)) else V (t+1)) ∂(Measure.pi fun _ : ZMod (m+2) => μ) =
      ∫ u, (op μ K)^[m+1] (fun w => K w (if b = true then φ u else u)) u ∂μ := by
  have hfm : Measurable fun u : Ω => if b = true then φ u else u := by
    cases b
    · exact measurable_id
    · exact hφ
  have h1 := chain (μ := μ) (K := K) hK hC (m+1) (fun u w => K w (if b = true then φ u else u))
    (hK.comp_measurable (measurable_snd.prodMk (hfm.comp measurable_fst))) ⟨C, fun u w => hC _ _⟩
  rw [← h1]
  change ∫ V : Fin (m+2) → Ω, ∏ t : Fin (m+2), K (V t) (if b = true ∧ t = -1 then φ (V (t+1)) else V (t+1))
    ∂(Measure.pi fun _ : Fin (m+2) => μ) = _
  refine integral_congr_ae (Eventually.of_forall fun V => ?_)
  change ∏ t : Fin (m+2), K (V t) (if b = true ∧ t = -1 then φ (V (t+1)) else V (t+1)) =
    (∏ t : Fin (m+1), K (V t.castSucc) (V t.succ)) * K (V (Fin.last (m+1))) (if b = true then φ (V 0) else V 0)
  have hlast : Fin.last (m+1) = -1 := eq_neg_of_add_eq_zero_left (Fin.last_add_one (m+1))
  rw [Fin.prod_univ_castSucc]
  congr 1
  · refine Finset.prod_congr rfl fun t _ => ?_
    have h3 : ¬ (b = true ∧ t.castSucc = -1) := by
      rintro ⟨-, h⟩
      rw [← hlast] at h
      exact absurd h (Fin.castSucc_lt_last t).ne
    rw [if_neg h3, Fin.coeSucc_eq_succ]
  · rw [Fin.last_add_one]
    by_cases hb : b = true
    · rw [if_pos ⟨hb, hlast⟩, if_pos hb]
    · rw [if_neg fun h => hb h.1, if_neg hb]

/-- The partition function as an integral over closed chains. -/
theorem Z_slices (hβ : 0 ≤ β) (b : Bool) (m : ℕ) : Z (sd (m+2) M) b β =
    ∫ u, (op (spm M) (ker β))^[m+1] (fun w => ker β w (if b = true then flip u else u)) u ∂spm M := by
  rw [Z_nxt]
  exact cycle (φ := flip (M := M)) ker_meas (ker_bound hβ) flip_mp.measurable b m
end YMR110x
#print axioms YMR110x.ker_good
#print axioms YMR110x.Z_slices
