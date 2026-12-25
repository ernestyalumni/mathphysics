import LoopBox
import LoopPage
import InfiniteWindow
import InfiniteShift
/-!
# YM-R110yc: the Wilson loops of the long plane on the boxes `(x, y, l, l)`

* `lw`: the Wilson loop in explicit coordinates;  `wloop_lw`: it is `wloop` of the page;  `lw_on`: it depends on the links of a rectangle;
  `loop_strip`: on the slices it is the loop `lp` of `LoopForm.lean`;
* **`loop_state`**: the expectation of a loop on the box `(2 n + R + 2, y)` is at most `q ^ R` times a ratio of two traces;
* `pol0`, `pol1`: lines that wind around the direction 0 or 1;  `trace_num`: the traces of the kernel with charges;
* **`trace_le`**: on the box `(x, y)`, `y = 2 n + T + 2`, the trace of the `x`-th power of the kernel with two charges at the distance `T` is
  at most `8 λ ^ T` times the partition function of the even sector on the box `(2 n + 2, x)`, if `λ` bounds the traces of the odd sector.
-/
set_option autoImplicit false
set_option maxHeartbeats 1600000
noncomputable section
namespace OnePage
open MeasureTheory Filter Topology
open YMR110x (Space Tim Slice spm tmm sd sw ker ker0 loop op BM flip half links)
open YMR110x.Win YMR110x.Loop

/-! ### The loop in coordinates -/

/-- The Wilson loop with the corner `(0, a, b, c)`. -/
def lw (a : ℕ) (b c : ℤ) (R T : ℕ) (U : ZField) : ℝ :=
  a0 (hol R (fun t => U (![(t : ℤ), ((a : ℕ) : ℤ), b, c], 0)) * hol T (fun j => U (![(R : ℤ), ((a + j : ℕ) : ℤ), b, c], 1)) *
    (hol R fun t => U (![(t : ℤ), ((a + T : ℕ) : ℤ), b, c], 0))⁻¹ * (hol T fun j => U (![0, ((a + j : ℕ) : ℤ), b, c], 1))⁻¹)

theorem lw_le (a : ℕ) (b c : ℤ) (R T : ℕ) (U : ZField) : |lw a b c R T U| ≤ 1 := YMR110x.abs_a0_le _

theorem lw_meas (a : ℕ) (b c : ℤ) (R T : ℕ) : Measurable (lw a b c R T) := by
  have h0 : ∀ (n : ℕ) (f : ℕ → (Fin 4 → ℤ) × Fin 4), Measurable fun U : ZField => hol n fun t => U (f t) := fun n f =>
    hol_meas n fun t => measurable_pi_apply (f t)
  exact YMR110x.continuous_a0.measurable.comp (((h0 R _).mul (h0 T _)).mul (h0 R _).inv |>.mul (h0 T _).inv)

theorem lw_on (a : ℕ) (b c : ℤ) (R T : ℕ) : On R (a + T) (lw a b c R T) := by
  intro U U' h
  have h0 : ∀ s : ℕ, s ≤ a + T → ∀ t, t < R → U (![(t : ℤ), ((s : ℕ) : ℤ), b, c], 0) = U' (![(t : ℤ), ((s : ℕ) : ℤ), b, c], 0) := by
    intro s hs t ht
    refine h _ ?_
    change 0 ≤ (t : ℤ) ∧ (if (0 : Fin 4) = 0 then (t : ℤ) + 1 else (t : ℤ)) ≤ (R : ℤ) ∧ 0 ≤ (s : ℤ) ∧
      (if (0 : Fin 4) = 1 then (s : ℤ) + 1 else (s : ℤ)) ≤ ((a + T : ℕ) : ℤ)
    rw [if_pos rfl, if_neg (by decide)]
    omega
  have h1 : ∀ s : ℕ, s ≤ R → ∀ j, j < T →
      U (![((s : ℕ) : ℤ), ((a + j : ℕ) : ℤ), b, c], 1) = U' (![((s : ℕ) : ℤ), ((a + j : ℕ) : ℤ), b, c], 1) := by
    intro s hs j hj
    refine h _ ?_
    change 0 ≤ (s : ℤ) ∧ (if (1 : Fin 4) = 0 then (s : ℤ) + 1 else (s : ℤ)) ≤ (R : ℤ) ∧ 0 ≤ ((a + j : ℕ) : ℤ) ∧
      (if (1 : Fin 4) = 1 then ((a + j : ℕ) : ℤ) + 1 else ((a + j : ℕ) : ℤ)) ≤ ((a + T : ℕ) : ℤ)
    rw [if_neg (by decide), if_pos rfl]
    omega
  have e1 := hol_congr R (h0 a (by omega))
  have e2 := hol_congr T (h1 R le_rfl)
  have e3 := hol_congr R (h0 (a + T) le_rfl)
  have e4 := hol_congr T (h1 0 (Nat.zero_le _))
  change a0 (_ * _ * _⁻¹ * _⁻¹) = a0 (_ * _ * _⁻¹ * _⁻¹)
  exact congrArg a0 (congrArg₂ (fun u v => u * v⁻¹) (congrArg₂ (fun u v => u * v⁻¹) (congrArg₂ (fun u v => u * v) e1 e2) e3) e4)

theorem segment_hol (U : ZField) (z : Fin 4 → ℤ) (i : Fin 4) (n : ℕ) : segment U z i n = hol n fun t => U (go z i t, i) := by
  induction n with
  | zero => rfl
  | succ n ih => change segment U z i n * _ = hol n _ * _; rw [ih]

theorem hol_eq (U : ZField) (i : Fin 4) {f g : ℕ → Fin 4 → ℤ} (h : ∀ t, f t = g t) (n : ℕ) :
    hol n (fun t => U (f t, i)) = hol n fun t => U (g t, i) := hol_congr n fun t _ => by rw [h t]

/-- The Wilson loop of the page is the loop in coordinates at the origin, for the moved field. -/
theorem wloop_lw (z : Fin 4 → ℤ) (R T : ℕ) (U : ZField) : wloop z R T U = lw 0 (z 2) (z 3) R T (move (z 0) (z 1) U) := by
  unfold wloop lw
  rw [segment_hol, segment_hol, segment_hol, segment_hol]
  have e1 : ∀ t : ℕ, go z 0 t = ![(t : ℤ), ((0 : ℕ) : ℤ), z 2, z 3] + ![z 0, z 1, 0, 0] := fun t => by
    funext j; fin_cases j <;> simp [go, add_comm]
  have e2 : ∀ t : ℕ, go (go z 0 R) 1 t = ![(R : ℤ), ((0 + t : ℕ) : ℤ), z 2, z 3] + ![z 0, z 1, 0, 0] := fun t => by
    funext j; fin_cases j <;> simp [go, add_comm]
  have e3 : ∀ t : ℕ, go (go z 1 T) 0 t = ![(t : ℤ), ((0 + T : ℕ) : ℤ), z 2, z 3] + ![z 0, z 1, 0, 0] := fun t => by
    funext j; fin_cases j <;> simp [go, add_comm]
  have e4 : ∀ t : ℕ, go z 1 t = ![0, ((0 + t : ℕ) : ℤ), z 2, z 3] + ![z 0, z 1, 0, 0] := fun t => by
    funext j; fin_cases j <;> simp [go, add_comm]
  rw [hol_eq U 0 e1, hol_eq U 1 e2, hol_eq U 0 e3, hol_eq U 1 e4]
  rfl

theorem lw_move (a : ℕ) (b c t : ℤ) (R T : ℕ) (U : ZField) :
    lw 0 b c R T (move t ((a : ℕ) : ℤ) U) = lw a b c R T (move t 0 U) := by
  have e : ∀ (s : ℤ) (j : ℕ), (![s, ((0 + j : ℕ) : ℤ), b, c] + ![t, ((a : ℕ) : ℤ), 0, 0] : Fin 4 → ℤ) =
      ![s, ((a + j : ℕ) : ℤ), b, c] + ![t, 0, 0, 0] := fun s j => by
    funext k; fin_cases k <;> simp [add_comm]
  have e0 : ∀ s : ℤ, (![s, ((0 : ℕ) : ℤ), b, c] + ![t, ((a : ℕ) : ℤ), 0, 0] : Fin 4 → ℤ) =
      ![s, ((a : ℕ) : ℤ), b, c] + ![t, 0, 0, 0] := fun s => by
    funext k; fin_cases k <;> simp
  change a0 (hol R (fun s => U (![(s : ℤ), ((0 : ℕ) : ℤ), b, c] + ![t, ((a : ℕ) : ℤ), 0, 0], 0)) *
      hol T (fun j => U (![(R : ℤ), ((0 + j : ℕ) : ℤ), b, c] + ![t, ((a : ℕ) : ℤ), 0, 0], 1)) *
      (hol R fun s => U (![(s : ℤ), ((0 + T : ℕ) : ℤ), b, c] + ![t, ((a : ℕ) : ℤ), 0, 0], 0))⁻¹ *
      (hol T fun j => U (![0, ((0 + j : ℕ) : ℤ), b, c] + ![t, ((a : ℕ) : ℤ), 0, 0], 1))⁻¹) = _
  rw [hol_eq U 0 fun s => e0 _, hol_eq U 1 fun j => e _ j, hol_eq U 0 fun s => e _ T, hol_eq U 1 fun j => e _ j]
  rfl

section Boxes
variable {y l : ℕ}

/-- The loop on the field of a chain of pairs. -/
theorem loop_strip {a T : ℕ} (hy : a + T < y) (b c : ℤ) (R : ℕ) {N t : ℕ} (ht : R + t ≤ N)
    (ω : ZMod (N+1) → Space ![y, l, l] × Tim ![y, l, l]) :
    lw a b c R T (move (t : ℤ) 0 (unwrap (L := bx (N+1) y l) (glueP (n := N+1) (M := ![y, l, l]) ω))) =
      lp (fun g : Tim ![y, l, l] => g (pl ![((a : ℕ) : ℤ), b, c])) (fun g : Tim ![y, l, l] => g (pl ![((a + T : ℕ) : ℤ), b, c]))
        (ln a b c T) R fun i => extF (m := N) ω (i + t) := by
  have h1 := strip_unroll (w := R) (N := N) (t := t) ht ((lw_on a b c R T).strip (l := l) hy) ω
  change lw a b c R T (wrapS (shift t (unroll (x := N+1) (glueP (n := N+1) (M := ![y, l, l]) ω)))) =
    lw a b c R T (wrapS (strip fun i => extF (m := N) ω (i + t))) at h1
  rw [wrapS_shift, wrapS_unroll] at h1
  rw [h1]
  rfl

variable [NeZero y] [NeZero l] {β : ℝ}

/-- **The expectation of a loop on a box**, by the traces of the even part of the kernel with two charges at the distance `T`. -/
theorem loop_state (hβ : 0 ≤ β) {a T : ℕ} (hy : a + T < y) (b c : ℤ) (R n : ℕ) {q : ℝ} (hq : 0 ≤ q)
    (hT : TraceLe ((spm ![y, l, l]).prod un) (half (qp (M := ![y, l, l]) β a (a+T) b c) fl2 1) q) :
    |state l β (2*n+R+2) y (fun U => lw 0 b c R T (unwrap U))| ≤
      q^R * loop (spm ![y, l, l]) (ker0 y l β) (2*n) / loop (spm ![y, l, l]) (ker0 y l β) (2*n+R) := by
  have hon : On R T (lw 0 b c R T) := by
    have h := lw_on 0 b c R T
    rwa [Nat.zero_add] at h
  have e := state_move β (x := 2*n+R+2) (y := y) (NeZero.ne l) (lw_meas 0 b c R T) hon (by omega) (n+1) a (by omega)
  have hnum := loop_gen (M := ![y, l, l]) hβ (a := a) (T := T) hy b c R n hq hT (N := 2*n+R+1) (by omega)
    (Φ := fun U => lw a b c R T (move ((n+1 : ℕ) : ℤ) 0 (unwrap (L := bx (2*n+R+1+1) y l) U)))
    ((lw_meas a b c R T).comp ((move_meas _ _).comp unwrap_meas)) (fun ω => loop_strip hy b c R (by omega) ω)
  have hd := YMR110x.den_ker0 (y := y) (l := l) hβ (2*n+R)
  have hpos : 0 < YMR110x.Z (YMR110x.sd (2*n+R+2) ![y, l, l]) false β + YMR110x.Z (YMR110x.sd (2*n+R+2) ![y, l, l]) true β :=
    add_pos (YMR110x.Z_pos _ _) (YMR110x.Z_pos _ _)
  have hL : 0 < loop (spm ![y, l, l]) (ker0 y l β) (2*n+R) := by linarith
  rw [← e]
  have e2 : (fun U : Field (bx (2*n+R+2) y l) => lw 0 b c R T (move ((n+1 : ℕ) : ℤ) ((a : ℕ) : ℤ) (unwrap U))) =
      fun U => (fun W => lw a b c R T (move ((n+1 : ℕ) : ℤ) 0 W)) (unwrap U) := funext fun U => lw_move a b c _ R T _
  rw [e2, state_num l β (2*n+R+2) y fun W => lw a b c R T (move ((n+1 : ℕ) : ℤ) 0 W)]
  have hn : |num (bx (2*n+R+2) y l) false β (fun W => lw a b c R T (move ((n+1 : ℕ) : ℤ) 0 W)) +
      num (bx (2*n+R+2) y l) true β (fun W => lw a b c R T (move ((n+1 : ℕ) : ℤ) 0 W))| ≤
        2 * (q^R * loop (spm ![y, l, l]) (ker0 y l β) (2*n)) := hnum
  have hd2 : Z (bx (2*n+R+2) y l) false β + Z (bx (2*n+R+2) y l) true β = 2 * loop (spm ![y, l, l]) (ker0 y l β) (2*n+R) := hd
  rw [hd2, abs_div, abs_of_pos (by linarith : 0 < 2 * loop (spm ![y, l, l]) (ker0 y l β) (2*n+R)), div_le_div_iff₀ (by linarith) hL]
  calc _ ≤ 2 * (q^R * loop (spm ![y, l, l]) (ker0 y l β) (2*n)) * loop (spm ![y, l, l]) (ker0 y l β) (2*n+R) :=
        mul_le_mul_of_nonneg_right hn hL.le
    _ = _ := by ring

/-! ### Two lines around the box -/

/-- Half the trace of a line that winds around the direction 0. -/
def pol0 (x a : ℕ) (b c : ℤ) (U : ZField) : ℝ := a0 (hol x fun t => U (![(t : ℤ), ((a : ℕ) : ℤ), b, c], 0))
/-- Half the trace of a line that winds around the direction 1. -/
def pol1 (x a : ℕ) (b c : ℤ) (U : ZField) : ℝ := a0 (hol x fun t => U (![((a : ℕ) : ℤ), (t : ℤ), b, c], 1))

theorem pol0_meas (x a : ℕ) (b c : ℤ) : Measurable (pol0 x a b c) :=
  YMR110x.continuous_a0.measurable.comp (hol_meas x fun _ => measurable_pi_apply _)

theorem pol1_meas (x a : ℕ) (b c : ℤ) : Measurable (pol1 x a b c) :=
  YMR110x.continuous_a0.measurable.comp (hol_meas x fun _ => measurable_pi_apply _)

theorem pol_turn (x a : ℕ) (b c : ℤ) (U : ZField) : pol0 x a b c (turn U) = pol1 x a b c U := by
  refine congrArg a0 (hol_congr _ fun t _ => ?_)
  change U ((fun i => ![(t : ℤ), ((a : ℕ) : ℤ), b, c] (sw i)), sw.symm 0) = U (![((a : ℕ) : ℤ), (t : ℤ), b, c], 1)
  refine congrArg U (Prod.ext (funext fun i => ?_) ?_)
  · fin_cases i <;> rfl
  · rfl

/-- The traces of the even part of the kernel with charges, on the box. -/
theorem trace_num (hβ : 0 ≤ β) (a a' : ℕ) (b c : ℤ) (m : ℕ) :
    loop ((spm ![y, l, l]).prod un) (half (qp (M := ![y, l, l]) β a a' b c) fl2 1) m =
      4 * (num (bx (m+2) y l) false β (fun U => pol0 (m+2) a b c U * pol0 (m+2) a' b c U) +
        num (bx (m+2) y l) true β fun U => pol0 (m+2) a b c U * pol0 (m+2) a' b c U) := by
  refine trace_gen (M := ![y, l, l]) hβ _ _ m
    (Φ := fun U => pol0 (m+2) a b c (unwrap (L := bx (m+2) y l) U) * pol0 (m+2) a' b c (unwrap (L := bx (m+2) y l) U))
    (((pol0_meas _ _ _ _).comp unwrap_meas).mul ((pol0_meas _ _ _ _).comp unwrap_meas)) fun ω => ?_
  have e : ∀ s : ℕ, pol0 (m+2) s b c (unwrap (L := bx (m+2) y l) (glueP (n := m+1+1) (M := ![y, l, l]) ω)) =
      a0 (hol (m+2) fun t => (extF (m := m+1) ω t).2 (pl ![((s : ℕ) : ℤ), b, c])) := fun s =>
    congrArg a0 (hol_congr _ fun t ht => by
      change (ω (((t : ℕ) : ℤ) : ZMod (m+1+1))).2 (pl ![((s : ℕ) : ℤ), b, c]) = _
      rw [Int.cast_natCast, ← ext_per ω ht])
  exact congrArg₂ (fun u v : ℝ => u * v) (e a) (e a')

/-- **The trace of the kernel with two charges at the distance `T`**, by the largest eigenvalue of the odd sector. -/
theorem trace_le (hβ : 0 ≤ β) (b c : ℤ) (m n T : ℕ) (hy : y = 2*n+T+2) {q : ℝ} (hq : 0 ≤ q)
    (hT : TraceLe (spm ![m+2, l, l]) (half (ker β) flip (-1)) q) :
    loop ((spm ![y, l, l]).prod un) (half (qp (M := ![y, l, l]) β (n+1) (n+1+T) b c) fl2 1) m ≤
      8 * (q^T * loop (spm ![m+2, l, l]) (ker0 (m+2) l β) (2*n)) := by
  subst hy
  let Φ : ZField → ℝ := fun U => pol0 (m+2) (n+1) b c U * pol0 (m+2) (n+1+T) b c U
  have hΦm : Measurable Φ := (pol0_meas _ _ _ _).mul (pol0_meas _ _ _ _)
  let Ψ : ZField → ℝ := fun U => pol1 (m+2) (n+1) b c U * pol1 (m+2) (n+1+T) b c U
  have hΨm : Measurable Ψ := (pol1_meas _ _ _ _).mul (pol1_meas _ _ _ _)
  have ht : ∀ bb : Bool, num (bx (m+2) (2*n+T+2) l) bb β Φ = num (bx (2*n+T+2) (m+2) l) bb β Ψ := fun bb => by
    have h1 : (fun U => Φ (turn U)) = Ψ := funext fun U => congrArg₂ (fun u v : ℝ => u * v) (pol_turn _ _ _ _ U) (pol_turn _ _ _ _ U)
    rw [num_turn (bx (m+2) (2*n+T+2) l) bb β hΦm, h1]
    refine num_congr ?_ bb β _
    funext i; fin_cases i <;> rfl
  have hp := pair_gen (M := ![m+2, l, l]) hβ hq hT b c T n (N := 2*n+T+1) (by omega)
    (Φ := fun U => Ψ (unwrap (L := bx (2*n+T+1+1) (m+2) l) U)) (hΨm.comp unwrap_meas) (fun ω => by
      have e : ∀ s : ℕ, s < 2*n+T+1+1 → pol1 (m+2) s b c (unwrap (L := bx (2*n+T+1+1) (m+2) l)
          (glueP (n := 2*n+T+1+1) (M := ![m+2, l, l]) ω)) = wind b c (extF (m := 2*n+T+1) ω s).1 := fun s hs => by
        refine congrArg a0 (hol_congr _ fun t _ => ?_)
        change (ω (((s : ℕ) : ℤ) : ZMod (2*n+T+1+1))).1 (pl ![(t : ℤ), b, c], 0) = _
        rw [Int.cast_natCast, ← ext_per ω hs]
      refine (congrArg₂ (fun u v : ℝ => u * v) (e (n+1) (by omega)) (e (n+1+T) (by omega))).trans ?_
      change _ = wind b c (extF (m := 2*n+T+1) ω (0 + (n+1))).1 * wind b c (extF (m := 2*n+T+1) ω (T + (n+1))).1
      rw [Nat.zero_add, Nat.add_comm T (n+1)])
  have hn : |num (bx (2*n+T+2) (m+2) l) false β Ψ + num (bx (2*n+T+2) (m+2) l) true β Ψ| ≤
      2 * (q^T * loop (spm ![m+2, l, l]) (ker0 (m+2) l β) (2*n)) := hp
  rw [trace_num hβ, ht, ht]
  linarith [(abs_le.1 hn).2]
end Boxes
end OnePage
#print axioms OnePage.wloop_lw
#print axioms OnePage.loop_state
#print axioms OnePage.trace_le
