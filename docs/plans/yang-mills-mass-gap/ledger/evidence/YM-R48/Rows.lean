import Limit

set_option autoImplicit false
set_option format.width 200
noncomputable section
namespace YM.Independent.FiniteTransfer
open Filter Finset
open scoped Topology BigOperators

/-- Scalar accuracy and reflected bounds for one actual choice of regulator.
The first index of each ordered pair denotes the conjugated source. -/
structure SourceRow (ι : Type*) (μ : ι → ℂ) (G : ι → ι → Bool → ℂ)
    (B : ι → ℝ) (C : ι → ι → Bool → ℝ) (ε q : ℝ) where
  size : ℕ
  D : ι → Mat (Fin size)
  w : Fin size → ℝ
  o : Fin size
  t : ℕ
  weight : w o=1 ∧ (∀ j, 0≤w j) ∧ (∀ j, j≠o → w j^t≤q)
  p : ι → ℂ
  pair : ι → ι → Bool → ℂ
  meanNear : ∀ a, dist (p a) (μ a) < ε
  pairNear : ∀ a b s, dist (pair a b s) (G a b s) < ε
  meanErr : ∀ a, ‖D a o o-p a‖^2 ≤ ε*B a
  pairErr : ∀ a b (s : Bool), ‖groundPair w o (if s then 2*t else 0) (D a) (D b)-pair a b s‖^2 ≤ ε*C a b s

theorem limit_from_rows {ι : Type*} [Fintype ι] (μ : ι → ℂ) (G : ι → ι → Bool → ℂ)
    (B : ι → ℝ) (C : ι → ι → Bool → ℝ) (q : ℝ)
    (rows : ∀ ε : ℝ, 0<ε → ε≤1 → Nonempty (SourceRow ι μ G B C ε q)) (c : ι → ℂ) :
    let A := ∑ a, c a*μ a
    let H := fun s => ∑ a,∑ b, star (c a)*c b*G a b s
    (H true).re-‖A‖^2 ≤ q^2*((H false).re-‖A‖^2) := by
  let eps := fun m : ℕ => 1/((m:ℝ)+1)
  have pos (m : ℕ) : 0<eps m := by dsimp [eps]; positivity
  have small (m : ℕ) : eps m≤1 := by dsimp [eps]; exact (div_le_one (by positivity)).mpr (by linarith [(show 0≤(m:ℝ) by positivity)])
  let row (m : ℕ) := (rows (eps m) (pos m) (small m)).some
  have van : Tendsto eps atTop (𝓝 0) := tendsto_one_div_add_atTop_nhds_zero_nat
  have near (p : ℕ → ℂ) (x : ℂ) (h : ∀ m, dist (p m) x < eps m) : Tendsto p atTop (𝓝 x) := by
    apply Metric.tendsto_nhds.mpr
    intro δ hd
    filter_upwards [(tendsto_order.mp van).2 _ hd] with m hm
    exact (h m).trans hm
  have mctl (a : ι) : VarianceControl atTop eps (fun m => (row m).D a (row m).o (row m).o) (μ a) :=
    ⟨fun m => (row m).p a,B a,near _ _ (fun m => (row m).meanNear a),Eventually.of_forall fun m => (row m).meanErr a⟩
  have pctl (a b : ι) (s : Bool) : VarianceControl atTop eps
      (fun m => groundPair (row m).w (row m).o (if s then 2*(row m).t else 0) ((row m).D a) ((row m).D b)) (G a b s) :=
    ⟨fun m => (row m).pair a b s,C a b s,near _ _ (fun m => (row m).pairNear a b s),Eventually.of_forall fun m => (row m).pairErr a b s⟩
  exact joint_limit_gap (fun m => (row m).size) (fun m => (row m).D) (fun m => (row m).w)
    (fun m => (row m).o) (fun m => (row m).t) q eps van (Eventually.of_forall fun m => (row m).weight)
    μ (fun a b => G a b false) (fun a b => G a b true) mctl
    (fun a b => pctl a b false) (fun a b => pctl a b true) c

#print axioms limit_from_rows
end YM.Independent.FiniteTransfer
end
