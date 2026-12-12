import ShortMoment

/-! One spatial function per regulator and word, chosen before
the index, the tolerance, and the regulator used in the estimate. -/
set_option autoImplicit false
set_option maxHeartbeats 2300000
noncomputable section
namespace YMR147
open Filter YM YMR134S YMR142
open scoped Topology

variable {Γ : Type*} {F : Filter Γ} {H : Gauge} {β : Γ → ℝ}
    {n m M : Γ → ℕ} {L : ℕ} {X : ℕ → ℝ} {B : ℝ}

def markedPair {N : ℕ} (b : ℝ) (f : Test H N) (m j : ℕ) : ℝ :=
  longPair b (f.mark b) 1 (2*(j*m))

def jump {N : ℕ} (b : ℝ) (f : Test H N) (m j : ℕ) : ℝ :=
  markedPair b f m j - markedPair b f m (j+1)

theorem scales_fit (scale : SeparatedScales F m n) (j : ℕ) :
    ∀ᶠ r in F, 2 ≤ n r ∧
      Room (m r) (n r) j 1 (2*(j*m r)) (2*((j+1)*m r)) := by
  let a := 2*(j+1)+3
  filter_upwards [scale.1.eventually (eventually_ge_atTop 1),
    scale.2.eventually (eventually_ge_atTop (a:ℝ))] with r h g
  have pos : 0 < (m r : ℝ) := by exact_mod_cast (show 0 < m r by omega)
  have big : a*m r ≤ n r := by exact_mod_cast (le_div_iff₀ pos).mp g
  unfold a at big
  rw [Nat.add_mul, Nat.mul_assoc] at big
  have eq : (j+1)*m r = j*m r + m r := by ring
  exact ⟨by omega, rfl, by omega, by omega, by omega, by omega⟩

/-- The same family supplies all delays and the half-period second moment.
One-sided bounds on the differences suffice. -/
structure Fixed (F : Filter Γ) (β : Γ → ℝ) (n M : Γ → ℕ) (L : ℕ)
    (f : (r : Γ) → Test H (n r)) (X : ℕ → ℝ) (B : ℝ) : Prop where
  moment : ∀ᶠ r in F, second (β r) (f r) ≤ B
  late : ∃ᶠ j in atTop, ∀ e : ℝ, 0 < e →
    ∀ᶠ r in F, X j ≤ jump (β r) (f r) (L*M r) j + e

variable {f : (r : Γ) → Test H (n r)}

theorem fixed_ordinary (scale : SeparatedScales F (fun r => L*M r) n)
    (hb : ∀ᶠ r in F, 0 ≤ β r) (data : Fixed F β n M L f X B) :
    Ordinary F H β n M L X B := by
  refine data.late.mono ?_
  intro j ok e hp
  filter_upwards [scales_fit scale j,hb,data.moment,ok e hp] with r h g z y
  refine ⟨1,(f r).mark (β r),h.2,y,?_⟩
  rw [short_second h.1 g]
  exact z

theorem fixed_of_tendsto (moment : ∀ᶠ r in F, second (β r) (f r) ≤ B)
    (late : ∃ᶠ j in atTop, Tendsto (fun r => jump (β r) (f r) (L*M r) j) F (𝓝 (X j))) :
    Fixed F β n M L f X B := by
  refine ⟨moment,late.mono ?_⟩
  intro j lim e hp
  filter_upwards [lim.eventually (lt_mem_nhds (show X j - e < X j by linarith))] with r g
  exact (sub_lt_iff_lt_add.mp g).le

#print axioms scales_fit
#print axioms fixed_ordinary
#print axioms fixed_of_tendsto
end YMR147
end
