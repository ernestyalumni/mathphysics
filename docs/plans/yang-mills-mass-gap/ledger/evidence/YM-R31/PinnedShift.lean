import PinnedBanks
import Mathlib.MeasureTheory.Group.Integral

set_option autoImplicit false
noncomputable section
namespace YM.Extraction.Banks
open Function Set Filter MeasureTheory Lattice Wilson Cells Table.Pairing Word
open scoped Topology BigOperators Classical NNReal
variable {G : Gauge} {L : Register G} {n : ℕ} {a : Axis}

def offsets (n : ℕ) (a : Axis) (t : ℝ≥0) : Points n := points fun _ => (t:ℝ) • basis a

/-- Translate the entire test by one physical time, preserving its smooth
compact support, distinctness of points and strict positive times. -/
def forwardTest (g : Table.PastTest L a) (t : ℝ≥0) : Table.PastTest L a := by
  let u := offsets g.n a t
  let T := Homeomorph.addRight (-u)
  have support : tsupport (g.f ∘ T) = T ⁻¹' tsupport g.f := tsupport_comp_eq_preimage _ _
  refine ⟨g.n,g.v,⟨g.f ∘ T,?_,g.f.hasCompactSupport.comp_homeomorph T,?_⟩,?_⟩
  · exact g.f.contDiff.comp (contDiff_id.add contDiff_const)
  · intro y hy
    rw [support] at hy
    have h := g.f.tsupport_subset hy
    intro i j eq
    apply h
    change y i + (-u i) = y j + (-u j)
    simpa only [u,offsets,points_apply] using congrArg (fun w : E4 => w + (-((t:ℝ) • basis a))) eq
  · intro y hy
    have hmem : T y ∈ tsupport g.f := by
      change y ∈ tsupport (g.f ∘ T) at hy
      rwa [support] at hy
    intro i
    have h := g.past _ hmem i
    change 0 < y i a + (-((t:ℝ) * basis a a)) at h
    simp only [basis_eq,if_true,mul_one] at h
    change 0 < y i a
    exact lt_of_lt_of_le h (add_le_of_nonpos_right (neg_nonpos.mpr (show 0 ≤ (t:ℝ) from t.property)))

lemma realize_forward {m : ℕ} (w : Fin m → L.Token) (y : Points m) (t : ℝ≥0) :
    realize w (y+offsets m a t) = carry (realize w y) ((t:ℝ) • basis a) := by
  simp only [realize,carry,List.map_ofFn]
  rfl

/-- Product Lebesgue translation changes variables in only the second test;
the complex coefficient at the old coordinates is retained. -/
lemma shifted_pair (S : Table L) (f g : Table.PastTest L a) (t : ℝ≥0) :
    (∫ z, S.smeared a f (forwardTest g t) z) =
    ∫ z : Points f.n × Points g.n, star (f.f z.1) * g.f z.2 *
      S.gram a (realize f.v z.1) (carry (realize g.v z.2) ((t:ℝ) • basis a)) := by
  let u := offsets g.n a t
  let shift : Points f.n × Points g.n := (0,u)
  letI : (volume : Measure (Points f.n × Points g.n)).IsAddRightInvariant := by
    rw [Measure.volume_eq_prod]
    exact Measure.prod.instIsAddRightInvariant (μ := (volume : Measure (Points f.n))) (ν := (volume : Measure (Points g.n)))
  have h := integral_add_right_eq_self (μ := (volume : Measure (Points f.n × Points g.n)))
    (S.smeared a f (forwardTest g t)) shift
  refine h.symm.trans ?_
  apply integral_congr_ae
  filter_upwards with z
  change star (f.f (z.1+0)) * g.f ((z.2+u)+(-u)) *
    S.gram a (realize f.v (z.1+0)) (realize g.v (z.2+u)) = _
  simp only [add_zero,add_neg_cancel_right]
  rw [realize_forward]

theorem shifted_bank_limit (C : Family G) (H : C.Makes) (order : Order) (S : Table C.book)
    (h : order.Ordered C S) (sym : S.Symmetric) (sm : S.Smooth)
    (f g : Table.PastTest C.book a) (t : ℝ≥0) :
    Tendsto (fun i : ℕ × ℕ => bankPair C f (forwardTest g t) i.1 i.2) order.fuse
      (𝓝 (∫ z : Points f.n × Points g.n, star (f.f z.1) * g.f z.2 *
        S.gram a (realize f.v z.1) (carry (realize g.v z.2) ((t:ℝ) • basis a)))) := by
  rw [← shifted_pair S f g t]
  exact bankPair_limit C H order S h sym sm f (forwardTest g t)

#print axioms realize_forward
#print axioms shifted_pair
#print axioms shifted_bank_limit
end YM.Extraction.Banks
end
