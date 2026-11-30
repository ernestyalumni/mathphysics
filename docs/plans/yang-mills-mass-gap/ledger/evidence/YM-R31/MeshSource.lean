import GridShift
import PinnedShift

set_option autoImplicit false
noncomputable section
namespace YM.Extraction.Banks
open Function Set Filter Lattice Wilson
open scoped BigOperators Topology Classical NNReal
variable {G : Gauge} (C : Family G) {a : Axis}

def timeCover (S : Schedule) (N k : ℕ) (a : Axis) : Cover :=
  fun j => if j=a then ((k*(S.denominator N).val : ℕ):ℤ) else 0

lemma timeCover_place (N k : ℕ) :
    C.S.gridPoint N (timeCover C.S N k a) = (k:ℝ) • basis a := by
  apply PiLp.ext
  intro j
  change C.S.a N * ((timeCover C.S N k a j:ℤ):ℝ) = (k:ℝ) * basis a j
  by_cases e : j=a
  · subst j
    have hd : ((C.S.denominator N).val:ℝ) ≠ 0 := by exact_mod_cast (C.S.denominator N).property.ne'
    simp [timeCover,Schedule.a,basis_eq,hd, mul_comm]
  · simp [timeCover,e,basis_eq]

lemma timeCover_offsets (N k n : ℕ) :
    gridOffsets C.S N n (timeCover C.S N k a) = offsets n a (k:ℝ≥0) := by
  apply PiLp.ext
  intro i
  exact timeCover_place C N k

/-- Compactly supported integer physical time shifts are literal lattice
translations of the same cutoff source, at every mesh on a suitable box. -/
theorem stem_time_shift (g : Table.PastTest C.book a) (k N p : ℕ)
    (h0 : supported C g p) (h1 : supported C (forwardTest g (k:ℝ≥0)) p)
    (U : Config G (C.side N p)) :
    stem C (forwardTest g (k:ℝ≥0)) N p U =
      stem C g N p (translate (wrap (C.side N p) (timeCover C.S N k a)) U) := by
  classical
  let u := timeCover C.S N k a
  let b := wrap (C.side N p) u
  let w := offsets g.n a (k:ℝ≥0)
  let bAll : Fin g.n → Site (C.side N p) := fun _ => b
  let e := Equiv.addRight bAll
  have wo : gridOffsets C.S N g.n u = w := timeCover_offsets C N k g.n
  have within (x : Points g.n) (hx : g.f x ≠ 0) : x + gridOffsets C.S N g.n u ∈ Inside C.S p g.n := by
    rw [wo]
    apply h1
    apply subset_closure
    change g.f ((x+w)+(-w)) ≠ 0
    simpa using hx
  have val (r : Fin g.n → Site (C.side N p)) :
      weightValue C (forwardTest g (k:ℝ≥0)) N p (e r) = weightValue C g N p r := by
    change g.f (Order.cells C N p (shiftSites r u) + (-w)) = _
    rw [← wo,← sub_eq_add_neg]
    exact sample_shift g.f r u (fun x hx => h0 (subset_closure hx)) within
  unfold stem
  calc
    _ = ∑ r, base C (forwardTest g (k:ℝ≥0)) N p (e r) U :=
      (Equiv.sum_comp e (fun r => base C (forwardTest g (k:ℝ≥0)) N p r U)).symm
    _ = _ := by
      apply Finset.sum_congr rfl
      intro r _
      simp only [base,val]
      congr 1
      exact Finset.prod_congr rfl fun i _ => (C.translation (r i) b (g.v i).2 U).symm

set_option maxHeartbeats 800000 in
theorem stem_time_shift_eventually (g : Table.PastTest C.book a) (k : ℕ) (order : Order) :
    ∀ᶠ i : ℕ × ℕ in order.fuse, ∀ U : Config G (C.side i.1 i.2),
      stem C (forwardTest g (k:ℝ≥0)) i.1 i.2 U =
        stem C g i.1 i.2 (translate (wrap (C.side i.1 i.2) (timeCover C.S i.1 k a)) U) := by
  rw [Order.fused, Order.late]
  filter_upwards [order.per.cofinal.eventually (reading C.S g.f),
    order.per.cofinal.eventually (reading C.S (forwardTest g (k:ℝ≥0)).f)] with p h0 h1
  exact Eventually.of_forall fun N U => stem_time_shift C g k (order.mesh N) (order.per p) h0 h1 U

#print axioms timeCover_place
#print axioms stem_time_shift
#print axioms stem_time_shift_eventually
end YM.Extraction.Banks
end
