import MeshSource

set_option autoImplicit false
noncomputable section
namespace YM.Extraction.Banks
open Function Set Filter MeasureTheory Lattice Wilson Cells Table.Pairing
open scoped Topology BigOperators Classical NNReal
variable {G : Gauge} {L : Register G} {n : ℕ} {a : Axis}

def marked (C : Family G) (v : Fin n → C.book.Token) (f : Test n) (N p : ℕ)
    (U : Config G (C.side N p)) : ℂ :=
  ∑ r : Fin n → Site (C.side N p),
    ((C.S.a N:ℂ)^(4*n) * f (Order.cells C N p r)) * ∏ i, C.seen (v i) (r i) U

/-- Before integration, the joined insertion is the conjugated reflected
source times the second source. This retains every finite normalization. -/
theorem marked_pair (C : Family G) (H : C.Makes) (f g : Table.PastTest C.book a)
    (N p : ℕ) (hw : C.sufficient N f.v) (hs : supported C f p) (U : Config G (C.side N p)) :
    marked C (tied f.v g.v a) (withOther f g) N p U =
      star (stem C f N p ((plane C N p a).pullC G U)) * stem C g N p U := by
  obtain ⟨e,he⟩ := backwards C f g (plane C N p a)
  unfold marked
  rw [← Equiv.sum_comp e, Fintype.sum_prod_type]
  simp only [stem, star_sum, Finset.sum_mul, Finset.mul_sum]
  conv_rhs => rw [Finset.sum_comm]
  apply Finset.sum_congr rfl; intro x _
  apply Finset.sum_congr rfl; intro y _
  rw [he,tester C N p f g x y hs]
  simp only [Fin.prod_univ_add, tied, Fin.append_left, Fin.append_right, Function.comp_apply]
  have ref (i : Fin f.n) := reflectedK C (x i) H (f.v i) (K := plane C N p a) (hw i) U
  change ∀ i, C.seen (C.book.reflectedToken a (f.v i)) _ U = _ at ref
  simp_rw [ref]
  simp only [base,star_prod,star_mul',star_pow,Complex.star_def,Complex.conj_ofReal,Nat.mul_add,pow_add]
  ring

def translatedTest (f : Test n) (a : Axis) (k : ℕ) : Test n := by
  let w := offsets n a (k:ℝ≥0)
  let e := Homeomorph.addRight (-w)
  refine ⟨f ∘ e, f.contDiff.comp (contDiff_id.add contDiff_const),
    f.hasCompactSupport.comp_homeomorph e, ?_⟩
  intro y hy
  rw [tsupport_comp_eq_preimage] at hy
  have h := f.tsupport_subset hy
  intro i j eq
  apply h
  change y i + (-w i) = y j + (-w j)
  simpa only [w,offsets,points_apply] using congrArg (fun z : E4 => z + (-(((k:ℝ≥0):ℝ) • basis a))) eq

lemma eventual_room (f : Test n) (a : Axis) : ∀ᶠ k : ℕ in atTop,
    ∀ x ∈ tsupport f, ∀ i, -(k:ℝ) < x i a := by
  have hi (i : Fin n) : ∀ᶠ k : ℕ in atTop, ∀ x ∈ tsupport f, -(k:ℝ) < x i a := by
    have hc : Continuous (fun x : Points n => -(x i a)) := by fun_prop
    obtain ⟨R,hR⟩ := (f.hasCompactSupport.image hc).bddAbove
    obtain ⟨k,hk⟩ := exists_nat_gt R
    filter_upwards [eventually_ge_atTop k] with m hm
    intro x hx
    have he : -(x i a) ≤ R := hR ⟨x,hx,rfl⟩
    have hkm : (k:ℝ) ≤ m := by exact_mod_cast hm
    linarith
  filter_upwards [eventually_all.mpr hi] with k h
  exact fun x hx i => h i x hx

def raised (v : Fin n → L.Token) (f : Test n) (a : Axis) (k : ℕ)
    (h : ∀ x ∈ tsupport f, ∀ i, -(k:ℝ) < x i a) : Table.PastTest L a := by
  refine ⟨n,v,translatedTest f a k,?_⟩
  intro y hy i
  let w := offsets n a (k:ℝ≥0)
  have hmem : y + (-w) ∈ tsupport f := by
    change y ∈ tsupport (f ∘ Homeomorph.addRight (-w)) at hy
    rwa [tsupport_comp_eq_preimage] at hy
  have x := h _ hmem i
  change -(k:ℝ) < y i a + (-((k:ℝ) * basis a a)) at x
  change 0 < y i a
  simp only [basis_eq,if_true,mul_one] at x
  linarith

theorem raised_is_translate (C : Family G) (v : Fin n → C.book.Token) (f : Test n) (k N p : ℕ)
    (h : ∀ x ∈ tsupport f, ∀ i, -(k:ℝ) < x i a)
    (h0 : suitable C.S p f) (h1 : suitable C.S p (translatedTest f a k))
    (U : Config G (C.side N p)) :
    stem C (raised v f a k h) N p U =
      marked C v f N p (translate (wrap (C.side N p) (timeCover C.S N k a)) U) := by
  let u := timeCover C.S N k a
  let b := wrap (C.side N p) u
  let w := offsets n a (k:ℝ≥0)
  let bAll : Fin n → Site (C.side N p) := fun _ => b
  let e := Equiv.addRight bAll
  have wo : gridOffsets C.S N n u = w := timeCover_offsets C N k n
  have within (x : Points n) (hx : f x ≠ 0) : x + gridOffsets C.S N n u ∈ Inside C.S p n := by
    rw [wo]
    apply h1
    apply subset_closure
    change f ((x+w)+(-w)) ≠ 0
    simpa using hx
  have val (r : Fin n → Site (C.side N p)) :
      weightValue C (raised v f a k h) N p (e r) = f (Order.cells C N p r) := by
    change f (Order.cells C N p (shiftSites r u) + (-w)) = _
    rw [← wo,← sub_eq_add_neg]
    exact sample_shift f r u (fun x hx => h0 (subset_closure hx)) within
  unfold stem marked
  refine (Equiv.sum_comp e (fun r => base C (raised v f a k h) N p r U)).symm.trans ?_
  apply Finset.sum_congr rfl
  intro r _
  simp only [base,val]
  congr 1
  exact Finset.prod_congr rfl fun i _ => (C.translation (r i) b (v i).2 U).symm

#print axioms marked_pair
#print axioms eventual_room
#print axioms raised_is_translate
end YM.Extraction.Banks
end
