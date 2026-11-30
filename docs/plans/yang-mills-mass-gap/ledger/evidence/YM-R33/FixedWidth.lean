import MeshSource

set_option autoImplicit false
noncomputable section
namespace YM.Extraction.Banks
open Function Set Filter Lattice Wilson Wilson.Slab
open scoped BigOperators Topology Classical
variable {G : Gauge} (C : Family G) {a : Axis}

def finiteBand (N p d : ℕ) : Finset (Per (C.side N p)) :=
  Finset.univ.filter fun t => t.val < d*(C.S.denominator N).val

lemma upper_room (g : Table.PastTest C.book a) : ∃ d : ℕ,
    ∀ x ∈ tsupport g.f, ∀ i, x i a + 1 < (d:ℝ) := by
  have hi (i : Fin g.n) : ∀ᶠ d : ℕ in atTop, ∀ x ∈ tsupport g.f, x i a + 1 < (d:ℝ) := by
    have hc : Continuous (fun x : Points g.n => x i a + 1) := by fun_prop
    obtain ⟨R,hR⟩ := (g.f.hasCompactSupport.image hc).bddAbove
    obtain ⟨d,hd⟩ := exists_nat_gt R
    filter_upwards [eventually_ge_atTop d] with m hm
    exact fun x hx => (hR ⟨x,hx,rfl⟩).trans_lt (hd.trans_le (by exact_mod_cast hm))
  obtain ⟨d,hd⟩ := (eventually_all.mpr hi).exists
  exact ⟨d,fun x hx i => hd i x hx⟩

private lemma site_time {N p d} (x : Site (C.side N p)) (u : Cover)
    (hp : d ≤ (C.S.period p).val)
    (low : 0 < C.S.place x a + C.S.a N*(u a:ℝ))
    (high : C.S.place x a + C.S.a N*(u a:ℝ) < (d:ℝ)) :
    ((wrap (C.side N p) u + x) a).val < d*(C.S.denominator N).val := by
  let z := lift x a + u a
  have sum : C.S.place x a + C.S.a N*(u a:ℝ) = C.S.a N*(z:ℝ) := by
    change C.S.a N*(lift x a:ℝ) + _ = _
    dsimp [z]; push_cast; ring
  rw [sum] at low high
  have hz : (0:ℤ) < z := Int.cast_pos.mp (show (0:ℝ) < (z:ℝ) from (mul_pos_iff_of_pos_left (C.S.a_pos N)).mp low)
  have den : 0 < ((C.S.denominator N).val : ℝ) := by exact_mod_cast (C.S.denominator N).property
  have hh : z.toNat < d*(C.S.denominator N).val := by
    rw [Schedule.a,←div_eq_inv_mul] at high
    have H := (div_lt_iff₀ den).mp high
    have hI : z < ((d*(C.S.denominator N).val:ℕ):ℤ) := by exact_mod_cast H
    omega
  have tot : z.toNat < (C.side N p).val := hh.trans_le (Nat.mul_le_mul_right _ hp)
  have eq : (wrap (C.side N p) u + x) a = (z.toNat : Per (C.side N p)) := by
    rw [←Int.cast_natCast,Int.toNat_of_nonneg hz.le]
    change (u a : Per (C.side N p)) + x a = (z:ℤ)
    simp [z,lift,add_comm]
  rw [eq,ZMod.val_natCast_of_lt tot]
  exact hh

/-- The number of slices grows with the inverse mesh, while their physical
duration d is chosen from the smooth source and is uniform over all boxes. -/
theorem stem_fixed_width (order : Order) (g : Table.PastTest C.book a) :
    ∃ d : ℕ, ∀ᶠ i : ℕ × ℕ in order.fuse,
      supportedIn a (finiteBand C i.1 i.2 d) (stem C g i.1 i.2) := by
  obtain ⟨d,hd⟩ := upper_room C g
  refine ⟨d,?_⟩
  rw [Order.fused,Order.late]
  filter_upwards [order.per.cofinal.eventually (reading C.S g.f),
    (C.S.period_strict.tendsto_atTop.comp order.per.cofinal).eventually (eventually_ge_atTop d)] with p hfit hp
  let vol := order.per p
  have one (i : Fin g.n) : ∀ᶠ j : ℕ in atTop, ∀ r : Fin g.n → Site (C.side (order.mesh j) vol),
      weightValue C g (order.mesh j) vol r ≠ 0 →
      ∀ u ∈ (C.localSection (g.v i).1).stencil,
      ((wrap (C.side (order.mesh j) vol) u + r i) a).val < d*(C.S.denominator (order.mesh j)).val := by
    obtain ⟨margin,hpos,hl⟩ := limits_test C g vol hfit (i := i)
    have small (u : Cover) : ∀ᶠ j : ℕ in atTop, C.S.a (order.mesh j)*|(u a:ℝ)| < min margin 1 := by
      have h : Tendsto (fun j => C.S.a (order.mesh j)*|(u a:ℝ)|) atTop (𝓝 0) := by
        simpa only [zero_mul,Function.comp_apply] using ((C.S.shrinks.comp order.mesh.cofinal).mul_const |(u a:ℝ)|)
      exact h.eventually (gt_mem_nhds (lt_min hpos zero_lt_one))
    filter_upwards [eventually_all_finset (C.localSection (g.v i).1).stencil |>.mpr (fun u _ => small u)] with j hu
    intro r hr u hmem
    have lo := (hl _ (subset_closure hr)).1
    have up := hd _ (subset_closure hr) i
    have smallU := hu u hmem
    rw [← abs_of_pos (C.S.a_pos (order.mesh j)),← abs_mul,abs_lt] at smallU
    apply site_time C (r i) u hp
    · change margin ≤ C.S.place (r i) a at lo
      linarith [min_le_left margin 1,smallU.1]
    · change C.S.place (r i) a + 1 < (d:ℝ) at up
      linarith [min_le_right margin 1,smallU.2]
  filter_upwards [eventually_all.mpr one] with j hh
  intro U V agree
  apply Finset.sum_congr rfl
  intro r _
  by_cases hw : weightValue C g (order.mesh j) vol r = 0
  · simp [base,hw,vol]
  unfold base
  congr 1
  apply Finset.prod_congr rfl
  intro i _
  apply C.localO
  intro e he _
  obtain ⟨u,hu,eq⟩ := Finset.mem_image.mp he
  apply agree
  refine ⟨e.1 a,Finset.mem_filter.mpr ⟨Finset.mem_univ _,?_⟩,Or.inl rfl⟩
  rw [←eq]
  exact hh i r hw u hu

#print axioms upper_room
#print axioms stem_fixed_width
end YM.Extraction.Banks
end
