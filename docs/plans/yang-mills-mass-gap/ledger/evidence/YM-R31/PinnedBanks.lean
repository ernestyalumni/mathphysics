import WilsonGluing
import YM.Extraction.Pairs

set_option autoImplicit false
noncomputable section
namespace YM.Extraction.Banks
open Function Set Filter MeasureTheory Lattice Wilson Cells Table.Pairing Wilson.Slab
open scoped Topology BigOperators Classical
variable {G : Gauge} {n : Side}

def halfBank (P : Cut n) : Finset (Per n) :=
  Finset.univ.filter fun t => (t-P.baseLine).val < P.half.val

lemma reflected_beyond (P : Cut n) (hk : P.kind = .site) {x : Site n} (hx : x ∈ P.sector) :
    (P.reflect x) P.pos ∈ (halfBank P)ᶜ := by
  have h : 0 < (x P.pos-P.baseLine).val ∧ (x P.pos-P.baseLine).val < P.half.val := by
    simpa [Cut.sector,Cut.distance,hk,Kind.Strict] using hx
  have nz : x P.pos-P.baseLine ≠ 0 := by intro e; rw [e] at h; simpa using h.1
  letI : NeZero (x P.pos-P.baseLine) := ⟨nz⟩
  have eqn : P.reflect x P.pos-P.baseLine = -(x P.pos-P.baseLine) := by
    rw [P.reflect_here,hk]; simp [Kind.shift]; ring
  simp only [Finset.mem_compl,halfBank,Finset.mem_filter,Finset.mem_univ,true_and,eqn,
    ZMod.val_neg_of_ne_zero,not_lt]
  have even := P.even
  omega

lemma support_left (P : Cut n) {f : Config G n → ℂ} (hf : Interior P.sector f) :
    supportedIn P.pos (halfBank P) f := by
  intro U V agree
  apply hf.localSites
  intro e h _
  exact agree e ⟨e.1 P.pos,Finset.mem_filter.mpr ⟨Finset.mem_univ _,Kind.strict_lt h⟩,Or.inl rfl⟩

lemma support_reflected (P : Cut n) (hk : P.kind = .site) {f : Config G n → ℂ} (hf : Interior P.sector f) :
    supportedIn P.pos (halfBank P)ᶜ (fun U => star (f (P.pullC G U))) := by
  let K := {x : Site n | x P.pos ∈ (halfBank P)ᶜ}
  have hm : MapsTo (affine P.flip P.slide) P.sector K := fun _ hx => reflected_beyond P hk hx
  have hs := (hf.unchanged P.flip P.slide hm).real
  intro U V agree
  apply hs.localSites
  intro e h _
  exact agree e ⟨e.1 P.pos,h,Or.inl rfl⟩

variable (C : Family G) {a : Axis}

def bankPair (Q V : Table.PastTest C.book a) (N p : ℕ) : ℂ :=
  let P := plane C N p a
  let w := halfBank P
  let F := stem C V N p
  let H := fun U => star (stem C Q N p (P.pullC G U))
  (partition G (C.side N p) (C.beta N p) : ℂ)⁻¹ *
    ∫ s, (∫ l, conditionalLeft a w (weightedSource (C.beta N p) a w F) s l ∂linkHaar G _) *
          (∫ r, conditionalRight a w (weightedSource (C.beta N p) a wᶜ H) s r ∂linkHaar G _) ∂linkHaar G _

/-- Original bank test, coefficient normalization, reflection pullback and Wilson
coupling, on exactly the pinned ordered extraction of the finite lattice family. -/
theorem smears_as_banks (H : C.Makes) (f : Order) (Q V : Table.PastTest C.book a) :
    ∀ᶠ i in f.fuse, Order.smears C i.1 i.2 (tied Q.v V.v a) (withOther Q V) =
      bankPair C Q V i.1 i.2 := by
  have supp : ∀ᶠ i : ℕ × ℕ in f.fuse, supported C Q i.2 := by
    rw [Order.fused,Order.late]
    filter_upwards [f.per.cofinal.eventually (reading C.S Q.f)] with p hp
    exact Eventually.of_forall fun _ => hp
  filter_upwards [kept C H f Q,kept C H f V,Order.witnesses (C := C) Q.v f,supp] with i hQ hV hw hp
  rw [at_cut C Q V hw hp H]
  let P := plane C i.1 i.2 a
  have cont (W : Table.PastTest C.book a) : Continuous (stem C W i.1 i.2) :=
    continuous_finsetSum _ fun r _ => elementary C W r
  exact wilson_glued_moment (C.beta i.1 i.2) a (halfBank P) _ _ (cont V)
    (((cont Q).comp (continuous_pull _ _)).star)
    (support_left P hV) (support_reflected P rfl hQ)

/-- The two conditional bank integrals converge to the pinned mixed table's actual
smooth zero-heat Gram entry along its specified ordered mesh/volume filter. -/
theorem bankPair_limit (H : C.Makes) (f : Order) (S : Table C.book) (order : f.Ordered C S)
    (sym : S.Symmetric) (sm : S.Smooth) (Q V : Table.PastTest C.book a) :
    Tendsto (fun i : ℕ × ℕ => bankPair C Q V i.1 i.2) f.fuse (𝓝 (∫ z, S.smeared a Q V z)) := by
  have h := Order.along (order.reads _ (tied Q.v V.v a) (withOther Q V))
  rw [at_integral S sym sm Q V] at h
  exact h.congr' (smears_as_banks C H f Q V)

#print axioms bankPair_limit
#print axioms reflected_beyond
#print axioms support_left
#print axioms support_reflected
#print axioms smears_as_banks
end YM.Extraction.Banks
end
