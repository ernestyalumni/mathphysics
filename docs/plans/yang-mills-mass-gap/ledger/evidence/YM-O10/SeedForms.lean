import WilsonSeedBand

/-!
# The seed and the period hypothesis along a sequence of volumes

`SeedAtScale` and `DyadicPeriods` are stated for an extraction order, that is, for a sequence of
cutoffs together with a sequence of volumes. The existence proof chooses both subsequences
internally and exposes only the volumes. The two premises below refer to a sequence of volume
indices alone. The seed is required frequently in the volume and, at each such volume, for all
sufficiently fine cutoffs; in this form it passes to every subsequence of cutoffs.
-/
set_option autoImplicit false
noncomputable section
namespace YM.GraphWilson
open Set Function Filter Lattice Slice YMFormal Extraction Extraction.Banks
open scoped Topology BigOperators Classical
variable {G : Gauge}

/-- The short-side seed at physical length `L` along the volume indices `v`: frequently in the
volume, and then for all sufficiently fine cutoffs, the coupling is nonnegative and the short-side
cost of the box of `L` physical units is at most `1/45` in every direction. -/
def SeedAlong (C : Family G) (v : ℕ → ℕ) (L : ℕ) : Prop :=
  ∃ᶠ k : ℕ in atTop, ∀ᶠ N : ℕ in atTop,
    0≤C.beta N (v k) ∧
      ∀ a,shortCost (logBox G (C.beta N (v k))) (L*(C.S.denominator N).val) a≤1/45

/-- The periods along the volume indices `v` are eventually `2·2^j·L` with `j → ∞`. -/
def DyadicAlong (C : Family G) (v : ℕ → ℕ) (L : ℕ) : Prop :=
  ∃ j : ℕ → ℕ, Tendsto j atTop atTop ∧
    ∀ᶠ k : ℕ in atTop, (C.S.period (v k)).val=2*2^(j k)*L

theorem DyadicAlong.periods {C : Family G} {f : Extraction.Order} {v : ℕ → ℕ} {L : ℕ}
    (hf : f.per.choose=v) (h : DyadicAlong C v L) : DyadicPeriods C f L := by
  subst hf
  exact h

theorem SeedAlong.seed {C : Family G} {f : Extraction.Order} {v : ℕ → ℕ} {L : ℕ}
    (hf : f.per.choose=v) (h : SeedAlong C v L) : SeedAtScale C f L := by
  subst hf
  intro never
  change ∀ᶠ i : ℕ × ℕ in Filter.map _ (atTop.curry atTop), _ at never
  rw [Filter.eventually_map,Filter.eventually_curry_iff] at never
  apply h
  filter_upwards [never] with k hk
  intro fine
  obtain ⟨m,hm,bad⟩ := ((f.mesh.cofinal.eventually fine).and hk).exists
  exact bad hm

/-- A seed that holds for all large volumes and all fine cutoffs holds along every subsequence
of volumes. -/
theorem SeedAlong.of_eventually {C : Family G} {p : ℕ → ℕ} {L : ℕ}
    (h : ∀ᶠ k : ℕ in atTop, ∀ᶠ N : ℕ in atTop,
      0≤C.beta N (p k) ∧
        ∀ a,shortCost (logBox G (C.beta N (p k))) (L*(C.S.denominator N).val) a≤1/45)
    {s : ℕ → ℕ} (hs : StrictMono s) : SeedAlong C (p ∘ s) L :=
  (hs.tendsto_atTop.eventually h).frequently

/-- If every period along `p` has the form `2·2^j·L`, then the periods along every subsequence of
`p` are dyadic with exponents tending to infinity. -/
theorem DyadicAlong.of_forall {C : Family G} {p : ℕ → ℕ} (hp : StrictMono p) {L : ℕ}
    (h : ∀ k, ∃ j : ℕ, (C.S.period (p k)).val=2*2^j*L)
    {s : ℕ → ℕ} (hs : StrictMono s) : DyadicAlong C (p ∘ s) L := by
  choose j hj using h
  refine ⟨j ∘ s,?_,Eventually.of_forall fun k => hj (s k)⟩
  have mono : StrictMono fun k => (C.S.period (p (s k))).val :=
    C.S.period_strict.comp (hp.comp hs)
  refine tendsto_atTop_atTop.2 fun B => ?_
  obtain ⟨K,hK⟩ := (tendsto_atTop_atTop.1 mono.tendsto_atTop) (2*2^B*L+1)
  refine ⟨K,fun k hk => ?_⟩
  have big : 2*2^B*L+1≤(C.S.period (p (s k))).val := hK k hk
  rw [hj (s k)] at big
  by_contra small
  have le : j (s k)≤B := Nat.le_of_lt (Nat.lt_of_not_le small)
  have : 2*2^(j (s k))*L≤2*2^B*L :=
    Nat.mul_le_mul_right L (Nat.mul_le_mul_left 2 (Nat.pow_le_pow_right (by norm_num) le))
  exact absurd big (not_le.mpr (Nat.lt_add_one_of_le this))

#print axioms DyadicAlong.periods
#print axioms SeedAlong.seed
#print axioms SeedAlong.of_eventually
#print axioms DyadicAlong.of_forall
end YM.GraphWilson
end
