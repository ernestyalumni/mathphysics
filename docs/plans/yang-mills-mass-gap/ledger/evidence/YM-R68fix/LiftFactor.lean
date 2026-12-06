import YM.RG.Block

/-! YM-R68fix: factorization of the pinned November block density, and the lift identity on
the minimizing branch.

`edgeFactor` is the factor of one coarse edge with its bond tag summed; `siteMass` is the
product of the site-tag masses. `density_factor` writes `StepData.density` as a sum over
site-tag fields of `siteMass` times the product of edge factors: a bond tag enters only the
factor of its own edge. `density_of_minimizing` states that, when every coarse site is on the
minimizing branch (`usesMin`), the density is the product of the edge factors. On a cover,
`density_lift_pow` states that the density at a pulled-back pair is then the `degree`-th power
of the base density, where `degree` is the number of lifts of a coarse site (`fiber_card`).
No hypothesis on `usesBest` and no `Branches` hypothesis is used.

The cover machinery (`reduce`, `pullback`, `coverStep` and the lift lemmas) is adapted from
the YM-R68b review's `LiftKernel.lean`. -/

set_option autoImplicit false
noncomputable section
namespace R68fix
open YM YM.RG YM.Lattice YM.Wilson

variable {G : Gauge}

/-! ### Covers -/

/-- Coordinatewise reduction `Site m → Site n` for `n ∣ m`. -/
def reduce {m n : Side} (h : n.val ∣ m.val) : Site m →+ Site n where
  toFun x := fun i => ZMod.castHom h (ZMod n.val) (x i)
  map_zero' := by
    funext i
    show ZMod.castHom h (ZMod n.val) 0 = 0
    exact map_zero _
  map_add' x y := by
    funext i
    show ZMod.castHom h (ZMod n.val) (x i + y i)
      = ZMod.castHom h (ZMod n.val) (x i) + ZMod.castHom h (ZMod n.val) (y i)
    exact map_add _ _ _

theorem reduce_wrap {m n : Side} (h : n.val ∣ m.val) (x : Cover) :
    reduce h (wrap m x) = wrap n x := by
  funext i
  show ZMod.castHom h (ZMod n.val) ((x i : ℤ) : ZMod m.val) = ((x i : ℤ) : ZMod n.val)
  exact map_intCast _ _

theorem reduce_step {m n : Side} (h : n.val ∣ m.val) (i : Axis) :
    reduce h (step i) = step i := by
  rw [← wrap_step m i, reduce_wrap, wrap_step]

theorem reduce_surjective {m n : Side} (h : n.val ∣ m.val) : Function.Surjective (reduce h) := by
  intro y
  refine ⟨fun i => Function.surjInv (ZMod.castHom_surjective h) (y i), ?_⟩
  funext i
  exact Function.surjInv_eq (ZMod.castHom_surjective h) (y i)

/-- Pullback of a configuration along the reduction. -/
def pullback {m n : Side} (h : n.val ∣ m.val) (U : Config G n) : Config G m :=
  fun e => U (reduce h e.1, e.2)

theorem expandAt_pullback {m n : Side} (h : n.val ∣ m.val) (U : Config G n) (b : Site m) :
    expandAt b (pullback h U) = expandAt (reduce h b) U := by
  funext e
  simp only [expandAt, pullback, map_add, reduce_wrap]

theorem embed_reduce {c f c' f' : Side} (g : Ratio c f) (g' : Ratio c' f')
    (hcount : g'.count = g.count) (hc : c.val ∣ c'.val) (hf : f.val ∣ f'.val) (x : Site c') :
    reduce hf (g'.embed x) = g.embed (reduce hc x) := by
  have hx : reduce hc x = wrap c (lift x) := by rw [← reduce_wrap hc (lift x), wrap_lift]
  rw [hx, g.embed_wrap, Ratio.embed, reduce_wrap, hcount]

/-- The same patch and kernel on a cover. -/
def coverStep {c f : Side} (S : StepData c f) (c' f' : Side)
    (hsz : f'.val = c'.val * S.patch.L.val) : StepData c' f' :=
  ⟨S.patch, S.kernel, hsz⟩

/-! ### Number of lifts -/

section Degree
variable {m n : Side} (h : n.val ∣ m.val)

/-- Number of lifts of the origin. -/
def degree : ℕ := by
  classical
  exact (Finset.univ.filter fun x : Site m => reduce h x = 0).card

theorem fiber_card (y : Site n) :
    (Finset.univ.filter fun x : Site m => reduce h x = y).card = degree h := by
  classical
  unfold degree
  convert AddMonoidHom.card_fiber_eq_of_mem_range (reduce h) (reduce_surjective h y)
    ⟨0, map_zero _⟩

theorem prod_reduce (g : Site n → ℝ) :
    ∏ x : Site m, g (reduce h x) = (∏ y, g y) ^ degree h := by
  classical
  rw [Finset.prod_comp g (reduce h), Finset.image_univ_of_surjective (reduce_surjective h),
    ← Finset.prod_pow]
  refine Finset.prod_congr rfl fun y _ => ?_
  rw [fiber_card h y]

theorem prod_reduce_edge (g : Edge (Site n) → ℝ) :
    ∏ e : Edge (Site m), g (reduce h e.1, e.2) = (∏ e, g e) ^ degree h := by
  rw [Fintype.prod_prod_type, Fintype.prod_prod_type]
  exact prod_reduce h fun y => ∏ i, g (y, i)
end Degree

/-! ### Factorization of the density -/

section Factor
variable {c f : Side} (S : StepData c f)

/-- Factor of one coarse edge with its bond tag summed. -/
def edgeFactor (β : ℝ) (U : Config G f) (s : S.SitesChoice) (V : Config G c)
    (e : Edge (Site c)) : ℝ :=
  ∑ r : S.patch.Points, S.patch.predictorMass S.kernel (S.connector U s e) r *
    ((S.penaltyZ β G)⁻¹ *
      S.penaltyWeight β (V e * (S.patch.predict S.kernel (S.connector U s e) r)⁻¹))

/-- Product of the site-tag masses. -/
def siteMass (U : Config G f) (s : S.SitesChoice) : ℝ :=
  ∏ x, S.patch.frameMass S.kernel (expandAt (S.ratio.embed x) U) (s x)

/-- The density is a sum over site-tag fields of site masses times edge factors. -/
theorem density_factor (β : ℝ) (U : Config G f) (V : Config G c) :
    S.density β U V = ∑ s : S.SitesChoice, siteMass S U s * ∏ e, edgeFactor S β U s V e := by
  classical
  unfold StepData.density StepData.likelihood StepData.noise StepData.prediction
    siteMass edgeFactor
  rw [Fintype.sum_prod_type]
  refine Finset.sum_congr rfl fun s _ => ?_
  rw [Fintype.prod_sum, Finset.mul_sum]
  refine Finset.sum_congr rfl fun b _ => ?_
  rw [mul_assoc, ← Finset.prod_mul_distrib]

variable {S}

theorem frames_of_minimizing {U : Config G f}
    (hmin : ∀ x, S.patch.usesMin S.kernel (expandAt (S.ratio.embed x) U))
    (s : S.SitesChoice) (x : Site c) :
    S.frames U s x = S.patch.selected (expandAt (S.ratio.embed x) U) := by
  unfold StepData.frames Patch.frame
  rw [if_pos (hmin x)]

theorem connector_of_minimizing {U : Config G f}
    (hmin : ∀ x, S.patch.usesMin S.kernel (expandAt (S.ratio.embed x) U))
    (s s' : S.SitesChoice) (e : Edge (Site c)) : S.connector U s e = S.connector U s' e := by
  funext p
  simp only [StepData.connector, frames_of_minimizing hmin]

theorem edgeFactor_of_minimizing (β : ℝ) {U : Config G f} (V : Config G c)
    (hmin : ∀ x, S.patch.usesMin S.kernel (expandAt (S.ratio.embed x) U))
    (s s' : S.SitesChoice) (e : Edge (Site c)) :
    edgeFactor S β U s V e = edgeFactor S β U s' V e := by
  unfold edgeFactor
  rw [connector_of_minimizing hmin s s' e]

theorem siteMass_sum_of_minimizing {U : Config G f}
    (hmin : ∀ x, S.patch.usesMin S.kernel (expandAt (S.ratio.embed x) U)) :
    ∑ s, siteMass S U s = 1 := by
  classical
  unfold siteMass
  rw [← Fintype.prod_sum]
  refine Finset.prod_eq_one fun x _ => ?_
  have hh : 0 < (Fintype.card S.patch.FrameTag : ℝ) := by exact_mod_cast Fintype.card_pos
  simp only [Patch.frameMass, if_pos (hmin x), Finset.sum_const, Finset.card_univ,
    nsmul_eq_mul, mul_inv_cancel₀ hh.ne']

/-- On the minimizing branch at every coarse site the density is the product of the edge
factors, whatever the `usesBest` branch of each connector. -/
theorem density_of_minimizing (β : ℝ) {U : Config G f} (V : Config G c)
    (hmin : ∀ x, S.patch.usesMin S.kernel (expandAt (S.ratio.embed x) U))
    (s₀ : S.SitesChoice) :
    S.density β U V = ∏ e, edgeFactor S β U s₀ V e := by
  rw [density_factor]
  calc ∑ s, siteMass S U s * ∏ e, edgeFactor S β U s V e
      = ∑ s, siteMass S U s * ∏ e, edgeFactor S β U s₀ V e := by
        refine Finset.sum_congr rfl fun s _ => ?_
        rw [Finset.prod_congr rfl fun e _ => edgeFactor_of_minimizing β V hmin s s₀ e]
    _ = ∏ e, edgeFactor S β U s₀ V e := by
        rw [← Finset.sum_mul, siteMass_sum_of_minimizing hmin, one_mul]
end Factor

/-! ### The lift identity on the minimizing branch -/

section Lift
variable {c f c' f' : Side} (S : StepData c f) (hsz : f'.val = c'.val * S.patch.L.val)
  (hc : c.val ∣ c'.val) (hf : f.val ∣ f'.val)

theorem expand_lift (U : Config G f) (x : Site c') :
    expandAt ((coverStep S c' f' hsz).ratio.embed x) (pullback hf U)
      = expandAt (S.ratio.embed (reduce hc x)) U := by
  rw [expandAt_pullback, embed_reduce S.ratio (coverStep S c' f' hsz).ratio rfl hc hf]

theorem frames_lift (U : Config G f) (s : S.SitesChoice) (x : Site c') :
    (coverStep S c' f' hsz).frames (pullback hf U) (fun z => s (reduce hc z)) x
      = S.frames U s (reduce hc x) := by
  unfold StepData.frames
  rw [expand_lift S hsz hc hf U x]
  rfl

theorem connector_lift (U : Config G f) (s : S.SitesChoice) (e : Edge (Site c')) :
    (coverStep S c' f' hsz).connector (pullback hf U) (fun z => s (reduce hc z)) e
      = S.connector U s (reduce hc e.1, e.2) := by
  have h3 : reduce hc (e.1 + step e.2) = reduce hc e.1 + step e.2 := by
    rw [map_add, reduce_step]
  funext p
  simp only [StepData.connector]
  rw [frames_lift S hsz hc hf U s e.1, expand_lift S hsz hc hf U e.1,
    frames_lift S hsz hc hf U s (e.1 + step e.2), h3]
  rfl

include hc in
theorem minimizing_lift {U : Config G f}
    (hmin : ∀ x, S.patch.usesMin S.kernel (expandAt (S.ratio.embed x) U)) (x : Site c') :
    (coverStep S c' f' hsz).patch.usesMin (coverStep S c' f' hsz).kernel
      (expandAt ((coverStep S c' f' hsz).ratio.embed x) (pullback hf U)) := by
  rw [expand_lift S hsz hc hf U x]
  exact hmin _

theorem edgeFactor_lift (β : ℝ) (U : Config G f) (V : Config G c) (s : S.SitesChoice)
    (e : Edge (Site c')) :
    edgeFactor (coverStep S c' f' hsz) β (pullback hf U) (fun z => s (reduce hc z))
        (pullback hc V) e
      = edgeFactor S β U s V (reduce hc e.1, e.2) := by
  unfold edgeFactor
  rw [connector_lift S hsz hc hf U s e]
  rfl

/-- On the minimizing branch, the cover density at the pulled-back pair is the product over
cover edges of the base edge factors at the projected edges. -/
theorem density_lift_prod (β : ℝ) (U : Config G f) (V : Config G c)
    (hmin : ∀ x, S.patch.usesMin S.kernel (expandAt (S.ratio.embed x) U)) (s : S.SitesChoice) :
    (coverStep S c' f' hsz).density β (pullback hf U) (pullback hc V)
      = ∏ e : Edge (Site c'), edgeFactor S β U s V (reduce hc e.1, e.2) := by
  rw [density_of_minimizing β (pullback hc V) (minimizing_lift S hsz hc hf hmin)
      (fun z => s (reduce hc z))]
  exact Finset.prod_congr rfl fun e _ => edgeFactor_lift S hsz hc hf β U V s e

/-- Corrected lift identity: if every coarse site of `U` is on the minimizing branch, the
density of the same step on a cover, at the pulled-back pair, is the `degree`-th power of the
base density. This holds for every cover `c ∣ c'`, winding cycles included. -/
theorem density_lift_pow (β : ℝ) (U : Config G f) (V : Config G c)
    (hmin : ∀ x, S.patch.usesMin S.kernel (expandAt (S.ratio.embed x) U)) :
    (coverStep S c' f' hsz).density β (pullback hf U) (pullback hc V)
      = (S.density β U V) ^ degree hc := by
  rw [density_lift_prod S hsz hc hf β U V hmin (fun _ => (S.patch.center, 1)),
    density_of_minimizing β V hmin (fun _ => (S.patch.center, 1))]
  exact prod_reduce_edge hc _
end Lift

end R68fix

#print axioms R68fix.density_factor
#print axioms R68fix.density_of_minimizing
#print axioms R68fix.fiber_card
#print axioms R68fix.density_lift_pow
