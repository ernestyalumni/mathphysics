import YM.RG.Block

/-! YM-R68b review: the pinned November step on a pulled-back fine field.

`reduce` reduces coordinates from a period `m` to a divisor `n`; `pullback` composes a
configuration with it; `coverStep` is the same patch and kernel on the larger torus. The
theorems state that the expansion read by every site-local quantity of `StepData`, and hence
the frames, connectors and predictions at a lifted site or edge, equal those at its projection
when the tags agree. `selected_congr` states that the selected minimizing frame depends on the
configuration only through its score function, without the uniqueness hypothesis. -/

set_option autoImplicit false
noncomputable section
namespace R68bReview
open YM YM.RG YM.Lattice YM.Wilson

variable {G : Gauge}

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

section
variable {c f c' f' : Side} (S : StepData c f) (hsz : f'.val = c'.val * S.patch.L.val)
  (hc : c.val ∣ c'.val) (hf : f.val ∣ f'.val) (U : Config G f)

/-- Two lifts of a coarse site read the same expanded configuration as its projection. -/
theorem expand_lift (x : Site c') :
    expandAt ((coverStep S c' f' hsz).ratio.embed x) (pullback hf U)
      = expandAt (S.ratio.embed (reduce hc x)) U := by
  rw [expandAt_pullback, embed_reduce S.ratio (coverStep S c' f' hsz).ratio rfl hc hf]

theorem frames_lift (t' : (coverStep S c' f' hsz).SitesChoice) (t : S.SitesChoice) (x : Site c')
    (ht : t' x = t (reduce hc x)) :
    (coverStep S c' f' hsz).frames (pullback hf U) t' x = S.frames U t (reduce hc x) := by
  unfold StepData.frames
  rw [expand_lift S hsz hc hf U x, ht]
  rfl

theorem connector_lift (t' : (coverStep S c' f' hsz).SitesChoice) (t : S.SitesChoice)
    (e : Edge (Site c')) (h1 : t' e.1 = t (reduce hc e.1))
    (h2 : t' (e.1 + step e.2) = t (reduce hc e.1 + step e.2)) :
    (coverStep S c' f' hsz).connector (pullback hf U) t' e
      = S.connector U t (reduce hc e.1, e.2) := by
  have h3 : reduce hc (e.1 + step e.2) = reduce hc e.1 + step e.2 := by
    rw [map_add, reduce_step]
  funext p
  simp only [StepData.connector]
  rw [frames_lift S hsz hc hf U t' t e.1 h1, expand_lift S hsz hc hf U e.1,
    frames_lift S hsz hc hf U t' t (e.1 + step e.2) (by rw [h2, h3]), h3]
  rfl

theorem prediction_lift (t' : (coverStep S c' f' hsz).Choices) (t : S.Choices)
    (e : Edge (Site c')) (h1 : t'.1 e.1 = t.1 (reduce hc e.1))
    (h2 : t'.1 (e.1 + step e.2) = t.1 (reduce hc e.1 + step e.2))
    (hb : t'.2 e = t.2 (reduce hc e.1, e.2)) :
    (coverStep S c' f' hsz).prediction (pullback hf U) t' e
      = S.prediction U t (reduce hc e.1, e.2) := by
  simp only [StepData.prediction]
  rw [connector_lift S hsz hc hf U t'.1 t.1 e h1 h2, hb]
  rfl

/-- The site-tag mass at a lift is the site-tag mass at its projection. -/
theorem frameMass_lift (x : Site c') (r : S.patch.FrameTag) :
    S.patch.frameMass S.kernel
        (expandAt ((coverStep S c' f' hsz).ratio.embed x) (pullback hf U)) r
      = S.patch.frameMass S.kernel (expandAt (S.ratio.embed (reduce hc x)) U) r := by
  rw [expand_lift S hsz hc hf U x]
end

theorem choose_congr {α : Sort _} {p q : α → Prop} (hp : ∃ a, p a) (hq : ∃ a, q a)
    (h : p = q) : hp.choose = hq.choose := by
  subst h; rfl

/-- The selected frame is a function of the score: no uniqueness hypothesis is used. -/
theorem selected_congr (P : Patch) (U U' : CoverConfig G)
    (h : ∀ fr : P.Frame G, P.score U fr = P.score U' fr) : P.selected U = P.selected U' := by
  have hm : P.minimizing U = P.minimizing U' := by
    funext fr
    simp only [Patch.minimizing, h]
  exact choose_congr (P.min_exists U) (P.min_exists U') hm

/-- The selected bond element is a function of the bond cost. -/
theorem best_congr (P : Patch) (Y Y' : P.Connector G)
    (h : ∀ u : G.El, P.bondCost Y u = P.bondCost Y' u) : P.best Y = P.best Y' := by
  have hm : (fun u => ∀ v, P.bondCost Y u ≤ P.bondCost Y v)
      = (fun u => ∀ v, P.bondCost Y' u ≤ P.bondCost Y' v) := by
    funext u
    simp only [h]
  exact choose_congr (P.bond_min Y) (P.bond_min Y') hm

end R68bReview

#print axioms R68bReview.expand_lift
#print axioms R68bReview.frames_lift
#print axioms R68bReview.connector_lift
#print axioms R68bReview.prediction_lift
#print axioms R68bReview.frameMass_lift
#print axioms R68bReview.selected_congr
#print axioms R68bReview.best_congr
