import StringTension
/-!
# YM-R110sd: what the statement and the proof of the string tension depend on

The tools are those of `AuditCone.lean` (YM-R110xi).  For a list of root constants they collect every constant that the roots depend on: the
*statement cone* goes through types, values of definitions and constructors, but not through the proofs of theorems; the *proof cone* goes
through the proofs too.

**Predictions, written down before the first run.**

1. `OnePage.TheoremStringTension` (statement): axioms `propext`, `Classical.choice`, `Quot.sound` only; **0** constants of the November source;
   no opaque constant outside Lean and Mathlib.  The constants of our own files in it come from `Box`, `OnePage`, `InfinitePage`, `PiPage`,
   `CirclesPage`, `TensionPage` only.  Their list is what a person has to read.
2. `YMR110sd.string_tension_holds` (proof): the same three axioms; no opaque constant outside Lean and Mathlib; more constants of the source than
   `final_onepage` had (50,281 in 2,951 modules for the existence of the histories), because Proposition (M) uses the recursion of the source near
   a real history as well.
3. The definitions that `source.diff` changes occur in the proof as in the release (`YM.Gauge.Simple` and the four others), and none of them in the
   statement.
4. `trivial_controls`: the statement has content.  From it alone follow, without anything about gauge theory, that a spectrum exists on every circle
   `y ≥ 6 l` in both sectors and that the quotient of the two largest eigenvalues is different from 1 for long circles.
-/
set_option autoImplicit false
open Lean Elab Command

namespace YMTensionAudit

/-- The definitions that `source.diff` changes (a definition, a structure, or a definition that fills the new field). -/
def changedDecls : List Name := [`YM.Gauge.Simple, `YM.RG.Supply.Wait, `YM.Push.Corrected.Zone.Coverage.seats,
  `YM.Push.PriceCompiler.joinWait, `YM.Push.PriceCompiler.cushion]

/-- The theorems whose statement `source.diff` changes, and the theorems that it adds. -/
def changedThms : List Name := [`YM.Gauge.Simple.ideals, `YM.Gauge.invariant_scalar, `YM.StressFlux.bilinear_real,
  `YM.Gauge.groupSimple_adjoint_ad, `YM.Gauge.Simple.ideals_of_brackets, `YM.Gauge.minusKilling_group]

/-- The theorems that `source.diff` removes. -/
def removedThms : List Name := [`YM.Progress.Joint.Over.clear, `YM.Progress.Joint.Package.receive,
  `YM.Further.IterationRecipe.issue]

/-- The 18 modules that `source.diff` changes. -/
def changedMods : List Name := [
  `YangMills.WilsonProof.NativeSupport.YM.Extra.WEAK_SCALING_ACTLAW.Color,
  `YM.AnalyticBridge.VERIFIED_RESET_STEP.Projection,
  `YM.Further.ITERATION_RECIPE_PRODUCER.Menu,
  `YM.Gauge.Casimir,
  `YM.Gauge.Lie,
  `YM.Next.MAXWELL.Simple,
  `YM.Next.RANK.Voucher,
  `YM.Next.STATIONARY.Films.LeadingRay,
  `YM.Next.STATIONARY.Joint.OnShell,
  `YM.Price.Intent,
  `YM.Progress.JOINT_CALENDAR.Delivery,
  `YM.Progress.JOINT_CALENDAR.Period,
  `YM.Push.CORRECTED_COLUMNS.Stretch,
  `YM.Push.FINITE_DETECTION.NoLinear,
  `YM.Push.LOOP_COEFFICIENT.Color,
  `YM.Push.PRICE_COMPILER.Post,
  `YM.Push.STRESS_FLUX.Color,
  `YM.UVNext.FREE_STRESS_CERTIFICATE.Color]

/-- The constants below `roots`. -/
def cone (env : Environment) (roots : Array Name) (proofs : Bool) : NameSet := Id.run do
  let mut todo := roots
  let mut seen : NameSet := {}
  while !todo.isEmpty do
    let c := todo.back!
    todo := todo.pop
    if seen.contains c then continue
    seen := seen.insert c
    if let some info := env.find? c then
      let mut used := info.type.getUsedConstants
      match info with
      | .defnInfo d => used := used ++ d.value.getUsedConstants
      | .thmInfo t => if proofs then used := used ++ t.value.getUsedConstants
      | .opaqueInfo o => if proofs then used := used ++ o.value.getUsedConstants
      | .inductInfo i => used := used ++ i.ctors.toArray
      | .ctorInfo k => used := used.push k.induct
      | .recInfo r =>
        used := used ++ r.all.toArray
        for rule in r.rules do
          used := used ++ rule.rhs.getUsedConstants
      | _ => pure ()
      for u in used do
        if !seen.contains u then todo := todo.push u
  return seen

def modOf (env : Environment) (n : Name) : Name :=
  match env.getModuleIdxFor? n with
  | some i => env.header.moduleNames[i.toNat]!
  | none => `thisFile

def isSource (m : Name) : Bool :=
  let r := m.getRoot
  r == `YM || r == `YangMills || r == `Comparators || r == `Solution

def sortNames (a : Array Name) : Array Name := a.qsort fun x y => x.toString < y.toString

/-- Is `m` one of our own files (neither the source nor Lean, Mathlib and their packages)? -/
def isOwn (m : Name) : Bool :=
  let r := m.getRoot
  !(isSource m || r == `Mathlib || r == `Init || r == `Std || r == `Lean || r == `Batteries || r == `Aesop || r == `Qq || r == `Plausible ||
    r == `ProofWidgets || r == `ImportGraph || r == `LeanSearchClient)

def report (env : Environment) (label : String) (roots : Array Name) (proofs : Bool) : MessageData := Id.run do
  let s := cone env roots proofs
  let mut total : Nat := 0
  let mut nSrc : Nat := 0
  let mut nOwn : Nat := 0
  let mut axioms : Array Name := #[]
  let mut opaques : Nat := 0
  let mut badOpaques : Array Name := #[]
  let mut hitDecls : Array Name := #[]
  let mut hitThms : Array Name := #[]
  let mut srcMods : NameSet := {}
  let mut ownMods : NameSet := {}
  let mut own : Array Name := #[]
  for n in s do
    total := total + 1
    let m := modOf env n
    if isSource m then
      nSrc := nSrc + 1
      srcMods := srcMods.insert m
    if isOwn m then
      nOwn := nOwn + 1
      ownMods := ownMods.insert m
      own := own.push n
    if changedDecls.contains n then hitDecls := hitDecls.push n
    if changedThms.contains n then hitThms := hitThms.push n
    match env.find? n with
    | some (.axiomInfo _) => axioms := axioms.push n
    | some (.opaqueInfo _) =>
      opaques := opaques + 1
      if isSource m || isOwn m then badOpaques := badOpaques.push n
    | _ => pure ()
  let mut nMods : Nat := 0
  for _ in srcMods do nMods := nMods + 1
  let mut oMods : Array Name := #[]
  for m in ownMods do oMods := oMods.push m
  let list := if proofs then m!"" else m!"\n  constants of our own files: {sortNames own}"
  return m!"{label}\n  constants: {total}; from the source: {nSrc}, in {nMods} of its modules; from our own files: {nOwn}\n  axioms: {sortNames axioms}\n  opaque constants: {opaques}; of the source or of our own files: {sortNames badOpaques}\n  changed declarations of the source: {sortNames hitDecls}; changed theorems: {sortNames hitThms}\n  our own files: {oMods.size}: {sortNames oMods}{list}"

elab "#tension_audit" : command => do
  let env ← getEnv
  logInfo (report env "STATEMENT of OnePage.TheoremStringTension" #[`OnePage.TheoremStringTension] false)
  logInfo (report env "PROOF of YMR110sd.string_tension_holds" #[`YMR110sd.string_tension_holds] true)

/-- **The statement is not empty.**  Only the page is used: on every lattice of the sequence, on every circle `y ≥ 6 l` and in both sectors a
spectrum exists; and from the depth `m` on the two largest eigenvalues differ on all long circles. -/
theorem trivial_controls (h : OnePage.TheoremStringTension) (β₀ : ℝ) :
    ∃ (l : ℕ) (β : ℝ), β₀ ≤ β ∧ 100 ≤ l ∧
      (∀ (ε : ℝ), (ε = 1 ∨ ε = -1) → ∀ y : ℕ, 6 * l ≤ y → ∃ (ι : Type) (a : ι → ℝ) (t : ι), OnePage.Reads (OnePage.Abox l ε β) y a t) ∧
      ∃ y₀ : ℕ, ∀ y : ℕ, y₀ ≤ y → ∀ (ι₀ ι₁ : Type) (a₀ : ι₀ → ℝ) (t₀ : ι₀) (a₁ : ι₁ → ℝ) (t₁ : ι₁),
        OnePage.Reads (OnePage.Abox l 1 β) y a₀ t₀ → OnePage.Reads (OnePage.Abox l (-1) β) y a₁ t₁ → a₀ t₀ ≠ a₁ t₁ := by
  obtain ⟨C, k, H⟩ := h
  obtain ⟨P, d, β, ⟨h1, h2, -, -, h5, h6, -⟩, -, m, s, hs, hN⟩ := H β₀
  obtain ⟨σ, s1, -, hT⟩ := hN m le_rfl
  have d1 : 1 ≤ d m := (Nat.one_le_pow _ _ (by norm_num)).trans (h5 m)
  have P1 : 100 ≤ P := by
    have h8 : (100:ℝ) ≤ P := le_trans (by nlinarith [sq_nonneg (Real.log (β 0))]) h2
    exact_mod_cast h8
  obtain ⟨l, hl⟩ : ∃ l, l = P * d m := ⟨_, rfl⟩
  rw [← hl] at hT s1
  have l1 : 100 ≤ l := by rw [hl]; exact P1.trans (Nat.le_mul_of_pos_right _ (by omega))
  have l0 : (0:ℝ) < (l:ℝ) := by exact_mod_cast (by omega : 0 < l)
  refine ⟨l, β m, ?_, l1, fun ε hε y hy => (hT y hy).1 ε hε, max (6 * l) (⌈2 * (l:ℝ) ^ 2 / s⌉₊ + 1), ?_⟩
  · have h9 : 0 ≤ Real.log (d m) := Real.log_nonneg (by exact_mod_cast d1)
    linarith [h6 m]
  · intro y hy ι₀ ι₁ a₀ t₀ a₁ t₁ r₀ r₁ e
    have y6 : 6 * l ≤ y := (le_max_left _ _).trans hy
    have y7 : ⌈2 * (l:ℝ) ^ 2 / s⌉₊ + 1 ≤ y := (le_max_right _ _).trans hy
    have y1 : (1:ℝ) ≤ y := by exact_mod_cast (by omega : 1 ≤ y)
    have key := (hT y y6).2 ι₀ ι₁ a₀ t₀ a₁ t₁ r₀ r₁
    have pos : 0 < a₁ t₁ := r₁.1.1
    rw [e, div_self pos.ne', Real.log_one, zero_sub, abs_neg] at key
    have b1 : σ * y ≤ 11 / 8 := by
      refine (le_abs_self _).trans (key.trans ?_)
      have e1 : Real.exp (-((y:ℝ) / l)) ≤ 1 := Real.exp_le_one_iff.2 (neg_nonpos.2 (by positivity))
      rw [div_le_iff₀ (by linarith)]
      nlinarith
    have b2 : 2 * (l:ℝ) ^ 2 / s ≤ y := (Nat.le_ceil _).trans (by exact_mod_cast (by omega : ⌈2 * (l:ℝ) ^ 2 / s⌉₊ ≤ y))
    have b3 : 2 ≤ s / (l:ℝ) ^ 2 * y := by
      rw [div_le_iff₀ hs] at b2
      rw [div_mul_eq_mul_div, le_div_iff₀ (by positivity)]
      linarith
    have b4 := mul_le_mul_of_nonneg_right s1 (by linarith : (0:ℝ) ≤ y)
    linarith

end YMTensionAudit

#print axioms YMR110sd.string_tension_holds
#print axioms YMTensionAudit.trivial_controls
#tension_audit
