import Final
/-!
# YM-R110x: what the statements and the proofs of the final chain depend on

`#ym_audit` walks through the environment.  For a list of root constants it collects every constant that the roots depend
on, in two ways:

* the *statement cone*: through the types of all constants, the values of definitions and the constructors of inductive
  types, but not through the proofs of theorems;
* the *proof cone*: through the proofs as well.

For each cone it reports the axioms, the constants declared with `opaque`, the number of constants that come from modules of
the November source, and which of the declarations and files that `source.diff` changes occur.
-/
set_option autoImplicit false
open Lean Elab Command

namespace YMAudit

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

def report (env : Environment) (label : String) (roots : Array Name) (proofs : Bool) : MessageData := Id.run do
  let s := cone env roots proofs
  let mut total : Nat := 0
  let mut nSrc : Nat := 0
  let mut axioms : Array Name := #[]
  let mut opaques : Array Name := #[]
  let mut inChangedMods : Array Name := #[]
  let mut defsInChangedMods : Array Name := #[]
  let mut hitDecls : Array Name := #[]
  let mut hitThms : Array Name := #[]
  let mut srcMods : NameSet := {}
  for n in s do
    total := total + 1
    let m := modOf env n
    if isSource m then
      nSrc := nSrc + 1
      srcMods := srcMods.insert m
    if changedMods.contains m then
      inChangedMods := inChangedMods.push n
      match env.find? n with
      | some (.thmInfo _) => pure ()
      | _ => defsInChangedMods := defsInChangedMods.push n
    if changedDecls.contains n then hitDecls := hitDecls.push n
    if changedThms.contains n then hitThms := hitThms.push n
    match env.find? n with
    | some (.axiomInfo _) => axioms := axioms.push n
    | some (.opaqueInfo _) => opaques := opaques.push n
    | _ => pure ()
  let srcOpaques := opaques.filter fun n => isSource (modOf env n)
  let otherOpaques := opaques.filter fun n =>
    let r := (modOf env n).getRoot
    !(r == `Mathlib || r == `Init || r == `Std || r == `Lean || r == `Batteries)
  let mut nMods : Nat := 0
  for _ in srcMods do
    nMods := nMods + 1
  let mut modList : Array Name := #[]
  if !proofs then
    for m in srcMods do
      modList := modList.push m
  return m!"{label}\n  constants: {total}; from the source: {nSrc}, in {nMods} of its modules\n  axioms: {sortNames axioms}\n  opaque constants: {opaques.size}; of the source: {sortNames srcOpaques}; outside Mathlib and Lean: {sortNames otherOpaques}\n  changed definitions that occur: {sortNames hitDecls}\n  changed or added theorems that occur: {sortNames hitThms}\n  constants declared in a changed file: {inChangedMods.size}; those that are not theorems: {sortNames defsInChangedMods}\n  modules of the source in a statement cone: {sortNames modList}"

elab "#ym_audit" : command => do
  let env ← getEnv
  let present := (changedDecls ++ changedThms ++ removedThms).map fun n => (n, env.contains n)
  logInfo m!"names of the changed declarations in this environment: {present}"
  logInfo (report env "STATEMENT of HypothesisS sheetGroup" #[`YM.RG.HypothesisS, `YM.Sheets.sheetGroup] false)
  logInfo (report env "STATEMENT of Clauses" #[`YM.RG.Clauses] false)
  logInfo (report env "STATEMENT of CoarseAll" #[`YM.Sheets.CoarseAll] false)
  logInfo (report env "STATEMENT of YM.Sheets.Theorem1" #[`YM.Sheets.Theorem1] false)
  logInfo (report env "STATEMENT of OnePage.Theorem1" #[`OnePage.Theorem1] false)
  logInfo (report env "PROOF of onepage_of_histories (everything after the existence of the histories)"
    #[`YM.Sheets.onepage_of_histories] true)

end YMAudit

#ym_audit
#print axioms YM.Sheets.onepage_of_histories
