import AuditCone
import HypothesisS
/-!
# YM-R110x: the check at the end of the build

To be compiled when `HypothesisS.lean` has an object, that is when the changed source is compiled up to its last module.
It closes the chain (`final`, `final_onepage`), prints the axioms, and runs the audit of `AuditCone.lean` on the proof of
`sheet_history` and on the whole chain.  What it should print is written down in the note YM-R110xi before it could be run.
-/
set_option autoImplicit false

namespace YMAudit

/-- Theorem 1 of the small-torus text, with no hypothesis left. -/
theorem final : YM.Sheets.Theorem1 :=
  YM.Sheets.theorem1_of_histories YM.PhysicalNext.Repeat.Legato.sheet_history

/-- The same with the statement of `OnePage.lean`. -/
theorem final_onepage : OnePage.Theorem1 :=
  YM.Sheets.onepage_of_histories YM.PhysicalNext.Repeat.Legato.sheet_history

open Lean Elab Command in
elab "#ym_audit_final" : command => do
  let env ← getEnv
  let present := (changedDecls ++ changedThms ++ removedThms).map fun n => (n, env.contains n)
  logInfo m!"names of the changed declarations in this environment: {present}"
  logInfo (report env "PROOF of sheet_history (the existence of the histories)"
    #[`YM.PhysicalNext.Repeat.Legato.sheet_history] true)
  logInfo (report env "PROOF of final_onepage (the whole chain)" #[`YMAudit.final_onepage] true)
  logInfo (report env "STATEMENT of final_onepage" #[`YMAudit.final_onepage] false)

end YMAudit

#print axioms YM.PhysicalNext.Repeat.Legato.sheet_history
#print axioms YMAudit.final
#print axioms YMAudit.final_onepage
#ym_audit_final
