import AuditCone

/-!
# YM-R110x: a control for the check at the end of the build (NOT part of the chain)

To be compiled when `HypothesisS.lean` has an object, that is when the changed source is compiled up to its last module.
It closes the chain (`final`, `final_onepage`), prints the axioms, and runs the audit of `AuditCone.lean` on the proof of
`sheet_history` and on the whole chain.  What it should print is written down in the note YM-R110xi before it could be run.
-/
set_option autoImplicit false

/-- A stand-in for `sheet_history`, declared as an axiom ONLY in this test file: the lines below must show it. -/
axiom YMAuditTest.stand_in : YM.RG.HypothesisS YM.Sheets.sheetGroup

namespace YMAudit

/-- Theorem 1 of the small-torus text, with no hypothesis left. -/
theorem final : YM.Sheets.Theorem1 :=
  YM.Sheets.theorem1_of_histories YMAuditTest.stand_in

/-- The same with the statement of `OnePage.lean`. -/
theorem final_onepage : OnePage.Theorem1 :=
  YM.Sheets.onepage_of_histories YMAuditTest.stand_in

open Lean Elab Command in
elab "#ym_audit_final" : command => do
  let env ← getEnv
  let present := (changedDecls ++ changedThms ++ removedThms).map fun n => (n, env.contains n)
  logInfo m!"names of the changed declarations in this environment: {present}"
  logInfo (report env "PROOF of sheet_history (the existence of the histories)"
    #[`YMAuditTest.stand_in] true)
  logInfo (report env "PROOF of final_onepage (the whole chain)" #[`YMAudit.final_onepage] true)
  logInfo (report env "STATEMENT of final_onepage" #[`YMAudit.final_onepage] false)

end YMAudit

#print axioms YMAuditTest.stand_in
#print axioms YMAudit.final
#print axioms YMAudit.final_onepage
#ym_audit_final
