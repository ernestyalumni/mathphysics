import JointMain
import JointCheck
import AuditTension
/-!
# YM-R110ye: what the joint statement and its proof depend on

The tools are those of `AuditTension.lean` (YM-R110s, folder `audit`), and with them those of YM-R110xi: the *statement cone* goes through types,
values of definitions and constructors, but not through the proofs of theorems; the *proof cone* goes through the proofs too.

**Predictions, written down before the first run.**

1. `OnePage.TheoremJointPi` (statement): no axiom besides `propext`, `Classical.choice`, `Quot.sound`; **0** constants of the November source; no
   opaque constant outside Lean and Mathlib.  The constants of our own files come from `Box`, `OnePage`, `InfinitePage`, `PiPage`,
   `TensionPage`, `LimitPage`, `JointPage` only.
2. `YM.Bridge.theorem_joint_pi` (proof): exactly these three axioms; no opaque constant outside Lean and Mathlib; about as many constants of the
   source as the string tension alone (53,314 in 3,183 modules), because the existence of the history and Proposition (M) are the same.
3. Of the definitions that `source.diff` changes, `YM.Gauge.Simple` and `YM.RG.Supply.Wait` occur in the proof, as in the release, and none in
   the statement.
-/
set_option autoImplicit false
open Lean Elab Command

namespace YMJointAudit

elab "#joint_audit" : command => do
  let env ← getEnv
  logInfo (YMTensionAudit.report env "STATEMENT of OnePage.TheoremJointPi" #[`OnePage.TheoremJointPi] false)
  logInfo (YMTensionAudit.report env "PROOF of YM.Bridge.theorem_joint_pi" #[`YM.Bridge.theorem_joint_pi] true)

end YMJointAudit

#print axioms YM.Bridge.theorem_joint_pi
#print axioms OnePage.joint_circles
#print axioms OnePage.joint_tension
#joint_audit
