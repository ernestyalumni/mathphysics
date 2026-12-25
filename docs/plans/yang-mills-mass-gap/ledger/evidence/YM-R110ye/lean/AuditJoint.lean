import JointMain
import JointImplies
import AuditTension
/-!
# YM-R110ye: what the joint statement and its proof depend on

The tools are those of `AuditTension.lean` (YM-R110s, folder `audit`), and with them those of YM-R110xi: the *statement cone* goes through types,
values of definitions and constructors, but not through the proofs of theorems; the *proof cone* goes through the proofs too.

**Predictions, written down before the run with the fourth version of the statement.**  It differs from the third in one clause: the coupling of
every lattice from both sides (`CouplingSize.lean`).  The audits of the first three versions agreed with the same three points, with one
exception: for the second the list of files of the statement did not name `ClusterPage`, which has the definition of `state`.

1. `OnePage.TheoremJointPi` (statement): no axiom besides `propext`, `Classical.choice`, `Quot.sound`; **0** constants of the November source; no
   opaque constant outside Lean and Mathlib.  The constants of our own files come from the nine files `Box`, `OnePage`, `ClusterPage`,
   `InfinitePage`, `PiPage`, `TensionPage`, `LoopPage`, `LimitPage`, `JointPage` only.
2. `YM.Bridge.theorem_joint_pi` (proof): exactly these three axioms; no opaque constant outside Lean and Mathlib; the constants of the source are
   those of the third version (53,312 in 3,186 modules) or a few more, because `coupling_both` uses the same step of the source as the older
   lower bound; our own files are 212 instead of 211 (`CouplingSize`).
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
#print axioms OnePage.joint_tension
#print axioms OnePage.joint_loops
#print axioms OnePage.jointPi_all
#print axioms OnePage.limit_level
#print axioms OnePage.limit_slope
#print axioms OnePage.limit_flux_grows
#joint_audit
