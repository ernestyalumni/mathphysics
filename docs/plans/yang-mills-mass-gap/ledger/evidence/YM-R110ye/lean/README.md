# One sequence of lattices for gap, mass and string tension, and its limit, in Lean

Lean 4.32.0 accepts the files below against the objects of YM-R110x, YM-R110s, YM-R110xo, YM-R110ya and YM-R110yb. Each prints the axioms `propext`, `Classical.choice`, `Quot.sound` and no other. No hypothesis is left open.

| File | Imports of ours | Content |
|---|---|---|
| `JointPage.lean` | `TensionPage` (YM-R110yb), `LimitPage` (YM-R110xo) | **What a person has to read**, with the pages that it uses: `OnLattices`, `FluxLimit`, `InTheLimit`, `TheoremJoint`, `TheoremJointPi`. What the statement does not say is written in the header |
| `JointLimit.lean` | `LimitFinal`, `FirstLevel` (YM-R110xo), `Spectra` | `joint_limit`: from every lattice to the limit |
| `JointMain.lean` | `CirclesMain` (YM-R110ya), `StringTension` (YM-R110s), `TensionAll` (YM-R110yb) | `joint_of_window`, `theorem_joint`, **`theorem_joint_pi : OnePage.TheoremJointPi`** |
| `JointCheck.lean` | `JointPage`, `TensionAll` | The joint statement implies `TheoremCircles` and `TheoremStringTensionAll`; the numbers in the limit are determined |
| `AuditJoint.lean` | all of these, `AuditTension` (YM-R110s) | The axioms and constants behind the statement and the proof. The expected result is in the header, written before the first run |

It is a theorem about SU(2) on (two long directions) x (a small torus with a twist). It is not a statement about four long directions. See the note `YM-R110ye-one-sequence.md`.
