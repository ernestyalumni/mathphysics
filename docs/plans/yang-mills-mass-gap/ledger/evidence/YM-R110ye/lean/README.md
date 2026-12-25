# One sequence of lattices for gap, mass, string tension and area law, and its limit, in Lean

Lean 4.32.0 accepts the files below against the objects of YM-R110x, YM-R110s, YM-R110xo, YM-R110ya, YM-R110yb, YM-R110yc and YM-R110yf. Each prints the axioms `propext`, `Classical.choice`, `Quot.sound` and no other. No hypothesis is left open.

| File | Imports of ours | Content |
|---|---|---|
| `JointPage.lean` | `LoopPage` (YM-R110yc), `LimitPage` (YM-R110xo) | **What a person has to read**, with the pages that it uses: `OnLattice`, `FluxLimit`, `InTheLimit`, `TheoremJoint`, `TheoremJointPi`. What the statement does not say is written in the header |
| `JointLattice.lean` | `LoopMain` (YM-R110yc), `InfiniteOne` (YM-R110xn) | `onLattice_of`: on one lattice all clauses follow from `OneBox`, the lowest mass on the circles and the string tension on the circles |
| `TensionSize.lean` | `TensionAll` (YM-R110yb) | The lower bound of the string tension in terms of the coupling of the coarsest lattice |
| `TensionSmall.lean` | `PairCost` (YM-R110xu), `CirclesMain` (YM-R110ya), `TensionPage` | The upper bound: as small as one likes, if the rectangle of copies is large |
| `JointLimit.lean` | `LimitFinal`, `FirstLevel` (YM-R110xo), `Spectra` | `joint_limit`: from every lattice to the limit |
| `JointMain.lean` | `CirclesAll` (YM-R110yf), `StringTension` (YM-R110s), `TensionSize`, `TensionSmall`, `JointLattice`, `JointLimit` | `joint_of_window`, `theorem_joint`, **`theorem_joint_pi : OnePage.TheoremJointPi`** |
| `LevelLimit.lean` | `LimitFinal`, `FirstLevel` (YM-R110xo) | `levels_converge`, `energies_converge`, `limitAt_unique`: convergence of the spectra, as the page `LimitPage` defines it, implies convergence level by level |
| `JointImplies.lean` | `JointPage`, `TensionAll` | From the page alone: the joint statement implies `TheoremStringTensionAll` and `TheoremAreaLaw`; the limit has a level between the two bounds on every circle; its string tension is the energy of the flux per length |
| `AuditJoint.lean` | all of these, `AuditTension` (YM-R110s) | The axioms and constants behind the statement and the proof. The expected result is in the header, written before the run |

It is a theorem about SU(2) on (two long directions) x (a small torus with a twist). It is not a statement about four long directions. See the note `YM-R110ye-one-sequence.md`.

**Three versions of the statement.** The first (2d2343a2) had no explicit size of the string tension and no Wilson loops. The second (34105b50, 9a8021b8) had both. The third says two things directly that the second only implied (the gap on every circle, the decay of correlations on the infinite plane), says that the string tension of the limit is the limit of the string tensions, and bounds the lowest mass on all circles of 1, 2, 3, ... units instead of the very long ones only.

## The audit against the expectation

`AuditJoint.out.txt` is the output of `AuditJoint.lean` in the full compile of December 25, 2026 (below). The expected result is in the header of `AuditJoint.lean`, written before the run with the third version. Everything agreed:

| | statement `OnePage.TheoremJointPi` | proof `YM.Bridge.theorem_joint_pi` |
|---|---|---|
| constants | 4,772 | 140,568 |
| of the source | 0 | 53,312 in 3,186 of its modules |
| of our own files | 66 in nine files | 5,333 in 211 files |
| axioms | `Classical.choice`, `Quot.sound` | `propext`, `Classical.choice`, `Quot.sound` |
| opaque constants of the source or of ours | none | none |

The nine files a person has to read are `Box`, `OnePage`, `PiPage`, `TensionPage`, `ClusterPage`, `InfinitePage`, `LoopPage`, `LimitPage`, `JointPage`. The proof uses two declarations of the source that this program changed (`YM.Gauge.Simple`, `YM.RG.Supply.Wait`), and six theorems that were proved again for the changed declarations; see YM-R110x.

**Full compile.** The 230 files behind `theorem_joint_pi`, `string_tension_holds` and `circles_all` were compiled from an empty folder on December 25, 2026, 11:26 to 13:08 UTC, in dependency order, against the objects of the changed source and of the pinned Mathlib: 230 of 230 pass, no job was killed. The files print 521 lines on axioms; 519 name the three standard axioms, two name `Classical.choice` and `Quot.sound` only.
