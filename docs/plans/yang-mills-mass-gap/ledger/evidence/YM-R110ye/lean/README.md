# One sequence of lattices for gap, mass, string tension and area law, and its limit, in Lean

Lean 4.32.0 accepts the files below against the objects of YM-R110x, YM-R110s, YM-R110xo, YM-R110ya, YM-R110yb, YM-R110yc and YM-R110yf. Each prints the axioms `propext`, `Classical.choice`, `Quot.sound` and no other. No hypothesis is left open.

| File | Imports of ours | Content |
|---|---|---|
| `JointPage.lean` | `LoopPage` (YM-R110yc), `LimitPage` (YM-R110xo) | **What a person has to read**, with the pages that it uses: `OnLattice`, `FluxLimit`, `InTheLimit`, `TheoremJoint`, `TheoremJointPi`. What the statement does not say is written in the header |
| `PrintJoint.lean` | `JointPage` | Prints every definition of ours behind the statement, as Lean has stored it; the output is `PrintJoint.out.txt` |
| `JointLattice.lean` | `LoopMain` (YM-R110yc), `InfiniteOne` (YM-R110xn) | `onLattice_of`: on one lattice all clauses follow from `OneBox`, the lowest mass on the circles and the string tension on the circles |
| `CouplingSize.lean` | `BridgeFinal` (YM-R110s) | `coupling_window`: the coupling of **every** lattice from both sides, $\beta_N=\beta_0+\frac{11}{3\pi^2}\log d_N$ up to $10^{-6}\log d_N$ |
| `TensionSize.lean` | `TensionAll` (YM-R110yb) | The lower bound of the string tension in terms of the coupling of the coarsest lattice |
| `TensionSmall.lean` | `PairCost` (YM-R110xu), `CirclesMain` (YM-R110ya), `TensionPage` | The upper bound: as small as one likes, if the rectangle of copies is large |
| `JointLimit.lean` | `LimitFinal`, `FirstLevel` (YM-R110xo), `Spectra` | `joint_limit`: from every lattice to the limit |
| `JointMain.lean` | `CirclesAll` (YM-R110yf), `StringTension` (YM-R110s), `CouplingSize`, `TensionSize`, `TensionSmall`, `JointLattice`, `JointLimit` | `joint_of_window`, `theorem_joint`, **`theorem_joint_pi : OnePage.TheoremJointPi`** |
| `LevelLimit.lean` | `LimitFinal`, `FirstLevel` (YM-R110xo) | `levels_converge`, `energies_converge`, `limitAt_unique`: convergence of the spectra, as the page `LimitPage` defines it, implies convergence level by level |
| `JointImplies.lean` | `JointPage`, `TensionAll` | From the page alone: the joint statement implies `TheoremStringTensionAll` and `TheoremAreaLaw`; the limit has a level between the two bounds on every circle; its string tension is the energy of the flux per length |
| `JointOperator.lean` | `JointImplies`, `OperatorMain` (YM-R110yg) | `joint_operator`: on every lattice of the joint theorem the transfer operator of each sector has a simple largest eigenvalue, and the rest of its spectrum lies below $e^{-1.3/l}$ times it. Written after the registered run and not in its list; compiled again from its commit and passed by `leanchecker` on the same day, together with the seven files of YM-R110yg |
| `AuditJoint.lean` | all of these, `AuditTension` (YM-R110s) | The axioms and constants behind the statement and the proof. The expected result is in the header, written before the run |

It is a theorem about SU(2) on (two long directions) x (a small torus with a twist). It is not a statement about four long directions. See the note `YM-R110ye-one-sequence.md`.

**Four versions of the statement.** The first (2d2343a2) had no explicit size of the string tension and no Wilson loops. The second (34105b50, 9a8021b8) had both. The third says two things directly that the second only implied (the gap on every circle, the decay of correlations on the infinite plane), says that the string tension of the limit is the limit of the string tensions, and bounds the lowest mass on all circles of 1, 2, 3, ... units instead of the very long ones only. The fourth, asked for by `claude-pi-20261216`, bounds the coupling of every lattice from both sides. Before, the content of asymptotic freedom sat in one limit (`N → ∞`), and without this limit the statement would follow from weak coupling alone, with couplings that grow too fast. Now every single lattice carries it.

## The audits

The audit of the third version (commit 90c840af) agreed with the expectation: statement 4,772 constants, none of the source, 66 of our own in nine files; proof 140,568 constants, 53,312 of the source in 3,186 of its modules, 5,333 of our own in 211 files; three axioms; no opaque constant of the source or of ours. All 230 files behind that version were compiled from an empty folder on December 25, 2026, 11:26 to 13:08 UTC, in three stretches: 230 of 230 passed.

For the fourth version there is one registered run over all 240 files, from their commits, with the kernel checker after it (folder `audit/`: `REGISTRATION.md`, `RESULT.md`, the logs). **It passed:** 240 of 240 files compiled in one run from an empty folder, 541 lines on axioms with the three standard ones only, 260 of 260 modules accepted by the kernel checker, and the false control refused. The audit of the statement: 4,771 constants, none of the source. The audit of the proof: 140,570 constants, 53,312 of the source.
