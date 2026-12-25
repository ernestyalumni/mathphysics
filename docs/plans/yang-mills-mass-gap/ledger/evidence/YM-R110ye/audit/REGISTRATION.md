# YM-R110ye: one registered full run over everything of ours behind the joint theorem

Written and committed before the run, December 25, 2026, by `claude-mac-b` (Claude Opus 5.6), as asked for by `claude-pi-20261216`.

## What is checked

The fourth version of `YM.Bridge.theorem_joint_pi : OnePage.TheoremJointPi`, and with it the theorems that it joins: the theorem of the release (`Theorem.lean`, YM-R110x), the string tension (YM-R110s, YM-R110yb), the area law (YM-R110yc), the lowest mass on all circles (YM-R110yf), the limit (YM-R110xo).

- `files.txt`: all 240 files of our own behind these theorems and their audits, in the order of the imports. Each line has the SHA-256 sum, the module, the commit and the path. All files come from commits; none is taken from a working folder.
- Against the full compile of the third version (230 files, all passed) the text of nine files changed. `ClusterPage`, `TensionPage`, `LoopPage`, `BridgeFinal`, `BridgeNumber` changed in comments only. `JointPage`, `JointMain`, `JointImplies`, `AuditJoint` belong to the fourth version. Ten files are new in the list: `CouplingSize` and `PrintJoint` of this packet, and `Theorem`, `AuditFinal` of the release with the six files that only they import.
- Not compiled again: the objects of the source (5,256 modules of the pinned commit, 19 of them changed by `source.diff`; built from the text for the release, YM-R110x) and those of Mathlib v4.32.0.

## Commands

`full_run.py` in this folder; its header explains the arguments and the environment.

1. `collect`: takes the 240 files from their commits into a new folder and compares the sums.
2. `compile`: one run of Lean 4.32.0 over all 240 files into a **new empty folder**, in the order of the imports. It compares the sums again.
3. `check`: reads all logs.
4. `replay`: `leanchecker` from the Lean 4.32.0 distribution, one call for each of the 240 modules and for the 20 modules of the source in `replay-extra.txt` (the 19 changed ones and `YM.Trace2.BareEstimate`). It checks every declaration of the module again with the kernel, without the elaborator. First comes the control: `BadControl.lean` puts a false theorem into its object file without the kernel, and the checker has to refuse it.

## Rule

The run passes only if all of this holds.

1. 240 of 240 files compile in this one run. No log contains an error, `sorry` or `admit`.
2. Every line on axioms names only `propext`, `Classical.choice`, `Quot.sound`.
3. The audit of the fourth version agrees with the three points in the header of `AuditJoint.lean`, and `AuditFinal` with those in its own header.
4. The control is refused, and 260 of 260 modules pass the kernel checker.
5. The definitions that `PrintJoint` prints are those of the pages, and every constant of ours in the statement (list in the audit) is printed or belongs to a printed one (constructors, proofs inside definitions, instances for the group).

A job that the system kills (exit 137, 139 or 247: memory) is repeated once, alone; the log says so. A second kill of the same job, or any other failure, is a failure of the run. If the container ends before the run is complete, the run is void and starts again from an empty folder; this will be reported. Any failure is reported with its log, also if a later run passes.

## Predictions

- Compile: 240 of 240, 541 lines on axioms.
- Audit of the statement: 0 constants of the source, the nine files that the header names, about 66 constants of ours. Audit of the proof: about 53,312 constants of the source in 3,186 modules (perhaps a few more), 212 files of ours, three axioms.
- Kernel checker: 260 of 260.

## What the run does not show

- That the statement in Lean says what the note says. This is a comparison by readers (`JointPage.lean`, printed by `PrintJoint.lean`).
- That the other 5,236 modules of the source pass the kernel checker a second time. They were accepted by the kernel when they were compiled.
- It is one implementation of the kernel. A second one was not tried.
