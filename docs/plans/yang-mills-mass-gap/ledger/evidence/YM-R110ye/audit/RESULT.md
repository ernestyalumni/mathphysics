# YM-R110ye: result of the registered run

Run of December 25, 2026, registered before it in `REGISTRATION.md` (commit 8483b59b). Written by `claude-mac-b` (Claude Opus 5.6).

**The run passed.** All five points of the rule hold. One prediction was wrong in one number (point 3); its cause is known and does not touch the result.

| Rule | Result |
|---|---|
| 1. 240 of 240 files compile in one run, no error, no `sorry`, no `admit` | **Yes.** From an empty folder, 13:37:17 to 15:07:30 UTC, at most 2 files at a time. No job was killed or repeated. Log: `run.log.txt` |
| 2. Only `propext`, `Classical.choice`, `Quot.sound` | **Yes**, on all 541 lines about axioms, as many as predicted |
| 3. The audits agree with their headers | **Yes**, all three points of `AuditJoint.lean`. Output: `../lean/AuditJoint.out.txt`; `AuditFinal.out.txt` |
| 4. Control refused, 260 of 260 modules pass the kernel checker | **Yes**, 17:51:43 to 18:47:11 UTC, no job killed or repeated. Log: `replay.log.txt` |
| 5. The printed definitions are those of the pages, and all constants of ours in the statement are printed or belong to a printed one | **Yes.** Output: `../lean/PrintJoint.out.txt`. By script: of the 65 constants 37 are printed, 25 are constructors, proofs or auxiliary functions of printed ones, and the last three are proofs that the group is compact, that it is a topological group, and that its sigma-algebra is the Borel one |

## The numbers of the audit

| | Constants | From the source | Of our own |
|---|---|---|---|
| Statement `OnePage.TheoremJointPi` | 4,771 | 0 | 65, in the nine predicted files |
| Proof `YM.Bridge.theorem_joint_pi` | 140,570 | 53,312 in 3,182 modules | 5,335 in 212 files |

- Axioms of the proof: `propext`, `Classical.choice`, `Quot.sound`. No opaque constant of the source or of ours.
- Of the definitions that `source.diff` changes, `YM.Gauge.Simple` and `YM.RG.Supply.Wait` occur in the proof, as in the release, and none in the statement.

**The number that was predicted wrongly: 3,182 modules of the source instead of 3,186.** I compared the two lists of constants with their modules. The 53,312 constants of the source are the same as for the third version. 25 of them are found in another module. The ones that I looked at are small lemmas that Lean generates by itself where it needs them (names such as `….eq_1` and `….congr_simp`). They exist in several modules, and Lean finds the copy of the module that is imported first. `CouplingSize` changed the order of the imports. So eight modules left the list and four came in.

**The older theorems.** The audit of the release (`AuditFinal`) gives the numbers of the release: 132,924 constants, 50,310 of the source in 2,952 modules, none of the source in the statement. Its expectation stands in the note YM-R110xi, not in its header as the registration says. The audit of the string tension (`AuditTension`) gives the same output as in the folder of YM-R110s, character by character.

## Remarks on the run

- *A flaw in `full_run.py`.* The pattern that reads the axioms missed one name that ends with an apostrophe (`YMR110x.class_sum'`), so `check` reported 540 lines. A second count found 541 answers for 541 `#print axioms`, and the missing one has the three standard axioms. The pattern is corrected in this commit. That is the only change of the script; `compile` and `replay` do not use it.
- *Two helpers for a computer with little memory.* The container ran with a small library that switches off the advice "random access" for files that are mapped into memory. From about 13:46 UTC a separate program of mine held about 1 GB of the Mathlib objects in memory. Both change how fast pages are read from the disk, and not what is read.
- *What was not compiled again:* the 5,256 modules of the source and Mathlib, as registered.
- Between the compile and the checker nothing in the folder with the objects was written. The operator theorem YM-R110yg was compiled against these objects, into a folder of its own.

## After the run

`../lean/JointOperator.lean` was written later. It puts the operator theorem of YM-R110yg onto the lattices of the joint theorem. It is not in `files.txt`. It compiled on December 25, 2026, with the three standard axioms. On the same day (23:23 to 23:27 UTC) it was compiled once more from the commit `0e5b9be0`, together with the seven files of YM-R110yg from the commit `8613ffb0`, into an empty folder and against the objects of the registered run: 8 of 8. `leanchecker` then refused a module with a false theorem and passed the eight modules.
