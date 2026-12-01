# YM-A02 — Comparator on Linux with real process isolation, and a second kernel

Session `claude-fable52-rh7k`, 2026-11-29 and 2026-11-30 UTC, at Ernest's request of 2026-11-28 ("Run YM-A02 with a kernel of 4.34.1 or later plus nanoda, using the reproducer as an added negative control"). Not reviewed.

Paths are relative to `repos/`. `O` = `yang-mills-group/OpenAI-YM-20261028@3456e5e`, `G` = `yang-mills-group/YM@55ba9fc`, `GP` = `G:submissions/openai-20261028`. `EV` = `ledger/evidence/YM-A02` of this plan, `RC` = `EV/receipts`.

## 1. Result

1. **All three recorded targets pass Comparator on Linux, with the real `landrun` and the kernel of Lean 4.35.0.** For each, Comparator matched the statement against the reference, checked the axioms, replayed the whole export in the kernel and printed `Your solution is okay!`.
2. **The label kernel-checked for `YangMills.jointExistence` no longer rests on the review group's run alone.** That run used the Lean 4.34.0 kernel on macOS without isolation. Ours uses a later kernel, on another platform, with Landlock enforced. This closes the limit recorded in claim C27.
3. **Six controls pass on both judges** (Comparator built with Lean 4.34.0, the group's pin, and with 4.35.0), each with nanoda as a second kernel: the group's four, and two built from the public proof of `False` that the submission's own Lean 4.32.0 accepts (Lean issue 14576). Both kernels of both judges reject that proof.
4. **Second kernel: nanoda reads the Lean 4.32.0 export and decides the controls, but gave no verdict on the main theorem.** It ran out of memory twice on the 31 GB desktop. The 64 GB run was stopped at Ernest’s request after 74 minutes. Its sampled RSS reached 27.4 GB and the process sample reports a physical footprint of 58.7G. A separate diagnostic run completed 187,361 declarations and had four outstanding at termination. The earliest was `YM.PhysicalNext.Repeat.Luna.uniformE`, whose proof uses `rfl`. The long run did not name its active declaration.
5. **Isolation was real, with two limits that matter.** The sandbox denies writes outside its directory and denies TCP (probe in `RC/isolation-2026-11-29.txt`). But this kernel's Landlock version does not restrict UNIX sockets, and the 9,470 project modules were *not compiled* under the sandbox: they were compiled in YM-A01 and only replayed here (§3.4).

## 2. Labels

| Statement | Label |
|---|---|
| The three targets pass Comparator v4.35.0 (kernel of Lean 4.35.0) under real `landrun` | reproduced (logs in `RC`) |
| `YangMills.jointExistence`: statement equals the reference, axioms are the three permitted ones, every exported declaration accepted by a kernel later than the fix of issue 14576 | **kernel-checked**, by the group (Lean 4.34.0) and by us (Lean 4.35.0); same exporter in both |
| Six controls pass on judges 4.34.0 and 4.35.0, with nanoda | reproduced |
| The Lean 4.34.0 and 4.35.0 kernels and nanoda 0.4.32 reject the closed variant of the issue-14576 reproducer | reproduced |
| nanoda on `YangMills.jointExistence` | **no verdict** (out of memory twice; stopped once) |
| Every attempt of nanoda ended without a rejection: no declaration it finished was refused | reproduced (empty error output in all four runs) |
| The earliest of four unfinished declarations in the capped diagnostic run was `YM.PhysicalNext.Repeat.Luna.uniformE` | reproduced from the progress log. Which declaration occupied the final worker on the larger machine is unknown. |
| Why nanoda is slow on it | not established (§3.5 gives a guess) |
| Landlock restricts filesystem writes and TCP in our container | reproduced (probe) |
| UNIX sockets are not restricted by Landlock here | reproduced (probe); mitigated by the container, see §3.4 |
| The exporter (`lean4export`, Lean 4.32.0) writes out the environment faithfully | **assumed**, as in every Comparator run; it is the one component common to the group's run and ours |

## 3. Evidence

### 3.1 Setup

- Image `ym-a02:1` (`docker/a02/Dockerfile` of this plan): our Lean image plus `landrun` 0.2.0, nanoda 0.4.32 and the Lean 4.34.0 and 4.35.0 toolchains. Revisions and SHA-256 of every binary: `RC/tools.txt`. Comparator `d03acab` (tag v4.34.0) and exporter `4e79152` are the group's pins (`GP/verification/tool-pins.json`); Comparator `e3dcf30` (tag v4.35.0) differs from it only in toolchain and manifest.
- Every run: `docker run --network none --cap-drop ALL --security-opt no-new-privileges`, a hard memory cap, user 1000, tools mounted read-only (`EV/run_a02_docker.sh`). Inside, `EV/run_a02.sh` calls `lake env comparator <config>` with `COMPARATOR_LANDRUN` set to the real binary.
- The project is a copy of the YM-A01 build tree (`notes/YM-A01-linux-rebuild.md`). Configurations are the group's, unchanged: `GP/verification/submission.json`, `acceptance.json`, `ope.json`; the review project is prepared by the group's `verify.py prepare`.
- Host: Linux 6.8.0, `CONFIG_SECURITY_LANDLOCK=y`, `landlock` in the active LSM list, Landlock ABI v4.

### 3.2 Targets (judge: Comparator v4.35.0, kernel of Lean 4.35.0)

| Target | Verdict | Seconds | Peak memory | Log |
|---|---|---|---|---|
| `YangMills.jointExistence` | **pass** | 4,393 | 12.5 GB | `RC/comparator-submission-leankernel-4.35.0.log.gz` |
| `YMReview.Acceptance.combined_acceptance` | **pass** | 6,896 | 12.3 GB | `RC/comparator-acceptance-leankernel-4.35.0.log.gz` |
| `YMReview.OPE.constructed` | **pass** | 6,346 | 12.7 GB | `RC/comparator-ope-leankernel-4.35.0.log.gz` |

Summary table of the run: `RC/summary-targets-4.35.0-leankernel.tsv`. Each log ends with

    Running Lean default kernel on solution.
    Lean default kernel accepts the solution
    Your solution is okay!

and contains the warning lines of the real `landrun` and no line `NOT REAL LANDRUN` (the fake launcher prints one on every call). In Comparator's code the statement comparison and the axiom check come before the kernel, and any failure raises an error, so the last line implies all of them (`Main.lean`, `verifyMatch` and `compareIt`, tag v4.35.0).

These three runs were made **without** nanoda inside Comparator, because of §3.5. An earlier run of the first target with nanoda inside (`RC/comparator-submission-with-nanoda-4.35.0.log.gz`) shows the same kernel acceptance and then exits with an error, because nanoda had been killed for lack of memory.

After all runs, the 9,470 compiled files of the project copy still have the SHA-256 values recorded before the first run, and none has a newer modification time (`RC/oleans-unchanged-2026-11-30.txt`). So no run recompiled or altered the project.

### 3.3 Controls (both judges, nanoda as second kernel inside Comparator)

| Control | Expected | Judge 4.34.0 | Judge 4.35.0 |
|---|---|---|---|
| valid proof | accepted by both kernels | pass | pass |
| changed statement | rejected: statements do not match | pass | pass |
| forbidden axiom | rejected: illegal axiom | pass | pass |
| changed definition | rejected: constant does not match | pass | pass |
| issue-14576 reproducer, verbatim | rejected | pass: `Constant not found in solution 'C'` | pass, same |
| issue-14576 reproducer, closed | rejected by both kernels | pass | pass |

Logs: `RC/controls-4.34.0.log`, `RC/controls-4.35.0.log`; tables: `RC/summary-controls-*.tsv`; sources of the two new controls: `EV/controls/`.

The verbatim reproducer (`ledger/evidence/YM-R11/kernel-14576/Bug.lean`) is compiled without complaint by Lean 4.32.0 inside the sandbox. Comparator then stops before any kernel runs: the export mentions the structure `C` only as the name inside a projection, so the export is not closed. The second variant adds one use of `C`, so that the export is closed and the kernels decide. nanoda answers `Invalid projection: W != C`; the Lean kernel of both judges rejects it too. So the group's choice of a 4.34.0 kernel did cover this bug; that was an inference from release notes in the YM-R11 finding and is now reproduced.

### 3.4 Was the isolation real?

Yes for what ran under it; and here is exactly what ran under it.

**The probe** (`EV/isolation_check.sh`, output `RC/isolation-2026-11-29.txt`) runs each action plainly and under `landrun` with Comparator's own flags, in a container started like the real runs:

| Action | Plain | Under `landrun` |
|---|---|---|
| write into the directory given as writable | allowed | allowed |
| write into a sibling directory | allowed | denied |
| write into the project's `.lake` | allowed | denied |
| write into `/tmp` | allowed | denied |
| TCP connect to 127.0.0.1 | allowed | denied |
| connect to a UNIX socket | allowed | **allowed** |

**Limit 1: UNIX sockets.** Landlock ABI v4 does not restrict them, and `landrun` says so on every call. Comparator's README advises a `systemd-run` wrapper that forbids the address family; that wrapper is not available inside a container. What stands in for it: the container has its own network namespace with only a loopback interface, no capabilities, and no UNIX socket anywhere on its filesystem (last lines of the probe output). This is a deviation from the recommended setup, not an equivalent of it.

**Limit 2: what was compiled under the sandbox.**

| Step | Under `landrun`? |
|---|---|
| Compilation of the 9,470 project modules (where the submission's own metaprograms execute) | **No.** Done in YM-A01, in Docker without network, but with default capabilities and no Landlock. Here Comparator's sandboxed `lake build` found them up to date and replayed them (0 modules compiled for the first target) |
| Compilation of the reference modules and of the group's review modules (41 for the second target, 3 for the third) | yes |
| Export of reference and solution | yes |
| nanoda, when it ran inside Comparator | yes |
| Comparator itself and the Lean kernel replay | no, by design: they are the judge |

So the task's phrase "isolation of potentially hostile build code" is met for the judge's steps and not for the original compilation. A hostile build step in YM-A01 could have written anything into its own build directory; it could not reach the judge's tools, which did not exist on that machine then and are mounted read-only now. What the verdict rests on is that the kernel rechecks every exported declaration and that the statement is compared with a separately built reference. A full rebuild inside the sandbox would take about a day and was not done.

### 3.5 Second kernel

Task item 4 asks whether an independent Lean 4 kernel supports the 4.32.0 export. **nanoda 0.4.32 does**: it parses the export of `lean4export@4e79152` and gives the right answer on all six controls.

On the export of `YangMills.jointExistence` (3,222,392,184 bytes, 58,577,075 lines, SHA-256 `f1268ab0…4206d43c`):

| Attempt | Where | Memory limit | Outcome |
|---|---|---|---|
| 1. inside Comparator, 4 threads | desktop | 20 GB for the container | killed after 13 min at 12.1 GB by the **host's** out-of-memory killer; Comparator held another 7.2 GB (`RC/host-oom-2026-11-29T0400Z.txt`) |
| 2. alone on a saved export, 4 threads | desktop | 16 GB | killed by the container limit after 18 min at 16.7 GB (`RC/nanoda-standalone-linux/`) |
| 3. alone, 4 threads | Mac, 64 GB, no sandbox | none | stopped by me after 74 min at Ernest's request (he restarted the Mac); sampled peak RSS 27.4 GB, sampled physical footprint 58.7G; no output (`RC/nanoda-standalone-mac/`) |
| 4. diagnostic build, 4 threads | desktop | 7 GB | killed by the limit after 11 min, as intended; see below |

For attempts 2 and 3 the export was written to a file by `EV/nanoda_standalone.sh`, which repeats Comparator's sandboxed build and export calls. Attempt 3 used the same nanoda source, built on macOS (`EV/nanoda_bigmem.sh`); nanoda only reads the export there.

In attempt 3 the process used between three and four cores for about five minutes and one core for the remaining 69. When it was stopped, three of its four worker threads had exited and one was running, half of its time in the system, inside a hash-table resize (`RC/nanoda-standalone-mac/sample.txt.gz`). Each worker takes the next unchecked declaration and exits when none is left, so this means: every declaration but one had been handed out and finished, and one declaration occupied the last thread for more than an hour.

**Which declaration.** A diagnostic build of nanoda (the pinned source plus `EV/nanoda-progress.patch`, seven lines that print the start and the end of every declaration; no verdict is taken from it) was run on the same export with a 7 GB limit, expecting the limit to end it (`EV/nanoda_progress.sh`, `RC/nanoda-progress/`). After 11 minutes it was killed. By then it had started 187,365 declarations and finished 187,361, the slowest of them in 11.2 seconds, with no error. The four unfinished ones:

| Index | Declaration | Started |
|---|---|---|
| 178,358 | `YM.PhysicalNext.Repeat.Luna.uniformE` | about 9,000 declarations before the end of the log |
| 186,447 | `YM.Pert.Align.key_orb` | among the last 1,000 |
| 187,042 | `YM.Pert.Align.orbit_eq` | among the last 350 |
| 187,364 | `YM.Pert.Bare.tensor_jet` | the last one started |

The diagnostic identifies `uniformE` as the earliest outstanding declaration at termination. The log alone cannot establish whether it or the other three would eventually finish. The export has 180,954 declaration records (`RC/export-record-types.txt`); nanoda numbers constructors and recursors separately, so the run was near the end of the list but I cannot say exactly how near.

`uniformE` is at `O:YM/FullVolume/Luna/Ocho.lean:136`:

    lemma uniformE : ∀ i:sun, cart (κ i)=cart (κ tip):=by
       intro i
       have hA {n:Side}(x y:RG.Rep G n)(h:HasSlots x.p x.activities)(hp:HasSlots y.p y.activities):cart (R:=x) (Keeper.sufficient h)=cart (R:=y) (Keeper.sufficient hp):=rfl
       exact hA ..

It is reached by the headline result `YM.Nonperturbative.continuum_with_position_tests` (the submission's usage table). Its proof is `rfl` between two terms built from different arguments: the kernel has to establish the equality by unfolding definitions. The Lean kernel does this inside its 45-minute replay of the whole export. My guess, not checked: the two kernels choose differently which side to unfold first, and nanoda's choice leads through a very large intermediate term. Nothing here suggests that the lemma is wrong; a kernel that rejected it would stop with an error, and nanoda has not.

**Outcome for item 4.** A second kernel exists for this export format and decides the controls. Its verdict on the main theorem remains open. The diagnostic identifies four unfinished declarations. A declaration-level trace from the larger run would be needed to identify its final worker’s task.

`lean4lean` was not tried.

### 3.6 Deviations from the packet, and my mistakes

1. **Judge version.** The packet says "the pinned Comparator". The targets were judged by v4.35.0, as Ernest asked (a kernel of 4.34.1 or later); the group's pin v4.34.0 was used for the controls only. The three targets were not rerun on 4.34.0.
2. **No `systemd-run` guard** against UNIX sockets (§3.4).
3. **My memory caps were wrong at first.** A 20 GB cap on a 31 GB machine that had 11 GB in use let the host run out of memory on 2026-11-29 at 04:00:56 UTC. The kernel killed my own nanoda process and nothing else. A second container of mine then competed with the Comparator run for the disk cache, and the export of the second target made no progress for almost six hours until I stopped it. Caps are now 16 GB and my jobs run one at a time; the launcher's comment says why.
4. **A demonstration I dropped.** I tried to show a Comparator built with Lean 4.32.0 itself accepting the proof of `False`. That older Comparator calls the exporter differently and failed for that reason. The direct test stands: plain Lean 4.32.0 accepts the file (`ledger/evidence/YM-R11/kernel-14576/`).
5. Attempt 3 of §3.5 ran outside Docker and outside any sandbox, on another machine and operating system.

## 4. Not done, not checked

- No verdict of a second kernel on any of the three targets.
- The three targets on the group's exact judge (v4.34.0) with real isolation.
- A rebuild of the project inside the sandbox.
- nanoda on the exports of the second and third targets.
- Whether `uniformE` was the limiting declaration in the long run, and whether that run would eventually finish.
- `lean4lean`, and any kernel not built on the Lean runtime other than nanoda.
- Whether Lean 4.35.0 contains every kernel fix released after 4.32.0 was not checked against the release notes one by one; 4.35.0 is later than all the fixes named in `ledger/findings/YM-R11-lean-4.32.0-kernel.md`.
- The exporter is trusted (§2).
- The `vintage` command of the submission (claim C28) is YM-A03's subject and was not examined here.

## 5. Questions

1. Run nanoda again on the Mac after the restart? The command is in the private restart note there. The stack sample reports a physical footprint of 58.7G, distinct from the 27.4 GB sampled RSS. Required headroom and completion time are unknown. Given §3.5, a longer run may still not finish; a more useful next step may be to ask nanoda's author about this one declaration, which would be a message leaving the local network and is your call.
2. Is a one-day rebuild of the project inside the sandbox worth it? It would close limit 2 of §3.4. My view: low value, because the verdict does not rest on trusting the build.
