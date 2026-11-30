# YM-A01 — Independent clean rebuild on Linux x86-64

Write-up by session `claude-fable52-rh7k`, 2026-11-30 UTC, at Ernest's request of 2026-11-28. The build itself was run earlier by two other sessions (§3.1); this note establishes what that build is from the tree, the logs and the container records, and compares it with the review group's record. Not reviewed.

Paths are relative to `repos/`. `O` = `yang-mills-group/OpenAI-YM-20261028@3456e5e`, `G` = `yang-mills-group/YM@55ba9fc`, `GP` = `G:submissions/openai-20261028`. `EV` = `ledger/evidence/YM-A01` of this plan.

## 1. Result

1. **The submission builds from source on Linux x86-64 with zero errors.** 9,470 project modules were compiled, each exactly once, by Lean 4.32.0 in Docker, starting from a clean clone at the pinned commit with only the Mathlib cache.
2. **The build's diagnostics are identical to the review group's.** Our logs hold 2,453 warnings in 1,063 files. As a set of (file, line, column, message) they are the same 2,453 that the group recorded on Apple Silicon: none missing, none extra.
3. **The declaration counts are reproduced from our own build.** The submission's usage program, run on our compiled files, reports 250,319 project declarations, 100,168 of them reached from the 17 headline results.
4. **FINDING (minor, no effect on any result).** The shipped table `O:verification/declaration-usage.tsv` was not generated from the shipped sources: three cells of its `source_line` column are off by two lines (§3.4).
5. The group's integrity check and its review-module audit both pass on our tree: 43 review modules compile against our build, and the 13 audited endpoints use only the three permitted axioms.
6. The build was not one uninterrupted run. A reboot ended the first session after 7,035 modules; a second session compiled the remaining 2,435. Wall time is therefore not comparable with the group's 184 minutes.

## 2. Labels

| Statement | Label |
|---|---|
| 9,470 modules compiled, each once, 0 errors | reproduced (two build logs, `EV/a01_counts.py`) |
| No compiled file predates the build; the source tree equals the pinned commit | reproduced (file times; `git status`; the group's integrity check) |
| Warnings identical to the group's as a set | reproduced (`EV/counts-2026-11-29.txt`) |
| 250,319 declarations, 100,168 reached, 9,469 modules in the usage table, 2,946 of them without a reached declaration | reproduced (`EV/usage/usage.log`) |
| The group's review-module audit passes on our build | reproduced (`EV/review/review-2026-11-30.txt`); it is an axiom report under Lean 4.32.0, see the last row |
| Three `source_line` cells of the shipped usage table disagree with the shipped source | reproduced (`EV/usage/declaration-usage.diff`; the source file) |
| Why they disagree (table made before a two-line edit) | inference; not established |
| Who ran the two build sessions | source-claims (tracker item 29; coordination log), except the second container's command, times and exit status, which are reproduced from Docker's record |
| The proof is correct | **not addressed here.** A build under Lean 4.32.0 is not a kernel check we can rely on by itself: see claim C27 and `notes/YM-A02-isolated-comparator.md` |

## 3. Evidence

### 3.1 What was built, by whom, how

| | Session 1 | Session 2 |
|---|---|---|
| Run by | session `workspace-4f` | Codex, after the reboot |
| Image, Lean | `ym-lean:4.32.0` | `ym-lean:4.32.0` |
| Command | `lake build WilsonReference WilsonConstruction` | the same |
| Network during the build | none | none |
| Start (UTC) | 2026-11-23 16:23 | 2026-11-26 03:09 |
| End (UTC) | 2026-11-24 12:05, exit status 137 | 2026-11-26 06:18, exit status 0 |
| Modules compiled | 7,035 | 2,435 |
| Peak memory of the container | 14.73 GiB (sampled every 30 s) | not recorded |
| CPU limit | none (12 threads) | 8 |
| Log | `EV/build-session1.log.gz` | `EV/build-session2.log.gz` |

Before session 1, `lake exe cache get` fetched the Mathlib cache in a container with network access (`EV/cache-session1.log`, `EV/run-session1.sh`); no project code runs in that step. The second log ends with `Build completed successfully (18126 jobs).`

Three facts make the two sessions one clean build:

- The tree is a git clone at `3456e5e` with no modified tracked file; the only untracked entries are `.lake/` and the second log.
- No `.olean` file is older than the start of session 1.
- The two logs name disjoint sets of compiled modules whose union has 9,470 elements (`EV/a01_counts.py` counts `Built` lines; a `Replayed` line in the second log repeats the stored messages of a module compiled in the first).

SHA-256 of every compiled `.olean`, taken on 2026-11-29 before any later run touched a copy of the tree: `EV/oleans.sha256.gz` (9,470 lines).

### 3.2 Our numbers against the assessment's (§9.1 of `G:docs/assessment-1.pdf`)

| Quantity | Assessment | Ours | Difference |
|---|---|---|---|
| Lean version | 4.32.0 | 4.32.0 | none |
| Platform | Apple Silicon | x86-64 Linux 6.8, Docker | by design |
| Project modules compiled | 9,470 | 9,470 | none |
| Errors | 0 | 0 | none |
| Lean source files matching the manifest | 9,477 | 9,477 `.lean` files; all 9,508 manifest entries match | none |
| Warnings | 2,453 | 2,453 | none |
| Files with warnings | 1,063 | 1,063 | none |
| Unused variables, section variables, simp arguments | 1,955 | 1,955 | none |
| Unused or unreachable tactics, unnecessary focus or simpa | 403 | 403 | none |
| Deprecated declarations | 66 | 66 | none |
| Other linter messages and tactic suggestions | 26 | 26 | none |
| Exponentiation left unevaluated | 2 | 2 | none |
| `Challenge.lean` `sorry` | 1 | 1 (`Challenge.lean:5:8`) | none |
| Project declarations | 250,319 | 250,319 | none |
| Reached from the 17 headline results | 100,168 | 100,168 | none |
| Wall time | about 184 minutes | 19.7 h + 3.15 h in two sessions | not comparable: interrupted, shared machine |
| External declarations at the boundary | 14,364 | not recomputed | see §4 |
| No project axiom, no `sorryAx`, no `unsafe`; 302 `._unsafe_rec` helpers | stated | not recomputed | see §4 |

The warning groups are ours classified by the group's own category for the same warning (`GP/evidence/historical/build/warning-details.json`), which is possible because the two sets are equal.

### 3.3 Integrity

`GP/scripts/verify.py integrity --source <our tree>`: passed. 9,508 submitted files match `GP/provenance/october-import.json`; the manifest `SOURCES.sha256` has SHA-256 `7b4aefb2…4d9329`; the 43 review modules match their manifest; the four Osterwalder–Schrader declarations match their upstream text (`EV/integrity-2026-11-29.txt`).

### 3.4 Usage tables, and the finding

`lake env lean -j1 -DmaxHeartbeats=0 verification/Usage.lean`, run on our compiled files with a writable copy of `verification/` (7 h 18 min, peak 7.2 GB; slow because another of my jobs competed for the disk):

    USAGE_PASS headlines=17 project=250319 used=100168 outside=150151 modules=9469 modulesWithNoUsedDeclaration=2946

- `module-usage.tsv`: byte-identical to the shipped file.
- `declaration-usage.tsv`: 250,316 of 250,319 rows identical. Three rows differ, in the last column only:

| Declaration (module `YM.Work.F05.PiDensity`) | Shipped `source_line` | Regenerated | Line in `O:YM/Work/F05/PiDensity.lean` |
|---|---|---|---|
| `lprodFin` (private) | 17 | 19 | 19 |
| `lprod` | 43 | 45 | 45 |
| `piDensity` | 51 | 53 | 53 |

**FINDING.** The shipped table disagrees with the shipped source for these three declarations. The four comment lines 15–18 of that file carry a copyright attribution ("Copyright (c) 2023 Xavier Roblot … See NOTICE"). A table made when that comment was two lines shorter would give exactly the shipped numbers; that explanation is an inference. Status, witness and user columns are unaffected, so no count and no dependency statement changes. The group's integrity check cannot see this: it compares the shipped table with its own hash, not with a regenerated one. Evidence: `EV/usage/`.

### 3.5 The group's review-module audit

`verify.py review` compiles the group's 43 review modules against our build and requires that the 13 audited endpoints depend only on `propext`, `Classical.choice`, `Quot.sound`.

**Passed** (2026-11-30, 54 minutes, in a container without network, our tree mounted read-only). All 43 modules compile without a warning or an error. The 13 endpoints are reported exactly once each, with the three permitted axioms and no other; so are all 96 axiom reports the modules print. The integrity check passes before and after. Output: `EV/review/review-2026-11-30.txt`.

### 3.6 The other stages of `verify.py all`

- `build`: not run through the script; the same `lake` command was run directly (§3.1).
- `tools`, `controls`, `comparator`: the script hard-codes the launcher `fake-landrun.sh`, that is, no isolation. These stages were replaced by YM-A02, which uses the real `landrun`; see `notes/YM-A02-isolated-comparator.md`.

## 4. Not done, not checked

- The submission's own verifier `VerifyJoint.lean` (the recheck of the 100,168 declarations, the 14,364 external declarations, the inventory of axioms, `sorryAx`, `unsafe`) was not run by me. YM-O01 ran an axiom report earlier.
- No single uninterrupted build exists, so there is no clean wall-time or peak-memory figure for the whole build. Session 2's memory was not recorded.
- I did not run the two sessions and did not watch them. What is reproduced is what the tree, the logs and Docker's record of the second container show.
- Whether `.olean` files are bit-identical to the group's was not checked (the group's package does not ship them).
- The explanation of the finding in §3.4 was not checked against any earlier version of the submission.

## 5. Questions

1. Should the §3.4 finding be passed to the review group? It is harmless, but it shows that one shipped verification artifact was stale, and their integrity check is blind to that kind of staleness. Reporting upstream is Ernest's call.
