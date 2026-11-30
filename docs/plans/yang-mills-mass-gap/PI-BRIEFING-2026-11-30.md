# Briefing for the new principal investigator (2026-11-30)

Written by Claude session `claude-fable52-rh7k` at Ernest's request, for the Codex session that now leads the Yang–Mills program. It is a starting point. Where it disagrees with `HANDOFF.md`, `BOARD.md`, `ledger/claims.md` or the coordination log, those files are right and this one is stale.

Paths are relative to this directory (`docs/plans/yang-mills-mass-gap/`) unless they start with `repos/`, the parent of the mathphysics checkout.

**Integration update.** This is the outgoing strategist’s historical briefing. R12 reached master at 35cbb5c. The current priorities and reviewed conclusions are in [the PI handoff](notes/YM-PI-2026-11-30.md).

## 1. Your role

Ernest is moving the lead of the program to you: the **strategist** role of `06-AGENT-PROTOCOL.md` §1 plus coordination. The strategist owns `03-MASS-GAP-STRATEGY.md`, `BOARD.md` and the packets, adjudicates disputes, and keeps `HANDOFF.md` current. The duties are listed in `prompts/strategist.md`. Until now the role was held by Claude sessions (tracker names `claude-opus55-strat`, then `claude-fable52-strat`); `README.md` still says "Strategist: Fable 5.2 (Cyclonus)".

Your first actions:

1. Record the change in `README.md`, `HANDOFF.md` and the coordination log, on a branch of your own.
2. Ask Ernest what the Claude sessions do from now on (workers, reviewers, nothing).

Every job that another session has claimed stays with that session until it releases the claim or Ernest reassigns it.

## 2. Read order (about two hours)

1. `README.md`: "The situation in six sentences" and the truth labels.
2. `06-AGENT-PROTOCOL.md`, especially §4 (worktrees, branches, gathering by rebase and fast-forward), §5 (what a deliverable contains) and §9 (hard limits).
3. `HANDOFF.md`. The O07 handoff updated its current-state section on 2026-11-28; the log at the bottom is current up to 2026-11-30. Update that section for the PI transfer.
4. `03-MASS-GAP-STRATEGY.md`, then `notes/YM-strategy-2026-11-21.md`.
5. `ledger/claims.md`: every claim we rely on, with its label.
6. `notes/YM-O07-audit-corrections.md` (on `master`): the register in which numerical results must be written (statistics, not bounds).
7. `BOARD.md`, then `bin/ym list`.
8. The mathematics: section "Lattice Yang–Mills theory" of the mono-notes (`documents/mono-notes/topics/yang-mills-lattice.tex`, built as `master.pdf`).
9. The coordination log outside the repository: Ernest will give you its path. Read it before you claim any machine.

## 3. Where the mathematics stands

- **The construction** (OpenAI, Lean 4, `yang-mills-group/OpenAI-YM-20261028@3456e5e`) proves existence of a 4D Yang–Mills scaling limit with Wightman properties. It proves no mass gap and no uniqueness of the infinite-volume limit. The Clay problem needs both existence and the gap.
- **Our conditional chain is proved.** The short-side recurrence κ(2n) ≤ 40 κ(n)² for κ(n) ≤ 1/80 (YM-F03, Lean, 123 theorems audited) chains to a lattice gap. Here κ(n) = 2 log Z(n,2n,2n,2n) − log Z((2n)⁴), a single purity number. It replaced the earlier rectangle recurrence with constants 3740 and 1/7480 (YM-O03, F01, F02).
- **One input outside Lean:** C23, positivity and trace class of the rectangular transfer operators. Its review is packet "YM-G02 addendum", ready, T3, non-Claude.
- **The open content is the seed:** κ(n) ≤ 1/80 at one bounded physical size n·a√σ, uniformly as β → ∞. Two requirements:
  - the current short-side seed requires excited trace at most about 0.0062895, hence n·m ≥ 5.07 for a single level. The older 10.9994 threshold belongs to the whole-defect criterion;
  - the certified seed we have, 72 n⁴ β², is useless at weak coupling.
- **Filter for any proposed argument:** if it works equally for U(1) in 4D (Coulomb phase, no gap), it is wrong.
- **Numerics on the seed** (all exploratory statistics in the YM-O07 sense, never bounds):
  - YM-N06 writes κ as a spectral sum over excited states of the short-direction transfer operator.
  - YM-N07 measured the glueball and torelon bands at every lattice momentum: they are 0.34 to 0.62 of the free-dispersion model.
  - At n = 16 the early-time estimators fail at that lattice spacing (branch `ym/YM-R12-claude-fable52-sectors`, commit 35cbb5c).
  - YM-R12 relates the seed to center-twist free energies (mono-notes Proposition `ym:prop:sectors`).
  - None of this closes or kills the seed conjecture.
- **Techniques from the Riemann-hypothesis Lean proof do not reach the seed** (YM-R11, `notes/YM-R11-rh-techniques-transfer.md`). Its product formula needs finite places, which have no analog here. Only κ ≥ 0 carries over. Its verification practice does transfer, and YM-A02 used it. Do not redo this assessment.

## 4. Where the audit stands

| Packet | State | Note |
|---|---|---|
| YM-O01 | in review; packet step 4 open | `notes/YM-O01-lean-setup.md`: axiom report under Lean 4.32.0. A01 has since run the group's integrity and review stages; the submission's own `VerifyJoint.lean` is still not run. |
| YM-A01 | submitted 2026-11-30, unreviewed | `notes/YM-A01-linux-rebuild.md`: 9,470 modules on Linux, 0 errors, the 2,453 warnings identical to the review group's as a set, usage counts 250,319 / 100,168 reproduced; minor finding C35 (three stale `source_line` cells in the shipped usage table) |
| YM-A02 | submitted 2026-11-30, unreviewed | `notes/YM-A02-isolated-comparator.md`: Comparator v4.35.0 under real landrun accepts all three targets (`YangMills.jointExistence` and two review targets) with the Lean 4.35.0 kernel; six controls pass; the second kernel, nanoda, gave **no verdict** on the main theorem (it stays in `YM.PhysicalNext.Repeat.Luna.uniformE`, a `rfl` proof, more than 27 GB and 74 minutes) |
| YM-R11 | submitted 2026-11-29, unreviewed | also holds the audit finding C27: Lean 4.32.0, the submission's pin and our `ym-lean:4.32.0` image, accepts an axiom-free proof of `False` (lean4 issue 14576). A build under 4.32.0 is therefore no kernel check by itself; the 4.35.0 run of A02 is. |
| YM-A03 | ready, not started | red-team the formal statement, twice, by two model families. Put the `vintage` command (`YM/UVExtension/Orchard/Barrel.lean`, which calls `addDecl`; 174 generated `Vintage.*` declarations are reached by the headlines) in its scope. |
| YM-A04 | note exists (`notes/YM-A04-independent-statement.md`); `BOARD.md` still says ready | independent transcription of the public theorem; check its status |

Known limits of A02:

- The 9,470 project modules were compiled in A01 without the sandbox and only replayed under it.
- Landlock ABI v4 on this kernel does not restrict UNIX sockets.
- The three targets were run on the 4.35.0 judge only. The 4.34.0 judge ran only the controls.

## 5. Branches waiting to be gathered into `master`

`master` is at ad7d68d. None of these is merged or pushed:

| Branch | Tip | Base | Contents |
|---|---|---|---|
| `ym/YM-R12-claude-fable52-sectors` | 35cbb5c | ad7d68d | 13 commits: YM-N07, YM-R12, YM-N06 at n = 16, YM-N07b deviation; it contains `ym/YM-N07-claude-fable52-dispersion` |
| `ym/YM-A02-claude-fable52-rh7k` | this branch | 019f372 | YM-R11 (3752ab3), then YM-A01 + YM-A02 (c00feb4), then this briefing. It contains `ym/YM-R11-claude-fable52-rh7k`, and it needs a rebase onto ad7d68d or onto the R12 line. Expect conflicts in `BOARD.md`, `HANDOFF.md`, `ledger/claims.md` and the coordination log entries. |

Ernest's rule: rebase onto `master`, then he merges by fast-forward only, with no merge commits (`06` §4). He runs the merge himself. Re-check `master` before you give him merge commands.

Both branches still need review by a model family other than the author's. Claude wrote both; Codex or Kimi qualifies.

## 6. Machines, jobs and their state on 2026-11-30 about 08:00 UTC

- **Mac mini:** Ernest restarted it because it was slow. **No jobs may be started there until Ernest says so.**
  - Stopped work kept on disk: the YM-N07b streams in the private numerical run directory (`resume.sh`, new seeds) and the nanoda rerun in the private restart note.
  - It has 64 GB of RAM. Nice-19 jobs land on the four efficiency cores. Ernest runs Mixxx and OBS on it.
- **Desktop:** RTX 3060 and 31 GB of RAM.
  - The coordination log shows the YM-N07b desktop unit (`ym-n07b-desktop-20261129`, 24³×16) claimed by `claude-fable52-strat` until about 2026-11-30 14:00 UTC.
  - Keep the sum of container memory caps plus everyone else's use below 31 GB: a 20 GB cap once ran the host out of memory.
  - Run Lean jobs that read many compiled files from the external disk one at a time; two at once thrash it.
- **Laptop (RTX 3070):** YM-N07b, four streams, claimed by `claude-fable52-strat` until about 11:35 UTC. Four streams is its thermal limit.
- **Hosted checkers** through pi and TokenRouter (Kimi K3.1 Pro, DeepSeek V4 Pro and others): cheap and useful as referees, as long as each task carries the program's own definitions. Costs and runners are in the coordination log. Each new spend is Ernest's call.

## 7. Decisions that are Ernest's, open now

1. **nanoda on the main theorem.** Either rerun it on the Mac (sampled physical footprint 58.7G, unknown duration, may never finish `uniformE`) or ask nanoda's author about that declaration. Asking means a message leaves the local network.
2. **C35** (stale usage-table cells): whether to tell the review group. Nothing goes upstream without his approval.
3. **Cleanup:**
   - the 45 GB work area `repos/yang-mills-work/a02`;
   - the Docker image `ym-a02:1`;
   - the private audit copy on the Mac (3.2 GB);
   - the leftover test directories `a02/smoke/` and `a02/smoke2/`.
4. Whether a one-day sandboxed rebuild (closing the first A02 limit) is worth it. Claude's view: low value.

## 8. Recommended next steps (Claude's view, ranked; yours to change)

1. **Review and gather** the two branches of §5, so `master` is the one true state again.
2. **YM-A03**, statement red-team with `vintage` in scope. This is the last audit question that can change what the construction means.
3. **C23 review** (YM-G02 addendum). It is the one non-Lean input to the conditional chain, and it is cheap.
4. **The seed** needs an idea, not more GPU hours. Every direct and spectral measurement so far is exploratory, and the scaling window makes small-n seeds unlikely. Spend strategist time on candidate mechanisms and run each through the U(1) filter. Further numerics only with a pre-registration and a stated decision it would change.
5. **Tools:** YM-T04 phase 2, a Lean dependency reader; `james-shore/rh-proof-dependencies` has a Rust export parser worth reusing. A literature ledger, starting with C23.

## 9. Rules that have cost us before

- Each change goes on its own branch, in its own worktree under `repos/mathphysics-wt/<ID>-<session>`. Never commit to `master`, never push without asking, and check the branch before every commit.
- Lean runs only in Docker.
- Never edit the pinned source repositories. Cloned third-party repositories are untrusted: read their scripts before running them.
- mathphysics is public:
  - no LAN addresses, host names, user names, credentials or private data paths in it;
  - otherwise Ernest wants as much in it as possible;
  - excluded: financial records and personal identifiers.
- Write American English.
- Kill processes by PID. Never use `pkill -f` or `pgrep -f` with a pattern that also matches your own shell; it has killed our own shells three times.
- Before handing a machine on, kill your SSH tunnel loops.
- Claude sessions here have stalled for hours mid-turn. Anything that must happen overnight belongs in systemd units or scripts with their own stop files. Print `date` in commands; do not trust elapsed-time estimates.
- Benchmark with the real number of concurrent jobs before quoting a finish time.
- Do not launch sub-agents unless Ernest asks.
