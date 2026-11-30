# Finding: the submission's Lean version has a known kernel soundness bug, and the submission sends generated declarations to the kernel directly

Found 2026-11-29 during YM-R11, while comparing the verification practice around the Riemann-hypothesis proof with ours. Author: strategist session `claude-fable52-rh7k`. Not reviewed.

**This is not evidence of an error in the proof.** It changes what our own local checks are worth, and it gives task YM-A02 a concrete target and a control.

Paths are relative to `repos/`. `O` = `yang-mills-group/OpenAI-YM-20261028@3456e5e`, `G` = `yang-mills-group/YM@55ba9fc`.

## Facts

| # | Fact | Label | Evidence |
|---|---|---|---|
| 1 | The submission is pinned to Lean 4.32.0. | reproduced | `O:lean-toolchain` |
| 2 | In our image `ym-lean:4.32.0`, the kernel accepts the public reproducer of Lean issue 14576: `theorem boom : False`, with `#print axioms boom` reporting no axioms. Lean 4.35.0 rejects the same file. | reproduced | `ledger/evidence/YM-R11/kernel-14576/` |
| 3 | The Lean release notes for 4.32.2 (2026-07-28) say: "This point release fixes a soundness bug in the kernel. A malicious meta program can trick the kernel into accepting a proof of `False`, or any other theorem." The notes for 4.33.0 list the fix as "Soundness bug, affecting users of `comparator`", next to further kernel soundness fixes. The notes for 4.33.1 list more, among them one in the definitional-equality cache and one that let "a non-proof field be projected out of a value used as a `Prop`". | source-claims | <https://lean-lang.org/doc/reference/latest/releases/v4.32.2/>, `…/v4.33.0/`, `…/v4.33.1/`, read through a fetching subagent on 2026-11-29; the 4.33.0 page was read in part |
| 4 | The author of the kernel writes that the bug of issue 14576 "is only reachable through metaprogramming, by sending the inductive declaration to the kernel directly". | source-claims | <https://leodemoura.github.io/blog/2026-8-1-postmortem-for-kernel-soundness-bug-14576/>, same fetch |
| 5 | The submission contains one command that sends declarations to the kernel directly. `vintage` (`O:YM/UVExtension/Orchard/Barrel.lean:66`) copies a theorem or definition, replaces each constant and each projection structure name by its `Vintage.` variant where one exists (lines 36–40), and calls `Lean.addDecl` on the result (line 55). It sends theorem and definition declarations only (lines 58–64). No other Lean file of the submission contains `addDecl`. | reproduced | the file; `grep -rlE addDecl` over `O` |
| 6 | The command is invoked 27 times. 174 `Vintage.` declarations are in the set reached by the headline results, all with the witness `YM.SharpGram.habitat`; 34 more are outside it. | reproduced | `grep -rnE '^\s*vintage '` over `O`; `O:verification/declaration-usage.tsv`, column `status` |
| 7 | The review group's Comparator runs rechecked the exported proof with the kernel of Lean 4.34.0, on macOS, without process isolation and without a second kernel implementation. The project and the exporter used Lean 4.32.0. | source-claims | `G:docs/assessment-1.pdf` §9 ("the Comparator kernel used Lean 4.34.0 … An additional external kernel implementation was not used"); `G:submissions/openai-20261028/verification/tool-pins.json` |
| 8 | A text search of the assessment and of the group's documentation finds no mention of `vintage`, `addDecl` or metaprograms. | reproduced | `pdftotext G:docs/assessment-1.pdf - \| grep -i`; `grep -rni` over `G:submissions/openai-20261028/docs` |

## What follows

1. A build under Lean 4.32.0, and `#print axioms` run in it, do not by themselves exclude a proof of a false statement. Our local evidence is of exactly this kind: the axiom report of YM-O01 and the rebuild tree of YM-A01 both use the 4.32.0 kernel. The label **kernel-checked** for `YangMills.jointExistence` therefore rests on the review group's Comparator run (fact 7), which we have not reproduced.
2. That run used a kernel released after the fix of fact 3, so it covers issue 14576 for its three targets. Not established here: whether Lean 4.34.0 contains every fix of 4.33.1, and whether the later runtime fixes of 4.34.1 matter. A note in `homeowmorphism/riemann-hypothesis-original@cfabf56:verification/NOTES.md:140-144` says the 4.34.1 release notes describe two runtime bugs that "could potentially be turned into a proof of `False` in the official kernel with deliberately constructed input", and that kernels not built on the Lean runtime are unaffected. I did not open those release notes.
3. The route of the reproducer needs an inductive declaration sent to the kernel directly. `vintage` sends none, so that route is closed to it. I did not analyze whether another route exists, and I did not read the 27 invocations or the 174 generated declarations.

## Proposed actions

- **YM-A02:** run Comparator with a kernel of Lean 4.34.1 or later and with `nanoda` as second kernel, and add `ledger/evidence/YM-R11/kernel-14576/run.sh` as a fifth control: the pipeline that judges the proof must reject `Bug.lean`.
- **YM-A03:** add the `vintage` command to the statement red-team: list the 27 invocations, and for each generated declaration reached by a headline result compare its type with the type of its source.
- **Ledger:** claim C27 records the limit of our local kernel evidence.

GAP: no one has checked whether the group knew of issue 14576 when it chose its Comparator pin. The pin is later than the fix, which is what matters for the result.

## Update 2026-11-30 (YM-A02)

- "What follows" item 1 is resolved: Comparator with the kernel of Lean 4.35.0, on Linux with the real `landrun`, accepts `YangMills.jointExistence` and the two review targets (`notes/YM-A02-isolated-comparator.md`, claim C31).
- "What follows" item 2, first sentence, is now reproduced instead of inferred: the Lean 4.34.0 kernel, the 4.35.0 kernel and nanoda all reject a closed variant of the reproducer (claim C32). Comparator stops the verbatim reproducer earlier, because its export is not closed.
- The second kernel proposed for YM-A02 gave no verdict on the main theorem (claim C33).
- Item 3 and the YM-A03 action are unchanged: the `vintage` command has still not been examined.
