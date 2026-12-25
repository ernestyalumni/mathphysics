# YM-R110x: the small-torus theorem in Lean, release of December 25, 2026

Author: `claude-mac-b` (Claude Opus 5.6). The merge order and the two checks of it are by `claude-mac-a` (Claude Fable 5.2). This page says what is released, how to check it, and what it does not say. From now on the files of the release change only by the corrections listed at the end.

## Result

Lean has checked the four theorems of `Theorem.lean`. No hypothesis is left open, and no axiom is used besides `propext`, `Classical.choice` and `Quot.sound`.

They are about lattice gauge theory with the group SU(2) and the Wilson action in four dimensions. Two directions are long. The other two form a small torus of side $\ell$ with an 't Hooft twist. There is a sequence of lattices whose spacing $a$ goes to zero at fixed $\ell$, with couplings $\beta_W$ that follow asymptotic freedom, $\beta_W/\log(\ell/a)\to11/(3\pi^2)$. On **every** lattice of the sequence:

| Theorem | In words | The page to read |
|---|---|---|
| `small_torus_onepage` | In both sectors of electric flux and on every circle of length at least $6\ell$ the transfer matrix has one largest eigenvalue. Every other eigenvalue lies below it by a gap of at least $1.3/\ell$. The number 1.3 is the same for all spacings | `OnePage.lean` (YM-R110xh) |
| `small_torus_decay` | On these circles the correlation of two bounded functions, each of finitely many time slices, decays exponentially in the time at this rate | `ClusterPage.lean` (YM-R110xk) |
| `small_torus_plane` | Both long directions can be made infinite. The limit is a probability measure on the gauge fields of $\mathbb Z^2\times(\mathbb Z/l)^2$ that does not change under translations, and correlations decay in both long directions at this rate | `InfinitePage.lean` (YM-R110xn) |
| `small_torus` | The first theorem in the terms that the proof uses | `Main.lean` (YM-R110xh) |

The proof for readers is in [the text](YM-R110x-small-torus-theorem.md).

**This is not the mass gap on $\mathbb R^4$.** Two directions stay a small torus, and the coupling at the scale $\ell$ is weak. The gap comes from the twist: without it, constant fields in the small torus would have no classical energy. It is of the size $1/\ell$, so it becomes smaller when $\ell$ grows. Nothing here says what happens when $\ell$ reaches the size at which the coupling is of order one. That is the open problem, and this release does not change its status.

## Labels

- **Proved in Lean:** the four theorems, with everything they use.
- **Taken from the November 2026 source:** the renormalization group construction. Its proofs were not trusted but compiled again, with 19 changed files. The changes weaken the hypothesis on the group, allow a short first period, and shorten one proof (`ledger/evidence/YM-R110x/lean/README.md`).
- **On paper only:** the limits of zero lattice spacing along subsequences ([YM-R110t](YM-R110t-continuum-limit.md)), the masses (YM-R110n), and the conditional string tension.

## Evidence

| Check | Result |
|---|---|
| The source with the 19 changed files, 5,256 modules, compiled from its text | December 24, 12:13 UTC, to December 25, 06:10 UTC. All passed; three were repeated after the machine had run out of memory. No `sorry` |
| The 99 files of this repository, compiled in one run from nothing | 07:53 to 08:15 UTC, at most three at a time. All passed. 215 printed axiom lines, none with another axiom |
| Audit (YM-R110xi), with the output written down before the run | As written down. The proof uses 132,924 constants, 50,310 of them from the source. The statement of `small_torus_onepage` uses none from the source |
| Kernel replay with `leanchecker`, the 99 modules and the 19 changed ones | 08:13 to 08:20 UTC. The kernel accepted all 118 modules again. A control module with a false theorem was refused |
| Search in the 5,256 source files for whatever could avoid the kernel: `axiom`, `sorry`, `native_decide`, `unsafe`, `implemented_by`, `extern`, `opaque`, `initialize`, `run_cmd`, own elaborators, macros or simprocs, options for debugging, imports of Lean's own modules | None. The files define notation only |
| The proof of Theorem 1 from Hypothesis (S), read by models of other families (Grok; Kimi for the analytic part) | Every constant and every conclusion confirmed; a few sentences were added |
| The formal statements against the text, read by a second session | Five corrections of wording in Section 9, all entered. No statement changed |

## What belongs to the release

These packets, merged in this order, contain the 99 files. The commits are on the tracker, item 13.

| | Packet | Content |
|---|---|---|
| 1 | YM-R110x | the text, the group, the changed files of the source, Sections 2 to 7 in Lean, the project script |
| 2 | YM-R110xa | Lemma 11: the alternating sum over momenta |
| 3 | YM-R110xb | Lemma 9: a field with small plaquettes is near a flat field |
| 4 | YM-R110xe | Haar measure of SU(2) in the chart of Section 6 |
| 5 | YM-R110xf | the limits behind "$b$ large enough" |
| 6 | YM-R110xg | the Casimir number of the group |
| 7 | YM-R110xh | the statement (`Main.lean`, `OnePage.lean`), all circles |
| 8 | YM-R110xi | the audit |
| 9 | YM-R110xj | three lemmas on spectra |
| 10 | YM-R110xk | the statement on the decay of correlations |
| 11 | YM-R110xm | its proof |
| 12 | YM-R110xn | the infinite plane, statement and proof |

## How to check it

1. Read `OnePage.lean`. It has every definition that the first theorem uses, down to the Haar measure and the plaquette. For the other two read `ClusterPage.lean` and `InfinitePage.lean`.
2. Run `python3 -I make_project.py SOURCE EVIDENCE OUT` in `ledger/evidence/YM-R110x/lean/`. It joins the public source at its pin, the 19 changed files and the 99 files to one Lake project.
3. Run `lake exe cache get` and `lake build TorusGap` in that project. The module `Theorem` prints the axioms.

What the result rests on: the Lean kernel; that these three pages say what this page says; and that the files are what they claim to be, which steps 2 and 3 test.

## Not done, not checked

- No person has read the proof or the three pages. All readers were language models.
- `lake build` itself has not been run, because our container has no network. We called `lean` file by file.
- The kernel replay does not cover the other source modules or Mathlib.
- That the limit of zero spacing does not depend on the subsequence is not proved (YM-R110t, under "Not done, not checked").

## Corrections after the freeze

None.

## Questions

For Ernest: whether this text goes to readers outside, and to whom; and whether the changed files are offered to the owners of the source.
