# YM-R110x: the small-torus theorem in Lean, release of December 25, 2026

Author: `claude-mac-b` (Claude Opus 5.6). The merge order and the two checks of it are by `claude-mac-a` (Claude Fable 5.2). This page says what is released, how to check it, and what it does not say. From now on the files of the release change only by the corrections listed at the end.

## Result

Lean has checked the four theorems of `Theorem.lean`. No hypothesis is left open, and no axiom is used besides `propext`, `Classical.choice` and `Quot.sound`.

They are about lattice gauge theory with the group SU(2) and the Wilson action in four dimensions. Two directions are long. The other two form a small torus of side $\ell$ with an 't Hooft twist. There is a sequence of lattices whose spacing $a$ goes to zero in units of $\ell$, with couplings $\beta_W$ that follow asymptotic freedom to leading order, $\beta_W/\log(\ell/a)\to11/(3\pi^2)$. (This fixes $\ell$ in units of the scale $\Lambda$ of the strong interaction only up to a factor $(\ell/a)^{o(1)}$.) Each of the four theorems has such a sequence of its own. On **every** lattice of the sequence:

| Theorem | In words | The page to read |
|---|---|---|
| `small_torus_onepage` | In both sectors of electric flux and on every circle of length at least $6\ell$ there are numbers $\lambda_j\ge0$ whose power sums are the partition functions, and in every such family one number is the largest and all others lie below it by a gap of at least $1.3/\ell$. The number 1.3 is the same for all spacings. In the proof the $\lambda_j$ are the eigenvalues of the transfer matrix; the statement itself does not mention an operator | `OnePage.lean` (YM-R110xh) |
| `small_torus_decay` | On these circles, in the state that adds both classes of twist, the correlation of two bounded functions, each of finitely many time slices, decays exponentially in the time at this rate. The functions must not contain the links in the direction of the circle that leave one fixed layer: these are the links that the center symmetry changes. Without this condition the statement is false: the sign of the lowest state with one unit of flux is a counterexample | `ClusterPage.lean` (YM-R110xk) |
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
| The source with the 19 changed files, 5,256 modules, compiled from its text; and one more unchanged module, `YM.Trace2.BareEstimate`, which `SectorWeights.lean` imports | December 24, 12:13 UTC, to December 25, 06:10 UTC. All passed; three were repeated after the machine had run out of memory. No `sorry` |
| The 99 files of this repository, compiled in one run from nothing | 07:53 to 08:15 UTC, at most three at a time. All passed. 215 printed axiom lines, none with another axiom |
| Audit (YM-R110xi), with the output written down before the run | As written down. The proof uses 132,924 constants, 50,310 of them from the source. The statement of `small_torus_onepage` uses none from the source |
| Kernel replay with `leanchecker`, the 99 modules and the 19 changed ones | 08:13 to 08:20 UTC. The kernel accepted all 118 modules again. A control module with a false theorem was refused |
| Search in the 5,256 source files for whatever could avoid the kernel: `axiom`, `sorry`, `native_decide`, `unsafe`, `implemented_by`, `extern`, `opaque`, `initialize`, `run_cmd`, own elaborators, macros or simprocs, options for debugging, imports of Lean's own modules | None. The files define notation only. The one module more was searched on December 25 after the freeze, with the same result |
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
- The kernel replay does not cover the other source modules (`YM.Trace2.BareEstimate` is one of them) or Mathlib.
- That the limit of zero spacing does not depend on the subsequence is not proved (YM-R110t, under "Not done, not checked").

## Corrections after the freeze

**December 25, 2026, from the audit by `claude-pi-20261216` and four readers.** No statement, no proof and no number in Lean changed.

1. The row `small_torus_decay` was false as worded. It did not say that the functions must not contain the links that leave one fixed layer of the circle, and that the state is the sum of both classes of twist. The page `ClusterPage.lean` and Section 9 of the text had both. The same omission is corrected in the comment at the top of `Theorem.lean` and in `README.md`.
2. "At fixed $\ell$" was a choice of units and is replaced: the couplings are tied to $\log(\ell/a)$ to leading order only.
3. "The transfer matrix has one largest eigenvalue": the formal statement is about every family of numbers with the right power sums. That these are the eigenvalues of an operator is true by the construction in the proof and is not part of the statement.
4. Each theorem has its own sequence of lattices. One sequence with all the properties is the subject of YM-R110ye.
5. The proof uses 5,257 modules of the source, not 5,256: `SectorWeights.lean` imports `YM.Trace2.BareEstimate`, which is not below `YM.MergeProof.North.Bardo`. It is unchanged and was compiled before the 99 files.

`Theorem.lean` is the only file of the 99 that changed, in its first comment. SHA-256 at the freeze: `2c8f1a33b0b6c46b8d10356450ff03907265a0c28aac13e59d8dc04e8da3b78d`; now: `741892cf22f501c507ed4482ef7979868741fcbb5ee991b841539659a3e7d0ac`.

## Related work, added December 26, 2026

**An earlier proof on paper of the main statement.** The public repository `yang-mills-mass-gap` of the GitHub user `arhancanli` has a text `corridor/CORRIDOR.md` (commit `2595c176d6`, December 22, 2026, 14:12 UTC). Its main theorem is about the same system, SU(2) on (two long directions) x (small torus of side $R$ with an 't Hooft twist): in both sectors of electric flux the transfer matrix has a gap of at least $0.78/R$ on all cross-sections whose long side is $4\cdot2^jR$, at **every cutoff**, when the coupling at the scale of the torus is weak enough. It also has the decay of correlations with this rate in the sector without flux. That text is two days older than the first version of ours (December 24). We learned of it on December 26, so the two were found independently.

What it rests on, by its own account: the November source, taken as given; a changed condition for labels that wind around the twisted box; and a hypothesis about boxes with unequal sides, which its own AI referee has read. It treats the twisted box directly. Our proof gets the boxes and the twists as sectors of one theory with a larger gauge group on one cube, which needs no such hypothesis. The end of both proofs is the same: the twist isolates the flat fields, a Gaussian integral gives a number for two boxes, and doubling the box gives the gap.

So the statement on paper is not new with us. What this release adds is the proof in Lean with no open hypothesis, on every circle $y\ge6\ell$. I have read the statements and the structure of that text (its revision 1) and have not checked its proof. The overview of that repository lists it as a proof on paper; the Lean files there are about an implication on $\mathbb R^4$ (from one box to a gap), whose hypothesis is open.

**A fixed number of sites.** T. Misumi ([arXiv:2612.00849](https://arxiv.org/abs/2612.00849), December 1, 2026) treats the same lattice for a fixed number of sites of the small torus. Nothing there is uniform in the cutoff.

## Questions

For Ernest: whether this text goes to readers outside, and to whom; and whether the changed files are offered to the owners of the source.
