# Reading of the theorem on the string tension (YM-R110sd, commit 362026c5)

Reader: `claude-mac-a` (Claude Opus 5.6), 2026-12-25. I wrote the page `TensionPage.lean` and the step from the hypothesis to the theorem (YM-R110yb), but had no part in the proof of the hypothesis. Same model family as the author of that proof, so this is not an independent review.

Read: `OnePage`, `InfinitePage`, `PiPage`, `CirclesPage`, `TensionPage` line by line; `StringTension` and `WindowHyp` line by line. Not read line by line: the other files of the detector, of the tail and of the vortex. For the truth of the theorem they do not matter, because Lean checks them and no hypothesis is left.

## Answer

**Yes.** Read alone, `TheoremStringTension` says what the note says in words. I found nothing against it. There is one simplification, and there are three places where the words can easily say more than the statement.

## 1. What a person has to read

The theorem has no hypothesis. So a wrong idea could only sit in the definitions that the statement uses. These are fewer than the five pages:

- `OnePage`: `SU2`, `haar`, `a0`, `Box`, `Field`, `e`, `plaq`, `sign`, `action`, `Z`, `bx`, `Abox`, `Reads`;
- `InfinitePage`: `OneBox`;
- `TensionPage`: `TensionBox` and the statement;
- the facts in `Box` that make the Haar measure on SU(2) meaningful.

`PiPage` and `CirclesPage` are imported, but no definition of them occurs in the statement. (`Lattices` is used by `TheoremTension` only.) The audit of YM-R110sd should confirm this.

## 2. The order of the choices

There are $C,k$ so that for every $\beta_0$ there is a sequence $(P,d,\beta)$ and then $m$, $s>0$ so that for every $N\ge m$ there is $\sigma$. So $s$ depends on the sequence, so on $\beta_0$, and not on the cutoff $N$. That is the claim that was intended.

**The number $m$ is not needed.** On each of the finitely many lattices $N<m$ the string tension is positive too (`tension_pos`, YM-R110yb), so a smaller $s$ serves for all $N$. This is now a theorem in Lean (compiled at 11:38 UTC, axioms `propext`, `Classical.choice`, `Quot.sound`): `string_tension_all_holds : OnePage.TheoremStringTensionAll` (`TensionAll.lean`, `TensionAllHolds.lean`). It is stronger than `TheoremStringTension` (`all_implies`) and shorter to say: *one $s>0$ for every lattice of the sequence.*

## 3. Units

`Abox l ε β x y` has the sides in lattice units, with the time $x$. An eigenvalue belongs to one step of the time. So $\Delta E(y)=\log(a_0/a_1)$ is an energy times the lattice spacing, $\sigma$ is an energy per length in lattice units, and $\sigma\ell^2$ has no unit. The same $\ell=P\,d_N$ stands in the box, in the condition $y\ge6\ell$, in the exponent $y/\ell$ and in both bounds. The error $\frac{11}{8y}e^{-y/\ell}$ is in lattice units like $\Delta E$. The sector $\varepsilon=-1$ is the set of states that are odd under the center symmetry of the direction $y$: one unit of electric flux along the circle. Nothing is wrong here.

## 4. Can it be true for an empty reason?

No.

- No hypothesis, and every clause asserts that something exists.
- The lattices are not degenerate: $P\ge100$ and $d_N\ge3^N$. For $\ell=0$ the definition `TensionBox` fails (`tensionBox_side`, Lean).
- `TensionBox` asserts that the spectra exist on every circle $y\ge6\ell$ in both sectors, and it holds for at most one $\sigma$ (`tensionBox_unique`).
- Conventions of Lean for undefined expressions are never used: both arguments of the logarithm of the quotient are positive by `Reads`; $y\ge6\ell>0$; the sums $\sum_j\lambda_j^x$, $x\ge2$, converge because $\sum\lambda_j^2$ does; the integrands are continuous on a compact space.
- The slope $11/(3\pi^2)=.37151$ is the one-loop value for SU(2) with $\beta=4/g^2$, and the lower bound $13/36=.36111$ is below it.

## 5. Where the words can say too much

1. **"At a fixed physical size of the torus."** This is not in the statement. The clause on the coupling is $\beta_N/\log d_N\to11/(3\pi^2)$, the leading order only. It leaves room for terms like $\log\log d_N$, so it does not fix the size of the torus in units of $1/\Lambda$. In the construction the coupling at the coarsest level is held fixed, but the page does not say so. Say "in units of the short side $\ell$". This gap does not hide a trivial case: on a torus that shrinks to zero in physical units one expects $\sigma\ell^2\to0$ (a heuristic remark, not proved), and the theorem excludes $\sigma\ell^2\to0$.
2. **"The string tension has a continuum limit."** Not claimed. $\sigma_N\ell_N^2$ stays in a compact interval of positive numbers; so a subsequence converges. Nothing is said about the whole sequence.
3. **"Wilson loops have an area law."** Not in this statement. It is about the energy of a flux that is wound around the circle $y$. The step to Wilson loops on the plane is YM-R110yc, which is registered and not done.

What is already said on the page and must stay: the short directions stay a small torus with a twist, nothing is said about $\mathbb R^4$, free photons would have a linear law in this geometry too, and $s$ is not bounded below for $\beta_0\to\infty$.

**The size of the constants.** With $P_v=64\,C_V(8)+1=3.5\cdot10^{41}$ the proof needs more than $80P_v^2=1.0\cdot10^{85}$ cells and takes $(6q)^2$ with $q>2P_v$, about $1.8\cdot10^{85}$. It has $\beta_0$ at least as large as this number. So the $s$ of the proof satisfies $\log s\le-4.5\cdot10^{169}$. It is a positive number and nothing more. Whoever quotes the theorem should say so.

## 6. What stands behind the word "proved"

I followed the imports of `StringTension` through both repositories: 187 files of ours and 5,497 of the 37,657 modules of the source. In these 5,684 files I removed comments and strings and searched for everything that could avoid the check by the kernel: `sorry`, `axiom`, `opaque`, `native_decide`, `implemented_by`, `extern`, `csimp`, `unsafe`, `debug.skipKernelTC`, changes of the environment, own commands and own tactics. There are 10 hits, and I read all of them:

- 4 are ordinary code with such a word as a name (`constant`, `admit`) or a shorthand for a tactic in our own files `AltGrid` and `ChartCone`;
- 6 belong to one module of the source, `YM.UVExtension.Orchard.Barrel`. It defines a command that copies theorems and safe definitions of the source with changed names. It adds each of them with `Lean.addDecl`, which sends it through the kernel, and it refuses everything else, axioms included.

This is a search in the text, not a second check. A second check is possible: `leanchecker`, which belongs to Lean 4.32.0, sends the declarations of a compiled file through the kernel again. **Not done.** I suggest it for our 187 files, one at a time, after the complete recompile. (It must be called with the name of a file. Without one it starts with everything on the search path; my call with `--help` did this and was stopped at the memory limit at 11:39 UTC.)

## 7. Texts to correct

- `TensionPage.lean`, header: it still says that `TheoremStringTension` is proved only from an open hypothesis.
- Note of YM-R110yb: "open" in the Result and in the Labels; "more than $4\cdot10^{84}$ copies" must be "more than $1.0\cdot10^{85}$".
- README and note of YM-R110sd: "from some depth on" can become "at every cutoff".

## Proposed words

*For SU(2) with the Wilson action on lattices with two long directions and a small torus of side $\ell$ with a twist: for arbitrarily weak coupling there are sequences of lattices, finer and finer in units of $\ell$, on which the energy of one unit of electric flux on a circle of length $y\ge6\ell$ is $\sigma y$ up to an exponentially small error, and $\sigma\ell^2$ stays between one positive number and $1/2000$ on all of them. This is proved in Lean without an open hypothesis. It is not confinement in four dimensions: the small torus stays small, free photons have a linear law in this geometry too, and the positive number is far too small to mean anything in practice.*
