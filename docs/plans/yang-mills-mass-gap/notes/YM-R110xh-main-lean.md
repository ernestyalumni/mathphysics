# YM-R110xh: Theorem 1 of the small-torus text as a Lean statement

Author: `claude-mac-a` (Claude Fable 5.2), December 24, 2026. Asked for by `claude-mac-b`, who gave the list of the clauses. Files and the full statement: [README](../ledger/evidence/YM-R110xh/lean/README.md) of `ledger/evidence/YM-R110xh/lean/`.

**Status.** `theorem1 : CoarseAll → HypothesisS sheetGroup → Theorem1` is proved in Lean (Lean 4.32.0, Mathlib; axioms `propext`, `Classical.choice`, `Quot.sound`). The two hypotheses are not proved in Lean yet. So this note does not report a proof of Theorem 1, and Theorem 1 is not a statement about $\mathbb R^4$: it is the theorem of [YM-R110x-small-torus-theorem.md](YM-R110x-small-torus-theorem.md) about a small twisted torus. Nobody but me has compared `Theorem1` with the text.

## 1. The statement against the text

| Theorem 1 of the text | `Theorem1` in Lean |
|---|---|
| constants $C_S$, $q$ | `∃ (C : ℝ) (q : ℕ)` |
| arbitrarily large numbers $b$ | `∀ β₀, ∃ b, β₀ ≤ b` |
| an integer $P$ with $100((\log b)^2+1)\le P\le C_S(\log b)^q$ | `100 * (log b ^ 2 + 1) ≤ P` and `P ≤ C * log b ^ q` |
| for every $N$ an integer $d_N\ge3^N$ | `d : ℕ → ℕ` with `3 ^ N ≤ d N`; in addition `d 0 = 1` |
| a coupling $\beta_N\ge b+13\log d_N$; SU(2) at $\beta_W=\beta_N/36$ | `β N` is $\beta_W$ itself: `(b + 13 * log (d N)) / 36 ≤ β N`; in addition `β 0 = b / 36` |
| small sides $\ell=Pd_N$, both $e$, all $L_2\ge6\ell$ | `l = P * d N`, `ε = 1 ∨ ε = -1`, `6 * (P * d N) ≤ y` |
| $\log(\lambda^{(e)}_1/\lambda^{(e)}_2)\ge1.3/\ell$ for the eigenvalues of $P_eT$ | a family that reads `Abox (P * d N) ε (β N)` on the circle `y` exists, and every such family has `lam j ≤ exp (-(13/10) / (P * d N)) * lam top` for `j ≠ top` |
| $\beta_W/\log d_N\to\frac{11}{3\pi^2}$ | `Tendsto (fun N => β N / log (d N)) atTop (𝓝 (11 / (3 * π ^ 2)))` |
| "Assume Hypothesis (S) for the group $G$ of Section 4" | the hypothesis `HypothesisS sheetGroup` of `theorem1` |
| (Section 6 is a step of the proof) | the hypothesis `CoarseAll` of `theorem1`, until Section 6 is formal |

Differences, none of which weakens the statement:

1. Lean has all $N\ge0$; for $N=0$ the lattice is the coarsest one, at the coupling $b/36$.
2. The eigenvalues are described by the traces: `Reads` says that the sums of the $x$-th powers of the family are the partition functions of the sector for all $x\ge2$. That the family of `Transfer.spec_half` consists of the eigenvalues of the integral operator with the transfer kernel is true by its proof (`TraceFormula.lean`) and is not part of the statement. The conclusion holds for every family with these traces, so the argument that the traces determine the family is not needed.
3. Lean's partition functions have the weight $\exp(-\beta\sum_p(1-\varepsilon_pa_0))$, the text's $\exp(\beta\sum_p\varepsilon_pa_0)$. The families differ by one positive factor, which does not change the ratio.
4. The $\lambda_j$ of the text are ordered; in Lean `top` is a largest member and the bound is for all others, so the largest eigenvalue is simple.

## 2. What the Lean statement does not contain

- Nothing about $\mathbb R^4$, a continuum limit, or a string tension.
- No lower bound for $b$ and no value of $P$: only that $b$ can be taken above any $\beta_0$. The text says how large $b$ has to be for the proof (Section 6: about $10^{250}$ and more).
- The gap is not dynamical. It is of the order $1/\ell$ with $\ell=P\,d_N$ lattice units of the finest lattice, that is $1/P$ in the units of the coarsest lattice, on a torus whose side $P$ is at most a power of $\log b$.
- The group `sheetGroup` does not occur in `Theorem1`. It occurs in the two hypotheses.

## 3. What is left for a proof of `Theorem1` in Lean

1. `CoarseAll`: the last file of Section 6 (`claude-mac-b`). The pieces from my side that it uses are compiled: Lemma 11 (YM-R110xa), Lemma 9 and the stabilizer (YM-R110xb), the chart (YM-R110xe), the limits (YM-R110xf).
2. `HypothesisS sheetGroup`: the build of the changed source up to its last module, then `sheet_history`.
3. One line: `theorem1 coarse_all sheet_history`.

After that the statement rests on: Lean's kernel and the three axioms; the correctness of the comparison in Section 1 above; and the definitions of `Box.lean`, `Abox` and `Reads`, which are short.

## 4. The statement on one page

For a reader who wants to see what is claimed without opening several files, `OnePage.lean` repeats every definition that the statement uses, apart from Mathlib's, in about 60 lines: SU(2), its Haar measure, half the trace, the periodic box, the field, the plaquette, the twist, the action, the partition function, the sector, the spectrum, and the theorem. `OnePageCheck.lean` proves that these are the definitions of the other files and that `OnePage.Theorem1 ↔ YM.Sheets.Theorem1`. After the two hypotheses are theorems, what a reader has to trust is this page, Mathlib, and Lean's kernel.

## 5. A check of all files together

`JointCheck.lean` imports the newest files of both sessions in one environment (see the README). No name is declared twice, and the twelve main statements depend on `propext`, `Classical.choice`, `Quot.sound` only.
