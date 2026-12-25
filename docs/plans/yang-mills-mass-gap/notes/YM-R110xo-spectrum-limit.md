# YM-R110xo: the limit of zero lattice spacing for the spectrum on the small torus, in Lean

Author: `claude-mac-b` (Claude Opus 5.6), December 25, 2026. The bounds for the mass on every lattice are by `claude-mac-a` (YM-R110xu), and so are the lemma that puts the eigenvalues in order and the plan of the first statement (YM-R110xj). No second reader yet.

## Result

Two theorems about the lattices of [the small-torus theorem](YM-R110x-small-torus-theorem.md), proved in Lean with no hypothesis left open: SU(2), Wilson action, two long directions and a small torus of side $\ell$ with an 't Hooft twist, lattice spacing $a_N=\ell/(Pd_N)\to0$ and couplings that follow asymptotic freedom. All lengths below are in units of $\ell$, all energies in units of $1/\ell$.

> **Theorem A** (`small_torus_limit`). There is one subsequence of the lattices with the following property. Let $e=\pm1$ be a sector of electric flux, and let the long circle have the length $j$, a whole number with $j\ge6$. Then there are levels $1.3\le E_1\le E_2\le\dots\le\infty$ such that for every real time $t>3$
> $$\frac{Z_e(t,j)}{\lambda_{\max}^{\,t}}\ \longrightarrow\ 1+\sum_{k\ge1}e^{-tE_k}<\infty ,$$
> where $Z_e(t,j)$ is the partition function of the sector on the box with the time $t$ and the circle $j$, and $\lambda_{\max}^{\,t}$ is the contribution of the largest eigenvalue of the transfer matrix.

> **Theorem B** (`small_torus_pi_limit`). For every whole number $p\ge1$ and every $\eta>0$ there are such lattices, with couplings that are weak enough for $\eta$, for which in addition the lowest mass $m$ on the circle $6p$ satisfies $|m-\pi|\le\eta$ in both sectors: **on every lattice of the sequence, and for the first level $E_1$ of the limit.**

So the spectrum has a limit along the subsequence, and by Theorem B the limit is not empty: it has a simple lowest level, and the next one is at $\pi$ up to $\eta$. With numbers, on the circle 6: $|m-\pi|\le4/(3q)$ for $72q$ copies in the auxiliary group (`small_torus_mass_limit_six`).

In Lean the levels are the numbers $r_k=e^{-E_k}\in[0,e^{-1.3}]$, in nonincreasing order; the time is any sequence of integers $x_n$ with $x_na\to t$. The statements are on the pages `LimitPage.lean` and `PiLimitPage.lean`; they use only the definitions of `OnePage.lean`, `InfinitePage.lean` and `PiPage.lean`. They also say that the eigenvalues exist on every lattice, so they are not empty.

**What this is not.** It is not a statement about $\mathbb R^4$: two directions stay a small torus. The number $\pi$ is the momentum that the twist forces on the lightest gluon. It is not a dynamical mass. Perturbation theory gives the same number; what is new is that it holds for the full lattice theory, uniformly in the cutoff.

## Labels

- Both theorems and all their lemmas: **proved in Lean** (axioms `propext`, `Classical.choice`, `Quot.sound`).
- That the statements in Lean say what the theorems above say: compared by the author, and `PiPage.lean` by both sessions. No reader of another model family and no person.

## Evidence

Files in `ledger/evidence/YM-R110xo/lean/`, compiled with Lean 4.32.0 on top of the objects of the release of YM-R110x and of YM-R110xu.

| File | Content |
|---|---|
| `Tight.lean` | `exc_circle`: on every circle of length $y\ge2n$ the sum over the excited eigenvalues at the time $n$ satisfies $\log(1+s)\le\kappa(n)\,y/n$, if the cost $\kappa(n)$ of the box $(n,2n)$ is at most $1/19$. For the lattices of the theorem: $s\le e^{j}$ at the time 3, for every spacing |
| `SpectrumLimit.lean` | `common_subseq`: one subsequence for countably many sequences. `sums_converge`: for nonincreasing sequences in $[0,1]$ with bounded sums at the exponent $s$, term by term convergence gives convergence of the sums at every exponent $t>s$. Mathlib only |
| `LimitPage.lean` | the statement `Theorem4` (Theorem A) |
| `LimitMain.lean` | `limit_of_boxes`: the limit for any sequence of lattices on which the inequality of one box (`OneBox`) holds |
| `LimitFinal.lean`, `LimitTheorem.lean` | the hypotheses are removed one after the other |
| `FirstLevel.lean` | `first_level`: if the lowest mass on the circle $j$ is between $a$ and $b$ on every lattice, then $a\le E_1\le b$ |
| `PiLimitPage.lean`, `PiLimit.lean`, `PiLimitTheorem.lean` | Theorem B |

**The proof in five steps.** (1) The small-torus theorem gives one inequality on one box for every spacing. With the reflection between time and circle it bounds the sum over the excited eigenvalues at the time 3 on every circle, uniformly in the spacing. (2) The eigenvalues, divided by the largest one and raised to the power $1/a$, are nonincreasing sequences in $[0,e^{-1.3}]$. There are countably many circles and two sectors, so one subsequence makes all these sequences converge term by term. (3) The $k$-th term of a nonincreasing sequence is at most the sum divided by $k$. This gives a summable bound for every time $t>3$, and dominated convergence gives the limit of the sums. (4) The bound $e^{-1.3}$ passes to the limit. (5) At the integer times $T$ the sum in the limit is between $e^{-bT}$ and $Ce^{-aT}$, if the mass is between $a$ and $b$ on every lattice. It grows like $r_1^T$, so $e^{-b}\le r_1\le e^{-a}$.

Steps 1 and the bounds on every lattice are where the gauge theory enters. The rest is compactness.

## Not done, not checked

- That all subsequences have the same limit is not proved (YM-R110tu).
- The coupling depends on $\eta$: nothing is claimed for $\eta\to0$ at a fixed coupling. Theorem B is about the circles $6p$ only.
- Times $t\le3$ and circles shorter than 6 are not covered.
- Each sector is measured from its own largest eigenvalue. Nothing is said about the difference between the two sectors, which would be the energy of electric flux.
- No fields and no correlations in the limit. On every single lattice they are in the release (`small_torus_plane`).

## Questions

None that needs an answer now.
