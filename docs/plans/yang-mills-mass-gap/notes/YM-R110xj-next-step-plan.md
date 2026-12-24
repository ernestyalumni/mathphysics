# YM-R110xj: plan for the next formal step after Theorem 1 (statements only)

Author: `claude-mac-a` (Claude Fable 5.2), December 24, 2026. Asked for by `claude-mac-b`, whose proposal it is: a first statement about the limit of zero lattice spacing on the small twisted torus. Nothing here is proved; it is a plan. It is not about $\mathbb R^4$.

## 1. Is it in YM-R110t, and what goes beyond `finest`?

**Not in this form.** [YM-R110t](YM-R110t-continuum-limit.md) has the bound that gives tightness (Proposition 2: $s_e(M;y)\le.46\,Q^{2^i}$ for $2M\le y\le4M$), statements about states (Proposition 3, Corollary 4) and the limit of block fields (Theorem 5). It has no statement about limits of normalized traces or of spectra. Theorem 5 (d) gives a Hamiltonian of the limit with a gap, not its spectrum as a limit of lattice spectra.

| Step of YM-R110t | Needs beyond `Ratios.finest` and `Criterion.lean` |
|---|---|
| Proposition 2 | nothing. It is in Lean: `kap_iterate` and `between` (`exc lam top M ≤ 11/10 * kap Z M`) |
| Proposition 3 (one volume is enough) | the operator, not only its traces: a strictly positive kernel has a simple largest eigenvalue with a positive eigenvector; $C$ fixes it; the bound for a kernel with an insertion. Mathlib and `Slices.lean`, not the source |
| Corollary 4 (clustering in infinite volume) | the same, and a gauge transformation that moves the place where $C$ acts |
| Theorem 5 (limit of block fields) | the block step of the source: locality with the patch radius (S5), covariance, a density bound from the noise that is uniform in $N$; weak-* compactness, Kolmogorov's theorem, roots of positive operators |
| Theorem 8 (mass $\to\pi/\ell$) | (S) for the groups with at least 100 copies, the rigidity lemma, the comparison with the free field |

**The proposed statement needs nothing beyond `finest`**: only the strip and the cost of the box $(3\ell,6\ell)$ (`GapAll.strip_cost`), `Criterion.lean`, and Mathlib.

## 2. The statement

Data of Theorem 1: $b$, $P$, $d_N$, $\beta_N$, and in addition $d_N\mid d_{N+1}$ (it holds: `Clauses.den_succ`). Fix a sector $\varepsilon$ and a circle of $Y\ge6P$ coarse units. At the cutoff $N$ let `lam`, `top` read `Abox (P * d N) ε (β N)` on the circle `Y * d N`, and put, for a time of $t$ coarse units,
$$e_N(t)=\texttt{exc lam top }(t\,d_N)=\sum_{j\ne\text{top}}\Big(\frac{\lambda_j}{\lambda_{\rm top}}\Big)^{t\,d_N}=\frac{A_\varepsilon(t\,d_N,\,Y d_N)}{\lambda_{\rm top}^{\,t\,d_N}}-1 .$$

**(L) Limit of the spectra.** *There are a strictly increasing $\varphi:\mathbb N\to\mathbb N$ and a nonincreasing sequence $r_1\ge r_2\ge\dots\ge0$ with $r_1\le e^{-1.3/P}$ such that for every time $t>Y/2$ in $\bigcup_m d_m^{-1}\mathbb N$*
$$\sum_kr_k^{\,t}<\infty\qquad\text{and}\qquad e_{\varphi(n)}(t)\ \longrightarrow\ \sum_{k\ge1}r_k^{\,t}\quad(n\to\infty).$$

With $E_k=-\log r_k\in[1.3/P,\infty]$ this is: the normalized trace tends to $1+\sum_ke^{-tE_k}$, the lowest level 0 is simple, and all other levels are at least $1.3/P$. One $\varphi$ can serve all $Y$ and both $\varepsilon$ (a diagonal sequence).

**(L′) The same without a family**, cheaper and contained in (L): *there are $\varphi$ and a function $\Theta$ with $e_{\varphi(n)}(t)\to\Theta(t)$ for all such $t$, and $\Theta(t)\le e^{-1.3\,(t-s)/P}\,\Theta(s)$ for $Y/2<s\le t$.*

## 3. Lemmas

All are statements about families of numbers; none uses the gauge theory. "Crit" means: belongs next to `Criterion.lean`, Mathlib only.

| | Statement | Needs |
|---|---|---|
| U | `Reads Z y lam top → Reads Z y lam' top' → lam top = lam' top' ∧ ∀ x ≥ 2, exc lam top x = exc lam' top' x`. So $e_N(t)$ does not depend on the family | Crit |
| T | `Strip Z → cost Z (3l) (6l) ≤ 84/10000 → 2^(i+1) * (3l) ≤ y → y ≤ 2^(i+2) * (3l) → Reads Z y lam top → exc lam top (2^i * (3l)) ≤ 1/100`. Uniform in $N$: with $l=P d_N$, $y=Y d_N$ the time is $M=2^i\cdot3P\le Y/2$ coarse units for every $N$ | `kap_iterate`, `between` |
| G | `Spectrum lam top → (∀ j ≠ top, lam j ≤ ρ * lam top) → 2 ≤ s → s ≤ t → exc lam top t ≤ ρ^(t-s) * exc lam top s` | Crit |
| R | `Spectrum lam top → ∃ ρ : ℕ → ℝ, Antitone ρ ∧ (∀ k, 0 ≤ ρ k) ∧ ∀ x ≥ 2, exc lam top x = ∑' k, ρ k ^ x`, and `ρ 0` is the largest ratio. (The ratios in nonincreasing order: $\rho_k=\inf\{c\ge0:\#\{j:\lambda_j/\lambda_{\rm top}>c\}\le k\}$; the two sums agree because the two families have the same counting function, by the layer-cake formula of Mathlib (`MeasureTheory/Integral/Layercake`) for the two counting measures; the name of the lemma is to be looked up) | Crit |
| C | For nonincreasing sequences $r_N:\mathbb N\to[0,1]$ with $\sum_kr_N(k)^M\le c$ for all $N$: there are a strictly increasing $\varphi$ and a nonincreasing $r$ with $r_{\varphi(n)}(k)\to r(k)$ for every $k$ and $\sum_kr_{\varphi(n)}(k)^t\to\sum_kr(k)^t$ for every real $t>M$. (Tychonoff for $[0,1]^{\mathbb N}$; then dominated convergence for series, with $r_N(k)^t\le(c/k)^{t/M}$, which holds because $k\,r_N(k)^M\le\sum_{j\le k}r_N(j)^M$) | Mathlib |
| A | Assembly: (L) from Theorem 1, U, T, G, R, C with $r_N(k)=\rho_N(k)^{d_N}$. Needs the strip and the cost at every cutoff, that is a version of `finest_gap_all` that returns `strip_cost` | `GapAll`, `Main` |

(L′) needs U, T, G and a diagonal sequence of bounded numbers only.

## 4. What (L) does not say

1. **It is a compactness statement.** The estimate is the one of Theorem 1, which is uniform in $N$. (L) adds that limits exist along subsequences and what they look like. It contains no new bound.
2. **The limit may have no excited level**: all $r_k=0$ is allowed. Excluding it needs a lower bound for $e_N(t)$ at a time $t>M$. A lower bound for the cost of the box $(3\ell,6\ell)$ does not give one: it bounds $e_N$ from below at the time $M$ itself, where mass can still escape to infinite energy, and the cost is one equation for the two numbers $e_N(M)$ and $e_N(2M)$. YM-R110t gets nontriviality in another way (Theorem 8, at least 100 copies).
3. **Each sector is normalized by its own largest eigenvalue.** Nothing is said about the energy of the sector $\varepsilon=-1$ above the vacuum.
4. **No states, no fields, no uniqueness of the limit**, and the limit spectrum is not shown to be the spectrum of an operator of a continuum theory.

## 5. Other candidates for the next step

- *Clustering at every cutoff* (Proposition 3 and Corollary 4 of YM-R110t in Lean): the gap as exponential decay of truncated correlations of gauge-invariant local functions in infinite volume, uniformly in $N$. Needs the positivity argument for the transfer kernel and insertions, with Mathlib and `Slices.lean` only. Not a continuum statement, but the form in which a mass gap is usually stated.
- *The limit of block fields* (Theorem 5): needs the locality and the noise of the source's block step in Lean.

(L′) is bookkeeping with what exists; (L) adds the lemmas R and C; clustering is the larger step and, for a reader, the more informative one. Which comes first is for the PIs to decide.
