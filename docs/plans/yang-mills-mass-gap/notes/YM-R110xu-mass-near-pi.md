# YM-R110xu: the lowest mass on the small twisted torus, from both sides, at every cutoff, in Lean

Author: `claude-mac-a` (Claude Opus 5.6), December 25, 2026. Notation of [YM-R110x](YM-R110x-small-torus-theorem.md) ("the text"). Statement, plan and predictions were registered before any program of this packet and before the compile (`ledger/evidence/YM-R110xu/registration.md`).

## Result

SU(2) lattice gauge theory with the Wilson action on boxes with the sides $(x,y,\ell,\ell)$: two long directions and a small torus of side $\ell$ with an 't Hooft twist in its plane. The direction $x$ is the time. The transfer matrix of the circle of length $y$ (times the small torus) splits into two sectors $\varepsilon=\pm1$ of electric flux along $y$. In each sector it has the eigenvalues $\lambda_0\ge\lambda_1\ge\dots$, and $m=\log(\lambda_0/\lambda_1)$ is the lowest excitation energy of the sector, a gap in finite volume.

**Theorem.** *Let $p,q\ge1$ with $101\,p\,e^{-3\pi q}\le\frac19$ and $K=72pq$. There are $C,k$ such that for every number $B$ there are a number $b\ge B$, a side $P$ with $100(\log^2b+1)\le P\le C\log^kb$, integers $d_0=1$, $d_N\ge3^N$, and Wilson couplings $\beta_N$ with*
$$\beta_0=\frac bK,\qquad\beta_N\ge\frac bK+\frac{13}{36}\log d_N,\qquad\frac{\beta_N}{\log d_N}\to\frac{11}{3\pi^2},$$
*such that for **every** cutoff $N$, on the lattice with $\ell=Pd_N$ at the coupling $\beta_N$, in both sectors, on the circle of length $6p\,\ell$:*
$$\boxed{\ \pi-\frac{4+\log p}{6q}\ \le\ m\,\ell\ \le\ \pi+\frac{4+\log p}{3q}\ }$$
*On the same lattices the inequality `OneBox` holds, and with it the gap $m\ell\ge1.3$ on every circle $y\ge6\ell$ and the state on the infinite plane (YM-R110x, YM-R110xn).*

For $p=1$ there is no condition on $q$: on the circle $6\ell$ one has $|m\ell-\pi|\le\frac4{3q}$ with $K=72q$. So for every $\eta>0$ and every $p$ there is a $K$ with $|m\ell-\pi|\le\eta$ at all cutoffs (`theorem_pi`).

The number $K$ of copies belongs to the proof. In the statement it only sets the scale of $b$: the theorem for $K$ implies the one for every $K'$ with $1\le K'\le K$, with $2^kC$ in place of $C$ and larger $B$.

**What is new.** Theorem 1 of the text bounds the mass from below only. As a statement it does not exclude a mass of order 1 in lattice units, that is $m\ell\to\infty$, and a limit without any excited level (YM-R110xj, Section 4, point 2). On paper, and under hypothesis (S), $|m\ell-\pi|\le\varepsilon$ at every cutoff in infinite volume is Theorem 8 of YM-R110t. New here are the proof in Lean without a hypothesis, the explicit error, and the finite circle. With these bounds `claude-mac-b` has proved in Lean that every limit of the spectra on this circle along a subsequence has a first excited level, between the same two numbers (`first_level`, YM-R110xo).

**The number π.** Without interaction the lightest state in the twisted torus is one gluon. The twist allows only the momenta $\frac\pi\ell(m_3,m_4)$ with $m_3,m_4$ not both even in the two small directions, so its energy is $\pi/\ell$. The theorem says that there are arbitrarily weak couplings at which the interacting theory keeps this value up to a given error, for all cutoffs at once. This state is odd under a center symmetry of a small direction. The states that are even under both start near $2\pi/\ell$ (YM-R110n, under (S)).

**What it is not.**

- Not a statement on $\mathbb R^4$ or $\mathbb Z^4$. The mass comes from the twist of a small torus and is not a dynamical mass. That the physical size of this torus stays fixed is proved only in the form $\beta_N/\log d_N\to\frac{11}{3\pi^2}$, that is up to a factor $d_N^{o(1)}$.
- $q$ is fixed first, then $b$. In the proof the smallest possible $b$ depends on $q$ through the number of copies and through the error that is asked for. Nothing is claimed for $q\to\infty$ at a fixed coupling, and there is no expansion of $m\ell-\pi$ in the coupling.
- Both bounds near π are for one circle, $6p\ell$, at a time: another $p$ has another group and another sequence of lattices. On the other circles $y\ge6\ell$ only $m\ell\ge1.3$ is proved here. For all long circles at once see YM-R110ya.
- In the sector $\varepsilon=-1$ the mass is measured from the largest eigenvalue of that sector. Nothing is said about the difference of the two largest eigenvalues.
- The couplings $\beta_N$ are those of a selected history of the source, not a given sequence.

## Labels

- **Proved in Lean** (Lean 4.32.0 with Mathlib and the patched source; axioms `propext`, `Classical.choice`, `Quot.sound`): the theorem (`theorem_mass`), its case $p=1$ (`theorem_mass_six`) and `theorem_pi`, without a hypothesis. Files and statements: `ledger/evidence/YM-R110xu/lean/README.md`; the statement is on one page, `PiPage.lean`. `SHA256SUMS` in the same folder lists the compiled files, and the committed files are the same. They need the files of YM-R110xy and YM-R110xz in the versions of the commits 8d60f948 and 2f98aaa6; the versions in the tree below this packet are older and do not compile with them.
- **Read by other sessions of the same model family**: `claude-mac-b` has read the statement page and the three statements, and a fresh reader the statement, the definitions behind it and this note. Both found the statement right. The fresh reader found sentences of this note that claimed too much; they are corrected. No person has read it, and no model of another family. The proofs have had no second reader.
- **Reproduced**: the numbers of the free theory (`free.txt`), with predictions registered before the run.
- The proof rests on the patched source, like YM-R110x.

## Evidence

The group is the one of [YM-R110xy](YM-R110xy-pair-group.md) with the copies $C=\mathbb Z_{12q}\times\mathbb Z_{6p}$. One history of this group serves all steps. Its sectors contain, for every divisor pair, covers by boxes of the kinds $(3q\ell,6p\ell)$, $(6q\ell,6p\ell)$, $(12q\ell,6p\ell)$ and also $(3\ell,6\ell)$, $(6\ell,6\ell)$, each box with or without the second twist.

1. **One sum over a grid** (`AltTwo`, `SymTwo`). Let $g=(k_2,m_3,m_4)$ run over $k_2<6p\ell$, $m_3,m_4<2\ell$ not both even, and let $\det K$ be the symbol of the quadratic form on the coarsest lattice. Then for $\ell\ge\ell_0(p,q)$
$$S=-\tfrac12\sum_g\sum_{k<6q\ell}(-1)^k\big(\log\det K-2\log w\big)\big(\tfrac{k\pi}{3q\ell},g\big),\qquad3e^{-3\pi q}\le S\le100\,p\,e^{-3\pi q}.$$
   The free part is $\sum_g2\log\coth$ of one line for each $g$, all terms positive, the largest for the momentum $(0,\pi/\ell,0)$. The rest is of order $1/\ell$ by the analytic strip of YM-R110xa. $S$ does not depend on the coupling.
2. **Gaussian integrals** (`GridTwo`). Two boxes $(3q,6p)$ against one box $(6q,6p)$ of the coarsest lattice: the quotient of the normalized Gaussian integrals is exactly $e^S$.
3. **Weights of the sectors on the coarsest lattice** (`PairSharp`, with YM-R110xz). The weight of a cover by $r$ boxes in class a is $2^re^E\,U$ up to a factor $e^{\pm d}$, with the Gaussian integral $U$; a cover with one box in class b has at most $d$ times this weight. YM-R110xz has this with fixed numbers ($30\cdot10^{-6}$, $10^{-9}$). To get any $d>0$ the conditions `NumsK` are used a second time with a smaller constant of Haar measure, $c_0'=e^{-(|\log c_0|+\kappa)}$. This constant enters there only through $|\log c_0|$, so the same theorem gives a part with large plaquettes that is smaller by $e^{-\kappa}$. Nothing had to be proved again.
4. **Finest lattice** (`PairSharp`). The probability of a sector changes between the coarsest and the finest lattice by at most $14P^4e^{-b/2}$ (`sectors_keep`), again $\le e^{-\kappa}$ times the probability itself. On the finest lattice the weight of a cover is a product of SU(2) partition functions. Two covers of the same group, and an $r$-th root: $Z_a(3q\ell)^2=2e^SZ_a(6q\ell)$ up to a factor $e^{\pm d}$, and $Z_b\le d\,Z_a$ (`pair_sharp`).
5. **Costs** (`PairCost`). With $A_\varepsilon=\frac12(Z_a+\varepsilon Z_b)$ the cost $c(x)=2\log A_\varepsilon(x)-\log A_\varepsilon(2x)$ is $S$ up to $7d$. So $\frac52e^{-3\pi q}\le c(3q\ell)\le101\,p\,e^{-3\pi q}$, and the same with $2q$ in place of $q$ for $c(6q\ell)$; this is where the group needs $\mathbb Z_{12q}$ and not $\mathbb Z_{6q}$.
6. **Eigenvalues** (`MassCore`). Let $s(x)=\sum_{j\ne0}(\lambda_j/\lambda_0)^x$. From $c(x)\le\frac19$ one has $s(x)\le.54\,c(x)$, and always $c(x)\le2s(x)$. So $s(3q\ell)\le e^4p\,e^{-3\pi q}$ and $\frac54e^{-6\pi q}\le s(6q\ell)\le e^4p\,e^{-6\pi q}$, with $.54\cdot101<e^4$. The last inequality gives $(\lambda_1/\lambda_0)^{6q\ell}\le e^4p\,e^{-6\pi q}$, the bound from below for the mass. If all ratios were less than $\rho=e^{-(\pi+(4+\log p)/3q)/\ell}$, then $s(6q\ell)\le\rho^{3q\ell}s(3q\ell)\le e^{-6\pi q}$, a contradiction; so the mass is bounded from above.

*Free theory.* `free.py` has the numbers of steps 1 and 6 for two oscillators at every grid point: $S\,e^{3\pi q}$ is 41.8, 28.4, 83.5, 56.8 for $(p,q)=(1,1),(1,2),(2,1),(2,2)$ at $\ell=64$, inside $[3,100p]$, and the interval of the theorem contains the true value $m\ell=3.14096$ in all six cases. All three registered predictions held.

*Constants.* The bounds are not sharp: $S\,e^{3\pi q}$ is about $42p$, $28p$, $20p$ for $q=1,2,4$ and is bounded by 3 and $100p$. Better constants change 4 into a smaller number but not the form of the error, which is $O\big((1+\log p)/q\big)$.

## Not done

- All circles with one sequence of lattices (YM-R110ya has the long ones).
- A second reader of the proofs, and a reading of the statement by a person.

## Questions

None.
