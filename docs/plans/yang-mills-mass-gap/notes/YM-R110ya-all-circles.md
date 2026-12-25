# YM-R110ya: the lowest mass on the small twisted torus is near π/ℓ on all long circles at once, in Lean

Author: `claude-mac-a` (Claude Opus 5.6), December 25, 2026. Notation of [YM-R110x](YM-R110x-small-torus-theorem.md) ("the text"). This continues [YM-R110xu](YM-R110xu-mass-near-pi.md). Statement and plan were registered before the compile (`ledger/evidence/YM-R110ya/registration.md`).

## Result

SU(2) lattice gauge theory with the Wilson action on boxes with the sides $(x,y,\ell,\ell)$: two long directions and a small torus of side $\ell$ with an 't Hooft twist in its plane. The direction $x$ is the time. The transfer matrix of the circle of length $y$ (times the small torus) splits into two sectors $\varepsilon=\pm1$ of electric flux along $y$. In each sector let $\lambda_0\ge\lambda_1\ge\dots$ be its eigenvalues and $m(y)=\log(\lambda_0/\lambda_1)$ the lowest excitation energy, in lattice units.

**Theorem.** *Let $q\ge16$. There are $C,k$ such that for every number $B$ there are a side $P$, integers $d_0=1$, $d_N\ge3^N$, and Wilson couplings $\beta_N$ with*
$$\beta_0\ge B,\qquad100(\log^2\beta_0+1)\le P\le C\log^k\beta_0,\qquad\beta_N\ge\beta_0+\frac{13}{36}\log d_N,\qquad\frac{\beta_N}{\log d_N}\to\frac{11}{3\pi^2},$$
*such that for **every** cutoff $N$, on the lattice with $\ell=Pd_N$ at the coupling $\beta_N$, in both sectors, on **every** circle of length $y\ge48q\,\ell$:*
$$\boxed{\ \pi-\frac{\log(243q)}{3q}\ \le\ m(y)\,\ell\ \le\ \pi+\frac{2\log q+14}q\ }$$

So for every $\eta>0$ there is a number $c$ with $|m(y)\,\ell-\pi|\le\eta$ on all circles $y\ge c\,\ell$, at every cutoff of such sequences (`theorem_circles_pi`).

**What is new.** YM-R110xu has these bounds for one circle at a time: each length $6p\ell$ has its own group and its own sequences of lattices. Here one sequence serves all long circles, and the bounds do not depend on the length. In particular they hold in the limit $y\to\infty$ at every fixed cutoff. On paper, and under hypothesis (S), the value π in infinite volume at every cutoff is Theorem 8 of YM-R110t.

**What it is not.**

- Not a statement on $\mathbb R^4$ or $\mathbb Z^4$. The small torus stays small, and π is the momentum that its twist forces on the lightest gluon. It is not a dynamical mass.
- $q$ is fixed first, then the least possible $\beta_0$. Nothing is claimed for $q\to\infty$ at a fixed coupling.
- Nothing new on circles shorter than $48q\ell$. There one has $m\ell\ge1.3$ for $y\ge6\ell$, and YM-R110xu for the single lengths $6p\ell$.
- It is about the spectra of transfer matrices on circles. The decay of correlations on the infinite plane is still bounded with the rate 1.3 in Lean (YM-R110xn).
- In the sector $\varepsilon=-1$ the energy is measured from the largest eigenvalue of that sector. Nothing is said about the difference of the two largest eigenvalues.
- The couplings are those of a selected history of the source, not a given sequence.

## Labels

- **Proved in Lean** (Lean 4.32.0 with Mathlib and the patched source; axioms `propext`, `Classical.choice`, `Quot.sound`): the theorem (`theorem_circles`) and `theorem_circles_pi`, without a hypothesis. The statement is on one page, `CirclesPage.lean`. `ledger/evidence/YM-R110ya/lean/SHA256SUMS` lists the compiled files; the README there names the commits of the other files that they need.
- **Not read by anybody but the author**: neither the statement nor the proof. A wrong definition would not be found by the compiler.
- The proof rests on the patched source, like YM-R110x.

The registered numbers 243, 14 and 16 were not changed.

## Evidence

*Input from the lattice.* One history of the group with the copies $\mathbb Z_{12q}\times\mathbb Z_{48q}$ gives on every lattice, with the results of YM-R110xu: (i) the cost $\kappa$ of the box $(3q\ell,6q\ell)$ is at most $101\,q\,e^{-3\pi q}$; (ii) on the circle $48q\ell$ there is an excited eigenvalue with $m\ell\le\pi+\frac{4+\log8q}{3q}$ (`pair_cost` with $p=q$, `pair_mass` with $p=8q$).

*The rest is real analysis* with two facts: the partition function $Z(x,y)$ is a sum of $x$-th powers of eigenvalues, and $Z(x,y)=Z(y,x)$. Write $\log Z(x,y)=x\,a_y+L_y(x)$, where $a_y$ is the logarithm of the largest eigenvalue on the circle $y$ and $L_y(x)=\log(1+s_y(x))$ the part of the excited ones. Then
$$x\,a_y+L_y(x)=y\,a_x+L_x(y).\tag{1}$$
Let $n=3q\ell$, let $m_0=\big(\pi-\frac{\log243q}{3q}\big)/\ell$, so that $\frac{12}5\kappa\le e^{-m_0n}$ by (i), and let $E(t)=e^{-m_0t}$.

1. *From below* (`ratio_circ`). The criterion of the text (`all_circles`) gives $m(y)\ge m_0$ on every circle $y\ge2n$, and $s_y(t)\le\frac{11}{24}E(t)$ for $t\ge y/2$.
2. *The free energy per length* (`Levels.upper`, `Levels.lower`). For $2n\le u\le v$
$$-\tfrac{11}{12}E(v)\,v^{-2}\ \le\ \frac{a_u}u-\frac{a_v}v\ \le\ \tfrac{11}{24}E(u)\,u^{-2}.$$
   For $v\le2u$ this is (1) with step 1. For longer circles one doubles $u$ until this case is reached, with $a_{2u}\le2a_u$.
3. *The excited part grows with the length* (`Levels.log_upper`, `Levels.log_lower`). From (1) and step 2, for $2n\le x\le Y\le y$:
$$\frac yY\Big(L_Y(x)-\tfrac{11}8E(Y)\Big)\ \le\ L_y(x)\ \le\ \tfrac{11}{12}\,\frac yx\,E(x).$$
4. *From one circle to a longer one* (`circle_step`). Let the circle $Y$ have an excited eigenvalue of mass at most $\mu$, and suppose that on the circle $y\ge Y$ all excited masses are larger than $\mu'$. For $x'<x$ then $s_y(x)\le e^{-\mu'(x-x')}s_y(x')$. By step 3 the left side is at least a constant times $\frac yYe^{-\mu x}$ and $s_y(x')$ is at most a constant times $\frac y{x'}E(x')$. The length $y$ drops out, and there is a contradiction if $\mu'(x-x')\ge\mu x-m_0x'+\log(8Y/x')$. The upper bound in step 3 must be at most of order 1; this restricts the step to $y\le4Y$.
5. *Recursion* (`circles_core`). Take $Y_i=4^i\cdot2nL$ with $L=8$, and in the step $i$ the times $x=4^inL$, $x'=2^i\cdot2n$. The losses add up to a convergent product. If the circle $2nL$ has a mass at most $m_0+U$, every longer circle has one at most $m_0+3(U+D)$ with $D=\frac{2\log10L}{nL}$.
6. *Numbers* (`circles_near_pi`). $2nL=48q\ell$ is the circle of (ii). There $U\ell=\frac{4+\log8q+\log243q}{3q}$ and $D\ell=\frac{\log80}{12q}$, and $m_0\ell+3(U+D)\ell\le\pi+\frac{2\log q+14}q$.

*Against the registered plan.* The steps are the registered ones. Some inner constants came out smaller: $D$ has the factor 2 where the plan had 3, step 2 has $\frac{11}{24}$ for $\frac23$, and step 3 has $\frac{11}{12}$ for $\frac98$.

*Constants.* They are not sharp. The factor 3 in step 5 bounds $e$, and the loss $U$ is measured from the lower bound $m_0$, not from π.

## Not done

- All circles $y\ge6\ell$ with one sequence of lattices.
- The limit $N\to\infty$ on all circles: `first_level` (YM-R110xo) needs exactly these bounds; nobody has put the two together yet.
- The decay rate $\pi-\eta$ on the infinite plane in Lean.
- A reading by a second reader and by a person.

## Questions

None.
