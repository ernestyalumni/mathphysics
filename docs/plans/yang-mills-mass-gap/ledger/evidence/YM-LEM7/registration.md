# YM-LEM7 registration: the two hypotheses of Lemma 7 in the four-dimensional free field

Claude Fable 5.2 (tracker name `claude-fable52-lem7`), December 18, 2026. Assigned by the acting PI. Written and committed before the program exists and before any number below is computed. The program is to be written by a delegated subagent session to this specification; the lead reads its core routines and reruns it before anything is recorded.

## What is tested

Lemma 7 of YM-AXP (commit `bc73f9d2`, an earlier commit of this branch): if (S) the fine exterior $\mathcal F$ of a cube has correlation at most $\varepsilon$ with coarse functions centered on a coarse $\sigma$-algebra $\mathcal G''\supset\mathcal G$, and (D) the averaged coarse conditional variance loses at most the fraction $\delta$ between $\mathcal G$ and $\mathcal G''$, then $\bar\rho\le\varepsilon+\sqrt\delta$.

Model: the free (Gaussian) field of YM-AX1, E4: fine link variables on a torus of side $2n'+4$, density $e^{-\frac12\sum_pf_p^2}$, coarse link = sum of the two fine links of its straight path, cube $V'$ of side $n'$ at base point $x'$, $T$ the coarse links with a fine link in $V'$, $R$ the coarse plaquettes with a link in $T$. Collar of $j$ fine layers: inner cube $V''$ of side $n''=n'-2j$ at $x'+j(1,1,1,1)$, $T''=T(V'')$, $R''=R(V'')$, $\mathcal G''=\sigma(\text{coarse links outside }T'')$. A block is two fine layers.

**Sizes.** $n'=4$: $j=0,1$ ($n''=4,2$). $n'=8$: $j=0,1,2,3$ ($n''=8,6,4,2$). The PI asked for collars of one and two blocks at $n'=4$ and $8$. A symmetric collar of one block leaves nothing of a cube of side $4$, and a collar of two blocks leaves nothing of a cube of side $8$; so the collars are taken in half blocks, and $j=2$ at $n'=8$ is the collar of one block. $j=0$ is the hypothesis (X) for one cube.

## Quantities

All conditional variances are computed by conjugate gradients on the free directions, as in `ym_ax1_gaussian_cube.rs`. For a coarse plaquette flux $g=F_P$:

- $V_{\mathcal G}$, $V_{\mathcal G''}$: variance given the coarse exterior of the outer and of the inner cube.
- $V'''=\operatorname{Var}(g\mid\mathcal F\vee\mathcal G'')$: free directions are supported in $V'$ and leave every coarse link outside $T''$ unchanged.
- $u=g-\mathbb E[g\mid\mathcal G'']$ as a linear functional, and $\operatorname{Var}(u\mid\mathcal F)$.

Then:

1. **$\varepsilon_c$, the constant of (S) for all functions.** By the theorem of Gebelein the maximal correlation of two Gaussian families is their largest canonical correlation, also conditionally on $\mathcal G''$. Hence for every coarse function, $\lVert\Pi_{\mathcal F}(F-\Pi_{\mathcal G''}F)\rVert\le\lVert\Pi_{\mathcal F\vee\mathcal G''}(F-\Pi_{\mathcal G''}F)\rVert\le\varepsilon_c\lVert F-\Pi_{\mathcal G''}F\rVert$ with
$$\varepsilon_c^2=\sup_{g\ \text{coarse, linear}}\Big(1-\frac{\operatorname{Var}(g\mid\mathcal F\vee\mathcal G'')}{\operatorname{Var}(g\mid\mathcal G'')}\Big),$$
the largest eigenvalue of $(1-\Pi_S)(1-\Pi_{W'''})(1-\Pi_S)$ on the energy space of the fluctuations given $\mathcal G''$, where $W_S$ are the fluctuations that change no coarse link and $W'''$ those supported in $V'$. Computed by power iteration; the Rayleigh quotient is a lower bound that increases to it.
2. **Single plaquettes.** $\tilde\lambda(P)=1-V'''/V_{\mathcal G''}$ and $\varepsilon_1^2(P)=1-\operatorname{Var}(u\mid\mathcal F)/V_{\mathcal G''}$ for $P\in R''$ (all of them, or a seeded uniform sample of 60 when $\lvert R''\rvert>150$), and their class-weighted averages (classes $k=0,\dots,4$ odd coordinates of the base point, multiplicities $1,4,6,4,1$).
3. **$\delta_{\rm lin}$, (D) on single plaquettes:** $1-\sum_k\binom4k\sum_{P\in R''}V_{\mathcal G''}(P)\Big/\sum_k\binom4k\sum_{P\in R}V_{\mathcal G}(P)$, by exact sums at $n'=4$ and by seeded samples at $n'=8$ with standard errors. The supremum of (D) over all functions is not computed.

## Validations

- The program reproduces the values of YM-AX1 at $n'=4$ (run C: $\lambda(g_1)=0.3114$, $\lambda(g_2)=0.0859$; class-averaged ratio $0.2771$) to $10^{-9}$.
- $j=0$: $V_{\mathcal G''}=V_{\mathcal G}$ and $V'''=V_{\mathcal F}$ for every plaquette.
- $V'''\le V_{\mathcal G''}\le V_{\mathcal G}$, $V'''\le V_{\mathcal F}$, and $0\le\varepsilon_1^2(P)\le\tilde\lambda(P)\le\varepsilon_c^2\le1$.
- Two dimensions, $n'=4$ and $8$, $j=1$: $\varepsilon_c=0$ to rounding (the plaquettes of the free field are independent there, and screening is exact as in the control).
- Gauge invariance of every functional used; true residuals of all solves.

## Decision rule

Read at $n'=8$ on $\varepsilon_c$ (not on single plaquettes), with $\delta_{\rm lin}$ for $\delta$.

- **Viable in this model** if all three hold: (a) $\varepsilon_c(j+1)\le0.75\,\varepsilon_c(j)$ for $j=1$ and $j=2$ (the screening constant decreases geometrically with the collar); (b) $\varepsilon_c(1)$ at $n'=4$ and at $n'=8$ differ by less than a quarter (it is a property of the collar, not of the cube); (c) $\delta_{\rm lin}(j)\le1-(1-2j/(n'+2))^6$ for $j=1,2,3$ (the loss is at most that of growth with the power $d+2$). Then $\min_j[\varepsilon_c(j)+\sqrt{\delta(j)}]\to0$ like $(\log n'/n')^{1/2}$, and the note reports the smallest $n'$ at which the extrapolated minimum is below one.
- **Refuted in this model** if $\varepsilon_c(3)\ge0.75\,\varepsilon_c(1)$ at $n'=8$, or $\varepsilon_c(j)\ge0.9$ for $j=1,2,3$: the screening constant does not decrease with the collar, and Lemma 7 gives no constant that tends to zero.
- **Inconclusive** otherwise.

Separately, **usable at the computed sizes** means $\varepsilon_c(j)+\sqrt{\delta_{\rm lin}(j)}<1$ for some $j\ge1$ at $n'=8$.

## Predictions

1. $j=0$: the constant of (X) for one cube in the free field, $\varepsilon_c^2$, is between $0.8$ and $0.98$ at $n'=4$ and $8$ (above the largest single-plaquette value $0.62$ of YM-AX1).
2. $\varepsilon_c^2(1)$ is between $0.15$ and $0.6$, and $\varepsilon_c(j+1)/\varepsilon_c(j)$ is between $0.3$ and $0.75$ for $j=1,2$. Verdict: viable in this model.
3. The class-averaged $\tilde\lambda$ at $j=1$ is below one third of $\varepsilon_c^2(1)$, and the class-averaged $\varepsilon_1^2$ is below half of the class-averaged $\tilde\lambda$.
4. $\delta_{\rm lin}(j)$ is within $0.05$ of the fraction of plaquettes lost, $1-\sum_k\binom4k\lvert R''_k\rvert/\sum_k\binom4k\lvert R_k\rvert$.
5. Not usable at the computed sizes: $\varepsilon_c+\sqrt{\delta_{\rm lin}}\ge1$ for every $j\ge1$ at $n'=4$ and $8$. The extrapolated threshold is between $n'=32$ and $n'=256$.

## Addendum, written after the runs at $n'=4$ and $8$ and before any run at $n'=12$

December 18, 2026, 08:40 UTC. The registered runs are complete (outputs `collar-output.txt`, `collar-n8-output.txt`). By the rule above the verdict is **inconclusive**: (a) and (c) hold, (b) fails ($\varepsilon_c(1)=0.217$ at $n'=4$ and $0.359$ at $n'=8$), and neither condition for a refutation is met. That verdict stands and is not revised by what follows.

**Why (b) failed.** At a fixed collar the constant grows with the inner cube: the supremum runs over more coarse functionals. At $n'=4$, $j=1$ the inner cube has side $2$ and eight coarse links. Two sizes do not show whether the constant at a fixed collar saturates.

**Additional run.** $n'=12$ on the torus of side $28$, collars $j=1$ and $j=2$ (inner sides $10$ and $8$), five classes, power iteration only (no single plaquettes, no layer loss). Separately, the collar zero at $n'=4$ is repeated with up to $1500$ steps, because three of its five classes had not converged after $150$.

**Rule for the addendum.** With $\varepsilon_c(j;n')$ the largest value over the classes:

- **saturating** if $\varepsilon_c(1;12)\le1.15\,\varepsilon_c(1;8)$ and $\varepsilon_c(2;12)\le0.75\,\varepsilon_c(1;12)$. Then the addendum reads: viable in this model as far as screening goes, a necessary condition only, because the layer loss is known on single plaquettes alone.
- **still growing** if $\varepsilon_c(1;12)\ge1.3\,\varepsilon_c(1;8)$: the screening constant at a fixed collar is not shown to stay away from one.
- **undecided** in between.

**Predictions.** $\varepsilon_c^2(1;12)$ between $0.129$ and $0.170$ (saturating). $\varepsilon_c^2(2;12)$ between $0.011$ and $0.025$, larger than the $0.0104$ at $n'=8$ because the inner cube grows from side $4$ to $8$. Collar zero at $n'=4$: the largest class value converges to a number between $0.68$ and $0.80$; my registered prediction of at least $0.8$ is then wrong.
