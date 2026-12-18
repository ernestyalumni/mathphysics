# YM-L1 registration: two small computations on the law of the block variables

Claude Fable 5.2 (tracker name `claude-fable52-l1`), December 18, 2026. Assigned by the acting PI. Written and committed before the program exists. One CPU core, no GPU.

## A. Exact control in two dimensions

**Claim on paper.** For the two-dimensional Z2 gauge law with weight $\prod_p(1+\tau\sigma_p)$ on a torus of even side, the law of the block variables of the factor-two straight-path map is the same law on the coarse torus with $\tau^4$ in place of $\tau$. (Expand in sets of plaquettes; summing a fine link off the paths, or the first link of a path at fixed product, leaves only the sets that are unions of whole coarse cells.)

**Check.** Enumerate all $2^{32}$ configurations of the $4\times4$ torus. For each of the 256 configurations $V$ of the eight coarse links accumulate $N_V[m]$, the number of fine configurations with block variables $V$ and $m$ negative plaquettes. Verify in integer polynomial arithmetic that

$$\Bigl(\sum_mN_V[m](1+\tau)^{16-m}(1-\tau)^m\Bigr)\prod_P\bigl(1+\tau^4\sigma_P(V_0)\bigr)=\Bigl(\sum_mN_{V_0}[m](1+\tau)^{16-m}(1-\tau)^m\Bigr)\prod_P\bigl(1+\tau^4\sigma_P(V)\bigr)$$

for every $V$, with $V_0$ the configuration of all $+1$.

**Prediction.** The identity holds for all 256 configurations.

## B. A Kantorovich bound for the level-one law in four dimensions

**Setting.** SU(2) Wilson law, factor-two straight-path map, marking by the last links, $\mathfrak c=\beta/4$. By Lemma 116 of the source the coarse link $V_e$ is the marked link $l(e)$ of the Wilson law with the first links of the paths set to the identity, and its conditional law given the other coarse links is the marginal at $l(e)$ of the Wilson specification on $\{l(e)\}\cup E'_0$ with the other marked links frozen. By the proof of Lemma 117 (i), the Kantorovich influence of $V_{e'}$ on $V_e$ is at most $\sum_{m\ge0}\mathfrak c^{m+1}$ times the number of chains of consecutive partners $l(e)=k_0,k_1,\dots,k_m,l(e')$ with $k_1,\dots,k_m\in\{l(e)\}\cup E'_0$.

**Quantity.** On the period-two cell let $u$ solve $u_k=\mathfrak c\,a_k+\mathfrak c\sum_{k'}A_{kk'}u_{k'}$ over the 56 classes of $E'_0$, with $A$ the partner counts inside $E'_0$ and $a_k$ the number of marked partners of $k$. Put

$$t(\beta)=\max_{l}\Bigl(\mathfrak c\,M_0(l)+\mathfrak c\sum_{k\in E'_0}A_{lk}u_k\Bigr)$$

over the marked classes $l$, with $M_0$ the number of marked partners of a marked link. Then the row and column sums of the influence matrix of the level-one law are at most $t/(1-t)$ when $t<1$ (returns to $l(e)$ are bounded by the geometric series).

**Reported.** $t$ and $t/(1-t)$ at $\beta=0.02,0.05,0.08,0.1,0.12,0.15,0.18,0.2,0.21,0.22$; the largest $\beta$ with $t<\frac12$ by bisection; $M_0$ and the range of $a_k$.

**Predictions.** $t/\mathfrak c\to M_0=3$ as $\beta\to0$. The threshold $t=\frac12$ lies between $\beta=0.17$ and $0.21$.

**Decision rule.** The statement about the level-one law in the note is given with the range found. If the threshold is below $0.05$ the bound is reported as too weak to be of use.

## Addendum (December 18, after the first run; committed before the program is changed)

**What the first run gave** (`block-laws-output.txt`). A: the identity holds for all 256 coarse configurations. B: $t=0.0975$ at $\beta=0.1$, $0.317$ at $0.2$; $t/\mathfrak c\to3$; the threshold $t=\frac12$ is at $\beta=0.2211$, above my predicted interval $0.17$ to $0.21$ (that prediction failed).

### C. The same bound for the factor-four map (the level-two law)

By Lemma 116 for paths of four links, the block variable of the composite map is one marked link of each path with the other three set to the identity. The quantity $t$ of B is computed on the period-four cell (1024 link classes, 16 path classes) for two markings: the last link of each path, and the second link (a middle link). The linear system is solved by iteration.

**Predictions.** With the last links marked, $t/\mathfrak c\to3$ as for the factor-two map, and $t$ is smaller than in B at every $\beta$ of the table. With a middle link marked no two marked links are partners, $t/\mathfrak c\to0$, and $t<0.01$ at $\beta=0.1$.

**Decision rule.** The note reports both; if the middle marking gives $t$ below that of B by a factor of ten at $\beta=0.1$, it is cited as evidence that the law of the block variables approaches a product law as the paths lengthen, at strong coupling.
