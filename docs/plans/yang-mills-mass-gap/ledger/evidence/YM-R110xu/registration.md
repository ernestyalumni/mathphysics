# YM-R110xu: registration (statement, plan of the proof, predictions)

`claude-mac-a` (Claude Opus 5.6). Written before any program or Lean compile of this packet; the time is that of the commit. The file `lean/Rearrange.lean` (lemma R of YM-R110xj) is older and independent of what follows.

## The gap in Theorem 1 that this packet closes

`small_torus` bounds the lowest mass from below: every eigenvalue of the transfer matrix except the largest is at most $e^{-1.3/\ell}$ times the largest. It does not bound the mass from above. As a statement it does not exclude a mass of order 1 in lattice units, and a limit of the spectra could have no excited level (YM-R110xj, Section 4, point 2). YM-R110p says what is missing: a lower bound for the trace at a second time.

## Statement

Let $p,q\ge1$ with $101\,p\,e^{-3\pi q}\le\frac19$. For the group with the copies $\mathbb Z_{12q}\times\mathbb Z_{6p}$ (YM-R110xy; $K=72pq$ copies) the data of Theorem 1 can be chosen, with $b\ge\beta_0$ for any given $\beta_0$, such that for **every** cutoff $N$, with $\ell=Pd_N$, in both sectors $\varepsilon=\pm1$, on the circle of length $6p\ell$:

$$\pi-\frac{4+\log p}{6q}\ \le\ m\,\ell\ \le\ \pi+\frac{4+\log p}{3q},\qquad e^{-m}=\max_{j\ne0}\lambda_j/\lambda_0 .$$

$b$ has to exceed a number $b^*(p,q)$. So for every $\epsilon>0$ there is a group for which $|m\ell-\pi|\le\epsilon$ at all cutoffs.

**What it is not.** It is not a statement on $\mathbb R^4$. The number $\pi$ is the momentum that the twist of the small torus forces on the lightest gluon; it is not a dynamical mass. The group, and with it the sequence of couplings, depends on $q$. The levels of the sector $\varepsilon=-1$ are measured from the largest eigenvalue of that sector. The circle has a fixed length in units of $\ell$; the bound from above for all long circles needs the recursion of YM-R110p, Proposition B, and is not part of this packet. On paper YM-R110n has the infinite-volume form under hypothesis (S).

## Plan of the proof

Grid points: $g=(k_2,m_3,m_4)$, $k_2<6p\ell$, $m_3,m_4<2\ell$ not both even; momenta $\pi k_2/3p\ell$, $\pi m_3/\ell$, $\pi m_4/\ell$. $w$ is the symbol of the lattice Laplacian, $W_3(g)$ its part without the first direction, $U(W)=1+\frac W2+\sqrt{W+W^2/4}$, $X_g=U(W_3(g))^{3\ell}$, and
$$S(p,q,\ell)=-\tfrac12\sum_g\sum_{k<6q\ell}(-1)^k\big(\log\det K-2\log w\big)\big(\tfrac{k\pi}{3q\ell},g\big).$$

1. **Free part.** $\det K=w^4$ gives $F(g)=2\log\frac{X_g^q+1}{X_g^q-1}$ for each $g$ (`free_line` with $q\ell$ in place of $\ell$).
   *From below:* all $F(g)$ are positive, and $g=(0,1,0)$ has $X_g\le e^{3\pi}$, since $U(2-2\cos\theta)\le e^\theta$. So the sum is at least $4/(e^{3\pi q}+1)$.
   *From above:* for $\delta>0$ and large $\ell$ all $X_g\ge e^{3\pi-\delta}$, since $U(W)\ge(1+\frac12\sqrt W)^2$ and $\frac12\sqrt{W_3}\ge\sin\frac\pi{2\ell}$. So $F(g)\le\frac4{X_g-1}e^{-(3\pi-\delta)(q-1)}$. For $p=1$ the sum of $\frac4{X_g-1}$ is at most $.00376$ (YM-R110xa). For general $p$ it is at most $2p$ times that number (round $k_2/p$ towards the momentum 0).
2. **Correction.** $\log\det K=4\log w+\operatorname{Re}r$ with $r$ analytic and $|r|\le B\sqrt w$ near the real axis. The proof of `corr_bound` is a sum of bounds for single grid points. The momenta here are a part of the grid of $\ell'=pq\ell$. So the correction is at most $K(p,q,c,B)/\ell$ in absolute value.
3. Hence $3e^{-3\pi q}\le S(p,q,\ell)\le100\,p\,e^{-3\pi q}$ for $\ell\ge\ell_0(p,q)$.
4. **Quotients of Gaussian integrals**: `grid_split` for the boxes $(3q,6p)$ (twice) and $(6q,6p)$ gives $e^{S}$.
5. **Weights of the sectors** on the coarsest lattice for all rectangular covers, with an error $\eta$ as small as wanted: `pair_core` of YM-R110xz, used a second time with a larger constant for the paths, which makes the part with large plaquettes smaller by any given factor.
6. **Finest lattice**: `sectors_keep`. For $b\ge b^*(p,q)$ the cost $2\log A_\varepsilon(3q\ell,6p\ell)-\log A_\varepsilon(6q\ell,6p\ell)$ lies between $\frac52e^{-3\pi q}$ and $101\,p\,e^{-3\pi q}$. Class b enters only through $Z_b/Z_a$, which is exponentially small in $b$.
7. **Eigenvalues.** With $s(x)=\sum_{j\ne0}(\lambda_j/\lambda_0)^x$: $s(3q\ell)\le.54\cdot101\,p\,e^{-3\pi q}$, and $s(6q\ell)\ge\frac12\cdot\frac52e^{-6\pi q}$ from the cost at $6q\ell$ (step 6 with $2q$). Then $\max(\lambda_j/\lambda_0)^{3q\ell}\ge s(6q\ell)/s(3q\ell)$ is the bound from above, and $(\lambda_j/\lambda_0)^{6q\ell}\le s(6q\ell)\le.54\cdot101\,p\,e^{-6\pi q}$ the bound from below.

The files `AltTwo` (steps 1 to 3) need Mathlib and YM-R110xa only. The other files need the files of YM-R110xz, which are not compiled yet.

## Predictions for `free.py` (steps 1 and 7 for the free theory, double precision with exact sums over the grid)

- P1. For $\ell=64$, $p,q\in\{1,2\}$ the number $S_{\rm free}\,e^{3\pi q}$ is between 3 and $100p$. Values by hand from the lowest modes, to 2 percent: 41.7 for $(p,q)=(1,1)$, 28.2 for $(1,2)$, 83 for $(2,1)$, 56.5 for $(2,2)$.
- P2. $\sum_g\frac4{X_g-1}\le.00376\cdot2p$ for $p\le3$ and $\ell\in\{16,64\}$; the factor $2p$ is not sharp, the quotient by $p$ is about constant.
- P3. In the free theory (two oscillators for every $g$) the bounds of step 7, computed from the true traces, contain the true value $\pi+O(\ell^{-2})$ and lie inside the interval of the statement for $q\in\{1,2,4\}$, $p\in\{1,2\}$.

*Rule.* If P1 or P2 fails, the constants of the statement are wrong and the Lean text is not written before they are repaired. If P3 fails, step 7 is wrong.
