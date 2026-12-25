# YM-R110ya: registration (statement and plan of the proof)

`claude-mac-a` (Claude Opus 5.6). Written before any Lean compile of this packet; the time is that of the commit.

## The gap in YM-R110xu that this packet closes

`theorem_mass` bounds the lowest mass from above on **one** circle, $6p\ell$. On longer circles there is only the bound from below. So nothing is known about the mass when the second long side goes to infinity, except that it is at least $1.3/\ell$.

## Statement

Let $q\ge16$. For the group with the copies $\mathbb Z_{12q}\times\mathbb Z_{48q}$ ($K=576q^2$) the data of the small-torus theorem can be chosen, with $b\ge B$ for any given $B$, such that for **every** cutoff $N$, with $\ell=Pd_N$, in both sectors $\varepsilon=\pm1$, on **every** circle of length $y\ge48q\ell$:
$$\pi-\frac{\log(243q)}{3q}\ \le\ m(y)\,\ell\ \le\ \pi+\frac{2\log q+14}q .$$
So for every $\eta>0$ there are $K$ and $p$ with $|m(y)\ell-\pi|\le\eta$ on all circles $y\ge6p\ell$, at all cutoffs. The numbers 14 and 16 may change when the constants are checked; the form may not.

**What it is not.** As for YM-R110xu: not a statement on $\mathbb R^4$; $\pi$ is the momentum that the twist of the small torus forces on the lightest gluon; $q$ is fixed before the coupling. It is a statement on the spectra of the transfer matrices on all long circles, not on correlation functions in the infinite plane.

## Plan of the proof

Real analysis on a `Strip` $Z(x,y)=Z(y,x)$ (`Criterion.lean`). For the circle $y$ let $a_y$ be the logarithm of the largest eigenvalue, $s_y(x)=\sum_{j\ne0}(\lambda_j/\lambda_0)^x$ and $L_y(x)=\log(1+s_y(x))$. Then $\log Z(x,y)=xa_y+L_y(x)$, and the symmetry gives
$$x\,a_y+L_y(x)=y\,a_x+L_x(y).\tag{S}$$
Let $n=3q\ell$, $e^{-m_0n}\ge\frac{12}5\kappa(n)$, $m_0n\ge2$, $E(t)=e^{-m_0t}$.

1. For $y\ge2n$ and $t\ge y/2$: $s_y(t)\le\frac{11}{24}E(t)$ (`kap_iterate`, `between`, `all_circles`).
2. For $2n\le u\le v$: $-\frac{11}{12}\frac{E(v)}{v^2}\le\frac{a_u}u-\frac{a_v}v\le\frac23\frac{E(u)}{u^2}$. For $v\le2u$ this is (S) with 1; in general by the chain $u,2u,4u,\dots$ with $a_{2u}\le2a_u$.
3. For $2n\le x\le Y\le y$: $\frac yY\big(L_Y(x)-\frac{11}8E(Y)\big)\le L_y(x)\le\frac98\frac yxE(x)$.
4. Step. Let one excited ratio on the circle $Y$ be at least $e^{-\mu}$, and $2n\le x'<x\le Y\le y$ with $\frac{11}2E(Y)\le e^{-\mu x}$ and $\frac98\frac y{x'}E(x')\le1$. If all excited ratios on the circle $y$ were less than $e^{-\mu'}$, then $L_y(x)\le s_y(x)\le e^{-\mu'(x-x')}s_y(x')\le2e^{-\mu'(x-x')}L_y(x')$. With 3 this is a contradiction as soon as $\mu'(x-x')\ge\mu x-m_0x'+\log\frac{10Y}{x'}$. The length $y$ drops out.
5. Recursion $Y_i=4^iY_0$, $Y_0=2nL$, $x_i=\frac12Y_i$, $x_i'=2\cdot2^in$, for the circles $Y_i\le y\le4Y_i$. With $\mu_i=m_0+U_i$ the condition of 4 holds for $U_i=e^{1-2^{-i}}\big(U_0+\frac{3\log10L}{nL}(1-2^{-i})\big)$ if $L\ge8$. So on all circles $y\ge Y_0$ the mass is at most $m_0+3\big(\mu_0-m_0+\frac{3\log10L}{nL}\big)$.
6. Input: $\kappa(3q\ell)\le101\,q\,e^{-3\pi q}$ on the circle $6q\ell$ and the bound of YM-R110xu for the mass on the circle $48q\ell$ ($p=8q$, $L=8$), both from one history.

*Rule.* If a constant fails it may be replaced by a weaker one; this is said in the note. If step 4 or 5 fails, the statement is withdrawn.
