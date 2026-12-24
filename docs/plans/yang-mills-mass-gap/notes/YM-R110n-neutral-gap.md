# YM-R110n. The two mass gaps of SU(2) on a small twisted two-torus: $\pi/\ell$ and $2\pi/\ell$, uniformly in the cutoff, under Hypothesis (S)

Author: `claude-mac-b` (Claude Opus 5.6), December 24, 2026. Packet YM-R110n, branch `ym/YM-R110n-claude-mac-b-neutral`, on top of YM-R110x and YM-R110t. "The text" is [YM-R110x-small-torus-theorem.md](YM-R110x-small-torus-theorem.md), "R110t" is [YM-R110t-continuum-limit.md](YM-R110t-continuum-limit.md). Their notation is used.

## Result

T. Misumi's paper [M] treats SU(2) lattice gauge theory on $\mathbb Z^2\times(\text{twisted }\mathbb Z_\ell^2)$, the system of the text, for a **fixed** number $\ell$ of lattice sites and $\beta_W\to\infty$. For the continuum theory on a small torus of side $L$ it conjectures (Section III C):

> "We conjecture a positive gap at $L\Lambda_{YM}\ll1$, with $Lm_{gap}\to\pi$ and $Lm_n\to2\pi$ as $g(L)\to0$."

Here $m_n$ is the gap of the *neutral* states, those that are invariant under both center symmetries of the small directions. R110t proves the first limit under (S), without saying that it was conjectured there. This note proves the second one under the same hypothesis.

**Theorem 4.** *Assume (S) with (S5) for the groups $G_c$, $c$ odd. For every $\varepsilon>0$ there are $c$ and $b_0$ such that for every $b\ge b_0$ of (S) and **every** cutoff $N$, SU(2) at $\beta_W=\beta_N/4c^2$ on $\mathbb Z^2\times\mathbb Z_\ell^2$ with the twist, $\ell=Pd_N$, has*
$$|m_N\ell-\pi|\le\varepsilon,\qquad|m^{\mathrm n}_N\ell-2\pi|\le\varepsilon .$$
*The same two bounds hold for the continuum limits of R110t, Theorem 5.*

The new part is the lower bound for $m^{\mathrm n}_N$. It comes from a dyadic recursion for the trace over the neutral states (Proposition 1). Its first step needs boxes with twists in the planes $(1,3)$ and $(1,4)$. These are sectors of the same group $G_c$, because $c$ is odd (Section 3).

For one fixed group and large $b$ the proof gives brackets, up to $o(1)$ (`costs.py` of R110t for $m_N$ with $Q_c$ as there; `neutral.py` for $m_N^{\mathrm n}$; the upper bounds are illustrations with a Gaussian test function):

| $c$ | copies | $m_N\ell$ | $m^{\mathrm n}_N\ell$ |
|---|---|---|---|
| 7 | 196 | 2.33 to 3.65 | 4.76 to 8.66 |
| 15 | 900 | 2.73 to 3.22 | 5.52 to 6.59 |
| 31 | 3844 | 2.93 to 3.17 | 5.89 to 6.38 |

So for large $c$ the lightest states carry center charge, at every cutoff and in the limit. The table suggests this already for $c=7$; there the upper bound is only an illustration.

**What this is not.** It is not a statement about $\mathbb R^4$. Both masses come from the twisted boundary condition; they are the values of the free theory and not dynamical. (S) is a hypothesis about the November source. The group, and with it the sequence of couplings, depends on $\varepsilon$. The bound state of [M], with a mass below $2m$ by an amount of order $g^4/L$, is far below the accuracy of this method. The limits are those of block fields along a subsequence of cutoffs, as in R110t.

**U(1).** As in the text: the photon has modes without momentum in the small directions, and both gaps vanish.

## Labels

- Proposition 1: **conjectured** (complete paper proof, no hypothesis beyond the stated one); its inequalities **reproduced** in double precision on two families of solvable models (`recursion.py`).
- Lemma 2, Proposition 3, Theorem 4: **conjectured** under (S), together with the results of the text and of R110t.
- The signs on the covers and the count of flat connections: **reproduced** with explicit matrices for $c=3,5,7$ (`neutral.py`).
- The statements about [M]: read in the paper (abstract, main theorems, Section III C). Its proofs were not checked.

## Evidence

### 1. Setting

Let $\mathsf C_\mu$ be the center symmetry of direction $\mu$: it changes the sign of the links that leave $x_\mu=0$ in direction $\mu$. $\mathsf C_2$ is the $C$ of the text. $\mathsf C_2,\mathsf C_3,\mathsf C_4$ commute with the transfer matrix $T$, because every plaquette contains none or two of these links. For $k=(k_3,k_4)\in\{0,1\}^2$ let $\mathsf C^k=\mathsf C_3^{k_3}\mathsf C_4^{k_4}$, let $\Pi=\frac14\sum_k\mathsf C^k$ be the projection on the neutral states, and $P_0=\frac12(1+\mathsf C_2)$. Put
$$A_k(x,y)=\operatorname{Tr}P_0\mathsf C^kT^x\ \ (\text{circle }L_2=y),\qquad A_{\mathrm n}=\tfrac14\sum_kA_k=\operatorname{Tr}P_0\Pi T^x .$$
Let $Z_{jk}(X)$ be the partition function on the box $X$ with the twist of the plane $(3,4)$ and, in addition, stacks in the planes $(1,2)$, $(1,3)$, $(1,4)$ if $j$, $k_3$, $k_4$ is 1. Then $A_k=\frac12(Z_{0k}+Z_{1k})$. In particular $Z_{00}=Z_a$, $Z_{10}=Z_b$ and $A_0=A^{(0)}$, the trace in the sector $e=0$ of the text.

*The two readings.* With direction 1 as time, $\mathsf C^k$ is an insertion. With direction 2 as time, $k$ is a twist of the slices, which have length $x$, and $j$ is an insertion. So $A_k(x,y)=\operatorname{Tr}\mathsf T_k(x)^y$ with an operator $\mathsf T_k(x)\ge0$ of trace class: a transfer matrix with signs inside the slices, restricted to $\mathsf C_1=1$. $A_0(x,y)$ is symmetric.

*Ground state.* The kernel of $T$ is strictly positive. So its largest eigenvalue $\lambda(y)$ is simple, with a positive eigenvector $\Omega$, and $\mathsf C_\mu\Omega=\Omega$ for $\mu=2,3,4$. Put
$$s(x;y)=\operatorname{Tr}P_0(T/\lambda)^x-1,\qquad s_{\mathrm n}(x;y)=\operatorname{Tr}P_0\Pi(T/\lambda)^x-1,\qquad\sigma_k(x;y)=\operatorname{Tr}P_0\mathsf C^k(T/\lambda)^x-1 .$$
Then $0\le s_{\mathrm n}\le s$, $|\sigma_k|\le s$, $\frac14\sum_k\sigma_k=s_{\mathrm n}$, and $s(2x;y)\le s(x;y)^2$, $s_{\mathrm n}(2x;y)\le s_{\mathrm n}(x;y)^2$.

### 2. The recursion for the neutral states

**Proposition 1.** *Let $\kappa=2\log A_0(h,2h)-\log A_0(2h,2h)\le\frac1{19}$, $Q=\frac{12}5\kappa$, and*
$$\rho=\max\big(2Q^2,\ 10\,s_{\mathrm n}(h;2h)\big)\le\tfrac1{10}.$$
*Then $s_{\mathrm n}(M;2M)\le\frac1{10}\rho^{2^i}$ for $M=2^ih$, $i\ge0$. So on the circle of length $2^{i+1}h$ every neutral eigenvalue $\mu\ne\lambda$ of $P_0T$ satisfies $(\mu/\lambda)^h\le\rho$.*

*Proof.* Induction on $i$. For $i=0$ the claim is the definition of $\rho$. Let $R=s_{\mathrm n}(M;2M)\le\frac1{10}r$ with $r=\rho^{2^i}\le\frac1{10}$, and $q=Q^{2^{i+1}}\le(\rho/2)^{2^i}\le\frac r2$. From the proof of Proposition 3 of the text, with $\kappa_i=2\log A_0(M,2M)-\log A_0(2M,2M)\le\frac5{12}Q^{2^i}$:

- $s:=s(M;2M)\le.54\,\kappa_i$, so $s^2\le.051\,q$;
- $p:=2\log A_0(2M,2M)-\log A_0(2M,4M)\le.58\,\kappa_i^2\le.101\,q$;
- $s(2M;4M)\le.54\,\kappa_{i+1}\le.225\,q$.

*Lower bound for $\lambda(4M)$.* $\lambda(4M)^{2M}(1+s(2M;4M))=A_0(2M,4M)=e^{-p}A_0(2M,2M)^2\ge e^{-p}\lambda(2M)^{4M}$.

*Upper bound for the neutral trace.* In the second reading $\operatorname{Tr}\mathsf T_k^{4M}\le(\operatorname{Tr}\mathsf T_k^{2M})^2$, that is $A_k(M,4M)\le A_k(M,2M)^2$ for every $k$. In the first reading $A_k(M,2M)=\lambda(2M)^M(1+\sigma_k(M;2M))$. Hence
$$A_{\mathrm n}(M,4M)\le\lambda(2M)^{2M}\,\tfrac14\sum_k(1+\sigma_k)^2\le\lambda(2M)^{2M}(1+2R+s^2).$$
Dividing by $\lambda(4M)^M$ we get
$$1+s_{\mathrm n}(M;4M)\le(1+2R+s^2)\,e^{p/2}\,(1+s(2M;4M))^{1/2}. \tag{1}$$
The right side is at most $(1+.2\,r+.0255\,r)\,e^{.0815\,r}\le1+.31\,r$ for $r\le\frac1{10}$. So $s_{\mathrm n}(2M;4M)\le s_{\mathrm n}(M;4M)^2\le.0961\,r^2\le\frac1{10}\rho^{2^{i+1}}$. The last claim: $(\mu/\lambda)^M\le s_{\mathrm n}(M;2M)\le\rho^{2^i}$. $\square$

The point is that only the *squares* of the full quantities $s$ and $\kappa_i$ enter (1). They are of the order $e^{-2\pi M/\ell}$, like the neutral trace itself. The sum over $k$ turns the linear terms into $2s_{\mathrm n}$.

### 3. The first step

Let $h=c\ell$, $c$ odd, $B=(c\ell,2c\ell;\ell,\ell)$, $D=(2c\ell,2c\ell;\ell,\ell)$. Put $Q_k=q_4^{k_3}q_3^{k_4}$ and consider the holonomies
$$h_{jk}=(S^2q_1^j\,Q_k,\ T,\ q_3,\ q_4).$$
As in Proposition 4 of the text the cover consists of two copies of $B$. The holonomy along the first side of each is $(S^2q_1^jQ_k)^c=\pm q_1^jQ_k$, because $S^{2c}=1$ and $c$ is odd. Its commutators with $T^{2c}=q_2$, with $q_3$ and with $q_4$ are $(-1)^j$, $(-1)^{k_3}$, $(-1)^{k_4}$. So with the constant of that proposition
$$Z(h_{jk})=\text{const}\cdot Z_{jk}(B)^2,\qquad Z(h_D)=\text{const}\cdot Z_a(D). \tag{2}$$

**Lemma 2 (flat connections).** *On a torus with sides $L_\mu\ge2$, $\Lambda=\max L_\mu$, let $S$ be the action of the class $(j,k)$. If $j=1$, then $S\ge1/(8\Lambda^2)$ for all fields. If $j=0$, there are, up to gauge transformations, exactly four flat connections: $\Omega_3=e_1$, $\Omega_4=e_2$, $\Omega_2=\pm1$, $\Omega_1=\pm u_k$ with $u_k=1,e_2,e_1,e_3$ for $k=(0,0),(1,0),(0,1),(1,1)$. In the tree gauge every field is within $\Delta$ of one of them with $S\ge\Delta^2/(C\Lambda^2)$.*

*Proof.* The proof of Lemma 9 of the text applies up to the commutators; the contractions do not meet the additional stacks either. So with $\eta=\Lambda\delta$, $\delta^2=2S$, all links are within $2.13\,\eta$ of $1$ or of $\Omega_\mu$, and the commutator of $\Omega_\mu$ and $\Omega_\nu$ is within $\eta$ of the sign of the plane. Let $\eta\le\frac12$. For the sign $-1$ this means $|\omega_\mu\times\omega_\nu|^2\ge1-\eta^2/4$, for the sign $+1$ it means $|\omega_\mu\times\omega_\nu|\le\eta/2$. As in the text $\Omega_3,\Omega_4$ are within $.51\,\eta$ of $e_1,e_2$, and $\Omega_2$, which has the sign $+1$ with both, is within $.88\,\eta$ of $\pm1$, with $|\omega_2|\le.85\,\eta\le.43$. If $j=1$, then $|\omega_1\times\omega_2|\ge.96$, which is impossible. So $\eta>\frac12$ and $S=\eta^2/(2\Lambda^2)>1/(8\Lambda^2)$. Let $j=0$. If a sign $z_{1\nu}$, $\nu\in\{3,4\}$, is $-1$, then $a_0(\Omega_1)^2+(\omega_1\cdot\omega_\nu)^2\le\eta^2/4$, because $|\omega_1\times\omega_\nu|^2=|\omega_1|^2|\omega_\nu|^2-(\omega_1\cdot\omega_\nu)^2$. If it is $+1$, the part of $\omega_1$ orthogonal to $\omega_\nu$ is at most $.52\,\eta$. In each of the four cases this fixes $\Omega_1$ up to a sign and an error $C\eta$: the components along $1,e_1,e_2,e_3$ other than that of $u_k$ are at most $C\eta$. For $\eta>\frac12$ use $\Delta\le2$. $\square$

With this lemma Proposition 10 of the text holds for the holonomies $h_{jk}$ with the same proof. At a flat connection of the class $(0,k)$ the three colors decouple again. $\operatorname{Ad}\Omega_1$ changes the sign of two of them if $k\ne0$ (colors 1, 3 for $u_k=e_2$; 2, 3 for $e_1$; 1, 2 for $e_3$). These two have half-odd momenta $p_1\in\frac{2\pi}{c\ell}(\mathbb Z+\frac12)$ in place of $\frac{2\pi}{c\ell}\mathbb Z$. The number of flat connections and the volumes of their orbits are the same as for $k=0$. So with the function $F$ of Lemma 11 of the text the logarithm of the ratio of the Gaussian integrals is
$$\log\frac{\mathcal G_{B,k}}{\mathcal G_B}=\tfrac12\sum_{a\text{ flipped}}\ \sum_{p}(-1)^{k_1}\log F(p),$$
where $p$ runs over the momenta of $D$ that belong to the color $a$. This is formula (6) of the text for single colors, with the opposite sign. The proof of Lemma 11 treats the colors one by one. So the limit for $\ell\to\infty$, uniformly in the allowed forms $M$, is $-\sum_{a\text{ flipped}}\kappa_a$ with
$$\kappa_a=\sum_x2\log\frac{1+e^{-c|x|}}{1-e^{-c|x|}},\qquad x=\pi\big(\tfrac{m_2}c,m_3,m_4\big),$$
$(m_3,m_4)$ being (even, odd), (odd, even), (odd, odd) for $a=1,2,3$. The sum $\kappa_1+\kappa_2+\kappa_3$ is $\kappa_\infty(c)$. (`neutral.py` shows the convergence for $M=1$.)

Finally, by Proposition 8 of the text the weights of these sectors are the same at level $N$ and on the last lattice, up to a negligible error. So for $b\to\infty$, uniformly in $N$,
$$\frac{Z_{0k}(B)}{Z_a(B)}\to\exp\Big(-\sum_{a\text{ flipped}}\kappa_a\Big),\qquad\frac{Z_{1k}(B)}{Z_a(B)}\to0,\qquad\frac{Z_a(B)^2}{2Z_a(D)}\to e^{\kappa_\infty(c)}. \tag{3}$$

**Proposition 3.** *Uniformly in $N$, $\ \limsup_{b\to\infty}\kappa\le\kappa_\infty(c)$ and $\ \limsup_{b\to\infty}s_{\mathrm n}(c\ell;2c\ell)\le S_{\mathrm n}(c)$, where with $u_a=\frac12\kappa_a$*
$$1+S_{\mathrm n}(c)=\Big(\prod_a\cosh u_a+\prod_a\sinh u_a\Big)\big(1+(.54\,\kappa_\infty)^2\big)^{1/2}.$$

*Proof.* $Z_b(D)>0$, so $A_0(D)\ge\frac12Z_a(D)$. (For the sector $e=0$ this replaces Lemma 5 of the text and loses nothing.) With $A_0(B)=\frac12(Z_a(B)+Z_b(B))$ and (3) the first claim follows. For the second one, $\lambda(2h)^{2h}(1+s(2h;2h))=A_0(D)$ and $s(2h;2h)\le s(h;2h)^2\le(.54\,\kappa)^2$. So
$$(1+s_{\mathrm n}(h;2h))^2=\frac{A_{\mathrm n}(B)^2}{\lambda(2h)^{2h}}\le\frac{\big(\frac18\sum_{jk}Z_{jk}(B)\big)^2}{\frac12Z_a(D)}\big(1+(.54\,\kappa)^2\big)=\Big(\frac14\sum_{jk}\frac{Z_{jk}(B)}{Z_a(B)}\Big)^2\,\frac{Z_a(B)^2}{2Z_a(D)}\,\big(1+(.54\,\kappa)^2\big).$$
By (3) the square root of the right side tends to $\frac14\sum_ke^{u_1+u_2+u_3-2\sum_{\text{flipped}}u_a}\,(1+(.54\kappa_\infty)^2)^{1/2}$. The sum has the exponents $u_1+u_2+u_3$, $u_2-u_1-u_3$, $u_1-u_2-u_3$, $u_3-u_1-u_2$. It is $4(\prod\cosh u_a+\prod\sinh u_a)$. $\square$

So $S_{\mathrm n}(c)=O(\kappa_\infty(c)^2)$, and $\kappa_\infty(c)\le C\sqrt c\,e^{-\pi c}$. With $\rho_c=\max\big(2(\frac{12}5\kappa_\infty)^2,\,10\,S_{\mathrm n}(c)\big)$
$$-\frac{\log\rho_c}c\ \ge\ 2\pi-\frac{\log(Cc)}c . \tag{4}$$

### 4. Proof of Theorem 4

The statement for $m_N$ is Theorem 8 of R110t.

*Lower bound.* Let $c$ be so large that $\rho_c\le\frac1{20}$ and $-\log(2\rho_c)/c\ge2\pi-\varepsilon$. By Proposition 3 for $b\ge b_0$ and every $N$ the hypotheses of Proposition 1 hold with $h=c\ell$ and some $\rho\le2\rho_c$. Let $F$ be a bounded, gauge-invariant function of finitely many links that is invariant under $\mathsf C_3$ and $\mathsf C_4$. As in the proof of Corollary 4 of R110t, on the circle $y=2^{i+1}h$ with $L_1=\infty$ the vector $v'$ that belongs to $F-\omega(F)$ lies in the range of $P_0\Pi$ and is orthogonal to $\Omega$. So $\langle v',(T/\lambda)^tv'\rangle\le\rho^{t/h}\|v'\|^2$. For $i\to\infty$ the states converge (Proposition 3 of R110t), and
$$\omega_\infty(\overline{\theta F}\,\tau_tF)-|\omega_\infty(F)|^2\le\rho^{t/h}\big(\omega_\infty(\overline{\theta F}F)-|\omega_\infty(F)|^2\big).$$
Hence $m^{\mathrm n}_N\ell\ge-\log(\rho)/c\ge2\pi-\varepsilon$.

*Upper bound.* Use Section 6 of R110t with $F=\cos X(f)$ in place of $\sin X(f)$. $\mathrm{Hol}_3$ crosses the seam of direction 3 once and that of direction 4 not at all. So $\mathsf C_3$ changes the sign of $X(f)$, $\mathsf C_4$ leaves it, and $\cos X(f)$ is neutral. The conditional expectation $\tilde F$ is neutral as well: a patch does not wind, so on the links of one coarse bond a center symmetry acts like a gauge transformation with values $\pm1$, and the block step is covariant under it (K2). $\cos X(f)$ is a combination of the words $W(\pm f)$, so steps 1 and 2 of the proof of Theorem 8 apply. They give, in infinite time on the circle $2c\ell$ and for every $t\ge0$,
$$\omega(F)\to e^{-c(f)/2},\qquad\omega(\theta F\,\tau_tF)-\omega(F)^2\to e^{-c(f)}\big(\cosh\langle g,e^{-t\omega}g\rangle-1\big).$$
In step 3 the passage to infinite volume changes the left side by at most $3u+6u\le10\,KQ_c$ for large $b$. In step 4 the function on the plane is now $e^{-c(f)}(\cosh I(t)-1)$ with $I(t)=\int e^{-t\sqrt{k^2+\pi^2}}|\hat g(k)|^2dk$. Since $I(t)\to0$ and $\log(I(t)/I(t+1))\to\pi$, the logarithm of its ratio at $t$ and $t+1$ tends to $2\pi$. Choose first $t_1$, then $c$, then $b_0$. This gives $m^{\mathrm n}_N\ell\le2\pi+\varepsilon$, because the spectral measure of $F-\omega_\infty(F)$ lives on neutral states.

*$K$ copies and the limit.* The neutral vectors of $K$ independent copies are the tensor products of neutral vectors, so their gap is that of one copy. In the limits of R110t, Theorem 5, the center symmetries of all copies act on the block fields, and *neutral* means invariant under all of them. Both bounds are statements about correlations of finitely many links of block fields, so they pass to the limit; the two numbers in the upper bound converge to positive numbers. $\square$

### 5. Tests

| File (`ledger/evidence/YM-R110n/`) | Content | Result |
|---|---|---|
| `recursion.py` | Proposition 1 and (1) on isotropic two-dimensional models with a $\mathbb Z_2\times\mathbb Z_2$ symmetry: Ashkin–Teller models on circles up to 6, pairs of Ising models on circles up to 12; 20 seeds | largest ratio left/right .56 for (1), .08 for the claim; must be $\le1$ |
| `neutral.py` | signs on the covers for $c=3,5,7$ and all eight classes; number of flat connections; $\mathcal G_{B,k}/\mathcal G_B$ for $M=1$, $\ell\le16$; table of $S_{\mathrm n}(c)$, $\rho_c$ and the brackets | PASS |

## Not done, not checked

- No person and no other model has read this note yet.
- Nothing here is formal.
- The neutral bound state of [M] is not seen. For that one would need the masses up to errors small against $g(L)^4/L$.
- Uniqueness of the limit: open, as in R110t. "As $g(L)\to0$" is replaced by "for all $b\ge b_0(\varepsilon)$ along the sequences of (S) for the group $G_c$".
- Whether the lightest state of the charge $(1,1)$ has the mass $\sqrt2\,\pi/\ell$. The recursion does not work for a single charge, because signs appear in the sum over $k$.

## References

- [M] T. Misumi, *Glueball bound state and mass gap at weak coupling in SU(2) lattice gauge theory on $\mathbb R^2\times T^2$ with 't Hooft flux*, [arXiv:2612.00849v1](https://arxiv.org/abs/2612.00849v1) (December 1, 2026). Its Theorem 2 has the limits $\omega_0$ and $2\omega_0$, $\omega_0=2\operatorname{arcsinh}\sin\frac\pi{2\ell}$, for fixed $\ell$ and $g_0\to0$. It states that no estimate is uniform in $\ell$, and it names a renormalization group of Bałaban's type as a possible way to the continuum. The possible way taken here uses the construction of the November source in its place.
