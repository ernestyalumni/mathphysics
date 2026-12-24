# YM-R110n. The lowest masses of SU(2) on a small twisted two-torus in all four sectors of center charge, uniformly in the cutoff, under Hypothesis (S)

Author: `claude-mac-b` (Claude Opus 5.6), December 24, 2026. Packet YM-R110n, branch `ym/YM-R110n-claude-mac-b-neutral`, on top of YM-R110x and YM-R110t. "The text" is [YM-R110x-small-torus-theorem.md](YM-R110x-small-torus-theorem.md), "R110t" is [YM-R110t-continuum-limit.md](YM-R110t-continuum-limit.md). Their notation is used.

## Result

T. Misumi's paper [M] treats SU(2) lattice gauge theory on $\mathbb Z^2\times(\text{twisted }\mathbb Z_\ell^2)$, the system of the text, for a **fixed** number $\ell$ of lattice sites and $\beta_W\to\infty$. For the continuum theory on a small torus of side $L$ it conjectures (Section III C):

> "We conjecture a positive gap at $L\Lambda_{YM}\ll1$, with $Lm_{gap}\to\pi$ and $Lm_n\to2\pi$ as $g(L)\to0$."

Here $m_n$ is the gap of the *neutral* states, those that are invariant under both center symmetries of the small directions. R110t proves the first limit under (S), without saying that it was conjectured there. This note proves the second one under the same hypothesis, and determines the lowest mass for every center charge.

Let $\mathsf C_3,\mathsf C_4$ be the center symmetries of the small directions. Number the four pairs of signs $(\mathsf C_3,\mathsf C_4)$: charge 0 is $(+,+)$, 1 is $(-,+)$, 2 is $(+,-)$, 3 is $(-,-)$. Let $m_N^{(a)}$ be the infimum of the spectrum of the Hamiltonian on the states of charge $a$ in infinite volume at the cutoff $N$, without the vacuum for $a=0$.

**Theorem 6.** *Assume (S) with (S5) for the groups $G_c$, $c$ odd. For every $\varepsilon>0$ there are $c$ and $b_0$ such that for every $b\ge b_0$ of (S) and **every** cutoff $N$, for SU(2) at $\beta_W=\beta_N/4c^2$ on $\mathbb Z^2\times\mathbb Z_\ell^2$ with the twist, $\ell=Pd_N$,*
$$|m^{(1)}_N\ell-\pi|,\quad|m^{(2)}_N\ell-\pi|,\quad|m^{(3)}_N\ell-\sqrt2\,\pi|,\quad|m^{(0)}_N\ell-2\pi|\ \le\ \varepsilon .$$
*The same bounds hold for the continuum limits of R110t, Theorem 5.*

The masses for the charges 1, 2, 3 are those of the three colors of a gluon at the twisted flat connection, and $2\pi$ is the mass of two particles of the same color. The new part is a set of lower bounds. They come from a dyadic recursion for the traces over the states of one charge (Propositions 1 and 4). The first step of the recursion needs boxes with twists in the planes $(1,3)$ and $(1,4)$. These are sectors of the same group $G_c$, because $c$ is odd (Section 3).

For one fixed group and large $b$ the proof gives brackets, up to $o(1)$ (`neutral.py`; the upper bounds are illustrations with a Gaussian test function):

| $c$ | copies | charges 1, 2 ($\pi=3.14$) | charge 3 ($\sqrt2\pi=4.44$) | charge 0 ($2\pi=6.28$) |
|---|---|---|---|---|
| 7 | 196 | 2.52 to 3.71 | 3.70 to 5.19 | 4.76 to 8.66 |
| 15 | 900 | 2.82 to 3.22 | 4.07 to 4.55 | 5.52 to 6.59 |
| 31 | 3844 | 2.97 to 3.17 | 4.25 to 4.48 | 5.89 to 6.38 |

So for large $c$ the order of the four masses is the one of the free theory, at every cutoff and in the limit, and the lightest states carry center charge.

**What this is not.** It is not a statement about $\mathbb R^4$. The masses come from the twisted boundary condition; they are the values of the free theory and not dynamical. (S) is a hypothesis about the November source. The group, and with it the sequence of couplings, depends on $\varepsilon$. The bound state of [M], with a mass below $2m$ by an amount of order $g^4/L$, is far below the accuracy of this method. The limits are those of block fields along a subsequence of cutoffs, as in R110t.

**U(1).** As in the text: the photon has modes without momentum in the small directions, and there is no gap.

## Labels

- Propositions 1 and 4: **proved in Lean** as statements about sequences of eigenvalues with charges (`neutral` and `charged` in `ledger/evidence/YM-R110n/lean/Charges.lean`; axioms `propext`, `Classical.choice`, `Quot.sound`). What the file assumes, and what therefore has only the paper proof of Section 1: for every length $y$ of the circle the operators $T$ and $\mathsf T_k(x)$ are nonnegative and trace class, the vacuum has charge 0, $A_0(x,y)$ is symmetric, and $\operatorname{Tr}P_0\mathsf C^kT^x=\operatorname{Tr}\mathsf T_k(x)^y$. That every eigenvalue has a charge uses that $\mathsf C_3$ and $\mathsf C_4$ commute with $P_0T$ and with each other. The hypotheses of `neutral` exclude a second state of charge 0 with the largest eigenvalue, so they contain that this eigenvalue is simple. The inequalities were also **reproduced** in double precision on two families of solvable models (`recursion.py`).
- Lemmas 2 and 5, Proposition 3, Theorem 6: **conjectured** under (S), together with the results of the text and of R110t.
- Readers: two language models of other families, Gemini 4 Argon and Kimi K3.1 Pro, checked first the version with the neutral states and then the parts added later (Section 4, Lemma 5, the charge 3, the choice of the constants). They found no error in a statement. Their repairs are entered. The one that mattered: Lemma 5 has to be used for one copy at a time. A third reading by `claude-mac-a` (YM-R110nr: Section 1 against the Lean structure `Charged`, Sections 3 and 5) found no error in a statement; its three remarks on the wording are entered. No person has read this.
- The signs on the covers for $c=3,5,7$, the count of flat connections, and the loop of Section 5 as a free field of mass $\sqrt2\,\pi/\ell$ to first order: **reproduced** with explicit matrices (`neutral.py`).
- The statements about [M]: read in the paper (abstract, main theorems, Sections II B and III C). Its proofs were not checked.

## Evidence

### 1. Setting

$\mathsf C_\mu$ changes the sign of the links that leave $x_\mu=0$ in direction $\mu$. $\mathsf C_2$ is the $C$ of the text. $\mathsf C_2,\mathsf C_3,\mathsf C_4$ commute with the transfer matrix $T$, because every plaquette contains none or two of these links. For $k=(k_3,k_4)\in\{0,1\}^2$ let $\mathsf C^k=\mathsf C_3^{k_3}\mathsf C_4^{k_4}$, and let $\chi_a(k)=\pm1$ be its value on the charge $a$. $\Pi_a=\frac14\sum_k\chi_a(k)\mathsf C^k$ is the projection on the charge $a$, and $P_0=\frac12(1+\mathsf C_2)$. Put
$$A_k(x,y)=\operatorname{Tr}P_0\mathsf C^kT^x\ \ (\text{circle }L_2=y).$$
Let $Z_{jk}(X)$ be the partition function on the box $X$ with the twist of the plane $(3,4)$ and, in addition, stacks in the planes $(1,2)$, $(1,3)$, $(1,4)$ if $j$, $k_3$, $k_4$ is 1. Then $A_k=\frac12(Z_{0k}+Z_{1k})$. In particular $Z_{00}=Z_a$, $Z_{10}=Z_b$ and $A_0=A^{(0)}$, the trace in the sector $e=0$ of the text. All $Z_{jk}$ are positive, because they are integrals of positive functions.

*The two readings.* With direction 1 as time, $\mathsf C^k$ is an insertion. With direction 2 as time, $k$ is a twist inside the slices, which have length $x$, and $j$ is an insertion of the center symmetry $\mathsf C_1$ of direction 1 on the slices $x_2=\text{const}$. So $A_k(x,y)=\operatorname{Tr}\mathsf T_k(x)^y$. Here $\mathsf T_k(x)=W_k^{1/2}KW_k^{1/2}$, restricted to $\mathsf C_1=1$, with a positive function $W_k$ that contains the signs, and $K\ge0$ without signs as in the text. So $\mathsf T_k(x)\ge0$, and it is of trace class. $A_0(x,y)$ is symmetric.

*Ground state.* The kernel of $T$ is strictly positive. So its largest eigenvalue $\lambda(y)$ is simple, with a positive eigenvector $\Omega$, and $\mathsf C_\mu\Omega=\Omega$ for $\mu=2,3,4$: the vacuum has charge 0. Put
$$s_a(x;y)=\operatorname{Tr}P_0\Pi_a(T/\lambda)^x-\delta_{a0},\qquad s=\sum_as_a,\qquad\sigma_k=\operatorname{Tr}P_0\mathsf C^k(T/\lambda)^x-1=\sum_a\chi_a(k)\,s_a .$$
Then $s_a\ge0$, $|\sigma_k|\le s$, and $s_a(2x;y)\le s_a(x;y)^2$, $s(2x;y)\le s(x;y)^2$. We write $s_{\mathrm n}$ for $s_0$.

### 2. The recursion for the neutral states

**Proposition 1.** *Let $\kappa=2\log A_0(h,2h)-\log A_0(2h,2h)\le\frac1{19}$, $Q=\frac{12}5\kappa$, and*
$$\rho=\max\big(2Q^2,\ 10\,s_{\mathrm n}(h;2h)\big)\le\tfrac1{10}.$$
*Then $s_{\mathrm n}(M;2M)\le\frac1{10}\rho^{2^i}$ for $M=2^ih$, $i\ge0$. So on the circle of length $2^{i+1}h$ every eigenvalue $\mu\ne\lambda$ of $P_0\Pi_0T$ satisfies $(\mu/\lambda)^h\le\rho$.*

*Proof.* Induction on $i$. For $i=0$ the claim is the definition of $\rho$. Let $R=s_{\mathrm n}(M;2M)\le\frac1{10}r$ with $r=\rho^{2^i}\le\frac1{10}$, and $q=Q^{2^{i+1}}\le(\rho/2)^{2^i}\le\frac r2$. From the proof of Proposition 3 of the text, with $\kappa_i=2\log A_0(M,2M)-\log A_0(2M,2M)\le\frac5{12}Q^{2^i}$:

- $s:=s(M;2M)\le.54\,\kappa_i$, so $s^2\le.051\,q$;
- $p:=2\log A_0(2M,2M)-\log A_0(2M,4M)\le.58\,\kappa_i^2\le.101\,q$;
- $s(2M;4M)\le.54\,\kappa_{i+1}\le.225\,q$.

*Lower bound for $\lambda(4M)$.* $\lambda(4M)^{2M}(1+s(2M;4M))=A_0(2M,4M)=e^{-p}A_0(2M,2M)^2\ge e^{-p}\lambda(2M)^{4M}$.

*Upper bound for the neutral trace.* In the second reading $\operatorname{Tr}\mathsf T_k^{4M}\le(\operatorname{Tr}\mathsf T_k^{2M})^2$, that is $A_k(M,4M)\le A_k(M,2M)^2$ for every $k$. In the first reading $A_k(M,2M)=\lambda(2M)^M(1+\sigma_k)$ with $\sigma_k=\sigma_k(M;2M)$. Since $\frac14\sum_k\sigma_k=s_{\mathrm n}(M;2M)=R$ and $|\sigma_k|\le s$,
$$\tfrac14\sum_kA_k(M,4M)\le\lambda(2M)^{2M}\,\tfrac14\sum_k(1+\sigma_k)^2\le\lambda(2M)^{2M}(1+2R+s^2).$$
Dividing by $\lambda(4M)^M$ we get
$$1+s_{\mathrm n}(M;4M)\le(1+2R+s^2)\,e^{p/2}\,(1+s(2M;4M))^{1/2}. \tag{1}$$
With $q\le\frac r2$ the right side is at most $(1+.2\,r+.0255\,r)\,e^{(.101+.225)q/2}\le(1+.2255\,r)\,e^{.0815\,r}\le1+.31\,r$ for $r\le\frac1{10}$. So $s_{\mathrm n}(2M;4M)\le s_{\mathrm n}(M;4M)^2\le.0961\,r^2\le\frac1{10}\rho^{2^{i+1}}$. The last claim: $(\mu/\lambda)^M\le s_{\mathrm n}(M;2M)\le\rho^{2^i}$. $\square$

The point is that only the *squares* of the full quantities $s$ and $\kappa_i$ enter (1). They are of the order $e^{-2\pi M/\ell}$, like the neutral trace itself. The sum over $k$ turns the linear terms into $2s_{\mathrm n}$.

### 3. The first step

Let $h=c\ell$, $c$ odd, $B=(c\ell,2c\ell;\ell,\ell)$, $D=(2c\ell,2c\ell;\ell,\ell)$. Put $Q_k=q_4^{k_3}q_3^{k_4}$; its commutator with $q_3$ is $(-1)^{k_3}$, with $q_4$ it is $(-1)^{k_4}$. Consider the holonomies
$$h_{jk}=(S^2q_1^j\,Q_k,\ T,\ q_3,\ q_4).$$
As in Proposition 4 of the text the cover consists of two copies of $B$. The holonomy along the first side of each is $(S^2q_1^jQ_k)^c=\pm q_1^jQ_k$, because $S^{2c}=1$, $(q_1^jQ_k)^2=\pm1$ and $c$ is odd. (For even $c$ it would be $\pm1$.) Its commutators with $T^{2c}=q_2$, with $q_3$ and with $q_4$ are $(-1)^j$, $(-1)^{k_3}$, $(-1)^{k_4}$. So with the constant of that proposition
$$Z(h_{jk})=\text{const}\cdot Z_{jk}(B)^2,\qquad Z(h_D)=\text{const}\cdot Z_a(D). \tag{2}$$

**Lemma 2 (flat connections).** *On a torus with sides $L_\mu\ge2$, $\Lambda=\max L_\mu$, let $S$ be the action of the class $(j,k)$. If $j=1$, then $S\ge1/(8\Lambda^2)$ for all fields. If $j=0$, there are, up to gauge transformations, exactly four flat connections: $\Omega_3=e_1$, $\Omega_4=e_2$, $\Omega_2=\pm1$, $\Omega_1=\pm u_k$ with $u_k=1,e_2,e_1,e_3$ for $k=(0,0),(1,0),(0,1),(1,1)$. In the tree gauge every field is within $\Delta$ of one of them with $S\ge\Delta^2/(C\Lambda^2)$.*

*Proof.* The proof of Lemma 9 of the text applies up to the commutators; the contractions do not meet the additional stacks either. So with $\eta=\Lambda\delta$, $\delta^2=2S$, all links are within $2.13\,\eta$ of $1$ or of $\Omega_\mu$, and the commutator of $\Omega_\mu$ and $\Omega_\nu$ is within $\eta$ of the sign of the plane. Let $\eta\le\frac12$. For the sign $-1$ this means $|\omega_\mu\times\omega_\nu|^2\ge1-\eta^2/4$, for the sign $+1$ it means $|\omega_\mu\times\omega_\nu|\le\eta/2$. As in the text $\Omega_3,\Omega_4$ are within $.51\,\eta$ of $e_1,e_2$, and $\Omega_2$, which has the sign $+1$ with both, is within $.88\,\eta$ of $\pm1$, with $|\omega_2|\le.85\,\eta\le.43$. If $j=1$, then $|\omega_1\times\omega_2|\ge.96$, which is impossible. So $\eta>\frac12$ and $S=\eta^2/(2\Lambda^2)>1/(8\Lambda^2)$. Let $j=0$. If a sign $z_{1\nu}$, $\nu\in\{3,4\}$, is $-1$, then $a_0(\Omega_1)^2+(\omega_1\cdot\omega_\nu)^2\le\eta^2/4$, because $|\omega_1\times\omega_\nu|^2=|\omega_1|^2|\omega_\nu|^2-(\omega_1\cdot\omega_\nu)^2$. If it is $+1$, the part of $\omega_1$ orthogonal to $\omega_\nu$ is at most $.52\,\eta$, as for $\omega_2$ in the text. In each of the four cases this fixes $\Omega_1$ up to a sign and an error $C\eta$: the components along $1,e_1,e_2,e_3$ other than that of $u_k$ are at most $C\eta$. For $\eta>\frac12$ use $\Delta\le2$. $\square$

With this lemma Proposition 10 of the text holds for the holonomies $h_{jk}$ with the same proof. At a flat connection of the class $(0,k)$ the three colors decouple again. The color $a$ is antiperiodic in direction 4 exactly if $\chi_a(\mathsf C_3)=-1$, and in direction 3 exactly if $\chi_a(\mathsf C_4)=-1$: for $a=1,2,3$ the numbers $(m_3,m_4)$ of the momenta $p_3=\frac{\pi m_3}\ell$, $p_4=\frac{\pi m_4}\ell$ are (even, odd), (odd, even), (odd, odd). $\operatorname{Ad}\Omega_1$ changes the sign of the color $a$ exactly if $\chi_a(k)=-1$ (colors 1, 3 for $u_k=e_2$; 2, 3 for $e_1$; 1, 2 for $e_3$). These colors, the *flipped* ones, have half-odd momenta $p_1\in\frac{2\pi}{c\ell}(\mathbb Z+\frac12)$ in place of $\frac{2\pi}{c\ell}\mathbb Z$. The stabilizer of a flat connection is $\{\pm1\}$ in all classes, and the factors $|v(p)|$ of the orbit cancel as in Lemma 11 of the text. So with the function $F$ of that lemma the logarithm of the ratio of the Gaussian integrals is
$$\log\frac{\mathcal G_{B,k}}{\mathcal G_B}=\tfrac12\sum_{a\text{ flipped}}\ \sum_{p}(-1)^{k_1}\log F(p),$$
where $p$ runs over the momenta of $D$ that belong to the color $a$: those with even $k_1$ are the periodic modes on $B$, which drop out, and those with odd $k_1$ are the half-odd modes, which take their place. This is formula (6) of the text for single colors, with the opposite sign. The proof of Lemma 11 treats the colors one by one. So the limit for $\ell\to\infty$, uniformly in the allowed forms $M$, is $-\sum_{a\text{ flipped}}\kappa_a$ with
$$\kappa_a=\sum_x2\log\frac{1+e^{-c|x|}}{1-e^{-c|x|}},\qquad x=\pi\big(\tfrac{m_2}c,m_3,m_4\big),$$
$(m_3,m_4)$ as above for the color $a$. The sum $\kappa_1+\kappa_2+\kappa_3$ is $\kappa_\infty(c)$. (`neutral.py` shows the convergence for $M=1$.)

Finally, by Proposition 8 of the text the weights of these sectors are the same at level $N$ and on the last lattice, up to a negligible error. So for $b\to\infty$, uniformly in $N$,
$$\frac{Z_{0k}(B)}{Z_a(B)}\to\exp\Big(-\sum_{a\text{ flipped}}\kappa_a\Big),\qquad\frac{Z_{1k}(B)}{Z_a(B)}\to0,\qquad\frac{Z_a(B)^2}{2Z_a(D)}\to e^{\kappa_\infty(c)}. \tag{3}$$

**Proposition 3.** *Put $u_a=\frac12\kappa_a$ and $w=(1+(.54\,\kappa_\infty)^2)^{1/2}$. Uniformly in $N$, $\ \limsup_{b\to\infty}\kappa\le\kappa_\infty(c)$, $\ \limsup_{b\to\infty}s_{\mathrm n}(c\ell;2c\ell)\le S_{\mathrm n}(c)$ and $\ \limsup_{b\to\infty}s_a(c\ell;2c\ell)\le S_a(c)$ for $a=1,2,3$, where for $\{a,a',a''\}=\{1,2,3\}$*
$$1+S_{\mathrm n}(c)=w\Big(\prod_a\cosh u_a+\prod_a\sinh u_a\Big),\qquad S_a(c)=w\,\big(\sinh u_a\cosh u_{a'}\cosh u_{a''}+\cosh u_a\sinh u_{a'}\sinh u_{a''}\big).$$

*Proof.* $Z_b(D)>0$, so $A_0(D)\ge\frac12Z_a(D)$. (For the sector $e=0$ this replaces Lemma 5 of the text and loses nothing.) With $A_0(B)=\frac12(Z_a(B)+Z_b(B))$ and (3) the first claim follows. For the others, $\lambda(2h)^{2h}(1+s(2h;2h))=A_0(D)$ and $s(2h;2h)\le s(h;2h)^2\le(.54\,\kappa)^2$. So
$$\delta_{a0}+s_a(h;2h)=\frac{\frac18\sum_{jk}\chi_a(k)Z_{jk}(B)}{\lambda(2h)^h}\le\frac14\sum_{jk}\chi_a(k)\frac{Z_{jk}(B)}{Z_a(B)}\cdot\Big(\frac{Z_a(B)^2}{2Z_a(D)}\Big)^{1/2}\big(1+(.54\,\kappa)^2\big)^{1/2}.$$
By (3) the right side tends to $w\cdot\frac14\sum_k\chi_a(k)\,e^{u_1+u_2+u_3-2\sum_{\text{flipped}}u_{a'}}$. The four exponents are $u_1+u_2+u_3$ and the three with two minus signs, which gives the products of the proposition. $\square$

There is no linear term in $S_{\mathrm n}$, so $S_{\mathrm n}(c)=O(\kappa_\infty(c)^2)$. With $\mu_1=\mu_2=\pi$, $\mu_3=\sqrt2\,\pi$ we have $\kappa_a\le C\sqrt c\,e^{-\mu_ac}$, hence $S_a(c)\le C\sqrt c\,e^{-\mu_ac}$. With $\rho_c=\max\big(2(\frac{12}5\kappa_\infty)^2,\,10\,S_{\mathrm n}(c)\big)$
$$-\frac{\log\rho_c}c\ \ge\ 2\pi-\frac{\log(Cc)}c . \tag{4}$$

### 4. Single charges

For $a\ne0$ the signs $\chi_a(k)$ appear in the sum over $k$, so an upper bound for $A_k(M,4M)$ is not enough. The lower bound costs a term of the order $e^{-2\pi M/\ell}$. That is small against $e^{-\mu_aM/\ell}$, because $\mu_a<2\pi$.

Let $t_k(x)$ be the largest eigenvalue of $\mathsf T_k(x)$, and $r_k(y;x)=\operatorname{Tr}(\mathsf T_k(x)/t_k(x))^y-1$.

**Proposition 4.** *Let $\kappa\le\frac1{19}$ and $Q$ be as in Proposition 1. Let $p_*=\max_k\big(2\log A_k(h,h)-\log A_k(h,2h)\big)\le\frac19$, $Q_*=\max(Q,2p_*)$, and for $a\in\{1,2,3\}$*
$$r_a=\max\big(4Q_*^2,\ 5\,s_a(h;2h)\big)\le\tfrac1{10}.$$
*Then $s_a(M;2M)\le\frac15r_a^{2^i}$ for $M=2^ih$, $i\ge0$. So on the circle of length $2^{i+1}h$ every eigenvalue $\mu$ of $P_0\Pi_aT$ satisfies $(\mu/\lambda)^h\le r_a$.*

*Proof.* Put $q=Q_*^{2^{i+1}}$, $r=r_a^{2^i}$. Then $q\le(r_a/4)^{2^i}\le\frac r4$. The three bounds in the proof of Proposition 1 hold with this $q$, because $Q\le Q_*$.

*(i) $\eta:=\max_kr_k(2M;M)\le.1\,q$.* For $i=0$ Lemma 2 of the text gives $r_k(h;h)\le.54\,p_*\le.27\,Q_*$, and $r_k(2h;h)\le r_k(h;h)^2\le.073\,Q_*^2$. For $i\ge1$ let $p_k'=2\log A_k(M,M)-\log A_k(M,2M)$. In the first reading $A_k(M,M)=\lambda(M)^M(1+\sigma_k(M;M))$ and $A_k(M,2M)=\lambda(2M)^M(1+\sigma_k(M;2M))$. So with $s=s(M;2M)$
$$p_k'-p_0'=2\log\frac{1+\sigma_k(M;M)}{1+s(M;M)}+\log\frac{1+s}{1+\sigma_k(M;2M)}\le\log\frac{1+s}{1-s}.$$
The first term on the right is not positive, because $|\sigma_k|\le s$ on every circle. By symmetry $p_0'$ is the number $p$ of Proposition 1 for $i-1$, so $p_0'\le.101\,Q^{2^i}$. Also $s\le.225\,Q^{2^i}\le.004$, because $i\ge1$ and $Q\le\frac{12}{95}$. So $p_k'\le(.101+.451)\,Q^{2^i}<\frac19$. By Lemma 2 of the text $r_k(M;M)\le.54\cdot.552\,Q^{2^i}\le.299\,Q^{2^i}$, and $r_k(2M;M)\le r_k(M;M)^2\le.09\,q$.

*(ii) The recursion.* In the second reading $A_k(M,4M)=A_k(M,2M)^2e^{-p_k}$ with $p_k=2\log(1+r_k(2M;M))-\log(1+r_k(4M;M))$, so $0\le p_k\le2\eta$. Two of the four signs $\chi_a(k)$ are $-1$. With $\sigma_k=\sigma_k(M;2M)$ and $s=s(M;2M)$
$$\tfrac14\sum_k\chi_a(k)A_k(M,4M)\le\lambda(2M)^{2M}\Big[\tfrac14\sum_k\chi_a(k)(1+\sigma_k)^2+\tfrac14\sum_{\chi_a(k)=-1}(1+\sigma_k)^2(1-e^{-p_k})\Big].$$
The first sum is $2s_a+\frac14\sum_k\chi_a(k)\sigma_k^2=2s_a+2(s_0s_a+s_{a'}s_{a''})$, where $a',a''$ are the other two charges. The last term is at most $\frac12(s_0+s_a+s_{a'}+s_{a''})^2=\frac12s^2$. The second sum is at most $\eta(1+s)^2$. Dividing by $\lambda(4M)^M$ as in (1),
$$s_a(M;4M)\le\big(2s_a(M;2M)+\tfrac12s^2+\eta(1+s)^2\big)\,e^{p/2}\,(1+s(2M;4M))^{1/2}. \tag{5}$$
Here $\frac12s^2\le.026\,q$. $Q\le\frac{12}{95}$ gives $s\le.029$, so $\eta(1+s)^2\le.106\,q$. By induction the right side is at most $(.4\,r+.132\,q)\,e^{.163\,q}\le(.4+.033)\,r\,e^{.041\,r}\le.435\,r$. So $s_a(2M;4M)\le s_a(M;4M)^2\le.19\,r^2\le\frac15r_a^{2^{i+1}}$. $\square$

*The first step.* Let $E=(c\ell,c\ell;\ell,\ell)$. The holonomies $(S^2q_1^jQ_k,\,T^2,\,q_3,\,q_4)$ have the cover of four copies of $E$. $(T^2)^c=q_2$, so the class is again $(j,k)$, and the partition function is $\text{const}\cdot Z_{jk}(E)^4$. As in Section 3, with the roles of the directions 1 and 2 exchanged, for $b\to\infty$ uniformly in $N$
$$\frac{Z_{0k}(E)^2}{2Z_{0k}(B)}\to e^{\kappa^E_k},\qquad\kappa^E_k(c)=\sum_a\sum_x2\log\frac{1+e^{-c|x|}}{1-e^{-c|x|}},\quad x=\pi\big(\tfrac{2n}c,m_3,m_4\big),$$
with $n\in\mathbb Z$ for the colors that are not flipped and $n\in\mathbb Z+\frac12$ for the flipped ones. (As in (6) of the text, the logarithm of the left side is for the Gaussian integrals $-\frac12\sum_p(-1)^{k_2}\log F(p)$, where $p$ runs over the momenta of the class $(0,k)$ on $B$ and $p_2=\frac{2\pi k_2}{2c\ell}$.) Here $|x|\ge\pi$ as before, and this is all that the proof of Lemma 11 of the text uses. $Z_{1k}(E)/Z_{0k}(E)\to0$ and $A_k(B)\ge\frac12Z_{0k}(B)$. So $\limsup p_*\le\max_k\kappa^E_k(c)\le C\sqrt c\,e^{-\pi c}$. Let $r_{a,c}$ be the number $r_a$ with the limits $\kappa_\infty$, $\max_k\kappa_k^E$, $S_a(c)$ in place of $\kappa$, $p_*$, $s_a$. Its first entry is at most $Cc\,e^{-2\pi c}$. So
$$-\frac{\log r_{a,c}}c\ \ge\ \mu_a-\frac{\log(Cc)}c,\qquad a=1,2,3. \tag{6}$$

### 5. Proof of Theorem 6

**Lemma 5 (charges of block fields).** *Let $\mathsf C_3$ act on **one** of the $K$ copies in $U_N$ and on the same copy in $V_m$ by the sign of the links of this copy that leave $x_3=0$ in direction 3. For a bounded gauge-invariant function $F$ of finitely many links of $V_m$ let $\tilde F$ be its conditional expectation given $U_N$. Then $(F\circ\mathsf C_3)^\sim=\tilde F\circ\mathsf C_3$. The same holds for $\mathsf C_4$.*

*Proof.* One block step computes the variable of a coarse bond from the fine links in a patch, which does not wind around the small torus. On a patch that meets the seam $x_3=0$, the change of the signs of the links of the seam is a gauge transformation with values in $G_0=SU(2)^K$: in the chosen copy it is $-1$ on one side of the seam within the patch and $1$ on the other side, in all other copies it is $1$. By (K2), applied to this patch, the variable of the coarse bond changes its sign exactly if its end points lie on different sides, that is if the coarse bond belongs to the coarse seam. The law of the noise does not change. This is a statement about the joint law of all coarse links, although the bonds at one site share a frame and its random choice: the gauge function of a patch is fixed up to a constant sign, a constant sign does not act on frames, connectors and predictions, so different bonds agree about its effect on a common patch; and the rules for the random choices are gauge invariant. (Where the seam lies between two coarse sites does not matter for a gauge-invariant $F$.) Iterate. $\square$

So if $F$ depends on copy 1 only and has the charge $a$ there, then $\tilde F$ has the charge $a$ in copy 1 and is neutral in every other copy.

*Observables.* Let $f$ be real and smooth as in Section 6 of R110t, and let everything refer to copy 1 of $V_0$.

- Charge 1: $\sin X(f)$ with the $X(f)$ of R110t, which is built from $\mathrm{Hol}_3$. This loop crosses the seam of direction 3 once and that of direction 4 not at all, so $X(f)$ changes its sign under $\mathsf C_3$ and not under $\mathsf C_4$.
- Charge 2: the same with the directions 3 and 4 exchanged.
- Charge 0: $\cos X(f)$.
- Charge 3: $\sin X_3(f)$. Let $W_{34}(x)$ be the loop that runs from $x$ once around direction 3 and then once around direction 4, and
$$X_3(f)=\Big(\frac bK\Big)^{\frac12}\frac{\sqrt2\,\sin\frac\pi{2P}}{P^3}\sum_{x}\cos\tfrac{\pi x_3}P\,\cos\tfrac{\pi x_4}P\;f(\tfrac{x_1}P,\tfrac{x_2}P)\;a_0\big(W_{34}(x)\big).$$
$a_0(W_{34}(x))$ changes its sign after one period of $x_3$ and after one period of $x_4$, and so do the cosines. At every flat connection $W_{34}=\pm e_1e_2=\pm e_3$. So $a_0(W_{34})$ vanishes there, and its linear part contains the color 3 only. In a smooth gauge it is $\pm\big(\sum_iy^3_3(x+i\hat3)-\sum_iy^3_4(x+i\hat4)\big)$. The minus sign comes from the holonomy $e_1$ of direction 3, which anticommutes with $e_3$, and with it the linear part is gauge invariant. A mode $p$ contributes to its covariance $4\big(|v_3|^{-2}+|v_4|^{-2}\big)/|v(p)|^2$ for $M=1$ (`neutral.py`, part F). The cosines select $|p_3|=|p_4|=\frac\pi P$, where $|v_3|^2=|v_4|^2=4\sin^2\frac\pi{2P}$. The sum over $x_3,x_4$ gives $\frac{P^2}4$ for each of the four choices of the signs, so the prefactor makes the variance equal to $P^{-2}\sum_m|\hat f(m)|^2/|v(p)|^2$. This tends to $\sum_m|\hat f(m)|^2/(4\pi^2|m|^2+2\pi^2)$ on the torus with sides $(1,1)$, and the proof in Section 6 of R110t gives $\mathbf E\,e^{iX_3(f)}\to\exp(-\frac12\langle f,(-\Delta+2\pi^2)^{-1}f\rangle)$ uniformly in $N$.

*Limits of the correlations.* All four observables $F$ are combinations of the words $e^{\pm iX}$. So steps 1 and 2 of the proof of Theorem 8 of R110t apply, for $X_3$ with $\omega=(k^2+2\pi^2)^{1/2}$. In infinite time on the circle $2c\ell$ and for every $t\ge0$ they give $\omega(\theta F\,\tau_tF)-\omega(F)^2\to\mathcal G^{(a)}_{2c}(t)$. This function is $e^{-c(f)}\sinh I(t)$ for the charges 1, 2, 3, and $e^{-c(f)}(\cosh I(t)-1)$ for the charge 0, with $I(t)=\langle g,e^{-t\omega}g\rangle$. On the plane $I(t)=\int e^{-t\omega(k)}|\hat g(k)|^2dk\to0$, and $\log(I(t)/I(t+1))$ tends to $\pi$, $\pi$, $\sqrt2\,\pi$ for the charges 1, 2, 3. For the charge 0 the logarithm of $\cosh I-1\approx\frac12I^2$ gives $2\pi$. So with $\mu_0=2\pi$
$$\log\frac{\mathcal G^{(a)}_\infty(t)}{\mathcal G^{(a)}_\infty(t+1)}\ \to\ \mu_a\qquad(t\to\infty).$$

*Choice of the constants.* Fix one $f\ge0$, $f\ne0$, with the support required in step 2 of that proof. Then $\hat g(0)\ne0$. Choose an integer $t_1$ such that the four logarithms at $t=t_1$ are at most $\mu_a+\frac\varepsilon3$. Then choose **one** odd $c\ge t_1+2$ with

- $KQ_c<\frac1{11}$ ($K=4c^2$), $\rho_c\le\frac1{20}$, $r_{a,c}\le\frac1{20}$, $\kappa_\infty(c)<\frac1{19}$, $\max_k\kappa^E_k(c)<\frac19$;
- $-\log(2\rho_c)/c\ge2\pi-\varepsilon$ and $-\log(2r_{a,c})/c\ge\mu_a-\varepsilon$ for $a=1,2,3$;
- each of the four logarithms changes by at most $\frac\varepsilon3$, if $\mathcal G^{(a)}_\infty$ is replaced by $\mathcal G^{(a)}_{2c}$ and the two values are then changed by at most $10\,KQ_c$.

This is possible by (4), (6), $KQ_c\to0$ and $\mathcal G^{(a)}_{2c}\to\mathcal G^{(a)}_\infty>0$ at the two times. At last choose $b_0$: the errors $o(1)$ for this $c$ are uniform in $N$.

*Lower bounds.* For $b\ge b_0$ and every $N$, Proposition 3 and Section 4 give the hypotheses of Propositions 1 and 4 with $h=c\ell$, $\rho\le2\rho_c$ and $r_a\le2r_{a,c}$. Let $F$ be a bounded, gauge-invariant function of finitely many links with the charge $a$. As in the proof of Corollary 4 of R110t, on the circle $y=2^{i+1}h$ with $L_1=\infty$ the vector $v'$ that belongs to $F-\omega(F)$ lies in the range of $P_0\Pi_a$ and is orthogonal to $\Omega$. So $\langle v',(T/\lambda)^tv'\rangle\le r^{t/h}\|v'\|^2$ with $r=\rho$ or $r=r_a$. For $i\to\infty$ the states converge (Proposition 3 of R110t), and
$$\omega_\infty(\overline{\theta F}\,\tau_tF)-|\omega_\infty(F)|^2\le r^{t/h}\big(\omega_\infty(\overline{\theta F}F)-|\omega_\infty(F)|^2\big).$$
The part of charge $a$ of a bounded gauge-invariant function of finitely many links is $\frac14\sum_k\chi_a(k)F\circ\mathsf C^k$, a function of the same kind. So these vectors are dense in the sector, and $m_N^{(a)}\ell\ge-\log(r)/c\ge\mu_a-\varepsilon$.

*Upper bounds.* By Lemma 5 $\tilde F$ has the charge of $F$ in copy 1 and is neutral in the other copies. By Proposition 3 of R110t the passage from the circle $2c\ell$ to infinite volume changes $\omega(\theta F\tau_tF)$ by at most $3u$, and $\omega(F)^2$ by at most $2\cdot3u$, because $|F|\le1$. Here $u=KQ\le1.01\,KQ_c$ for large $b$, so the sum is at most $10\,KQ_c$. By the choice of $c$ the logarithm of the ratio of the correlations at $t_1$ and $t_1+1$ is at most $\mu_a+\varepsilon$ for all $b\ge b_0$ and all $N$. The spectral measure of $F-\omega_\infty(F)$ lives on the sector of charge $a$. So $m_N^{(a)}\ell\le\mu_a+\varepsilon$, as in step 4 of the proof of Theorem 8 of R110t.

*$K$ copies and the limit.* The Hilbert space of $K$ independent copies is the tensor product of the spaces of the copies, and so is the sector in which copy 1 has the charge $a$ and all other copies are neutral. If $a\ne0$, its lowest energy is $m_N^{(a)}$ (the other copies in the vacuum). If $a=0$, the lowest energy above the vacuum is $m_N^{(0)}$. In the limits of R110t, Theorem 5, the center symmetries of all copies act on the block fields, and the theorem refers to these sectors. The two bounds are inequalities for correlations of finitely many links of block fields, so they pass to the limit. The projections of the functions of finitely many links are dense in the sectors as before, and the numbers in the upper bounds converge to positive numbers. $\square$

### 6. Tests

| File (`ledger/evidence/YM-R110n/`) | Content | Result |
|---|---|---|
| `recursion.py` | Propositions 1 and 4 with (1), (5) and the bound for $\eta$, on isotropic two-dimensional models with a $\mathbb Z_2\times\mathbb Z_2$ symmetry: Ashkin–Teller models on circles up to 6, pairs of Ising models on circles up to 12; 20 and 58 seeds. The twisted transfer matrices $\mathsf T_k$ are built separately, and their traces agree with the traces with insertions to $2\cdot10^{-10}$ | largest ratio left/right: (1) .56, Prop. 1 .08, (5) .993, Prop. 4 for $i\ge0$ 1.0 (it is 1 at $i=0$ by definition), $\eta$ .09; must be $\le1$ |
| `neutral.py` | signs on the covers of $B$ and $E$ for $c=3,5,7$ and all eight classes; number of flat connections; $\mathcal G_{B,k}/\mathcal G_B$ for $M=1$, $\ell\le16$; tables of $S_{\mathrm n}$, $\rho_c$, $p_*$, $S_a$, $r_{a,c}$ and the brackets; the loop $W_{34}$ against the formula, and the normalization of $X_3$ | PASS; relative error of the check of the loop below $3\cdot10^{-15}$ |

## Not done, not checked

- Nothing here is formal.
- The neutral bound state of [M] is not seen. For that one would need the masses up to errors small against $g(L)^4/L$.
- Uniqueness of the limit: open, as in R110t. "As $g(L)\to0$" is replaced by "for all $b\ge b_0(\varepsilon)$ along the sequences of (S) for the group $G_c$".

## Questions

1. *To the next referee.* The points that I would attack first: step (i) of Proposition 4 for $i\ge1$; the pairs of charges in step (ii); that the seam in Lemma 5 may be moved inside one patch only; the linear part of $W_{34}$.

## References

- [M] T. Misumi, *Glueball bound state and mass gap at weak coupling in SU(2) lattice gauge theory on $\mathbb R^2\times T^2$ with 't Hooft flux*, [arXiv:2612.00849v1](https://arxiv.org/abs/2612.00849v1) (December 1, 2026). Its Theorem 2 has the limits $\omega_0$ and $2\omega_0$, $\omega_0=2\operatorname{arcsinh}\sin\frac\pi{2\ell}$, for fixed $\ell$ and $g_0\to0$. The charge 3 occurs there in the linearized theory, with the free energy $2\operatorname{arcsinh}(\sqrt2\sin\frac\pi{2\ell})$. The paper states that no estimate is uniform in $\ell$, and it names a renormalization group of Bałaban's type as a possible way to the continuum. The way taken here uses the construction of the November source in its place.
