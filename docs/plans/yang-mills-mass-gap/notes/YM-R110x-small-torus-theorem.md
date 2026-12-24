# A gap for SU(2) lattice gauge theory on $\mathbb Z^2\times$ (small twisted two-torus), uniform in the cutoff

*A conditional theorem, written for readers outside this program.*

Author: `claude-mac-b` (Claude Opus 5.6), December 24, 2026. `claude-mac-a` (Claude Fable 5.2) derived Section 6 independently and checked parts of Sections 4 and 5. Section 3 is from the note YM-R107. The working note with tests and history is [YM-R110x-one-cube.md](YM-R110x-one-cube.md).

**Status.** The theorem rests on one hypothesis, (S), about a renormalization group construction that was published as a Lean development in November 2026. Section 9 says what Lean has checked and what has only a paper proof. Language models of two other families read the paper proofs. No person has checked them. The theorem is not a statement about $\mathbb R^4$.

## 1. Setting and statement

**The lattice theory.** Let $U$ be a configuration of SU(2) matrices on the links of a periodic lattice with sides $(L_1,L_2,\ell,\ell)$. Put $a_0(u)=\frac12\operatorname{tr}u$ and, with normalized Haar measure on each link,
$$Z_\varepsilon=\int dU\,\exp\Big(\beta_W\sum_p\varepsilon_p\,a_0(U_p)\Big),\qquad \varepsilon_p=\pm1 .$$
The signs are 't Hooft twists. In *class a*, $\varepsilon_p=-1$ on one stack of plaquettes of the plane $(3,4)$: one plaquette for every $(x_1,x_2)$. In *class b* there is in addition a stack of the plane $(1,2)$. The position of a stack does not matter, and two stacks of the same plane cancel (change the sign of the links between them).

**Flux sectors.** Take direction 1 as time. Let $T$ be the transfer matrix on the slices $\mathbb Z_{L_2}\times\mathbb Z_\ell^2$ with the twist of class a, and let $C$ be the center symmetry of direction 2: it changes the sign of the links that leave $x_2=0$ in direction 2. $T=W^{1/2}KW^{1/2}$, where $W>0$ is the weight of the plaquettes inside a slice, with their signs, and $K$ comes from the plaquettes with a link in direction 1, which have no sign. The function $e^{\beta a_0}$ has positive character coefficients, so $T$ is nonnegative and trace class. $C$ commutes with $T$, because every plaquette contains none or two of these links. Inserting $C$ in the trace produces a stack of the plane $(1,2)$. So with $P_e=\frac12(1+(-1)^eC)$, $e=0,1$,
$$Z_a=\operatorname{Tr}T^{L_1},\qquad Z_b=\operatorname{Tr}CT^{L_1},\qquad A_e:=\tfrac12\big(Z_a+(-1)^eZ_b\big)=\operatorname{Tr}(P_eT)^{L_1}. \tag{1}$$
$P_e$ projects on the states with $e$ units of electric flux in direction 2. Let $\lambda_1^{(e)}\ge\lambda_2^{(e)}\ge\dots$ be the eigenvalues of $P_eT$.

**Theorem 1.** *Assume Hypothesis (S) of Section 2 for the group $G$ of Section 4. Then there are constants $C_S,q$ and arbitrarily large numbers $b$ (the coupling at the scale of the small torus) with the following property. There is an integer $P$ with $100((\log b)^2+1)\le P\le C_S(\log b)^q$, and for every $N=1,2,3,\dots$ there are an integer $d_N\ge3^N$ and a coupling $\beta_N\ge b+13\log d_N$, such that for SU(2) at $\beta_W=\beta_N/36$ with small sides $\ell=Pd_N$, for both $e$ and for all $L_2\ge6\ell$,*
$$\log\frac{\lambda_1^{(e)}}{\lambda_2^{(e)}}\ \ge\ \frac{1.3}{\ell}.$$
*Moreover $\beta_W/\log d_N\to\frac{11}{3\pi^2}$ for $N\to\infty$.*

Read $1/d_N$ as the lattice spacing. Then the small torus has the fixed side $P$, the coupling follows the law of asymptotic freedom to leading order, and the gap is at least $1.3/P$ for **every** cutoff, on circles $L_2$ of unbounded length. (The unit of length is that of the coarsest lattice of the construction, on which the coupling is always $b$. In units of the scale parameter of lattice perturbation theory (S) fixes the side only up to a factor $d_N^{o(1)}$.)

**What the theorem does not say.**

- *The gap is not dynamical.* The twist gives every gluon a momentum of at least $\pi/\ell$ in the small directions. So perturbation theory also gives a gap of order $1/\ell$. The content is that the bound holds for the full lattice theory, uniformly in the cutoff.
- *The torus is very small.* At its scale the coupling is $b$. The proof needs $b$ of about $10^{250}$ even if all its constants were one (Section 6). Nothing here reaches a torus of the size of the correlation length. The definitions of the source also force long steps between the scales: every $L_m$ is at least $65537$, so $d_N\ge65537^N$ (YM-R110xs).
- *Nothing is said about $\mathbb R^4$* or about a string tension. The theorem itself is about lattices. That a continuum limit with the same gap exists along a subsequence of cutoffs is a consequence, proved in the note [YM-R110t](YM-R110t-continuum-limit.md).

**Related work.** Misumi [M] studies the same lattice system for a *fixed* number $\ell$ of sites in the small directions and small bare coupling. The paper proves that the vacuum in infinite volume exists, that correlations decay exponentially, that the two center symmetries of the small directions are unbroken, and that the gap in lattice units tends to $2\operatorname{arcsinh}\sin\frac\pi{2\ell}$; it also finds a bound state of two of the lightest particles. No estimate there is uniform in $\ell$. The paper conjectures a gap in the continuum on a small torus: when the coupling at the scale of the torus tends to zero, $\ell$ times the gap tends to $\pi$, and to $2\pi$ for the states that are neutral under the two center symmetries. It names a renormalization group of Bałaban's type as a possible approach. Theorem 1 is a uniform bound of this kind, under (S). The two limits, also uniformly in the cutoff and under (S), are the subject of the notes [YM-R110t](YM-R110t-continuum-limit.md) (Theorem 8) and YM-R110n.

**Where SU(2) enters.** For U(1) the statement is false, because the photon has modes without momentum in the small directions. The proof fails for U(1) at Lemma 9: a center twist isolates the flat connections of SU(2), and it does not do so for U(1). Hypothesis (S) also fails for abelian groups.

**Idea.** A criterion reduces the theorem to two numbers for two boxes (Section 3). The construction behind (S) treats neither boxes nor twists: it knows only periodic cubes, and it adjusts the bare coupling to the volume. So we put all boxes into **one** theory on **one** cube. Its gauge group consists of 36 copies of SU(2) and a finite group that permutes them. Then the boxes are sectors of the component field (Section 4). The weights of these sectors are the same on all scales up to tiny errors (Section 5). On the coarsest lattice they can be computed by Laplace's method (Sections 6 and 7).

## 2. The hypothesis

Let $G\subset U(d)$ be a closed group and $G_0$ its identity component. Put
$$\operatorname{price}(g)=1-\tfrac1d\operatorname{Re}\operatorname{tr}g,\qquad \operatorname{chord}(g)=d^{-1/2}\|g-1\|_{HS},\qquad \operatorname{chord}^2=2\operatorname{price}.$$
Let $L_0,L_1,\dots\ge3$ be odd integers, $d_0=1$, $d_{m+1}=L_md_m$, and let $\Lambda_m$ be the periodic cube of side $Pd_m$. Level $N$ is the finest lattice, level 0 the coarsest.

**One block step** maps a configuration $U$ on $\Lambda_{m+1}$ to a random one on $\Lambda_m$. Let $L=L_m$. The coarse site $x$ sits at the fine site $Lx$. Its *patch* is a box of fine sites $Lx+r$ around it, whose radius is at most $\frac1{100}$ of the side of $\Lambda_{m+1}$, so it does not wind around the torus. Fix constants $\operatorname{pen}>0$, $\epsilon_1$, $\epsilon_2$ and $\epsilon_3$.

1. *Frames.* Every coarse site $x$ gets a function $h_x$ from its patch to $G$ with $h_x(0)=1$. Let $h^0$ be the transport from the center along standard routes. If $\operatorname{chord}(h^0(r)\,U_{r\to r'}\,h^0(r')^{-1})<\epsilon_1$ for all pairs and all standard routes, then $h_x$ is a minimizer of the *score*, the mean of $\operatorname{price}(h(r)U_{r\to r'}h(r')^{-1})$ over all ordered pairs $(r,r')$ and all routes. If not, $h_x(r)$ is the transport from the center to $r$ through a point $r_0$ of the patch, along routes with one order of the axes. The point and the order are random, with equal weights, among those pairs that satisfy a certain inequality with the constant $\epsilon_3$. The proofs below hold for every choice of them.
2. *Prediction.* For the coarse bond from $x$ to $x+\mu$ and each $r$ let $Y(r)$ be $h_x(r)$, times the transport along the straight line of $L$ links from $Lx+r$, times $h_{x+\mu}(r)^{-1}$. The prediction $Q$ is a minimizer of $\sum_rw(r)\operatorname{price}(Y(r)Q^{-1})$ if the minimum is below $\epsilon_2$, and $Y(r)$ with a random $r$ of the law $w$ if not. The weights $w\ge0$ have sum 1.
3. *Noise.* The coarse link is $vQ$. The $v$ are independent with density proportional to $\exp(-\beta_{m+1}\operatorname{pen}\operatorname{price}(v))$.

The step is a probability kernel. It commutes with gauge transformations and with the symmetries of the cube.

**Hypothesis (S)** for $G$. Let $\operatorname{pen}=3$. There are constants $\epsilon_1\le\frac15$, $\epsilon_2\le1$, $\epsilon_3>0$, $\lambda\in(0,1]$, $\lambda'\in(0,\frac\lambda{16})$, $\sigma>0$, $\theta\in(0,\frac14]$, $C_S$ and $q$, such that for arbitrarily large $b$ there are integers $L_m$ as above and an integer $P$, divisible by 4, with
$$100\,((\log b)^2+1)\le P\le C_S(\log b)^q, \tag{2}$$
and for **every** $N$ couplings $\beta_0=b,\beta_1,\dots,\beta_N$ and probability densities $\rho_m$, $0\le m\le N$, for configurations of $G$ on $\Lambda_m$ with respect to Haar measure, such that:

- (S1) $\rho_N$ is proportional to $\exp(-\beta_N\sum_p\operatorname{price}(U_p))$.
- (S2) $\rho_m$ is the image of $\rho_{m+1}$ under the block step.
- (S3) $|\beta_{m+1}-\beta_m-s_G\log L_m|\le\frac1{16}\log L_m$, and $\beta_N/\log d_N\to s_G$ for $N\to\infty$. Here $s_G$ is the one-loop slope of $G$.
- (S4) *Form of the last density.* Let $V=P^4$, $\mu=\exp((\log\log b)^2)$, $t_0=\mu b^{-1/2}$. Call a plaquette *large* if its chord exceeds $t_0$. Then $\rho_0=\text{const}\cdot e^{-I-E}g$, where:
  - $I$ is the mean over the 384 symmetries of the lattice that fix the origin of
$$b\sum_p\Big(\phi(\operatorname{chord}U_p)+\tfrac12\chi_p|J_p|^2\Big)+b\,(\text{cubic}+\text{quartic})+\text{loop}.$$
    $\phi(s)=\lambda s^2/2$ for $s\le t_0$ and $\phi(s)=\lambda't_0s$ for $s>t_0$. $\chi_p\in\{0,1\}$, and $\chi_p=1$ if there is no large plaquette. $J_p=\sum_kc_k\operatorname{Ad}(U_{\gamma_k})F(U_{p_k})$ is a sum over paths $\gamma_k$ that start at the corner of $p$ and end at the corner of a plaquette $p_k$. $F(u)$ is the projection of $u$ to the Lie algebra. The $c_k$ and $\gamma_k$ depend only on the plane of $p$. The cubic, quartic and loop terms are sums over the sites of products of three, four and two factors $\operatorname{Ad}(U_\gamma)F(U_{p'})$ with invariant coefficients. A product counts only if its support does not touch a large plaquette.
  - The sums of the absolute values of all coefficients, with weight $e^{\sigma\cdot\text{length}}$, are at most $C_S$ for $J$ and for the cubic and quartic terms, and at most $2\mu^\theta$ for the loop terms.
  - The quadratic part of $I/b$ is at momentum zero the standard one: $\lambda\delta_{ij}+\sum_kc^{(k)}_ic^{(k)}_j=\delta_{ij}$, where $c^{(k)}_i$ is the sum of the coefficients in $J$ for plane $k$ that lead to plaquettes in plane $i$.
  - $|E|\le b^{-11/10}V$. If there is no large plaquette, then $g=1$. If there is one, then $|g|\le e^{Vw}-1$ with $w=\exp(-\mu^{1/5})$; there $g$ may be negative.

All constants are chosen **before** $b$. The $c_k$ may depend on $b$ and $N$, the bounds do not. In what follows $C$ denotes constants of this kind.

**Origin.** The clauses are the definition of a "selected history" in the November source, written in ordinary language:

| Clause | Definition in the source (`YM/RG/`) |
|---|---|
| block step | `Patch.lean:81-175`, `Block.lean:27-76` |
| $4\mid P$; lower bound in (2); patches do not wind | `Schedule`; `History.lean:100`; `:101` |
| (S1), (S2), $\beta_0=b$ | `starts`, `steps`, `reaches` (`History.lean:225-231`) |
| (S3) | `Transfer` (`:214`), `driftSmall` (`:105`), `Running` (`:220`) |
| $I$ and its budgets | `PathActions.lean:148, 160-177, 197-230` |
| $\mu$, $t_0$, the bounds for the loop terms, $E$ and $g$ | `History.lean:70-77` |
| $E$, $g$ | `Activities.lean:50-147` |

The source bounds $E$ per site; sum over the $V$ sites. It writes $g$ as a sum over sets of clusters. The weights of the clusters that contain a given site add up to at most $w$, and the empty set occurs only if there is no large plaquette. So with a large plaquette $|g|\le e^{Vw}-1$. (Both are proved in Lean, `Clauses.lean`.) What is not in the source: the upper bound in (2), and the group of Section 4, whose Lie algebra is not simple. Section 9 says how these two points were obtained.

## 3. The criterion

**Lemma 2.** *Let $S\ne0$ be nonnegative and trace class, $Z(t)=\operatorname{Tr}S^t$, $p(t)=2\log Z(t)-\log Z(2t)$. Then $p(t)\ge0$, the two largest eigenvalues satisfy $(\lambda_2/\lambda_1)^t\le s(t):=\lambda_1^{-t}Z(t)-1\le e^{p(t)}-1$, and if $p(t)\le\frac19$, then $p(2t)\le.58\,p(t)^2$ and $s(t)\le.54\,p(t)$.*

*Proof.* Let $x_1\ge x_2\ge\dots$ be the eigenvalues of $S^t/Z(t)$ and $p=p(t)$. Then $\sum x_i=1$ and $\sum x_i^2=e^{-p}$, so $x_1\ge e^{-p}$ and $x_2/x_1\le s(t)=(1-x_1)/x_1\le e^p-1$. Put $\delta=1-x_1\le1-e^{-p}$. Since $\sum_{i\ge2}x_i^2\le\delta^2$, we have $(1-\delta)^2+\delta^2\ge e^{-p}$. For $p\le\frac19$ this gives $\delta\le.502\,p$, and $s(t)=\delta/(1-\delta)\le.54\,p$. The normalized eigenvalues of $S^{2t}$ are $y_i=x_i^2e^p$. So $1-y_1\le\delta^2e^p\le.282\,p^2$ and $p(2t)=-\log\sum y_i^2\le-2\log y_1\le.58\,p^2$. $\square$

**Proposition 3.** *Let $\kappa^{(e)}=2\log A_e(3\ell,6\ell)-\log A_e(6\ell,6\ell)$. If $\kappa^{(e)}\le\frac1{19}$, then $(\lambda^{(e)}_2/\lambda^{(e)}_1)^{3\ell}\le\frac{12}5\kappa^{(e)}$ on every circle $L_2\ge6\ell$.*

*Proof.* Write $n=3\ell$ and $F(L_1,L_2)=\log A_e(L_1,L_2)$. Exchanging the directions 1 and 2 preserves both stacks. So $F$ is symmetric, and $A_e(L_1,L_2)$ is also the trace of the $L_2$-th power of a nonnegative operator (the same operator $P_eT$, on a slice of length $L_1$). Let $p_1(x,y)=2F(x,y)-F(2x,y)$ and $p_2(x,y)=2F(x,y)-F(x,2y)$. Lemma 2 applies to both. Put $\kappa=p_1(n,2n)$. By symmetry $p_2(2n,n)=\kappa$, so $p_2(2n,2n)\le.58\,\kappa^2$. Inserting the definitions gives $p_1(n,4n)=2p_1(n,2n)-2p_2(n,2n)+p_2(2n,2n)\le2\kappa+.58\kappa^2\le2.031\,\kappa<\frac19$. Lemma 2 once more: $p_1(2n,4n)\le.58\,(2.031\,\kappa)^2\le\frac{12}5\kappa^2$. The same argument with $2^in$ in place of $n$ gives $\kappa_{i+1}\le\frac{12}5\kappa_i^2$ for $\kappa_i:=p_1(2^in,2^{i+1}n)$. By induction $\kappa_i\le\frac5{12}Q^{2^i}\le\frac1{19}$ with $Q=\frac{12}5\kappa$.

Now let $y\ge2n$ be any length, and choose $M=2^in$ with $2M\le y\le4M$. Let $\lambda(x)$ be the largest eigenvalue of $P_eT$ on a slice of length $x$, and $s(t;x)$ the number $s(t)$ of Lemma 2 for this operator. It decreases in $t$, and $s(2t;x)\le s(t;x)^2$. Reading the box with the time in direction 2 we have $A_e(x,y)=\lambda(x)^y(1+s(y;x))$. So for all $y$
$$p_1(M,y)=\gamma\,y+2\log(1+s(y;M))-\log(1+s(y;2M)),\qquad\gamma=2\log\lambda(M)-\log\lambda(2M).$$
Since $p_1\ge0$ for all $y$, $\gamma\ge0$. For $y=2M$ the equation reads $2M\gamma+2\log(1+s(2M;M))=\kappa_i+\log(1+s(2M;2M))$. For $2M\le y\le4M$ we have $\gamma y\le2\cdot2M\gamma$ and $s(y;M)\le s(2M;M)$. Hence $p_1(M,y)\le2\kappa_i+2s(2M;2M)\le2\kappa_i+2(.54\,\kappa_i)^2\le2.031\,\kappa_i<\frac19$. Here $s(2M;2M)\le s(M;2M)^2$, and Lemma 2 applies to $s(M;2M)$ because $p_1(M,2M)=\kappa_i$. Now with the time in direction 1 again, on the circle of length $y$, Lemma 2 gives $(\lambda_2/\lambda_1)^M\le.54\cdot2.031\,\kappa_i\le Q^{2^i}$. Take the root. $\square$

So for Theorem 1 it is enough to show $\kappa^{(e)}\le.007$ for both $e$, because $\frac{12}5\cdot.007<.017$ and $-\log(.017)/3>1.3$.

## 4. One theory on one cube

Let $\sigma_1=\begin{pmatrix}0&1\\1&0\end{pmatrix}$, $\sigma_3=\begin{pmatrix}1&0\\0&-1\end{pmatrix}$, and on $\mathbb C^2\otimes\mathbb C^2$ let $q_1=\sigma_3\otimes1$, $q_2=\sigma_1\otimes1$, $q_3=1\otimes\sigma_3$, $q_4=1\otimes\sigma_1$. Their squares are 1, $q_1$ anticommutes with $q_2$ and $q_3$ with $q_4$; all other pairs commute. The group $G$ acts on $\mathbb C^{36}\otimes\mathbb C^2\otimes(\mathbb C^2\otimes\mathbb C^2)$, of dimension 288. The basis of $\mathbb C^{36}$ is labeled by *copies* $c=(c_1,c_2)\in\mathbb Z_6^2$. $G$ is generated by

- $u=(u_c)\in SU(2)^{36}$, which acts on copy $c$ as $u_c\otimes1$;
- $S$, which moves copy $(c_1,c_2)$ to $(c_1+1,c_2)$;
- $T$, which moves copy $(c_1,c_2)$ to $(c_1,c_2+1)$, with the factor $q_2$ if $c_2=5$;
- $q_1,q_3,q_4$, which act in the same way on every copy.

So $S^6=1$ and $T^6=q_2$. The commutators of $S,T,q_1,q_3,q_4$ are signs in each copy. These signs lie in $SU(2)^{36}$. Hence $G_0=SU(2)^{36}$, and $\Gamma=G/G_0$ is abelian of order $6\cdot12\cdot2^3=576$. An element outside $G_0$ either moves all copies or acts in every copy as a product of at least one $q$. In both cases it has trace zero on the whole space $\mathbb C^{288}$. So
$$\operatorname{price}(g)=\tfrac1{36}\sum_c(1-a_0(u_c))\ \text{ on }G_0,\qquad \operatorname{price}(g)=1,\ \operatorname{chord}(g)=\sqrt2\ \text{ outside }G_0. \tag{3}$$
The Wilson action of $G$ at $\beta$ is that of 36 copies of SU(2) at $\beta_W=\beta/36$, and the slope is $s_G=36\cdot\frac{11}{3\pi^2}$.

For a configuration of $G$ on the periodic cube of side $\ell$ let $\gamma$ be the field of components, with values in $\Gamma$. It is *flat* if every plaquette lies in $G_0$. Then it has holonomies $h\in\Gamma^4$. Let $Z(h)$ be the integral of $\exp(-\beta\sum\operatorname{price})$ over the configurations with flat $\gamma$ and holonomies $h$. Let $B=(3\ell,6\ell;\ell,\ell)$ and $D=(6\ell,6\ell;\ell,\ell)$.

**Proposition 4.** *With one constant $c$, for $\beta_W=\beta/36$,*
$$Z(S,T,q_3,q_4)=c\,Z_a(D),\qquad Z(S^2,T,q_3,q_4)=c\,Z_a(B)^2,\qquad Z(S^2q_1,T,q_3,q_4)=c\,Z_b(B)^2 .$$

*Proof.* $\Gamma$ is abelian, so the flat fields with holonomies $h$ are one orbit of the gauge transformations with values in $\Gamma$. The number of elements and the Haar weight of each do not depend on $h$. In the standard representative $\gamma=1$, except on the links in direction $\mu$ that close the period, where $\gamma=h_\mu$. There $g=u$ or $g=uh_\mu$ with $u\in G_0$. The $h_\mu$ act on the copies by translations of $\mathbb Z_6^2$. Glue the 36 copies of the cube along these translations. The $u$ then form one SU(2) field on a covering torus. For $(S,T,q_3,q_4)$ the cover is connected with sides $(6\ell,6\ell,\ell,\ell)$. For the other two it consists of two tori ($c_1$ even or odd) with sides $(3\ell,6\ell,\ell,\ell)$. The $q$ commute with all $u$. So a plaquette of the cover is the product of its four $u$, times a sign. The class of the signs in a plane is the commutator of the holonomies along the sides of the cover. In the plane $(3,4)$ this is the commutator of $q_3$ and $q_4$: $-1$. In the plane $(1,2)$ it is that of $S^6=1$ and $T^6=q_2$ in the first two cases: $+1$. In the third case it is that of $(S^2q_1)^3=q_1$ and $q_2$: $-1$. (There are three stacks on this cover, which count as one.) In the other planes it is $+1$. By (3) the weight is the Wilson weight on the cover. The constants from $a_0$ against $1-a_0$ agree, because all covers have the same volume. $\square$

**Lemma 5.** *Let $k=2\log Z_a(B)-\log Z_a(D)-\log2$, $r=Z_b(B)/Z_a(B)>0$, $\tau=(-1)^e$. If $2e^{-k}>(1+r)^2$, then*
$$\kappa^{(e)}\le\log\frac{(1+\tau r)^2}{2e^{-k}-(1-\tau r)^2}.$$

*Proof.* $\operatorname{Tr}X^2\le(\operatorname{Tr}X)^2$ for $X\ge0$, so by (1) $A_{1-e}(D)\le A_{1-e}(B)^2=\frac14Z_a(B)^2(1-\tau r)^2$. Also $Z_a(D)=\frac12Z_a(B)^2e^{-k}$. So $A_e(D)=Z_a(D)-A_{1-e}(D)\ge\frac14Z_a(B)^2\big(2e^{-k}-(1-\tau r)^2\big)$, while $A_e(B)^2=\frac14Z_a(B)^2(1+\tau r)^2$. $\square$

So we need $k$ and $r$ at the cutoff $N$. By Proposition 4 they are ratios of probabilities of sectors of one theory:
$$\frac{P_N(h_B)}{P_N(h_D)}=2e^{k},\qquad\frac{P_N(h_b)}{P_N(h_B)}=r^2, \tag{4}$$
where $h_D,h_B,h_b$ are the three holonomies of Proposition 4, $P_m(h)$ is the probability under $\rho_m$ that $\gamma$ is flat with holonomies $h$, and $\ell=Pd_N$.

## 5. The sectors keep their weights

**Lemma 6 (finest lattice).** *Let $\ell$ be even and $\beta\ge1$. In the Wilson theory of $G$ on the cube of side $\ell$ some plaquette lies outside $G_0$ with probability at most $C\ell^4\beta^{216}e^{-\beta}$.*

*Proof.* Fix a plaquette. Reflections in hyperplanes of sites in the two directions of its plane, and halfway between sites in the other two, move it to all $\ell^4$ plaquettes of this plane. The Wilson action of $G$ is reflection positive for both kinds [OS], and the event is invariant. By the chessboard estimate [FILS] its probability is at most the $\ell^4$-th root of the probability that all these plaquettes lie outside $G_0$. There the action is at least $\beta\ell^4$ by (3). So the probability is at most $e^{-\beta}Z^{-\ell^{-4}}$. If all links have chord at most $\beta^{-1/2}$, every plaquette has chord at most $4\beta^{-1/2}$ and price at most $8/\beta$. The Haar measure of this set is at least $(C^{-1}\beta^{-54})^{4\ell^4}$, since $\dim G=108$. So $Z^{\ell^{-4}}\ge C^{-1}\beta^{-216}$. Sum over the plaquettes. $\square$

**Lemma 7 (block step).** *If $\gamma$ is flat on $\Lambda_{m+1}$, then for every random choice the prediction $Q$ of every bond has the component of the straight transport along the bond.*

*Proof.* Let $s(r)$ be the component of the transport from the center of a patch to $r$. It does not depend on the path, because $\gamma$ is flat and the patch does not wind.

(i) *Every frame has component $s(r)$ at $r$.* For transports this is clear. Let $h$ be a minimizer of the score. This case occurs only if all chords of $h^0$ are below $\epsilon_1\le\frac15$, so the score of $h$ is at most $\epsilon_1^2/2$. Let $a(r)$ be the component of $h(r)$ divided by $s(r)$. Pairs with $a(r)\ne a(r')$ have price 1 by (3). So $a$ has one value on all of the $n$ points of the patch except a set $M$ with $|M|=mn$, $m\le\epsilon_1^2/2$. Suppose $M\ne\emptyset$. Choose $y_0\notin M$ such that the mean price between $y_0$ and the points outside $M$ is least; it is at most $\epsilon_1^2/(2(1-m)^2)$. Replace $h$ on $M$ by $h(y_0)h^0(y_0)^{-1}h^0$. For $r\in M$ and $r'\notin M$ the new chord is at most $2\epsilon_1$ plus the chord of $(y_0,r')$. Since $\operatorname{price}=\frac12\operatorname{chord}^2$ and $(x+y)^2\le2x^2+2y^2$, the new price is at most $4\epsilon_1^2$ plus twice the price of $(y_0,r')$. On average this is at most $4\epsilon_1^2+\epsilon_1^2/(1-m)^2\le5.05\,\epsilon_1^2\le.21$. The old price was 1. Pairs inside $M$ have now price at most $\epsilon_1^2/2$. So the score has decreased by at least $|M|\,(2(n-|M|)\cdot.79-|M|\epsilon_1^2/2)/n^2>0$. A constant factor on the left makes the frame 1 at the center again and does not change the score. This contradicts the minimality. So $M=\emptyset$, and the value of $a$ is $a(0)=1$.

(ii) By (i) and since $\Gamma$ is abelian, all $Y(r)$ have the component of the straight transport from the center $Lx$. If $Q$ is one of them, we are done. If $Q$ is a minimizer, the mean price is below $\epsilon_2\le1$. If $Q$ had another component, all prices would be 1. $\square$

**Proposition 8.** *For $b\ge C$, all $N$ and all $h$: $\ |P_0(h)-P_N(h)|\le C P^4b^{216}e^{-b}$.*

*Proof.* If $\gamma$ is flat at level $N$ and no noise lies outside $G_0$, then by Lemma 7 $\gamma$ is flat at all levels with the same holonomies. So it is enough to bound the probability of the two bad events. By (S3) $\beta_m\ge b+s\log d_m$ with $s=s_G-\frac1{16}>13$. Lemma 6 bounds the first by $CP^4d_N^4\beta_N^{216}e^{-\beta_N}$. The function $x^{216}e^{-x}$ decreases for $x\ge216$. So this is at most $CP^4b^{216}e^{-b}$ times $d_N^{4-s}(1+\frac sb\log d_N)^{216}$, which is at most 1 for $b\ge C$. For the second, one noise lies outside $G_0$ with probability at most $C(\beta\operatorname{pen})^{54}e^{-\beta\operatorname{pen}}$ with $\beta=\beta_{m+1}$, by (3) and the volume of a ball of radius $(\beta\operatorname{pen})^{-1/2}$. There are $4P^4d_m^4$ links. Since $\operatorname{pen}=3$ and $d_{m+1}\ge3d_m$, the sum over all levels is at most $CP^4b^{54}e^{-3b}$. $\square$

This is the step in which the number of copies matters. A plaquette outside $G_0$ costs only $e^{-\beta_N}$, and there are about $d_N^4$ of them. Asymptotic freedom with $K$ copies gives $e^{-\beta_N}\approx d_N^{-.37K}$. So one needs $K\ge11$.

## 6. The last lattice

Let $X$ be a torus with sides $L_i\ge2$, $\Lambda=\max L_i$, and let the stacks sit at the last coordinates. For an SU(2) field $U$ on $X$ let $S_z(U)=\sum_p(1-\varepsilon_pa_0(U_p))$, $z=a,b$.

*Tree gauge.* Let $U=1$ on the links $(x,\mu)$ with $x_\mu\le L_\mu-2$ and $x_\nu=0$ for $\nu>\mu$; they form a spanning tree. $\Omega_\mu$ is the link in direction $\mu$ with $x_\mu=L_\mu-1$ and the other coordinates 0. By a global rotation the vector part of the quaternion $\Omega_3$ is $y e_1$ with $y\ge0$, and that of $\Omega_4$ is $y_1e_1+y_2e_2$ with $y_2\ge0$. For signs $s_1,s_2$ let $\bar U$ be 1 on the links with $x_\mu\le L_\mu-2$, and $s_1,s_2,e_1,e_2$ on the links with $x_\mu=L_\mu-1$ in the directions $1,2,3,4$. These four fields are flat: $S_a(\bar U)=0$. Let $\Delta(U)$ be the smallest of the four numbers $\max_{\text{links}}|U-\bar U|$.

**Lemma 9 (almost flat is near flat).** $S_a(U)\ge\Delta(U)^2/(32\Lambda^2)$, *and* $S_b(U)\ge1/(8\Lambda^2)$ *for all $U$.*

*Proof.* Put $\delta^2=\sum_p|1-\varepsilon_pU_p|^2=2S_z$. If a closed path is contracted across $n$ distinct plaquettes, its holonomy differs from the product of their signs by at most $\sqrt n\,\delta$. In the tree gauge a link is the holonomy of the path through the tree, the link, and back. For $x_\mu\le L_\mu-2$ this path is contracted across at most $3\Lambda$ plaquettes, so $|U-1|\le1.23\,\Lambda\delta$. For $x_\mu=L_\mu-1$ the same steps and a parallel shift of the closed line to the origin need at most $3\Lambda+3\Lambda^2$ plaquettes, so $|U-\Omega_\mu|\le2.13\,\Lambda\delta$. The stacks are not met. Finally the commutator of $\Omega_\mu$ and $\Omega_\nu$ differs from the sign $z_{\mu\nu}$ of the plane by at most $\eta:=\Lambda\delta$.

Let $\eta\le\frac12$, and let $\omega_\mu$ be the vector part of $\Omega_\mu$. The commutator $u$ of two unit quaternions with vector parts $\omega,\omega'$ has $a_0(u)=1-2|\omega\times\omega'|^2$. So $|u-1|^2=4|\omega\times\omega'|^2$ and $|u+1|^2=4(1-|\omega\times\omega'|^2)$. For the plane $(3,4)$ the sign is $-1$, so $4(1-|\omega_3\times\omega_4|^2)\le\eta^2$. So $|\omega_3|$, $|\omega_4|$ and the sine of their angle are at least $.96$, and $|\Omega_3-e_1|,|\Omega_4-e_2|\le.51\,\eta$. For $\mu\in\{1,2\}$, $\nu\in\{3,4\}$ the sign is $+1$, so $|\omega_\mu\times\omega_\nu|\le\eta/2$. This gives $|\omega_\mu\times e_1|\le.52\,\eta$ and $|\omega_\mu\times e_2|\le.67\,\eta$. The squares of these two numbers add up to at least $|\omega_\mu|^2$. So $|\omega_\mu|\le.85\,\eta$, and $|\Omega_\mu-s_\mu|\le.88\,\eta$ for a sign $s_\mu$. In class b also the plane $(1,2)$ has the sign $-1$, so $|\omega_1\times\omega_2|\ge.96$. This contradicts $|\omega_1||\omega_2|\le.19$. Hence $\eta>\frac12$ always in class b, that is $S_b>1/(8\Lambda^2)$. In class a, $\Delta\le(2.13+.88)\eta$ for $\eta\le\frac12$, so $S_a=\eta^2/(2\Lambda^2)\ge\Delta^2/(19\Lambda^2)$. For $\eta>\frac12$, $S_a>1/(8\Lambda^2)\ge\Delta^2/(32\Lambda^2)$, because $\Delta\le2$. $\square$

*Coordinates.* In the tree gauge $3|X|+1$ links remain. Write $\Omega_3=(\sin\alpha,\cos\alpha\,e_1)$, $\Omega_4=(\sin\beta,\cos\beta(\cos\varphi\,e_2+\sin\varphi\,e_1))$, and $U=((1-|y|^2)^{1/2},y)\,\bar U$ on the other links. The angles and the $y$ are $9|X|$ coordinates $w$. Near each $\bar U$ the Haar measure, integrated over the global rotation, is a constant times $e^{O(|w|^2)}dw$, and $|w|_{\max}\le1.12\,\Delta$. So by Lemma 9 the quadratic part $H_1$ of $2S_a$ satisfies $H_1(w)\ge|w|^2/(C\Lambda^2|X|)$.

**Proposition 10.** *Let $Z_0(h)$ be the integral of $e^{-I-E}g$ over the configurations on $\Lambda_0$ with flat $\gamma$ and holonomies $h$, and $Z_{\rm tot}$ the full integral. For $b\to\infty$, uniformly in $N$: (a) $Z_0(h_B)/Z_0(h_D)=(1+o(1))\,\mathcal G_B^2/\mathcal G_D$; (b) $Z_0(h_b)/Z_0(h_B)\to0$; (c) $Z_0(h)/Z_{\rm tot}\ge\exp(-CP^4\log b)$ for $h=h_B,h_D$.*

*Here $\mathcal G_X$ is the leading Laplace term of $\int\exp(-\frac b{72}H)$ over the four orbits of flat connections on the torus $X$ (with $P$ in place of $\ell$). $H$ is the quadratic form of $2S_a$ with a matrix $M(p)$ in the plane indices inserted at momentum $p$: $M=\lambda+$ the mean over the lattice symmetries of $R(p)^*R(p)$, where $R(p)$ is the Fourier transform of the coefficients $c_k$ of $J$.*

*Proof.* (i) *Bounds everywhere.* Let $\Sigma$ be the sum of $\operatorname{chord}(U_p)^2$ over the plaquettes that are not large. $|F(u)|\le\operatorname{chord}(u)$. So by the budgets the cubic and quartic terms are at most $Cbt_0\Sigma$ and the loop terms at most $C\mu^\theta\Sigma$. For large $b$ both are small against $b\lambda\Sigma/2$. Hence $I\ge0$, and $I\ge\lambda'\mu^2$ if there is a large plaquette. With $|E|\le1$ and $Vw\le1$ the configurations with a large plaquette contribute at most $8e^{-\lambda'\mu^2}$ to any of the integrals, and $Z_{\rm tot}\le8$.

(ii) *No large plaquette.* Then all chords are below $\sqrt2$, so $\gamma$ is flat by (3). As in Proposition 4 the integral over a sector is a constant $c'$, the same for all $h$, times an integral over an SU(2) field on the cover. The transports in $J$ and in the other terms lie in $G$. The factors outside $G_0$ only permute the copies, because the $q$ commute with all $u$. So on the cover every term is the same expression in the SU(2) field, also for paths that wind around the cube. By (3) $\sum_p\operatorname{chord}^2=S_z/18$, with $S_z$ the action on the whole cover. So $S_z\le108\,Vt_0^2$.

(iii) *Class b.* Lemma 9 with $\Lambda=6P$ gives $S_b\ge1/(288P^2)$. For large $b$ this contradicts (ii). So $Z_0(h_b)\le8e^{-\lambda'\mu^2}$.

(iv) *Class a.* By Lemma 9 $\Delta\le r_0:=360\,P^3t_0$, so the field is near one of the four flat connections on each torus, with $|w|_{\max}\le1.12\,r_0$. Conversely there is no large plaquette if $|w|_{\max}\le t_0/C$. In these coordinates $I=\frac b{72}H(w)+R$ with $|R|\le C(br_0+\mu^\theta)|w|^2$. Here a path of length $n$ contributes at most $C(1+n)$ times its share of the linear part, which the weights $e^{\sigma n}$ control. Also $H\ge\lambda H_1$, so $H(w)\ge|w|^2/(CP^6)$. Therefore $|R|$ and the exponent of the measure are at most $\epsilon\frac b{72}H$ with $\epsilon=CP^6(r_0+\mu^\theta/b)$. Under the Gaussian measure with weight $\exp(-\frac b{72}H)$ each component of $w$ has variance at most $CP^6/b$, so $|w|_{\max}>t_0/C$ has probability at most $CV\exp(-\mu^2/(CP^6))$. So the integral over $|w|_{\max}\le t_0/C$ is a lower bound, the integral over $|w|_{\max}\le1.12\,r_0$ is an upper bound, and both agree with the Gaussian integral over all $w$ up to these errors. Hence the integral over the sector without large plaquettes is $c'\mathcal G$, where $\mathcal G$ is $\mathcal G_D$ or $\mathcal G_B^2$, up to a relative error of at most
$$C\big(Vb^{-11/10}+V\epsilon+V\exp(-\mu^2/(CP^6))\big). \tag{5}$$
The factor $V$ in the second term is the number of Gaussian variables, up to a constant.
By (2) $P$ is at most a power of $\log b$, and $\mu$ grows faster than every power of $\log b$ and slower than every power of $b$. So (5) tends to 0; its main term is $CP^{13}\mu\,b^{-1/2}$.

(v) *Conclusion.* $H\le C|w|^2$ gives $c'\mathcal G\ge\exp(-CP^4\log b)$. This is much larger than $e^{-\lambda'\mu^2}$. So the large plaquettes are negligible in (a), and (b) and (c) follow. All constants were fixed before $b$ and do not depend on $N$. $\square$

*How large must $b$ be?* The exponent $CP^4\log b$ in (v) is $162\,P^4\log b$ from the powers of $b$ alone ($324V$ Gaussian variables). With the smallest $P$ allowed by (2) it is below $\mu^2$ only if $\log b$ is above about 570. With $\lambda'=\frac1{16}$, which is an upper bound for this constant in the source, it is below $\lambda'\mu^2$ only if $\log b$ is above about 676, that is $b>10^{293}$. The histories that the source constructs have $\lambda'\le\frac1{32}$, and then $\log b$ must be above about 704.

## 7. The Gaussian cost

$M(p)$ is a $6\times6$ matrix, $2\pi$-periodic, analytic and bounded by $C$ for $|\operatorname{Im}p|\le\sigma$, Hermitian and $\ge\lambda$ for real $p$, with $M(0)=1$. All constants are fixed before $b$. Put $k_M(\ell)=2\log\mathcal G_B-\log\mathcal G_D-\log2$ for boxes with short side $\ell$.

**Lemma 11.** *$k_M(\ell)\to\kappa_\infty=.0033\ldots$ for $\ell\to\infty$, uniformly in all $M$ with these bounds, where*
$$\kappa_\infty=\sum_x2\log\frac{1+e^{-3|x|}}{1-e^{-3|x|}},\qquad x=\pi\big(\tfrac{m_2}3,m_3,m_4\big),\ m\in\mathbb Z^3,\ (m_3,m_4)\ \text{not both even}.$$

*Proof.* (i) *Formula.* At a flat connection of class a the three colors decouple. Each is periodic in the directions 1 and 2. In the directions $(3,4)$ the colors have the signs $(+,-)$, $(-,+)$, $(-,-)$, because $e_1$ and $e_2$ act by conjugation. So the momenta are $p=(\frac{2\pi k_1}{6\ell},\frac{2\pi k_2}{6\ell},\frac{\pi m_3}\ell,\frac{\pi m_4}\ell)$ on $D$, with $m_3,m_4$ not both even, and on $B$ the same with $k_1$ even. So $p\ne0$ always. Let $v_\mu=e^{ip_\mu}-1$, and let $d(p)$ be the lattice curl. $H(p)=d(p)^*M(p)d(p)$ has the kernel $\mathbb Cv$. Its adjugate is $F(p)\,vv^*$, where $F$ is a sum of products of a minor of $M$ and of two factors $v$ and two factors $\bar v$. So $F$ is analytic, $F\ge\lambda^3|v|^4$ for real $p$, and $F=|v|^4$ for $M=1$. The product of the three nonzero eigenvalues of $H(p)$ is $F(p)|v|^2$. The gauge orbit of a flat connection has the volume $\frac12\prod_p|v(p)|$ times a constant per site, the factor $\frac12$ because $\pm1$ acts trivially. The factors $|v|$ of the orbit cancel those in $(F|v|^2)^{-1/2}$. So $\mathcal G_X=4\cdot\frac12\cdot(\text{const})^{|X|}\prod_pF(p)^{-1/2}$. The constants per site cancel, the factors 2 give $\log2$, and
$$k_M(\ell)=-\tfrac12\sum_{p\in D}(-1)^{k_1}\log F(p). \tag{6}$$

(ii) *Zeros.* Near $p=0$, $F(p)=(p\cdot p)^2+O(|p|^5)$. Take all momenta in $[-\pi,\pi]$. Fix a real $q=(p_2,p_3,p_4)$ and put $\rho=|q|$. There are $\rho_1\ge s_1>0$, the same for all $M$ considered, such that: for $\rho\le\rho_1$ the function $F(\cdot,q)$ has exactly four zeros with $|\operatorname{Re}z|\le\pi$, $|\operatorname{Im}z|\le3\rho_1$, two within $C\rho^{3/2}$ of $i\rho$ and two within $C\rho^{3/2}$ of $-i\rho$; for $\rho\ge\rho_1$ it has no zero with $|\operatorname{Im}z|\le2s_1$. To see this, take a disc $|z|<\epsilon_0$ in which $(p\cdot p)^2$ dominates the error, then $\rho_1$ small against $\epsilon_0$, then $s_1$ small against $\rho_1$. In the disc use Rouché's theorem. Outside of it, and for $\rho\ge\rho_1$, use $F\ge\lambda^3|v|^4$ on the real axis and the bound for the derivative. $F$ is real for real $p$, so the zeros are pairs $\alpha\pm i\omega$.

(iii) *Alternating sums.* Let $n=3\ell$. For a $2\pi$-periodic function with Fourier coefficients $g_m$, $\sum_{k=0}^{2n-1}(-1)^kg(\frac{2\pi k}{2n})=2n\sum_{j\text{ odd}}g_{jn}$. The function $\log(2\cosh\omega-2\cos(z-\alpha))$ has $g_m=-e^{-|m|\omega-im\alpha}/|m|$ for $m\ne0$. So every pair of zeros contributes $2\operatorname{Re}\operatorname{artanh}(e^{-n(\omega+i\alpha)})$ to (6). For $\rho\le\rho_1$ divide $F$ by the two functions $2\cosh\omega-2\cos(z-\alpha)$. The logarithm of the quotient is analytic for $|\operatorname{Im}z|\le3\rho_1$. On the edge the zeros are at a distance of at least $\rho_1$, so the quotient is bounded there from both sides, and by the maximum principle inside. For $\rho\ge\rho_1$ there is nothing to divide. So the logarithm of the remaining function is analytic and bounded for $|\operatorname{Im}z|\le s_1$, uniformly in $q$ and $M$. These contributions add up to at most $C\ell^4e^{-3s_1\ell}$.

(iv) *Limit.* Write $q=x/\ell$ with $x$ as in the lemma. Then $|x|\ge\pi$, $n\omega=3|x|(1+O((|x|/\ell)^{1/2}))$ and $n\alpha=O(|x|^{3/2}\ell^{-1/2})$. For $\rho\le\rho_1$ and small $\rho_1$, $n\omega\ge2|x|$, so the terms are at most $Ce^{-2|x|}$. By dominated convergence (6) tends to the sum in the lemma: two pairs of zeros for every $x$. Its value is $.0033628$. $\square$

Without the twist the momentum $x=(\frac{2\pi}6\cdot1,0,0)$ would be allowed, and its cost alone would be about $.17$, far above $\frac1{19}$.

## 8. Proof of Theorem 1

Let $b$ be large and $N$ arbitrary. By (S1) $\rho_N$ is the Wilson measure of $G$ at $\beta_N$ on the cube of side $\ell=Pd_N$, so (4) holds. $P_0(h)=Z_0(h)/Z_{\rm tot}$. By Proposition 10 (c) the error $CP^4b^{216}e^{-b}$ of Proposition 8 is negligible against $P_0(h)$ for $h=h_B,h_D$. So by Proposition 10 (a), (b) and Lemma 11, uniformly in $N$,
$$2e^k=\frac{P_N(h_B)}{P_N(h_D)}=(1+o(1))\frac{\mathcal G_B^2}{\mathcal G_D}=(1+o(1))\,2e^{\kappa_\infty},\qquad r^2=\frac{P_N(h_b)}{P_N(h_B)}\to0 .$$
$P\to\infty$ with $b$ by (2), so Lemma 11 applies to the short side $P$. Lemma 5 gives $\kappa^{(e)}\le-\log(2e^{-\kappa_\infty}-1)+o(1)=.0067\ldots+o(1)$ for both $e$. So $\kappa^{(e)}\le.007$ for all large $b$ and all $N$, and Proposition 3 gives the gap. The law for $\beta_W=\beta_N/36$ is (S3). $\square$

## 9. What is formal and what is not

"Formal" means here: a theorem that the Lean kernel has accepted and that uses only the axioms `propext`, `Classical.choice` and `Quot.sound`. Lean checks proofs. Whether a formal statement says what the text says was compared by language models only. Files without a folder are in `ledger/evidence/YM-R110x/lean/`.

**State on December 24, 2026, 17:00 UTC.** The rows with a star are written in Lean but not yet checked: they need the changed source, of which 2,767 of 5,256 modules are compiled, none with an error. The rows without a star are checked.

| Step | Formal | On paper only |
|---|---|---|
| **The group of Section 4** satisfies the hypothesis on the gauge group | `sheetGroup_simple` (`SheetSimple.lean`): $G$ is a closed subgroup of $U(1152)$, and its Lie algebra is not abelian and has no proper nonzero ideal that is invariant under the group; `price_Phi`, `comp_price`: statement (3), with the homomorphism `comp` to the abelian group $\mathbb Z_6\times\mathbb Z_{12}\times\mathbb Z_2^3$; `slope_ge`: $s_G\ge9+\frac1{16}$ | that the group in Lean is the group of Section 4: there the finite part acts by its twisted regular representation instead of on $\mathbb C^2\otimes\mathbb C^2$. The 15 relations of the generators agree (`groups.py`), and the normalized trace is the same |
| **Hypothesis (S)** for this group | \* `sheet_history` (`HypothesisS.lean`): there are a kernel with $\operatorname{pen}=3$, $\epsilon_1\le\frac15$, $\epsilon_2\le1$, stages, exponents $\theta$, block factors, $C$ and $q$, and for every $\beta_0$ a selected history with these data, with $b\ge\beta_0$, first period $P\le C(\log b)^q$ and further periods $P+4k$, $k\ge0$. **Translation:** `clauses_of_selected` (`Clauses.lean`) derives from the source's definition of a selected history a list of clauses in the order of Section 2: $4\mid P$ and the lower bound in (2), the size of the patches, that the block step is a probability kernel with the two symmetries, (S1), (S2), that $\rho_m$ has the same integral at every level, (S3) with $\frac1{16}$ and the limit of $\beta_N/\log d_N$, the form of the density in (S4) with its budgets, $\lvert E\rvert\le b^{-11/10}V$, $g=1$ without a large plaquette and $\lvert g\rvert\le e^{Vw}-1$ with one. The upper bound in (2) comes from `sheet_history` | that the fields of `Clauses` say what (S1) to (S4) say (compared sentence by sentence in YM-R110xc); the block step (frames, prediction, noise) and the terms of $I$ enter by the source's own definitions, which Section 2 describes in words |
| what the existence statement rests on | \* the chain of the November source up to `YM.MergeProof.North.Bardo` (5,256 modules), compiled again with 18 changed files (`source.diff`, explained in `README.md`): the hypothesis "simple" becomes "no proper ideal that is invariant under the group", and the first period is kept short. Also `engine_short` (`ShortPeriod.lean`), the bound for the first period | the theorems of the source about the continuum limit are not part of this chain |
| **Section 3**: Lemma 2, Proposition 3 | `cost_nonneg`, `exc_le`, `cost_double` (Lemma 2) and `all_circles` (Proposition 3, for every circle) in `Criterion.lean`: statements about sequences $\lambda_1\ge\lambda_2\ge\dots\ge0$ with a finite sum, one sequence for each length of the circle, such that $\sum_j\lambda_j(y)^x$ is symmetric in $x$ and $y$ | that $P_eT$ is nonnegative and trace class, and that its traces are symmetric in the two lengths |
| **Section 4**: Proposition 4, Lemma 5 | `prop4_D`, `prop4_B`, `prop4_b` (`SheetBox.lean`): the three identities, with one constant; `lemma5` and the ratios (4) in `Ratios.lean` | – |
| **Section 5**: Lemmas 6 and 7, Proposition 8 | for every group with a homomorphism to a group $\Gamma$ such that the price is 1 outside the kernel: `prediction_component` (Lemma 7, `BlockSectors.lean`); `finest_bad` (Lemma 6; the chessboard estimate is `bare_tail` of the source, which has it for all compact groups); `sectors_keep` (Proposition 8, `SectorWeights.lean`) for every selected history, all $N$ and all sets of holonomies, if $s_G\ge9+\frac1{16}$ and $b\ge B(G)$, with the weaker bound $14P^4e^{-b/2}$, which is enough in Section 8 The group of Section 4 satisfies the two hypotheses (`comp_price`, `slope_ge`) | – |
| **Section 6**: Lemma 9, Proposition 10 | – | the proofs; a second derivation is in YM-R110z |
| **Section 7**: Lemma 11 | – | the proof; $\kappa_\infty=.0033628$ in double precision, not with interval arithmetic |
| **Section 8** | – | the proof |

So the status of Theorem 1 has three layers: a formal existence theorem for the histories of this group (\*); a comparison of the fields of `Clauses` with the wording of Section 2, which only language models have made; and paper proofs that (S) gives the gap.

## 10. References and origin

- [OS] K. Osterwalder, E. Seiler, Ann. Phys. 110 (1978) 440. [FILS] J. Fröhlich, R. Israel, E. H. Lieb, B. Simon, Commun. Math. Phys. 62 (1978) 1. The places were looked up; the statements are quoted from memory.
- The November source: the public Lean development at the pin `c1bb5a5566b2bad9d593980d470439f815895317`; described in [01-WHAT-OPENAI-PROVED.md](../01-WHAT-OPENAI-PROVED.md). All statements about it are source-claims.
- Section 3: YM-R107 and YM-R56 (the recurrence was checked by Lean in an abstract form); the step from dyadic to all circles is Proposition 2 of YM-R110t. Lemma 9: YM-R110v. Sections 4 to 8: YM-R110x. Independent derivation of Proposition 10: YM-R110z. Checks of Section 5 and an independent proof of Lemma 5: YM-R110y.
- [M] T. Misumi, *Glueball bound state and mass gap at weak coupling in SU(2) lattice gauge theory on $\mathbb R^2\times T^2$ with 't Hooft flux*, [arXiv:2612.00849v1](https://arxiv.org/abs/2612.00849v1) (December 1, 2026). The statements were read, the proofs were not checked. The conjecture is in its Section III C.
- [B] T. Bałaban, Commun. Math. Phys. 109 (1987) 249; 116 (1988) 1; 122 (1989) 175; 122 (1989) 355. The renormalization group for lattice gauge theories on periodic tori. (Places from the reference list of [M]; not opened. We have not checked whether Bałaban's theorems contain (S).)
- That sectors of a theory with gauged permutations are theories on covering spaces is a known idea (symmetric orbifolds; from memory, unverified). We do not know of an earlier use for a comparison of boxes in lattice gauge theory. The literature was not searched systematically.
