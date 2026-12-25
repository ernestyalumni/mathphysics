# A gap for SU(2) lattice gauge theory on $\mathbb Z^2\times$ (small twisted two-torus), uniform in the cutoff

*Written for readers outside this program. The proof in this text assumes Hypothesis (S); Lean has checked both the proof and the hypothesis.*

Author: `claude-mac-b` (Claude Opus 5.6), December 24, 2026. `claude-mac-a` (Claude Fable 5.2) derived Section 6 independently, checked parts of Sections 4 and 5, and wrote the Lean proofs of Lemma 9, of Lemma 11, of Haar measure in coordinates and of the last step. Section 3 is from the note YM-R107. The working note with tests and history is [YM-R110x-one-cube.md](YM-R110x-one-cube.md).

**Status.** Lean has checked Theorem 1 with no hypothesis left (Section 9). This has two parts: Hypothesis (S) implies Theorem 1, and Hypothesis (S) holds for the group used here. The second part is a renormalization group construction that was published as a Lean development in November 2026; we compiled it again with a weaker hypothesis on the group and a short first period. The proofs below are for readers; those of Sections 6 and 7 follow the formal ones. Language models compared the statements and read the proofs. No person has checked anything here. The theorem is not a statement about $\mathbb R^4$.

## 1. Setting and statement

**The lattice theory.** Let $U$ be a configuration of SU(2) matrices on the links of a periodic lattice with sides $(L_1,L_2,\ell,\ell)$. Put $a_0(u)=\frac12\operatorname{tr}u$ and, with normalized Haar measure on each link,
$$Z_\varepsilon=\int dU\,\exp\Big(\beta_W\sum_p\varepsilon_p\,a_0(U_p)\Big),\qquad \varepsilon_p=\pm1 .$$
The signs are 't Hooft twists. In *class a*, $\varepsilon_p=-1$ on one stack of plaquettes of the plane $(3,4)$: one plaquette for every $(x_1,x_2)$. In *class b* there is in addition a stack of the plane $(1,2)$. The position of a stack does not matter, and two stacks of the same plane cancel (change the sign of the links between them).

**Flux sectors.** Take direction 1 as time. Let $T$ be the transfer matrix on the slices $\mathbb Z_{L_2}\times\mathbb Z_\ell^2$ with the twist of class a, and let $C$ be the center symmetry of direction 2: it changes the sign of the links that leave $x_2=0$ in direction 2. $T=W^{1/2}KW^{1/2}$, where $W>0$ is the weight of the plaquettes inside a slice, with their signs, and $K$ comes from the plaquettes with a link in direction 1, which have no sign. The function $e^{\beta a_0}$ has positive character coefficients, so $T$ is nonnegative and trace class. $C$ commutes with $T$, because every plaquette contains none or two of these links. Inserting $C$ in the trace produces a stack of the plane $(1,2)$. So with $P_e=\frac12(1+(-1)^eC)$, $e=0,1$,
$$Z_a=\operatorname{Tr}T^{L_1},\qquad Z_b=\operatorname{Tr}CT^{L_1},\qquad A_e:=\tfrac12\big(Z_a+(-1)^eZ_b\big)=\operatorname{Tr}(P_eT)^{L_1}. \tag{1}$$
$P_e$ projects on the states with $e$ units of electric flux in direction 2. Let $\lambda_1^{(e)}\ge\lambda_2^{(e)}\ge\dots$ be the eigenvalues of $P_eT$.

**Theorem 1.** *Assume Hypothesis (S) of Section 2 for the group $G$ of Section 4. Then there are constants $C_S,q$ and arbitrarily large numbers $b$ (the coupling at the scale of the small torus) with the following property. There is an integer $P$ with $100((\log b)^2+1)\le P\le C_S(\log b)^q$, and for every $N\ge0$ there are an integer $d_N\ge3^N$ and a coupling $\beta_N\ge b+13\log d_N$, such that for SU(2) at $\beta_W=\beta_N/36$ with small sides $\ell=Pd_N$, for both $e$ and for all $L_2\ge6\ell$,*
$$\log\frac{\lambda_1^{(e)}}{\lambda_2^{(e)}}\ \ge\ \frac{1.3}{\ell}.$$
*Moreover $\beta_W/\log d_N\to\frac{11}{3\pi^2}$ for $N\to\infty$.*

Read $1/d_N$ as the lattice spacing. Then the small torus has the fixed side $P$, the coupling follows the law of asymptotic freedom to leading order, and the gap is at least $1.3/P$ for **every** cutoff, on circles $L_2$ of unbounded length. (The unit of length is that of the coarsest lattice of the construction, on which the coupling is always $b$. In units of the scale parameter of lattice perturbation theory (S) fixes the side only up to a factor $d_N^{o(1)}$.)

**What the theorem does not say.**

- *The gap is not dynamical.* The twist gives every gluon a momentum of at least $\pi/\ell$ in the small directions. So perturbation theory also gives a gap of order $1/\ell$. The content is that the bound holds for the full lattice theory, uniformly in the cutoff.
- *The gap is inside each flux sector.* Theorem 1 compares levels with the same $e$. It gives no lower bound for the distance $|\log(\lambda_1^{(0)}/\lambda_1^{(1)})|$ between the lowest levels of the two sectors. This distance is a tunneling effect, and it is expected to be exponentially small in $b$.
- *The torus is very small.* At its scale the coupling is $b$. The proof below needs $b$ above $10^{480}$ even if all its constants were one, and better estimates of the errors would not bring it below $10^{290}$ (Section 6). Nothing here reaches a torus of the size of the correlation length. The definitions of the source also force long steps between the scales: every $L_m$ is at least $65537$, so $d_N\ge65537^N$ (YM-R110xs).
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
  - The quadratic part of $I/b$ is at momentum zero the standard one: $\lambda\delta_{ij}+\sum_kc^{(k)}_ic^{(k)}_j=\delta_{ij}$ for all planes $i,j$, where $c^{(k)}_i$ is the sum of the coefficients in $J$ for plane $k$ that lead to plaquettes in plane $i$.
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

(i) *Every frame has component $s(r)$ at $r$.* For transports this is clear. Let $h$ be a minimizer of the score. This case occurs only if all chords of $h^0$ are below $\epsilon_1\le\frac15$, so the score of $h$ is at most $\epsilon_1^2/2$. Let $a(r)$ be the component of $h(r)$ divided by $s(r)$. Pairs with $a(r)\ne a(r')$ have price 1 by (3). So $a$ has one value on all of the $n$ points of the patch except a set $M$ with $|M|=mn$, $m\le\epsilon_1^2/2$. Suppose $M\ne\emptyset$. Choose $y_0\notin M$ such that the mean price between $y_0$ and the points outside $M$, over both orders of the pair, is least; it is at most $\epsilon_1^2/(2(1-m)^2)$. Replace $h$ on $M$ by $h(y_0)h^0(y_0)^{-1}h^0$. For $r\in M$ and $r'\notin M$ the new chord is at most $2\epsilon_1$ plus the chord of $(y_0,r')$. Since $\operatorname{price}=\frac12\operatorname{chord}^2$ and $(x+y)^2\le2x^2+2y^2$, the new price is at most $4\epsilon_1^2$ plus twice the price of $(y_0,r')$. On average this is at most $4\epsilon_1^2+\epsilon_1^2/(1-m)^2\le5.05\,\epsilon_1^2\le.21$. The old price was 1. Pairs inside $M$ have now price at most $\epsilon_1^2/2$. So the score has decreased by at least $|M|\,(2(n-|M|)\cdot.79-|M|\epsilon_1^2/2)/n^2>0$. A constant factor on the left makes the frame 1 at the center again and does not change the score. This contradicts the minimality. So $M=\emptyset$, and the value of $a$ is $a(0)=1$.

(ii) By (i) and since $\Gamma$ is abelian, all $Y(r)$ have the component of the straight transport from the center $Lx$. If $Q$ is one of them, we are done. If $Q$ is a minimizer, the mean price is below $\epsilon_2\le1$. If $Q$ had another component, all prices would be 1. $\square$

**Proposition 8.** *For $b\ge C$, all $N$ and all $h$: $\ |P_0(h)-P_N(h)|\le C P^4b^{216}e^{-b}$.*

*Proof.* If $\gamma$ is flat at level $N$ and no noise lies outside $G_0$, then by Lemma 7 $\gamma$ is flat at all levels with the same holonomies. So it is enough to bound the probability of the two bad events. By (S3) $\beta_m\ge b+s\log d_m$ with $s=s_G-\frac1{16}>13$. Lemma 6 bounds the first by $CP^4d_N^4\beta_N^{216}e^{-\beta_N}$. The function $x^{216}e^{-x}$ decreases for $x\ge216$. So this is at most $CP^4b^{216}e^{-b}$ times $d_N^{4-s}(1+\frac sb\log d_N)^{216}$, which is at most 1 for $b\ge C$. For the second, one noise lies outside $G_0$ with probability at most $C(\beta\operatorname{pen})^{54}e^{-\beta\operatorname{pen}}$ with $\beta=\beta_{m+1}$, by (3) and the volume of a ball of radius $(\beta\operatorname{pen})^{-1/2}$. There are $4P^4d_m^4$ links. Since $\operatorname{pen}=3$ and $d_{m+1}\ge3d_m$, the sum over all levels is at most $CP^4b^{54}e^{-3b}$. $\square$

This is the step in which the number of copies matters. A plaquette outside $G_0$ costs only $e^{-\beta_N}$, and there are about $d_N^4$ of them. Asymptotic freedom with $K$ copies gives $e^{-\beta_N}\approx d_N^{-.37K}$. So one needs $K\ge11$.

## 6. The last lattice

Let $X$ be a torus with sides $L_i\ge2$, $\Lambda=\max L_i$, and let the stacks sit at the last coordinates. For an SU(2) field $U$ on $X$ let $S_z(U)=\sum_p(1-\varepsilon_pa_0(U_p))$, $z=a,b$.

*Tree gauge.* Let $U=1$ on the links $(x,\mu)$ with $x_\mu\le L_\mu-2$ and $x_\nu=0$ for $\nu>\mu$; they form a spanning tree. $\Omega_\mu$ is the link in direction $\mu$ with $x_\mu=L_\mu-1$ and the other coordinates 0. By a global rotation the vector part of the quaternion $\Omega_3$ is $y e_1$ with $y\ge0$, and that of $\Omega_4$ is $y_1e_1+y_2e_2$ with $y_2\ge0$. For signs $s_1,s_2$ let $\bar U$ be 1 on the links with $x_\mu\le L_\mu-2$, and $s_1,s_2,e_1,e_2$ on the links with $x_\mu=L_\mu-1$ in the directions $1,2,3,4$. These four fields are flat: $S_a(\bar U)=0$. Let $\Delta(U)$ be the smallest of the four numbers $\max_{\text{links}}|U-\bar U|$.

**Lemma 9 (almost flat is near flat).** (i) $S_a(U)\ge\Delta(U)^2/(32\Lambda^2)$, *and* $S_b(U)\ge1/(8\Lambda^2)$ *for all $U$.* (ii) *Let $\bar U,\bar U'$ be two of the four flat fields and $\tau$ a gauge transformation with $|\tau_x\bar U_{x,\mu}\tau_{x+\mu}^{-1}-\bar U'_{x,\mu}|\le\delta$ for all links, where $\Lambda\delta<2$. Then $\bar U=\bar U'$, and for one of the two signs $|\tau_x\mp1|\le5\Lambda\delta$ for all $x$.*

*Proof.* (i) Put $\delta^2=\sum_p|1-\varepsilon_pU_p|^2=2S_z$. If a closed path is contracted across $n$ distinct plaquettes, its holonomy differs from the product of their signs by at most $\sqrt n\,\delta$. In the tree gauge a link is the holonomy of the path through the tree, the link, and back. For $x_\mu\le L_\mu-2$ this path is contracted across at most $3\Lambda$ plaquettes, so $|U-1|\le1.23\,\Lambda\delta$. For $x_\mu=L_\mu-1$ the same steps and a parallel shift of the closed line to the origin need at most $3\Lambda+3\Lambda^2$ plaquettes, so $|U-\Omega_\mu|\le2.13\,\Lambda\delta$. The stacks are not met: the path is contracted one step of the tree at a time, a step in direction $\nu$ from $y_\nu+1$ to $y_\nu$ with $0\le y_\nu\le L_\nu-2$. So no plaquette of these surfaces starts at the last coordinate in direction $\nu$, and the plaquettes of a stack start there in both of their directions. Finally the commutator of $\Omega_\mu$ and $\Omega_\nu$ differs from the sign $z_{\mu\nu}$ of the plane by at most $\eta:=\Lambda\delta$.

Let $\eta\le\frac12$, and let $\omega_\mu$ be the vector part of $\Omega_\mu$. The commutator $u$ of two unit quaternions with vector parts $\omega,\omega'$ has $a_0(u)=1-2|\omega\times\omega'|^2$. So $|u-1|^2=4|\omega\times\omega'|^2$ and $|u+1|^2=4(1-|\omega\times\omega'|^2)$. For the plane $(3,4)$ the sign is $-1$, so $4(1-|\omega_3\times\omega_4|^2)\le\eta^2$. So $|\omega_3|$, $|\omega_4|$ and the sine of their angle are at least $.96$, and $|\Omega_3-e_1|,|\Omega_4-e_2|\le.51\,\eta$. For $\mu\in\{1,2\}$, $\nu\in\{3,4\}$ the sign is $+1$, so $|\omega_\mu\times\omega_\nu|\le\eta/2$. This gives $|\omega_\mu\times e_1|\le.52\,\eta$. Since $\omega_4=y_1e_1+y_2e_2$ with $|y_1|\le\frac\eta2$ and $y_2\ge.96$, it also gives $|\omega_\mu\times e_2|\le\frac1{y_2}\big(\frac\eta2+\frac\eta2\cdot.52\,\eta\big)\le.67\,\eta$. The squares of these two numbers add up to at least $|\omega_\mu|^2$. So $|\omega_\mu|\le.85\,\eta$, and $|\Omega_\mu-s_\mu|\le.88\,\eta$ for a sign $s_\mu$. In class b also the plane $(1,2)$ has the sign $-1$, so $|\omega_1\times\omega_2|\ge.96$. This contradicts $|\omega_1||\omega_2|\le.19$. Hence $\eta>\frac12$ always in class b, that is $S_b>1/(8\Lambda^2)$. In class a, $\Delta\le(2.13+.88)\eta$ for $\eta\le\frac12$, so $S_a=\eta^2/(2\Lambda^2)\ge\Delta^2/(19\Lambda^2)$. For $\eta>\frac12$, $S_a>1/(8\Lambda^2)\ge\Delta^2/(32\Lambda^2)$, because $\Delta\le2$.

(ii) On the links with $x_\mu\le L_\mu-2$ both fields are 1, so $|\tau_x-\tau_{x+\mu}|\le\delta$, and $|\tau_x-\tau_0|\le4\Lambda\delta$ for all $x$. The link in direction $\mu$ that starts at $x_\mu=L_\mu-1$ on the axis ends at the origin. There $t=\tau_0$ satisfies $|t\,\bar\Omega_\mu t^{-1}-\bar\Omega'_\mu|\le\Lambda\delta$ with $\bar\Omega=(s_1,s_2,e_1,e_2)$. For $\mu=1,2$ this is $|s_\mu-s'_\mu|<2$, so the signs agree. For $\mu=3,4$ it is $2|e_j\times\omega|\le\Lambda\delta$, $j=1,2$, for the vector part $\omega$ of $t$. The squares of the two cross products add up to at least $|\omega|^2$, so $|\omega|\le\Lambda\delta/\sqrt2$, and $|t\mp1|\le\sqrt2|\omega|\le\Lambda\delta$ for one sign. $\square$

*Coordinates.* For $u\in SU(2)$ with $a_0(u)>0$ let $[u]\in\mathbb R^3$ be the vector part divided by $a_0(u)$. In the coordinates $y=[u]$ Haar measure is $c_0(1+|y|^2)^{-2}dy$ with a constant $c_0$, and $[uv]=[u]+[v]$ up to $C|[u]||[v]|$ for small $[u],[v]$. For a field $U$ near a flat field $\bar U$ let $w=[U\bar U^{-1}]$. These are $12|X|$ real numbers; $\|w\|$ is the largest absolute value, $|w|$ the Euclidean norm. Conjugation with a link of $\bar U$ changes the signs of some of the three components, in the same way for all four flat fields. So the covariant difference $D_\mu\xi(x)=\bar U_{x,\mu}\,\xi(x+\mu)\,\bar U_{x,\mu}^{-1}-\xi(x)$ of a function $\xi:X\to\mathbb R^3$ acts on each component alone, and because of $e_1,e_2$ each component is antiperiodic in direction 3 or in direction 4. Hence $D^*D\ge4/\Lambda^2$. A gauge transformation $\tau$ with coordinates $\xi$ changes $w$ into $w-D\xi$, up to $C(\|w\|+\|\xi\|)^2$.

*An average over the gauge group.* No gauge has to be fixed. Let $\beta,r>0$, let $h(w)=\exp(-\beta|D^*w|^2)$ if $\|w\|\le r$, and $h=0$ for all other fields. Put
$$A(U)=\sum_{\bar U}\int d\tau\;h\big([U^\tau\bar U^{-1}]\big),$$
with the sum over the four flat fields and normalized Haar measure on the gauge transformations. $A$ is gauge invariant. So for every bounded gauge invariant $\Psi$
$$\int\Psi A\,dU=\sum_{\bar U}\int\Psi(U)\,h\big([U\bar U^{-1}]\big)\,dU\tag{7}$$
(substitute $U\to U^{\tau^{-1}}$ for each $\tau$). On the right only fields near a flat one occur, and for such fields $A$ is a Gaussian integral. Let $\Psi\ge0$. A lower bound for $A$ on the support of $\Psi$ gives an upper bound for $\int\Psi$, and an upper bound for $A$ gives a lower bound.

**Proposition 10.** *Let $Z_0(h)$ be the integral of $e^{-I-E}g$ over the configurations on $\Lambda_0$ with flat $\gamma$ and holonomies $h$, and $Z_{\rm tot}$ the full integral. For $b\to\infty$, uniformly in $N$: (a) $Z_0(h_B)/Z_0(h_D)=(1+o(1))\,\mathcal G_B^2/\mathcal G_D$; (b) $Z_0(h_b)/Z_0(h_B)\to0$; (c) $Z_0(h)/Z_{\rm tot}\ge\exp(-CP^4\log b)$ for $h=h_B,h_D$.*

*Here, for the torus $X=B$ or $D$ with $P$ in place of $\ell$, and with $\beta=\frac b{72}$,*
$$\mathcal G_X=2\,c_0^{3|X|}\,\frac{T_X}{O_X},\qquad T_X=\int_{\mathbb R^{12|X|}}e^{-\beta(H(w)+|D^*w|^2)}dw,\qquad O_X=\int_{\mathbb R^{3|X|}}e^{-\beta|D^*D\xi|^2}d\xi .$$
*$H$ is the quadratic part of $2S_a$ at a flat field, with a matrix $M(p)$ in the plane indices inserted at momentum $p$: $M=\lambda+$ the mean over the lattice symmetries of $R(p)^*R(p)$, where $R(p)$ is the Fourier transform of the coefficients $c_k$ of $J$.*

*Proof.* (i) *Bounds everywhere.* Let $\Sigma$ be the sum of $\operatorname{chord}(U_p)^2$ over the plaquettes that are not large. $|F(u)|\le\operatorname{chord}(u)$. So by the budgets the cubic and quartic terms are at most $Cbt_0\Sigma$ and the loop terms at most $C\mu^\theta\Sigma$. For large $b$ both are small against $b\lambda\Sigma/2$. Hence $I\ge0$, and $I\ge\lambda'\mu^2$ if there is a large plaquette. With $|E|\le1$ and $Vw\le1$ the configurations with a large plaquette contribute at most $8e^{-\lambda'\mu^2}$ to any of the integrals, and $Z_{\rm tot}\le8$.

(ii) *No large plaquette.* Then all chords are below $\sqrt2$, so $\gamma$ is flat by (3). As in Proposition 4 the integral over a sector is a constant $c'$, the same for all $h$, times an integral over an SU(2) field on the cover. The transports in $J$ and in the other terms lie in $G$. The factors outside $G_0$ only permute the copies, because the $q$ commute with all $u$. So on the cover every term is the same expression in the SU(2) field, also for paths that wind around the cube. By (3) $\sum_p\operatorname{chord}^2=S_z/18$, with $S_z$ the action on the whole cover. So $S_z\le108\,Vt_0^2$.

(iii) *Class b.* Lemma 9 with $\Lambda=6P$ gives $S_b\ge1/(288P^2)$. For large $b$ this contradicts (ii). So $Z_0(h_b)\le8e^{-\lambda'\mu^2}$.

(iv) *Class a.* Let $X$ be $D$, or one of the two tori $B$ of the cover; for two tori all sums and integrals below are products. Let $\Psi$ be the density, restricted to the fields without a large plaquette. By Lemma 9 (i) such a field is, up to a gauge transformation, within $r_0:=360\,P^3t_0$ of a flat field. Conversely there is no large plaquette if $\|w\|\le t_0/20$. For $\|w\|\le r$ with small $r$ the quadratic terms of $I$ are $\beta H(w)$ up to $CbVr^3$: a path of length $n$ contributes at most $C(1+n)$ times its share of the linear part, which the weights $e^{\sigma n}$ control. The cubic, quartic and loop terms are at most $CV(bt_0^3+\mu^\theta t_0^2)$ by (i).

*Upper bound.* Use (7) with $r=r_1:=C_1P^3r_0$. Let $U$ be a field without a large plaquette, in a gauge with $\|w\|\le1.1\,r_0$. The solution $\xi_0$ of $D^*D\xi_0=D^*w$ has $|D\xi_0|\le|w|$ (take the product with $\xi_0$). With $D^*D\ge4/\Lambda^2$ this gives $|\xi_0|\le\frac\Lambda2|w|$, so $\|\xi_0\|\le r_1/32$ if $C_1$ is large. All $\tau$ with $\|[\tau]-\xi_0\|\le r_1/16$ satisfy $\|[U^\tau\bar U^{-1}]\|\le r_1$, and for them $|D^*[U^\tau\bar U^{-1}]|^2=|D^*D([\tau]-\xi_0)|^2$ up to $CVr_1^3$. The same holds for $-\tau$. Therefore $A(U)\ge2c_0^{|X|}O_X$, up to a factor that tends to 1: the part of the Gaussian integral that is lost is small, because $|D^*D\xi|\ge\frac4{\Lambda^2}|\xi|$. So $\int\Psi$ is at most the right side of (7) divided by this number. There each of the four integrals is at most $c_0^{4|X|}T_X$ times the maximum of $e^{-E}$ and a factor that tends to 1.

*Lower bound.* Use (7) with $r=t_0/20$. $A(U)=0$ unless a gauge transformation brings $U$ to a field with $\|w\|\le r$ for one $\bar U$. Let $U$ be such a field. Only the $\tau$ with $\|[U^\tau\bar U'^{-1}]\|\le r$ for some $\bar U'$ contribute to $A(U)$. By Lemma 9 (ii) then $\bar U'=\bar U$ and $\|[\pm\tau]\|\le CPr$ for one sign. So $A\le2c_0^{|X|}O_X$ everywhere, up to a factor that tends to 1. Each of the four integrals in (7) is at least $c_0^{4|X|}T_X$ times such a factor, because $H(w)+|D^*w|^2\ge\frac{4\lambda}{\Lambda^2}|w|^2$ and the part with $\|w\|>t_0/20$ is small.

Together the integral over the sector without large plaquettes is $c'\mathcal G$, where $\mathcal G$ is $\mathcal G_D$ or $\mathcal G_B^2$, with a relative error of at most
$$C\big(Vb^{-11/10}+V\mu^\theta t_0^2+bVr_1^3+V\exp(-\mu^2/(CP^2))\big). \tag{5}$$
By (2) $P$ is at most a power of $\log b$, and $\mu$ grows faster than every power of $\log b$ and slower than every power of $b$. So (5) tends to 0; its main term is $CP^{22}\mu^3b^{-1/2}$.

(v) *Conclusion.* $H(w)+|D^*w|^2\le C|w|^2$ gives $c'\mathcal G\ge\exp(-CP^4\log b)$. This is much larger than $e^{-\lambda'\mu^2}$. So the large plaquettes are negligible in (a), and (b) and (c) follow. All constants were fixed before $b$ and do not depend on $N$. $\square$

*How large must $b$ be?* The exponent $CP^4\log b$ in (v) is $162\,P^4\log b$ from the powers of $b$ alone ($324V$ Gaussian variables). With the smallest $P$ allowed by (2) it is below $\mu^2$ only if $\log b$ is above about 570. With $\lambda'=\frac1{16}$, which is an upper bound for this constant in the source, it is below $\lambda'\mu^2$ only if $\log b$ is above about 676, that is $b>10^{293}$. The histories that the source constructs have $\lambda'\le\frac1{32}$, and then $\log b$ must be above about 704. Better estimates of the errors do not change this. The main term of (5) comes from crude estimates and is below 1 only if $\log b$ is above about 1100, even for $C=1$.

## 7. The Gaussian cost

$M(p)$ is a $6\times6$ matrix, $2\pi$-periodic, analytic and bounded by $C$ for $|\operatorname{Im}p|\le\sigma$, Hermitian and $\ge\lambda$ for real $p$, with $M(0)=1$. All constants are fixed before $b$. Put $k_M(\ell)=2\log\mathcal G_B-\log\mathcal G_D-\log2$ for boxes with short side $\ell$.

**Lemma 11.** *$k_M(\ell)\to\kappa_\infty=.0033\ldots$ for $\ell\to\infty$, uniformly in all $M$ with these bounds, where*
$$\kappa_\infty=\sum_x2\log\frac{1+e^{-3|x|}}{1-e^{-3|x|}},\qquad x=\pi\big(\tfrac{m_2}3,m_3,m_4\big),\ m\in\mathbb Z^3,\ (m_3,m_4)\ \text{not both even}.$$

*Proof.* (i) *Formula.* At a flat field of class a the three components (colors) decouple. Each is periodic in the directions 1 and 2. In the directions $(3,4)$ they have the signs $(+,-)$, $(-,+)$, $(-,-)$. So the momenta are $p=(\frac{2\pi k_1}{6\ell},\frac{2\pi k_2}{6\ell},\frac{\pi m_3}\ell,\frac{\pi m_4}\ell)$ on $D$, with $m_3,m_4$ not both even, and on $B$ the same with $k_1$ even. So $p\ne0$ always. Let $v_\mu=e^{ip_\mu}-1$, $w(p)=|v|^2=\sum_\mu4\sin^2\frac{p_\mu}2$, and let $d(p)$ be the lattice curl. On plane waves $H+|D^*\cdot|^2$ is the $4\times4$ matrix $K(p)=d(p)^*M(p)d(p)+vv^*$, and $|D^*D\cdot|^2$ is $w(p)^2$. So with $F(p)=\det K(p)/w(p)^2$ we have $T_X/O_X=(\pi/\beta)^{9|X|/2}\prod_pF(p)^{-1/2}$. The constants per site and the factors 2 cancel in $k_M$, and
$$k_M(\ell)=-\tfrac12\sum_{p\in D}(-1)^{k_1}\log F(p). \tag{6}$$
Since $d^*d+vv^*=w$, we have $K(p)=w+d^*(M-1)d\ge\lambda w$, and $F=w^2\det(K/w)$.

(ii) *The case $M=1$.* Then $F=w^2$. Fix $q=(p_2,p_3,p_4)$, put $n=3\ell$ and $2\cosh\omega(q)=2+\sum_{\mu\ge2}4\sin^2\frac{p_\mu}2$, so that $w=2\cosh\omega-2\cos p_1$. The product of $w$ over the $n$ momenta with even $k_1$ is $2\cosh n\omega-2$, over those with odd $k_1$ it is $2\cosh n\omega+2$. So the sum over $k_1$ contributes $2\log\frac{1+e^{-n\omega}}{1-e^{-n\omega}}$ to (6). Write $q=x/\ell$ with $x$ as in the lemma. Then $n\omega\to3|x|$, and $n\omega\ge c|x|$ with a constant $c>0$. By dominated convergence the sum over $q$ tends to $\kappa_\infty$. Its value is $.0033628$.

(iii) *The correction.* For general $M$ there is the additional term $-\frac12\sum_p(-1)^{k_1}g(p)$ with $g=\log\det(K/w)$. *There are $c>0$ and $C$ such that for every real $p\not\equiv0$ the function $z\mapsto g(p_1+z,q)$ is analytic for $|z|\le c\sqrt{w(p)}$ and at most $C\sqrt{w(p)}$ there.* Indeed $|d(p_1+z,q)|^2\le Cw(p)$ and $|w(p_1+z,q)|\ge\frac12w(p)$ on this disc. For small $w(p)$, $|M-1|\le C\sqrt w$ because $M(0)=1$, so $K/w$ is close to 1. For the other $p$, $\det(K/w)\ge\lambda^4$ on the real axis, and on a small disc the values stay in the half plane $\operatorname{Re}\ge\lambda^4/2$.

Let $\Delta f(p)=f(p_1+h,q)-f(p)$ with $h=\frac{2\pi}{6\ell}$. On the periodic grid $\sum(-1)^{k_1}\Delta f=-2\sum(-1)^{k_1}f$. So
$$\sum_p(-1)^{k_1}g(p)=-2^{-9}\sum_p(-1)^{k_1}\Delta^9g(p),\qquad|\Delta^9g(p)|\le C\sqrt{w(p)}\,\Big(\frac h{\sqrt{w(p)}}\Big)^9 .$$
The bound is Cauchy's estimate if $20h\le c\sqrt{w(p)}$; for the other $p$ it is trivial. Since $\sqrt w\ge\frac2\pi|p|$ for $p\in[-\pi,\pi]^4$, the correction is at most $\frac C\ell\sum_p|\ell p|^{-8}$. The $\ell p$ are points of the lattice $\frac\pi3\mathbb Z^4$ with $|\ell p|\ge\pi$, and in four dimensions this sum is finite. So the correction is at most $C/\ell$. $\square$

Without the twist the momentum $x=(\frac{2\pi}6\cdot1,0,0)$ would be allowed, and its cost alone would be about $.17$, far above $\frac1{19}$.

## 8. Proof of Theorem 1

Let $b$ be large and $N$ arbitrary. By (S1) $\rho_N$ is the Wilson measure of $G$ at $\beta_N$ on the cube of side $\ell=Pd_N$, so (4) holds. $P_0(h)=Z_0(h)/Z_{\rm tot}$. By Proposition 10 (c) the error $CP^4b^{216}e^{-b}$ of Proposition 8 is negligible against $P_0(h)$ for $h=h_B,h_D$. So by Proposition 10 (a), (b) and Lemma 11, uniformly in $N$,
$$2e^k=\frac{P_N(h_B)}{P_N(h_D)}=(1+o(1))\frac{\mathcal G_B^2}{\mathcal G_D}=(1+o(1))\,2e^{\kappa_\infty},\qquad r^2=\frac{P_N(h_b)}{P_N(h_B)}\to0 .$$
$P\to\infty$ with $b$ by (2), so Lemma 11 applies to the short side $P$. Lemma 5 gives $\kappa^{(e)}\le-\log(2e^{-\kappa_\infty}-1)+o(1)=.0067\ldots+o(1)$ for both $e$. So $\kappa^{(e)}\le.007$ for all large $b$ and all $N$, and Proposition 3 gives the gap. The law for $\beta_W=\beta_N/36$ is (S3). $\square$

## 9. What Lean has checked

"Formal" means here: a theorem that the Lean kernel has accepted and that uses only the axioms `propext`, `Classical.choice` and `Quot.sound`. Lean checks proofs. Whether a formal statement says what the text says was compared by language models only. A name in brackets is the folder in `ledger/evidence/` that has the file; files without a folder are in `ledger/evidence/YM-R110x/lean/`.

**The theorem.** `small_torus` (`Theorem.lean`) is Theorem 1 with no hypothesis, `small_torus_onepage` the same in the terms of `OnePage.lean`. It is put together from two theorems: `theorem1_of_histories` (`Final.lean`), the existence of the histories for the group of Section 4 implies Theorem 1; and `sheet_history` (`HypothesisS.lean`), the histories exist. The statement `Theorem1` (`Main.lean` [YM-R110xh]) is about SU(2) on periodic boxes; neither the group $G$ nor the construction behind (S) occurs in it. `OnePage.lean` [YM-R110xh] repeats it with every definition that it uses, on one page: this page is what a reader has to compare with Section 1.

**Two consequences are in Lean as well.** They hold on the same lattices, and their proofs are not in this text.

- `small_torus_decay` (statement: `ClusterPage.lean` [YM-R110xk]). Take any circle $L_2\ge6\ell$, let $L_1\to\infty$, and add the classes a and b. Let $F$ and $G$ be bounded functions of the links in the time slices $0,\dots,w$, without the links that leave the layer $x_2=-1$ in direction 2. Let $\tau_tG$ be $G$ moved by $t$ steps of the time. Then $|\langle F\,\tau_tG\rangle-\langle F\rangle\langle G\rangle|\le\|F\|\,\|G\|\,e^{-1.3(t-w)/\ell}$ for all $t\ge w$.
- `small_torus_plane` (statement: `InfinitePage.lean` [YM-R110xn]). For $L_1,L_2\to\infty$ the states on the boxes, again with both classes added, converge to a probability measure on the fields on $\mathbb Z^2\times\mathbb Z_\ell^2$. The limit is invariant under the translations of the plane. If $F$ and $G$ are functions of two rectangles that are $r$ steps apart in a long direction, their correlation is at most $\|F\|\,\|G\|\,e^{-1.3\,r/\ell}$.

The functions need not be gauge invariant. Both statements are the gap in another form, with the same limits: the small torus stays small, and nothing is said about $\mathbb R^4$.

**State on December 25, 2026, 08:15 UTC.** All rows are checked. The whole changed source (5,256 modules, and one unchanged module outside this chain, `YM.Trace2.BareEstimate`, which `SectorWeights.lean` imports) was compiled, then the 99 files of this repository in one run from nothing. `small_torus` (`Theorem.lean`) is Theorem 1 with no hypothesis; Lean prints the three axioms above and no others. The kernel then checked every declaration of these files, and of the 19 changed files of the source, a second time from the finished objects (`leanchecker`).

| Step | Theorem in Lean | Remarks |
|---|---|---|
| **Section 1**: the transfer matrix | `strip` (`Transfer.lean`; the general facts are in `TraceFormula.lean`, `Kernels.lean`, `Slices.lean`): for every $\beta_W\ge0$ and each sector $e$ in which some box with sides $\ge2$ has $A_e\ne0$, there are for every $L_2\ge2$ numbers $\lambda_j\ge0$ with $\sum\lambda_j^2<\infty$, the largest one positive, and $A_e(L_1,L_2)=\sum_j\lambda_j^{L_1}$ for all $L_1\ge2$ | Theorem 1 in Lean speaks about every family with this property. That the family consists of the eigenvalues of $P_eT$ is true by its construction and is not part of the statement. The weight there is $\exp(-\beta_W\sum_p(1-\varepsilon_pa_0))$, a constant factor different from Section 1 |
| **Hypothesis (S)** | `sheet_history` (`HypothesisS.lean`): for the group of Section 4 there are a kernel with $\operatorname{pen}=3$, $\epsilon_1\le\frac15$, $\epsilon_2\le1$, stages, exponents $\theta$, block factors, $C$ and $q$, and for every $\beta_0$ a selected history with these data and $b\ge\beta_0$, with the first period $P\le C(\log b)^q$ | It rests on the chain of the November source up to `YM.MergeProof.North.Bardo` (5,256 modules), compiled again with 19 changed files (`source.diff`, explained in `README.md`): the hypothesis "simple" becomes "no proper ideal that is invariant under the group", the first period is kept short, and one proof is shorter |
| the clauses of (S) | `clauses_of_selected` (`Clauses.lean`) derives them, in the order of Section 2, from the source's definition of a selected history | The proof of Theorem 1 in Lean uses the source's definitions. The wording of Section 2 matters only for this text; it was compared with `Clauses` sentence by sentence (YM-R110xc) |
| **Section 3**: Lemma 2, Proposition 3 | `cost_nonneg`, `Reads.exc_le`, `cost_double`, `all_circles`, `gap_of_cost` (`Criterion.lean`) | – |
| **Section 4**: the group, Proposition 4, Lemma 5 | `sheetGroup`, `price_Phi`, `comp_price` (`SheetGroup.lean`), `sheetGroup_simple`, `slope_ge` (`SheetSimple.lean`), `prop4_D`, `prop4_B`, `prop4_b` (`SheetBox.lean`), `lemma5`, `finest` (`Ratios.lean`) | In Lean the finite part of $G$ acts by its twisted regular representation instead of on $\mathbb C^2\otimes\mathbb C^2$; the dimension is 1152 instead of 288. The 15 relations of the generators agree (`groups.py`), and the normalized trace is the same |
| **Section 5**: Lemmas 6 and 7, Proposition 8 | `prediction_component` (`BlockSectors.lean`), `finest_bad`, `sectors_keep` (`SectorWeights.lean`) | The bound in Lean is $14P^4e^{-b/2}$, which is enough. The chessboard estimate is `bare_tail` of the source |
| **Section 6**: Lemma 9 | `near_flat`, `no_flat_b`, `stabilizer` (`NearFlat.lean` [YM-R110xb]) | With the largest plaquette in place of the sum and larger constants |
| the average, Haar measure in coordinates | `avg_unfold` (`Average.lean`), `avg_ge`, `avg_le` (`AvgBounds.lean`), `chart_integral` (`Chart.lean` [YM-R110xe]) | – |
| Proposition 10 | `coarse_all` (`Laplace.lean`): for $b\ge\beta_1$, all $N$, all periods in the range (2): $P_0(h_B)\le2e^{.00405}P_0(h_D)$, $P_0(h_b)\le10^{-8}P_0(h_D)$, $14P^4e^{-b/2}\le10^{-8}P_0(h_D)$ | $\beta_1$ depends only on the constants of (S). No value is computed |
| **Section 7**: Lemma 11 | `symbol_alternating_real` (`SymbolReal.lean` [YM-R110xa]) and `ratio_le` (`Grid.lean`): the sum (6) is at most $.004$ for $\ell\ge\ell_0(\lambda,\sigma,C)$ | The proof is that of Section 7. On paper only: the limit and its value $.0033628$ (double precision) |
| **Section 8** | `finest_gap` (`BoxGap.lean`), `finest_gap_all` (`GapAll.lean` [YM-R110xh]), `theorem1` (`Main.lean` [YM-R110xh]) | With $k\le.0041$ and $r\le.001$ Lemma 5 gives $\kappa^{(e)}\le.0084$, and $\frac{12}5\cdot.0084<e^{-3.9}$ |
| not in this text: decay of correlations | `theorem2_of_theorem1` (`WinMain.lean` [YM-R110xm]), `small_torus_decay` (`Theorem.lean`): on the same lattices the correlation of two bounded functions, each of any number of time slices, decays exponentially in their distance, at the rate of Theorem 1 | For the sum of the classes a and b, that is for the states with $C=1$, and for functions that do not contain the links that $C$ changes. The statement is on one page, `ClusterPage.lean` [YM-R110xk] |
| not in this text: the infinite long plane | `theorem3_of_history` (`InfiniteJoin.lean` [YM-R110xn]), `small_torus_plane` (`Theorem.lean`): on the same lattices the states on the boxes (x, y, l, l) have a limit for x, y → ∞, a probability measure that does not change under the translations of the long plane, and its correlations decay at the rate of Theorem 1 in both long directions | For the sum of the classes a and b. The two small directions stay a torus of side l. The statement is on one page, `InfinitePage.lean` [YM-R110xn] |
| the law for $\beta_W$ | `casimir_eq`, `slope_eq` (`SheetCasimir.lean` [YM-R110xg]): $s_G=132/\pi^2=36\cdot\frac{11}{3\pi^2}$ | The Casimir number of $G$ is computed from the source's definition |

*Readers of the proof, given (S).* Hosted models of three other families read it; none of them opened the November source. Grok read Sections 1 to 5 and, separately, Sections 6 to 8; Kimi K3.1 Pro read Sections 6 to 8 without seeing the answers of Grok. Both confirm every constant and every conclusion (YM-R110xp, Sections 4 and 5). They named three places where a step was stated without its argument; the arguments are now in the text (Lemma 9 (i), twice, and Proposition 10 (iv)). Before that, Gemini 4 Argon and Kimi K3.1 Pro had read an earlier version of Sections 6 to 8 (`ledger/evidence/YM-R110x/readers/`). Kimi found one gap there: the lower bound in Proposition 10 divided by $A$, which can vanish. It is repaired; the formal proof does not divide. A second session of the author's model family rederived the whole proof line by line, without finding an error, and compared `OnePage.lean` with Section 1 definition by definition (YM-R110xp).

*The changes of the source.* Two definitions change, the hypothesis on the gauge group (`Simple`) and the list of demands on the period (`Wait`). The table of the 18 files that change for this is Section 4 of the note YM-R110xi. In a 19th file one proof is shorter, because the original needs more than 7 GB of memory; no statement changes there. A reader of the source should know two consequences. Every theorem of the source with the hypothesis `Simple` now has a weaker hypothesis. Every statement about a `Wait` now speaks about waits with `minLength = 0`. The build proves each of these theorems again.

What rests on trust: the Lean kernel; the definitions on the page `OnePage.lean` (for the two consequences that are not in this text also those of `ClusterPage.lean` and `InfinitePage.lean`); and that the files are what they claim to be, which anyone can test by compiling them (`README.md`). The November source is used as a library whose proofs were compiled again. Its definitions do not occur in the statement of Theorem 1.

## 10. References and origin

- [OS] K. Osterwalder, E. Seiler, Ann. Phys. 110 (1978) 440. [FILS] J. Fröhlich, R. Israel, E. H. Lieb, B. Simon, Commun. Math. Phys. 62 (1978) 1. The places were looked up; the statements are quoted from memory.
- The November source: the public Lean development at the pin `c1bb5a5566b2bad9d593980d470439f815895317`; described in [01-WHAT-OPENAI-PROVED.md](../01-WHAT-OPENAI-PROVED.md). All statements about it are source-claims.
- Section 3: YM-R107 and YM-R56 (the recurrence was checked by Lean in an abstract form); the step from dyadic to all circles is Proposition 2 of YM-R110t. Lemma 9: YM-R110v. Sections 4 to 8: YM-R110x. Independent derivation of Proposition 10: YM-R110z. Checks of Section 5 and an independent proof of Lemma 5: YM-R110y.
- [M] T. Misumi, *Glueball bound state and mass gap at weak coupling in SU(2) lattice gauge theory on $\mathbb R^2\times T^2$ with 't Hooft flux*, [arXiv:2612.00849v1](https://arxiv.org/abs/2612.00849v1) (December 1, 2026). The statements were read, the proofs were not checked. The conjecture is in its Section III C.
- [B] T. Bałaban, Commun. Math. Phys. 109 (1987) 249; 116 (1988) 1; 122 (1989) 175; 122 (1989) 355. The renormalization group for lattice gauge theories on periodic tori. (Places from the reference list of [M]; not opened. We have not checked whether Bałaban's theorems contain (S).)
- That sectors of a theory with gauged permutations are theories on covering spaces is a known idea (symmetric orbifolds; from memory, unverified). We do not know of an earlier use for a comparison of boxes in lattice gauge theory. The literature was not searched systematically.
