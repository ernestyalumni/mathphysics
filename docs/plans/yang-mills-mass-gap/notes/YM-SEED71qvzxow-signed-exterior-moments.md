# YM-SEED71qvzxow. Uniform face estimates in the signed two-replica sector

## Result

Use the raw periodic SU(2) transfer T and price c of SEED71qvzxos (OS). Let \(t=\beta\ge1\), take spatial side \(2m\), even \(m\ge6\), and put
\[
 \rho=T^m/Z_m,\quad Z_m=\operatorname{Tr}T^m,\quad
 H=\operatorname{Tr}\rho^2,\quad \zeta=1-H,\quad
 L=T^{m/2}\otimes T^{m/2},\quad A_J=L^{1/2}S_J L^{1/2}.
\]
Use the swaps \(S_J\), the antisymmetric projection \(\Pi_-\) and the probability law
\[
        \nu(dX\,dY)=\frac{2|(\Pi_- L)(X,Y)|^2}{Z_m^2\zeta}\,dX\,dY
\]
of OT and OU. X and Y each contain two raw spatial link arrays. Set \(u_i=\lambda_i(T)/\|T\|\) in decreasing order with multiplicities.

For **every** specified set R of r distinct spatial plaquettes, we obtain
\[
 E_\nu\exp\!\left[\frac t2\sum_{f\in R}
            \{c_f(X_1)+c_f(Y_1)\}\right]
       \le 2^{3r}(2/\zeta)^{2/m}\le C\,2^{3r}.                  \tag{1}
\]
For any exchange J admitting r ordered fresh-transition witnesses in the sense of OU §1 this gives
\[
 \boxed{\displaystyle
    \frac{\|\Pi_- A_J\|_2}{\|L\|_2}
       \le \sqrt{\zeta/2}\,(C t^{-3/2})^r .}                    \tag{2}
\]
Here 2 denotes the Hilbert–Schmidt norm. There is no exceptional additive term, no averaging over placements and no upper cutoff on r. All the absolute two-pattern limits of OV therefore hold with error \(o(\sqrt\zeta)\) on the full matched sequence, even if \(\zeta\to0\) arbitrarily fast within the Wilson bounds. These estimates do not determine the size of \(\zeta\).

**Conjectured** paper proof under the program convention. **Source-claims** for OS (1) and the Wilson transfer. Section 2 includes a short derivation of the spectral input using the elementary Gaussian feature of SEED71qvzq §1. Sections 3–4 use the signed identity of OU and the finite counting arguments of OT and OV.

**Evidence.**

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git ls-tree -r --name-only b96c7720d "$N" | grep -E 'SEED71qvz(q-|xo[s-v]-)'
~~~

## 1. A trace root pays the small odd probability

Write \(\mathcal H\) for the raw one-slice space. On \(\bigwedge^2\mathcal H\) use the positive operator
\(P=(T\otimes T)|_{\wedge^2}\). Its m-th trace is \(Z_m^2\zeta/2\).
Let D be multiplication on one slice by
\(\exp[(t/2)\sum_{f\in R}c_f]\).
Use the symmetric average \(M=(D\otimes I+I\otimes D)/2\) on the raw pair and its restriction to the antisymmetric space. The kernel of \(\Pi_-L\) changes sign under exchange of the two replicas at either endpoint alone. Thus the squared density is invariant under those exchanges separately. The left side of (1) equals
\[
 \frac{\operatorname{Tr}_{\wedge^2}(M P^{m/2} M P^{m/2})}
      {\operatorname{Tr}_{\wedge^2}P^m}.
\]
Put \(B=P^{1/2}MP^{1/2}\). By cyclicity the numerator is the trace of a product of m factors, two B's and \(m-2\) P's. Trace Hölder with all exponents m bounds the ratio by
\[
       \left(\frac{\operatorname{Tr}_{\wedge^2} B^m}
                       {\operatorname{Tr}_{\wedge^2}P^m}\right)^{2/m}.
\]
The operator B is the restriction of the positive raw-pair sandwich by \((T\otimes T)^{1/2}\), which commutes with the full exchange, as does M. Extend the trace upstairs to both sectors for an upper bound. Expand M at every time, choosing one replica at each of m positions. Each resulting trace divided by \(Z_m^2\) is the product of two ordinary Wilson ring expectations. The total number of distinct marked spacetime faces across those rings is exactly mr. Thus OS (1) bounds every term by \(2^{3mr/2}\). The expansion weights sum to one. This proves the first inequality of (1). No positivity of the antisymmetric kernel was used.

For the last inequality, \(\zeta\ge1-\|\rho\|\ge u_2^m/(1+u_2^m)\). A uniform \(u_2\ge c_0>0\) suffices, since then \((2/\zeta)^{2/m}\le 4^{2/m} c_0^{-2}\). At the matched scales SEED71qvzq (1) even gives \(u_2\ge e^{-C/\sqrt t}\), in which case this prefactor tends to one. Only the constant bound is needed below.

## 2. A one-plaquette proof of the constant bound

Let \(a(x)\) be the magnetic half weight and work first with
\(D_0(x,y)=a(x)e^{-t|x-y|^2/2}a(y)\) in real quaternion coordinates. The physical T includes the site gauge projection. Normalize the electric scalar as in SEED71qvzq §1. The simple positive unit Perron vector \(\phi\) of \(D_0\) is site invariant by symmetry, and \(\lambda=\|D_0\|=\|T\|\). Write \(\pi=\phi^2 dx\). All fixed-slice bounded observable expectations under the ordinary periodic laws converge to \(\pi\) as the time period tends to infinity at fixed spatial size and t, by the trace expansion and the simple top eigenvalue.

Take a spatial plaquette product F and \(g(x)=t|1-F(x)|^2/2=t c_F(x)\). The upper second moment under \(\pi\) is absolute by OS (1). Also \(\operatorname{Var}_\pi g\ge c>0\). To see this, in an ordinary ring condition off one of the face links. Its density is proportional to \(\exp(b\cdot x_e)\), \(|b|\le6t\), with respect to probability Haar. Hence its maximum is at most \(C t^{3/2}\), by integrating on a cap of radius \(t^{-1/2}\) about a maximizer. At fixed other links F preserves Haar as a function of this link. Under Haar, \(1-\operatorname{Re} F\) has density bounded by \(C\sqrt y\) at y in \([0,2]\), from the first coordinate of the uniform three-sphere. Thus the conditional density of g on any fixed bounded interval is bounded by an absolute constant depending only on that interval. The ring means of g are bounded uniformly by OS (1). A sufficiently short interval centered at the ring mean has probability at most one half. This proves the variance lower bound on every ring and in the limit.

Put \(f=g-E_\pi g\), let G be independent standard Gaussian noise in the ambient real link coordinates and \(W=X+t^{-1/2}G\), \(X\sim\pi\). Define F on W using quaternion conjugation for reversed links. The four distinct links enter multilinearly. Independence and multiplicativity of the quaternion norm give
\[
 E[F(W)\mid X]=F(X),\qquad E[|F(W)|^2\mid X]=(1+4/t)^4 .
\]
Hence \(q(W)=t|1-F(W)|^2/2\) has conditional expectation g plus a constant. Its second moment is bounded absolutely because the conditional fourth moment of \(F(W)-F(X)\) is \(O(t^{-2})\) by expanding the four factors.

For completeness the Gaussian comparison gives
\[
 \frac{\langle\phi f,T\phi f\rangle}{\lambda}
       \ge \frac{(E f(X) q(W))^2}{E q(W)^2}.
\]
Indeed set \(J(z,x)=c_t e^{-t|z-x|^2}\) with unit second norm in z and \(b=a\phi\). Apply Cauchy to
\(\int J(z,x)b(x)f(x)\,dx\) and
\(\int J(z,y)b(y)q(2z-y)\,dy\) in \(L^2(dz)\).
The normalized overlap of the J's places z at \((x+y+t^{-1/2}G)/2\). The first squared norm is the displayed quadratic form before division since f is gauge invariant. The cross integral is \(\lambda E f(X)q(W)\). The other squared norm is at most \(\lambda E q(W)^2\) by Cauchy on the stationary pair with density \(\phi(x)D_0(x,y)\phi(y)/\lambda\), using the same G in both factors. The numerator on the right is \((\operatorname{Var}_\pi g)^2\). Divide by \(\|\phi f\|^2=\operatorname{Var}_\pi g\) and use orthogonality to \(\phi\). This proves \(u_2\ge c_0\).

## 3. Removing the floor in the signed exchange estimate

Set \(\Omega=\Pi_-L/Z_m\). With \(\tau\) exchanging J between the two replicas at both X and Y, the cyclic identity of OU §2 gives
\[
 \|\Pi_- A_J\|_2^2/Z_m^2=\int \Omega\,(\Omega\circ\tau)
 \le (\zeta/2)\, E_\nu [Y_R/(Y_R\circ\tau)],\qquad
 Y_R=D(X_1)D(Y_1).
\]
Indeed use the weighted arithmetic-geometric inequality and change variables by the Haar-preserving involution. Independent site rotations of each replica at each endpoint preserve \(\nu\) and \(Y_R\). In the switched faces nontransition rotations cancel. Integrate in reverse witness order, using the first-replica gauge at a fresh transition once in its face at each cut. Thus the expectation equals
\[
        J_0(t/2)^{2r}\,E_\nu Y_R,\qquad
        J_0(a)=\int e^{-a c(U)}dU\le C(1+a)^{-3/2}.
\]
Using (1) proves (2) for \(r\ge1\) by increasing the absolute base. For \(r=0\) use the same cyclic identity with unit weight.

In particular any collection admitting witness counts \(r_J\) has the following implication, with C chosen to cover both (2) and OT (4):
\[
       \sum_{J\ {\rm intermediate}} (Ct^{-3/2})^{r_J}=o(1)
       \quad\Longrightarrow\quad
       \int_{-\infty}^{0}\|\Pi_-\psi'_x\|_2\,dx
                        =\sqrt{\zeta/2}\,(1+o(1)).                 \tag{3}
\]
Here include both uniform patterns, keep the original coefficients and impose complement closure as in OV. Indeed the sums U and W of OV §1 are respectively \(o(1)\) and \(o(\sqrt\zeta)\) by the two bounds. Hence OV (3) also yields the relative profile in integrated absolute error. All the geometric counts of OV, including its simultaneous prices in §8, apply when their tests use this enlarged C. In particular no extra exponent depending on the possible decay of \(\zeta\) is needed in the side condition OV (1).

The relative signed variation follows by the same subtraction. The difference of the two normalized odd vectors is uniformly \(o(\sqrt\zeta)\), since it starts at zero and its derivative has this integrated norm bound. Each vector has supremum norm and derivative integral \(O(\sqrt\zeta)\). Differentiate the squared norms and use the product rule to get \(o(\zeta)\) integrated absolute difference of the signed derivatives. For the two uniform patterns the squared odd norm is decreasing. Its total variation is \(\zeta/2\), so the contribution from increases for the full tested collection is \(o(\zeta)\). The signed total in OT (9) is fixed in all these cases.

## 4. Higher exterior sectors

A useful distinction is that the same argument bounds local moments even under suppression of many coincident eigenlabels. For \(k\ge2\) with \(u_k>0\) let
\(p_i=u_i^m/\sum_j u_j^m\) and write \(e_k(p)\) for the sum of products over strictly increasing k-tuples. Use the probability law on two cuts of k copies with density proportional to the squared kernel of
\(\Pi_{\wedge^k}(T^{m/2})^{\otimes k}\), where the projection antisymmetrizes the copies. Its normalizer is \(Z_m^k e_k(p)\). Then
\[
 E_{\nu_k} D(X_1) D(Y_1)\le 2^{3r} e_k(p)^{-2/m}
       \le 2^{3r} k^{2k/m} u_k^{-2k}.                            \tag{4}
\]
The first bound follows as in §1, using the **average** of the k single-replica insertions at each time. The squared kernel is invariant under separate permutations at either cut and the lift to all k copies marks only mr faces in total. For the second, if \(p_1\ge1/k\), the first k probabilities are at least \(u_k^m/k\). Otherwise k independent draws are distinct with probability at least \(\prod_{j=0}^{k-1}(1-j/k)=k!/k^k\). That probability is \(k!e_k(p)\), giving the claimed bound in both cases.

Conditionally on SEED71qvzq (1), the multiplicative cost beyond \(2^{3r}\) in (4) is bounded at \(k=O(\sqrt t)\) and tends to one at \(k=o(\sqrt t)\) on the matched scale. Indeed that count supplies at least \(cV/t^{3/2}\) excited levels with \(u_i\ge e^{-C/\sqrt t}\). For more than two marked times a trace Hölder argument still gives a modulus bound for a signed trace. The two-cut squared density used here is essential to the probability interpretation.

Neither a bound on these local moments nor relative reduction to the two uniform patterns supplies a small absolute \(1-H\). In particular the retained normalized signed integral of OT (9) at physical coupling has yet to be bounded by the proposed threshold.

## 5. Testing the need for the absolute normalization

There is a precise limitation to this approach even with all the signed data in (2) divided by \(\sqrt{\zeta/2}\). Here is an example on the **same raw spatial SU(2) link space** with the same site symmetry. Its time transfer is nonlocal in space. It tests an implication from spatial estimates and transfer positivity alone.

Let \(\pi_*\) be the stationary slice law of an auxiliary ordinary Wilson transfer at \(8t\) on this box. Put \(\phi_*=\sqrt{d\pi_*/dx}\). On the same raw arrays choose an invariant binary function h, equal to \(+1,-1\) on two sets of \(\pi_*\)-mass one half. For example split at a median of the sum of all spatial face prices. This sum is nonconstant and real analytic on the connected product of spheres, so its level sets are Haar null. It respects site rotations, translations and lattice rotations. For \(0<b<1\) take
\[
      T_b(x,y)=\phi_*(x)\phi_*(y)(1+b h(x)h(y)).
\]
This is a strictly positive kernel, a positive semidefinite operator and invariant under separate site gauges at the two ends. Its only nonzero eigenvalues are 1 and b, on the same orthonormal pair \(\phi_*,h\phi_*\) for all b. The one-slice marginals of all periodic rings are exactly \(\pi_*\), by \(h^2=1\).

Even the simultaneous spatial part of OS (1) holds at the nominal coupling t. Suppose l distinct slices have marks, with r nonrepeated spacetime faces in total, each spatial. Integrate out the other slices by taking powers of \(T_b\). The marked joint law relative to \(l\) independent \(\pi_*\) marginals is a product of l factors \(1+b^{a}h(x)h(y)\) with positive integer spacings a, divided by the ring trace, so is bounded by \(2^l\). On each independent marginal use OS (1) at \(8t\) and the concavity of the eighth root. The desired exponential moment is at most \(2^{l+3r/16}\le 2^{3r/2}\). No claim about temporal plaquettes of this auxiliary transfer is made.

Write \(\xi=(\phi_*\otimes h\phi_*-h\phi_*\otimes\phi_*)/\sqrt2\).
The two-copy odd subspace of positive spectral support is one dimensional. Consequently for every J, setting \(L_b=T_b^{m/2}\otimes T_b^{m/2}\),
\[
  \frac{\Pi_- L_b}{\|\Pi_- L_b\|_2}=|\xi\rangle\langle\xi|,\qquad
  \frac{\Pi_- L_b^{1/2}S_J L_b^{1/2}}{\|\Pi_- L_b\|_2}
      =\langle\xi,S_J\xi\rangle\,|\xi\rangle\langle\xi|.
\]
Here \(S_J\) commutes with the full exchange. Both the entire law \(\nu\) and **every normalized odd exchange operator** are identical for every choice of b. This includes their directions and signs. The absolute excited count at time m is \(b^m\). With \(b=e^{-5/m}\) it is below .030. With \(b=e^{-1/m^2}\) it tends to one, while the scaled first energy \(m(-\log b)\) tends to zero. Correspondingly \(K_m\) in the latter family tends to \(\log 2\). Both families have \(u_2\) bounded below.

One can also use smooth positive kernels if exact equality of the ordinary one-slice marginals is relaxed. Approximate h by smooth invariant functions bounded by one, then center and normalize in \(L^2(\pi_*)\). At each m choose a common approximation with squared supremum less than \(e^{1/m^2}\), possible by convergence of the first two moments before normalization. The resulting kernels stay strictly positive and the marked law bound \(2^l\) still holds. The one-dimensional identities are unchanged for the common new pair.

Thus even exact recovery of the normalized odd sector and spatial exponential bounds would leave the comparison with the even sector unpaid in this class. The examples lack Wilson electric locality and the large short-time spectral count. They do not contradict any proposed four-dimensional Wilson threshold.

## 6. A Wilson lower bound on a specified space of states

The PI suggested applying §2 on a linear space of disjoint plaquettes. A direction-normalized noise predictor also treats all squarefree degrees simultaneously. In this section \(f_i=\operatorname{Re}F_i\) for spatial plaquette products \(F_i\). Choose \(M\ge cV\) vertex-disjoint plaquettes, each with a designated link, separated so no action face contains two designated links. A greedy packing suffices since each plaquette excludes only a bounded number of others. Let \(E_d\) be the span in raw Haar space of
\[
      \phi\prod_{i\in I}f_i,\qquad I\subseteq\{1,\ldots,M\},\quad
                    |I|\le d.
\]
Write \(P_d\) for its orthogonal projection. For an absolute \(C\ge1\), the true Wilson operator satisfies
\[
             T/\lambda \succeq C^{-d} P_d,\qquad
             \dim E_d=\sum_{j=0}^d {M\choose j},\quad 0\le d\le M.       \tag{5}
\]
In particular the rank-two example in §5 fails (5) already for \(d=1\). This is a lower comparison. It does not bound the late excited count from above.

For a unit quaternion x, normalize \(x+t^{-1/2}G_e\) to length one. Its mean is \(a(t)x\), with \(a(t)\) bounded below by a positive constant for \(t\ge1\). Indeed after scaling by \(\sqrt t\), the projection of the normalized result on x is strictly increasing in the shift along x almost surely, and has mean zero at zero shift. Apply this normalization independently to the ambient noisy links of §2. Put \(q_i\) equal to the real part of the resulting plaquette divided by \(a(t)^4\). Independence gives \(E[q_i\mid X]=f_i\) and
\[
    \operatorname{Var}(q_i\mid X)
               \le C\{(1-f_i^2)/t+t^{-2}\}.                          \tag{6}
\]
In fact the normalization changes x by at most \(2|G_e|/\sqrt t\) relative to its original value. By telescoping, the unit plaquette perturbation has second and fourth moments bounded by \(C/t,C/t^2\). Its component along the original unit plaquette equals minus half its squared chord. The projection of the real axis perpendicular to that plaquette has norm \(\sqrt{1-f_i^2}\). This proves (6) by testing the variance against the original real coordinate with the same scaling.

On any ordinary periodic ring condition on all links except the designated links in one slice. Write \(\mathcal C\) for this data. The designated links are conditionally independent with densities proportional to \(\exp(r v\cdot x)\) for unit v and \(0\le r\le6t\), separately for each link. A face trace is a unit linear coordinate \(w\cdot x\) with w fixed by the data. For \(b=v\cdot w\),
\[
 \begin{split}
 \operatorname{Var}(w\cdot x\mid\mathcal C)
     &\ge c\{(1-b^2)/(1+r)+(1+r)^{-2}\},\\
 E[1-(w\cdot x)^2\mid\mathcal C]
     &\le C\{1-b^2+(1+r)^{-1}\}.
 \end{split}                                                       \tag{7}
\]
To verify this, \(y=1-v\cdot x\) has density proportional to
\(e^{-ry}\sqrt{y(2-y)}\) on \([0,2]\). Its integral is comparable to \((1+r)^{-3/2}\) by integration up to \(1/(1+r)\) and exponential integration for \(r\ge1\), with bounded r immediate. Both scaled intervals \((1+r)y\in[1/8,1/4],[1/2,3/4]\) have fixed positive mass, and \(Ey\le C/(1+r)\). Thus the longitudinal variance is at least \(c/(1+r)^2\), and each transverse variance \(E[y(2-y)]/3\) is at least \(c/(1+r)\). Cross covariances vanish by rotation symmetry. This gives the first bound. The second follows by projecting \(x=v+(x-v)\) perpendicular to w and using \(E|x-v|^2=2Ey\).

Consequently at every pin the \(q_i\)'s are independent, have the same means as the \(f_i\)'s and satisfy
\(\operatorname{Var}(q_i\mid\mathcal C)\le C\operatorname{Var}(f_i\mid\mathcal C)\) by (6)–(7). For any fixed multi-affine polynomial p of degree at most d, expand around these conditional means. Products of distinct sets of centered coordinates are orthogonal, for each of the two conditional laws. Thus
\[
                    E[p(q)^2]\le C^d E[p(f)^2].                     \tag{8}
\]
Conditional independence of the noises given X gives \(E[p(q)\mid X]=p(f)\). Both statements pass to the stationary slice law by taking the ring length to infinity at fixed box and coupling. All predictors here are bounded at fixed box. The dimension in (5) follows since the independent pivot coordinates vary over open intervals under product Haar, with \(\phi>0\).

For a site-invariant real vector \(\phi h\) the Gaussian feature Cauchy inequality of §2 with predictor \(p(q)\) bounds its normalized quadratic form below by
\(\langle\phi h,\phi p(f)\rangle^2/(C^d\|\phi p(f)\|^2)\).
Take the supremum and use gauge projection, since both sides of (5) annihilate the orthogonal complement of the physical sector. Complex vectors follow by real and imaginary parts. This proves (5). In particular \(u_{M+1}\ge C^{-1}\), and the factor beyond \(2^{3r}\) in (4) is at most \(C_1^k\) for \(k\le M+1\) on the matched sequence, without using the longer count of SEED71qvzq. Its stronger low-energy information for smaller k remains useful.
