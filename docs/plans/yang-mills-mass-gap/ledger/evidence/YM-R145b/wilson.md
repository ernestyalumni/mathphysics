# YM-R145b | A strict rotation gain on finite SU(2) Wilson tori

Use the conventions of `notes/YM-R145b-cut-rotations.md`. This appendix takes \(m\ge2\) even, \(B=2m\), \(a,b\) nonnegative even with \(a+b=m-2\) and \(\beta>0\). Put \(j=a/2,\ k=b/2\). The group is the defining \(\mathrm{SU}(2)\) with normalized real trace \(\tau=\Re\operatorname{Tr}/2\). All statements are at paper level.

## 1. Gauge averaging constrains the available trials

Let \(\Phi_g\) denote the site gauge action on a spatial slice. The kernel \(X_s\) of YM-R145 is invariant under separate transformations of its two arguments because each integrated layer is. Its derivative has the same invariance. For any left trial \(L\), the linear term \(d_L=\langle n_s',L n_s\rangle_2\) is unchanged by replacing \(L\) by its simultaneous gauge average, obtained by conjugating the operator and integrating. The inner product identity follows by changing variables in both functions of the left slice. The corresponding right assertion also holds.

Suppose a replacement kernel \(k(u,z)\) on one link has no dependence on its spectators. The endpoints of the link are distinct. Its gauge average is invariant under \((u,z)\mapsto(g u h^{-1},g z h^{-1})\) for independent site gauges \(g,h\), so it depends only on the conjugacy class of \(u^{-1}z\). Exchanging \(u,z\) inverts that product. Every element of \(\mathrm{SU}(2)\) is conjugate to its inverse by interchanging the two diagonal eigenvalues with a determinant-one change of basis. Thus the averaged skew kernel vanishes. This gives \(d_L=0\), so a list consisting only of such trials cannot reduce the length. This argument also works for bounded measurable kernels by performing the indicated Haar averages pointwise. The inversion step uses a special property of \(\mathrm{SU}(2)\). For example, conjugacy to the inverse need not hold in the defining \(\mathrm{SU}(3)\) group.

For a continuous real function \(F\) on the full slice and the orthogonal projection \(P_e\) averaging the single link \(e\), consider
\[
                        L_{F,e}=[F,P_e],
 \qquad k(x_e,z;x_{e^c})=F(x)-F(x^{e\gets z}).                    \tag{W1}
\]
Multiplication by \(F\) and \(P_e\) are self-adjoint, so the commutator is skew-adjoint. For \(F=C=\sum_p\tau_p\) with \(\tau_p\) the normalized trace of a spatial plaquette and the sum once per base and plane, (W1) uses only plaquettes incident to \(e\). Its kernel is invariant when both configurations undergo the same site gauge transformation.

## 2. The first nonconstant electric term

Let \(\mathcal E\) be the spatial links, \(u(e),v(e)\) their oriented endpoints, and set
\[
 \mathcal K_t(x,y)=\int
 \exp\!\left(t\sum_{e\in\mathcal E}
 \tau(x_e g_{v(e)} y_e^{-1} g_{u(e)}^{-1})\right)\,dg .
\]
Then \(T_s(x,y)=e^{-s\beta|\mathcal E|}w(x)w(y)\mathcal K_{s\beta}(x,y)\). On the simple spatial graph of side \(B\ge4\), as \(t\to0\),
\[
       \mathcal K_t(x,y)=c(t)
            +\frac{t^4}{64}\sum_{\gamma}\tau_\gamma(x)\tau_\gamma(y)
            +O(t^5),                                               \tag{W2}
\]
where \(c(0)=1\) is a scalar polynomial of degree at most four, and \(\gamma\) runs once over the unoriented simple four-cycles. These are the elementary plaquettes, together with the straight winding loops when \(B=4\). Indeed four nearest-neighbor steps can return by opposite pairs in two directions or by four equal steps modulo four. Immediate backtracking or repeated vertices do not give a simple cycle.

To verify (W2), expand the product of the link exponentials through total degree four. The gauge integral of each monomial is invariant under independent site gauges at its two arguments. On a forest one can gauge every used edge to identity recursively, separately for \(x,y\). Such a term is constant, even with repeated powers. A nonforest through degree four must use exactly four distinct links once each since the graph has no shorter cycle. Its coefficient before integration is \(t^4\). Reverse any links needed to traverse the cycle by using the trace of the inverse and cyclicity. For unnormalized traces the two identities
\[
 \int\operatorname{Tr}(A g)\operatorname{Tr}(B g^{-1})\,dg
            =\tfrac12\operatorname{Tr}(AB),\qquad
 \int g B g^{-1} dg=\tfrac12\operatorname{Tr}(B)I
\]
follow directly from the second. In detail, averaging commutes with the defining group, whose diagonal torus and eigenvector interchange force the average to be scalar. Its trace gives the second identity. Applying it to matrix units gives the entry identity
\(\int g_{ij}\overline{g_{kl}}\,dg=\delta_{ik}\delta_{jl}/2\), proving the first. Here the reality of defining traces is specific to \(\mathrm{SU}(2)\) among the defining \(\mathrm{SU}(d)\) representations. Three vertex contractions give \(2^{-3}\), and the final conjugation gives \(2^{-1}\) times the two unnormalized loop traces. The four initial factors \(1/2\) and the conversion to two normalized loop traces give a net \(2^{-6}=1/64\). The coefficient of \(t^n\) is bounded by \(|\mathcal E|^n/n!\) uniformly in the pair of slices. The remainder is therefore analytic, with derivative \(O(t^4)\).

## 3. A positive plaquette at the end of an open strip

Put
\[
       u=T^j w,\quad v=T^k w,\qquad
       u_\gamma=T^j(w\tau_\gamma),\quad v_\gamma=T^k(w\tau_\gamma).
\]
For every elementary plaquette \(p\),
\[
              \langle v_p,v\rangle
             =\langle w\tau_p,T^{2k}w\rangle=Q_k>0.                  \tag{W3}
\]
The number \(Q_k\) is an unnormalized inserted integral, independent of the spatial position and plane by isotropy. The integral is an open strip of \(2k\) time steps, with full spatial action even at both endpoints because of the extra \(w\)'s. For \(k=0\) it is a single spatial torus.

Here is a proof of strict positivity without a sign assumption on the individual plaquette. Re-slice the open strip along one of the **spatial** directions of \(p\), which is cyclic with length \(B\). For \(p\) in directions \(1,2\), choose direction 1 for the transfer. Its transverse vertices are \((\mathbb Z/B)^2\times\{0,\ldots,2k\}\) with links in the periodic directions 2 and 3 and forward time links from \(t\) to \(t+1\) for \(0\le t<2k\). This includes \(k=0\) with no such time links. The plaquette on the original end slice is a mixed plaquette of the new transfer. This is an ordinary finite graph with a transfer \(S\) formed using a single gauge per vertex. The proof of positive semidefiniteness in YM-R145 §2 applies to this graph because it uses only edge labels, their endpoints and the gauge-invariant spatial half weights.

Keep the scalar factors of the Wilson weight fixed and vary only the coefficient \(\lambda\) of \(\tau_p\) in the exponent of the mixed layer containing \(p\), from zero to \(\beta\). Denote this transfer by \(S_\lambda\) and set \(A(\lambda)=\operatorname{Tr}(S_\lambda S^{B-1})\). Since the scalar factor \(e^{-\beta}\) of the selected plaquette stays fixed, we have \(A'(\beta)=Q_k\) exactly. In the **ungauged** kernel its derivative is an additional real overlap Gram factor on the chosen edge, multiplied by all the other positive semidefinite factors, including \(e^{\lambda\tau}\) there. The derivative is invariant under simultaneous gauge actions, so its double gauge average equals the one-sided gauge average and is positive semidefinite. This proves \(S_\lambda'\ge0\) as an operator, even though the inserted observable changes sign. Thus
\[
       A'(\lambda)
              =\operatorname{Tr}(S_\lambda' S^{B-1})\ge0
\]
by summing in the eigenbasis of \(S\). The second derivative is strictly positive, since it inserts \(\tau_p^2\) under a positive density of full support and this square is positive near the identity field. Consequently the first derivative at \(\beta>0\) is strictly positive, \(Q_k=A'(\beta)>A'(0)\ge0\), proving (W3).

For a straight winding loop in (W2), \(\langle v_\gamma,v\rangle=0\). Multiply by \(-I\) the spatial links crossing a chosen transverse cut in that direction on every time slice of the open strip. The Haar measure and each plaquette trace are preserved, while the winding trace changes sign.

## 4. Strict gain at every fixed positive coupling with sufficiently rich trials

Multiplying \(X_s\) by the scalar \(e^{s\beta|\mathcal E|}\) leaves \(n_s\) unchanged. By (W2) the resulting kernel is
\[
      \widetilde X_s=c(s\beta)\,u\otimes v+
        \frac{(s\beta)^4}{64}\sum_\gamma u_\gamma\otimes v_\gamma+O(s^5)
\]
in Hilbert–Schmidt norm at fixed \(\beta,m\). Normalization derivatives disappear against \(L n_s\) by skew-adjointness. Differentiating the preceding expression and using (W3) therefore yields
\[
 \begin{split}
 d_L(s)&=\frac{\langle\widetilde X_s',L\widetilde X_s\rangle_2}
                  {\|\widetilde X_s\|_2^2}\\
       &=\frac{\beta^4 s^3\,Q_k}{16\|u\|^2\|v\|^2}
                         \langle T^j(wC),L u\rangle+O(s^4).
 \end{split}                                                        \tag{W4}
\]
Here \(d_L\) equals the coordinate \(d\) of (6) in the main note for the pair \((L,0)\), by (5) there. A nonzero last inner product gives \(d_L\ne0\) on an interval of positive \(s\). On that interval Cauchy gives \(0<d_L^2\le g\,G_{LL}\), so \(G_{LL}>0\). The single trial therefore reduces the squared speed by \(d_L^2/G_{LL}>0\) and never increases it elsewhere. This decreases the integrated length strictly.

For existence at each \(\beta>0\) one may take the continuous gauge-invariant function
\[
                         F=T^j(w C)/u .
\]
The denominator is strictly positive on the compact slice. This \(F\) is nonconstant. Indeed \(T\) is injective on the continuous gauge-invariant functions. For such a real function \(f\), the quadratic form of \(T\) is that of the ungauged electric kernel between \(wf\) and itself by a gauge change of variables. Apart from the fixed scalar this kernel is the exponential of \(\beta\) times the Euclidean inner product of the concatenated unit quaternion coordinates. Expansion gives a sum of squared polynomial moments of \(wf\), with strictly positive coefficients for all degrees. If it vanishes, all moments vanish. To see directly that \(wf=0\), fix a configuration \(x\) and form \(p(y)=(1+x\cdot y/|\mathcal E|)/2\) in these concatenated coordinates. This polynomial is in \([0,1]\) with unique maximum one at \(x\). The probability densities proportional to \(p(y)^n\) concentrate there, since outside any neighborhood the supremum is strictly less than the infimum on a sufficiently small ball of positive measure. Vanishing of its polynomial moments and continuity give \(w(x)f(x)=0\). Since \(T\) preserves continuous invariant functions, \(F\) constant would imply \(C\) constant. One link changed from \(I\) to \(-I\) in the identity field disproves this.

With \(x'=x^{e\gets z}\), symmetrizing by the measure-preserving swap \((x,z)\mapsto(x',x_e)\) gives
\[
 \langle F u,L_{F,e}u\rangle
     =\tfrac12\iint u(x)u(x')\,[F(x)-F(x')]^2\,d\nu(x)\,dz .
 \tag{W5}
\]
This is positive for some \(e\), since a function unchanged under every single-link replacement is constant. Positivity on an open set implies positive integral. In fact every \(e\) gives the same number here by translations and permutations of axes, since \(u,F\) share the lattice symmetry. Polynomial trial functions suffice as well. For example the approximants \(F_n(x)=\int F(y)p(y)^n d\nu(y)/\int p(y)^n d\nu(y)\), with \(p\) as above, are polynomials in \(x\) because the denominator is independent of \(x\) by Haar invariance. They converge pointwise with uniform bound \(\|F\|_\infty\). Dominated convergence applied to \(\langle Fu,L_{F_n,e}u\rangle\) gives a positive value for some finite \(n\). In particular, since (W4) is linear in \(L\), a list including all monomials up to a sufficiently high finite degree contains an improving direction. The construction with \(F\) proves existence. It is **not** a proposal to evaluate a hidden slab kernel as part of the local observable test. The approximants \(F_n\) themselves are gauge invariant by changing variables in \(y\) and using invariance of the inner product under simultaneous gauges. Individual monomials need not be invariant. Their trial operators can be gauge averaged without changing (W4). No uniform degree estimate follows.

For \(a=0\) the same argument gives \(F=C\) directly. Then every link works by spatial symmetry and (W5).

## 5. An explicit local trial for all but possibly isolated couplings

Fix the geometry and a spatial link \(e\). For the incident-plaquette trial \(L_{C,e}\) define
\[
       D_e(\beta)=\langle T^j(w C),L_{C,e} T^j w\rangle .
\]
This is real analytic in \(\beta\) by the finite compact integrals of exponentials. We prove it is positive for all sufficiently small \(\beta>0\) at this **fixed** geometry. It then has at most isolated zeros in the positive real interval.

Let \(u_i=T^i w\), \(F_i=T^i(w C)/u_i\) and \(\theta=\beta^4/256\). We claim
\[
              F_i=c_i+\theta^i\big(C+O(\beta)\big),                  \tag{W6}
\]
where each \(c_i\) is constant in the field, possibly depending on \(\beta\), and the error is uniform in the field for fixed \(i,m\). Start with \(F_0=C\). The recurrence for \(F_{i+1}\) averages \(F_i(y)\) against density proportional to \(\mathcal K_\beta(x,y)\) with respect to the probability law \(\rho_i\) proportional to \(w(y)u_i(y)d\nu(y)\). As \(\beta\to0\), \(u_i=1+O(\beta)\) and the density of \(\rho_i\) against Haar is \(1+O(\beta)\) uniformly.

Set \(c_{i+1}=\mathbb E_{\rho_i}F_i\) and subtract this constant from the ratio defining \(F_{i+1}\). By (W2) its numerator becomes
\[
   \frac{\beta^4}{64}\sum_\gamma
       \tau_\gamma(x)\operatorname{Cov}_{\rho_i}(\tau_\gamma,F_i)
                  +O(\beta^5\theta^i).
\]
The denominator is \(1+O(\beta^2)\) because the term of degree one in \(\mathcal K_\beta\) vanishes under Haar on the time links at the distinct endpoints. The error uses the oscillation \(O(\theta^i)\) from the induction hypothesis. Under product Haar the distinct unoriented four-cycle traces are orthogonal because a link in their symmetric difference occurs once. A single trace has mean zero and second moment \(1/4\), since its holonomy is Haar and its normalized trace a single coordinate on the unit three-sphere. Thus the covariance is \(\theta^i(1/4+O(\beta))\) on each plaquette and \(O(\theta^i\beta)\) on any straight winding loop. This proves (W6) at the next index.

Use (W5) with \([F_j(x)-F_j(x')][C(x)-C(x')]\) replacing the square, and \(u=u_j=1+O(\beta)\). It gives
\[
             D_e(\beta)=\theta^j
                   \big(\|C-P_e C\|_{L^2(\nu)}^2+O(\beta)\big)>0
\]
for small positive \(\beta\). More precisely, \(C-P_eC\) is the sum of the four distinct incident plaquette traces since \(P_e\) annihilates each one and preserves every other term. By the Haar orthogonality above its squared norm is \(4/4=1\). Thus \(D_e(\beta)=\theta^j(1+O(\beta))\). The real expression extends to an entire function by integrating the same products of exponentials with complex parameter and bilinear pairings. On the positive real axis the zero set is discrete and possibly infinite, with no finite accumulation point. At such a zero the leading term in (W4) is inconclusive. Higher powers could still give a strict gain. Spatial symmetry makes the coefficient in (W4) the same for every link, so the sum of the incident-plaquette trials with one common coefficient also has a strict gain outside the possible zero set.

When \(b=0\), reversing the roles of the two cuts gives the same exception-free result for a right trial as \(a=0\) gave for a left trial. The argument is pointwise in the finite geometry. It gives no control over where the exceptional positive couplings lie as the side grows, or how large the gain is on the physical trajectory.
