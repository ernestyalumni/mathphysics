# YM-R276 | Trial heat at opposite seams of a Wilson ring

## Result

Take the ordinary positive projected Wilson transfer \(T\) on an even time ring \(m=2r\ge4\), with spatial sides \(2m\), spatial site count \(V=(2m)^3\), and fixed coupling \(t>0\). Set \(R=T^r\), \(Z_m={\rm Tr}\,R^2\), \(S_m=Z_m/\|T\|_{\rm op}^m\). Insert trial heat at two opposite slices, with independent heat times \(u,v\). Put
\[
 \begin{split}
 D(u,v)&={\rm Tr}(R e^{-uH}R e^{-vH}),\\
 A_s&=e^{-sH/2}R e^{-sH/2},\qquad B_s=A_s/\|A_s\|_{\rm HS},\\
 \sigma_s^2&=\left.\partial_u\partial_v\log D(u,v)\right|_{u=v=s}
       ={\rm Tr}(B_s H B_s H)-({\rm Tr}(B_s^2H))^2 .
 \end{split}                                                        \tag{1}
\]
For the free spatial link heat \(H=-\Delta\) on the unit round \(SU(2)\) factors,
\[
   \boxed{\qquad
     \arcsin\sqrt{1-1/S_m}
        \ \le\ \int_0^\infty \sigma_{{\rm pin},s}\,ds
        \ \le\ \int_0^\infty \sigma_s\,ds .
         \qquad}                                                    \tag{2}
\]
Pinching means keeping just the equal positive eigenvalue blocks in a sum of squares, equivalently taking an infimum over skew commutator corrections. It is optional. Only the uncorrected test in (1) is needed for the following local realization.

At each time \(s\), \(\sigma_s^2\) is a connected correlation between two signed sums of local crossing forces on the ring with the two inserted seams. At \(s=0\) it uses the ordinary ring. Constant energy shifts cancel exactly. With an additive trial generator each independent rank-one transfer factor contributes zero speed. The test does not charge the mean trial energy of YM-R266. It needs the correlation on a range of heat times, with explicit bounds at both ends. In particular for \(0\le a\le b,\ b\ge s_*\),
\[
 \arcsin\sqrt{1-1/S_m}
       \le 27 Vt^2 a + \int_a^b \sigma_s\,ds
                      +\tfrac56 V(72 C_0)^4 e^{-12b}.                \tag{3}
\]
Here \(C_0,s_*\) are absolute constants given in Section 5. The pinched version may replace the integrand. The long-time bound uses the absence of dangling edges after averaging the seam over the site group. The speed estimate does not require a separate lower bound on the absolute ground overlap. Passing the unpinched test does require a favorable relative overlap, quantified by the endpoint ratio in Section 1.

Use \(S_{2m}={\rm Tr}(T^{2m})/\|T\|_{\rm op}^{2m}\) with the original spatial sides \(2m\). A value strictly below \(\arccos(e^{-1/80})\) in (2) or (3) implies \(K_m=2\log S_m-\log S_{2m}<1/20\). Indeed \(S_{2m}\ge1\) and \(1/\sqrt{S_m}>e^{-1/80}\). The required intermediate-time estimate at fixed physical multiplier is open.

## Labels

**conjectured**. Paper argument for independent review. Uses the transfer setup of YM-R215 and the crossing force of YM-R266. Compare the opposite price and commutator test of YM-R155, the Gaussian observation in YM-R202, and the change of time period in YM-R258. No measurement, formal replay or physical mass-gap claim.

## Evidence

### 1. The mixed derivative and a curve of positive operators

First take any nonzero positive semidefinite trace-class \(R\) on a real separable Hilbert space. Let \(H\) be a nonnegative self-adjoint trial operator with a complete eigenbasis and \(H R\) Hilbert–Schmidt, including the requirement that the range of \(R\) lies in the domain of \(H\). A scalar shift in \(H\) multiplies \(D\) by a separable exponential and leaves \(B_s\) and the mixed log derivative unchanged.

In a trial basis with eigenvalues \(h_i\), one has
\[
             D(u,v)=\sum_{i,j}|R_{ij}|^2 e^{-u h_j-v h_i}>0 .
\]
The sum with the additional factor \((1+h_i)(1+h_j)\) converges at the origin by the assumption on \(H R\) and symmetry. Thus the first derivatives and mixed derivative extend continuously to the closed quadrant by one-sided differentiation. For arbitrary \(u,v\), the mixed log derivative is the covariance of \(h_i,h_j\) under these normalized weights. In particular on the diagonal \(D(s,s)=\|A_s\|_{\rm HS}^2\), the two first log derivatives are both \(-\bar h_s=-{\rm Tr}(B_s^2H)\), and the uncentered mixed derivative divided by \(D\) is \({\rm Tr}(B_s H B_s H)\). This proves (1). Differentiating \(\log D(s,s)\) twice instead would include two same-seam variances in addition to twice the desired covariance.

Define
\[
      F_s=R^{1/2}e^{-sH}R^{1/2},\qquad f_s=F_s/\|F_s\|_{\rm HS}.
\]
Then \(D(u,v)=\langle F_u,F_v\rangle_{\rm HS}\), and for \(s>0\)
\[
                \|\dot f_s\|_{\rm HS}^2
                  =\left.\partial_u\partial_v\log D(u,v)\right|_{u=v=s}.
                                                                    \tag{4}
\]
Indeed the mixed second derivative of the pairing is the squared norm of \(\dot F_s\) on the diagonal. Subtracting the product of first derivatives in the log removes exactly the squared projection onto \(F_s\) after normalization. Differentiation is justified by boundedness of \(H e^{-sH}\) for \(s>0\). At zero \(F_s\to R\) in Hilbert–Schmidt norm by strong convergence and finite-rank approximation. In particular (1) is nonnegative on the diagonal, with no sign assertion away from it.

The two operators \(F_s,A_s\) have identical nonzero eigenvalues, since they are \(C^*C,CC^*\) with \(C=e^{-sH/2}R^{1/2}\). Hence \(\theta(s)=\arccos\|B_s\|_{\rm op}\) is the least angle from \(f_s\) to a unit rank-one orthogonal projection. This follows by maximizing the Rayleigh quotient. The angular distance on the unit sphere satisfies the triangle inequality by resolving two unit vectors into components parallel and perpendicular to the intermediate vector and applying Cauchy–Schwarz. It is bounded along a smooth curve by the integrated speed, for example by summing over short intervals using that the angle is twice the arcsine of half the chord length. Thus
\[
 |\theta(u)-\theta(v)|\le
       \arccos\frac{D(u,v)}{\sqrt{D(u,u)D(v,v)}}
             \le\int_u^v \sigma_s\,ds\qquad (0\le u\le v).          \tag{5}
\]
Continuity gives the case \(u=0\). The middle term can be summed on any finite partition as a separate criterion. Its squared cosine equals
\(\exp[-\int_u^v\int_u^v\partial_x\partial_y\log D(x,y)\,dx\,dy]\)
by symmetry and two integrations. This version requires either normalized partition comparisons or mixed data off the diagonal.

If \(P_0\) is the projection onto \(\ker H\) and \(P_0 R P_0\ne0\), strong convergence of the trial heat and approximation of \(R\) by finite-rank operators give \(A_s\to P_0 R P_0\) in Hilbert–Schmidt norm. Accordingly,
\[
   \theta(\infty)=
     \arccos\frac{\|P_0 R P_0\|_{\rm op}}{\|P_0 R P_0\|_{\rm HS}} .
\]
This is zero for a simple trial ground with nonzero overlap. In that case the endpoint alone in (5) gives
\[
  \|B_0\|_{\rm op}
     \ge\frac{\langle\phi,R^2\phi\rangle}
              {\|R\|_{\rm HS}\langle\phi,R\phi\rangle}
\]
for the unit ground \(\phi\). For the free spatial trial, \(\phi=\mathbf1\), put \(U_j=\langle\mathbf1,T^j\mathbf1\rangle\), the open integral with both end fields integrated against spatial Haar and magnetic half weights. Passing to the limit in **both** inequalities of (5) gives
\[
   \theta(0)\le\arccos\frac{U_m}{U_r\sqrt{Z_m}}
                              \le\int_0^\infty \sigma_s\,ds .
\]
Indeed the terminal unit vector in the Hilbert–Schmidt sphere is the projector onto \(R^{1/2}\phi\). Successful use of the local speed at the stated threshold would imply \(U_m/(U_r\sqrt{Z_m})>e^{-1/80}\). That ratio test would itself suffice. This concerns a relative overlap, and can hold with exponentially small absolute ground overlap. The pinched integrand in (7) need not bound this angle to the particular trial endpoint.

### 2. Pinching the trial energy

Suppress \(s\) in \(B=B_s\) and put \(G=H-\bar h_s I\). For a real eigenbasis \(v_i\) of \(B\) on its positive support let \(b_i>0\) be the eigenvalues. All these vectors are in the domain of \(H\) by the range property at zero and by heat smoothing at positive times. In this basis
\[
 \begin{split}
   \sigma_s^2&=\sum_{i,j} b_i b_j
                   |\langle v_i,Gv_j\rangle|^2,\\
   \sigma_{{\rm pin},s}^2
        &=\sum_{\lambda>0}\lambda^2\|P_\lambda G P_\lambda\|_{\rm HS}^2
           \ \le\ \sigma_s^2 ,
 \end{split}                                                        \tag{6}
\]
where \(P_\lambda\) is the whole eigenspace projection of \(B\). Indeed \(H B\) is Hilbert–Schmidt, and \({\rm Tr}((G B)^2)\) gives the first sum by matrix multiplication. Columns on the null space vanish. The sum is finite by \(2 b_i b_j\le b_i^2+b_j^2\). This also specifies the trace convention for the unbounded factors in (1).

The second line of (6) is the exact infimum of the first line with \(G\) replaced by \(G+[B,J]\) over bounded finite-rank skew-adjoint \(J\). Every such correction is self-adjoint and has zero equal-eigenvalue blocks. On finitely many selected unequal positive pairs take
\[
           J_{ij}=-\langle v_i,Gv_j\rangle/(b_i-b_j)
\]
in both orders, zero elsewhere. Exhaustion proves the assertion by summability. There is no uniform norm or locality control on the optimizer. For a fixed \(J\) the corrected sum is continuous for \(s>0\) by its trace expression and Hilbert–Schmidt continuity of \(H B_s,B_s\). The infimum is upper semicontinuous there and so measurable. This is a heat version of the equal-block cancellation of YM-R155 Section 4. Here the operator being pinched changes with heat time, and \(G\) is a spatial trial energy.

The stronger angular estimate follows directly from the largest eigenvalue. On compact positive time intervals \(B_s\) is differentiable in Hilbert–Schmidt norm with
\[
              \dot B_s=-\tfrac12(G B_s+B_s G).
\]
The derivative of the normalizer uses \(\partial_s\log\|A_s\|_{\rm HS}=-\bar h_s\). Thus \(b(s)=\|B_s\|_{\rm op}\) is locally Lipschitz. At every point of differentiability its derivative equals \(\langle v,\dot B_s v\rangle\) for any unit maximizing vector \(v\) at that time. The Rayleigh quotient at the fixed \(v\) is a differentiable lower bound touching \(b\). Choose a basis diagonalizing \(P_\lambda H P_\lambda\) in each positive block and take \(v=v_1\) at the top. Write \(p_i=b_i^2,\ g_i=\langle v_i,Gv_i\rangle\). Then
\[
    \sum_i p_i=1,\quad \sum_i p_i g_i=0,\quad
    b'=-b g_1,\quad
    \sigma_{{\rm pin},s}^2=\sum_i p_i g_i^2 .
\]
Since \((p_1g_1)^2\le(1-p_1)\sum_{i\ne1}p_i g_i^2=(1-p_1)(\sigma_{{\rm pin},s}^2-p_1g_1^2)\), rearrangement before dropping any term gives
\[
                   |b'|^2\le(1-b^2)\sigma_{{\rm pin},s}^2 .
\]
Apply this first to \(\arccos((1-\epsilon)b)\) for \(0<\epsilon<1\). Its absolute derivative is at most \(\sigma_{{\rm pin},s}\) almost everywhere, including \(b=1\). Integrate on compact positive intervals, let \(\epsilon\downarrow0\), and pass to the endpoints by continuity with \(P_0 R P_0\ne0\). This gives
\[
          \theta(0)\le\theta(\infty)+
                         \int_0^\infty\sigma_{{\rm pin},s}\,ds.     \tag{7}
\]
For \(R=T^r\) one has \(b(0)=S_m^{-1/2}\). There is no assumption of monotone eigenvalues along the normalized path.

A useful distinction is that the derivative of \(B_s\) itself also charges changes of eigenvectors. In fact
\[
          \|\dot B_s\|_{\rm HS}^2
               =\sigma_s^2+\tfrac14\|H B_s-B_s H\|_{\rm HS}^2
\]
by expanding both squares with \(G\). Formula (4) avoids this last cost even before the further pinching in (6).

### 3. Endpoint regularity

At zero the assumption on \(H R\) and the positive value of \(D(0,0)\) already give bounded \(\sigma_s\) on some interval. At infinity a gap \(\nu>0\) of \(H\) above its kernel provides a simple sufficient condition for integrability at each fixed regulator when \(P_0 R P_0\ne0\). In the trial basis the mixed numerator has contributions only if \(h_i,h_j>0\), hence
\[
       \sigma_s^2
          \le \frac{ e^{-2s\nu}\sum_{i,j} h_i h_j |R_{ij}|^2}
                    {\|P_0 R P_0\|_{\rm HS}^2} .
\]
The denominator can be very small. This argument alone supplies no useful common cutoff as the mesh changes. Section 5 removes that denominator for the free Wilson trial.

### 4. Inserting gauge-covariant heat at the two slices

Use positive-direction spatial links with probability Haar. For one Wilson step with time links \(q\), let \((q\cdot y)_e=q_i y_e q_j^{-1}\) for \(e=(i,j)\), and write
\[
 \begin{split}
 W(x,q,y)&=\exp\left[-\tfrac t2(P(x)+P(y))
              +t\sum_e\big(x_e\cdot(q\cdot y)_e-1\big)\right],\\
 T(x,y)&=\int W(x,q,y)\,dq .
 \end{split}
\]
Here \(P\) sums the magnetic prices \(1-\operatorname{ReTr}(U_p)/2\) once each, and the dot is the real unit quaternion pairing. This is the symmetric projected step. As in YM-R266 the exponential tensor expansion before gauge projection and commutation with that projection give a nonnegative operator spectrum. The kernel is strictly positive and smooth, invariant under independent site rotations at the two endpoints. Thus \(R=T^r\) is positive semidefinite and trace class since \(r\ge2\) and \(T\) is Hilbert–Schmidt. For \(H=-\sum_e\Delta_e\) the smooth kernel gives \(HR\) Hilbert–Schmidt. The trial ground on the connected product is the constant function, with \(\langle1,R1\rangle>0\). Equation (7) proves (2).

One can work in the full slice space or restrict to site-gauge-invariant functions. The free trial commutes with site rotations and \(T\) kills their noninvariant complement. No projection onto a selected spatial center character is made. Diffusing only the site gauge rotations would act as the identity on all relevant columns and would give no rank-one terminal test.

Let \(k_s(x_e,y_e)\) denote the heat kernel for \(\Delta\) on a single round unit three-sphere against probability Haar. Insert at one seam the kernel
\[
          \widetilde K_s(x,y)
               =\int \prod_e k_s(x_e,(w\cdot y)_e)\,dw              \tag{8}
\]
using independent site rotations \(w\). This is free link heat times the site-gauge projection. At time zero it is the projection kernel as a measure. Between copies of \(R\) it has precisely the same effect as the unprojected heat. At positive times positivity of ordinary heat follows from the heat equation maximum principle on the connected compact sphere. At zero one may identify \(x=y\) after changing gauge in the neighboring arm.

Use \(r\) ordinary steps, the seam of time \(u\), another \(r\) ordinary steps, and the seam of time \(v\) to close the ring. Integrating all copies of \(W\) and (8) gives \(D(u,v)\). Under this normalized law the mixed derivative of \(\log D\) is the covariance of the two seam marks \(-\partial_u\log\widetilde K_u\) and \(-\partial_v\log\widetilde K_v\) at positive times. The minus signs cancel. Differentiating distinct factors supplies the product without a derivative of either mark. The law includes two extra seams even though the number of Wilson steps and the coupling are unchanged.

There are equivalent local marks. At a seam from \(x\) to \(y\), use the frame \(D_{e,a} f(x)=\partial_\tau f(\ldots,e^{\tau E_a}x_e,\ldots)|_{\tau=0}\) with \(E_a\) an orthonormal basis of imaginary unit quaternion directions. Write \(G_e^-(x)\) for the derivative vector of the log incident incoming step, reversing that step to start at \(x\) and inverting its time links. Write \(G_e^+(y)\) for the derivative vector of the log outgoing step starting at \(y\). Both are taken before integrating the time links, with every other raw variable fixed. For example in tangent notation the outgoing force is
\[
    G_e^+(y)=t\big(Y_e-(y_e\cdot Y_e)y_e\big)
                                -\tfrac t2\nabla_e P(y),
    \qquad Y_e=(q\cdot y')_e .
\]
Take components in the indicated frame before comparing forces.

For each seam the following two choices give the same first derivative with a minus sign, divided by \(D\). Pairs of choices at distinct seams give the same mixed numerator divided by \(D\).
\[
 \begin{split}
 L_{\rm out}(y)&=-\sum_e\big(\operatorname{div}_e G_e^+(y)
                                                   + |G_e^+(y)|^2\big),\\
 L_{\rm split}(x,w,y)&=\sum_{e=(i,j)} G_e^-(x)\cdot
                                      \operatorname{Ad}_{w_i}G_e^+(y).
 \end{split}                                                       \tag{9}
\]
For the first, move \(-\Delta_y\) from the unaveraged seam kernel onto the outgoing step by integration by parts twice. The two quotient terms are \(-\Delta_y W/W\). For the second, write \(K=\prod_e k_s(x_e,(w\cdot y)_e)\). Simultaneous left translation on each paired link gives
\[
       D_{x,e}K+\operatorname{Ad}_{w_i}D_{y,e}K=0,\qquad
       -\Delta_{x,e}K
          =\sum_a D_{x,e,a}
                        (\operatorname{Ad}_{w_i}D_{y,e})_a K .
\]
The matrix is constant in \(x,y\). One integration by parts at each end yields the second line of (9) with positive sign. The two first or last crossings belonging to different ends of an arm are distinct because \(r\ge2\). In the product of two marks no mixed derivative of a shared step is needed. With \(r=1\) this conclusion for the split marks would require an extra term.

These identities extend to zero times by continuity of the differentiated traces and weak convergence of heat to the diagonal. The bounded smooth crossing marks have the same limits by integrating first in the other variables. With the projection at zero one transports the adjacent arm by the seam rotation, and the adjoint factor in (9) is exactly the frame change. Equivalently use the unprojected heat with identity seam at zero, since inserting the site projections does not change \(D\) or its derivatives. At \(u=v=0\) one obtains the ordinary Wilson ring. In particular if instead \(H=-\Delta+U\) with smooth real gauge-invariant potential and a constant shift as needed, (1) at zero uses \(L_{\rm out}+U\) at each seam, directly by applying \(H\) to the outgoing step. The estimates for positive heat times below use \(U=0\).

Each spatial link enters four magnetic plaquettes, each contributing gradient norm at most one, and the temporal tangent has norm at most \(t\). Hence \(|G_e^\pm|\le3t\) and \(|L_{\rm split}|\le27Vt^2\). Cauchy–Schwarz on the connected correlation proves
\[
                              \sigma_s\le27Vt^2 .                    \tag{10}
\]
More precisely, letting \(c_s(i)\) denote the sum at a site of the three positive-direction terms of a split mark, spatial translation symmetry gives
\[
       \sigma_s^2
        = V\sum_j \operatorname{Cov}_{s,s}(c_s^{(1)}(0),c_s^{(2)}(j)).
\]
Superscripts distinguish the opposite seams. The whole sum is nonnegative. No pointwise sign for its summands is required.

### 5. A volume-explicit terminal cutoff

Here the trial is still \(H=-\Delta\). Define
\[
 \begin{split}
 C_0&=\sum_{\ell\ge1}(1+\ell(\ell+2))(\ell+1)^2
                                      e^{3-\ell(\ell+2)},\\
 s_*&=\max\{1,\tfrac13\log(144 C_0)\},\qquad
 \delta_s=C_0e^{-3s},\qquad \rho_s=72\delta_s .
 \end{split}
\]
For \(s\ge1\), \(|k_s-1|\) and \(|\partial_s k_s|\) are at most \(\delta_s\) uniformly. To see this, the degree \(\ell\) spherical harmonics on \(S^3\) have eigenvalue \(\ell(\ell+2)\) for \(-\Delta\) and dimension \((\ell+1)^2\). The eigenvalue follows by applying the ambient polar-coordinate Laplacian to the homogeneous harmonic extension. For the dimension, homogeneous polynomials of degree \(\ell\) split into harmonic ones and \(|x|^2\) times those of degree \(\ell-2\). Indeed by induction on degree and
\(\Delta_{\mathbb R^4}(|x|^{2j}p_k)=4j(k+j+1)|x|^{2j-2}p_k\)
for harmonic homogeneous \(p_k\), the Laplacian is bijective from that second summand onto all degree \(\ell-2\) polynomials. Taking the dimension difference gives \((\ell+1)^2\). Restricted polynomials are dense, so these spaces exhaust the harmonics. Each projection kernel has constant diagonal its dimension by rotational invariance and probability normalization, and its absolute value is bounded by that diagonal by Cauchy–Schwarz. The heat series and its time derivative now give the bounds after subtracting the constant term.

Fix \(x,y\) in (8). Expand the product over links in \(1+(k_s-1)\) and integrate the \(w_i\). A selected subgraph with a vertex of degree one has zero integral. At such a vertex the single factor \(k_s-1\) integrates to zero by Haar invariance and preservation of constants. Disjoint connected components factor by disjoint site rotations. Thus (8) is a sum of products of weights \(w_\gamma(s)\) over vertex-disjoint families of nonempty connected edge sets with no degree-one vertex. For a set of \(n\) edges,
\[
                 |w_\gamma|\le\delta_s^n,\qquad
                 |w_\gamma'|\le n\delta_s^n .
\]
Each set uses at most \(n\) vertices and contains a cycle. The spatial graph is simple and bipartite with all sides \(2m\ge8\), so \(n\ge4\). This includes winding cycles. The number of connected sets of \(n\) edges through one prescribed vertex is at most \(6^{2n}\). Doubling the edges gives a closed Euler walk starting at that vertex, and its \(2n\) steps recover the edge set.

For a subset \(A\) of the vertices write \(Z(A)\) for the same sum with all selected edges internal to \(A\), including the empty family. This notation is confined to this counting argument. In particular \(Z(\varnothing)=1\). For \(s\ge s_*\) one has \(\rho_s\le1/2\) and
\[
             \tfrac12\le \frac{Z(A)}{Z(A\setminus\{i\})}
                         \le\tfrac32\qquad(i\in A).                 \tag{11}
\]
Indeed separate the families using \(i\) by their unique component \(\gamma\) there.
\[
 Z(A)=Z(A\setminus\{i\})+\sum_{\gamma\ni i}w_\gamma Z(A\setminus V_\gamma).
\] The absolute difference of this ratio from one is bounded, by induction on \(|A|\), by
\[
  \sum_{\gamma\ni i}|w_\gamma|
     \frac{Z(A\setminus V_\gamma)}{Z(A\setminus\{i\})}
       \le\sum_{n\ge4}6^{2n}\delta_s^n 2^{n-1}
       \le\sum_{n\ge4}\rho_s^n<1/2 .
\]
Here \(V_\gamma\) is the vertex set, and the sum on the left is restricted to components internal to \(A\). The induction simultaneously gives positivity of all denominators.

Differentiate one component of each family and use (11) to delete its full vertex set. For the complete slice this gives
\[
    |\partial_s\log \widetilde K_s(x,y)|
       \le V\sum_{n\ge4} n\rho_s^n
       \le 10 V\rho_s^4 .
\]
The last inequality follows by summing \(\sum_{j\ge0}(j+4)2^{-j}=10\). Apply Cauchy–Schwarz to the covariance of the two **averaged-kernel** marks of Section 4. Applying the same bound before integrating the site rotations would lose the exclusion of dangling edges. Thus
\[
        \sigma_s\le10 V(72 C_0)^4 e^{-12s}\quad(s\ge s_*),
   \qquad
        \int_b^\infty \sigma_s\,ds
           \le\tfrac56 V(72 C_0)^4e^{-12b}\quad(b\ge s_*).           \tag{12}
\]
Together with (10) this proves (3). For a fixed positive tolerance \(\epsilon\) one can take
\(b=\max\{s_*,\tfrac1{12}\log((5/6)V(72 C_0)^4/\epsilon)\}\)
to bound the tail by \(\epsilon\), with no dependence on \(t\). One can omit the initial interval of length at most \(\epsilon/(27Vt^2)\) at the same additional cost. Neither estimate controls the entire remaining interval.

### 6. Independent factors and a massive Gaussian control

For tensor products of independent factors with additive trial energy, \(D\) factorizes. In particular the squared speeds \(\sigma_s^2\) add. The same holds for the pinched squares. In each positive eigenspace of each normalized factor choose a basis diagonalizing the trial compression. Between product vectors a nonzero off-diagonal entry of the additive trial can differ in only one factor. At equal positive product eigenvalue that factor must itself have equal eigenvalues, where the compression is diagonal. Thus the pinched square is the variance of a sum under the product of the squared eigenvalue laws. A rank-one factor contributes zero to both speeds even if the trial ground differs from its eigenvector. The statements concern finite products, allowing arbitrarily many factors at a fixed mesh.

Take the periodic real scalar Gaussian precision \(t(-\Delta_{\rm lat}+a^2/M^2)\) with \(a>0\) here denoting mass parameter, \(m=LM\) and spatial sides \(2m\). In real orthonormal spatial Fourier coordinates with real multiplicities set
\[
    2(\cosh\omega_j-1)=a^2/M^2+4\sum_i\sin^2(\pi j_i/(2m)),
        \qquad d_j=e^{-m\omega_j},\qquad \nu_j=2t\sinh\omega_j .
\]
Use centered representatives of the spatial frequencies. For a single mode the transfer is proportional to
\(\exp[-t(\cosh\omega_j(x^2+y^2)-2xy)/2]\).
Its positive Gaussian ground is proportional to \(\exp[-t\sinh(\omega_j)x^2/2]\) by completing the square. Take the shifted oscillator trial with precisely that ground, equivalently the gradient generator of the squared ground density conjugated into Lebesgue space. As in YM-R266 Section 6, the ground-transformed transfer is Gaussian autoregression with coefficient \(e^{-\omega_j}\) and stationary variance \(1/\nu_j\). In the standardized variable the Hermite generating function \(\exp(zx-z^2/2)\) is sent to the same function with \(z\) replaced by \(e^{-\omega_j}z\). The transformed trial generator \(\nu_j(-\partial_x^2+x\partial_x)\) sends it to \(\nu_j z\partial_z\) of the generating function. Thus the common basis has transfer ratios \(e^{-l\omega_j}\) and trial energies \(l\nu_j\) for \(l\ge0\). At a fixed regulator the geometric decay verifies the trace and domain assumptions. This is a matched oscillator trial, distinct from the free compact link heat.

The squared eigenvalue law of \(B_s\) in each mode is geometric with parameter \(q_j=d_j e^{-2s\nu_j}\), that is, masses \((1-q_j)q_j^l\). In this commuting case
\[
   \sigma_s^2=\sigma_{{\rm pin},s}^2
                =\sum_j \nu_j^2\,\frac{q_j}{(1-q_j)^2},
   \qquad
   \int_0^\infty \sigma_s\,ds\le\sum_j \operatorname{arctanh}\sqrt{d_j}.
                                                                    \tag{13}
\]
Use the sum of the individual speeds and substitute \(y=\sqrt{d_j}e^{-s\nu_j}\). For \(L,M\ge1\) the elementary sine bounds on centered frequencies and \(\cosh v-1\asymp_a v^2\) on the bounded range of the \(\omega_j\) give \(m\omega_j\ge c_a(L+|j|)\). Therefore the sum in (13) is at most \(C_a e^{-c'_a L}\), uniformly in the mesh. At fixed \(L\) the zero-mode cost alone is \(\operatorname{arctanh}\sqrt{d_0}\), which diverges as \(a\downarrow0\). The actual \(1-1/S_m\) also tends to one since \(1/S_m=\prod_j(1-d_j)\).

### 7. A hidden sign and a misaligned ultraviolet trial

On a uniform two-state space \(x=\pm1\) write \(\phi=1,\ \chi=x\), and \(P_f\) for the projection onto a unit vector \(f\). First take \(T=P_\phi+\alpha P_\chi\) with \(0<\alpha<1,\ d=\alpha^m\), and \(H=hP_\chi\) with \(h>0\). The sign kernel is \(1+\alpha xy>0\). Here
\[
 \sigma_s=\sigma_{{\rm pin},s}
      =\frac{h\sqrt d\,e^{-sh}}{1+d e^{-2sh}},\qquad
 \int_0^\infty \sigma_s\,ds=\arctan\sqrt d=\theta(0).
\]
This follows from (6) applied to the two weights proportional to \(1,d e^{-2sh}\). Every positive \(h\) gives the same integral, although the integral over a fixed bounded interval tends to zero as \(h\downarrow0\). A trial blind to the sign, \(h=0\), has zero speed and \(\theta(\infty)=\arctan\sqrt d\) in (7). At \(d=1/2\) the actual \(K_m=\log((1+d)^2/(1+d^2))=\log(9/5)\). This rules out dropping the terminal angle in general or replacing the integrated test by a bound at zero independent of the trial time scale.

For a noncommuting test take \(1/2<\gamma\le1\),
\[
       v=\sqrt\gamma\,\phi+\sqrt{1-\gamma}\,\chi,\qquad
       w=\sqrt{1-\gamma}\,\phi-\sqrt\gamma\,\chi,\qquad
       T=P_v+\alpha P_w,\qquad H=hP_\chi .
\]
Here \(v>0\) and \(T=\alpha I+(1-\alpha)P_v\) is a strictly positive kernel for \(0\le\alpha<1\). With \(d=\alpha^m,\ z=e^{-sh}\), the matrix in the trial basis is
\[
 A_s=\begin{pmatrix}a&b\sqrt z\\ b\sqrt z&c z\end{pmatrix},
 \quad
 a=\gamma+\sqrt d(1-\gamma),\quad
 c=1-\gamma+\sqrt d\,\gamma,\quad
 b=(1-\sqrt d)\sqrt{\gamma(1-\gamma)} .
\]
Set \(D_*=\sqrt{a^2c^2-b^4}=d^{1/4}\sqrt{ac+b^2}\) using \(ac-b^2=\sqrt d\). From (1) the uncentered term is \(h^2c^2z^2/\|A_s\|_{\rm HS}^2\) and the mean is \(h(b^2z+c^2z^2)/\|A_s\|_{\rm HS}^2\). Consequently for \(d>0\)
\[
 \begin{split}
    \sigma_s&=\frac{hz D_*}{a^2+2b^2z+c^2 z^2},\\
    \int_0^\infty\sigma_s\,ds
      &=\int_0^1\frac{D_*\,dz}{a^2+2b^2z+c^2 z^2}
        =\arctan\frac{D_*}{a^2+b^2}=O(d^{1/4}).
 \end{split}
\]
The primitive is \(\arctan((c^2z+b^2)/D_*)\), and the difference lies in \([0,\pi/2)\). The bound is uniform in the indicated \(\gamma\) since \(a\ge1/2\). At fixed \(1/2<\gamma<1\) this order is attained as \(d\downarrow0\).

Pinching improves the cost to
\[
                     \int_0^\infty\sigma_{{\rm pin},s}\,ds
                              =\arctan\sqrt d .
\]
Indeed the eigenvalues are distinct since \(a>c\). With two positive eigenvalues the inequality from Cauchy–Schwarz in Section 2 is equality, so \(\sigma_{{\rm pin},s}=|\theta'(s)|\). The ratio of the smaller to the larger eigenvalue decreases with \(s\), because its increasing transform \(x/(1+x)^2\) on \(0\le x<1\) is
\(\det A_s/({\rm Tr}\,A_s)^2=\sqrt d\, z/(a+c z)^2\),
increasing in \(z\in[0,1]\). Thus the angle decreases from \(\arctan\sqrt d\) to zero. At \(d=0\) rank one gives zero in both tests.

For \(N\) identical factors, the two integrated costs are multiplied by \(\sqrt N\) by the exact square additivity. In particular both vanish for polynomially many fixed-\(\alpha<1\) factors as \(m\to\infty\) with fixed \(\gamma\). The ordinary mean trial energy at zero is instead
\[
                  N h\,\frac{1-\gamma+\gamma d}{1+d}.
\]
It is extensive at fixed \(h>0,\ \gamma<1\), even for \(d=0\) where the squared overlap between the trial and actual product grounds is \(\gamma^N\). These are positive transfer controls. They do not identify such independent factors in Wilson theory.

### 8. Physical scope

YM-R155 integrates an opposite price while changing the bare coupling. The two insertions here are trial heat on spatial slices at one coupling and one ordinary time period. YM-R202 reveals an observation through a Gaussian channel. The present generator acts on the original spatial Hilbert space and the squared speed in (4) uses no posterior gradient estimate. YM-R258 compares periods. Here neither a neighboring-period slope nor a separate thermal reference appears, but the law with two inserted seams must be controlled at intermediate heat times. The unmodified mean in YM-R266 uses an ordinary single crossing only. In this note only the point \(s=0\) has that ordinary law, and its value alone is insufficient.

## Not done / not checked

GAP: On the actual Wilson trajectory one would need a fixed positive integer multiplier \(L\) and arbitrarily fine common native inputs with \(m=LM\) even, the prescribed spatial sides and bare coupling, and the right side of (3) strictly below \(\arccos(e^{-1/80})\). One can select two small fixed end tolerances and a deterministic remaining interval as in Section 5. The local covariance bound on that interval is missing. The pinched infimum need not have local near-minimizers. The scalar calibration and the product tests give no estimate of the interacting law. No continuum construction, uniqueness or physical mass gap follows here.

## Resume here

Seek an analytic bound on the signed sum at the end of Section 4 under the two-seam law. Keep the trial time fixed in both marks in (1), remove the disconnected part, then integrate the square root. A uniform bound on an individual unscaled local covariance would not by itself meet (3).
