# YM-R351 | A periodic transverse chart controlled in the fifth norm

## Result

Take the ordinary four-dimensional periodic fundamental \(SU(2)\) Wilson law at bare parameter \(t\), with unit quaternions, probability Haar and elementary price \(1-\operatorname{Re}U_p\). Assume integer periods \(b\le N_i\le2b\), and put \(W=\prod_i N_i\). Use ordinary counting norms \(\|\cdot\|_p\) unless marked with the normalized convention
\[
                       [f]_p=W^{-1/p}\|f\|_p .
\]
The sum includes all relevant sites, directions and Euclidean lengths, so \([f]_p\) uses the site count even for a link array.

Use the ordinary linear slice of imaginary quaternion arrays
\[
 \mathscr V=\{v:\ \sum_x v_{x,i}=0,\ D_1^*v=0\},
                    \qquad (D_1\xi)_{x,i}=\xi_x-\xi_{x+i}.
\]
For \(\mathcal C\) the collinear tuples, including zero, let
\[
 \begin{aligned}
 U_{x,i}&=g_x e^{v_{x,i}}e^{a_i}g_{x+i}^{-1},\qquad g_0=1,\\
 \mathcal A&=\{a:\ \max_i N_i|a_i|<0.55\pi,\quad
                      b\,{\rm dist}(a,\mathcal C)<\kappa\},\\
 \mathcal B_5&=\{v\in\mathscr V:\ b[v]_5<\epsilon\}.
 \end{aligned}                                                       \tag{1}
\]
The angular tuple \(a\) is also imaginary quaternion valued. Take \(\epsilon,\kappa>0\) sufficiently small and fixed. We propose the following statements.

1. For all sufficiently large \(b\) the chart (1) is one-to-one. At fixed \(a\in\mathcal A\) its action \(S_a(v)\) and absolute volume density \(J(a,v)\) satisfy on the whole convex set \(\mathcal B_5\)
\[
 cD\preceq S_a''(v)\preceq C D,\qquad
               |\partial_v^2\log J(a,v)[p,p]|\le C\|p\|_2^2,       \tag{2}
\]
where \(D\) is the positive ordinary Laplacian on the slice. The differentiated kernel bounds in Section 6 below extend the log determinant estimates to this domain.
2. If \(b_*\le b\le\sqrt t\), with \(b_*\) and \(t\) sufficiently large, the probability outside the union of the sixteen wrapping sign translates of the image is at most
\[
                             C_0(b/\sqrt t)^5 .                     \tag{3}
\]
On the same event used for coverage, a field whose based handle angles are all at most \(0.53\pi\) is already in the unshifted image.
3. In particular let \(I_N=\int e^{-tS}\,dU\) be the ordinary Wilson integral, \(c_H=(2\pi^2)^{-1}\), and
\[
 I_{\rm chart}=c_H^{3W+1} W^6\int_{\mathcal A}\int_{\mathcal B_5}
                               e^{-tS_a(v)}J(a,v)\,dv\,da .
\]
The Jacobian uses counting metrics and \(\sqrt W\,|da|\) on the four constants. For \(b_*\le b\le c_0\sqrt t\) with sufficiently small fixed \(c_0>0\),
\[
                       I_{\rm chart}\le I_N\le32 I_{\rm chart}.    \tag{4}
\]
The probability used for (4) can be as small as one half. There is no claim of a vanishing relative chart error at this endpoint.

The support in (1) permits individual links larger than a fixed multiple of \(1/b\). The plaquette obstruction of YM-R347 applies to its maximum norm domain. Here the ordinary transverse constraint remains unchanged and the link restriction is in a normalized fifth norm.

## Labels

**conjectured**. Paper calculation conditional on the deterministic-position moment bound of YM-R350, the angular Hessian estimate of YM-R326, the local Wilson expansion of YM-R325, and the ordinary Sobolev inequality of YM-R314. The interpolation, fifth-norm inverse, injection and determinant estimates are detailed below. No numerical measurement or formal replay.

## Evidence

### 1. Rectangular errors on nested grids

For each \(k\ge0\) in each axis use the lifted positions \(\lfloor j N_i/2^k\rfloor,\ j\in\mathbb Z\), retaining distinct integers, with periodic identifications. Use their product as grid \(\mathcal G_k\). Set
\[
                K=\lceil\log_2(2b)\rceil,\qquad R_k=2b/2^k .
\]
At level zero there is one vertex and one winding edge in each direction. The final grid \(\mathcal G_K\) consists of all the lattice sites. For \(k<K\), all parent and child edge lengths in that refinement lie between \(c R_k\) and \(C R_k\), since before repetitions they are floors or ceilings of the corresponding step, and after repetitions the distinct spacing is one. Each parent interval has at most two child intervals and can remain unsplit. These are the grids of YM-R339.

At the origin let \(H_i\) denote the four coordinate handles and set
\[
                \gamma=b^{-1}\max_{i<j}|H_iH_j-H_jH_i|.
\]
Choose wrapping signs to give all four angles at most \(0.53\pi\), using no change if already in that cap. This does not alter \(\gamma\) or any lifted rectangular chord since the net winding of each rectangle is zero. Write \(a_i^0=N_i^{-1}\log H_i\) for the resulting handles, with the principal logarithm. As in YM-R339 (4), the sinc lower bound, the quaternion commutator formula and projection on a longest constant give
\[
           |a_i^0\times a_j^0|\le C\gamma/b,\qquad
                       b\,{\rm dist}(a^0,\mathcal C)\le C\sqrt{b\gamma}.
                                                                    \tag{5}
\]
In particular the constant field \(e^{a_i^0}\) has rectangle chords bounded by \(C(R_k^2/b)\gamma\) for lengths at most \(C R_k\) in this proof.

Use a deterministic list for each lifted parent cell \(Q\) at level \(k<K\). Take all coordinate rectangles obtained by choosing in each of two axes any two distinct child grid positions in the closed parent cell and in the other axes any one child grid position there. Include the parent endpoints. The count is bounded by an absolute constant, as there are at most three positions per axis. The rectangles are taken in the lift with their side lengths at most the corresponding periods, even when endpoint residues coincide. Every exchange used in the ordered transports of Section 2 below is in this list up to reversal, changing the starting point and conjugation. Indeed the only run endpoints are coordinates from corners or child vertices and the swaps take place between those same coordinates. Define
\[
 \begin{aligned}
 E_Q&= R_k^{-1}\max_{\mathcal R\text{ on this list}}
                       |U_{\partial\mathcal R}-1|+(R_k/b)\gamma,\\
 T_k&=\left(\sum_{Q\text{ at }k}\frac{|Q|}{W} E_Q^5\right)^{1/5},
             \qquad \Gamma=\gamma+\sum_{k<K} T_k .
 \end{aligned}
\]
Here \(|Q|\) is the product of its four side lengths, so the cell weights sum to one. Chords use the original field. They also bound those of the signed field. The second term in \(E_Q\) pays for the constant field.

In the **original** Wilson probability every chord in this list has fifth norm at most \(C R_k^{29/30}/\sqrt t\) by YM-R350 (1). The same bound on full handle commutators gives \(\|\gamma\|_{L^5(\Pr_t)}\le C b^{-1/30}/\sqrt t\). As \(R_k\le2b\),
\[
 \|E_Q\|_{L^5(\Pr_t)}\le C R_k^{-1/30}/\sqrt t,\qquad
 \|T_k\|_{L^5(\Pr_t)}\le C R_k^{-1/30}/\sqrt t,\qquad
                   \|\Gamma\|_{L^5(\Pr_t)}\le C/\sqrt t.           \tag{6}
\]
Use the finite count per cell, then the weighted sum of the fifth moments, and finally the triangle inequality over scales. The \(R_k^{-1/30}\) sum is bounded independently of \(b\) by geometric summation from the finest level, with sum at most \((1-2^{-1/30})^{-1}\) since \(R_{K-1}\ge1\). There is no independence assumption and no maximum over all cells at this step.

### 2. Propagate the fifth norm with coefficient one

Assign each positive grid edge along axis \(i\) the weight
\[
        \pi_{i,k}(e)=\frac{m_i(e)}{W}\prod_{j\ne i}\omega_j(x_j),
\]
where \(m_i(e)\) is its interval length, \(x_j\) the other vertex coordinates and \(\omega_j(x_j)\) the half sum of the two adjacent interval lengths there. In a one-point cycle the left and right intervals count the same full edge. For each \(i\) the weights sum to one. At levels \(k<K\), both the edge weights at levels \(k,k+1\) and the parent cell weights are comparable to \((R_k/b)^4\).

As in YM-R339 write \(P_z\) for the periodic frame at the grid points, initially \(P_0=1\). For an old edge \(e=(z,z')\) set
\[
 d_k(e)=|P_z U_{z,z'}-A_{z,z'}P_{z'}|/m_i(e),\qquad
             H_k=\max_i\left(\sum_{e\parallel i}\pi_{i,k}(e)
                                              d_k(e)^5\right)^{1/5},
\]
using ordered transports \(U,A\) of the signed and constant fields on the lift. We have \(H_0=0\) by the handle definition. To refine, at a child vertex \(z\) take
\[
         Z(z)=\sum_{v\text{ corner of }Q}
                    w_v(z) A_{v,z}^{-1}P_v U_{v,z},\qquad
                   P_z=Z(z)/|Z(z)|
\]
whenever the latter is defined. The weights are multilinear corner interpolation on the lifted parent, and the transports use signed coordinate runs in fixed axis order. On a shared face all corners with positive weight and their paths lie on that face, giving consistency. This preserves periodicity and the old frames.

For a child edge \(e'\) in direction \(i\) in a parent \(Q\) with length \(h\) of the child edge, let \(\mathcal I_i d_k(e')\) denote the multilinear interpolation of the discrepancies of the parallel coarse edges of \(Q\), in just the three transverse coordinates. Along the parent interval itself the value is constant. The following **pointwise** estimates are the paired differences in YM-R339 (5)–(7), keeping the local discrepancies.
\[
 \begin{aligned}
 |Z(z)|^2&\ge1-C R_k^2
                 \big(\max_{e\subset Q}d_k(e)+E_Q\big)^2,\\
 |Z(z)U_{z,z'}-A_{z,z'} Z(z')|
      &\le h\big(\mathcal I_i d_k(e')+C E_Q\big).                  \tag{7}
 \end{aligned}
\]
To check them, pair two old corners along an old edge \(e\) in direction \(i\). Their transported values at \(z\) differ by at most \(m_i(e)d_k(e)+C R_k E_Q\). Move the initial coarse edge through at most three runs for each field, combining or canceling the runs in its own axis. Any two corners are connected by at most four such comparisons. A convex combination of unit vectors has squared norm one minus half their weighted mean pairwise squared distance, proving the first bound. Appending the child edge to the path from a fixed corner again costs at most \(C R_k E_Q\) by swapping runs. The change of the two paired weights from \(z\) to \(z'\) is exactly \(\pm h/m_i(e)\) times the common transverse interpolation weight. Thus the paired contribution is at most
\[
 \sum_{e}\frac{h}{m_i(e)}w_e^\perp
      (m_i(e)d_k(e)+C R_k E_Q)
            \le h\,\mathcal I_i d_k(e')+C'h E_Q
\]
for transverse weights \(w_e^\perp\) summing to one. Separately the appended-edge swap costs \(C R_k E_Q\le8 C h E_Q\). Indeed the unrounded parent and child gaps lie in \([R_k/4,R_k]\). Every positive rounded gap is at least \(R_k/8\), using \(\lfloor s\rfloor\ge s/2\) for \(s\ge1\) and positivity for \(s<1\). These give the second bound. In particular the coefficient on the interpolated discrepancies is one.

The operator \(\mathcal I_i\) has norm at most one between the two corresponding weighted fifth norms. Apply Jensen's inequality at each child edge. The average of the resulting interpolation of \(d_k^5\) is exactly its old weighted average. In direction \(i\) the child lengths sum to the parent length. In each other direction the nodal weights \(\omega_j\) integrate every piecewise linear interpolant exactly by the trapezoidal formula on each interval, on either grid. The refined interpolation of the old linear function coincides with it. Apply these three identities in succession. Explicitly, including unsplit intervals and one-point cycles,
\[
 \sum_{e'\parallel i}\pi_{i,k+1}(e')(\mathcal I_i d_k(e'))^5
 \le\sum_{e'\parallel i}\pi_{i,k+1}(e')\mathcal I_i(d_k^5)(e')
 =\sum_{e\parallel i}\pi_{i,k}(e)d_k(e)^5 .
\]

For the \(E_Q\) term assign each child edge to any one containing parent cell in advance. Its fifth norm is at most \(C T_k\), since there are boundedly many such edges per cell and their weights are comparable with the cell weight. To bound the normalization loss, use
\[
 R_k\max_Q\big(\max_{e\subset Q}d_k(e)+E_Q\big)
           \le C b(R_k/b)^{1/5}(H_k+T_k).
\]
This follows directly from the lower bound on each discrete weight. The factor \((R_k/b)^{1/5}\) makes the squared losses summable. For nonzero vectors \(a,b'\), normalizing to unit vectors enlarges distance by at most the factor \(1/\sqrt{|a||b'|}\). Here \(|Z(z)U_{z,z'}|=|Z(z)|\) and \(|A_{z,z'} Z(z')|=|Z(z')|\), so the factor is at most \((1-\theta_k)^{-1/2}\le(1-\theta_k)^{-1}\) with \(\theta_k\) below. Consequently (7) and the fifth norm triangle inequality give
\[
 H_{k+1}\le \frac{H_k+C_1 T_k}{1-\theta_k},\qquad
       \theta_k=C_2 b^2(R_k/b)^{2/5}(H_k+T_k)^2                  \tag{8}
\]
whenever \(\theta_k\le1/2\), with an absolute choice of \(C_2\) that guarantees the first bound in (7) is positive as well.

Assume \(b\Gamma\le c_1\) for a sufficiently small fixed \(c_1\). Under the inductive bounds \(H_j\le2 C_1\Gamma\) through step \(k\), the sum of the \(\theta_j\)'s through this step is at most \(C b^2\Gamma^2\) by the geometric sum of \((R_j/b)^{2/5}\). Take this at most \(1/4\), so the product of inverse denominators is at most \(e^{1/2}<2\). Iterating (8) from zero closes the induction and guarantees all normalizations. The final grid weights are \(1/W\). All single-edge errors are small since their maximum is at most \(C W^{1/5}\Gamma\). Taking principal logarithms gives
\[
             P_x U_{x,i}P_{x+i}^{-1}=e^{u_{x,i}}e^{a_i^0},
                 \qquad [u]_5\le C\Gamma,\qquad P_0=1.             \tag{9}
\]

### 3. A uniform inverse in the fifth norm

Write \(A_i=e^{a_i}\) with \(\max_i N_i |a_i|\le0.55\pi\), without requiring collinearity here. Use a mean-zero infinitesimal gauge input \(\xi\), \(w\in\mathscr V\) and a constant tuple \(h\). With \(L_z\) the right-trivialized exponential differential, the chart derivative after stripping the endpoint frames is
\[
 \begin{split}
  Y_{x,i}=(M(v)(\xi,w,h))_{x,i}
  =\xi_x-{\rm Ad}(e^{v_{x,i}} A_i)\xi_{x+i}
       +L_{v_{x,i}}w_{x,i}+{\rm Ad}(e^{v_{x,i}})L_{a_i}h_i .
 \end{split}
\]
For \(b[v]_5\le\epsilon\) small enough we claim the map is invertible with
\[
           [\nabla\xi]_5+b^{-1}\|\xi\|_\infty+[w]_5+|h|
                                                  \le C [Y]_5 .    \tag{10}
\]
Here \(\nabla\) lists forward first differences. The dimensions match, \(3(W-1)+(9W-9)+12=12W\), since the gradient has rank \(3(W-1)\) and the twelve constants lie in the divergence-free subspace. We give the multiplier details since the estimate must be independent of the periods, with no logarithmic loss.

At \(v=0\) use frequencies \(k_i=2\pi j_i/N_i\), \(z_i=1-e^{\mathrm i k_i}\), \(B_i=I-e^{\mathrm i k_i}{\rm Ad}(A_i)\). For \(k\ne0\) the solution is
\[
    \widehat\xi=(z^*B)^{-1}z^*\widehat Y,\qquad
             \widehat w=(I-B(z^*B)^{-1}z^*)\widehat Y .
\]
The constant input is \(h_i=L_{a_i}^{-1} W^{-1}\sum_x Y_{x,i}\). The symbol \(z^*B\) has Hermitian part at least \(c |z|^2 I\). For \(z_i\ne0\) use
\(\|B_i-z_i I\|\le2|a_i|\le1.1\pi/N_i\) and \(|z_i|\ge4/N_i\), and for \(z_i=0\) its term in the sum vanishes. Also \(\|B\|\le C|z|\) on nonzero grid frequencies, including mixed modes with \(z_i=0\), where \(\|B_i\|\le1.1\pi/N_i\le C|z|\). Thus the symbols for \(\nabla\xi,w\) are bounded and so are the corresponding \(\ell^2\) operators. The multiplier for \(\xi\) is of order \(-1\).

Write \(d(x,y)\) for the maximum of the four circular coordinate distances on the site torus, and \(j(x)=(1+d(x,0))^{-3}\). For the order-zero operators just given with zero value at the constant frequency, their counting convolution kernels \(K_0\) satisfy
\[
       |K_0(x)|\le C(1+d(x,0))^{-4},\qquad
              |\nabla K_0(x)|\le C(1+d(x,0))^{-5}.                 \tag{11}
\]
The order-minus-one kernel is bounded by \(Cj(x)\). To verify these estimates use the continuous angle torus away from \(|k|<C_3/b\) with \(C_3\) sufficiently large. There the lower bound for \(z^*B\) follows from \(\|z^*B-|z|^2 I\|\le C|z|/b\) and \(|z|\asymp {\rm dist}(k,0)\). On an annulus of radius \(r\gtrsim C_3/b\), angular derivatives of order \(q\le6\) of the symbols of order \(m=0,-1\) are bounded by \(C r^{m-q}\). Indeed the derivatives of \(z^*B\) cost \(C r^{2-q}\), and the product and inverse rules give these bounds. The extra difference on \(K_0\) has symbol of order \(m=1\).

Use a smooth dyadic partition of the angle annuli, with derivatives of the cutoffs at scale \(r\) bounded by \(C_q r^{-q}\), obtained by differences of a fixed rescaled radial cutoff near zero and a smooth outer piece. Start the annuli sufficiently far above \(C_3/b\) so that six grid shifts from the support remain in the regular range. The leftover \(O(1)\) low frequencies contribute \(O(b^{-4-m})\) to their respective kernels by the grid bounds and division by \(W\). On an annulus \(O((br)^4)\) indices contribute. The resulting kernel is bounded by
\[
                          C r^{4+m}(1+r d(x,0))^{-6}.
\]
Indeed summing absolute values and dividing by \(W\) gives \(C r^{4+m}\). Six frequency differences in a coordinate attaining maximum site distance cost an additional \(C(br)^{-6}\) by the derivative bounds, including the cutoff. Summation by parts divides by the sixth power of the phase difference of size at least \(c d(x,0)/b\) for positive distance. Take the better bound. Summing the geometric scales proves (11) and the order-minus-one assertion. The same proof for the ordinary inverse \((z^*z)^{-1}z^*\) acting on \(D_1\xi\) gives for every mean-zero array \(\xi\)
\[
        \|\xi\|_\infty\le C\|j\|_{5/4}\|\nabla\xi\|_5
                     \le C b^{1/5}\|\nabla\xi\|_5
                     \le C' b[\nabla\xi]_5.                       \tag{12}
\]
The bound on \(\|j\|_{5/4}\) follows by summing shells of size \(O((1+d)^3)\).

For completeness we show how (11) and the \(\ell^2\) bound imply a uniform \(\ell^5\) bound. The argument applies to the adjoint as well, whose kernel satisfies the same estimates. Work with a single scalar component operator \(T\) and counting measure. For threshold \(\lambda>0\), if \(\lambda\le [f]_1\) the estimate
\[
             |\{x: |Tf(x)|>\lambda\}|\le C\|f\|_1/\lambda
\]
is immediate. Otherwise take maximal cells of the nested partitions of Section 1 on which the average of \(|f|\) is greater than \(\lambda\), now using half-open cells of lattice sites. Ignore levels repeating the same set. They are disjoint and their total size is at most \(\|f\|_1/\lambda\). The parent-to-child size ratio is bounded uniformly, so the average on any selected cell is at most \(C\lambda\). Single sites appear at the final level. Replace \(f\) on these cells by its cell mean to obtain \(g\), and write \(f=g+\sum_Q f_Q\), with \(f_Q\) supported on its cell and of sum zero. Then \(\|g\|_2^2\le C\lambda\|f\|_1\) and \(\sum_Q\|f_Q\|_1\le2\|f\|_1\). The second norm bound treats \(Tg\) by Chebyshev.

Enlarge each selected cell about one of its sites \(x_Q\) to periodic radius ten times its maximum side length \(r_Q\). If the enlargement reaches the diameter, the whole torus has \(W\le C|Q|\) by the bounded cell aspect ratios. Their total size is at most \(C\|f\|_1/\lambda\) by bounded aspect ratios. Outside that enlarged cell, subtract \(K_0(x-x_Q)\) in the sum defining \(Tf_Q(x)\). By at most \(4r_Q\) unit differences in (11), its absolute value is at most
\[
          C r_Q (1+d(x,x_Q))^{-5}\|f_Q\|_1 .
\]
The sum over the exterior is at most \(C'\|f_Q\|_1\) by summing shells, proving the threshold estimate. For \(1<p<2\) split at each threshold into \(|f|>\lambda\) and \(|f|\le\lambda\). Use the threshold bound at \(\lambda/2\) on the first part and the squared norm bound at \(\lambda/2\) on the second. Integration against \(p\lambda^{p-1}d\lambda\) gives \(C_p\|f\|_p^p\), since each entry contributes integrals of \(\lambda^{p-2}|f|\) below \(|f|\) and \(\lambda^{p-3}|f|^2\) above it. Apply this at \(p=5/4\) to the adjoint and dualize. This proves the required fifth-norm assertion on all fixed components.

We have proved (10) at zero. For a general \(v\) in the indicated domain,
\[
 \begin{aligned}
   [(M(v)-M(0))(\xi,w,h)]_5
       &\le C [v]_5\|\xi\|_\infty
                +C\|v\|_\infty[w]_5+C[v]_5|h|,\\
   \|v\|_\infty&\le W^{1/5}[v]_5\le C\epsilon b^{-1/5}.
 \end{aligned}
\]
This is a small perturbation of the input norm in (10) by (12). The dimensions are equal as is also seen in the inverse at zero. This proves (10) and smooth invertibility.

### 4. Continuation and probability of coverage

Take a frame as in (9), with \(b\gamma\) and \(b[u]_5\) sufficiently small. The remainder of this step needs only these two conditions on the handles and frame, in addition to the angle cap on the based handles. Prescribe the link path \(e^{s u_{x,i}}e^{a_i^0}\) for \(0\le s\le1\). Start with gauge \(G_x=1,\ v=0,\ a=a^0\) and take the mean-zero velocity \(G_x^{-1}\dot G_x=\xi_x\) solving the derivative equation in Section 3 with \(w=\dot v,\ h=\dot a,\ Y_{x,i}={\rm Ad}(G_x^{-1})u_{x,i}\). The prescribed image follows by its initial condition and velocity. The slice conditions on \(v\) are preserved. Up to any first possible exit, (10) gives
\[
                   [v]_5+|a-a^0|\le C [u]_5.
\]
Thus for sufficiently small \(b[u]_5,\ b\gamma\), (5) and the angle buffer from \(0.53\pi\) to \(0.55\pi\) keep the solution strictly inside (1). The smooth finite-dimensional flow can be continued to one by compactness on the closure of these stricter bounds. Undo the initial frame and pin at zero by a common right multiplication with the corresponding conjugation of \(a,v\). The restrictions are preserved.

By (6) and Markov's inequality, the event \(b\Gamma\le c_1\) fails with probability at most \(C_0(b/\sqrt t)^5\). Here \(c_1\) is decreased to enforce the smallness needed in this section and in (8). This proves (3) after using the initial signs. When the original handles already satisfy the cap there was no change of signs.

### 5. Injectivity with the original unweighted slice

Suppose two triples in the chart give the same field. Put \(k_x=(g'_x)^{-1}g_x,\ A_i=e^{a_i},\ A'_i=e^{a'_i}\). Then
\[
    k_x e^{v_{x,i}} A_i=e^{v'_{x,i}} A'_i k_{x+i},\qquad
     E_{x,i}=k_x A_i-A'_i k_{x+i},\qquad [E]_5\le C\epsilon/b .      \tag{13}
\]
The last inequality uses \(|e^v-1|\le |v|\). As in the ordinary injectivity calculation, \([\nabla k]_2\le C [E]_2\le C'\epsilon/b\). Indeed for a fixed axis right multiply by \(A_i^{-1}\) and use the orthogonal map \(q\mapsto A'_i q A_i^{-1}\), whose difference from identity has operator norm at most \(1.1\pi/N_i\). For a frequency with \(z_i\ne0\) this is at most \((1.1\pi/4)|z_i|\), so the twisted difference dominates the ordinary one in second norm. Frequencies with \(z_i=0\) make no contribution to the ordinary difference. Sum the estimates by Parseval.

Write \(\bar k=W^{-1}\sum k_x\). By Poincaré and the unit lengths,
\[
     [k-\bar k]_2\le C\epsilon,\qquad |\bar k|\ge1/2,\qquad
                  Q=\bar k/|\bar k|,\qquad [k-Q]_2\le C'\epsilon .
\]
The mean of (13) gives \(\max_i |Q A_i-A'_i Q|\le C\epsilon/b\), hence \(|{\rm Ad}_Q a-a'|\le C'\epsilon/b\) by the principal logarithm near identity. Interpolating with \(\max |k-Q|\le2\) gives \([k-Q]_5\le C\epsilon^{2/5}\). In (13) use
\[
   A'_i(k_x-k_{x+i})=E_{x,i}-(k_x A_i-A'_i k_x).
\]
After subtracting the constant comparison at \(Q\), the last parenthesis differs from its value there by at most \(C|k_x-Q|/b\). Thus \(b[\nabla k]_5\le C\epsilon^{2/5}\), and by (12) applied to \(k-\bar k\),
\[
                   \|k-Q\|_\infty\le C'\epsilon^{2/5}.
\]
This step does not assume that individual links of \(v\) or \(v'\) are \(O(\epsilon/b)\).

Set \(P_x=k_x Q^{-1}=\sqrt{1-|\eta_x|^2}+\eta_x\), with imaginary \(\eta_x\). The square root is positive for small enough \(\epsilon\). The imaginary part has mean zero by the choice of \(Q\), and
\[
               \|\eta\|_\infty+b[\nabla\eta]_5\le C\epsilon^{2/5}.
\]
In the ambient quaternion array consider the smooth map
\[
             (\eta,c,w)\longmapsto
                    P_x e^{w_{x,i}} e^{c_i} P_{x+i}^{-1}.
\]
It has the same value at \((\eta,{\rm Ad}_Q a,{\rm Ad}_Q v)\) and \((0,a',v')\). The displacement has mean-zero imaginary \(\eta\) and \({\rm Ad}_Qv-v'\in\mathscr V\) by invariance of the slice under constant rotations. The reference estimate (10) needs only the angular cap, with no collinearity assumption on \(a'\). Compare its derivative on the joining segment with that at \((0,a',0)\). The latter has a uniform lower bound in the input norm
\[
                  [\nabla\dot\eta]_5+|\dot c|+[\dot w]_5
\]
and output norm \([\cdot]_5\) by (10) at zero, since right trivialization preserves lengths. On the segment the difference of the two derivatives has operator norm at most \(C\epsilon^{2/5}\) in these metrics, as we now verify.

For the \(w,c\) derivatives this follows from smoothness, \(\|\eta\|_\infty\le C\epsilon^{2/5},\ \|w\|_\infty\le C\epsilon b^{-1/5}\), and \(|c-a'|\le C\epsilon/b\). For the gauge part let \(\zeta=P^{-1}\dot P\), a smooth matrix of \(\eta\) times \(\dot\eta\), equal to \(\dot\eta\) at zero. The product difference rule and (12) give
\[
 [\nabla(\zeta-\dot\eta)]_5+b^{-1}\|\zeta-\dot\eta\|_\infty
               \le C\epsilon^{2/5}[\nabla\dot\eta]_5,\qquad
                  \|\zeta\|_\infty\le C b[\nabla\dot\eta]_5 .
\]
After removing the endpoint frames the gauge derivative is
\(\zeta_x B_{x,i}-B_{x,i}\zeta_{x+i}\) with \(B_{x,i}=e^{w_{x,i}}e^{c_i}\). Replacing \(B\) by \(A'\) costs \(C[B-A']_5\|\zeta\|_\infty\le C'\epsilon[\nabla\dot\eta]_5\), using (13) and the segment bounds on \(w,c\). Replacing \(\zeta\) by \(\dot\eta\) now costs the previous difference estimate times a constant since \(|A'_i-1|\le C/b\). Restoring the frames changes this array by at most \(C\epsilon^{2/5}[\nabla\dot\eta]_5\), as its size before restoration was at most \(C[\nabla\dot\eta]_5\). This proves the derivative comparison in fixed ambient coordinates.

Integrate the derivative on the segment. For sufficiently small fixed \(\epsilon\) the difference of the two inputs must be zero by the lower bound at the reference derivative. Thus \(k_x=Q\) for all \(x\), and the pin gives \(Q=1\). All original coordinates coincide.

### 6. Action and volume density on the fifth-norm domain

By Hölder, \(\|v\|_4\le C W^{1/4}[v]_5\le C'\epsilon\). For any mean-zero array \(p\), the ordinary Sobolev and Poincaré inequalities of YM-R314 (7) give
\[
             \|p\|_4+b^{-1}\|p\|_2\le C\|\nabla p\|_2.
\]
At \(v=0\) the action Hessian on the slice is between \(cD\) and \(C D\) by YM-R326 (4) and the collinear comparison there. Specifically projection on a best common line gives \(a_c\) in the same cap with \(|a-a_c|\le\kappa/b\). The change of the quadratic form is bounded by \(C|a-a_c|(\|p\|_2\|\nabla p\|_2+b^{-1}\|p\|_2^2)\) by the symbol derivative in YM-R326 (4). This includes the \(O(\kappa/b^2)\) curvature term and costs \(C'\kappa\|\nabla p\|_2^2\). Its term linear in \(v\), tested against \(p,p\), has absolute value at most
\[
       C\|v\|_4\|p\|_4\big(\|\nabla p\|_2+b^{-1}\|p\|_2\big).
\]
Indeed at \(a=0\) the Wilson cubic consists of a first curl times a bounded bilinear product of local entries. When the difference lands on \(v\), summation by parts puts it on the two \(p\)'s, as in YM-R325 Section 5. Fixed translations preserve the norms. The change in the cubic coefficients is \(O(|a|)=O(1/b)\), yielding the remaining Hölder term. The higher-order Hessian error is at most \(C\|v\|_4^2\|p\|_4^2\) by bounded local fourth derivatives and incidence on the segment. Absorb these two errors to prove the action bound in (2).

For the determinant use the mean-zero gauge version \(M(v)\) of Section 3. The pinned factor \(W^{-3/2}\) is independent of \(v\) by the triangular shear of YM-R314 Section 3. Namely the omitted constant vertex input acts by simultaneous infinitesimal conjugation on \(a,v\), which preserves the ordinary linear slice. Define \(j\) as in Section 3. By (11) and the order-minus-one kernel bound, every local evaluation of the inverse at zero, including adjacent vertex evaluations, has matrix entries bounded by \(Cj(e-f)\) in the output index \(f\), where distances between links refer to their starting sites. The constant tangent evaluation has a bounded coefficient times \(1/W\), also admissible. Therefore
\[
 \begin{aligned}
 |((M(v)-M(0))M(0)^{-1})_{ef}|&\le C |v_e|\,j(e-f),\\
 |(\partial^m M(v)[x_1,\ldots,x_m]M(0)^{-1})_{ef}|
                   &\le C_m j(e-f)\prod_l|x_l(e)|                 \tag{14}
 \end{aligned}
\]
for \(1\le m\le4\) by the local derivative formula. Entries are fixed-size direction and color blocks.

To pass from \(M(0)^{-1}\) to \(M(v)^{-1}\), use
\[
 \sup_f\sum_e |v_e|j(e-f)\le C\|v\|_5\|j\|_{5/4}\le C'\epsilon,
 \qquad
 j(e-l)j(l-f)\le C j(e-f)\big(j(e-l)+j(l-f)\big).
\]
For the latter, one of the distances to \(l\) is at least half the distance between \(e,f\). The first inequality makes the Neumann series for the perturbation converge in the **column** sum norm. In each further product on the right of the differentiated row in (14), summation over \(l\) costs at most \(C\epsilon\) times the same kernel bound by the two displayed estimates. More explicitly the kernel inequality holds with constant eight. If an inverse correction of order \(n\) is bounded by \(C_m a_n j(e-f)\prod_l|x_l(e)|\), multiplying by the perturbation on the right bounds the next by the same expression with \(a_{n+1}=16 C^2\epsilon\, a_n\) for one common sufficiently large \(C\), using the weighted sums centered at \(e\) and \(f\). Start with \(a_0=1\) and take \(\epsilon\) small enough for geometric summability. This yields
\[
 |(\partial^m M(v)[x_1,\ldots,x_m]M(v)^{-1})_{ef}|
                   \le C'_m j(e-f)\prod_l |x_l(e)| .               \tag{15}
\]
A uniform row-sum perturbation estimate based on \(b\|v\|_\infty\) is unnecessary here.

For \(\mathcal R(v)=\log J(a,v)-\log J(a,0)\), the determinant derivatives are sums of traces of \(q\) such factors, \(1\le q\le m\), with the input list partitioned between them. The absolute weights along the resulting closed walks sum at each fixed starting row to at most \(C j^{*q}(0)\), bounded by \(C\) for \(1\le q\le3\) and \(C\log(2b)\) for \(q=4\). For example \(j*j\le C(1+d)^{-2}\) by splitting a convolution near either endpoint and summing the remaining dyadic shells. Then sum \(j(j*j)\) and \((j*j)^2\) as in YM-R341 (2). Cauchy on the two distinguished inputs gives the second estimate in (2), including when both inputs occur at one row. More generally Hölder on the walk measure for the \(m\) inputs, cycling the trace to start at each of their rows, gives
\[
 |\partial^m\mathcal R(v)[x_1,\dots,x_m]|
        \le C_m\big(\log(2b)\big)^{{\bf1}_{m=4}}
                      \prod_{l=1}^m\|x_l\|_m
                               \qquad(2\le m\le4).                 \tag{16}
\]
This also retains the mixed counting norms of YM-R341 (3) by using exponents \(2,2,\infty\) or \(1,\infty,\infty,\infty\). The ordinary action and density are translation invariant on the slice, so their first derivatives at zero vanish. These bounds concern deterministic derivatives and do not extend any probabilistic fluctuation estimate without checking the new domain.

### 7. Change of variables

The chart derivative is nonsingular by (10) and the pinned shear. Here \(J\) is its absolute determinant in the indicated metrics, including the pinned factor and with the constant inputs measured in units of \(\sqrt W\). Distance to the cone scales linearly, so \(\mathcal A\) is star-shaped. Since \(\mathcal B_5\) is convex and the pinned gauge group is connected, the determinant has constant sign in fixed oriented frames and its absolute value is smooth. By injectivity and ordinary change of variables the integral over its image equals \(I_{\rm chart}\) in the statement. The gauge and output metric volumes contribute \(c_H^{4W-(W-1)}\), and the twelve constant columns in the scaled metric contribute \(W^6\) in ordinary \(da\). Each sign translate preserves Haar and all prices, so its integral is the same. Choose the chart parameters first, then \(c_1\) for interpolation and continuation, then \(C_0=(C/c_1)^5\) from (6). Write \(G_*\) for the resulting good event and \(\mathcal U\) for the union of sign images. Without any disjointness assumption,
\[
  I_N\Pr_t(G_*)=\int_{G_*} e^{-tS}\,dU
               \le\int_{\mathcal U}e^{-tS}\,dU\le16 I_{\rm chart}.
\]
With (3) this gives
\[
     \big(1-C_0(b/\sqrt t)^5\big) I_N\le16 I_{\rm chart},
                              \qquad I_{\rm chart}\le I_N .
\]
Choose \(c_0\) so \(C_0 c_0^5\le1/2\). This proves (4).

## Not done / not checked

GAP: Independent review is needed for the fifth moment input, the nonexpansive interpolation with the varying grid weights, the inverse and injectivity estimates and the change from row to column control in (15). The coverage error at the endpoint in (3) is only a constant. This note does not prove a signed action asymptotic, estimate the nonlinear transverse integral on this fifth-norm domain, remove the spatial volume from a physical cost or prove a mass gap.

## Resume here

Check first the list of rectangles and the weights in (7)–(8), then the mean-zero derivative bound and the segment estimate in Section 5. In any application to the log pressure, the cutoff \(\|x\|_\infty\le C\sqrt{\log t}\) after scaling \(x=\sqrt t\,v\) need not lie inside the fifth-norm chart. A valid probability and interpolation argument must respect the actual domain.
